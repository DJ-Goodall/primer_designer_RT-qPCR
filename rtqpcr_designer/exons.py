"""Exon structure of a target mRNA, recovered by aligning it to the genome.

The FASTA carries no exon annotation, but the genome does: the mRNA aligns to
its own locus as one block per exon.  Two passes are needed.

1. A megablast of the whole mRNA against the genome finds the locus.  The
   identity floor matters: KRAS, for example, has a processed pseudogene on
   chr6 that aligns over its full length at ~90% identity, and Alu elements in
   many 3'UTRs produce tens of thousands of partial hits.  The gene itself
   aligns at ~100%, so a 97% floor leaves essentially only the real locus.
2. Megablast's 28-nt seed misses short exons, so the mRNA is re-aligned with a
   small seed, ungapped, against just that locus (a few hundred kb at most).

Adjacent exon blocks usually overlap or gap by a few nt, because bases at the
junction can match either side.  The junction is placed where the genome
reads GT..AG (else GC-AG / AT-AC); if no single position qualifies, the range
of possible positions is kept, and primer placement is judged against the
whole range.
"""

from __future__ import annotations

import json
import logging
import tempfile
from pathlib import Path

from . import blasttools
from .targets import Exon, Junction, Target

log = logging.getLogger(__name__)

CACHE_VERSION = 2       # bump when the mapping logic changes
MAX_INTRON = 1_000_000
LOCUS_PAD = 2000
MIN_INTRON = 30          # shorter alignment gaps are indels, not introns
SPLICE_SEARCH = 12       # how far either side of the block boundary to look for the splice site
SIGNALS = [("GT", "AG", "GT-AG"), ("GC", "AG", "GC-AG"), ("AT", "AC", "AT-AC")]


def _chain(hsps: list[dict], descending_subject: bool) -> list[dict]:
    """Highest-bitscore colinear chain of HSPs (query and subject both progress)."""
    hs = sorted(hsps, key=lambda h: (h["qs"], h["qe"]))
    best = [h["bits"] for h in hs]
    prev = [-1] * len(hs)
    for i, b in enumerate(hs):
        for j in range(i):
            a = hs[j]
            if not (b["qs"] > a["qs"] and b["qe"] > a["qe"] and b["qs"] >= a["qe"] - 30):
                continue
            if descending_subject:
                gap = a["lo"] - b["hi"]
            else:
                gap = b["lo"] - a["hi"]
            if gap < -30 or gap > MAX_INTRON:
                continue
            if best[j] + b["bits"] > best[i]:
                best[i] = best[j] + b["bits"]
                prev[i] = j
    if not hs:
        return []
    i = max(range(len(hs)), key=lambda k: best[k])
    chain = []
    while i >= 0:
        chain.append(hs[i])
        i = prev[i]
    return chain[::-1]


def _parse(out: str) -> list[dict]:
    hsps = []
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 7:
            continue
        sacc, qs, qe, ss, se, pid, bits = f[:7]
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        hsps.append({
            "sacc": sacc, "qs": qs, "qe": qe, "ss": ss, "se": se,
            "lo": min(ss, se), "hi": max(ss, se), "minus": ss > se,
            "pid": float(pid), "bits": float(bits),
        })
    return hsps


def _find_locus(target: Target, blastn: str, db: Path, min_identity: float,
                threads: int, work: Path) -> tuple[dict | None, list[dict]]:
    out = blasttools.run([
        blastn, "-task", "megablast", "-query", str(target.fasta), "-db", str(db),
        "-outfmt", "6 sacc qstart qend sstart send pident bitscore",
        "-perc_identity", str(min_identity), "-evalue", "1e-10",
        "-num_threads", str(threads),
    ])
    groups: dict[tuple[str, bool], list[dict]] = {}
    for h in _parse(out):
        groups.setdefault((h["sacc"], h["minus"]), []).append(h)
    chains = []
    for (chrom, minus), hs in groups.items():
        ch = _chain(hs, descending_subject=minus)
        if ch:
            covered = sum(h["qe"] - h["qs"] + 1 for h in ch)
            chains.append({
                "chrom": chrom, "strand": "-" if minus else "+",
                "start": min(h["lo"] for h in ch), "end": max(h["hi"] for h in ch),
                "bits": sum(h["bits"] for h in ch), "coverage": covered / target.length,
                "n_blocks": len(ch),
            })
    chains.sort(key=lambda c: -c["bits"])
    if not chains:
        return None, []
    best = chains[0]
    # Other loci the mRNA matches over most of its length at high identity:
    # recent duplications or processed pseudogenes that gDNA could amplify from.
    alts = [c for c in chains[1:] if c["coverage"] >= 0.5]
    return best, alts


def _merge_indels(blocks: list[dict]) -> list[dict]:
    """Join neighbouring blocks whose genomic gap is not intron-sized (an indel vs the reference)."""
    merged: list[dict] = []
    for b in blocks:
        if merged:
            a = merged[-1]
            extra_genomic = (b["ss"] - a["se"] - 1) - (b["qs"] - a["qe"] - 1)
            if extra_genomic < MIN_INTRON:
                merged[-1] = {**a, "qe": b["qe"], "se": b["se"], "hi": b["hi"], "bits": a["bits"] + b["bits"]}
                continue
        merged.append(dict(b))
    return merged


def _refine(q: str, L: str, a: dict, b: dict) -> tuple[int, int, int, int | None, str]:
    """Place the junction between blocks a and b (locus-oriented, 1-based).

    Returns (pos, lo, hi, intron_len, signal).
    """
    da = a["se"] - a["qe"]          # diagonal of block a at its 3' end
    db = b["ss"] - b["qs"]          # diagonal of block b at its 5' end
    if b["qs"] - a["qe"] - 1 > SPLICE_SEARCH:
        # A stretch of mRNA between the blocks did not align: most likely a
        # short exon the seed missed.  The junction(s) lie somewhere inside.
        lo, hi = a["qe"], b["qs"] - 1
        return (lo + hi) // 2, lo, hi, None, "unresolved"
    lo_k = max(a["qs"] + 1, min(a["qe"], b["qs"] - 1) - SPLICE_SEARCH)
    hi_k = min(b["qe"] - 1, max(a["qe"], b["qs"] - 1) + SPLICE_SEARCH)
    valid: list[tuple[int, str, int]] = []
    for k in range(lo_k, hi_k + 1):
        # exon a would end at query k / locus k+da; exon b would start at k+1 / k+1+db
        if k > a["qe"] and q[a["qe"]:k] != L[a["qe"] + da:k + da]:
            continue
        if k + 1 < b["qs"] and q[k:b["qs"] - 1] != L[k + db:b["qs"] - 1 + db]:
            continue
        g_end, g_start = k + da, k + 1 + db
        intron = g_start - g_end - 1
        if intron < MIN_INTRON:
            continue
        donor = L[g_end:g_end + 2]
        acceptor = L[g_start - 3:g_start - 1]
        sig = next((name for d, ac, name in SIGNALS if donor == d and acceptor == ac), "non-canonical")
        valid.append((k, sig, intron))
    if not valid:
        k = (a["qe"] + b["qs"] - 1) // 2
        return k, min(a["qe"], b["qs"] - 1), max(a["qe"], b["qs"] - 1), None, "unresolved"
    for _, _, name in SIGNALS:
        hits = [v for v in valid if v[1] == name]
        if hits:
            ks = [v[0] for v in hits]
            return ks[0], min(ks), max(ks), hits[0][2], name
    ks = [v[0] for v in valid]
    return ks[0], min(ks), max(ks), valid[0][2], "non-canonical"


def _from_cache(target: Target, data: dict) -> None:
    target.locus = data["locus"]
    target.alt_loci = data["alt_loci"]
    target.exons = [Exon(**e) for e in data["exons"]]
    target.junctions = [Junction(**j) for j in data["junctions"]]
    target.exon_map_status = data["status"]
    target.notes += data.get("notes", [])


def map_exons(target: Target, cfg: dict, genome_db: Path, cache_dir: Path) -> None:
    ecfg = cfg["exons"]
    cache = cache_dir / f"exons_v{CACHE_VERSION}_{target.base_accession}_{target.seq_hash}_{ecfg['min_identity']}.json"
    if cache.exists():
        _from_cache(target, json.loads(cache.read_text(encoding="utf-8")))
        return
    bcfg = cfg["blast"]
    blastn = blasttools.find_exe("blastn", bcfg["bin_dir"])
    blastdbcmd = blasttools.find_exe("blastdbcmd", bcfg["bin_dir"])
    threads = cfg["run"]["threads"]
    notes: list[str] = []
    with tempfile.TemporaryDirectory(prefix="rtqpcr_exons_") as tmp:
        work = Path(tmp)
        locus, alts = _find_locus(target, blastn, genome_db, ecfg["min_identity"], threads, work)
        if locus is None:
            target.exon_map_status = "no genomic hit"
            target.notes.append("mRNA did not align to the genome; exon junctions unknown")
            return
        g0 = max(1, locus["start"] - LOCUS_PAD)
        g1 = locus["end"] + LOCUS_PAD
        strand = "minus" if locus["strand"] == "-" else "plus"
        L = blasttools.fetch_ranges(blastdbcmd, genome_db, [(locus["chrom"], g0, g1, strand)], work)[0]
        g1 = g0 + len(L) - 1   # clipped at the chromosome end
        locus_fa = work / "locus.fa"
        locus_fa.write_text(f">locus\n{L}\n", encoding="ascii")
        # Ungapped on purpose: with gaps allowed, blastn builds low-identity
        # alignments that bridge several introns and then discards the exon
        # HSPs lying inside them (KIT lost exons 17 and 18 this way).  Indels
        # versus the reference split a block in two; _merge_indels rejoins it.
        out = blasttools.run([
            blastn, "-task", "blastn", "-word_size", "11", "-ungapped",
            "-query", str(target.fasta), "-subject", str(locus_fa),
            "-outfmt", "6 sacc qstart qend sstart send pident bitscore",
            "-perc_identity", "90", "-evalue", "1e-4", "-strand", "plus",
        ])
    blocks = _merge_indels(_chain([h for h in _parse(out) if not h["minus"]], descending_subject=False))
    if not blocks:
        target.exon_map_status = "failed: no alignment to the locus"
        return
    q = target.seq

    def to_genome(i: int) -> int:   # locus-oriented 1-based -> chromosome coordinate
        return g0 + i - 1 if strand == "plus" else g1 - i + 1

    junctions: list[Junction] = []
    for n, (a, b) in enumerate(zip(blocks, blocks[1:]), start=1):
        pos, lo, hi, intron, sig = _refine(q, L, a, b)
        junctions.append(Junction(number=n, pos=pos, lo=lo, hi=hi, intron_len=intron, signal=sig))
    if blocks[0]["qs"] > 20:
        notes.append(f"first {blocks[0]['qs'] - 1} nt of the mRNA do not align to the locus")
    if target.length - blocks[-1]["qe"] > 30:
        notes.append(f"last {target.length - blocks[-1]['qe']} nt of the mRNA do not align to the locus (poly-A or unplaced exon)")
    bounds = [0] + [j.pos for j in junctions] + [target.length]
    exons = []
    for i in range(len(bounds) - 1):
        s, e = bounds[i] + 1, bounds[i + 1]
        blk = blocks[i]
        gs = to_genome(s + blk["ss"] - blk["qs"])
        ge = to_genome(e + blk["se"] - blk["qe"])
        exons.append(Exon(number=i + 1, start=s, end=e, chrom=locus["chrom"],
                          g_start=min(gs, ge), g_end=max(gs, ge)))
    ambiguous = [j for j in junctions if j.signal in ("unresolved", "non-canonical") or j.hi > j.lo]
    if ambiguous:
        notes.append(f"{len(ambiguous)} junction(s) placed with uncertainty: "
                     + ", ".join(f"J{j.number} {j.lo}-{j.hi} ({j.signal})" for j in ambiguous))
    for alt in alts:
        notes.append(f"also aligns to {alt['chrom']}:{alt['start']}-{alt['end']} "
                     f"({alt['coverage']:.0%} of the mRNA, {alt['n_blocks']} block(s)); "
                     "a pseudogene or paralogue gDNA could amplify from")
    locus_out = {"chrom": locus["chrom"], "strand": locus["strand"],
                 "start": locus["start"], "end": locus["end"]}
    status = "mapped"
    data = {
        "locus": locus_out, "alt_loci": alts, "status": status, "notes": notes,
        "exons": [e.__dict__ for e in exons], "junctions": [j.__dict__ for j in junctions],
    }
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(data, indent=1), encoding="utf-8")
    _from_cache(target, data)
