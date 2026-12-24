"""The pre-mRNA of a target, and which of its bases primers may use.

rtqpcr_designer maps each mRNA's exons onto GRCh38.  The pre-mRNA is the
genomic sequence from the first to the last exon base, on the gene's strand.
All primer coordinates in this package are 1-based positions on it, so a
position is also the distance the polymerase has travelled from the start.

Two kinds of intron base are closed to primers:

* repeats.  Introns are full of Alu and L1 copies; a primer in one would prime
  all over the genome.  Found by aligning the window to the genome and
  counting copies.
* bases that some RefSeq transcript keeps (retained introns, alternative
  splice donors, overlapping genes).  A primer there could detect a mature RNA.
"""

from __future__ import annotations

import hashlib
import json
import logging
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path

from rtqpcr_designer import blasttools
from rtqpcr_designer.specificity import _subject_id
from rtqpcr_designer.targets import Target

log = logging.getLogger(__name__)

CACHE_VERSION = 2
SPLICE_DONORS = ("GT", "GC", "AT")
MIN_RETAINED = 20      # shorter transcript overlaps past a donor are chance matches to the next exon


@dataclass
class IntronSite:
    """Exon n and the intron after it, in pre-mRNA coordinates."""
    number: int
    exon_start: int
    boundary: int          # last base of exon n; the intron starts at boundary + 1
    intron_end: int
    tx_end: int            # position of `boundary` on the spliced mRNA
    blocked: set[int] = field(default_factory=set)     # bases closed to primers
    retained_in: list[str] = field(default_factory=list)
    n_repeat: int = 0

    @property
    def intron_len(self) -> int:
        return self.intron_end - self.boundary


@dataclass
class PreTarget:
    mrna: Target           # the spliced transcript, as rtqpcr_designer sees it
    pre: Target            # same gene, seq = pre-mRNA; no junctions (its coordinates differ)
    sites: list[IntronSite]
    g_start: int
    g_end: int
    exon_pos: list[tuple[int, int]]     # exon n-1 -> (start, end) on the pre-mRNA

    @property
    def key(self) -> str:
        return self.pre.key

    def to_genome(self, pos: int) -> int:
        return self.g_start + pos - 1 if self.pre.locus["strand"] == "+" else self.g_end - pos + 1


def exon_positions(exons, g_start: int, g_end: int, strand: str) -> list[tuple[int, int]]:
    """Exon (start, end) pairs on the pre-mRNA from their chromosome coordinates."""
    if strand == "+":
        return [(e.g_start - g_start + 1, e.g_end - g_start + 1) for e in exons]
    return [(g_end - e.g_end + 1, g_end - e.g_start + 1) for e in exons]


def build_pretarget(t: Target, cfg: dict, genome_db: Path, wanted: list[int] | None = None) -> PreTarget | None:
    """Fetch the pre-mRNA and list its usable introns; None if the gene has none."""
    if t.exon_map_status != "mapped" or not t.junctions:
        log.warning("%s: no introns to design in (exon map: %s, %d exon(s))", t.key, t.exon_map_status, len(t.exons))
        return None
    g0, g1 = min(e.g_start for e in t.exons), max(e.g_end for e in t.exons)
    strand = t.locus["strand"]
    exe = blasttools.find_exe("blastdbcmd", cfg["blast"]["bin_dir"])
    with tempfile.TemporaryDirectory(prefix="premrna_") as tmp:
        seq = blasttools.fetch_ranges(exe, genome_db, [(t.locus["chrom"], g0, g1, "minus" if strand == "-" else "plus")],
                                      Path(tmp))[0]
    pos = exon_positions(t.exons, g0, g1, strand)
    notes = list(t.notes)
    sites = []
    for j in t.junctions:
        (xs, xe), (nxt, _) = pos[j.number - 1], pos[j.number]
        donor = seq[xe:xe + 2]
        exon_ok = seq[max(xs, xe - 19) - 1:xe] == t.seq[max(t.exons[j.number - 1].start, j.pos - 19) - 1:j.pos]
        # The assay is defined by this boundary, so a boundary that is a guess is not used.
        if j.lo != j.hi or j.signal == "unresolved" or donor not in SPLICE_DONORS or not exon_ok:
            notes.append(f"intron {j.number} skipped: splice donor not placed exactly ({j.signal}, {donor})")
            continue
        sites.append(IntronSite(number=j.number, exon_start=xs, boundary=xe, intron_end=nxt - 1, tx_end=j.pos))
    if wanted:
        missing = sorted(set(wanted) - {s.number for s in sites})
        if missing:
            notes.append(f"requested intron(s) {missing} not available")
        sites = [s for s in sites if s.number in wanted]
    # t.locus is a first-pass range that can miss a short first exon (HRAS); use the exact one.
    pre = replace(t, seq=seq, name=f"{t.name}_premRNA", junctions=[], notes=notes, cds=None, cds_source="",
                  locus={**t.locus, "start": g0, "end": g1})
    return PreTarget(mrna=t, pre=pre, sites=sites, g_start=g0, g_end=g1, exon_pos=pos)


# ---------------------------------------------------------------------------
# Closed bases
# ---------------------------------------------------------------------------

def window(site: IntronSite, cfg: dict) -> tuple[int, int]:
    """The stretch any design at this intron could touch, boundary or fully intronic."""
    d = cfg["design"]
    reach = max(d["amplicon"]["max"], cfg["premrna"]["intronic_window"]) + d["rt_gap"]["max"] + d["rt_primer"]["size"]["max"]
    return max(site.exon_start, site.boundary - d["amplicon"]["max"]), min(site.intron_end, site.boundary + reach)


def _blast(cfg: dict, db: Path, fasta: Path, args: list[str]) -> list[list[str]]:
    blastn = blasttools.find_exe("blastn", cfg["blast"]["bin_dir"])
    out = blasttools.run([blastn, "-query", str(fasta), "-db", str(db), "-num_threads", str(cfg["run"]["threads"]),
                          "-outfmt", "6 qseqid sseqid qstart qend sstart send", *args])
    return [line.split("\t") for line in out.splitlines() if line.strip()]


def repeat_positions(hits: list[tuple[int, int]], min_copies: int) -> set[int]:
    """Window positions covered by at least ``min_copies`` genomic alignments."""
    delta: dict[int, int] = {}
    for s, e in hits:
        delta[s] = delta.get(s, 0) + 1
        delta[e + 1] = delta.get(e + 1, 0) - 1
    out, depth, points = set(), 0, sorted(delta)
    for a, b in zip(points, points[1:]):
        depth += delta[a]
        if depth >= min_copies:
            out.update(range(a, b))
    return out


def close_bases(pts: list[PreTarget], cfg: dict, genome_db: Path, tx_db: Path, cache_dir: Path,
                transcripts: dict[str, list[str]]) -> None:
    """Fill in ``blocked`` for every site (two BLAST runs for the whole set, cached).

    Any RefSeq transcript closes the bases it shares; only the gene's own
    (``transcripts``) are named, since other genes mostly share a repeat.
    """
    records = []
    for pt in pts:
        for s in pt.sites:
            lo, hi = window(s, cfg)
            records.append((pt, s, lo, pt.pre.seq[lo - 1:hi]))
    if not records:
        return
    blob = "".join(f">w{i}\n{seq}\n" for i, (*_, seq) in enumerate(records))
    sig = hashlib.sha256(f"{CACHE_VERSION}|{genome_db}|{tx_db}|{blob}".encode()).hexdigest()[:16]
    cache = cache_dir / f"windows_{sig}.json"
    if cache.exists():
        data = json.loads(cache.read_text(encoding="utf-8"))
    else:
        log.info("aligning %d exon-intron window(s) to the genome and RefSeq (repeats, retained introns)", len(records))
        with tempfile.TemporaryDirectory(prefix="premrna_") as tmp:
            fa = Path(tmp) / "windows.fa"
            fa.write_text(blob, encoding="ascii")
            data = {
                # Long exact seeds, no gapped extension: only a handful of copies needs finding, and
                # extending the ~1M Alu copies in full took 8 min instead of 40 s. Rarer repeats
                # that slip through are caught by the specificity screen.
                "genome": _blast(cfg, genome_db, fa, ["-task", "megablast", "-word_size", "28", "-ungapped",
                                                      "-perc_identity", "80", "-evalue", "1e-5", "-dust", "yes",
                                                      "-max_target_seqs", "500", "-max_hsps", "50"]),
                "tx": _blast(cfg, tx_db, fa, ["-task", "megablast", "-perc_identity", "98", "-evalue", "1e-3",
                                              "-dust", "no", "-max_target_seqs", "500"]),
            }
        cache.write_text(json.dumps(data), encoding="utf-8")
    genome: dict[int, list] = {}
    tx: dict[int, list] = {}
    for store, name in ((genome, "genome"), (tx, "tx")):
        for q, subj, qs, qe, ss, se in data[name]:
            store.setdefault(int(q[1:]), []).append((subj, int(qs), int(qe)))
    for i, (pt, s, lo, seq) in enumerate(records):
        shift = lo - 1
        # The window's own locus is one copy, so N copies means N - 1 elsewhere.
        rep = {p + shift for p in repeat_positions([(a, b) for _, a, b in genome.get(i, [])],
                                                   cfg["premrna"]["repeat_min_copies"])}
        s.n_repeat = len(rep)
        s.blocked = set(rep)
        retained, own = set(), set(transcripts.get(pt.pre.gene, []))
        for subj, a, b in tx.get(i, []):
            first, last = max(a + shift, s.boundary + 1), b + shift
            if last - first + 1 < MIN_RETAINED:
                continue
            s.blocked.update(range(first, last + 1))
            if _subject_id(subj) in own:
                retained.add(_subject_id(subj))
        s.retained_in = sorted(retained)
