"""BLAST specificity screen and in-silico PCR against the local human database.

A primer only matters at a site it can prime from, so every BLAST hit is
reduced to one question: could the primer extend here?  A site is *primable*
when the primer matches it over its full length with few mismatches (gaps
count as mismatches), at most ``max_3prime_mismatches`` of them in the last
``three_prime_window`` bases.

How few is set by chance, not by habit.  A 20-mer has ~1,800 sites in the
human genome with <= 4 mismatches (<= 1 in the last 5 bases), ~160 with <= 3
and ~10 with <= 2.  Two primers with 1,800 sites each meet within 2 kb, facing
each other, by chance in almost every pair, so a <= 4-mismatch rule
(Primer-BLAST's) would fail nearly everything on noise.  Hence two tiers:

* ``fail_max_mismatches`` (2): an off-target product from such sites fails
  the set.  Chance level ~1e-4 per pair, so what is found is real (paralogues,
  pseudogenes, repeats).
* ``warn_max_mismatches`` (3): products are reported and flagged
  ``WEAK_OFFTARGET``; roughly 5% of sets get one by chance.

Partial alignments are judged over the whole primer, not just the aligned
part:

* BLAST stops an alignment where extending it would lower the score, so with
  +1/-1 scoring every unaligned flank of length u holds at least ceil(u/2)
  mismatches.  That lower bound rejects most chance hits outright.
* If the hit passes even when every unaligned base is counted as a mismatch,
  it is primable.
* Hits in between are resolved exactly by fetching the flanking subject bases
  with blastdbcmd.

A PCR product is then any pair of primable sites, one on each strand, facing
each other within ``max_product`` bp, from any combination of the reaction's
primers (fw+rv, but also fw+fw or rv+rv).

Sensitivity: BLAST only finds a site if it shares an exact ``word_size``-nt
stretch with the primer.  At the default of 11 a site with three or more
evenly spread mismatches can escape detection; such sites prime poorly, and
word size 7 (Primer-BLAST's) is roughly ten times slower on a local genome.
"""

from __future__ import annotations

import hashlib
import json
import logging
import math
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path

from . import blasttools
from .targets import Target, gene_symbol_from_title

log = logging.getLogger(__name__)

OUTFMT = "6 qseqid sseqid stitle qlen slen qstart qend sstart send qseq sseq"
CACHE_VERSION = 2
GDNA_LOCUS_PAD = 10_000


@dataclass
class Site:
    subject: str
    kind: str        # tx | genome
    gene: str        # gene symbol for transcripts
    title: str
    strand: str      # '+': primer has the subject's sequence (extends to higher coords)
    five: int        # subject coordinate of the primer's 5' end
    three: int       # subject coordinate of the primer's 3' end
    mm: int
    mm3: int


def _subject_id(sseqid: str) -> str:
    # 'ref|NM_004985.5|' -> 'NM_004985.5'; genome contigs come through bare ('chr12')
    parts = [p for p in sseqid.split("|") if p]
    return parts[1] if len(parts) >= 2 and parts[0] in ("ref", "gb", "emb", "dbj", "lcl") else parts[-1]


def _is_transcript(subject: str) -> bool:
    return len(subject) > 3 and subject[2] == "_" and subject[:2] in ("NM", "NR", "XM", "XR")


class SpecificityScreen:
    def __init__(self, cfg: dict, db: Path, cache_dir: Path):
        b = cfg["blast"]
        self.cfg = b
        self.threads = cfg["run"]["threads"]
        self.db = db
        self.blastn = blasttools.find_exe("blastn", b["bin_dir"])
        self.blastdbcmd = blasttools.find_exe("blastdbcmd", b["bin_dir"])
        if not blasttools.db_exists(db):
            raise blasttools.BlastUnavailable(f"BLAST database not found: {db}")
        stamp = ""
        for ext in (".nal", ".nsq", ".00.nsq"):
            p = Path(f"{db}{ext}")
            if p.exists():
                stamp = f"{p.stat().st_size}:{int(p.stat().st_mtime)}"
                break
        sig = "|".join(map(str, [
            CACHE_VERSION, db.resolve(), stamp, b["word_size"], b["warn_max_mismatches"],
            b["three_prime_window"], b["max_3prime_mismatches"],
        ]))
        self.cache_path = cache_dir / f"blast_sites_{hashlib.sha256(sig.encode()).hexdigest()[:16]}.json"
        self._cache: dict[str, list[dict]] = {}
        if self.cache_path.exists():
            try:
                self._cache = json.loads(self.cache_path.read_text(encoding="utf-8"))
            except Exception as exc:  # a corrupt cache is only a speed loss
                log.warning("ignoring unreadable BLAST cache %s (%s)", self.cache_path.name, exc)
        self.n_blasted = 0

    # -- screening ---------------------------------------------------------

    def screen(self, seqs: list[str]) -> None:
        todo = sorted({s for s in seqs if s not in self._cache})
        if not todo:
            return
        log.info("BLAST: %d new primer(s) against %s", len(todo), self.db.name)
        with tempfile.TemporaryDirectory(prefix="rtqpcr_blast_") as tmp:
            work = Path(tmp)
            qfile = work / "queries.fa"
            qfile.write_text("".join(f">q{i}\n{s}\n" for i, s in enumerate(todo)), encoding="ascii")
            sites, pending = self._run_blast(qfile, todo)
            self._resolve(pending, sites, todo, work)
        for i, s in enumerate(todo):
            self._cache[s] = [asdict(x) for x in sites.get(i, [])]
        self.n_blasted += len(todo)
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        self.cache_path.write_text(json.dumps(self._cache), encoding="utf-8")

    def _run_blast(self, qfile: Path, todo: list[str]):
        b = self.cfg
        maxmm, w, max3 = b["warn_max_mismatches"], b["three_prime_window"], b["max_3prime_mismatches"]
        # A site with m mismatches over an L-nt primer scores >= L - 2m under
        # +1/-1 scoring, so that raw-score floor loses nothing primable while
        # discarding most chance alignments before they are written out (a
        # loose e-value instead made one round take 11 min, not ~1.5).
        min_score = max(8, min(len(s) for s in todo) - 2 * maxmm)
        cmd = [
            self.blastn, "-task", "blastn-short", "-query", str(qfile), "-db", str(self.db),
            "-outfmt", OUTFMT, "-word_size", str(b["word_size"]),
            # +1/-1 scoring lets alignments run through mismatches to the primer
            # ends, so the unaligned remainder is informative (see module doc).
            "-reward", "1", "-penalty", "-1", "-gapopen", "3", "-gapextend", "2",
            "-evalue", "1e6", "-min_raw_gapped_score", str(min_score),
            "-dust", "no", "-soft_masking", "false",
            "-max_target_seqs", "5000", "-num_threads", str(self.threads),
        ]
        sites: dict[int, list[Site]] = {}
        pending: list[tuple[int, dict]] = []
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        n_lines = 0
        for line in proc.stdout:
            n_lines += 1
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            qi = int(f[0][1:])
            qlen, slen, qs, qe, ss, se = (int(x) for x in f[3:9])
            qseq, sseq = f[9].upper(), f[10].upper()
            # mismatch / gap positions along the query
            mm_pos = []
            qpos = qs - 1
            for a, c in zip(qseq, sseq):
                if a != "-":
                    qpos += 1
                if a != c:
                    mm_pos.append(max(qpos, qs))
            win_start = qlen - w + 1
            mm_al = len(mm_pos)
            mm3_al = sum(1 for p in mm_pos if p >= win_start)
            u5, u3 = qs - 1, qlen - qe
            opt = mm_al + math.ceil(u5 / 2) + math.ceil(u3 / 2)
            u3_in_win = min(u3, w)
            opt3 = mm3_al + max(0, math.ceil(u3 / 2) - (u3 - u3_in_win))
            if opt > maxmm or opt3 > max3:
                continue
            pess, pess3 = mm_al + u5 + u3, mm3_al + u3_in_win
            subject = _subject_id(f[1])
            plus = ss <= se
            five = ss - u5 if plus else ss + u5
            three = se + u3 if plus else se - u3
            kind = "tx" if _is_transcript(subject) else "genome"
            title = f[2] if kind == "tx" else ""
            site = Site(subject=subject, kind=kind, gene=gene_symbol_from_title(title) if title else "",
                        title=title[:160], strand="+" if plus else "-", five=five, three=three,
                        mm=pess, mm3=pess3)
            if pess <= maxmm and pess3 <= max3:
                sites.setdefault(qi, []).append(site)
            else:
                pending.append((qi, {"site": site, "u5": u5, "u3": u3, "mm_al": mm_al,
                                     "mm3_al": mm3_al, "slen": slen, "qs": qs, "qe": qe}))
        err = proc.stderr.read()
        if proc.wait() != 0:
            raise RuntimeError(f"blastn failed: {err.strip()[:500]}")
        log.info("BLAST: %d alignments parsed, %d primable, %d resolved by sequence lookup",
                 n_lines, sum(len(v) for v in sites.values()), len(pending))
        return sites, pending

    def _resolve(self, pending, sites, todo, work: Path) -> None:
        """Count mismatches in the unaligned flanks exactly, from the subject sequence."""
        b = self.cfg
        maxmm, w, max3 = b["warn_max_mismatches"], b["three_prime_window"], b["max_3prime_mismatches"]
        entries, keep = [], []
        for qi, p in pending:
            st = p["site"]
            lo, hi = sorted((st.five, st.three))
            if lo < 1 or hi > p["slen"]:
                continue   # primer would overhang the subject end: it cannot prime there fully
            entries.append((st.subject, lo, hi, "plus" if st.strand == "+" else "minus"))
            keep.append((qi, p))
        CHUNK = 5000
        for c in range(0, len(entries), CHUNK):
            seqs = blasttools.fetch_ranges(self.blastdbcmd, self.db, entries[c:c + CHUNK], work)
            for (qi, p), subj in zip(keep[c:c + CHUNK], seqs):
                primer = todo[qi]
                qlen, u5, u3 = len(primer), p["u5"], p["u3"]
                f5 = sum(1 for a, s in zip(primer[:u5], subj[:u5]) if a != s)
                tail_p, tail_s = primer[qlen - u3:], subj[len(subj) - u3:] if u3 else ""
                f3_pos = [qlen - u3 + 1 + i for i, (a, s) in enumerate(zip(tail_p, tail_s)) if a != s]
                total = p["mm_al"] + f5 + len(f3_pos)
                mm3 = p["mm3_al"] + sum(1 for x in f3_pos if x >= qlen - w + 1)
                if total <= maxmm and mm3 <= max3:
                    st = p["site"]
                    st.mm, st.mm3 = total, mm3
                    sites.setdefault(qi, []).append(st)

    def sites(self, seq: str, max_mm: int | None = None) -> list[Site]:
        out = [Site(**d) for d in self._cache.get(seq, [])]
        return out if max_mm is None else [s for s in out if s.mm <= max_mm]


# ---------------------------------------------------------------------------
# In-silico PCR and classification
# ---------------------------------------------------------------------------

def find_products(primers: list[tuple[str, list[Site]]], max_product: int, fail_mm: int) -> list[dict]:
    """All products between facing primable sites of the given primers on the same subject.

    ``tier`` is 'strong' when both sites are within ``fail_mm`` mismatches,
    else 'weak'.
    """
    by_subj: dict[str, dict[str, list[tuple[str, Site]]]] = {}
    for label, sites in primers:
        for s in sites:
            by_subj.setdefault(s.subject, {"+": [], "-": []})[s.strand].append((label, s))
    out = []
    for subj, d in by_subj.items():
        for lp, p in d["+"]:
            for lm, m in d["-"]:
                size = m.five - p.five + 1
                if size < 1 or size > max_product or p.three >= m.five or m.three <= p.five:
                    continue
                out.append({
                    "subject": subj, "kind": p.kind, "gene": p.gene or m.gene, "title": p.title or m.title,
                    "primers": f"{lp}+{lm}", "start": p.five, "end": m.five, "size": size,
                    "mismatches": f"{p.mm}/{m.mm}",
                    "tier": "strong" if max(p.mm, m.mm) <= fail_mm else "weak",
                })
    return out


def classify_product(prod: dict, target: Target) -> str:
    if prod["kind"] == "tx":
        if prod["subject"].split(".")[0] == target.base_accession:
            return "target"
        if prod["gene"] == target.gene:
            return "isoform"
        if "readthrough" in prod["title"].lower() and target.gene in prod["title"]:
            return "readthrough"
        return "off_target_tx"
    loc = target.locus
    if loc is None:
        return "gdna_unknown"
    if prod["subject"] == loc["chrom"] and loc["start"] - GDNA_LOCUS_PAD <= prod["start"] <= loc["end"] + GDNA_LOCUS_PAD:
        return "gdna_target"
    return "off_target_gdna"


def evaluate_set(s, target: Target, screen: SpecificityScreen, cfg: dict) -> None:
    """Attach specificity results to a DesignSet and decide pass/fail."""
    b = cfg["blast"]
    maxp, fail_mm = b["max_product"], b["fail_max_mismatches"]
    sp: dict = {"products": [], "isoforms": [], "rt_offtarget": [], "rt_isoforms": []}
    fails, warns = [], []
    if s.pair is not None:
        fw, rv = s.pair.fw, s.pair.rv
        prods = find_products([("fw", screen.sites(fw.seq)), ("rv", screen.sites(rv.seq))], maxp, fail_mm)
        for p in prods:
            p["class"] = classify_product(p, target)
        sp["products"] = prods
        on_tx = [p for p in prods if p["class"] in ("target", "isoform")]
        sp["isoforms"] = sorted({f"{p['subject']}:{p['size']}" for p in on_tx})
        off = [p for p in prods if p["class"] in ("off_target_tx", "off_target_gdna")]
        strong = [p for p in off if p["tier"] == "strong"]
        weak = [p for p in off if p["tier"] == "weak"]
        if strong:
            names = sorted({p["gene"] or p["subject"] for p in strong})
            fails.append(f"OFFTARGET_PRODUCT({len(strong)}: {', '.join(names[:5])})")
        if weak:
            names = sorted({p["gene"] or p["subject"] for p in weak})
            warns.append(f"WEAK_OFFTARGET({len(weak)}: {', '.join(names[:3])})")
        if not any(p["class"] == "target" and p["size"] == s.pair.size for p in prods):
            warns.append("TARGET_NOT_DETECTED")
        sizes = sorted({p["size"] for p in on_tx if p["size"] != s.pair.size})
        if sizes:
            warns.append(f"ISOFORM_SIZE({','.join(map(str, sizes[:4]))} bp)")
        gd = sorted({p["size"] for p in prods if p["class"] in ("gdna_target", "gdna_unknown")})
        if gd:
            warns.append(f"GDNA_PRODUCT({gd[0]} bp)")
        if any(p["class"] == "readthrough" for p in prods):
            warns.append("READTHROUGH_PRODUCT")
    if s.rt is not None:
        rt_sites = [x for x in screen.sites(s.rt.seq) if x.kind == "tx" and x.strand == "-"]
        own = [x for x in rt_sites if x.gene == target.gene or x.subject.split(".")[0] == target.base_accession]
        other = [x for x in rt_sites if x not in own and x.mm <= fail_mm]
        sp["rt_offtarget"] = sorted({f"{x.gene or x.subject}({x.mm}mm)" for x in other})
        if other:
            warns.append(f"RT_OFFTARGET_SITES({len(other)})")
        if not any(x.subject.split(".")[0] == target.base_accession for x in own):
            warns.append("RT_TARGET_NOT_DETECTED")
        if s.pair is not None:
            # isoforms where the RT primer sits downstream of the qPCR product,
            # i.e. where the set as a whole detects the transcript
            cov = []
            for p in sp["products"]:
                if p["class"] not in ("target", "isoform"):
                    continue
                if any(x.subject == p["subject"] and x.three > p["end"] for x in own):
                    cov.append(f"{p['subject']}:{p['size']}")
            sp["rt_isoforms"] = sorted(set(cov))
    s.specificity = sp
    s.warnings += warns
    if fails:
        s.warnings += fails
        s.blast_status = "fail"
    else:
        s.blast_status = "pass"
