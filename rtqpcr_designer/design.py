"""Candidate generation, QC and ranking for RT primers, qPCR pairs and linked sets.

primer3 is used to pick single oligos (left primers, right primers, RT
primers) rather than pairs.  Pairing is done here so that exon-junction
placement, CDS position and the RT-primer geometry can be ranked on directly:
primer3's own pair search optimises only its penalty, so pairs that span a
junction would rarely surface from it.

Coordinates are 1-based inclusive on the sense strand (see seqtools).
"""

from __future__ import annotations

import bisect
import logging
from dataclasses import dataclass, field

import primer3

from . import seqtools
from .targets import Junction, Target
from .thermo import Thermo

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class Oligo:
    seq: str
    start: int
    end: int
    role: str                 # fw | rv | rt
    tm: float
    gc: float
    penalty: float
    end_dg: float             # dG of the 3'-terminal pentamer duplex (kcal/mol, negative)
    hairpin_tm: float = 0.0
    hairpin_dg: float = 0.0
    self_tm: float = 0.0
    self_dg: float = 0.0
    self3_tm: float = 0.0
    self3_dg: float = 0.0
    junction: str = ""        # e.g. "J3" when the oligo spans junction 3
    warnings: list[str] = field(default_factory=list)
    checked: bool = False

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def strand(self) -> str:
        return "+" if self.role == "fw" else "-"


@dataclass
class Pair:
    fw: Oligo
    rv: Oligo
    size: int
    amplicon: str
    tm_diff: float
    cds_tier: int
    cds_label: str
    junction_tier: int
    junction_label: str
    gdna_size: int | None
    penalty: float
    het: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    checked: bool = False
    failed: str = ""

    @property
    def start(self) -> int:
        return self.fw.start

    @property
    def end(self) -> int:
        return self.rv.end


@dataclass
class DesignSet:
    """One deliverable option: a linked RT + qPCR set, a qPCR pair, or an RT primer."""
    target: str
    kind: str                 # linked | qpcr | rt
    pair: Pair | None = None
    rt: Oligo | None = None
    gap: int | None = None
    cross: dict = field(default_factory=dict)    # rt_fw / rt_rv dimer results
    warnings: list[str] = field(default_factory=list)
    penalty: float = 0.0
    specificity: dict = field(default_factory=dict)
    blast_status: str = "not checked"            # pass | fail | not checked
    rank: int = 0
    pool_flags: list[str] = field(default_factory=list)

    @property
    def oligos(self) -> list[Oligo]:
        out = []
        if self.rt is not None:
            out.append(self.rt)
        if self.pair is not None:
            out += [self.pair.fw, self.pair.rv]
        return out

    @property
    def cds_tier(self) -> int:
        return self.pair.cds_tier if self.pair else 0

    @property
    def junction_tier(self) -> int:
        return self.pair.junction_tier if self.pair else 0

    @property
    def anchor(self) -> int:
        """Position used to keep options apart (amplicon start, or RT site for RT-only sets)."""
        return self.pair.start if self.pair else self.rt.start

    @property
    def cdna_length(self) -> int | None:
        return self.rt.end if self.rt else None

    def all_warnings(self) -> list[str]:
        w = list(self.warnings)
        for o in self.oligos:
            w += [f"{o.role}:{x}" for x in o.warnings]
        if self.pair:
            w += self.pair.warnings
        return w + self.pool_flags

    def key(self) -> str:
        return "|".join(o.seq for o in self.oligos)


# ---------------------------------------------------------------------------
# primer3 single-oligo picking
# ---------------------------------------------------------------------------

def pick_oligos(target: Target, role: str, pcfg: dict, qc: dict, thermo: Thermo,
                region: tuple[int, int] | None, n_return: int) -> tuple[list[Oligo], str]:
    """Run primer3 for one side ('fw' = left, 'rv'/'rt' = right). Returns oligos and primer3's explain string."""
    left = role == "fw"
    g = {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1 if left else 0,
        "PRIMER_PICK_RIGHT_PRIMER": 0 if left else 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_NUM_RETURN": n_return,
        "PRIMER_OPT_SIZE": pcfg["size"]["opt"],
        "PRIMER_MIN_SIZE": pcfg["size"]["min"],
        "PRIMER_MAX_SIZE": pcfg["size"]["max"],
        "PRIMER_OPT_TM": pcfg["tm"]["opt"],
        "PRIMER_MIN_TM": pcfg["tm"]["min"],
        "PRIMER_MAX_TM": pcfg["tm"]["max"],
        "PRIMER_OPT_GC_PERCENT": pcfg["gc"]["opt"],
        "PRIMER_MIN_GC": pcfg["gc"]["min"],
        "PRIMER_MAX_GC": pcfg["gc"]["max"],
        "PRIMER_MAX_POLY_X": pcfg["max_poly_x"],
        "PRIMER_MAX_END_GC": pcfg["max_end_gc"],
        "PRIMER_MAX_END_STABILITY": 9.0,
        "PRIMER_MAX_NS_ACCEPTED": 0,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_SELF_ANY_TH": qc["structure_tm_fail"],
        "PRIMER_MAX_SELF_END_TH": qc["structure_tm_fail"],
        "PRIMER_MAX_HAIRPIN_TH": qc["structure_tm_fail"],
        "PRIMER_EXPLAIN_FLAG": 1,
        **thermo.primer3_args(),
    }
    s = {"SEQUENCE_ID": target.key, "SEQUENCE_TEMPLATE": target.seq}
    if region:
        s["SEQUENCE_INCLUDED_REGION"] = [region[0] - 1, region[1] - region[0] + 1]
    res = primer3.bindings.design_primers(s, g)
    side = "LEFT" if left else "RIGHT"
    out = []
    for i in range(res.get(f"PRIMER_{side}_NUM_RETURNED", 0)):
        p = f"PRIMER_{side}_{i}"
        pos, ln = res[p]
        if left:
            start, end = pos + 1, pos + ln
        else:
            start, end = pos - ln + 2, pos + 1
        out.append(Oligo(
            seq=res[f"{p}_SEQUENCE"], start=start, end=end, role=role,
            tm=round(res[f"{p}_TM"], 2), gc=round(res[f"{p}_GC_PERCENT"], 1),
            penalty=round(res[f"{p}_PENALTY"], 3), end_dg=-round(res[f"{p}_END_STABILITY"], 2),
        ))
    return out, res.get(f"PRIMER_{side}_EXPLAIN", "")


def check_oligo(o: Oligo, thermo: Thermo, qc: dict) -> None:
    """Secondary structure + sequence-composition warnings for one oligo (idempotent)."""
    if o.checked:
        return
    o.hairpin_tm, o.hairpin_dg = thermo.hairpin(o.seq)
    o.self_tm, o.self_dg = thermo.dimer(o.seq, o.seq)
    o.self3_tm, o.self3_dg = thermo.dimer_3p(o.seq, o.seq)
    w = o.warnings
    if o.hairpin_dg < qc["hairpin_dg_warn"]:
        w.append(f"HAIRPIN({o.hairpin_dg})")
    if o.self_dg < qc["dimer_dg_warn"]:
        w.append(f"SELF_DIMER({o.self_dg})")
    if o.self3_dg < qc["dimer_3prime_dg_warn"]:
        w.append(f"SELF_DIMER_3P({o.self3_dg})")
    base, run = seqtools.max_homopolymer(o.seq)
    if base == "G" and run >= qc["g_run_warn"]:
        w.append(f"G_RUN({run})")
    rep = seqtools.max_dinucleotide_repeat(o.seq)
    if rep >= qc["dinucleotide_repeat_warn"]:
        w.append(f"DINUC_REPEAT({rep})")
    o.checked = True


# ---------------------------------------------------------------------------
# Exon-junction and CDS placement
# ---------------------------------------------------------------------------

def oligo_spans(o: Oligo, j: Junction, min3: int, min5: int) -> bool:
    """True if the oligo crosses junction j with enough bases either side, for every possible junction position."""
    if j.signal == "unresolved":
        return False
    for k in (j.lo, j.hi):
        upstream = k - o.start + 1      # bases on the exon before the junction
        downstream = o.end - k          # bases on the exon after it
        three, five = (downstream, upstream) if o.role == "fw" else (upstream, downstream)
        if three < min3 or five < min5:
            return False
    return True


def annotate_junction(o: Oligo, target: Target, jcfg: dict) -> None:
    for j in target.junctions:
        if j.hi < o.start - 1 or j.lo > o.end:
            continue
        if oligo_spans(o, j, jcfg["min_3prime_overlap"], jcfg["min_5prime_overlap"]):
            o.junction = f"J{j.number}"
            return


def classify_pair_junction(fw: Oligo, rv: Oligo, target: Target, jcfg: dict, size: int) -> tuple[int, str, int | None]:
    """Tier 0: protected from gDNA (spans a junction, or flanks an intron too long to amplify);
    1: flanks a short intron; 2: no junction involved.  Returns (tier, label, genomic product size)."""
    if target.exon_map_status != "mapped":
        return 2, "exon map unavailable", None
    if not target.junctions:
        return 2, "single-exon transcript", size
    # Only a junction *between* the primers makes the genomic product longer.
    # One under a primer's footprint that the primer does not properly span
    # (e.g. 4 nt at its 5' end) protects nothing: the primer still anneals to
    # gDNA with a few mismatched 5' bases, and the BLAST screen duly finds an
    # amplicon-sized product on the gene's own locus for such pairs.
    between = [j for j in target.junctions if fw.end <= j.lo and j.hi + 1 <= rv.start]
    under = [j for j in target.junctions if fw.start <= j.lo and j.hi + 1 <= rv.end and j not in between]
    if any(j.signal == "unresolved" for j in between):
        gdna = None
    else:
        gdna = size + sum(j.intron_len for j in between)
    spans = [f"{o.junction} ({r})" for r, o in (("fw", fw), ("rv", rv)) if o.junction]
    if spans:
        return 0, "spans " + ", ".join(spans), gdna
    if between:
        names = "+".join(f"J{j.number}" for j in between)
        if gdna is None:
            return 1, f"flanks {names} (intron length unknown)", None
        if gdna > jcfg["gdna_max_product"]:
            return 0, f"flanks {names} (gDNA product {gdna:,} bp)", gdna
        return 1, f"flanks short intron {names} (gDNA product {gdna:,} bp)", gdna
    if under:
        j = under[0]
        who = "fw" if j.lo < fw.end else "rv"
        o = fw if who == "fw" else rv
        return 2, f"J{j.number} under {who} ({j.lo - o.start + 1}|{o.end - j.lo} nt), not spanned", gdna
    ex = next((e.number for e in target.exons if e.start <= fw.start and rv.end <= e.end), None)
    return 2, (f"within exon {ex}" if ex else "no junction"), gdna


def classify_cds(start: int, end: int, target: Target) -> tuple[int, str]:
    if target.cds is None:
        return 0, "CDS unknown"
    cs, ce = target.cds
    if cs <= start and end <= ce:
        return 0, "CDS"
    if end < cs:
        return 2, "5'UTR"
    if start > ce:
        return 2, "3'UTR"
    return 1, "CDS/UTR boundary"


# ---------------------------------------------------------------------------
# Pairs and sets
# ---------------------------------------------------------------------------

def _pqs_warning(seq: str, code: str, strand: str = "both") -> str | None:
    hits = seqtools.find_pqs(seq, strand)
    if not hits:
        return None
    return f"{code}({len(hits)})"


def build_pairs(target: Target, lefts: list[Oligo], rights: list[Oligo], cfg: dict,
                thermo: Thermo, stats: dict) -> list[Pair]:
    d = cfg["design"]
    qc = cfg["qc"]
    amin, amax = d["amplicon"]["min"], d["amplicon"]["max"]
    max_dtm = d["qpcr_primer"]["max_pair_tm_diff"]
    jcfg = d["junction"]
    for o in lefts + rights:
        annotate_junction(o, target, jcfg)
    rights = sorted(rights, key=lambda o: o.end)
    r_ends = [o.end for o in rights]
    cheap = []
    for fw in lefts:
        lo = bisect.bisect_left(r_ends, fw.start + amin - 1)
        hi = bisect.bisect_right(r_ends, fw.start + amax - 1)
        for rv in rights[lo:hi]:
            if rv.start <= fw.end:
                continue
            dtm = abs(fw.tm - rv.tm)
            if dtm > max_dtm:
                continue
            size = rv.end - fw.start + 1
            cds_tier, cds_label = classify_cds(fw.start, rv.end, target)
            jt, jl, gdna = classify_pair_junction(fw, rv, target, jcfg, size)
            pen = fw.penalty + rv.penalty + dtm
            cheap.append((cds_tier, jt, pen, fw, rv, size, cds_label, jl, gdna, dtm))
    stats["pairs_possible"] = len(cheap)
    cheap.sort(key=lambda c: c[:3])
    pairs = []
    for cds_tier, jt, pen, fw, rv, size, cds_label, jl, gdna, dtm in cheap[:d["max_pairs_evaluated"]]:
        amp = target.seq[fw.start - 1:rv.end]
        p = Pair(fw=fw, rv=rv, size=size, amplicon=amp, tm_diff=round(dtm, 2),
                 cds_tier=cds_tier, cds_label=cds_label, junction_tier=jt, junction_label=jl,
                 gdna_size=gdna, penalty=round(pen, 3))
        check_pair(p, thermo, qc)
        if p.failed:
            stats.setdefault("pair_fail_reasons", {}).setdefault(p.failed, 0)
            stats["pair_fail_reasons"][p.failed] += 1
            continue
        pairs.append(p)
    stats["pairs_evaluated"] = min(len(cheap), d["max_pairs_evaluated"])
    stats["pairs_passing"] = len(pairs)
    return pairs


def check_pair(p: Pair, thermo: Thermo, qc: dict) -> None:
    check_oligo(p.fw, thermo, qc)
    check_oligo(p.rv, thermo, qc)
    p.het = thermo.pair(p.fw.seq, p.rv.seq)
    if p.het["tm"] >= qc["structure_tm_fail"] or p.het["tm_3p"] >= qc["structure_tm_fail"]:
        p.failed = "pair dimer Tm >= structure_tm_fail"
        return
    if p.het["dg"] < qc["dimer_dg_warn"]:
        p.warnings.append(f"PAIR_DIMER({p.het['dg']})")
    if p.het["dg_3p"] < qc["dimer_3prime_dg_warn"]:
        p.warnings.append(f"PAIR_DIMER_3P({p.het['dg_3p']})")
    gc = seqtools.gc_percent(p.amplicon)
    if not (qc["amplicon_gc"]["min"] <= gc <= qc["amplicon_gc"]["max"]):
        p.warnings.append(f"AMPLICON_GC({gc:.0f}%)")
    if qc["pqs_check"]:
        w = _pqs_warning(p.amplicon, "PQS_AMPLICON")
        if w:
            p.warnings.append(w)
    p.checked = True


def _rank_key(s: DesignSet, order: list[str]):
    parts = {
        "cds": s.cds_tier,
        "exon_junction": s.junction_tier,
        "warnings": len(s.all_warnings()),
        "penalty": s.penalty,
    }
    return tuple(parts[k] for k in order)


def rank_sets(sets: list[DesignSet], order: list[str]) -> list[DesignSet]:
    return sorted(sets, key=lambda s: _rank_key(s, order))


def check_rt(o: Oligo, target: Target, thermo: Thermo, qc: dict) -> None:
    check_oligo(o, thermo, qc)
    if qc["pqs_check"] and "PQS_AT_SITE" not in " ".join(o.warnings):
        # An RNA G4 overlapping the binding site competes with primer annealing.
        lo, hi = max(1, o.start - 15), min(target.length, o.end + 15)
        w = _pqs_warning(target.seq[lo - 1:hi], "PQS_AT_SITE", "+")
        if w:
            o.warnings.append(w)


def build_sets(target: Target, pairs: list[Pair], rts: list[Oligo], cfg: dict,
               thermo_q: Thermo, thermo_rt: Thermo, stats: dict) -> list[DesignSet]:
    d, qc = cfg["design"], cfg["qc"]
    order = d["ranking"]
    if target.mode == "qpcr":
        sets = [DesignSet(target=target.key, kind="qpcr", pair=p, penalty=p.penalty) for p in pairs]
        return rank_sets(sets, order)

    rts = [o for o in rts if o.end >= d["cdna_min_length"]]
    if target.rt_region:
        rts = [o for o in rts if target.rt_region[0] <= o.start and o.end <= target.rt_region[1]]
    stats["rt_candidates"] = len(rts)
    rts = sorted(rts, key=lambda o: o.penalty)[:d["max_rt_evaluated"]]
    for o in rts:
        check_rt(o, target, thermo_rt, qc)
    if target.mode == "rt":
        sets = [DesignSet(target=target.key, kind="rt", rt=o, penalty=o.penalty) for o in rts]
        return rank_sets(sets, order)

    gmin, gmax = d["rt_gap"]["min"], d["rt_gap"]["max"]
    rts.sort(key=lambda o: o.start)
    rt_starts = [o.start for o in rts]
    cheap = []
    for p in pairs:
        lo = bisect.bisect_left(rt_starts, p.end + gmin + 1)
        hi = bisect.bisect_right(rt_starts, p.end + gmax + 1)
        # Only a pair's best few RT partners: otherwise the evaluated sets are
        # hundreds of RT variants of a handful of top pairs, which the option
        # diversity rule then collapses to one or two usable options.
        partners = sorted(rts[lo:hi], key=lambda o: (len(o.warnings), o.penalty))[:d["rt_partners_per_pair"]]
        for rt in partners:
            nwarn = len(p.warnings) + len(p.fw.warnings) + len(p.rv.warnings) + len(rt.warnings)
            cheap.append((p.cds_tier, p.junction_tier, nwarn, p.penalty + rt.penalty, p, rt))
    stats["sets_possible"] = len(cheap)
    cheap.sort(key=lambda c: c[:4])
    sets = []
    for *_, p, rt in cheap[:d["max_sets_evaluated"]]:
        s = DesignSet(target=target.key, kind="linked", pair=p, rt=rt,
                      gap=rt.start - p.end - 1, penalty=round(p.penalty + rt.penalty, 3))
        check_linked(s, target, thermo_q, qc)
        sets.append(s)
    stats["sets_evaluated"] = len(sets)
    return rank_sets(sets, order)


def check_linked(s: DesignSet, target: Target, thermo_q: Thermo, qc: dict) -> None:
    """Set-level warnings for an RT primer + qPCR pair."""
    p, rt = s.pair, s.rt
    # RT primers are carried into the qPCR with the cDNA, so they meet the
    # qPCR primers there.  Evaluated under qPCR conditions for that reason.
    s.cross = {"rt_fw": thermo_q.pair(rt.seq, p.fw.seq), "rt_rv": thermo_q.pair(rt.seq, p.rv.seq)}
    for name, r in s.cross.items():
        if r["tm_3p"] >= qc["structure_tm_fail"] or r["dg_3p"] < qc["dimer_3prime_dg_warn"]:
            s.warnings.append(f"RT_QPCR_DIMER_3P({name},{r['dg_3p']})")
        elif r["dg"] < qc["dimer_dg_warn"]:
            s.warnings.append(f"RT_QPCR_DIMER({name},{r['dg']})")
    if qc["pqs_check"]:
        # The RT must read from its primer back through the whole amplicon;
        # an RNA G4 on that path can stall it before the amplicon is copied.
        w = _pqs_warning(target.seq[p.start - 1:rt.start - 1], "PQS_RT_PATH", "+")
        if w:
            s.warnings.append(w)


def is_diverse(s: DesignSet, chosen: list[DesignSet], min_offset: int) -> bool:
    seqs = {o.seq for o in s.oligos}
    for c in chosen:
        if seqs & {o.seq for o in c.oligos}:
            return False
        if abs(c.anchor - s.anchor) < min_offset:
            return False
    return True


def design_target(target: Target, cfg: dict, thermo_q: Thermo, thermo_rt: Thermo) -> tuple[list[DesignSet], dict]:
    """All ranked candidate sets for one target (before the specificity screen)."""
    d = cfg["design"]
    stats: dict = {"target": target.key, "mode": target.mode}
    pairs: list[Pair] = []
    if target.want_qpcr:
        region = target.qpcr_region
        lefts, ex_l = pick_oligos(target, "fw", d["qpcr_primer"], cfg["qc"], thermo_q, region, d["candidates_per_side"])
        rights, ex_r = pick_oligos(target, "rv", d["qpcr_primer"], cfg["qc"], thermo_q, region, d["candidates_per_side"])
        stats.update(fw_candidates=len(lefts), rv_candidates=len(rights),
                     primer3_fw=ex_l, primer3_rv=ex_r)
        pairs = build_pairs(target, lefts, rights, cfg, thermo_q, stats)
    rts: list[Oligo] = []
    if target.want_rt:
        lo = max(1, d["cdna_min_length"] - d["rt_primer"]["size"]["max"] + 1)
        region = (lo, target.length)
        if target.rt_region:
            region = (max(lo, target.rt_region[0]), target.rt_region[1])
        if region[0] > region[1] or target.length < d["cdna_min_length"]:
            stats["error"] = f"transcript ({target.length} nt) is shorter than cdna_min_length {d['cdna_min_length']}"
            return [], stats
        rts, ex_rt = pick_oligos(target, "rt", d["rt_primer"], cfg["qc"], thermo_rt, region, d["candidates_per_side"])
        stats.update(rt_primer3=ex_rt)
    sets = build_sets(target, pairs, rts, cfg, thermo_q, thermo_rt, stats)
    stats["ranked_sets"] = len(sets)
    return sets, stats
