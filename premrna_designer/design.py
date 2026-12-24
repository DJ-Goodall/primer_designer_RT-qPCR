"""Candidate sets at each intron, built from rtqpcr_designer's own functions.

Boundary assay, on the pre-mRNA:

    5' ==== exon n ====|---------------- intron n ----------------
               [fw>]  amplicon  [<rv] ---- gap ---- [<RT]

The forward primer lies in the exon, the reverse and RT primers in the intron.
Mature mRNA has no site for two of the three oligos, and an excised intron has
none for the forward primer, so only RNA not yet cut at this splice donor is
detected.  The intronic fallback puts all three oligos in the intron; it
ignores mature mRNA too, but also sees introns that are already cut out.

primer3 settings, structure checks, pairing, RT geometry and ranking are the
functions rtqpcr_designer uses; only the regions offered to them differ.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

from rtqpcr_designer import design as base
from rtqpcr_designer.design import DesignSet, Oligo
from rtqpcr_designer.thermo import Thermo

from .existing import clashes
from .template import IntronSite, PreTarget

BOUNDARY, INTRONIC = "exon-intron boundary", "intronic"
MIN_TEMPLATE = 400      # primer3 refuses templates shorter than its product-size range
CLASH = "POOL_EXISTING"  # ranking marker: the oligo dimerises with an existing mature-set oligo


@dataclass
class PreSet(DesignSet):
    intron: int = 0
    assay: str = BOUNDARY
    cdna_min: int = 0       # cDNA length if every upstream intron is already spliced out
    n_clash: int = 0        # oligos that dimerise with the existing mature sets


def regions(site: IntronSite, cfg: dict, assay: str) -> dict[str, tuple[int, int]]:
    """Where each oligo may lie (pre-mRNA coordinates)."""
    d = cfg["design"]
    amax, pmin = d["amplicon"]["max"], d["qpcr_primer"]["size"]["min"]
    b, end = site.boundary, site.intron_end
    if assay == BOUNDARY:
        fw = (max(site.exon_start, b - (amax - pmin) + 1), b)
        rv = (b + 1, min(end, b + amax - pmin))
    else:
        fw = rv = (b + 1, min(end, b + cfg["premrna"]["intronic_window"]))
    rt = (b + 1, min(end, rv[1] + d["rt_gap"]["max"] + d["rt_primer"]["size"]["max"]))
    return {"fw": fw, "rv": rv, "rt": rt}


def pick(pt: PreTarget, site: IntronSite, region: tuple[int, int], role: str, cfg: dict,
         thermo: Thermo) -> tuple[list[Oligo], str]:
    """primer3 oligos inside ``region`` that avoid the site's closed bases.

    The region is cut out and closed bases become N, which primer3 never puts
    in a primer; the oligos come back in pre-mRNA coordinates.
    """
    lo, hi = region
    pcfg = cfg["design"]["rt_primer" if role == "rt" else "qpcr_primer"]
    if hi - lo + 1 < pcfg["size"]["min"]:
        return [], "region too short"
    seq = "".join("N" if p in site.blocked else pt.pre.seq[p - 1] for p in range(lo, hi + 1))
    local = replace(pt.pre, seq=seq.ljust(MIN_TEMPLATE, "N"))
    oligos, explain = base.pick_oligos(local, role, pcfg, cfg["qc"], thermo, None, cfg["design"]["candidates_per_side"])
    for o in oligos:
        o.start += lo - 1
        o.end += lo - 1
    return oligos, explain


def design_site(pt: PreTarget, site: IntronSite, cfg: dict, assay: str,
                thermo_q: Thermo, thermo_rt: Thermo, existing: list[DesignSet] = ()) -> tuple[list[PreSet], dict]:
    d = cfg["design"]
    stats: dict = {"target": pt.key, "intron": site.number, "assay": assay, "intron_len": site.intron_len,
                   "repeat_bases": site.n_repeat, "retained_in": "; ".join(site.retained_in)}
    reg = regions(site, cfg, assay)
    lefts, stats["primer3_fw"] = pick(pt, site, reg["fw"], "fw", cfg, thermo_q)
    rights, stats["primer3_rv"] = pick(pt, site, reg["rv"], "rv", cfg, thermo_q)
    rts, stats["rt_primer3"] = pick(pt, site, reg["rt"], "rt", cfg, thermo_rt)

    def cdna_min(o: Oligo) -> int:
        return site.tx_end + o.end - site.boundary

    rts = [o for o in rts if cdna_min(o) >= d["cdna_min_length"]]
    stats.update(fw_candidates=len(lefts), rv_candidates=len(rights), rt_candidates=len(rts))
    # The ordered mature primers are fixed, so a clash with them counts as a
    # warning while candidates are ranked. The pool check names it afterwards.
    rts = sorted(rts, key=lambda o: o.penalty)[:d["max_rt_evaluated"]]
    if len(lefts) and len(rights):
        for o in lefts + rights + rts:
            if clashes(o, existing, cfg["qc"], thermo_q, thermo_rt):
                o.warnings.append(CLASH)
    pairs = base.build_pairs(pt.pre, lefts, rights, cfg, thermo_q, stats)
    n = site.number
    for p in pairs:
        p.cds_tier = p.junction_tier = 0
        if assay == BOUNDARY:
            p.cds_label = f"exon {n} / intron {n}"
            p.junction_label = (f"crosses exon {n}-intron {n} splice donor "
                                f"({site.boundary - p.start + 1}|{p.end - site.boundary} nt)")
        else:
            p.cds_label = p.junction_label = f"within intron {n}"
    sets = base.build_sets(pt.pre, pairs, rts, cfg, thermo_q, thermo_rt, stats)
    stats["ranked_sets"] = len(sets)
    out = [PreSet(**vars(s), intron=n, assay=assay, cdna_min=cdna_min(s.rt),
                  n_clash=sum(CLASH in o.warnings for o in s.oligos)) for s in sets]
    for o in lefts + rights + rts:
        o.warnings = [w for w in o.warnings if w != CLASH]
    return out, stats


def count_options(sets: list[PreSet], limit: int, min_offset: int) -> int:
    """How many mutually distinct options ``sets`` holds, counting no further than ``limit``."""
    kept: list[PreSet] = []
    for s in sets:
        if len(kept) >= limit:
            break
        if base.is_diverse(s, kept, min_offset):
            kept.append(s)
    return len(kept)


def design_target(pt: PreTarget, cfg: dict, assay: str, existing: list[DesignSet] = (),
                  enough: int | None = None) -> tuple[list[PreSet], list[dict]]:
    """Candidate sets, introns in 5'-to-3' order, best first within each.

    Stops after the intron that brings the total to ``enough`` distinct options:
    later introns rank behind all of those, so they would not be used.
    """
    thermo_q = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    thermo_rt = Thermo(cfg["design"]["rt_primer"]["conditions"])
    ranked, stats = [], []
    for site in pt.sites:
        sets, st = design_site(pt, site, cfg, assay, thermo_q, thermo_rt, existing)
        ranked += sets
        stats.append(st)
        if enough and count_options(ranked, enough, cfg["design"]["min_option_offset"]) >= enough:
            break
    return ranked, stats


def rank(sets: list[PreSet], order: list[str]) -> list[PreSet]:
    """Final order: earliest intron first, then rtqpcr_designer's criteria (a clash counts as a warning)."""
    parts = {"warnings": lambda s: len(s.all_warnings()) + s.n_clash, "penalty": lambda s: s.penalty}
    return sorted(sets, key=lambda s: (s.intron, *(parts[k](s) for k in order)))
