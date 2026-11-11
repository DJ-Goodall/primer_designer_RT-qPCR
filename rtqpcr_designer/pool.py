"""Run-level compatibility: pooled RT and a shared qPCR program.

All RT primers of a run go into one RT reaction, so every RT primer meets every
other one there (checked under RT conditions).  The cDNA, and with it the
pooled RT primers, is then carried into each qPCR, so each target's qPCR
primers meet every RT primer of the run (checked under qPCR conditions).

From the ranked options, one *recommended* option per target is chosen so that
the recommended oligos are mutually compatible: targets with the fewest
options choose first, each taking its best-ranked option that has no conflict
with the picks already made.
"""

from __future__ import annotations

import statistics

from .design import DesignSet
from .thermo import Thermo


def _conflict(r: dict, qc: dict) -> bool:
    return (r["tm"] >= qc["structure_tm_fail"] or r["tm_3p"] >= qc["structure_tm_fail"]
            or r["dg_3p"] < qc["dimer_3prime_dg_warn"] or r["dg"] < qc["dimer_dg_warn"])


def _interactions(a: DesignSet, b: DesignSet, thermo_q: Thermo, thermo_rt: Thermo) -> list[tuple[str, str, str, dict]]:
    """(oligo of a, oligo of b, reaction, result) for every pairing that shares a tube."""
    out = []
    if a.rt and b.rt:
        out.append(("rt", "rt", "RT", thermo_rt.pair(a.rt.seq, b.rt.seq)))
    if a.pair and b.rt:
        for o in (a.pair.fw, a.pair.rv):
            out.append((o.role, "rt", "qPCR", thermo_q.pair(o.seq, b.rt.seq)))
    if b.pair and a.rt:
        for o in (b.pair.fw, b.pair.rv):
            out.append(("rt", o.role, "qPCR", thermo_q.pair(a.rt.seq, o.seq)))
    return out


def run_pool(options: dict[str, list[DesignSet]], names: dict[str, str], cfg: dict,
             thermo_q: Thermo, thermo_rt: Thermo) -> tuple[dict[str, DesignSet], list[dict], dict]:
    qc = cfg["qc"]
    keys = list(options)
    rows: list[dict] = []
    conflicts: dict[tuple[int, int], list[str]] = {}
    has_rt = any(s.rt for opts in options.values() for s in opts)
    if has_rt and cfg["pool"]["enabled"]:
        for i, ka in enumerate(keys):
            for kb in keys[i + 1:]:
                for a in options[ka]:
                    for b in options[kb]:
                        for ra, rb, rxn, r in _interactions(a, b, thermo_q, thermo_rt):
                            bad = _conflict(r, qc)
                            rows.append({
                                "target_a": names[ka], "option_a": a.rank, "oligo_a": ra,
                                "target_b": names[kb], "option_b": b.rank, "oligo_b": rb,
                                "reaction": rxn, "dimer_dG": r["dg"], "dimer_3p_dG": r["dg_3p"],
                                "dimer_Tm": r["tm"], "dimer_3p_Tm": r["tm_3p"],
                                "conflict": bad,
                            })
                            if bad:
                                conflicts.setdefault((id(a), id(b)), []).append(f"{ra}x{names[kb]}_{rb}")
                                conflicts.setdefault((id(b), id(a)), []).append(f"{rb}x{names[ka]}_{ra}")

    def clash(a: DesignSet, b: DesignSet) -> bool:
        return (id(a), id(b)) in conflicts

    order = sorted(keys, key=lambda k: (len(options[k]), keys.index(k)))
    picks: dict[str, DesignSet] = {}
    for k in order:
        if not options[k]:
            continue
        choice = next((s for s in options[k] if not any(clash(s, p) for p in picks.values())), None)
        picks[k] = choice or options[k][0]
    # Flag every option against the recommended picks of the other targets, so
    # a user swapping in option 3 can see what it would clash with.
    for k, opts in options.items():
        for s in opts:
            hits = []
            for k2, p in picks.items():
                if k2 != k:
                    hits += conflicts.get((id(s), id(p)), [])
            if hits:
                s.pool_flags.append(f"POOL_DIMER({'; '.join(sorted(set(hits))[:4])})")
    tms = [o.tm for s in picks.values() if s.pair for o in (s.pair.fw, s.pair.rv)]
    summary = {
        "n_targets": len(picks),
        "pool_conflicts_in_recommended": sum(1 for s in picks.values() if s.pool_flags),
        "qpcr_tm_min": min(tms) if tms else None,
        "qpcr_tm_max": max(tms) if tms else None,
        "qpcr_tm_spread": round(max(tms) - min(tms), 2) if tms else None,
        "qpcr_tm_mean": round(statistics.mean(tms), 2) if tms else None,
    }
    return picks, rows, summary
