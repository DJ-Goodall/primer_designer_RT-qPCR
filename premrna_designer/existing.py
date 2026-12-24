"""The lab's mature-mRNA primer sets, read from the primer database (read-only).

The pre-mRNA RT primers are meant to go into the same RT reaction as the mature
ones, so the pool check needs to know them.
"""

from __future__ import annotations

import csv
from collections.abc import Iterable
from pathlib import Path

from rtqpcr_designer import seqtools
from rtqpcr_designer.design import DesignSet, Oligo, Pair
from rtqpcr_designer.pool import _conflict
from rtqpcr_designer.thermo import Thermo

RT_ASSAY, QPCR_ASSAY = "reverse transcription (rt)", "pcr / qpcr"


def load_existing(path: Path, thermo_q: Thermo, thermo_rt: Thermo) -> dict[str, tuple[DesignSet, dict[str, str]]]:
    """{gene: (set, {role: primer ID})} for every gene with a full RT + fw + rv set under those assay types."""
    rows: dict[str, dict[str, tuple[str, str]]] = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            assay = r["Assay_Type"].strip().lower()
            if assay == RT_ASSAY:
                role = "rt"
            elif assay == QPCR_ASSAY:
                role = "fw" if r["Direction"].strip().lower() == "forward" else "rv"
            else:
                continue
            gene = r["Target_Gene_Construct"].strip()
            rows.setdefault(gene, {})[role] = (r["Primer_ID"].strip(), r["Sequence_5_to_3_Upper"].strip().upper())
    out = {}
    for gene, roles in rows.items():
        if set(roles) != {"rt", "fw", "rv"}:
            continue

        def oligo(role: str) -> Oligo:
            seq = roles[role][1]
            return Oligo(seq=seq, start=0, end=0, role=role, tm=round((thermo_rt if role == "rt" else thermo_q).tm(seq), 2),
                         gc=round(seqtools.gc_percent(seq), 1), penalty=0.0, end_dg=0.0)

        fw, rv = oligo("fw"), oligo("rv")
        pair = Pair(fw=fw, rv=rv, size=0, amplicon="", tm_diff=0.0, cds_tier=0, cds_label="", junction_tier=0,
                    junction_label="", gdna_size=None, penalty=0.0)
        out[gene] = (DesignSet(target=gene, kind="linked", pair=pair, rt=oligo("rt"), rank=1),
                     {role: pid for role, (pid, _) in roles.items()})
    return out


def clashes(o: Oligo, existing: Iterable[DesignSet], qc: dict, thermo_q: Thermo, thermo_rt: Thermo) -> bool:
    """True if ``o`` dimerises with an existing oligo it shares a tube with (the pool check's own rule)."""
    for s in existing:
        if o.role == "rt":
            results = (thermo_rt.pair(o.seq, s.rt.seq), thermo_q.pair(o.seq, s.pair.fw.seq),
                       thermo_q.pair(o.seq, s.pair.rv.seq))
        else:
            results = (thermo_q.pair(o.seq, s.rt.seq),)
        if any(_conflict(r, qc) for r in results):
            return True
    return False
