"""Evaluate existing (e.g. hand-designed) primers against the pipeline's criteria.

    python -m rtqpcr_designer.evaluate --primers my_primers.csv \
        [--config config/config.yaml] [--designs 20261027_primer_outputs]

Each primer is located on its target mRNA and judged by exactly the code the
designer uses: primer3's constraint check (size, Tm, GC, poly-X, 3' end,
secondary structure), pair and set geometry (amplicon size, cDNA length, RT
gap), exon-junction and CDS placement, QC warnings, the BLAST in-silico PCR,
and the pooled-RT cross-check.  With ``--designs`` each set is also compared
with the pipeline's options for the same target.

The CSV needs a primer name, target gene, sequence and role.  Column names are
matched loosely (Primer_Name / name, Target_Gene_Construct / gene / target,
Sequence_5_to_3_Upper / sequence, Assay_Type + Direction / role); a primer is
an RT primer when its assay type mentions reverse transcription or its name
contains "_RT".
"""

from __future__ import annotations

import argparse
import datetime as dt
import logging
import sys
from pathlib import Path

import pandas as pd
import primer3

from . import design, seqtools
from .config import load_config, resolve_path
from .design import DesignSet, Oligo, Pair
from .pipeline import _setup_logging, annotate
from .pool import run_pool
from .specificity import SpecificityScreen, evaluate_set
from .targets import Target, discover, load_target
from .thermo import Thermo

log = logging.getLogger("rtqpcr_designer")

ROLE_LABEL = {"rt": "RT_rv", "fw": "qPCR_fw", "rv": "qPCR_rv"}


# -- input ---------------------------------------------------------------------

def _col(df: pd.DataFrame, *names: str) -> str | None:
    lower = {c.lower(): c for c in df.columns}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def read_primers(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    name = _col(df, "Primer_Name", "name", "Primer_ID")
    gene = _col(df, "Target_Gene_Construct", "gene", "target")
    seq = _col(df, "Sequence_5_to_3_Upper", "Sequence_5_to_3_Original", "sequence", "seq")
    if not (name and gene and seq):
        raise ValueError(f"{path}: need name, gene/target and sequence columns; found {list(df.columns)}")
    assay = _col(df, "Assay_Type", "assay")
    direction = _col(df, "Direction", "role", "orientation")

    def role(r) -> str:
        text = f"{r[assay] if assay else ''} {r[direction] if direction else ''} {r[name]}".lower()
        if "reverse transcription" in text or "_rt" in text or text.startswith("rt "):
            return "rt"
        if "rev" in text or "_rv" in text:
            return "rv"
        return "fw"

    out = pd.DataFrame({
        "name": df[name].astype(str),
        "gene": df[gene].astype(str),
        "seq": df[seq].astype(str).str.upper().str.replace("U", "T").str.replace(r"\s", "", regex=True),
    })
    out["role"] = [role(r) for _, r in df.iterrows()]
    return out


# -- per-oligo checks ------------------------------------------------------------

def locate(t: Target, seq: str, role: str) -> list[tuple[int, int]]:
    probe = seq if role == "fw" else seqtools.revcomp(seq)
    hits, i = [], t.seq.find(probe)
    while i >= 0:
        hits.append((i + 1, i + len(probe)))
        i = t.seq.find(probe, i + 1)
    return hits


def primer3_check(seq: str, role: str, pcfg: dict, qc: dict, thermo: Thermo) -> tuple[float, float, str]:
    """primer3's verdict on one oligo under the run's constraints: (penalty, 3' end dG, problems)."""
    left = role == "fw"
    g = {
        "PRIMER_TASK": "check_primers",
        "PRIMER_PICK_LEFT_PRIMER": 1 if left else 0,
        "PRIMER_PICK_RIGHT_PRIMER": 0 if left else 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_OPT_SIZE": pcfg["size"]["opt"], "PRIMER_MIN_SIZE": pcfg["size"]["min"],
        "PRIMER_MAX_SIZE": pcfg["size"]["max"],
        "PRIMER_OPT_TM": pcfg["tm"]["opt"], "PRIMER_MIN_TM": pcfg["tm"]["min"], "PRIMER_MAX_TM": pcfg["tm"]["max"],
        "PRIMER_OPT_GC_PERCENT": pcfg["gc"]["opt"], "PRIMER_MIN_GC": pcfg["gc"]["min"],
        "PRIMER_MAX_GC": pcfg["gc"]["max"],
        "PRIMER_MAX_POLY_X": pcfg["max_poly_x"], "PRIMER_MAX_END_GC": pcfg["max_end_gc"],
        "PRIMER_MAX_END_STABILITY": 9.0,
        "PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT": 1,
        "PRIMER_MAX_SELF_ANY_TH": qc["structure_tm_fail"], "PRIMER_MAX_SELF_END_TH": qc["structure_tm_fail"],
        "PRIMER_MAX_HAIRPIN_TH": qc["structure_tm_fail"],
        "PRIMER_EXPLAIN_FLAG": 1,
        **thermo.primer3_args(),
    }
    s = {"SEQUENCE_ID": "check", ("SEQUENCE_PRIMER" if left else "SEQUENCE_PRIMER_REVCOMP"): seq}
    side = "LEFT" if left else "RIGHT"
    strict = primer3.bindings.design_primers(s, g)
    problems = ""
    if strict.get(f"PRIMER_{side}_NUM_RETURNED", 0) == 0:
        # e.g. "considered 1, high tm 1, ok 0" -> "high tm"
        parts = [p.strip() for p in strict.get(f"PRIMER_{side}_EXPLAIN", "").split(",")]
        problems = "; ".join(p.rsplit(" ", 1)[0] for p in parts
                             if p and not p.startswith(("considered", "ok")) and not p.endswith(" 0"))
    anyway = primer3.bindings.design_primers(s, {**g, "PRIMER_PICK_ANYWAY": 1})
    pen = anyway.get(f"PRIMER_{side}_0_PENALTY", float("nan"))
    end = anyway.get(f"PRIMER_{side}_0_END_STABILITY", float("nan"))
    return round(pen, 3), -round(end, 2), problems


def make_oligo(t: Target, seq: str, role: str, cfg: dict, thermo: Thermo, rows: list[dict],
               name: str) -> tuple[Oligo | None, str]:
    """Locate and QC one oligo: (the oligo, or None if it does not bind exactly once; primer3's objections)."""
    hits = locate(t, seq, role)
    pcfg = cfg["design"]["rt_primer" if role == "rt" else "qpcr_primer"]
    pen, end_dg, problems = primer3_check(seq, role, pcfg, cfg["qc"], thermo)
    row = {"name": name, "gene": t.gene, "role": ROLE_LABEL[role], "sequence_5to3": seq, "length": len(seq),
           "Tm": round(thermo.tm(seq), 2), "GC": round(seqtools.gc_percent(seq), 1),
           "Tm_window": f"{pcfg['tm']['min']}-{pcfg['tm']['max']}",
           "length_window": f"{pcfg['size']['min']}-{pcfg['size']['max']}",
           "primer3_constraints": problems or "ok", "primer3_penalty": pen}
    if len(hits) != 1:
        row["binding_site"] = "NOT FOUND on target mRNA" if not hits else f"{len(hits)} sites"
        rows.append(row)
        return None, problems
    o = Oligo(seq=seq, start=hits[0][0], end=hits[0][1], role=role, tm=row["Tm"], gc=row["GC"],
              penalty=pen, end_dg=end_dg)
    if role == "rt":
        design.check_rt(o, t, thermo, cfg["qc"])
    else:
        design.check_oligo(o, thermo, cfg["qc"])
    design.annotate_junction(o, t, cfg["design"]["junction"])
    row.update({"binding_site": f"{o.start}-{o.end}", "hairpin_dG": o.hairpin_dg, "hairpin_Tm": o.hairpin_tm,
                "self_dimer_dG": o.self_dg, "self_dimer_3p_dG": o.self3_dg, "end_3p_pentamer_dG": end_dg,
                "spans_junction": o.junction, "qc_warnings": "; ".join(o.warnings)})
    rows.append(row)
    return o, problems


# -- comparison with the pipeline's own options ---------------------------------------

def _tiers_from_labels(region: str, junction: str) -> tuple[int, int]:
    cds = {"CDS": 0, "CDS unknown": 0, "CDS/UTR boundary": 1}.get(region, 2)
    if junction.startswith("spans") or (junction.startswith("flanks") and "short" not in junction):
        jt = 0
    elif junction.startswith("flanks"):
        jt = 1
    else:
        jt = 2
    return cds, jt


def compare(s: DesignSet, t: Target, designs: pd.DataFrame | None) -> dict:
    if designs is None or s.pair is None:
        return {}
    d = designs[designs["target"] == t.key]
    if d.empty:
        return {"pipeline_comparison": "target not in pipeline run"}
    a0, a1 = s.pair.start, s.pair.end
    best, best_ov = None, 0
    shared = []
    mine = {o.seq for o in s.oligos}
    for _, r in d.iterrows():
        lo, hi = (int(x) for x in str(r["amplicon_pos"]).split("-"))
        ov = max(0, min(a1, hi) - max(a0, lo) + 1)
        if ov > best_ov:
            best, best_ov = r, ov
        for col in ("qPCR_fw_seq_5to3", "qPCR_rv_seq_5to3", "RT_rv_seq_5to3"):
            if col in r and isinstance(r[col], str) and r[col] in mine:
                shared.append(f"{r[col]} = {r['set_id']}")
    top = d.sort_values("option").iloc[0]
    tc, tj = _tiers_from_labels(top["amplicon_region"], str(top["exon_junction"]))
    return {
        "pipeline_set1": f"{top['set_id']} {top['amplicon_pos']} ({top['amplicon_region']}; {top['exon_junction']})",
        "pipeline_set1_tiers": f"cds {tc} / junction {tj}",
        "closest_pipeline_option": (f"{best['set_id']} {best['amplicon_pos']} "
                                    f"({best_ov}/{s.pair.size} bp overlap)") if best is not None else "no overlap",
        "identical_oligos": "; ".join(shared),
    }


# -- main --------------------------------------------------------------------------------

def evaluate(cfg: dict, primers: pd.DataFrame, designs: pd.DataFrame | None, outdir: Path,
             use_blast: bool = True) -> dict[str, pd.DataFrame]:
    index = discover(resolve_path(cfg, cfg["run"]["targets_dir"]))
    thermo_q = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    thermo_rt = Thermo(cfg["design"]["rt_primer"]["conditions"])
    d, qc = cfg["design"], cfg["qc"]
    oligo_rows: list[dict] = []
    sets: dict[str, DesignSet] = {}
    targets: dict[str, Target] = {}
    issues: dict[str, list[str]] = {}
    for gene, grp in primers.groupby("gene", sort=False):
        folder = index.get(gene) or next((f for k, f in index.items() if k.split("_")[0] == gene), None)
        if folder is None:
            log.warning("%s: no target folder found; skipped", gene)
            continue
        t = load_target(folder.name, folder, {}, 1)
        annotate([t], cfg, Path(cfg["_project_root"]) / "cache")
        targets[t.key] = t
        olig: dict[str, Oligo | None] = {}
        fails: list[str] = []
        for _, r in grp.iterrows():
            th = thermo_rt if r["role"] == "rt" else thermo_q
            o, problems = make_oligo(t, r["seq"], r["role"], cfg, th, oligo_rows, r["name"])
            olig[r["role"]] = o
            if o is None:
                fails.append(f"{ROLE_LABEL[r['role']]} does not bind {t.accession} exactly once")
            if problems:
                fails.append(f"{ROLE_LABEL[r['role']]}: {problems}")
        fw, rv, rt = olig.get("fw"), olig.get("rv"), olig.get("rt")
        pair = None
        if fw and rv:
            size = rv.end - fw.start + 1
            cds_tier, cds_label = design.classify_cds(fw.start, rv.end, t)
            jt, jl, gdna = design.classify_pair_junction(fw, rv, t, d["junction"], size)
            dtm = abs(fw.tm - rv.tm)
            pair = Pair(fw=fw, rv=rv, size=size, amplicon=t.seq[fw.start - 1:rv.end], tm_diff=round(dtm, 2),
                        cds_tier=cds_tier, cds_label=cds_label, junction_tier=jt, junction_label=jl,
                        gdna_size=gdna, penalty=round(fw.penalty + rv.penalty + dtm, 3))
            design.check_pair(pair, thermo_q, qc)
            if pair.failed:
                fails.append(pair.failed)
            if not d["amplicon"]["min"] <= size <= d["amplicon"]["max"]:
                fails.append(f"amplicon {size} bp outside {d['amplicon']['min']}-{d['amplicon']['max']}")
            if dtm > d["qpcr_primer"]["max_pair_tm_diff"]:
                fails.append(f"pair Tm difference {dtm:.1f} C > {d['qpcr_primer']['max_pair_tm_diff']}")
        if pair and rt:
            s = DesignSet(target=t.key, kind="linked", pair=pair, rt=rt, gap=rt.start - pair.end - 1,
                          penalty=round(pair.penalty + rt.penalty, 3))
            design.check_linked(s, t, thermo_q, qc)
            if not d["rt_gap"]["min"] <= s.gap <= d["rt_gap"]["max"]:
                fails.append(f"RT gap {s.gap} nt outside {d['rt_gap']['min']}-{d['rt_gap']['max']}")
        elif pair:
            s = DesignSet(target=t.key, kind="qpcr", pair=pair, penalty=pair.penalty)
        elif rt:
            s = DesignSet(target=t.key, kind="rt", rt=rt, penalty=rt.penalty)
        else:
            issues[t.key] = fails
            continue
        if rt and rt.end < d["cdna_min_length"]:
            fails.append(f"cDNA {rt.end} nt < {d['cdna_min_length']}")
        s.rank = 1
        sets[t.key] = s
        issues[t.key] = fails

    if use_blast and cfg["blast"]["enabled"] and sets:
        screen = SpecificityScreen(cfg, resolve_path(cfg, cfg["blast"]["db"]), Path(cfg["_project_root"]) / "cache")
        screen.screen(sorted({o.seq for s in sets.values() for o in s.oligos}))
        for key, s in sets.items():
            evaluate_set(s, targets[key], screen, cfg)
            if s.blast_status == "fail":
                issues[key].append("specificity: " + next(w for w in s.warnings if w.startswith("OFFTARGET")))
    names = {k: targets[k].name for k in sets}
    _, pool_rows, pool_summary = run_pool({k: [s] for k, s in sets.items()}, names, cfg, thermo_q, thermo_rt)

    verdict, products = [], []
    for key, s in sets.items():
        t = targets[key]
        fails = issues[key]
        warns = s.all_warnings()
        row = {
            "target": key, "gene": t.gene, "design": s.kind,
            "verdict": "FAILS criteria" if fails else ("passes, with warnings" if warns else "passes"),
            "criteria_failed": "; ".join(fails), "warnings": "; ".join(warns),
        }
        if s.pair:
            p = s.pair
            row.update({"amplicon_pos": f"{p.start}-{p.end}", "amplicon_bp": p.size,
                        "amplicon_region": p.cds_label, "exon_junction": p.junction_label,
                        "pair_Tm": f"{p.fw.tm:.1f} / {p.rv.tm:.1f}", "pair_Tm_diff": p.tm_diff,
                        "pair_dimer_3p_dG": p.het.get("dg_3p")})
        if s.rt:
            row.update({"RT_Tm": s.rt.tm, "cDNA_length": s.rt.end})
        if s.kind == "linked":
            row["RT_gap_nt"] = s.gap
        row["specificity"] = s.blast_status
        if s.specificity.get("isoforms"):
            row["isoforms_amplified"] = "; ".join(s.specificity["isoforms"])
        row.update(compare(s, t, designs))
        verdict.append(row)
        for pr in s.specificity.get("products", []):
            products.append({"target": key, **pr})
    tables = {
        "verdict": pd.DataFrame(verdict),
        "oligo_checks": pd.DataFrame(oligo_rows),
        "specificity_products": pd.DataFrame(products),
        "pool_crosscheck": pd.DataFrame(pool_rows),
    }
    with pd.ExcelWriter(outdir / "primer_evaluation.xlsx", engine="xlsxwriter") as xw:
        for name, df in tables.items():
            (df if not df.empty else pd.DataFrame({"info": ["(no rows)"]})).to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes(1, 0)
            for ci, col in enumerate(df.columns):
                ws.set_column(ci, ci, min(60, max(10, len(str(col)) + 2)))
    for name, df in tables.items():
        df.to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    log.info("pooled RT: %d conflicting pairing(s); qPCR Tm %s-%s C", sum(r["conflict"] for r in pool_rows),
             pool_summary["qpcr_tm_min"], pool_summary["qpcr_tm_max"])
    return tables


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="rtqpcr_designer.evaluate", description=__doc__.split("\n\n")[0])
    ap.add_argument("--primers", required=True, help="CSV of primers to evaluate")
    ap.add_argument("--config", "-c", default="config/config.yaml")
    ap.add_argument("--designs", help="a pipeline output folder to compare against")
    ap.add_argument("--outdir", help="default: <YYYYMMDD>_primer_evaluation next to the CSV")
    ap.add_argument("--no-blast", action="store_true")
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    primers_path = Path(args.primers).resolve()
    outdir = Path(args.outdir) if args.outdir else primers_path.parent / f"{dt.date.today():%Y%m%d}_primer_evaluation"
    outdir.mkdir(parents=True, exist_ok=True)
    _setup_logging(outdir, verbose=False)
    designs = None
    if args.designs:
        designs = pd.read_csv(Path(args.designs) / "summary.tsv", sep="\t")
    tables = evaluate(cfg, read_primers(primers_path), designs, outdir, use_blast=not args.no_blast)
    v = tables["verdict"]
    if not v.empty:
        print(v[["gene", "verdict", "criteria_failed"]].to_string(index=False))
    print(f"outputs: {outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
