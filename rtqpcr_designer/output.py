"""Tables written for each run: TSVs (machine-readable, read by the R report) and one xlsx."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import seqtools
from .design import DesignSet, Oligo
from .targets import Target

ROLE_LABEL = {"rt": "RT_rv", "fw": "qPCR_fw", "rv": "qPCR_rv"}
KIND_LABEL = {"linked": "RT + qPCR", "qpcr": "qPCR only", "rt": "RT only"}


def oligo_name(t: Target, s: DesignSet, o: Oligo) -> str:
    return f"{t.name}_set{s.rank}_{ROLE_LABEL[o.role]}"


def _w(items: list[str]) -> str:
    return "; ".join(items)


def build_tables(targets: list[Target], options: dict[str, list[DesignSet]],
                 picks: dict[str, DesignSet], pool_rows: list[dict], stats: list[dict],
                 cfg: dict) -> dict[str, pd.DataFrame]:
    by_key = {t.key: t for t in targets}
    summary, oligos, products = [], [], []
    for key, opts in options.items():
        t = by_key[key]
        for s in opts:
            rec = picks.get(key) is s
            sid = f"{t.name}_set{s.rank}"
            row = {
                "set_id": sid, "target": key, "gene": t.gene, "accession": t.accession,
                "design": KIND_LABEL[s.kind], "option": s.rank, "recommended": rec,
                "specificity": s.blast_status,
            }
            for o in s.oligos:
                lab = ROLE_LABEL[o.role]
                row[f"{lab}_name"] = oligo_name(t, s, o)
                row[f"{lab}_seq_5to3"] = o.seq
                row[f"{lab}_pos"] = f"{o.start}-{o.end}"
                row[f"{lab}_len"] = o.length
                row[f"{lab}_Tm"] = o.tm
                row[f"{lab}_GC"] = o.gc
            if s.pair:
                p = s.pair
                row.update({
                    "amplicon_bp": p.size, "amplicon_pos": f"{p.start}-{p.end}",
                    "amplicon_region": p.cds_label, "exon_junction": p.junction_label,
                    "gDNA_product_bp": p.gdna_size if p.gdna_size is not None else "",
                    "amplicon_GC": round(seqtools.gc_percent(p.amplicon), 1),
                    "amplicon_melt_Tm_est": round(seqtools.amplicon_tm(p.amplicon, cfg["design"]["qpcr_primer"]["conditions"]["mv_mM"]), 1),
                    "pair_Tm_diff": p.tm_diff,
                    "pair_dimer_dG": p.het.get("dg"), "pair_dimer_3p_dG": p.het.get("dg_3p"),
                })
            if s.rt:
                row["cDNA_length"] = s.cdna_length
            if s.kind == "linked":
                row["RT_gap_nt"] = s.gap
                row["RTxfw_3p_dG"] = s.cross["rt_fw"]["dg_3p"]
                row["RTxrv_3p_dG"] = s.cross["rt_rv"]["dg_3p"]
            sp = s.specificity
            if sp:
                if s.pair:
                    row["isoforms_amplified"] = _w(sp.get("isoforms", []))
                if s.kind == "linked":
                    row["isoforms_detected_by_set"] = _w(sp.get("rt_isoforms", []))
                if s.rt:
                    row["RT_offtarget_sites"] = _w(sp.get("rt_offtarget", [])[:10])
                for pr in sp.get("products", []):
                    products.append({"set_id": sid, "target": key, **pr})
            row["penalty"] = s.penalty
            row["n_warnings"] = len(s.all_warnings())
            row["warnings"] = _w(s.all_warnings())
            summary.append(row)
            for o in s.oligos:
                oligos.append({
                    "name": oligo_name(t, s, o), "set_id": sid, "target": key, "gene": t.gene,
                    "option": s.rank, "recommended": rec, "role": ROLE_LABEL[o.role],
                    "sequence_5to3": o.seq, "length": o.length, "start": o.start, "end": o.end,
                    "binds_strand": "sense (mRNA)" if o.role == "fw" else "antisense",
                    "Tm": o.tm, "GC": o.gc, "end_3p_pentamer_dG": o.end_dg,
                    "hairpin_Tm": o.hairpin_tm, "hairpin_dG": o.hairpin_dg,
                    "self_dimer_dG": o.self_dg, "self_dimer_3p_dG": o.self3_dg,
                    "spans_junction": o.junction, "primer3_penalty": o.penalty,
                    "warnings": _w(o.warnings),
                })
    order_rows = []
    for key, s in picks.items():
        t = by_key[key]
        for o in s.oligos:
            order_rows.append({"name": oligo_name(t, s, o), "sequence_5to3": o.seq, "length": o.length,
                               "Tm": o.tm, "target": key, "set_id": f"{t.name}_set{s.rank}"})
    tgt_rows, exon_rows = [], []
    for t in targets:
        tgt_rows.append({
            "target": t.key, "gene": t.gene, "accession": t.accession, "length": t.length,
            "design": KIND_LABEL[t.mode], "options_requested": t.n_options,
            "options_delivered": len(options.get(t.key, [])),
            "CDS": f"{t.cds[0]}-{t.cds[1]}" if t.cds else "", "CDS_source": t.cds_source,
            "exon_map": t.exon_map_status, "n_exons": len(t.exons),
            "locus": f"{t.locus['chrom']}:{t.locus['start']}-{t.locus['end']}({t.locus['strand']})" if t.locus else "",
            "qpcr_region": f"{t.qpcr_region[0]}-{t.qpcr_region[1]}" if t.qpcr_region else "",
            "rt_region": f"{t.rt_region[0]}-{t.rt_region[1]}" if t.rt_region else "",
            "notes": _w(t.notes), "description": t.description,
        })
        jmap = {j.number: j for j in t.junctions}
        for e in t.exons:
            j = jmap.get(e.number)
            exon_rows.append({
                "target": t.key, "gene": t.gene, "exon": e.number, "tx_start": e.start, "tx_end": e.end,
                "chrom": e.chrom, "g_start": e.g_start, "g_end": e.g_end,
                "junction_after": f"J{j.number}" if j else "",
                "junction_range": f"{j.lo}-{j.hi}" if j else "",
                "splice_signal": j.signal if j else "",
                "intron_after_bp": (j.intron_len if j and j.intron_len is not None else ""),
            })
    log_rows = []
    for st in stats:
        log_rows.append({k: (v if not isinstance(v, dict) else "; ".join(f"{a}: {b}" for a, b in v.items()))
                         for k, v in st.items()})
    return {
        "summary": pd.DataFrame(summary),
        "oligos": pd.DataFrame(oligos),
        "recommended_order": pd.DataFrame(order_rows),
        "pool_crosscheck": pd.DataFrame(pool_rows),
        "specificity_products": pd.DataFrame(products),
        "targets": pd.DataFrame(tgt_rows),
        "exons": pd.DataFrame(exon_rows),
        "design_log": pd.DataFrame(log_rows),
    }


SHEETS = [
    ("summary", "Summary"), ("recommended_order", "Recommended_order"), ("oligos", "Oligos"),
    ("specificity_products", "Specificity_products"), ("pool_crosscheck", "Pool_crosscheck"),
    ("targets", "Targets"), ("exons", "Exons"), ("design_log", "Design_log"),
]


def write_outputs(tables: dict[str, pd.DataFrame], params: pd.DataFrame, outdir: Path) -> Path:
    for name, df in tables.items():
        df.to_csv(outdir / f"{name}.tsv", sep="\t", index=False)
    params.to_csv(outdir / "parameters.tsv", sep="\t", index=False)
    xlsx = outdir / "primer_designs.xlsx"
    with pd.ExcelWriter(xlsx, engine="xlsxwriter") as xw:
        wb = xw.book
        head = wb.add_format({"bold": True, "bg_color": "#DDE6F0", "border": 1, "text_wrap": True, "valign": "top"})
        mono = wb.add_format({"font_name": "Consolas"})
        rec_fmt = wb.add_format({"bg_color": "#E8F4E8"})
        fail_fmt = wb.add_format({"font_color": "#9C0006", "bg_color": "#FFC7CE"})
        for key, sheet in SHEETS + [("parameters", "Parameters")]:
            df = params if key == "parameters" else tables[key]
            if df.empty:
                df = pd.DataFrame({"info": ["(no rows)"]})
            df.to_excel(xw, sheet_name=sheet, index=False)
            ws = xw.sheets[sheet]
            for ci, col in enumerate(df.columns):
                ws.write(0, ci, col, head)
                width = min(60, max(10, len(str(col)) + 2,
                                    int(df[col].astype(str).str.len().quantile(0.9)) + 2 if len(df) else 10))
                ws.set_column(ci, ci, width, mono if "seq" in col else None)
            ws.freeze_panes(1, 0)
            ws.autofilter(0, 0, len(df), max(len(df.columns) - 1, 0))
            if "recommended" in df.columns and len(df):
                ci = list(df.columns).index("recommended")
                col = chr(ord("A") + ci) if ci < 26 else None
                if col:
                    ws.conditional_format(1, 0, len(df), len(df.columns) - 1,
                                          {"type": "formula", "criteria": f"=${col}2=TRUE", "format": rec_fmt})
            if "specificity" in df.columns and len(df):
                ci = list(df.columns).index("specificity")
                ws.conditional_format(1, ci, len(df), ci,
                                      {"type": "cell", "criteria": "==", "value": '"fail"', "format": fail_fmt})
    return xlsx
