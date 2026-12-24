"""Result tables: rtqpcr_designer's tables and workbook, with the columns that describe a pre-mRNA assay."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pandas as pd

from rtqpcr_designer import output as base

from .design import BOUNDARY
from .template import PreTarget

XLSX = "premRNA_primer_designs.xlsx"


def build_tables(pts: list[PreTarget], options: dict, picks: dict, pool_rows: list[dict], stats: list[dict],
                 cfg: dict, existing: dict) -> dict[str, pd.DataFrame]:
    # For the target and exon tables the spliced coordinates and junctions are put back.
    targets = [replace(pt.pre, junctions=pt.mrna.junctions) for pt in pts]
    tables = base.build_tables(targets, options, picks, pool_rows, stats, cfg)
    by_id = {f"{pt.pre.name}_set{s.rank}": (pt, s) for pt in pts for s in options.get(pt.key, [])}

    if len(tables["summary"]):
        df = tables["summary"].drop(columns=["isoforms_amplified", "isoforms_detected_by_set"], errors="ignore")
        df = df.rename(columns={"exon_junction": "splice_site", "gDNA_product_bp": "gDNA_product_bp_same_as_target",
                                "cDNA_length": "cDNA_length_unspliced"})
        df["design"] = "pre-mRNA RT + qPCR"
        rows = []
        for sid in df["set_id"]:
            pt, s = by_id[sid]
            site = next(x for x in pt.sites if x.number == s.intron)
            g = sorted((pt.to_genome(s.pair.start), pt.to_genome(s.pair.end)))
            ids = existing.get(pt.mrna.gene, (None, {}))[1]
            rows.append({
                "assay": s.assay, "intron": s.intron, "intron_bp": site.intron_len,
                "nt_transcribed_at_amplicon_end": s.pair.end,
                "amplicon_genomic": f"{pt.pre.locus['chrom']}:{g[0]}-{g[1]}({pt.pre.locus['strand']})",
                "cDNA_length_if_upstream_spliced": s.cdna_min,
                "curated_isoforms_with_this_exon": s.specificity.get("coverage", ""),
                "curated_isoforms_without_it": base._w(s.specificity.get("not_covered", [])),
                "mature_RNA_products": len(s.specificity.get("mature", [])),
                "mature_mRNA_partner_set": " / ".join(ids[r] for r in ("rt", "fw", "rv") if r in ids),
            })
        extra = pd.DataFrame(rows, index=df.index)
        at = list(df.columns).index("specificity") + 1
        tables["summary"] = pd.concat([df.iloc[:, :at], extra, df.iloc[:, at:]], axis=1)
    if len(tables["oligos"]):
        site_of = {sid: s for sid, (_, s) in by_id.items()}
        o = tables["oligos"].drop(columns=["spans_junction"])
        o.insert(list(o.columns).index("binds_strand"), "lies_in",
                 [f"exon {site_of[i].intron}" if r == "qPCR_fw" and site_of[i].assay == BOUNDARY
                  else f"intron {site_of[i].intron}" for i, r in zip(o["set_id"], o["role"])])
        tables["oligos"] = o.rename(columns={"start": "premRNA_start", "end": "premRNA_end"})

    exons = tables["exons"]
    if len(exons):
        pos = [p for pt in pts for p in pt.exon_pos]
        exons["premRNA_start"], exons["premRNA_end"] = [p[0] for p in pos], [p[1] for p in pos]
        chosen: dict[tuple[str, int], int] = {}
        for pt, s in by_id.values():
            chosen[(pt.key, s.intron)] = chosen.get((pt.key, s.intron), 0) + 1
        exons["options_at_intron_after"] = [chosen.get((t, n), 0) for t, n in zip(exons["target"], exons["exon"])]
    tables["targets"] = tables["targets"].drop(columns=["CDS", "CDS_source", "qpcr_region", "rt_region"]) \
        .rename(columns={"length": "premRNA_length"})
    tables["targets"]["design"] = "pre-mRNA RT + qPCR"
    return tables


def write_outputs(tables: dict[str, pd.DataFrame], params: pd.DataFrame, outdir: Path) -> Path:
    return base.write_outputs(tables, params, outdir).rename(outdir / XLSX)
