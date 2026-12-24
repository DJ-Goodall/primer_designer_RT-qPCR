"""Pass/fail for pre-mRNA sets: rtqpcr_designer's in-silico PCR, read the other way round.

For a mature-mRNA assay the gene's transcripts are the target and its genomic
locus is contamination.  Here the genomic locus *is* the template sequence, and
a product on any spliced RefSeq transcript means mature RNA would be detected.
"""

from __future__ import annotations

from rtqpcr_designer.specificity import GDNA_LOCUS_PAD, SpecificityScreen, classify_product, find_products

from .design import PreSet
from .template import PreTarget


def _curated(acc: str) -> bool:
    return acc[:3] in ("NM_", "NR_")


def _at_own_locus(x, loc: dict) -> bool:
    return x.subject == loc["chrom"] and loc["start"] - GDNA_LOCUS_PAD <= x.five <= loc["end"] + GDNA_LOCUS_PAD


def evaluate_set(s: PreSet, pt: PreTarget, screen: SpecificityScreen, cfg: dict, transcripts: list[str]) -> None:
    """Attach specificity results and decide pass/fail. ``transcripts``: every RefSeq accession of the gene."""
    b = cfg["blast"]
    t, fail_mm = pt.pre, b["fail_max_mismatches"]
    fw, rv, rt = s.pair.fw, s.pair.rv, s.rt
    fails, warns = [], []
    prods = find_products([("fw", screen.sites(fw.seq)), ("rv", screen.sites(rv.seq))], b["max_product"], fail_mm)
    expect = tuple(sorted((pt.to_genome(s.pair.start), pt.to_genome(s.pair.end))))
    found = False
    for p in prods:
        c = classify_product(p, t)
        if c in ("target", "isoform", "readthrough"):
            c = "mature_rna"
        elif c == "gdna_target":
            c = "premrna_target" if (p["start"], p["end"]) == expect else "extra_locus_product"
            found |= c == "premrna_target"
        p["class"] = c
    off = [p for p in prods if p["class"] in ("off_target_tx", "off_target_gdna")]
    for tier, out, code in (("strong", fails, "OFFTARGET_PRODUCT"), ("weak", warns, "WEAK_OFFTARGET")):
        hit = [p for p in off if p["tier"] == tier]
        if hit:
            names = sorted({p["gene"] or p["subject"] for p in hit})
            out.append(f"{code}({len(hit)}: {', '.join(names[:5])})")
    mature = sorted({p["subject"] for p in prods if p["class"] == "mature_rna"})
    if mature:
        fails.append(f"MATURE_PRODUCT({', '.join(mature[:4])})")
    if not found:
        warns.append("TARGET_NOT_DETECTED")
    extra = sorted({p["size"] for p in prods if p["class"] == "extra_locus_product"})
    if extra:
        warns.append(f"EXTRA_LOCUS_PRODUCT({','.join(map(str, extra[:4]))} bp)")

    # RT primer. Other genes' introns are only in the genome, so genomic sites count as well as transcripts.
    rt_sites = screen.sites(rt.seq)
    own_tx = sorted({x.subject for x in rt_sites if x.kind == "tx" and x.gene == t.gene and x.strand == "-"})
    other = sorted({f"{x.gene or x.subject}({x.mm}mm)" for x in rt_sites if x.mm <= fail_mm
                    and ((x.kind == "tx" and x.gene != t.gene and x.strand == "-")
                         or (x.kind == "genome" and not _at_own_locus(x, t.locus)))})
    if own_tx:
        warns.append(f"RT_BINDS_MATURE({', '.join(own_tx[:4])})")
    if other:
        warns.append(f"RT_OFFTARGET_SITES({len(other)})")
    if not any(x.kind == "genome" and x.five == pt.to_genome(rt.end) for x in rt_sites):
        warns.append("RT_TARGET_NOT_DETECTED")

    # Isoforms whose mature form carries the forward primer's exon: transcribed
    # through this boundary for certain. One that lacks it may start downstream.
    with_exon = {x.subject for x in screen.sites(fw.seq, 1) if x.kind == "tx" and x.gene == t.gene and x.strand == "+"}
    curated = [a for a in transcripts if _curated(a)]
    covered = [a for a in curated if a in with_exon]
    coverage = ""
    if s.assay != "intronic":
        coverage = f"{len(covered)}/{len(curated)}"
        if len(covered) < len(curated):
            warns.append(f"ISOFORM_COVERAGE({coverage})")
    s.specificity = {"products": prods, "isoforms": [], "rt_offtarget": other, "rt_isoforms": [],
                     "mature": mature, "coverage": coverage,
                     "not_covered": [a for a in curated if a not in with_exon] if coverage else []}
    s.warnings += warns + fails
    s.blast_status = "fail" if fails else "pass"
