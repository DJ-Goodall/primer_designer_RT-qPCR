"""Unit tests for the parts whose mistakes would not be visible in the output:
coordinate conventions, junction logic, splice-site placement, in-silico PCR."""

from pathlib import Path

import pytest
import yaml

from rtqpcr_designer import config as cfgmod
from rtqpcr_designer import design, exons, seqtools
from rtqpcr_designer.design import Oligo
from rtqpcr_designer.specificity import Site, classify_product, find_products
from rtqpcr_designer.targets import Exon, Junction, Target
from rtqpcr_designer.thermo import Thermo

ROOT = Path(__file__).resolve().parent.parent


def make_target(seq: str, junctions=(), exons_=(), **kw) -> Target:
    t = Target(key="T", folder=Path("."), fasta=Path("t.fa"), accession="NM_000001.1", gene="GENE",
               description="", seq=seq, name="GENE", **kw)
    t.junctions = list(junctions)
    t.exons = list(exons_)
    t.exon_map_status = "mapped"
    return t


def oligo(role, start, end):
    return Oligo(seq="N" * (end - start + 1), start=start, end=end, role=role, tm=60, gc=50, penalty=0, end_dg=0)


# -- sequence utilities --------------------------------------------------------

def test_revcomp_and_gc():
    assert seqtools.revcomp("AACGTT") == "AACGTT"
    assert seqtools.revcomp("ATGC") == "GCAT"
    assert seqtools.gc_percent("GGCCAT") == pytest.approx(66.666, abs=0.01)


def test_longest_orf_includes_stop():
    seq = "CC" + "ATG" + "AAA" * 60 + "TAA" + "GG"
    assert seqtools.longest_orf(seq) == (3, 3 + 3 + 180 + 3 - 1)


def test_pqs_both_strands():
    g4 = "GGGTTGGGTTGGGTTGGG"
    assert seqtools.find_pqs("AA" + g4 + "AA") == [(3, 20, "+")]
    assert seqtools.find_pqs(seqtools.revcomp(g4), "-")[0][2] == "-"
    assert seqtools.find_pqs("GGGTTGGGTTGGG") == []


def test_dinucleotide_repeat():
    assert seqtools.max_dinucleotide_repeat("CCATATATATGG") == 4
    assert seqtools.max_dinucleotide_repeat("AAAAAA") == 1


# -- primer3 coordinates -------------------------------------------------------

def test_primer3_coordinates_match_sequence():
    cfg = cfgmod.load_config(ROOT / "config" / "config.yaml")
    seq = next(iter(open(ROOT / "targets" / "KRAS_NM_004985" / "KRAS.fasta").read().split("\n", 1)[1:])).replace("\n", "")
    t = make_target(seq.upper())
    th = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    for role in ("fw", "rv"):
        ols, _ = design.pick_oligos(t, role, cfg["design"]["qpcr_primer"], cfg["qc"], th, (200, 700), 50)
        assert ols
        for o in ols:
            site = t.seq[o.start - 1:o.end]
            assert o.seq == (site if role == "fw" else seqtools.revcomp(site))
            assert 200 <= o.start and o.end <= 700
            assert cfg["design"]["qpcr_primer"]["tm"]["min"] <= o.tm <= cfg["design"]["qpcr_primer"]["tm"]["max"]


# -- exon junctions ------------------------------------------------------------

J = Junction(number=1, pos=100, lo=100, hi=100, intron_len=5000, signal="GT-AG")
JCFG = {"min_3prime_overlap": 5, "min_5prime_overlap": 7, "gdna_max_product": 1000}


def test_forward_primer_span_needs_3prime_overlap():
    assert design.oligo_spans(oligo("fw", 85, 105), J, 5, 7)       # 5 nt past the junction at the 3' end
    assert not design.oligo_spans(oligo("fw", 88, 104), J, 5, 7)   # only 4
    assert not design.oligo_spans(oligo("fw", 96, 116), J, 5, 7)   # 5' side only 5 (< 7)


def test_reverse_primer_span_is_mirrored():
    # rv 3' end is at its *start*: 5 nt upstream of the junction, 7+ downstream
    assert design.oligo_spans(oligo("rv", 96, 115), J, 5, 7)
    assert not design.oligo_spans(oligo("rv", 97, 115), J, 5, 7)
    assert not design.oligo_spans(oligo("rv", 90, 105), J, 5, 7)   # downstream (5') side only 5


def test_ambiguous_junction_must_hold_for_whole_range():
    jj = Junction(number=1, pos=100, lo=100, hi=103, intron_len=5000, signal="GT-AG")
    assert design.oligo_spans(oligo("fw", 85, 108), jj, 5, 7)
    assert not design.oligo_spans(oligo("fw", 85, 105), jj, 5, 7)  # fails if the junction is at 103


def test_pair_junction_tiers():
    t = make_target("A" * 400, [J])
    fw, rv = oligo("fw", 50, 69), oligo("rv", 130, 149)
    tier, label, gdna = design.classify_pair_junction(fw, rv, t, JCFG, 100)
    assert tier == 0 and "flanks" in label and gdna == 5100
    short = make_target("A" * 400, [Junction(1, 100, 100, 100, 300, "GT-AG")])
    tier, label, gdna = design.classify_pair_junction(fw, rv, short, JCFG, 100)
    assert tier == 1 and gdna == 400
    fw2 = oligo("fw", 150, 169)
    rv2 = oligo("rv", 230, 249)
    t2 = make_target("A" * 400, [J], [Exon(1, 1, 100), Exon(2, 101, 400)])
    assert design.classify_pair_junction(fw2, rv2, t2, JCFG, 100)[:2] == (2, "within exon 2")


def test_junction_under_primer_5prime_end_is_not_protective():
    # KRAS-like case: the rv primer reaches only 4 nt past J at its 5' end, so it
    # still anneals to gDNA; the amplicon must not be called intron-flanking.
    t = make_target("A" * 400, [J])
    fw, rv = oligo("fw", 30, 49), oligo("rv", 85, 104)
    tier, label, gdna = design.classify_pair_junction(fw, rv, t, JCFG, 75)
    assert tier == 2 and "under rv" in label and gdna == 75


def test_cds_tiers():
    t = make_target("A" * 1000, cds=(100, 600))
    assert design.classify_cds(150, 250, t)[0] == 0
    assert design.classify_cds(50, 150, t)[0] == 1
    assert design.classify_cds(700, 800, t) == (2, "3'UTR")


# -- splice-site placement -------------------------------------------------------

def test_refine_places_junction_on_gt_ag():
    ex1, ex2 = "ACGTACGTTCAG", "GTCCATGAAC"
    intron = "GTAAGT" + "T" * 60 + "TTTCAG"
    locus = "NNNN" + ex1 + intron + ex2 + "NNNN"
    mrna = ex1 + ex2
    # locus: ex1 = 5..16, intron = 17..88, ex2 = 89..98 (1-based).
    # Each block overruns the junction by 2 nt, because the mRNA's "GT" after
    # exon 1 also matches the intron's GT, and the "AG" before exon 2 its AG.
    a = {"qs": 1, "qe": 14, "ss": 5, "se": 18}
    b = {"qs": 11, "qe": 22, "ss": 87, "se": 98}
    assert mrna[12:14] == locus[16:18] and mrna[10:12] == locus[86:88]
    pos, lo, hi, intron_len, sig = exons._refine(mrna, locus, a, b)
    assert (pos, lo, hi, intron_len, sig) == (12, 12, 12, 72, "GT-AG")


def test_merge_indels_joins_short_gaps():
    blocks = [{"qs": 1, "qe": 50, "ss": 101, "se": 150, "hi": 150, "bits": 90},
              {"qs": 51, "qe": 100, "ss": 153, "se": 202, "hi": 202, "bits": 90},     # 2-nt insertion in genome
              {"qs": 101, "qe": 150, "ss": 2000, "se": 2049, "hi": 2049, "bits": 90}]  # real intron
    m = exons._merge_indels(blocks)
    assert len(m) == 2 and m[0]["qe"] == 100 and m[0]["se"] == 202


# -- in-silico PCR ---------------------------------------------------------------

def site(subject, strand, five, three, kind="tx", gene="GENE"):
    return Site(subject=subject, kind=kind, gene=gene, title="", strand=strand, five=five, three=three, mm=0, mm3=0)


def test_products_need_facing_sites_within_size():
    fw = [site("NM_000001.1", "+", 100, 119)]
    rv = [site("NM_000001.1", "-", 219, 200), site("NM_000001.1", "-", 90, 71)]
    prods = find_products([("fw", fw), ("rv", rv)], 2000, 2)
    assert len(prods) == 1 and prods[0]["size"] == 120 and prods[0]["primers"] == "fw+rv"
    assert find_products([("fw", fw), ("rv", rv)], 100, 2) == []


def test_single_primer_can_make_a_product():
    p = [site("chr1", "+", 1000, 1019, kind="genome"), site("chr1", "-", 1300, 1281, kind="genome")]
    prods = find_products([("fw", p)], 2000, 2)
    assert len(prods) == 1 and prods[0]["primers"] == "fw+fw"


def test_product_classes():
    t = make_target("A" * 100)
    t.locus = {"chrom": "chr1", "strand": "+", "start": 10_000, "end": 20_000}
    base = {"title": "", "start": 15_000}
    assert classify_product({**base, "kind": "tx", "subject": "NM_000001.2", "gene": "GENE"}, t) == "target"
    assert classify_product({**base, "kind": "tx", "subject": "XM_9.1", "gene": "GENE"}, t) == "isoform"
    assert classify_product({**base, "kind": "tx", "subject": "NM_5.1", "gene": "OTHER"}, t) == "off_target_tx"
    assert classify_product({**base, "kind": "genome", "subject": "chr1", "gene": ""}, t) == "gdna_target"
    assert classify_product({**base, "kind": "genome", "subject": "chr2", "gene": ""}, t) == "off_target_gdna"


# -- config ------------------------------------------------------------------------

def test_unknown_config_key_is_rejected(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump({"qpcr_targets": ["X"], "design": {"amplicon": {"mn": 80}}}))
    with pytest.raises(cfgmod.ConfigError, match="design.amplicon.mn"):
        cfgmod.load_config(p)


def test_partial_config_inherits_defaults(tmp_path):
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump({"qpcr_targets": ["X"], "design": {"amplicon": {"max": 200}}}))
    cfg = cfgmod.load_config(p)
    assert cfg["design"]["amplicon"] == {"min": 80, "max": 200}
    assert cfg["design"]["cdna_min_length"] == 400
