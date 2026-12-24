"""Tests for premrna_designer: coordinates, the mature-RNA exclusion, and that QC settings match rtqpcr_designer."""

from pathlib import Path

import pytest
import yaml

from premrna_designer import config as cfgmod
from premrna_designer import design, specificity, template
from premrna_designer.design import BOUNDARY, INTRONIC, PreSet
from premrna_designer.existing import clashes, load_existing
from premrna_designer.template import IntronSite, PreTarget
from rtqpcr_designer import config as basecfg
from rtqpcr_designer import seqtools
from rtqpcr_designer.design import Oligo, Pair
from rtqpcr_designer.specificity import Site
from rtqpcr_designer.targets import Exon, Target
from rtqpcr_designer.thermo import Thermo

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "premrna_config.yaml"


@pytest.fixture
def cfg():
    return cfgmod.load_config(CONFIG)


def pretarget(seq="A" * 1000, strand="+", sites=()):
    t = Target(key="T", folder=Path("."), fasta=Path("t.fa"), accession="NM_000001.1", gene="GENE", description="",
               seq=seq, name="GENE_premRNA", want_rt=True, want_qpcr=True)
    t.exon_map_status = "mapped"
    t.locus = {"chrom": "chr1", "strand": strand, "start": 10_001, "end": 10_000 + len(seq)}
    return PreTarget(mrna=t, pre=t, sites=list(sites), g_start=10_001, g_end=10_000 + len(seq), exon_pos=[])


# -- settings --------------------------------------------------------------------

def test_design_and_qc_settings_are_those_of_the_mature_pipeline(cfg):
    mature = basecfg.load_config(ROOT / "config" / "config.yaml")
    assert cfg["qc"] == mature["qc"]
    for key in mature["design"]:
        if key != "ranking":
            assert cfg["design"][key] == mature["design"][key], key
    assert {k: v for k, v in cfg["blast"].items() if k != "word_size"} == \
           {k: v for k, v in mature["blast"].items() if k != "word_size"}


def test_loading_does_not_change_the_mature_defaults(cfg):
    assert "premrna" not in basecfg.DEFAULTS and "rt_targets" in basecfg.DEFAULTS
    assert basecfg.DEFAULTS["design"]["ranking"] == ["cds", "exon_junction", "warnings", "penalty"]


@pytest.mark.parametrize("bad, message", [
    ({"premrna_targets": []}, "premrna_targets"),
    ({"premrna_targets": ["X"], "rt_targets": ["X"]}, "rt_targets"),
    ({"premrna_targets": ["X"], "targets": {"X": {"qpcr_region": [1, 2]}}}, "qpcr_region"),
    ({"premrna_targets": ["X"], "targets": {"X": {"introns": [0]}}}, "introns"),
    ({"premrna_targets": ["X"], "blast": {"enabled": False}}, "blast.enabled"),
])
def test_bad_configs_are_rejected(tmp_path, bad, message):
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump(bad))
    with pytest.raises(basecfg.ConfigError, match=message):
        cfgmod.load_config(p)


# -- coordinates -----------------------------------------------------------------

def test_exon_positions_on_both_strands():
    plus = [Exon(1, 1, 10, "chr1", 101, 110), Exon(2, 11, 30, "chr1", 201, 220)]
    assert template.exon_positions(plus, 101, 220, "+") == [(1, 10), (101, 120)]
    minus = [Exon(1, 1, 10, "chr1", 211, 220), Exon(2, 11, 30, "chr1", 101, 120)]
    assert template.exon_positions(minus, 101, 220, "-") == [(1, 10), (101, 120)]


def test_to_genome_on_both_strands():
    assert pretarget(strand="+").to_genome(1) == 10_001
    assert pretarget(strand="-").to_genome(1) == 11_000
    assert pretarget(strand="-").to_genome(1000) == 10_001


def test_repeat_positions_counts_depth():
    hits = [(1, 100)] + [(40, 60)] * 4
    assert template.repeat_positions(hits, 5) == set(range(40, 61))
    assert template.repeat_positions(hits, 6) == set()


def test_boundary_regions_never_cross_the_boundary(cfg):
    site = IntronSite(number=1, exon_start=1, boundary=400, intron_end=5000, tx_end=400)
    r = design.regions(site, cfg, BOUNDARY)
    assert r["fw"][1] == 400 and r["rv"][0] == r["rt"][0] == 401
    r = design.regions(site, cfg, INTRONIC)
    assert min(lo for lo, _ in r.values()) == 401
    short = IntronSite(number=1, exon_start=350, boundary=400, intron_end=460, tx_end=400)
    r = design.regions(short, cfg, BOUNDARY)
    assert r["fw"][0] == 350 and r["rv"][1] == r["rt"][1] == 460


# -- real sequence through primer3 -------------------------------------------------

def test_designed_sets_cross_the_boundary_and_avoid_closed_bases(cfg):
    mrna = "".join(open(ROOT / "targets" / "TGFBR2_NM_003242" / "TGFBR2.fasta").read().split("\n")[1:]).upper()
    blocked = set(range(1120, 1140))
    site = IntronSite(number=1, exon_start=1, boundary=1000, intron_end=len(mrna), tx_end=1000, blocked=blocked)
    pt = pretarget(seq=mrna, sites=[site])
    cfg["design"]["max_pairs_evaluated"] = cfg["design"]["max_rt_evaluated"] = 40
    sets, stats = design.design_target(pt, cfg, BOUNDARY)
    assert sets and stats[0]["ranked_sets"] == len(sets)
    for s in sets[:50]:
        fw, rv, rt = s.pair.fw, s.pair.rv, s.rt
        assert fw.end <= 1000 < rv.start and rv.end < rt.start
        assert 80 <= s.pair.size <= 150 and 20 <= s.gap <= 300
        assert fw.seq == mrna[fw.start - 1:fw.end]
        for o in (rv, rt):
            assert o.seq == seqtools.revcomp(mrna[o.start - 1:o.end])
            assert not blocked & set(range(o.start, o.end + 1))


# -- pass / fail -------------------------------------------------------------------

class FakeScreen:
    def __init__(self, sites):
        self._s = sites

    def sites(self, seq, max_mm=None):
        return self._s.get(seq, [])


def make_set(assay=BOUNDARY):
    fw = Oligo("FW", 101, 120, "fw", 60, 50, 0, 0)
    rv = Oligo("RV", 181, 200, "rv", 60, 50, 0, 0)
    rt = Oligo("RT", 301, 328, "rt", 65, 50, 0, 0)
    pair = Pair(fw, rv, 100, "", 0, 0, "", 0, "", 100, 0)
    return PreSet(target="T", kind="linked", pair=pair, rt=rt, intron=1, assay=assay)


def genomic(five, three, strand, subject="chr1"):
    return Site(subject, "genome", "", "", strand, five, three, 0, 0)


def own_sites():
    """Sites of make_set() on a plus-strand locus starting at 10,001."""
    return {"FW": [genomic(10_101, 10_120, "+"), Site("NM_000001.1", "tx", "GENE", "", "+", 101, 120, 0, 0)],
            "RV": [genomic(10_200, 10_181, "-")], "RT": [genomic(10_328, 10_301, "-")]}


def test_clean_set_passes_without_warnings(cfg):
    s = make_set()
    specificity.evaluate_set(s, pretarget(), FakeScreen(own_sites()), cfg, ["NM_000001.1"])
    assert s.blast_status == "pass" and s.warnings == []
    assert [p["class"] for p in s.specificity["products"]] == ["premrna_target"]


def test_product_on_a_spliced_transcript_fails(cfg):
    sites = own_sites()
    sites["RV"].append(Site("NR_5.1", "tx", "GENE", "", "-", 200, 181, 0, 0))
    sites["FW"].append(Site("NR_5.1", "tx", "GENE", "", "+", 101, 120, 0, 0))
    s = make_set()
    specificity.evaluate_set(s, pretarget(), FakeScreen(sites), cfg, ["NM_000001.1"])
    assert s.blast_status == "fail" and any(w.startswith("MATURE_PRODUCT(NR_5.1") for w in s.warnings)


def test_off_target_locus_fails_and_missing_target_is_flagged(cfg):
    sites = own_sites()
    sites["FW"], sites["RV"] = [genomic(500, 519, "+", "chr2")], [genomic(650, 631, "-", "chr2")]
    s = make_set()
    specificity.evaluate_set(s, pretarget(), FakeScreen(sites), cfg, ["NM_000001.1"])
    assert s.blast_status == "fail" and "TARGET_NOT_DETECTED" in s.warnings


def test_rt_sites_in_other_introns_and_missed_isoforms_are_flagged(cfg):
    sites = own_sites()
    sites["RT"].append(genomic(900, 873, "-", "chr7"))
    s = make_set()
    specificity.evaluate_set(s, pretarget(), FakeScreen(sites), cfg, ["NM_000001.1", "NM_000002.1", "XM_3.1"])
    assert s.blast_status == "pass"
    assert "RT_OFFTARGET_SITES(1)" in s.warnings and "ISOFORM_COVERAGE(1/2)" in s.warnings


def test_final_rank_puts_the_earliest_intron_first():
    a, b = make_set(), make_set()
    a.intron, a.penalty = 2, 0.1
    b.intron, b.penalty, b.warnings = 1, 9.0, ["X"]
    assert design.rank([a, b], ["warnings", "penalty"]) == [b, a]


# -- existing primers ----------------------------------------------------------------

def test_existing_sets_come_from_the_database(cfg):
    th = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    ex = load_existing(ROOT / "primer_database" / "primers_database.csv", th, th)
    assert set(ex) == {"ACTB", "GAPDH", "B2M", "BCL2", "HRAS", "KRAS", "TGFBR2", "MYC", "VEGFA", "SMARCAL1"}
    assert ex["MYC"][1] == {"rt": "dg055", "fw": "dg056", "rv": "dg057"}


def test_clash_with_an_existing_set_is_found(cfg):
    th = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    existing = [s for s, _ in load_existing(ROOT / "primer_database" / "primers_database.csv", th, th).values()]
    partner = Oligo(seqtools.revcomp(existing[0].rt.seq), 1, 31, "fw", 60, 50, 0, 0)
    assert clashes(partner, existing, cfg["qc"], th, th)
    assert not clashes(Oligo("A" * 20, 1, 20, "fw", 60, 50, 0, 0), existing, cfg["qc"], th, th)


def test_final_rank_counts_a_clash_as_a_warning():
    a, b = make_set(), make_set()
    a.n_clash, a.penalty, b.penalty = 1, 0.1, 5.0
    assert design.rank([a, b], ["warnings", "penalty"]) == [b, a]


def test_later_introns_are_designed_only_when_needed(cfg):
    mrna = "".join(open(ROOT / "targets" / "TGFBR2_NM_003242" / "TGFBR2.fasta").read().split("\n")[1:]).upper()
    sites = [IntronSite(number=1, exon_start=1, boundary=1000, intron_end=2000, tx_end=1000),
             IntronSite(number=2, exon_start=2001, boundary=2500, intron_end=4000, tx_end=1500)]
    pt = pretarget(seq=mrna, sites=sites)
    cfg["design"]["max_pairs_evaluated"] = cfg["design"]["max_rt_evaluated"] = 40
    everything, all_stats = design.design_target(pt, cfg, BOUNDARY)
    first, stats = design.design_target(pt, cfg, BOUNDARY, enough=1)
    assert [s["intron"] for s in all_stats] == [1, 2] and [s["intron"] for s in stats] == [1]
    assert [s.key() for s in first] == [s.key() for s in everything if s.intron == 1]
