"""Offline tests for fetch_targets: transcript choice and the SnapGene writer."""

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest

from rtqpcr_designer.fetch_targets import (FetchError, _note_label, choose_transcript, feature_name,
                                           write_snapgene)


def product(*transcripts):
    return {"symbol": "GENE", "gene_id": "1", "transcripts": [
        {"accession_version": acc, "name": f"variant {i}", "length": 1000, **({"select_category": cat} if cat else {})}
        for i, (acc, cat) in enumerate(transcripts, 1)
    ]}


# -- choosing the transcript ----------------------------------------------------

def test_mane_select_wins_over_refseq_select():
    p = product(("NM_000001.1", "REFSEQ_SELECT"), ("NM_000002.3", "MANE_SELECT"), ("NM_000003.1", None))
    c = choose_transcript(p)
    assert (c.accession, c.rule) == ("NM_000002.3", "MANE Select")


def test_refseq_select_is_the_fallback():
    c = choose_transcript(product(("NM_000001.1", None), ("NM_000002.2", "REFSEQ_SELECT")))
    assert (c.accession, c.rule) == ("NM_000002.2", "RefSeq Select")


def test_no_select_transcript_is_an_error_not_a_guess():
    with pytest.raises(FetchError, match="--accession GENE="):
        choose_transcript(product(("NM_000001.1", None), ("NM_000002.1", None)))


def test_override_without_version_resolves_to_the_listed_version():
    p = product(("NM_000001.4", None), ("NM_000002.3", "MANE_SELECT"))
    c = choose_transcript(p, "NM_000001")
    assert (c.accession, c.rule) == ("NM_000001.4", "--accession")


def test_override_must_exist_when_unversioned():
    with pytest.raises(FetchError, match="not one of its transcripts"):
        choose_transcript(product(("NM_000001.4", "MANE_SELECT")), "NM_999999")


# -- feature names ------------------------------------------------------------------

def test_note_labels_from_refseq_notes():
    assert _note_label("N-linked (GlcNAc...) asparagine. /evidence=ECO:0000255; propagated from "
                       "UniProtKB/Swiss-Prot (P37173.2); glycosylation site") == "glycosylation site"
    assert _note_label("propagated from UniProtKB/Swiss-Prot (P37173.2); Region: Sufficient for "
                       "interaction with CLU. /evidence=ECO:0000269|PubMed:8555189") == \
        "Sufficient for interaction with CLU"
    assert _note_label("upstream in-frame stop codon") == "upstream in-frame stop codon"


def test_feature_names():
    def f(type_, **q):
        return SeqFeature(FeatureLocation(0, 3, 1), type=type_, qualifiers={k: [v] for k, v in q.items()})
    assert feature_name(f("exon"), 3) == "exon 3"
    assert feature_name(f("mat_peptide", product="GTPase HRas. /id=PRO_0000042996")) == "GTPase HRas"
    assert feature_name(f("regulatory", regulatory_class="polyA_signal_sequence")) == "polyA signal sequence"
    assert feature_name(f("CDS", product="TGF-beta receptor type-2 isoform B precursor")) == \
        "TGF-beta receptor type-2 isoform B precursor"


# -- SnapGene writer ------------------------------------------------------------------

def test_snapgene_round_trip(tmp_path):
    seq = "GGCC" + "ATGAAACCCGGGTTTTAA" + "ACGTACGTAC" * 3
    rec = SeqRecord(Seq(seq), id="NM_000001.1", description="Homo sapiens test gene (GENE), mRNA")
    rec.annotations["data_file_division"] = "PRI"
    rec.features = [
        SeqFeature(FeatureLocation(0, len(seq), 1), type="source", qualifiers={"organism": ["Homo sapiens"]}),
        SeqFeature(FeatureLocation(0, len(seq), 1), type="gene", qualifiers={"gene": ["GENE"]}),
        SeqFeature(FeatureLocation(0, 10, 1), type="exon", qualifiers={"gene": ["GENE"]}),
        SeqFeature(FeatureLocation(10, len(seq), 1), type="exon", qualifiers={"gene": ["GENE"]}),
        SeqFeature(FeatureLocation(4, 22, 1), type="CDS",
                   qualifiers={"product": ["test protein"], "codon_start": ["1"], "translation": ["MKPGF"]}),
        SeqFeature(FeatureLocation(30, 31, 1), type="polyA_site", qualifiers={}),
    ]
    path = tmp_path / "GENE.dna"
    write_snapgene(rec, path, comment="a <comment> & more")

    back = SeqIO.read(path, "snapgene")
    assert str(back.seq) == seq
    assert back.annotations["topology"] == "linear"
    feats = {(f.type, int(f.location.start), int(f.location.end)) for f in back.features}
    assert ("CDS", 4, 22) in feats and ("exon", 10, len(seq)) in feats and ("polyA_site", 30, 31) in feats
    assert not any(f.type == "source" for f in back.features)
    cds = next(f for f in back.features if f.type == "CDS")
    assert cds.qualifiers["label"] == ["test protein"] and cds.location.strand == 1
    # Same cookie packet as the targets made in SnapGene itself.
    assert path.read_bytes()[:19] ==b"\x09\x00\x00\x00\x0eSnapGene\x00\x01\x00\x0f\x00\x14"
