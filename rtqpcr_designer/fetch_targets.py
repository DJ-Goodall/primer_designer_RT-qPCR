"""Fetch the major transcript of a gene from NCBI into targets/.

    python -m rtqpcr_designer.fetch_targets TGFBR2 SMARCAL1

For each gene symbol the transcript is chosen in this order:

1. ``--accession GENE=NM_...`` given on the command line;
2. the **MANE Select** transcript (one representative transcript per human
   protein-coding gene, agreed by NCBI and Ensembl; matches GRCh38 exactly);
3. the **RefSeq Select** transcript (genes without a MANE Select).

Nothing else is guessed: if neither exists the gene is skipped and its RefSeq
transcripts are listed, so an accession can be passed with ``--accession``.

Each target gets ``targets/<GENE>_<accession>/`` containing:

* ``<GENE>.fasta``  the NCBI FASTA, byte for byte as NCBI serves it (the
  pipeline reads this file);
* ``<GENE>.dna``    a SnapGene file with the GenBank annotation (CDS, exons,
  signal peptide, sites, polyA signals);
* ``source.json``   how and when the transcript was chosen: the accession, the
  selection rule, the gene's other transcripts and the URLs used.

Sources: NCBI Datasets v2 (gene product report, which carries the MANE / RefSeq
Select flag) and E-utilities efetch (FASTA and GenBank records). Set the
``NCBI_API_KEY`` environment variable to raise NCBI's rate limit.
"""

from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import os
import re
import struct
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from . import __version__
from .blasttools import BlastUnavailable, db_exists, find_exe
from .config import load_config, resolve_path

DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
USER_AGENT = f"rtqpcr_designer/{__version__} (fetch_targets)"

# Datasets select_category values, best first.
SELECT_ORDER = {"MANE_SELECT": "MANE Select", "REFSEQ_SELECT": "RefSeq Select"}


class FetchError(RuntimeError):
    pass


# -- NCBI access ------------------------------------------------------------------

def _get(url: str, params: dict | None = None, tries: int = 4) -> bytes:
    params = dict(params or {})
    key = os.environ.get("NCBI_API_KEY")
    headers = {"User-Agent": USER_AGENT}
    if key:
        if url.startswith(EUTILS):
            params["api_key"] = key
        else:
            headers["api-key"] = key
    full = url + ("?" + urllib.parse.urlencode(params) if params else "")
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(urllib.request.Request(full, headers=headers), timeout=60) as r:
                data = r.read()
            # E-utilities allow 3 requests/s without a key (10 with one).
            time.sleep(0.12 if key else 0.35)
            return data
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == tries:
                raise FetchError(f"{full}: HTTP {exc.code} {exc.reason}") from exc
        except urllib.error.URLError as exc:
            if attempt == tries:
                raise FetchError(f"{full}: {exc.reason}") from exc
        time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def gene_product_report(symbol: str, taxon: str) -> dict:
    """NCBI Datasets gene product report: gene info plus every transcript."""
    url = f"{DATASETS}/gene/symbol/{urllib.parse.quote(symbol)}/taxon/{urllib.parse.quote(taxon)}/product_report"
    data = json.loads(_get(url))
    reports = [r["product"] for r in data.get("reports", []) if "product" in r]
    exact = [p for p in reports if p.get("symbol", "").upper() == symbol.upper()]
    if not exact:
        raise FetchError(f"{symbol}: no gene with this official symbol in taxon {taxon} "
                         "(check the HGNC symbol; synonyms are not accepted)")
    if len(exact) > 1:
        ids = ", ".join(p["gene_id"] for p in exact)
        raise FetchError(f"{symbol}: several genes share this symbol (GeneIDs {ids})")
    return exact[0]


def efetch(accession: str, rettype: str) -> str:
    text = _get(f"{EUTILS}/efetch.fcgi", {"db": "nuccore", "id": accession, "rettype": rettype,
                                          "retmode": "text", "tool": "rtqpcr_designer"}).decode()
    if not text.strip() or text.lstrip().startswith(("Error", "<?xml", "{")):
        raise FetchError(f"efetch {accession} ({rettype}) returned no record: {text[:200]!r}")
    return text


# -- choosing the transcript ----------------------------------------------------

@dataclass
class Choice:
    accession: str       # with version
    rule: str            # "MANE Select" | "RefSeq Select" | "--accession"
    transcript: dict     # the Datasets transcript entry ({} if not in the report)


def choose_transcript(product: dict, override: str | None = None) -> Choice:
    """Pick the transcript to design on (see module docstring for the order)."""
    tx = product.get("transcripts", [])
    by_acc = {t["accession_version"]: t for t in tx}
    by_base = {t["accession_version"].split(".")[0]: t for t in tx}
    if override:
        t = by_acc.get(override) or by_base.get(override.split(".")[0], {})
        if "." not in override:
            if not t:
                raise FetchError(f"{product['symbol']}: {override} is not one of its transcripts; "
                                 "give the accession with its version (e.g. NM_000546.6)")
            override = t["accession_version"]
        return Choice(override, "--accession", t)
    for category, label in SELECT_ORDER.items():
        hits = [t for t in tx if t.get("select_category") == category]
        if hits:
            return Choice(hits[0]["accession_version"], label, hits[0])
    listing = "\n".join(f"    {t['accession_version']:<16} {t.get('name', ''):<24} {t.get('length', '')} nt"
                        for t in tx if t["accession_version"].startswith(("NM_", "NR_")))
    raise FetchError(f"{product['symbol']}: no MANE Select or RefSeq Select transcript. "
                     f"Choose one with --accession {product['symbol']}=<accession>:\n{listing or '    (none)'}")


# -- SnapGene .dna writer -------------------------------------------------------
#
# A .dna file is a series of packets: 1 type byte, a 4-byte big-endian length,
# then the payload. SnapGene recomputes everything else (enzyme sites, primer
# binding, history) when it opens the file, so only these packets are written:
#   0x09 cookie, 0x00 DNA, 0x08 sequence properties, 0x0A features, 0x06 notes.

FEATURE_COLORS = {
    "CDS": "#993366", "gene": "#ffff99", "exon": "#99ccff", "sig_peptide": "#ff9900",
    "mat_peptide": "#ffcc99", "misc_feature": "#c0c0c0", "regulatory": "#33cccc",
    "polyA_site": "#ff0000", "polyA_signal": "#ff0000", "5'UTR": "#ccffcc", "3'UTR": "#ccffcc",
}
INT_QUALIFIERS = {"codon_start", "transl_table", "number"}
# Bit flags of the DNA packet: 0x02 double-stranded, 0x04 Dam, 0x08 Dcm,
# 0x10 EcoKI methylation (linear). Same value as the hand-made targets.
DNA_FLAGS = 0x1E


def _packet(kind: int, payload: bytes) -> bytes:
    return struct.pack(">BI", kind, len(payload)) + payload


def _note_label(note: str) -> str:
    """Short label from a RefSeq /note ('...; glycosylation site' -> 'glycosylation site')."""
    clauses = [re.split(r"\s*/evidence=", c)[0].strip().rstrip(".") for c in note.split(";")]
    clauses = [c for c in clauses if c and not c.lower().startswith("propagated from")]
    regions = [c[len("Region:"):].strip() for c in clauses if c.startswith("Region:")]
    if regions:
        return regions[0]
    return clauses[-1] if clauses else ""


def feature_name(feat, exon_no: int | None = None) -> str:
    q = {k: v[0] for k, v in feat.qualifiers.items() if v}
    if feat.type == "exon":
        return f"exon {q.get('number', exon_no)}"
    if feat.type == "gene":
        return q.get("gene", "gene")
    if feat.type == "sig_peptide":
        return "signal peptide"
    if feat.type == "polyA_site":
        return "polyA site"
    if "regulatory_class" in q:
        return q["regulatory_class"].replace("_", " ")
    for key in ("label", "standard_name", "product", "region_name", "site_type"):
        if key in q:
            # RefSeq mat_peptide products end in '. /id=PRO_...'
            return re.split(r"\.?\s*/id=", q[key])[0].strip()[:60]
    if "note" in q:
        return (_note_label(q["note"]) or feat.type)[:60]
    return feat.type


def features_xml(record: SeqRecord) -> bytes:
    root = ET.Element("Features", nextValidID=str(len(record.features)))
    exon_no = 0
    n = 0
    for feat in record.features:
        if feat.type == "source":
            continue
        if feat.type == "exon":
            exon_no += 1
        attrs = {"recentID": str(n), "name": feature_name(feat, exon_no), "type": feat.type,
                 "allowSegmentOverlaps": "0", "consecutiveTranslationNumbering": "1"}
        strand = feat.location.strand
        if strand in (1, -1):
            attrs["directionality"] = "1" if strand == 1 else "2"
        el = ET.SubElement(root, "Feature", attrs)
        for part in feat.location.parts:
            seg = {"range": f"{int(part.start) + 1}-{int(part.end)}",
                   "color": FEATURE_COLORS.get(feat.type, "#c0c0c0"), "type": "standard"}
            if feat.type == "CDS":
                seg["translated"] = "1"
            ET.SubElement(el, "Segment", seg)
        for key, values in feat.qualifiers.items():
            qel = ET.SubElement(el, "Q", name=key)
            for v in values:
                v = str(v)
                if key in INT_QUALIFIERS and v.isdigit():
                    ET.SubElement(qel, "V", int=v)
                else:
                    ET.SubElement(qel, "V", text=v)
        n += 1
    root.set("nextValidID", str(n))
    return b'<?xml version="1.0"?>' + ET.tostring(root, encoding="utf-8")


def notes_xml(record: SeqRecord, comment: str, when: dt.datetime) -> bytes:
    root = ET.Element("Notes")

    def add(tag: str, text: str, **attrs) -> None:
        ET.SubElement(root, tag, attrs).text = text

    stamp = {"UTC": f"{when.hour}:{when.minute:02d}:{when.second:02d}"}
    add("UUID", str(uuid.uuid4()))
    add("Type", "Natural")
    add("ConfirmedExperimentally", "0")
    add("Description", f"{record.id} {record.description}")
    add("Created", f"{when:%Y.%m.%d}", **stamp)
    add("LastModified", f"{when:%Y.%m.%d}", **stamp)
    add("AccessionNumber", record.id)
    add("Comments", comment)
    add("SequenceClass", record.annotations.get("data_file_division", "UNA"))
    add("TransformedInto", "unspecified")
    return ET.tostring(root, encoding="utf-8")


def write_snapgene(record: SeqRecord, path: Path, comment: str = "",
                   when: dt.datetime | None = None) -> None:
    when = when or dt.datetime.now(dt.timezone.utc)
    seq = str(record.seq).upper().encode("ascii")
    props = (b"<AdditionalSequenceProperties><UpstreamStickiness>0</UpstreamStickiness>"
             b"<DownstreamStickiness>0</DownstreamStickiness><UpstreamModification>Unmodified"
             b"</UpstreamModification><DownstreamModification>Unmodified</DownstreamModification>"
             b"</AdditionalSequenceProperties>")
    data = b"".join([
        _packet(0x09, b"SnapGene" + struct.pack(">HHH", 1, 15, 20)),
        _packet(0x00, bytes([DNA_FLAGS]) + seq),
        _packet(0x08, props),
        _packet(0x0A, features_xml(record)),
        _packet(0x06, notes_xml(record, comment, when)),
    ])
    path.write_bytes(data)


# -- local BLAST database check -----------------------------------------------------

def blast_db_version(cfg: dict, accession: str) -> str | None:
    """Version of ``accession`` in the pipeline's BLAST database: the same
    accession.version, a different version, '' if absent, None if not checkable."""
    db = resolve_path(cfg, cfg["blast"]["db"])
    if not db_exists(db):
        return None
    try:
        exe = find_exe("blastdbcmd", cfg["blast"].get("bin_dir", ""))
    except BlastUnavailable:
        return None
    for entry in (accession, accession.split(".")[0]):
        proc = subprocess.run([exe, "-db", str(db), "-entry", entry, "-outfmt", "%a"],
                              capture_output=True, text=True, timeout=120)
        found = [a.strip() for a in proc.stdout.splitlines() if a.strip()]
        if proc.returncode == 0 and found:
            return found[0]
    return ""


# -- one gene -----------------------------------------------------------------------

def fetch_one(symbol: str, targets_dir: Path, cfg: dict, taxon: str, override: str | None,
              force: bool, list_only: bool, check_db: bool) -> str | None:
    product = gene_product_report(symbol, taxon)
    symbol = product["symbol"]
    choice = choose_transcript(product, override)
    acc = choice.accession

    print(f"\n{symbol} (GeneID {product['gene_id']}): {product.get('description', '')}")
    for t in product.get("transcripts", []):
        if not t["accession_version"].startswith(("NM_", "NR_")) and t["accession_version"] != acc:
            continue
        mark = "->" if t["accession_version"] == acc else "  "
        sel = SELECT_ORDER.get(t.get("select_category", ""), "")
        print(f"  {mark} {t['accession_version']:<16} {t.get('name', ''):<24} {t.get('length', ''):>6} nt  {sel}")
    print(f"  chosen: {acc} ({choice.rule})")
    if list_only:
        return None

    folder = targets_dir / f"{symbol}_{acc.split('.')[0]}"
    fasta_path, dna_path = folder / f"{symbol}.fasta", folder / f"{symbol}.dna"

    fasta_text = efetch(acc, "fasta")
    gb_text = efetch(acc, "gb")
    fa = SeqIO.read(io.StringIO(fasta_text), "fasta")
    gb = SeqIO.read(io.StringIO(gb_text), "genbank")
    if fa.id != acc or gb.id != acc:
        raise FetchError(f"{symbol}: asked NCBI for {acc}, got FASTA {fa.id} / GenBank {gb.id}")
    if str(fa.seq).upper() != str(gb.seq).upper():
        raise FetchError(f"{symbol}: FASTA and GenBank sequences of {acc} differ")
    keywords = gb.annotations.get("keywords", [])
    if choice.rule == "MANE Select" and not any("MANE Select" in k for k in keywords):
        print(f"  warning: Datasets calls {acc} MANE Select but its GenBank KEYWORDS do not ({keywords})")

    # Other folders already holding this gene (e.g. a non-MANE variant).
    for other in sorted(targets_dir.glob(f"{symbol}_*")):
        if other.is_dir() and other != folder:
            print(f"  note: {other.name} also holds a {symbol} transcript; the config decides which is designed")

    if folder.exists():
        same = fasta_path.exists() and fasta_path.read_bytes() == fasta_text.encode()
        if same and not force:
            print(f"  {folder.name}: already up to date (FASTA identical); skipped")
            return folder.name
        if not force:
            raise FetchError(f"{folder} exists and its FASTA differs from {acc}; use --force to overwrite "
                             "(this also replaces the .dna file and any primers annotated in it)")
    folder.mkdir(parents=True, exist_ok=True)

    now = dt.datetime.now(dt.timezone.utc).replace(microsecond=0)
    comment = (f"Downloaded from NCBI nuccore {acc} ({choice.rule}) on {now:%Y-%m-%d} "
               f"by rtqpcr_designer.fetch_targets {__version__}.")
    # newline="" keeps NCBI's line endings, so the file is byte-identical to efetch.
    with open(fasta_path, "w", newline="") as fh:
        fh.write(fasta_text)
    write_snapgene(gb, dna_path, comment, now)

    cds = [f for f in gb.features if f.type == "CDS"]
    source = {
        "gene": symbol, "gene_id": product["gene_id"], "description": product.get("description"),
        "taxon": product.get("taxname", taxon), "accession": acc, "selection": choice.rule,
        "title": fa.description, "length": len(fa.seq),
        "cds": f"{int(cds[0].location.start) + 1}-{int(cds[0].location.end)}" if cds else None,
        "n_exons": sum(f.type == "exon" for f in gb.features),
        "ensembl_transcript": choice.transcript.get("ensembl_transcript"),
        "genbank_keywords": keywords,
        "retrieved_utc": now.isoformat(),
        "tool": f"rtqpcr_designer.fetch_targets {__version__}",
        "sources": {
            "transcripts": f"{DATASETS}/gene/symbol/{symbol}/taxon/{taxon}/product_report",
            "fasta": f"{EUTILS}/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text",
            "genbank": f"{EUTILS}/efetch.fcgi?db=nuccore&id={acc}&rettype=gb&retmode=text",
        },
        "all_transcripts": [
            {"accession": t["accession_version"], "name": t.get("name"), "length": t.get("length"),
             "select": SELECT_ORDER.get(t.get("select_category", ""))}
            for t in product.get("transcripts", [])
        ],
    }
    (folder / "source.json").write_text(json.dumps(source, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"  wrote {folder.relative_to(targets_dir.parent)}/: {fasta_path.name}, {dna_path.name}, source.json "
          f"({len(fa.seq)} nt, CDS {source['cds']}, {source['n_exons']} exons)")

    if check_db:
        found = blast_db_version(cfg, acc)
        if found is None:
            print("  BLAST database check skipped (database or blastdbcmd not found)")
        elif found == "":
            print(f"  warning: {acc} is not in the local BLAST database; the specificity screen will "
                  "report TARGET_NOT_DETECTED. Rebuild the database to include it.")
        elif found != acc:
            print(f"  warning: the local BLAST database has {found}, not {acc}; the screen will report "
                  f"TARGET_NOT_DETECTED. Rebuild the database, or use --accession {symbol}={found}.")
        else:
            print(f"  {acc} is in the local BLAST database")
    return folder.name


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="rtqpcr_designer.fetch_targets", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="Example: python -m rtqpcr_designer.fetch_targets TGFBR2 SMARCAL1")
    ap.add_argument("genes", nargs="+", help="official gene symbols (HGNC for human)")
    ap.add_argument("--accession", "-a", action="append", default=[], metavar="GENE=ACCESSION",
                    help="use this transcript for GENE instead of its MANE Select (repeatable)")
    ap.add_argument("--taxon", default="9606", help="NCBI taxon ID or name (default 9606, human)")
    ap.add_argument("--config", "-c", default="config/config.yaml",
                    help="pipeline config; gives the targets folder and the BLAST database")
    ap.add_argument("--targets-dir", help="write here instead of the config's run.targets_dir")
    ap.add_argument("--list", action="store_true", help="only show the transcripts and the choice")
    ap.add_argument("--force", action="store_true",
                    help="overwrite an existing target folder whose FASTA differs (replaces its .dna too)")
    ap.add_argument("--no-db-check", action="store_true",
                    help="skip checking that the accession is in the local BLAST database")
    args = ap.parse_args(argv)

    overrides = {}
    for item in args.accession:
        gene, sep, acc = item.partition("=")
        if not sep or not gene or not acc:
            ap.error(f"--accession expects GENE=ACCESSION, got {item!r}")
        overrides[gene.upper()] = acc.strip()

    cfg = load_config(args.config)
    targets_dir = Path(args.targets_dir) if args.targets_dir else resolve_path(cfg, cfg["run"]["targets_dir"])
    targets_dir.mkdir(parents=True, exist_ok=True)

    written, failed = [], []
    for gene in dict.fromkeys(args.genes):
        try:
            name = fetch_one(gene, targets_dir, cfg, args.taxon, overrides.get(gene.upper()),
                             args.force, args.list, not args.no_db_check)
            if name:
                written.append(name)
        except FetchError as exc:
            print(f"\nerror: {exc}", file=sys.stderr)
            failed.append(gene)

    if written:
        print("\nAdd to the run config (rt_targets and qpcr_targets for linked RT + qPCR sets):")
        for name in written:
            print(f"  - {name}")
    if failed:
        print(f"\nfailed: {', '.join(failed)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
