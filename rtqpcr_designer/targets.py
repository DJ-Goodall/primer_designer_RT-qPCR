"""Target discovery and loading: one folder per target, one mRNA FASTA inside."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from pathlib import Path

from Bio import SeqIO

FASTA_EXT = (".fasta", ".fa", ".fna", ".fas", ".ffn")


@dataclass
class Junction:
    """Exon-exon junction between transcript bases ``pos`` and ``pos + 1``.

    ``lo``..``hi`` is the range ``pos`` could take when the splice site cannot
    be placed exactly (repeated bases either side of the junction align to both
    exons); spanning and flanking tests use the whole range, so an ambiguous
    junction is never claimed on the strength of one guess.
    """
    number: int          # junction n joins exon n and exon n+1
    pos: int
    lo: int
    hi: int
    intron_len: int | None
    signal: str          # GT-AG, GC-AG, AT-AC, non-canonical, unresolved


@dataclass
class Exon:
    number: int
    start: int
    end: int
    chrom: str = ""
    g_start: int = 0
    g_end: int = 0


@dataclass
class Target:
    key: str             # folder name, as used in the config
    folder: Path
    fasta: Path
    accession: str
    gene: str
    description: str
    seq: str
    name: str            # oligo name prefix
    want_rt: bool = False
    want_qpcr: bool = False
    n_options: int = 5
    qpcr_region: tuple[int, int] | None = None
    rt_region: tuple[int, int] | None = None
    cds: tuple[int, int] | None = None
    cds_source: str = ""
    exons: list[Exon] = field(default_factory=list)
    junctions: list[Junction] = field(default_factory=list)
    exon_map_status: str = "not run"   # mapped | not run | failed: ... | no genomic hit
    locus: dict | None = None          # chrom, strand, start, end
    alt_loci: list[dict] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def mode(self) -> str:
        if self.want_rt and self.want_qpcr:
            return "linked"
        return "rt" if self.want_rt else "qpcr"

    @property
    def seq_hash(self) -> str:
        return hashlib.sha256(self.seq.encode()).hexdigest()[:16]

    @property
    def base_accession(self) -> str:
        return self.accession.split(".")[0]


def gene_symbol_from_title(title: str) -> str:
    """'Homo sapiens KRAS proto-oncogene, GTPase (KRAS), transcript variant b, mRNA' -> 'KRAS'."""
    groups = re.findall(r"\(([^()\s]+)\)", title)
    return groups[-1] if groups else ""


class TargetError(ValueError):
    pass


def discover(targets_dir: Path) -> dict[str, Path]:
    """Map every target folder (and its FASTA stem) to the folder."""
    if not targets_dir.is_dir():
        raise TargetError(f"targets folder not found: {targets_dir}")
    index: dict[str, Path] = {}
    stems: dict[str, list[Path]] = {}
    for folder in sorted(p for p in targets_dir.iterdir() if p.is_dir()):
        index[folder.name] = folder
        for f in folder.iterdir():
            if f.suffix.lower() in FASTA_EXT:
                stems.setdefault(f.stem, []).append(folder)
    for stem, folders in stems.items():
        if stem not in index and len(folders) == 1:
            index[stem] = folders[0]
    return index


def _find_fasta(folder: Path) -> Path:
    fastas = sorted(f for f in folder.iterdir() if f.suffix.lower() in FASTA_EXT)
    if not fastas:
        raise TargetError(f"no FASTA file ({', '.join(FASTA_EXT)}) in {folder}")
    if len(fastas) > 1:
        raise TargetError(f"more than one FASTA in {folder}: {[f.name for f in fastas]}; keep one mRNA per folder")
    return fastas[0]


def load_target(key: str, folder: Path, overrides: dict, n_default: int) -> Target:
    fasta = _find_fasta(folder)
    records = list(SeqIO.parse(str(fasta), "fasta"))
    if len(records) != 1:
        raise TargetError(f"{fasta} must contain exactly one sequence (found {len(records)})")
    rec = records[0]
    seq = str(rec.seq).upper().replace("U", "T")
    bad = set(seq) - set("ACGTN")
    if bad:
        raise TargetError(f"{fasta}: unexpected characters {sorted(bad)}")
    accession = rec.id
    gene = gene_symbol_from_title(rec.description) or folder.name.split("_")[0]
    t = Target(
        key=key, folder=folder, fasta=fasta, accession=accession, gene=gene,
        description=rec.description, seq=seq,
        name=overrides.get("name") or gene,
        n_options=int(overrides.get("n_options", n_default)),
    )
    for k in ("qpcr_region", "rt_region"):
        if k in overrides:
            lo, hi = overrides[k]
            if hi > t.length:
                raise TargetError(f"targets.{key}.{k} end {hi} is beyond the transcript length {t.length}")
            setattr(t, k, (int(lo), int(hi)))
    if "cds" in overrides:
        lo, hi = overrides["cds"]
        t.cds, t.cds_source = (int(lo), int(hi)), "config"
    return t


def load_targets(cfg: dict, targets_dir: Path) -> list[Target]:
    index = discover(targets_dir)
    wanted_rt = list(cfg["rt_targets"] or [])
    wanted_q = list(cfg["qpcr_targets"] or [])
    overrides = cfg["targets"] or {}
    resolved: dict[str, Target] = {}
    missing = []
    for key in dict.fromkeys(wanted_rt + wanted_q):
        folder = index.get(key)
        if folder is None:
            missing.append(key)
            continue
        if folder.name in resolved:
            t = resolved[folder.name]
        else:
            over = overrides.get(key) or overrides.get(folder.name) or {}
            t = load_target(folder.name, folder, over, cfg["run"]["n_options"])
            resolved[folder.name] = t
        t.want_rt |= key in wanted_rt
        t.want_qpcr |= key in wanted_q
    if missing:
        raise TargetError(
            f"targets not found in {targets_dir}: {missing}. Available: {sorted(set(p.name for p in index.values()))}"
        )
    unknown_over = [k for k in overrides if k not in index]
    if unknown_over:
        raise TargetError(f"config 'targets' has settings for unknown targets: {unknown_over}")
    return list(resolved.values())
