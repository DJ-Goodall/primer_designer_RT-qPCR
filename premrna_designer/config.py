"""Run configuration.

Design windows and QC thresholds are *inherited* from rtqpcr_designer's
defaults rather than copied, so the two pipelines cannot drift apart.  Only
what is specific to pre-mRNA is added here, under ``premrna``.
"""

from __future__ import annotations

import copy
from pathlib import Path

import yaml

from rtqpcr_designer import config as base
from rtqpcr_designer.config import ConfigError

DEFAULTS: dict = copy.deepcopy(base.DEFAULTS)
# One list replaces rt_targets / qpcr_targets: every design is a linked RT + qPCR set.
del DEFAULTS["rt_targets"], DEFAULTS["qpcr_targets"]
DEFAULTS["premrna_targets"] = []
# There is no exon junction or CDS placement to rank on.  Introns are always
# ranked first, from the 5' end; these criteria order the sets within an intron.
DEFAULTS["design"]["ranking"] = ["warnings", "penalty"]
DEFAULTS["premrna"] = {
    "intronic_fallback": True,
    "intronic_window": 1000,
    "repeat_min_copies": 5,
    "transcript_db": "databases/blast/refseq_rna",
    "existing_primers": "primer_database/primers_database.csv",
}

TARGET_KEYS = {"name", "n_options", "introns"}


def validate(cfg: dict) -> None:
    if not cfg["premrna_targets"]:
        raise ConfigError("nothing to design: premrna_targets is empty")
    for name, over in (cfg["targets"] or {}).items():
        if not isinstance(over, dict):
            raise ConfigError(f"targets.{name} must be a mapping")
        unknown = set(over) - TARGET_KEYS
        if unknown:
            raise ConfigError(f"targets.{name}: unknown keys {sorted(unknown)}; allowed {sorted(TARGET_KEYS)}")
        introns = over.get("introns")
        if introns is not None and not (isinstance(introns, list) and introns
                                        and all(isinstance(i, int) and i >= 1 for i in introns)):
            raise ConfigError(f"targets.{name}.introns must be a list of intron numbers, e.g. [1, 2]")
    if set(cfg["design"]["ranking"]) - {"warnings", "penalty"}:
        raise ConfigError("design.ranking: only 'warnings' and 'penalty' apply to pre-mRNA sets "
                          "(introns are always ranked first, 5' to 3')")
    p = cfg["premrna"]
    if p["repeat_min_copies"] < 2:
        raise ConfigError("premrna.repeat_min_copies must be >= 2")
    if p["intronic_window"] < cfg["design"]["amplicon"]["max"]:
        raise ConfigError("premrna.intronic_window must be at least design.amplicon.max")
    if not cfg["exons"]["enabled"] or not cfg["blast"]["enabled"]:
        raise ConfigError("exons.enabled and blast.enabled must stay true: introns come from the genome "
                          "alignment, and the screen is what shows that a set does not detect mature mRNA")


def load_config(path: str | Path, project_root: str | Path | None = None) -> dict:
    path = Path(path)
    with open(path, encoding="utf-8") as fh:
        user = yaml.safe_load(fh) or {}
    cfg = base._merge(DEFAULTS, user)
    validate(cfg)
    # rtqpcr_designer's loader and checks read these two lists and know nothing of `introns`.
    cfg["rt_targets"] = cfg["qpcr_targets"] = list(cfg["premrna_targets"])
    cfg["_introns"] = {k: v["introns"] for k, v in cfg["targets"].items() if v.get("introns")}
    cfg["targets"] = {k: {a: b for a, b in v.items() if a != "introns"} for k, v in cfg["targets"].items()}
    base.validate(cfg)
    if project_root is None:
        parent = path.resolve().parent
        project_root = parent.parent if parent.name == "config" else parent
    cfg["_project_root"] = str(Path(project_root).resolve())
    cfg["_config_path"] = str(path.resolve())
    return cfg
