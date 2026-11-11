"""Run configuration: built-in defaults, deep-merged with the user's YAML.

The defaults here are the source of truth; ``config/config.yaml`` documents
them for the user and only needs the keys a run changes.  Unknown keys are an
error rather than silently ignored, because a misspelt threshold that falls
back to its default produces a plausible-looking but wrong design.
"""

from __future__ import annotations

import copy
from pathlib import Path

import yaml

DEFAULTS: dict = {
    "run": {
        "name": "",
        "targets_dir": "targets",
        "output_root": ".",
        "n_options": 5,
        "threads": 4,
    },
    "rt_targets": [],
    "qpcr_targets": [],
    "targets": {},
    "design": {
        "cdna_min_length": 400,
        "amplicon": {"min": 80, "max": 150},
        "rt_gap": {"min": 20, "max": 300},
        "qpcr_primer": {
            "size": {"min": 18, "opt": 20, "max": 24},
            "tm": {"min": 59.0, "opt": 60.0, "max": 61.0},
            "gc": {"min": 40.0, "opt": 50.0, "max": 60.0},
            "max_pair_tm_diff": 1.0,
            "max_poly_x": 4,
            "max_end_gc": 3,
            "conditions": {"mv_mM": 50.0, "dv_mM": 1.5, "dntp_mM": 0.6, "oligo_nM": 50.0},
        },
        "rt_primer": {
            "size": {"min": 25, "opt": 28, "max": 32},
            "tm": {"min": 62.0, "opt": 65.0, "max": 68.0},
            "gc": {"min": 40.0, "opt": 50.0, "max": 60.0},
            "max_poly_x": 4,
            "max_end_gc": 3,
            "conditions": {"mv_mM": 50.0, "dv_mM": 1.5, "dntp_mM": 0.6, "oligo_nM": 50.0},
        },
        "junction": {
            "min_3prime_overlap": 5,
            "min_5prime_overlap": 7,
            "gdna_max_product": 1000,
        },
        "min_option_offset": 15,
        "ranking": ["cds", "exon_junction", "warnings", "penalty"],
        # Search-size limits. A heterodimer evaluation costs ~0.2 ms, so dimer
        # checks run on the best pairs by cheap criteria, not on every pair.
        "candidates_per_side": 4000,
        "max_pairs_evaluated": 3000,
        "max_rt_evaluated": 600,
        "max_sets_evaluated": 4000,
        "rt_partners_per_pair": 4,
    },
    "qc": {
        "structure_tm_fail": 47.0,
        "hairpin_dg_warn": -3.0,
        "dimer_dg_warn": -9.0,
        "dimer_3prime_dg_warn": -5.0,
        "g_run_warn": 4,
        "dinucleotide_repeat_warn": 4,
        "amplicon_gc": {"min": 35.0, "max": 65.0},
        "pqs_check": True,
    },
    "exons": {
        "enabled": True,
        "genome_db": "databases/blast/GRCh38",
        "min_identity": 97.0,
    },
    "blast": {
        "enabled": True,
        "bin_dir": "",
        "db": "databases/blast/human",
        "fail_max_mismatches": 2,
        "warn_max_mismatches": 3,
        "three_prime_window": 5,
        "max_3prime_mismatches": 1,
        "max_product": 2000,
        "overfetch": 3,
        "word_size": 11,
        "max_rounds": 10,
    },
    "pool": {"enabled": True},
    "report": {"render": True, "rscript": ""},
}

# Keys whose values are free-form mappings (not checked against DEFAULTS).
_FREE_FORM = {("targets",)}

TARGET_KEYS = {"name", "n_options", "cds", "qpcr_region", "rt_region"}
RANKING_KEYS = {"cds", "exon_junction", "warnings", "penalty"}


class ConfigError(ValueError):
    pass


def _merge(base: dict, override: dict, path: tuple = ()) -> dict:
    out = copy.deepcopy(base)
    for key, value in (override or {}).items():
        here = path + (key,)
        if key not in base:
            dotted = ".".join(here)
            raise ConfigError(f"unknown config key '{dotted}'")
        if isinstance(base[key], dict) and here not in _FREE_FORM:
            if not isinstance(value, dict):
                raise ConfigError(f"config key '{'.'.join(here)}' must be a mapping")
            out[key] = _merge(base[key], value, here)
        else:
            out[key] = value
    return out


def _check_range(d: dict, name: str, keys=("min", "max")) -> None:
    lo, hi = d[keys[0]], d[keys[-1]]
    if lo > hi:
        raise ConfigError(f"{name}: min ({lo}) is greater than max ({hi})")
    if "opt" in d and not (lo <= d["opt"] <= hi):
        raise ConfigError(f"{name}: opt ({d['opt']}) lies outside [{lo}, {hi}]")


def validate(cfg: dict) -> None:
    d = cfg["design"]
    _check_range(d["amplicon"], "design.amplicon")
    _check_range(d["rt_gap"], "design.rt_gap")
    for role in ("qpcr_primer", "rt_primer"):
        for k in ("size", "tm", "gc"):
            _check_range(d[role][k], f"design.{role}.{k}")
    if d["qpcr_primer"]["size"]["min"] * 2 > d["amplicon"]["max"]:
        raise ConfigError("design.amplicon.max is too short to fit two qPCR primers")
    bad = [k for k in d["ranking"] if k not in RANKING_KEYS]
    if bad:
        raise ConfigError(f"design.ranking: unknown criteria {bad}; choose from {sorted(RANKING_KEYS)}")
    if not cfg["rt_targets"] and not cfg["qpcr_targets"]:
        raise ConfigError("nothing to design: rt_targets and qpcr_targets are both empty")
    for name, over in (cfg["targets"] or {}).items():
        if not isinstance(over, dict):
            raise ConfigError(f"targets.{name} must be a mapping")
        unknown = set(over) - TARGET_KEYS
        if unknown:
            raise ConfigError(f"targets.{name}: unknown keys {sorted(unknown)}; allowed {sorted(TARGET_KEYS)}")
        for key in ("cds", "qpcr_region", "rt_region"):
            if key in over:
                v = over[key]
                if not (isinstance(v, (list, tuple)) and len(v) == 2 and 1 <= v[0] <= v[1]):
                    raise ConfigError(f"targets.{name}.{key} must be [start, end] (1-based, start <= end)")
    if cfg["run"]["n_options"] < 1:
        raise ConfigError("run.n_options must be >= 1")


def load_config(path: str | Path, project_root: str | Path | None = None) -> dict:
    path = Path(path)
    with open(path, encoding="utf-8") as fh:
        user = yaml.safe_load(fh) or {}
    cfg = _merge(DEFAULTS, user)
    validate(cfg)
    # Paths in the config are relative to the project root: the parent of the
    # config/ folder when the file lives there, else the config's own folder.
    if project_root is None:
        parent = path.resolve().parent
        project_root = parent.parent if parent.name == "config" else parent
    cfg["_project_root"] = str(Path(project_root).resolve())
    cfg["_config_path"] = str(path.resolve())
    return cfg


def resolve_path(cfg: dict, p: str) -> Path:
    q = Path(p)
    return q if q.is_absolute() else Path(cfg["_project_root"]) / q
