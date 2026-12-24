"""End-to-end run: targets -> pre-mRNA -> candidates -> specificity -> pool -> outputs."""

from __future__ import annotations

import datetime as dt
import logging
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd
import yaml

from rtqpcr_designer import blasttools
from rtqpcr_designer import __version__ as base_version
from rtqpcr_designer.config import resolve_path
from rtqpcr_designer.pipeline import _flatten, _setup_logging, _walk, annotate, find_rscript
from rtqpcr_designer.pool import run_pool
from rtqpcr_designer.specificity import SpecificityScreen
from rtqpcr_designer.targets import TargetError, gene_symbol_from_title, load_targets
from rtqpcr_designer.thermo import Thermo

from . import __version__, design
from .design import BOUNDARY, INTRONIC, PreSet
from .existing import load_existing
from .output import build_tables, write_outputs
from .specificity import evaluate_set
from .template import PreTarget, build_pretarget, close_bases

log = logging.getLogger("premrna_designer")

REPORT_NAME = "premRNA_QC_report.html"


def make_outdir(cfg: dict, today: dt.date | None = None) -> Path:
    stem = f"{(today or dt.date.today()):%Y%m%d}_premRNA_primer_outputs"
    if cfg["run"]["name"]:
        stem += f"_{cfg['run']['name']}"
    root = resolve_path(cfg, cfg["run"]["output_root"])
    out, n = root / stem, 2
    while out.exists():          # never overwrite an earlier run from the same day
        out = root / f"{stem}_{n}"
        n += 1
    out.mkdir(parents=True)
    return out


def gene_transcripts(cfg: dict, tx_db: Path, genes: set[str]) -> dict[str, list[str]]:
    """Every RefSeq accession of each gene, from the titles in the transcript database."""
    exe = blasttools.find_exe("blastdbcmd", cfg["blast"]["bin_dir"])
    out: dict[str, list[str]] = {g: [] for g in genes}
    for line in blasttools.run([exe, "-db", str(tx_db), "-entry", "all", "-outfmt", "%a %t"]).splitlines():
        acc, _, title = line.partition(" ")
        gene = gene_symbol_from_title(title)
        if gene in out:
            out[gene].append(acc)
    return out


def design_all(pts: list[PreTarget], cfg: dict, assay: str, existing: list, look_ahead: int | None) -> dict[str, tuple[list[PreSet], list[dict]]]:
    """Design in parallel; ``look_ahead`` x n_options distinct candidates are enough (None: every intron)."""
    workers = max(1, min(cfg["run"]["threads"], len(pts)))
    enough = {pt.key: look_ahead * pt.pre.n_options if look_ahead else None for pt in pts}
    if workers == 1:
        return {pt.key: design.design_target(pt, cfg, assay, existing, enough[pt.key]) for pt in pts}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = {pt.key: ex.submit(design.design_target, pt, cfg, assay, existing, enough[pt.key]) for pt in pts}
        return {k: f.result() for k, f in futures.items()}


def select_options(pts: list[PreTarget], ranked: dict[str, list[PreSet]], cfg: dict, screen: SpecificityScreen,
                   transcripts: dict[str, list[str]]) -> tuple[dict[str, list[PreSet]], dict[str, bool]]:
    """rtqpcr_designer's lazy screen-and-replace loop, with the pre-mRNA pass/fail rule."""
    min_off, look_ahead = cfg["design"]["min_option_offset"], max(1, cfg["blast"]["overfetch"]) - 1
    evaluated: dict[str, bool] = {}
    for rnd in range(1, cfg["blast"]["max_rounds"] + 1):
        todo = []
        for pt in pts:
            n = pt.pre.n_options
            chosen, extra = _walk(ranked[pt.key], n, n * look_ahead, evaluated, min_off)
            if not all(s.key() in evaluated for s in chosen):
                todo += [(pt, s) for s in chosen + extra if s.key() not in evaluated]
        if not todo:
            break
        seqs = sorted({o.seq for _, s in todo for o in s.oligos})
        log.info("specificity round %d: %d set(s), %d oligo(s)", rnd, len(todo), len(seqs))
        screen.screen(seqs)
        for pt, s in todo:
            evaluate_set(s, pt, screen, cfg, transcripts[pt.pre.gene])
            evaluated[s.key()] = s.blast_status == "pass"
    final = {}
    for pt in pts:
        passed = [s for s in ranked[pt.key] if evaluated.get(s.key())]
        final[pt.key], _ = _walk(passed, pt.pre.n_options, 0, evaluated, min_off)
    return final, evaluated


def check_pool(options: dict[str, list[PreSet]], names: dict[str, str], cfg: dict, existing: dict,
               thermo_q: Thermo, thermo_rt: Thermo):
    """rtqpcr_designer's pool check with the existing mature sets in the pool.

    Each existing set enters as a target with one fixed option, so the new sets
    are chosen around it.  Pairings between two existing sets are not reported:
    they are not this run's choice.
    """
    fixed = {f"mature:{g}": [s] for g, (s, _) in existing.items()}
    old_names = {f"mature:{g}": f"{g}_mature" for g in existing}
    picks, rows, _ = run_pool({**fixed, **options}, {**old_names, **names}, cfg, thermo_q, thermo_rt)
    old = set(old_names.values())
    rows = [r for r in rows if not (r["target_a"] in old and r["target_b"] in old)]
    picks = {k: s for k, s in picks.items() if k in options}
    tms = [o.tm for s in picks.values() for o in (s.pair.fw, s.pair.rv)]
    summary = {
        "n_targets": len(picks),
        "n_existing_mature_sets_in_pool": len(existing),
        "pool_conflicts_in_recommended": sum(1 for s in picks.values() if s.pool_flags),
        "qpcr_tm_min": min(tms) if tms else None,
        "qpcr_tm_max": max(tms) if tms else None,
        "qpcr_tm_spread": round(max(tms) - min(tms), 2) if tms else None,
        "qpcr_tm_mean": round(sum(tms) / len(tms), 2) if tms else None,
    }
    return picks, rows, summary


def render_report(cfg: dict, outdir: Path) -> Path | None:
    rscript = find_rscript(cfg)
    script = Path(__file__).resolve().parent / "report" / "render_premrna_report.R"
    if rscript is None:
        log.warning("Rscript not found; skipping the HTML report (render later with %s)", script)
        return None
    proc = subprocess.run([rscript, str(script), str(outdir)], capture_output=True, text=True)
    html = outdir / REPORT_NAME
    if proc.returncode != 0 or not html.exists():
        log.warning("report rendering failed:\n%s", (proc.stderr or proc.stdout)[-2000:])
        return None
    return html


def run(cfg: dict, verbose: bool = False, no_report: bool = False, outdir: Path | None = None) -> Path:
    t_start = time.time()
    genome_db = resolve_path(cfg, cfg["exons"]["genome_db"])
    tx_db = resolve_path(cfg, cfg["premrna"]["transcript_db"])
    for db in (genome_db, tx_db):
        if not blasttools.db_exists(db):
            raise blasttools.BlastUnavailable(f"BLAST database not found: {db}")
    targets = load_targets(cfg, resolve_path(cfg, cfg["run"]["targets_dir"]))
    outdir = outdir or make_outdir(cfg)
    outdir.mkdir(parents=True, exist_ok=True)
    _setup_logging(outdir, verbose)
    log.info("premrna_designer %s (QC from rtqpcr_designer %s) -> %s", __version__, base_version, outdir)
    shutil.copy(cfg["_config_path"], outdir / "config_used.yaml")
    cache_dir = Path(cfg["_project_root"]) / "cache" / "premrna"    # apart from rtqpcr_designer's own cache files
    cache_dir.mkdir(parents=True, exist_ok=True)

    log.info("%d target(s): %s", len(targets), ", ".join(t.key for t in targets))
    annotate(targets, cfg, cache_dir)
    pts = [build_pretarget(t, cfg, genome_db, cfg["_introns"].get(t.key) or cfg["_introns"].get(t.fasta.stem))
           for t in targets]
    pts = [pt for pt in pts if pt is not None]
    if not pts:
        raise TargetError("none of the targets has an intron to design in")
    transcripts = gene_transcripts(cfg, tx_db, {pt.pre.gene for pt in pts})
    close_bases(pts, cfg, genome_db, tx_db, cache_dir, transcripts)

    thermo_q = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    thermo_rt = Thermo(cfg["design"]["rt_primer"]["conditions"])
    existing = {}
    if cfg["pool"]["enabled"] and cfg["premrna"]["existing_primers"]:
        existing = load_existing(resolve_path(cfg, cfg["premrna"]["existing_primers"]), thermo_q, thermo_rt)
        log.info("existing mature sets in the RT pool: %s", ", ".join(existing))
    screen = SpecificityScreen(cfg, resolve_path(cfg, cfg["blast"]["db"]), cache_dir)

    options: dict[str, list[PreSet]] = {pt.key: [] for pt in pts}
    stats: list[dict] = []
    todo = pts
    for assay in (BOUNDARY, INTRONIC):
        mature = [s for s, _ in existing.values()]
        designs, chosen, evaluated, batch = {}, {}, {}, todo
        for look_ahead in (max(2, cfg["blast"]["overfetch"]), None):
            designs.update(design_all(batch, cfg, assay, mature, look_ahead))
            ranked = {k: sets for k, (sets, _) in designs.items()}
            for pt in batch:
                log.info("%s: %d candidate %s set(s) in %d of %d intron(s)", pt.key, len(ranked[pt.key]), assay,
                         len(designs[pt.key][1]), len(pt.sites))
            got, seen = select_options(batch, ranked, cfg, screen, transcripts)
            chosen.update(got)
            evaluated.update(seen)
            batch = [pt for pt in batch if len(chosen[pt.key]) < pt.pre.n_options
                     and len(designs[pt.key][1]) < len(pt.sites)]
            if not batch:
                break
            log.info("too few options passed for %s; designing the remaining introns", ", ".join(p.key for p in batch))
        for pt in todo:
            options[pt.key] = chosen[pt.key]
            for st in designs[pt.key][1]:
                mine = [evaluated[s.key()] for s in ranked[pt.key] if s.intron == st["intron"] and s.key() in evaluated]
                st["sets_screened"], st["sets_failed_specificity"] = len(mine), mine.count(False)
                st["options_delivered"] = sum(s.intron == st["intron"] for s in chosen[pt.key])
                stats.append(st)
        todo = [pt for pt in todo if not chosen[pt.key]]
        if not todo or not cfg["premrna"]["intronic_fallback"]:
            break
        if assay == BOUNDARY:
            log.warning("no boundary design passed for %s; trying fully intronic sets", ", ".join(p.key for p in todo))
    for pt in pts:
        opts = design.rank(options[pt.key], cfg["design"]["ranking"])
        for i, s in enumerate(opts, start=1):
            s.rank = i
        options[pt.key] = opts
        if len(opts) < pt.pre.n_options:
            log.warning("%s: %d of %d options found", pt.key, len(opts), pt.pre.n_options)

    names = {pt.key: pt.pre.name for pt in pts}
    picks, pool_rows, pool_summary = check_pool(options, names, cfg, existing, thermo_q, thermo_rt)
    if pool_summary["pool_conflicts_in_recommended"]:
        log.warning("%d recommended set(s) still have pool dimer conflicts (see Pool_crosscheck)",
                    pool_summary["pool_conflicts_in_recommended"])

    tables = build_tables(pts, options, picks, pool_rows, stats, cfg, existing)
    shown = {k: v for k, v in cfg.items() if k not in ("rt_targets", "qpcr_targets")}
    params = pd.DataFrame(_flatten(shown) + [
        ("_run.pipeline", "premrna_designer"), ("_run.version", __version__), ("_run.qc_code_version", base_version),
        ("_run.date", f"{dt.datetime.now():%Y-%m-%d %H:%M}"), ("_run.primers_blasted", str(screen.n_blasted)),
    ] + [(f"_pool.{k}", str(v)) for k, v in pool_summary.items()], columns=["parameter", "value"])
    xlsx = write_outputs(tables, params, outdir)
    log.info("wrote %s and %d TSV tables", xlsx.name, len(tables) + 1)
    with open(outdir / "pool_summary.yaml", "w", encoding="utf-8") as fh:
        yaml.safe_dump(pool_summary, fh, sort_keys=False)
    if cfg["report"]["render"] and not no_report:
        html = render_report(cfg, outdir)
        if html:
            log.info("report: %s", html.name)
    log.info("done in %.0fs", time.time() - t_start)
    return outdir
