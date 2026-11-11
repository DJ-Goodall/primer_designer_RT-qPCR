"""End-to-end run: targets -> annotation -> candidates -> specificity -> pool -> outputs."""

from __future__ import annotations

import datetime as dt
import logging
import os
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import yaml

from . import __version__, blasttools, design, exons, seqtools
from .config import resolve_path
from .design import DesignSet
from .output import build_tables, write_outputs
from .pool import run_pool
from .specificity import SpecificityScreen, evaluate_set
from .targets import Target, load_targets
from .thermo import Thermo

log = logging.getLogger("rtqpcr_designer")


def make_outdir(cfg: dict, today: dt.date | None = None) -> Path:
    root = resolve_path(cfg, cfg["run"]["output_root"])
    stem = f"{(today or dt.date.today()):%Y%m%d}_primer_outputs"
    if cfg["run"]["name"]:
        stem += f"_{cfg['run']['name']}"
    out = root / stem
    n = 2
    while out.exists():          # never overwrite an earlier run from the same day
        out = root / f"{stem}_{n}"
        n += 1
    out.mkdir(parents=True)
    return out


def _setup_logging(outdir: Path, verbose: bool) -> None:
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%H:%M:%S")
    root = logging.getLogger()
    root.handlers.clear()
    root.setLevel(logging.DEBUG)
    fh = logging.FileHandler(outdir / "run.log", encoding="utf-8")
    fh.setFormatter(fmt)
    fh.setLevel(logging.DEBUG)
    ch = logging.StreamHandler()
    ch.setFormatter(fmt)
    ch.setLevel(logging.DEBUG if verbose else logging.INFO)
    root.addHandler(fh)
    root.addHandler(ch)


def annotate(targets: list[Target], cfg: dict, cache_dir: Path) -> None:
    gdb = resolve_path(cfg, cfg["exons"]["genome_db"])
    for t in targets:
        if t.cds is None:
            t.cds = seqtools.longest_orf(t.seq)
            t.cds_source = "longest ORF" if t.cds else "none found"
        if not cfg["exons"]["enabled"]:
            t.exon_map_status = "not run"
            continue
        if not blasttools.db_exists(gdb):
            t.exon_map_status = f"failed: genome database {gdb} not found"
            log.warning("%s: %s", t.key, t.exon_map_status)
            continue
        t0 = time.time()
        try:
            exons.map_exons(t, cfg, gdb, cache_dir)
        except Exception as exc:
            t.exon_map_status = f"failed: {exc}"
            log.warning("%s: exon mapping failed (%s); junction placement disabled for it", t.key, exc)
            continue
        log.info("%s: %s, %d exons, %s (%.0fs)", t.key, t.exon_map_status, len(t.exons),
                 f"{t.locus['chrom']}:{t.locus['start']}-{t.locus['end']}{t.locus['strand']}" if t.locus else "-",
                 time.time() - t0)


def _design_one(target: Target, cfg: dict):
    t0 = time.time()
    thermo_q = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    thermo_rt = Thermo(cfg["design"]["rt_primer"]["conditions"])
    sets, st = design.design_target(target, cfg, thermo_q, thermo_rt)
    st["seconds"] = round(time.time() - t0, 1)
    return target.key, sets, st


def _design_all(targets: list[Target], cfg: dict):
    """Design targets in parallel processes: primer3 scores every candidate's
    secondary structure, which takes ~15 s per side on a 5 kb mRNA."""
    workers = max(1, min(cfg["run"]["threads"], len(targets)))
    if workers == 1:
        for t in targets:
            yield _design_one(t, cfg)
        return
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(_design_one, t, cfg) for t in targets]
        for f in as_completed(futures):
            yield f.result()


def _walk(ranked: list[DesignSet], n: int, budget: int, evaluated: dict[str, bool], min_offset: int):
    """Greedy option choice treating unscreened sets as passing; returns (chosen, also_screen)."""
    chosen: list[DesignSet] = []
    extra: list[DesignSet] = []
    for s in ranked:
        k = s.key()
        if evaluated.get(k) is False:
            continue
        if len(chosen) < n:
            if design.is_diverse(s, chosen, min_offset):
                chosen.append(s)
            continue
        if len(extra) >= budget:
            break
        if k not in evaluated and design.is_diverse(s, chosen + extra, min_offset):
            extra.append(s)
    return chosen, extra


def select_options(targets: list[Target], ranked: dict[str, list[DesignSet]], cfg: dict,
                   screen: SpecificityScreen | None,
                   screen_stats: dict | None = None) -> dict[str, list[DesignSet]]:
    """Pick n diverse options per target, BLAST-screening as needed.

    Each round assumes unscreened sets will pass, takes the best diverse ones,
    screens those (plus a look-ahead so a failure rarely costs another round),
    and repeats until every chosen set has been screened and passed.
    """
    min_off = cfg["design"]["min_option_offset"]
    screen_stats = {} if screen_stats is None else screen_stats
    evaluated: dict[str, bool] = {}
    final: dict[str, list[DesignSet]] = {}
    if screen is None:
        for t in targets:
            final[t.key], _ = _walk(ranked[t.key], t.n_options, 0, evaluated, min_off)
        return final
    tmap = {t.key: t for t in targets}
    overfetch = max(1, cfg["blast"]["overfetch"])
    for rnd in range(1, cfg["blast"]["max_rounds"] + 1):
        to_screen: list[tuple[str, DesignSet]] = []
        for t in targets:
            chosen, extra = _walk(ranked[t.key], t.n_options, t.n_options * (overfetch - 1), evaluated, min_off)
            if all(s.key() in evaluated for s in chosen):
                continue   # every chosen option is screened and passed: this target is done
            to_screen += [(t.key, s) for s in chosen + extra if s.key() not in evaluated]
        if not to_screen:
            break
        seqs = sorted({o.seq for _, s in to_screen for o in s.oligos})
        log.info("specificity round %d: %d set(s), %d oligo(s)", rnd, len(to_screen), len(seqs))
        screen.screen(seqs)
        for key, s in to_screen:
            evaluate_set(s, tmap[key], screen, cfg)
            evaluated[s.key()] = s.blast_status == "pass"
    for t in targets:
        passed = [s for s in ranked[t.key] if evaluated.get(s.key()) is True]
        chosen, _ = _walk(passed, t.n_options, 0, evaluated, min_off)
        final[t.key] = chosen
        n_fail = sum(1 for s in ranked[t.key] if evaluated.get(s.key()) is False)
        screen_stats[t.key] = {"sets_screened": n_fail + len(passed), "sets_failed_specificity": n_fail}
        if len(chosen) < t.n_options:
            log.warning("%s: only %d of %d options passed specificity (%d screened sets failed)",
                        t.key, len(chosen), t.n_options, n_fail)
    return final


def _flatten(d: dict, prefix: str = "") -> list[tuple[str, str]]:
    out = []
    for k, v in d.items():
        if k.startswith("_"):
            continue
        key = f"{prefix}{k}"
        if isinstance(v, dict) and v and k != "targets":
            out += _flatten(v, key + ".")
        else:
            out.append((key, str(v)))
    return out


def find_rscript(cfg: dict) -> str | None:
    if cfg["report"]["rscript"]:
        return cfg["report"]["rscript"]
    found = shutil.which("Rscript")
    if found:
        return found
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        for cand in (Path(prefix) / "Lib" / "R" / "bin" / "Rscript.exe", Path(prefix) / "bin" / "Rscript"):
            if cand.exists():
                return str(cand)
    return None


def render_report(cfg: dict, outdir: Path) -> Path | None:
    rscript = find_rscript(cfg)
    script = Path(__file__).resolve().parent.parent / "report" / "render_report.R"
    if rscript is None:
        log.warning("Rscript not found; skipping the HTML report (render later with report/render_report.R)")
        return None
    proc = subprocess.run([rscript, str(script), str(outdir)], capture_output=True, text=True)
    if proc.returncode != 0:
        log.warning("report rendering failed:\n%s", (proc.stderr or proc.stdout)[-2000:])
        return None
    html = outdir / "QC_report.html"
    return html if html.exists() else None


def run(cfg: dict, verbose: bool = False, no_blast: bool = False, no_report: bool = False,
        outdir: Path | None = None) -> Path:
    t_start = time.time()
    outdir = outdir or make_outdir(cfg)
    outdir.mkdir(parents=True, exist_ok=True)
    _setup_logging(outdir, verbose)
    log.info("rtqpcr_designer %s -> %s", __version__, outdir)
    shutil.copy(cfg["_config_path"], outdir / "config_used.yaml")
    cache_dir = Path(cfg["_project_root"]) / "cache"
    cache_dir.mkdir(exist_ok=True)

    targets = load_targets(cfg, resolve_path(cfg, cfg["run"]["targets_dir"]))
    log.info("%d target(s): %s", len(targets), ", ".join(f"{t.key} [{t.mode}]" for t in targets))
    annotate(targets, cfg, cache_dir)

    thermo_q = Thermo(cfg["design"]["qpcr_primer"]["conditions"])
    thermo_rt = Thermo(cfg["design"]["rt_primer"]["conditions"])
    ranked: dict[str, list[DesignSet]] = {}
    stats: list[dict] = []
    for key, sets, st in _design_all(targets, cfg):
        ranked[key] = sets
        stats.append(st)
        log.info("%s: %d ranked candidate set(s) (%.0fs)%s", key, len(sets), st["seconds"],
                 f" - {st['error']}" if "error" in st else "")
    stats.sort(key=lambda st: [t.key for t in targets].index(st["target"]))

    screen = None
    if cfg["blast"]["enabled"] and not no_blast:
        screen = SpecificityScreen(cfg, resolve_path(cfg, cfg["blast"]["db"]), cache_dir)
    else:
        log.info("specificity screen disabled")
    screen_stats: dict = {}
    options = select_options(targets, ranked, cfg, screen, screen_stats)
    order = cfg["design"]["ranking"]
    for key, opts in options.items():
        for i, s in enumerate(design.rank_sets(opts, order), start=1):
            s.rank = i
        options[key] = sorted(opts, key=lambda s: s.rank)
    for st in stats:
        st.update(screen_stats.get(st["target"], {}))
        st["options_delivered"] = len(options.get(st["target"], []))

    names = {t.key: t.name for t in targets}
    picks, pool_rows, pool_summary = run_pool(options, names, cfg, thermo_q, thermo_rt)
    if pool_summary["qpcr_tm_min"] is not None:
        log.info("recommended qPCR primers: Tm %.1f-%.1f C (spread %.1f C)", pool_summary["qpcr_tm_min"],
                 pool_summary["qpcr_tm_max"], pool_summary["qpcr_tm_spread"])
    if pool_summary["pool_conflicts_in_recommended"]:
        log.warning("%d recommended set(s) still have pool dimer conflicts (see Pool_crosscheck)",
                    pool_summary["pool_conflicts_in_recommended"])

    tables = build_tables(targets, options, picks, pool_rows, stats, cfg)
    params = pd.DataFrame(_flatten(cfg) + [
        ("_run.version", __version__), ("_run.date", f"{dt.datetime.now():%Y-%m-%d %H:%M}"),
        ("_run.specificity_screen", "on" if screen else "off"),
        ("_run.primers_blasted", str(screen.n_blasted if screen else 0)),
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
