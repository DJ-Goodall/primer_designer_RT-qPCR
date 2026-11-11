"""Locating and running the NCBI BLAST+ executables."""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

log = logging.getLogger(__name__)


class BlastUnavailable(RuntimeError):
    pass


def find_exe(name: str, bin_dir: str = "") -> str:
    if bin_dir:
        for cand in (Path(bin_dir) / name, Path(bin_dir) / f"{name}.exe"):
            if cand.exists():
                return str(cand)
        raise BlastUnavailable(f"{name} not found in blast.bin_dir = {bin_dir}")
    found = shutil.which(name)
    if found:
        return found
    # The NCBI Windows installer puts BLAST+ here without always adding it to
    # PATH for non-login shells.
    for root in sorted(Path("C:/Program Files").glob("NCBI/blast-*/bin")) + \
            sorted(Path("C:/Program Files").glob("ncbi-blast-*/bin")):
        cand = root / f"{name}.exe"
        if cand.exists():
            return str(cand)
    raise BlastUnavailable(
        f"{name} was not found on PATH. Install NCBI BLAST+ or set blast.bin_dir "
        "in the config (or blast.enabled / exons.enabled: false to skip these steps)."
    )


def db_exists(db: Path) -> bool:
    return any(Path(f"{db}{ext}").exists() for ext in (".nal", ".nsq", ".00.nsq", ".nin"))


def run(cmd: list[str], timeout: int = 7200) -> str:
    log.debug("running: %s", " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"{Path(cmd[0]).name} exited {proc.returncode}: {proc.stderr.strip()[:500]}")
    return proc.stdout


def fetch_ranges(blastdbcmd: str, db: Path, entries: list[tuple[str, int, int, str]],
                 workdir: Path) -> list[str]:
    """Fetch subsequences (id, start, end, 'plus'|'minus'), 1-based inclusive, in input order."""
    if not entries:
        return []
    batch = workdir / "fetch_batch.txt"
    batch.write_text("".join(f"{i} {s}-{e} {st}\n" for i, s, e, st in entries), encoding="ascii")
    out = run([blastdbcmd, "-db", str(db), "-entry_batch", str(batch), "-outfmt", "%s"])
    seqs = out.splitlines()
    if len(seqs) != len(entries):
        raise RuntimeError(f"blastdbcmd returned {len(seqs)} sequences for {len(entries)} ranges")
    return [s.strip().upper() for s in seqs]
