"""Command line entry point: python -m rtqpcr_designer --config config/config.yaml"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .blasttools import BlastUnavailable
from .config import ConfigError, load_config
from .targets import TargetError


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="rtqpcr_designer",
        description="Design RT primers and qPCR primer pairs from mRNA FASTA files.",
    )
    ap.add_argument("--config", "-c", default="config/config.yaml", help="run config (YAML)")
    ap.add_argument("--no-blast", action="store_true", help="skip the BLAST specificity screen")
    ap.add_argument("--no-report", action="store_true", help="skip rendering the R HTML report")
    ap.add_argument("--outdir", help="write here instead of <date>_primer_outputs")
    ap.add_argument("--verbose", "-v", action="store_true")
    args = ap.parse_args(argv)

    from . import pipeline   # imported late so --help works without primer3 installed

    try:
        cfg = load_config(args.config)
        out = pipeline.run(cfg, verbose=args.verbose, no_blast=args.no_blast, no_report=args.no_report,
                           outdir=Path(args.outdir) if args.outdir else None)
    except (ConfigError, TargetError, BlastUnavailable) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(f"outputs: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
