"""Command line entry point: python -m premrna_designer --config config/premrna_config.yaml"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from rtqpcr_designer.blasttools import BlastUnavailable
from rtqpcr_designer.config import ConfigError
from rtqpcr_designer.targets import TargetError

from .config import load_config


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="premrna_designer",
        description="Design RT + qPCR primer sets for unspliced pre-mRNA (exon-intron boundary amplicons).",
    )
    ap.add_argument("--config", "-c", default="config/premrna_config.yaml", help="run config (YAML)")
    ap.add_argument("--no-report", action="store_true", help="skip rendering the R HTML report")
    ap.add_argument("--outdir", help="write here instead of <date>_premRNA_primer_outputs")
    ap.add_argument("--verbose", "-v", action="store_true")
    args = ap.parse_args(argv)

    from . import pipeline   # imported late so --help works without primer3 installed

    try:
        cfg = load_config(args.config)
        out = pipeline.run(cfg, verbose=args.verbose, no_report=args.no_report,
                           outdir=Path(args.outdir) if args.outdir else None)
    except (ConfigError, TargetError, BlastUnavailable) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(f"outputs: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
