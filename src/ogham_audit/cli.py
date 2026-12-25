"""CLI entrypoint for ogham-audit."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Optional, Sequence

from .analyzer import render_markdown, run_full_audit
from .corpus import load_corpus


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="ogham-audit",
        description="Reproducible coding-theory & editorial/arris wear auditor for Ogham inscriptions.",
    )
    parser.add_argument(
        "--data-dir",
        required=True,
        help="Directory containing og_readings.csv, ct_insc_read.csv, ct_stone_insc.csv",
    )
    parser.add_argument(
        "--format",
        choices=("json", "markdown"),
        default="json",
        help="Output format (default: json)",
    )
    parser.add_argument(
        "--perms",
        type=int,
        default=2000,
        help="Number of Monte Carlo permutations for H1 global / H2 Null A & B (default: 2000)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Deterministic PRNG seed (default: 42)",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Optional output file path; prints to stdout if omitted",
    )
    args = parser.parse_args(argv)

    bundle = load_corpus(args.data_dir)
    report = run_full_audit(bundle, n_perms=args.perms, seed=args.seed)
    text = (
        json.dumps(report, indent=2, ensure_ascii=False) + "\n"
        if args.format == "json"
        else render_markdown(report)
    )
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
