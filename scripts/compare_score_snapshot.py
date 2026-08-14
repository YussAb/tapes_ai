#!/usr/bin/env python3
"""Compare TAPES scoring output against a committed snapshot."""

from __future__ import annotations

import argparse
import difflib
from pathlib import Path

import pandas as pd


IDENTITY_COLUMNS = [
    "Chr",
    "Start",
    "End",
    "Ref",
    "Alt",
    "Allele",
    "Gene",
    "Feature",
    "ExonicFunc.ensGene",
]

RESULT_COLUMNS = [
    "Probability_Path",
    "Prediction_ACMG_tapes",
]


def build_snapshot(output_path: Path) -> pd.DataFrame:
    df = pd.read_csv(output_path, sep="\t", dtype=str).fillna("")
    contrib_columns = [column for column in df.columns if "_contrib" in column]
    columns = IDENTITY_COLUMNS + contrib_columns + RESULT_COLUMNS
    missing_columns = [column for column in columns if column not in df.columns]
    if missing_columns:
        raise SystemExit(
            "TAPES output is missing expected columns: "
            + ", ".join(missing_columns)
        )

    snapshot = df.loc[:, columns].copy()
    snapshot.insert(0, "Output_row", range(1, len(snapshot) + 1))
    snapshot["Probability_Path"] = pd.to_numeric(
        snapshot["Probability_Path"], errors="raise"
    ).map(lambda value: f"{value:.4f}")
    return snapshot


def render_snapshot(snapshot: pd.DataFrame) -> str:
    return snapshot.to_csv(sep="\t", index=False, line_terminator="\n")


def compare_snapshots(actual_text: str, expected_path: Path) -> None:
    expected_text = expected_path.read_text()
    if actual_text == expected_text:
        print(f"Score snapshot matches {expected_path}")
        return

    diff = difflib.unified_diff(
        expected_text.splitlines(),
        actual_text.splitlines(),
        fromfile=str(expected_path),
        tofile="actual TAPES output",
        lineterm="",
    )
    print("\n".join(diff))
    raise SystemExit("TAPES score snapshot changed")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Validate score-relevant TAPES output columns."
    )
    parser.add_argument("output", type=Path, help="TAPES TSV output to inspect")
    parser.add_argument(
        "--expected",
        type=Path,
        required=True,
        help="Committed expected snapshot TSV",
    )
    parser.add_argument(
        "--update",
        action="store_true",
        help="Rewrite the expected snapshot instead of comparing",
    )
    args = parser.parse_args()

    actual_text = render_snapshot(build_snapshot(args.output))
    if args.update:
        args.expected.parent.mkdir(parents=True, exist_ok=True)
        args.expected.write_text(actual_text)
        print(f"Updated {args.expected}")
    else:
        compare_snapshots(actual_text, args.expected)


if __name__ == "__main__":
    main()
