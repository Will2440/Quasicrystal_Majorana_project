#!/usr/bin/env python3
"""Combine completed frontier summaries without duplicating transition files."""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    args = parser.parse_args()
    root = args.campaign.resolve(strict=True)
    rows = []
    for ratio in ("gold", "silver"):
        for method in ("dense", "predictive"):
            for policy in ("fixed", "delta", "mu0"):
                base = root / ratio / method / policy
                completed = 0
                for task in sorted(base.glob("rho_*")):
                    for marker in sorted(task.glob("delta_*.done")):
                        summary = marker.with_name(marker.stem + "_summary.csv")
                        transitions = marker.with_name(marker.stem + "_transitions.csv")
                        if not summary.is_file() or not transitions.is_file():
                            raise RuntimeError(f"Completed frontier has missing files: {marker}")
                        with summary.open(newline="") as stream:
                            records = list(csv.DictReader(stream))
                        if len(records) != 1:
                            raise RuntimeError(f"Expected one summary row: {summary}")
                        rows.append({"ratio": ratio, "method": method, "policy": policy,
                                     **records[0]})
                        completed += 1
                print(f"{ratio:6} {method:10} {policy:5}: {completed}/4961 frontiers")
    if not rows:
        raise SystemExit("No completed frontiers found; no summary was written.")
    output = root / "completed_frontiers.csv"
    if output.exists():
        raise SystemExit(f"Refusing to overwrite {output}; move or remove it first.")
    with output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} frontier summaries to {output}")


if __name__ == "__main__":
    main()
