#!/usr/bin/env python3
"""Cross the atlas's target universe against clinical-stage degrader programmes.

Answers three questions, and keeps them separable:

1. Which atlas targets already have a degrader in the clinic (occupied)?
2. Which clinical degrader targets are missing from the atlas (blind spots)?
3. Which atlas targets have no degrader programme at all (open)?

The landscape in data/clinical_degraders.csv is hand-curated from
ClinicalTrials.gov with an NCT id per row, because the pipeline's own
``competitive_tier`` is not trustworthy for this: it classifies a target as
"Benchmark (Clinical Degrader)" on a free-text CT.gov hit for
``<symbol> AND (PROTAC OR degrader OR "molecular glue" OR LYTAC)``. That query
matches a trial that merely mentions the words, so TYR collected 13 "degrader"
trials from the word "tyrosine", and six of the thirteen flagged targets have
no degrader programme at all. ``--audit-tier`` prints that comparison.

Usage:
    python3 compare_landscape.py
    python3 compare_landscape.py --audit-tier
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parent
LANDSCAPE = ROOT / "data" / "clinical_degraders.csv"
ATLAS = ROOT / "output" / "tpd_targets_v3_all.csv"

# Targets the pipeline marked as having a clinical degrader where a direct
# ClinicalTrials.gov search for "<name> degrader" returns nothing. Recorded so
# the number is reproducible rather than asserted.
TIER_FALSE_POSITIVES = ("AKT1", "PIK3CA", "NRAS", "MET", "ERBB2", "TYR")


def read_csv(path: pathlib.Path) -> list[dict[str, str]]:
    if not path.exists():
        sys.exit(f"missing {path} -- run the pipeline first")
    with path.open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit-tier", action="store_true",
                    help="compare the pipeline's competitive_tier against the curated landscape")
    args = ap.parse_args()

    landscape = read_csv(LANDSCAPE)
    atlas_rows = read_csv(ATLAS)

    # One row per asset; collapse to targets, keeping the most advanced phase.
    phase_by_target: dict[str, int] = {}
    assets_by_target: dict[str, list[str]] = defaultdict(list)
    for row in landscape:
        t = row["target"]
        phase_by_target[t] = max(phase_by_target.get(t, 0), int(row["max_phase"]))
        assets_by_target[t].append(row["lead_asset"])

    clinical = set(phase_by_target)
    atlas = {r["symbol"] for r in atlas_rows}

    occupied = sorted(atlas & clinical, key=lambda t: (-phase_by_target[t], t))
    blind_spots = sorted(clinical - atlas, key=lambda t: (-phase_by_target[t], t))
    open_targets = atlas - clinical

    print(f"atlas targets                      : {len(atlas)}")
    print(f"targets with a clinical degrader   : {len(clinical)}")
    print()
    print(f"[1] occupied -- in atlas AND in clinic : {len(occupied)}")
    for t in occupied:
        print(f"      Ph{phase_by_target[t]}  {t:<8} {'; '.join(assets_by_target[t])[:70]}")
    print()
    print(f"[2] blind spots -- in clinic, NOT in atlas : {len(blind_spots)}")
    for t in blind_spots:
        print(f"      Ph{phase_by_target[t]}  {t:<8} {'; '.join(assets_by_target[t])[:70]}")
    print()
    print(f"[3] open -- in atlas, no degrader programme : {len(open_targets)}")

    # An atlas loaded with one family is not 117 independent opportunities.
    families = {
        "PDE": lambda s: s.startswith("PDE"),
        "sarcomere": lambda s: s in {"MYH6", "MYH7", "MYL2", "TNNC1", "TNNI3", "TNNT2"},
        "ion channel": lambda s: s.startswith(("CACNA", "KCN", "SCN")),
        "RAS/RAF/MAPK": lambda s: s in {"HRAS", "RAF1", "MAP2K1", "MAPK1", "SOS1", "PTPN11"},
    }
    print("      of which, by family:")
    counted: set[str] = set()
    for label, pred in families.items():
        hits = {s for s in open_targets if pred(s)}
        counted |= hits
        print(f"        {label:<14} {len(hits):>3}")
    print(f"        {'everything else':<14} {len(open_targets - counted):>3}")

    if args.audit_tier:
        print()
        print("--- competitive_tier audit ---")
        flagged = sorted({r["symbol"] for r in atlas_rows
                          if r["competitive_tier"] == "Benchmark (Clinical Degrader)"})
        print(f"pipeline flagged as Benchmark (Clinical Degrader): {len(flagged)}")
        for sym in flagged:
            verdict = "OK" if sym in clinical else "NOT CONFIRMED"
            print(f"  {sym:<8} {verdict}")
        wrong = [s for s in flagged if s not in clinical]
        print(f"\n{len(wrong)}/{len(flagged)} unconfirmed: {', '.join(wrong)}")
        print("Expected unconfirmed set:", ", ".join(TIER_FALSE_POSITIVES))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
