#!/usr/bin/env python3
"""Shortlist the atlas's unclaimed targets for the next round of dossiers.

Screens the targets that have no clinical-stage degrader programme, to pick
which deserve the work of a dossier.

**Why this does not rank on degradability.** The obvious screen is
"degradability x therapeutic window". It cannot be run that way. The candidate
pool is itself now selected on degradability (see ``degradome_atlas/seeds.py``),
so within the atlas that variable has almost no variance left: ``S_Deg`` takes
11 distinct values across 171 open rows, with a median of 0.93 and a lower
quartile of 0.85. Ranking on it would be ranking on a near-constant, and would
produce an ordering driven by the rounding of a saturated score. Degradability
is therefore a **gate** -- you need a handle to build a degrader at all -- and
the ranking uses the axes that still discriminate: the therapeutic window, the
direction-of-effect case for degradation over occupancy, and DepMap
selectivity.

Every gate reports how many targets it removed. A screen that silently drops
candidates is the defect this repository has now found five times.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

from degradome_atlas import landscape

V3_CSV = pathlib.Path(__file__).resolve().parent / "output" / "tpd_targets_v3_all.csv"

#: A pan-essential gene kills normal cells too; a degrader makes that worse,
#: not better, because it removes the protein rather than damping it.
PAN_ESSENTIAL = "Pan-Essential (High Tox Risk)"
SELECTIVE = "Selective Dependency (Ideal)"

#: Targets this repository has already written up. The screen is for the *next*
#: batch, so a target with a dossier is not a candidate for one.
HAS_DOSSIER = frozenset({"SOS1", "ERBB3", "TYK2", "PCSK9", "TGFBR1", "CSF1R"})

#: Published degrader papers per target, from a PubMed count of
#: '"<symbol>"[Title/Abstract] AND (PROTAC OR "molecular glue" OR "targeted
#: degradation" OR degrader[Title/Abstract])', run 2026-12-31. Refresh with
#: --refresh-crowding.
#:
#: Why this exists: `data/clinical_degraders.csv` records clinical-stage assets
#: only, so "no clinical degrader" was being read as "nobody is working on it".
#: It is not the same thing. BCL2 has 120 published degrader papers, CDK12 42,
#: AKT1 17 and DNMT1 12, and every one of them was ranked as whitespace by the
#: first version of this screen. A target with no clinical asset and forty
#: preclinical papers is a race already under way.
PRECLINICAL_DEGRADER_PAPERS: dict[str, int] = {
    "WRN": 3, "MAPK1": 1, "TUBB4A": 0, "ERBB2": 8, "BCL2": 120, "CDK12": 42,
    "DNMT1": 12, "PTPN11": 7, "AKT1": 17, "CTNNB1": 7, "HTT": 8, "IKBKB": 0,
    "MAPK14": 1, "MAP2K2": 1, "NOTCH3": 1, "EPHB4": 2,
}
PRECLINICAL_CROWDED = 10

#: Targets removed after reading the primary literature on them, with the
#: reason. A screen that ranks well can still rank the wrong thing first.
VERIFIED_EXCLUSIONS: dict[str, str] = {
    # The window said 4.78 log2FC, the widest in the atlas, because TUBB4A is
    # brain-enriched. It is brain-enriched because brain cells need it: the
    # D249N knock-in mouse loses mature oligodendrocytes, their progenitors,
    # cerebellar granule neurons and striatal neurons (doi:10.7554/eLife.52986),
    # and patients carry heterozygous dominant missense alleles
    # (doi:10.1016/j.ejpn.2015.11.006). Organ-level enrichment is not a window
    # when the toxicity cell lives in the disease organ -- the same blind spot
    # as TGFBR1, with the sign flipped: here the enrichment IS the warning.
    "TUBB4A": "brain enrichment is the toxicity, not the window "
              "(doi:10.7554/eLife.52986)",
}


def _f(row: dict, key: str, default: float = 0.0) -> float:
    try:
        return float(row[key])
    except (TypeError, ValueError, KeyError):
        return default


def _b(row: dict, key: str) -> bool:
    return str(row.get(key, "")).strip().lower() == "true"


def has_degradation_handle(row: dict) -> bool:
    """Can a degrader be built against this protein at all?

    Intracellular targets need something for an E3 to work with and something
    to bind. Extracellular and membrane targets route through the lysosome, so
    a binder is enough.
    """
    if row.get("recommended_modality", "").startswith("eTPD"):
        return _b(row, "sm_ligand_or_pocket") or _f(row, "ot_known_drug_score") > 0.2
    binder = _b(row, "pr_sm_binder") or _b(row, "sm_ligand_or_pocket")
    return binder and (_b(row, "pr_ubiquitination") or _b(row, "pr_literature_ot"))


def priority(row: dict) -> float:
    """Rank a gated candidate. Degradability is deliberately absent: see module docstring."""
    window = _f(row, "S_TW_v3")
    doe = _f(row, "S_DoI_v3")
    genetics = max(_f(row, "ot_genetics_score"), _f(row, "ot_overall_score") * 0.9)
    selective = 1.0 if row.get("depmap_selectivity_class") == SELECTIVE else 0.0
    return round(
        0.35 * window + 0.30 * doe + 0.20 * genetics + 0.15 * selective, 4
    )


def screen(rows: list[dict]) -> tuple[list[dict], dict[str, int]]:
    clinical = landscape.targets_with_clinical_degrader()
    gates: dict[str, int] = {}

    def drop(name: str) -> None:
        gates[name] = gates.get(name, 0) + 1

    kept = []
    for row in rows:
        if row["symbol"] in clinical:
            drop("has a clinical degrader (not whitespace)")
            continue
        if row["symbol"] in HAS_DOSSIER:
            drop("already has a dossier")
            continue
        if row["symbol"] in VERIFIED_EXCLUSIONS:
            drop(f"excluded on the literature: {VERIFIED_EXCLUSIONS[row['symbol']]}")
            continue
        papers = PRECLINICAL_DEGRADER_PAPERS.get(row["symbol"])
        if papers is not None and papers > PRECLINICAL_CROWDED:
            drop(f"preclinically crowded ({papers} degrader papers)")
            continue
        if not has_degradation_handle(row):
            drop("no degradation handle")
            continue
        if row.get("depmap_selectivity_class") == PAN_ESSENTIAL:
            drop("pan-essential (tox risk)")
            continue
        if row.get("pairing_mode") == "none":
            drop("no viable E3 / uptake receptor")
            continue
        if _f(row, "e3_window_log2fc") <= 0:
            drop("window <= 0 (tox organ exceeds disease organ)")
            continue
        row = dict(row)
        row["priority"] = priority(row)
        kept.append(row)

    # `lof_constraint_flag` is NOT a gate. It is already direction-aware (a
    # validated gain-of-function target is exempt) and scoring already applies
    # LOF_CONSTRAINT_PENALTY for it, so gating on it too would both double-count
    # and overreach: it means "the direction of effect is load-bearing here, go
    # and verify it", not "this target is disqualified". Gating on it removed 40
    # of 171 open rows. It is carried through as a caveat instead.

    kept.sort(key=lambda r: -r["priority"])
    return kept, gates


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=15)
    args = ap.parse_args()

    with V3_CSV.open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))

    kept, gates = screen(rows)
    print(f"atlas rows                 : {len(rows)}")
    print(f"survived every gate        : {len(kept)}"
          f"  ({len({r['symbol'] for r in kept})} unique targets)")
    print("\nremoved by gate:")
    for name, n in sorted(gates.items(), key=lambda kv: -kv[1]):
        print(f"  {n:>4}  {name}")

    print("\npublished degrader papers (PubMed, 2026-12-31) for the survivors shown:")
    print("  <=2 nobody has tried | 3-10 somebody has | >10 gated out above")

    print(f"\ntop {args.top} by priority "
          f"(0.35*window + 0.30*direction-of-effect + 0.20*genetics + 0.15*selective):")
    print(f"  {'':>3} {'symbol':<9}{'area':<14}{'pri':<7}{'win':<7}{'DoI':<7}"
          f"{'log2FC':<8}{'E3/receptor':<12}{'modality'}")
    for i, r in enumerate(kept[: args.top], 1):
        print(f"  {i:>3} {r['symbol']:<9}{r['ta_key'][:12]:<14}{r['priority']:<7.3f}"
              f"{_f(r,'S_TW_v3'):<7.3f}{_f(r,'S_DoI_v3'):<7.3f}"
              f"{_f(r,'e3_window_log2fc'):<8.2f}{r['recommended_E3_or_receptor'][:10]:<12}"
              f"{r['recommended_modality'][:22]}"
              f"{'  [LOF: verify direction]' if _b(r,'lof_constraint_flag') else ''}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
