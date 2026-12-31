#!/usr/bin/env python3
"""Audit the shipped output tables against the scoring contract.

The unit tests cover the functions. This covers the *committed numbers*: it
re-derives DPS_v3 from its own components and asserts the invariants that the
v3 release violated, so a regression shows up in CI rather than in a dossier.

Run: ``python3 audit_outputs.py`` (network-free). Exit code 1 on any failure.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

from degradome_atlas import guardrails
from degradome_atlas.scoring import (
    ALL_E3_AND_RECEPTORS,
    HEPATIC_UPTAKE_RECEPTORS,
    NO_VIABLE_PAIRING,
    calc_dps_v3,
    calc_s_tw_v3,
    production_organs,
)
from degradome_atlas.tissues import GTEX_V8_TISSUES, HEPATIC_DISEASE_TAS

OUT_DIR = Path(__file__).resolve().parent / "output"
V3_CSV = OUT_DIR / "tpd_targets_v3_all.csv"
TARGET_GTEX_CSV = OUT_DIR / "target_gtex_matrix.csv"
E3_CSV = OUT_DIR / "e3_gtex_matrix.csv"

# The v3 release had exactly 2 distinct window values in every therapeutic area,
# because the window did not look at the target. Anything at or below this means
# the term has stopped discriminating again.
MIN_DISTINCT_WINDOWS_PER_TA = 3

failures: list[str] = []
notes: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        failures.append(message)


def load_matrix(path: Path) -> dict[str, dict[str, float]]:
    """Read a tissue x gene matrix into ``{gene: {tissue: TPM}}``."""
    frame = read_csv(path)
    frame = frame.rename(columns={frame.columns[0]: "tissue"}).set_index("tissue")
    return {gene: frame[gene].to_dict() for gene in frame.columns}


def read_csv(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    frame.columns = [c.lstrip("\ufeff") for c in frame.columns]
    return frame


def audit_expression_matrices() -> None:
    for path, label in ((TARGET_GTEX_CSV, "target"), (E3_CSV, "E3/receptor")):
        if not path.exists():
            failures.append(f"missing {label} expression matrix: {path.name}")
            continue
        frame = read_csv(path)
        tissues = frame[frame.columns[0]].tolist()
        check(
            tissues == list(GTEX_V8_TISSUES),
            f"{path.name}: rows are not the 54 GTEx v8 tissues in order "
            f"(got {len(tissues)})",
        )
        genes = [c for c in frame.columns[1:]]
        all_zero = [g for g in genes if float(frame[g].abs().sum()) == 0.0]
        check(
            not all_zero,
            f"{path.name}: {len(all_zero)} gene(s) are zero in all 54 tissues, which "
            f"scores as 'not expressed' rather than 'not fetched': {all_zero[:8]}",
        )
        one_tissue = [g for g in genes if int((frame[g] > 0).sum()) <= 1]
        check(
            not one_tissue,
            f"{path.name}: {len(one_tissue)} gene(s) are expressed in at most one tissue "
            f"-- the signature of a truncated API response: {one_tissue[:8]}",
        )
        notes.append(f"{path.name}: {len(genes)} genes x {len(tissues)} tissues")


def audit_rankings() -> None:
    if not V3_CSV.exists():
        failures.append(f"missing {V3_CSV.name}")
        return
    df = read_csv(V3_CSV)
    notes.append(f"{V3_CSV.name}: {len(df)} target/area rows")

    # 1. Guardrails actually applied to the shipped table.
    blocked = sorted({s for s in df["symbol"] if guardrails.is_excluded(s)})
    check(
        not blocked,
        f"{len(blocked)} gene(s) whose LOF is the human disease are still ranked: {blocked}",
    )

    # 2. The window must carry target-level information.
    for ta, group in df.groupby("ta_key"):
        distinct = group["e3_window_log2fc"].nunique()
        check(
            distinct >= MIN_DISTINCT_WINDOWS_PER_TA,
            f"{ta}: only {distinct} distinct window value(s) across {len(group)} targets "
            "-- the window is not target-specific",
        )

    # 3. Hepatic uptake receptors only where the hepatocyte is the degradation
    #    site: a liver indication, or a secreted target synthesised in liver.
    target_profiles = load_matrix(TARGET_GTEX_CSV) if TARGET_GTEX_CSV.exists() else {}
    for receptor in HEPATIC_UPTAKE_RECEPTORS:
        paired = df[df["recommended_E3_or_receptor"].astype(str).str.startswith(receptor)]
        off_organ = [
            row["symbol"]
            for _, row in paired.iterrows()
            if row["ta_key"] not in HEPATIC_DISEASE_TAS
            and "Liver" not in production_organs(target_profiles.get(row["symbol"], {}))
        ]
        check(
            not off_organ,
            f"{receptor} paired with {sorted(set(off_organ))}: neither a hepatic "
            "indication nor a liver-synthesised target, so the degrader concentrates "
            "in an organ the target is not in",
        )

    # 4. Every recommendation is a real, named partner.
    allowed = set(ALL_E3_AND_RECEPTORS) | {NO_VIABLE_PAIRING}
    unknown = sorted(set(df["recommended_E3_or_receptor"].astype(str)) - allowed)
    check(not unknown, f"unrecognised pairing value(s): {unknown}")

    # 5. A positive window must rest on measured co-expression.
    unrouted = df[df["recommended_E3_or_receptor"] == NO_VIABLE_PAIRING]
    check(
        bool((unrouted["e3_window_log2fc"] == 0.0).all()),
        "rows with no viable pairing carry a non-zero window",
    )

    # 6. Scores recompute from their own components.
    recomputed_tw = df.apply(
        lambda r: calc_s_tw_v3(
            r["S_TW"],
            r["e3_window_log2fc"],
            r["depmap_selectivity_class"],
            pairing=r["recommended_E3_or_receptor"],
        ),
        axis=1,
    )
    drift_tw = (recomputed_tw - df["S_TW_v3"]).abs()
    check(
        bool((drift_tw < 1e-4).all()),
        f"S_TW_v3 does not recompute for {int((drift_tw >= 1e-4).sum())} row(s); "
        f"max drift {drift_tw.max():.4f}",
    )

    recomputed_dps = df.apply(
        lambda r: calc_dps_v3(r["ta_key"], r["S_DoI_v3"], r["S_Deg"], r["S_TW_v3"], r["S_Clin"]),
        axis=1,
    )
    drift_dps = (recomputed_dps - df["DPS_v3"]).abs()
    check(
        bool((drift_dps < 1e-4).all()),
        f"DPS_v3 does not recompute for {int((drift_dps >= 1e-4).sum())} row(s); "
        f"max drift {drift_dps.max():.4f}",
    )

    # 7. Ranks are dense and ordered by score inside each area.
    for ta, group in df.groupby("ta_key"):
        ranks = sorted(group["rank_in_ta"].tolist())
        check(ranks == list(range(1, len(group) + 1)), f"{ta}: ranks are not 1..{len(group)}")
        ordered = group.sort_values("rank_in_ta")["DPS_v3"].tolist()
        check(ordered == sorted(ordered, reverse=True), f"{ta}: ranks disagree with DPS_v3")

    # 8. Scores stay inside their declared ranges.
    for column in ("S_DoI_v3", "S_Deg", "S_TW_v3", "S_Clin", "DPS_v3"):
        series = pd.to_numeric(df[column], errors="coerce")
        check(
            bool(series.between(0.0, 1.0).all()),
            f"{column} leaves [0, 1]: min {series.min():.3f} max {series.max():.3f}",
        )

    if "gtex_profile_complete" in df.columns:
        incomplete = sorted(df.loc[~df["gtex_profile_complete"].astype(bool), "symbol"].unique())
        if incomplete:
            notes.append(f"targets without a GTEx profile ({len(incomplete)}): {incomplete}")


def audit_competitive_tier() -> None:
    """The tier must agree with the curated landscape, not with a text search.

    Guards the regression this check was written for: the tier used to come from
    a ClinicalTrials.gov free-text count, which called six targets crowded that
    have no degrader programme (AKT1, ERBB2, MET, NRAS, PIK3CA, TYR).
    """
    from degradome_atlas import landscape

    df = read_csv(V3_CSV)
    notes.append(
        f"competitive landscape as of {landscape.LANDSCAPE_AS_OF}: "
        f"{len(landscape.targets_with_clinical_degrader())} targets with a clinical degrader"
    )
    for _, row in df.iterrows():
        expected = landscape.competitive_tier(
            row["symbol"], preclinical_degrader_reported=bool(row["pr_literature_ot"])
        )
        check(
            row["competitive_tier"] == expected,
            f"{row['symbol']} tier is {row['competitive_tier']!r}, landscape says {expected!r}",
        )
        check(
            int(row["clinical_degrader_phase"]) == landscape.clinical_phase(row["symbol"]),
            f"{row['symbol']} clinical_degrader_phase disagrees with the landscape table",
        )
        expected_s_clin = landscape.calc_s_clin(
            row["symbol"],
            ot_genetics_score=row["ot_genetics_score"],
            ot_overall_score=row["ot_overall_score"],
            ct_inhibitor_failed=row["ct_inhibitor_failed"],
            ct_inhibitor_total=row["ct_inhibitor_total"],
            sm_approved=row["sm_approved"],
        )
        check(
            abs(float(row["S_Clin"]) - expected_s_clin) < 1e-4,
            f"{row['symbol']} S_Clin {row['S_Clin']} does not recompute to {expected_s_clin}",
        )


def main() -> int:
    audit_expression_matrices()
    audit_rankings()
    audit_competitive_tier()

    for note in notes:
        print(f"  . {note}")
    if failures:
        print(f"\nFAIL: {len(failures)} contract violation(s)")
        for item in failures:
            print(f"  x {item}")
        return 1
    print("\nOK: shipped outputs satisfy the scoring contract")
    return 0


if __name__ == "__main__":
    sys.exit(main())
