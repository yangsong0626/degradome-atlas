#!/usr/bin/env python3
"""v3 enrichment: DepMap CRISPR selectivity, gnomAD LOF constraint, target GTEx profile.

Step 2 of 3. Adds real multi-omics columns to the v2 master table:

  1. DepMap CRISPR essentiality and lineage selectivity (Open Targets v4)
  2. gnomAD loss-of-function observed/expected constraint (Open Targets v4)
  3. The target's own GTEx v8 median TPM across all 54 tissues
     (GTEx Portal API v2 -- see degradome_atlas.gtex for why not Open Targets)

Outputs:
  - output/tpd_targets_v3_all.csv       master table with omics columns
  - output/target_gtex_matrix.csv       54 x N target expression matrix
  - output/provenance_enrich.json       endpoints, dataset versions, fetch time

E3 pairing, the therapeutic window and DPS_v3 are computed downstream in
patch_gtex_e3_v3.py, which has both expression matrices in hand. This script no
longer duplicates that logic: it previously computed a window that the next
step unconditionally overwrote.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd

from degradome_atlas import guardrails
from degradome_atlas.gtex import fetch_median_tpm
from degradome_atlas.http_client import PROVENANCE, UpstreamError, graphql
from degradome_atlas.scoring import summarise_tissue_profile
from degradome_atlas.tissues import GTEX_V8_TISSUES

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "output")
V2_CSV = os.path.join(OUT_DIR, "tpd_targets_all.csv")
V3_CSV = os.path.join(OUT_DIR, "tpd_targets_v3_all.csv")
TARGET_GTEX_CSV = os.path.join(OUT_DIR, "target_gtex_matrix.csv")

# Acid alpha-glucosidase: Pompe disease is its deficiency state.
EXTRA_LOF_EXCLUDE = {"GAA"}

OMICS_QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    geneticConstraint { constraintType oe }
    depMapEssentiality {
      tissueName
      screens { geneEffect }
    }
  }
}
"""

EMPTY_OMICS: dict[str, object] = {
    "depmap_n_screens": 0,
    "depmap_n_dep": 0,
    "depmap_pct_dep": 0.0,
    "depmap_min_effect": 0.0,
    "depmap_top_lineage": "",
    "depmap_selectivity_class": "Not_Screened",
    "lof_oe": None,
}


def classify_dependency(effects: list[float]) -> tuple[str, int, float]:
    """DepMap selectivity class from pooled gene-effect scores."""
    n_dep = sum(1 for e in effects if e < -0.5)
    pct = n_dep / len(effects)
    if pct >= 0.75:
        klass = "Pan-Essential (High Tox Risk)"
    elif pct >= 0.03:
        klass = "Selective Dependency (Ideal)"
    elif min(effects) < -0.6:
        klass = "Niche/Context Dependency"
    else:
        klass = "Non-Essential in 2D Prolif"
    return klass, n_dep, pct


def fetch_target_omics(ensembl_id: str) -> dict:
    """DepMap + gnomAD for one target. Raises rather than returning empty data."""
    out = dict(EMPTY_OMICS)
    data = graphql(
        OT_URL,
        OMICS_QUERY,
        {"id": ensembl_id},
        source="Open Targets v4 (depMapEssentiality, geneticConstraint)",
        timeout=35,
    )
    target = (data.get("data") or {}).get("target") or {}

    for constraint in target.get("geneticConstraint") or []:
        if constraint.get("constraintType") == "lof" and constraint.get("oe") is not None:
            out["lof_oe"] = round(float(constraint["oe"]), 3)

    all_effects: list[float] = []
    lineage_means: list[tuple[str, float]] = []
    for lineage in target.get("depMapEssentiality") or []:
        effects = [
            s["geneEffect"]
            for s in (lineage.get("screens") or [])
            if s.get("geneEffect") is not None
        ]
        if not effects:
            continue
        all_effects.extend(effects)
        if len(effects) >= 5:
            lineage_means.append((lineage.get("tissueName", ""), sum(effects) / len(effects)))

    if all_effects:
        klass, n_dep, pct = classify_dependency(all_effects)
        out.update(
            depmap_n_screens=len(all_effects),
            depmap_n_dep=n_dep,
            depmap_pct_dep=round(pct, 4),
            depmap_min_effect=round(min(all_effects), 3),
            depmap_selectivity_class=klass,
        )
        if lineage_means:
            lineage_means.sort(key=lambda kv: kv[1])
            out["depmap_top_lineage"] = f"{lineage_means[0][0]} ({lineage_means[0][1]:.2f})"
    return out


def fetch_target_expression(symbols: list[str]) -> tuple[dict[str, dict[str, float]], dict[str, str]]:
    """GTEx v8 54-tissue profiles for every target symbol, failures reported."""
    profiles: dict[str, dict[str, float]] = {}
    failures: dict[str, str] = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(fetch_median_tpm, s): s for s in symbols}
        for future in as_completed(futures):
            symbol = futures[future]
            try:
                profiles[symbol] = future.result()
            except UpstreamError as exc:
                failures[symbol] = str(exc)
    return profiles, failures


def main() -> None:
    df = pd.read_csv(V2_CSV)
    df.columns = [c.lstrip("\ufeff") for c in df.columns]

    blocked = {
        s: guardrails.exclusion_reason(s)
        for s in df["symbol"].unique()
        if guardrails.is_excluded(s) or s in EXTRA_LOF_EXCLUDE
    }
    if blocked:
        print(f"1. Guardrails removing {len(blocked)} gene(s) whose LOF is the disease:")
        for symbol, reason in sorted(blocked.items()):
            print(f"   - {symbol}: {reason or 'deficiency disease'}")
        df = df[~df["symbol"].isin(blocked)].copy()

    ensgs = df["ensembl_id"].dropna().unique().tolist()
    print(f"\n2. DepMap CRISPR + gnomAD constraint for {len(ensgs)} targets...")
    omics: dict[str, dict] = {}
    with ThreadPoolExecutor(max_workers=5) as pool:
        futures = {pool.submit(fetch_target_omics, e): e for e in ensgs}
        for future in as_completed(futures):
            ensg = futures[future]
            try:
                omics[ensg] = future.result()
            except UpstreamError as exc:
                print(f"   ! {ensg}: {exc}")
                omics[ensg] = dict(EMPTY_OMICS)
    omics_df = pd.DataFrame.from_dict(omics, orient="index")
    omics_df.index.name = "ensembl_id"
    df = df.merge(omics_df, on="ensembl_id", how="left")

    symbols = sorted(df["symbol"].dropna().unique().tolist())
    print(f"\n3. GTEx v8 54-tissue profiles for {len(symbols)} targets (GTEx Portal API v2)...")
    profiles, failures = fetch_target_expression(symbols)
    print(f"   resolved {len(profiles)}/{len(symbols)}")
    for symbol, message in sorted(failures.items()):
        print(f"   ! {symbol}: {message.splitlines()[0]}")

    gtex_df = pd.DataFrame(
        {s: [profiles[s].get(t, 0.0) for t in GTEX_V8_TISSUES] for s in sorted(profiles)},
        index=list(GTEX_V8_TISSUES),
    ).round(3)
    gtex_df.index.name = "GTEx_v8_Tissue"
    gtex_df.to_csv(TARGET_GTEX_CSV, encoding="utf-8-sig")

    def column(symbol: str, tissue: str) -> float:
        return round(float(profiles.get(symbol, {}).get(tissue, 0.0)), 2)

    df["gtex_profile_complete"] = df["symbol"].isin(profiles)
    df["gtex_top3_tissues"] = df["symbol"].map(
        lambda s: summarise_tissue_profile(profiles[s]) if s in profiles else ""
    )
    df["gtex_liver_tpm"] = df["symbol"].map(lambda s: column(s, "Liver"))
    df["gtex_brain_tpm"] = df["symbol"].map(lambda s: column(s, "Brain_Cortex"))
    df["gtex_heart_tpm"] = df["symbol"].map(lambda s: column(s, "Heart_Left_Ventricle"))
    df["gtex_blood_tpm"] = df["symbol"].map(lambda s: column(s, "Whole_Blood"))

    df["lof_constraint_flag"] = df.apply(
        lambda r: guardrails.lof_constraint_flag(
            r.get("lof_oe"), str(r.get("direction_of_effect", ""))
        ),
        axis=1,
    )

    # S_DoI_v3: DepMap selectivity moves oncology targets, LOF intolerance costs
    # any target whose direction of effect is not independently validated.
    def s_doi_v3(row) -> float:
        score = float(row["S_DoI"])
        if row["ta_key"] == "Oncology":
            if row["depmap_selectivity_class"] == "Selective Dependency (Ideal)":
                score = min(1.0, score + 0.06)
            elif row["depmap_selectivity_class"] == "Pan-Essential (High Tox Risk)":
                score = max(0.0, score - 0.12)
        score -= guardrails.lof_constraint_penalty(
            row.get("lof_oe"), str(row.get("direction_of_effect", ""))
        )
        return round(max(0.0, score), 4)

    df["S_DoI_v3"] = df.apply(s_doi_v3, axis=1)
    df.to_csv(V3_CSV, index=False, encoding="utf-8-sig")

    PROVENANCE.record(
        "GTEx target profiles",
        resolved=len(profiles),
        requested=len(symbols),
        failures=sorted(failures),
    )
    PROVENANCE.record("Guardrails", removed=sorted(blocked))
    PROVENANCE.write(os.path.join(OUT_DIR, "provenance_enrich.json"))

    flagged = int(df["lof_constraint_flag"].sum())
    print(
        f"\nDone. {len(df)} targets -> {V3_CSV}\n"
        f"  target GTEx matrix: {TARGET_GTEX_CSV}\n"
        f"  LOF-constraint flagged: {flagged}\n"
        f"  Next: python3 patch_gtex_e3_v3.py"
    )


if __name__ == "__main__":
    main()
