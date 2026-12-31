#!/usr/bin/env python3
"""Step 3 of 3: E3 matrix, target-specific therapeutic window, DPS_v3, re-ranking.

Fetches the GTEx v8 54-tissue profile for every ligandable E3 ligase and uptake
receptor, pairs each target with the partner that maximises their *joint*
expression window, and re-scores and re-ranks the table.

Window definition: see degradome_atlas.scoring. A degrader needs target and E3
in the same cell, so the window is computed on per-tissue
``min(target_TPM, E3_TPM)``. The previous release scored the E3's own tissue
ratio with no reference to the target, which gave every target in a therapeutic
area the same window and handed cardiac ion channels the hepatic ASGR1 ratio.

Outputs:
  - output/tpd_targets_v3_all.csv       re-scored and re-ranked, in place
  - output/tpd_targets_v3_by_ta.xlsx    workbook, one sheet per therapeutic area
  - output/e3_gtex_matrix.csv           54 x 16 E3/receptor expression matrix
  - output/mining_summary_v3.md         ranked tables
  - output/provenance_window.json
"""

from __future__ import annotations

import os

import pandas as pd

from degradome_atlas.gtex import fetch_median_tpm
from degradome_atlas.http_client import PROVENANCE, UpstreamError
from degradome_atlas import landscape
from degradome_atlas.scoring import (
    ALL_E3_AND_RECEPTORS,
    NO_VIABLE_PAIRING,
    calc_dps_v3,
    calc_s_tw_v3,
    pairing_mode,
    recommend_best_e3,
)
from degradome_atlas.tissues import GTEX_V8_TISSUES

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "output")
V3_CSV = os.path.join(OUT_DIR, "tpd_targets_v3_all.csv")
TARGET_GTEX_CSV = os.path.join(OUT_DIR, "target_gtex_matrix.csv")
E3_CSV = os.path.join(OUT_DIR, "e3_gtex_matrix.csv")
BENCHMARK_TIER = "Benchmark (Clinical Degrader)"


def is_secreted(row) -> bool:
    """Whether UniProt annotates the target as secreted.

    Read from `subcellular_locations` only. The `protein_class` bucket
    "Non-enzymatic / Scaffold / Secreted" names three different things at once,
    so matching on it would mark every scaffold protein secreted and hand them a
    hepatocyte plasma-sink pairing they cannot use.
    """
    return "secreted" in str(row.get("subcellular_locations", "")).lower()


def load_matrix(path: str) -> dict[str, dict[str, float]]:
    """Read a 54-row tissue x gene matrix into ``{gene: {tissue: TPM}}``."""
    frame = pd.read_csv(path)
    frame = frame.rename(columns={frame.columns[0]: "tissue"}).set_index("tissue")
    return {gene: frame[gene].to_dict() for gene in frame.columns}


def fetch_e3_matrix() -> dict[str, dict[str, float]]:
    profiles: dict[str, dict[str, float]] = {}
    for symbol in ALL_E3_AND_RECEPTORS:
        try:
            profiles[symbol] = fetch_median_tpm(symbol)
            liver = profiles[symbol].get("Liver", 0.0)
            blood = profiles[symbol].get("Whole_Blood", 0.0)
            print(f"   {symbol:7s} {len(profiles[symbol])} tissues | Liver={liver:8.2f} Blood={blood:7.2f}")
        except UpstreamError as exc:
            raise SystemExit(
                f"Cannot score without {symbol}: {exc}\n"
                "Every partner must resolve; a missing profile would silently read as "
                "'this ligase is not expressed anywhere'."
            ) from exc
    return profiles


def main() -> None:
    print("1. GTEx v8 profiles for ligandable E3 ligases and uptake receptors...")
    e3_profiles = fetch_e3_matrix()
    e3_df = pd.DataFrame(
        {s: [e3_profiles[s].get(t, 0.0) for t in GTEX_V8_TISSUES] for s in ALL_E3_AND_RECEPTORS},
        index=list(GTEX_V8_TISSUES),
    ).round(2)
    e3_df.index.name = "GTEx_v8_Tissue"
    e3_df.to_csv(E3_CSV, encoding="utf-8-sig")

    if not os.path.exists(TARGET_GTEX_CSV):
        raise SystemExit(
            f"{TARGET_GTEX_CSV} not found. Run enrich_v3_depmap_e3.py first: the window "
            "is target-specific and cannot be computed from the E3 matrix alone."
        )
    target_profiles = load_matrix(TARGET_GTEX_CSV)

    df = pd.read_csv(V3_CSV)
    df.columns = [c.lstrip("\ufeff") for c in df.columns]

    print(f"\n2. Pairing {len(df)} target/area rows against {len(ALL_E3_AND_RECEPTORS)} partners...")
    pairings, windows, rationales, modes = [], [], [], []
    for _, row in df.iterrows():
        profile = target_profiles.get(row["symbol"])
        if not profile:
            pairings.append(NO_VIABLE_PAIRING)
            windows.append(0.0)
            rationales.append("No GTEx v8 profile resolved for this target")
            modes.append("none")
            continue
        secreted = is_secreted(row)
        partner, l2fc, why = recommend_best_e3(
            row["ta_key"],
            row["recommended_modality"],
            profile,
            e3_profiles,
            is_secreted=secreted,
        )
        pairings.append(partner)
        windows.append(l2fc)
        rationales.append(why)
        modes.append(pairing_mode(partner, row["ta_key"], profile, is_secreted=secreted))

    df["recommended_E3_or_receptor"] = pairings
    df["e3_window_log2fc"] = windows
    df["e3_pairing_rationale"] = rationales
    df["pairing_mode"] = modes

    df["S_TW_v3"] = df.apply(
        lambda r: calc_s_tw_v3(
            r["S_TW"],
            r["e3_window_log2fc"],
            r["depmap_selectivity_class"],
            pairing=r["recommended_E3_or_receptor"],
        ),
        axis=1,
    )
    # S_Clin is recomputed here from stored components so a landscape edit takes
    # effect without re-running the networked mining step. Both paths call the
    # same function, so they cannot drift.
    df["clinical_degrader_phase"] = df["symbol"].map(landscape.clinical_phase)
    df["S_Clin"] = df.apply(
        lambda r: landscape.calc_s_clin(
            r["symbol"],
            ot_genetics_score=r["ot_genetics_score"],
            ot_overall_score=r["ot_overall_score"],
            ct_inhibitor_failed=r["ct_inhibitor_failed"],
            ct_inhibitor_total=r["ct_inhibitor_total"],
            sm_approved=r["sm_approved"],
        ),
        axis=1,
    )
    df["competitive_tier"] = df.apply(
        lambda r: landscape.competitive_tier(
            r["symbol"], preclinical_degrader_reported=bool(r["pr_literature_ot"])
        ),
        axis=1,
    )

    df["DPS_v3"] = df.apply(
        lambda r: calc_dps_v3(r["ta_key"], r["S_DoI_v3"], r["S_Deg"], r["S_TW_v3"], r["S_Clin"]),
        axis=1,
    )

    ta_frames: dict[str, pd.DataFrame] = {}
    for ta_key, group in df.groupby("ta_key", sort=False):
        ranked = group.sort_values(
            by=["DPS_v3", "ot_overall_score"], ascending=[False, False]
        ).reset_index(drop=True)
        ranked["rank_in_ta"] = ranked.index + 1
        ta_frames[ta_key] = ranked
    master = pd.concat(ta_frames.values(), ignore_index=True)
    master.to_csv(V3_CSV, index=False, encoding="utf-8-sig")

    xlsx = os.path.join(OUT_DIR, "tpd_targets_v3_by_ta.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:
        whitespace = [g[g["competitive_tier"] != BENCHMARK_TIER].head(10) for g in ta_frames.values()]
        pd.concat(whitespace, ignore_index=True).to_excel(
            writer, sheet_name="Top_Whitespace_v3", index=False
        )
        master.to_excel(writer, sheet_name="All_Targets_v3", index=False)
        for ta_key, group in ta_frames.items():
            group.to_excel(writer, sheet_name=ta_key[:31], index=False)
        e3_df.reset_index().to_excel(writer, sheet_name="E3_GTEx_54Tissues", index=False)

    unroutable = int((master["recommended_E3_or_receptor"] == NO_VIABLE_PAIRING).sum())
    lines = [
        "# 分治疗领域可降解靶点榜单（v4：靶点 × E3 共表达治疗窗）\n",
        "治疗窗按**每个组织的 min(靶点 TPM, E3 TPM)** 计算：降解剂只在靶点和 E3 同时存在的细胞里起作用。",
        "v3 版本用的是 E3 自身的组织比值、完全不看靶点，因此同一治疗领域内每个靶点拿到的治疗窗都一样。\n",
        f"- 靶点/领域组合：{len(master)}",
        f"- 无可用配对（共表达低于 {1.0} TPM 下限）：{unroutable}",
        f"- E3/受体候选：{', '.join(ALL_E3_AND_RECEPTORS)}\n",
    ]
    for ta_key, group in ta_frames.items():
        lines.append(f"\n## {group['ta_label'].iloc[0]}\n")
        top = group[group["competitive_tier"] != BENCHMARK_TIER].head(8)
        lines.append(
            "| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体 (log2FC) | 共表达依据 | DepMap 选择性 | 抑制剂临床(终止) |"
        )
        lines.append("| :--- | :--- | :---: | :--- | :--- | :--- | :--- | :---: |")
        for _, r in top.iterrows():
            depmap = (
                f"{r['depmap_selectivity_class'].split(' ')[0]} ({int(r['depmap_n_dep'])}株, {r['depmap_min_effect']:.2f})"
                if r["depmap_n_screens"] > 0
                else "N/A"
            )
            lines.append(
                f"| #{r['rank_in_ta']} | **{r['symbol']}** | {r['DPS_v3']:.3f} | {r['recommended_modality']} "
                f"| **{r['recommended_E3_or_receptor']}** ({r['e3_window_log2fc']:+.2f}) | {r['e3_pairing_rationale']} "
                f"| {depmap} | {r['ct_inhibitor_total']} ({r['ct_inhibitor_failed']}) |"
            )
    with open(os.path.join(OUT_DIR, "mining_summary_v3.md"), "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines))

    PROVENANCE.record("E3 window", partners=list(ALL_E3_AND_RECEPTORS), unroutable=unroutable)
    PROVENANCE.write(os.path.join(OUT_DIR, "provenance_window.json"))

    print(f"  pairing modes: {master['pairing_mode'].value_counts().to_dict()}")
    distinct = master.groupby("ta_key")["e3_window_log2fc"].nunique().to_dict()
    print(f"\nDone. {len(master)} rows re-ranked -> {V3_CSV}")
    print(f"  distinct window values per area (v3 release had 2 everywhere): {distinct}")
    print(f"  targets with no viable pairing: {unroutable}")


if __name__ == "__main__":
    main()
