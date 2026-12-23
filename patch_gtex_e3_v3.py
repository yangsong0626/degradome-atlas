#!/usr/bin/env python3
"""Patch v3 outputs with complete 54-tissue GTEx v8 median TPM matrix from GTEx Portal API v2."""
import os
import math
import requests
import pandas as pd

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
V3_CSV = os.path.join(OUT_DIR, "tpd_targets_v3_all.csv")

LIGANDABLE_E3S = [
    "CRBN", "VHL", "DCAF16", "DCAF11", "DCAF15", "KLHDC2",
    "KEAP1", "FBXO22", "RNF114", "BIRC2", "XIAP", "MDM2", "ASGR1"
]

TA_ORGAN_MAP = {
    "Oncology": {
        "disease_kw": ["lung", "breast", "colon", "pancreas", "prostate", "ovary", "stomach", "liver"],
        "tox_kw": ["whole_blood", "heart_left_ventricle"],
        "tox_label": "Whole_Blood/Heart",
    },
    "Autoimmune_Inflammation": {
        "disease_kw": ["spleen", "whole_blood", "cells_ebv", "small_intestine", "colon"],
        "tox_kw": ["heart_left_ventricle", "liver", "brain_cortex"],
        "tox_label": "Heart/Liver/Brain",
    },
    "CNS_Neurodegeneration": {
        "disease_kw": ["brain_cortex", "brain_frontal_cortex", "brain_substantia_nigra", "brain_hippocampus"],
        "tox_kw": ["whole_blood", "liver", "heart_left_ventricle"],
        "tox_label": "Blood/Liver/Heart",
    },
    "Cardiovascular": {
        "disease_kw": ["artery_aorta", "artery_coronary", "liver", "heart_left_ventricle"],
        "tox_kw": ["whole_blood", "brain_cortex", "kidney_cortex"],
        "tox_label": "Blood/Brain/Kidney",
    },
    "MASH_Metabolic": {
        "disease_kw": ["liver"],
        "tox_kw": ["heart_left_ventricle", "heart_atrial_appendage", "whole_blood"],
        "tox_label": "Heart/Blood",
    },
}

TA_WEIGHTS = {
    "Oncology": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
    "Autoimmune_Inflammation": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
    "CNS_Neurodegeneration": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
    "Cardiovascular": {"doi": 0.25, "deg": 0.25, "tw": 0.20, "clin": 0.30},
    "MASH_Metabolic": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
}


def fetch_gtex_v8_54tissues(symbol: str) -> dict:
    r = requests.get("https://gtexportal.org/api/v2/reference/gene", params={"geneId": symbol}, timeout=15).json()
    hits = [x for x in r.get("data", []) if x.get("geneSymbol") == symbol]
    if not hits:
        hits = r.get("data", [])
    if not hits:
        return {}
    gid = hits[0]["gencodeId"]
    r2 = requests.get(
        "https://gtexportal.org/api/v2/expression/medianGeneExpression",
        params={"gencodeId": gid, "datasetId": "gtex_v8"},
        timeout=20,
    ).json()
    return {x["tissueSiteDetailId"]: float(x["median"]) for x in r2.get("data", []) if x.get("median") is not None}


def avg_tpm(gtex_dict: dict, keywords: list) -> float:
    vals = [v for k, v in gtex_dict.items() if any(kw in k.lower() for kw in keywords)]
    return sum(vals) / len(vals) if vals else 0.0


def recommend_best_e3(ta_key: str, modality: str, e3_gtex: dict):
    if modality.startswith("eTPD"):
        if ta_key in {"MASH_Metabolic", "Cardiovascular"}:
            asgr1_liver = avg_tpm(e3_gtex.get("ASGR1", {}), ["liver"])
            asgr1_heart = avg_tpm(e3_gtex.get("ASGR1", {}), ["heart"])
            l2fc = math.log2((asgr1_liver + 1.0) / (asgr1_heart + 1.0))
            return "ASGR1 (Liver LYTAC/MoDE-A)", round(l2fc, 2), f"Liver TPM={asgr1_liver:.1f} vs Heart={asgr1_heart:.2f}"
        return "CI-M6PR / Tissue-AbTAC", 1.5, "Extracellular/Membrane lysosomal routing"

    cfg = TA_ORGAN_MAP[ta_key]
    scored = []
    for e3_sym, gtex_dict in e3_gtex.items():
        if e3_sym == "ASGR1":
            continue
        dis_tpm = avg_tpm(gtex_dict, cfg["disease_kw"])
        tox_tpm = avg_tpm(gtex_dict, cfg["tox_kw"])
        if dis_tpm < 5.0:
            continue
        l2fc = math.log2((dis_tpm + 1.0) / (tox_tpm + 1.0))
        scored.append((l2fc, e3_sym, dis_tpm, tox_tpm))
    scored.sort(reverse=True)
    if not scored:
        return "VHL", 0.0, "Default fallback"
    l2fc, best_e3, dis_tpm, tox_tpm = scored[0]
    runner_up = f" (2nd: {scored[1][1]} {scored[1][0]:+.2f})" if len(scored) > 1 else ""
    return best_e3, round(l2fc, 2), f"Disease TPM={dis_tpm:.1f} vs {cfg['tox_label']} TPM={tox_tpm:.1f}{runner_up}"


def main():
    e3_gtex = {}
    for sym in LIGANDABLE_E3S:
        e3_gtex[sym] = fetch_gtex_v8_54tissues(sym)
        print(f"GTEx v8 {sym}: {len(e3_gtex[sym])} tissues | Liver={e3_gtex[sym].get('Liver', 0):.1f}, Blood={e3_gtex[sym].get('Whole_Blood', 0):.1f}, Heart={e3_gtex[sym].get('Heart_Left_Ventricle', 0):.1f}, Brain={e3_gtex[sym].get('Brain_Cortex', 0):.1f}")

    e3_df = pd.DataFrame(e3_gtex).fillna(0.0).round(2)
    e3_df.index.name = "GTEx_v8_Tissue"
    e3_df.to_csv(os.path.join(OUT_DIR, "e3_gtex_matrix.csv"), encoding="utf-8-sig")

    df = pd.read_csv(V3_CSV)
    best_e3s, e3_l2fcs, e3_details = [], [], []
    for _, r in df.iterrows():
        e3, l2fc, det = recommend_best_e3(r["ta_key"], r["recommended_modality"], e3_gtex)
        best_e3s.append(e3)
        e3_l2fcs.append(l2fc)
        e3_details.append(det)

    df["recommended_E3_or_receptor"] = best_e3s
    df["e3_window_log2fc"] = e3_l2fcs
    df["e3_pairing_rationale"] = e3_details

    def calc_stw_v3(r):
        base = r["S_TW"]
        e3_bonus = 1.0 / (1.0 + math.exp(-0.7 * (r["e3_window_log2fc"] - 0.5)))
        pan_ess_penalty = 0.25 if r["depmap_selectivity_class"] == "Pan-Essential (High Tox Risk)" else 0.0
        return round(max(0.15, min(1.0, 0.55 * base + 0.45 * e3_bonus - pan_ess_penalty)), 4)

    df["S_TW_v3"] = df.apply(calc_stw_v3, axis=1)
    df["DPS_v3"] = df.apply(
        lambda r: round(
            TA_WEIGHTS[r["ta_key"]]["doi"] * r["S_DoI_v3"]
            + TA_WEIGHTS[r["ta_key"]]["deg"] * r["S_Deg"]
            + TA_WEIGHTS[r["ta_key"]]["tw"] * r["S_TW_v3"]
            + TA_WEIGHTS[r["ta_key"]]["clin"] * r["S_Clin"],
            4,
        ),
        axis=1,
    )

    ta_dfs = {}
    re_ranked = []
    for ta_key, grp in df.groupby("ta_key", sort=False):
        g = grp.sort_values(by=["DPS_v3", "ot_overall_score"], ascending=[False, False]).reset_index(drop=True)
        g["rank_in_ta"] = g.index + 1
        ta_dfs[ta_key] = g
        re_ranked.append(g)

    master_v3 = pd.concat(re_ranked, ignore_index=True)
    master_v3.to_csv(V3_CSV, index=False, encoding="utf-8-sig")

    v3_xlsx = os.path.join(OUT_DIR, "tpd_targets_v3_by_ta.xlsx")
    with pd.ExcelWriter(v3_xlsx, engine="openpyxl") as writer:
        top_ws = [g[g["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(10) for g in ta_dfs.values()]
        pd.concat(top_ws, ignore_index=True).to_excel(writer, sheet_name="Top_Whitespace_v3", index=False)
        master_v3.to_excel(writer, sheet_name="All_Targets_v3", index=False)
        for ta_key, g in ta_dfs.items():
            g.to_excel(writer, sheet_name=ta_key[:31], index=False)
        e3_df.reset_index().to_excel(writer, sheet_name="E3_GTEx_54Tissues", index=False)

    md = [
        "# 分治疗领域可降解靶点真实数据挖掘榜单（v3：融合 DepMap CRISPR + GTEx v8 54组织 E3 表达矩阵）\n",
        "新增真实多组学维度：**DepMap 1,250+ 细胞系 CRISPR 依赖选择性**、**12 个可配体化 E3 连接酶 + ASGR1 的 GTEx v8 全 54 组织 TPM 矩阵**、以及自动计算的**最优减毒 E3 配对（$\log_2 \text{FC}$ 治疗窗）**。\n",
    ]
    for ta_key, g in ta_dfs.items():
        ta_label = g["ta_label"].iloc[0]
        md.append(f"\n## {ta_label}\n")
        ws = g[g["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(8)
        md.append("| 排名 | 靶点 | DPS_v3 | 推荐模态 | 最优 E3 / 受体配对 (log2FC) | DepMap 选择性 (依赖株数/最小效应) | 抑制剂临床(终止) |")
        md.append("| :--- | :--- | :---: | :--- | :--- | :--- | :---: |")
        for _, r in ws.iterrows():
            dm_str = f"{r['depmap_selectivity_class'].split(' ')[0]} ({int(r['depmap_n_dep'])}株, {r['depmap_min_effect']:.2f})" if r["depmap_n_screens"] > 0 else "N/A"
            md.append(
                f"| #{r['rank_in_ta']} | **{r['symbol']}** | {r['DPS_v3']:.3f} | {r['recommended_modality']} | **{r['recommended_E3_or_receptor']}** ({r['e3_window_log2fc']:+.2f}) | {dm_str} | {r['ct_inhibitor_total']} ({r['ct_inhibitor_failed']}) |"
            )

    with open(os.path.join(OUT_DIR, "mining_summary_v3.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print("\nPatched v3 with full 54-tissue GTEx v8 successfully!")


if __name__ == "__main__":
    main()
