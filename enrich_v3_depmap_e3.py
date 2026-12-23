#!/usr/bin/env python3
"""
TPD Target Miner v3 Enricher:
Integrates real Open Targets v4 GraphQL multi-omics into v2 master table:
  1. GTEx Baseline Expression Matrix for 12 Ligandable E3 Ligases + ASGR1 (liver eTPD receptor)
  2. DepMap CRISPR Essentiality & Lineage Selectivity (1,200+ cell lines)
  3. Target GTEx normal organ expression profile & gnomAD LOF constraint
  4. Automated Disease-vs-Toxicity-Organ Optimal E3 Ligase Pairing & DPS_v3 scoring

Outputs:
  - output/tpd_targets_v3_by_ta.xlsx (Summary, All_Targets_v3, 5 TA sheets, E3_GTEx_Matrix)
  - output/tpd_targets_v3_all.csv
  - output/e3_gtex_matrix.csv
  - output/mining_summary_v3.md
"""

import os
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "output")
V2_CSV = os.path.join(OUT_DIR, "tpd_targets_all.csv")

# 12 Ligandable E3 Ligases + ASGR1 (for hepatic eTPD/MoDE-A)
LIGANDABLE_E3S = {
    "CRBN": "ENSG00000113851",
    "VHL": "ENSG00000134086",
    "DCAF16": "ENSG00000163257",
    "DCAF11": "ENSG00000035681",
    "DCAF15": "ENSG00000132017",
    "KLHDC2": "ENSG00000165516",
    "KEAP1": "ENSG00000079999",
    "FBXO22": "ENSG00000167196",
    "RNF114": "ENSG00000124226",
    "BIRC2": "ENSG00000110330",
    "XIAP": "ENSG00000101966",
    "MDM2": "ENSG00000135679",
    "ASGR1": "ENSG00000141505",  # Liver-specific lysosome receptor (eTPD)
}

# Known LOF enzyme deficiency edge cases to exclude
EXTRA_LOF_EXCLUDE = {"GAA"}

# Disease-relevant GTEx tissue keywords vs Toxicity-sparing organ keywords per TA
TA_ORGAN_MAP = {
    "Oncology": {
        "disease_kw": ["lung", "breast", "colon", "pancreas", "prostate", "ovary", "stomach", "liver"],
        "tox_kw": ["whole blood", "heart"],
        "tox_label": "Whole Blood / Heart",
    },
    "Autoimmune_Inflammation": {
        "disease_kw": ["spleen", "whole blood", "ebv-transformed lymphocytes", "small intestine", "colon"],
        "tox_kw": ["heart", "liver", "brain - cortex"],
        "tox_label": "Heart / Liver / Brain",
    },
    "CNS_Neurodegeneration": {
        "disease_kw": ["brain - cortex", "brain - frontal cortex", "brain - substantia nigra", "brain - hippocampus"],
        "tox_kw": ["whole blood", "liver", "heart"],
        "tox_label": "Whole Blood / Liver / Heart",
    },
    "Cardiovascular": {
        "disease_kw": ["artery - aorta", "artery - coronary", "liver", "heart - left ventricle"],
        "tox_kw": ["whole blood", "brain - cortex", "kidney"],
        "tox_label": "Whole Blood / Brain / Kidney",
    },
    "MASH_Metabolic": {
        "disease_kw": ["liver"],
        "tox_kw": ["heart - left ventricle", "heart - atrial appendage", "whole blood"],
        "tox_label": "Heart / Whole Blood",
    },
}


def fetch_gtex_tpm(ensembl_id: str) -> dict:
    """Fetch GTEx median TPM across tissues for a gene from Open Targets v4."""
    q = """
    query($id: String!) {
      target(ensemblId: $id) {
        approvedSymbol
        baselineExpression {
          rows {
            datasourceId
            tissueBiosampleFromSource
            median
          }
        }
      }
    }
    """
    for attempt in range(3):
        try:
            r = requests.post(OT_URL, json={"query": q, "variables": {"id": ensembl_id}}, timeout=25)
            if r.status_code != 200:
                time.sleep(1.0)
                continue
            t = r.json().get("data", {}).get("target") or {}
            rows = (t.get("baselineExpression") or {}).get("rows") or []
            gtex = {}
            for row in rows:
                if row.get("datasourceId") == "gtex" and row.get("tissueBiosampleFromSource") and row.get("median") is not None:
                    gtex[row["tissueBiosampleFromSource"]] = float(row["median"])
            return gtex
        except Exception:
            time.sleep(1.0)
    return {}


def fetch_target_v3_omics(ensembl_id: str) -> dict:
    """Fetch DepMap CRISPR essentiality, gnomAD LOF constraint, and GTEx top tissues for a candidate target."""
    q = """
    query($id: String!) {
      target(ensemblId: $id) {
        approvedSymbol
        geneticConstraint { constraintType oe }
        depMapEssentiality {
          tissueName
          screens { geneEffect }
        }
        baselineExpression {
          rows {
            datasourceId
            tissueBiosampleFromSource
            median
          }
        }
      }
    }
    """
    out = {
        "depmap_n_screens": 0,
        "depmap_n_dep": 0,
        "depmap_pct_dep": 0.0,
        "depmap_min_effect": 0.0,
        "depmap_top_lineage": "",
        "depmap_selectivity_class": "Not_Screened",
        "lof_oe": None,
        "gtex_top3_tissues": "",
        "gtex_liver_tpm": 0.0,
        "gtex_brain_tpm": 0.0,
        "gtex_heart_tpm": 0.0,
        "gtex_blood_tpm": 0.0,
    }
    for attempt in range(3):
        try:
            r = requests.post(OT_URL, json={"query": q, "variables": {"id": ensembl_id}}, timeout=30)
            if r.status_code != 200:
                time.sleep(1.0)
                continue
            t = r.json().get("data", {}).get("target") or {}

            # 1. gnomAD LOF o/e
            for c in (t.get("geneticConstraint") or []):
                if c.get("constraintType") == "lof" and c.get("oe") is not None:
                    out["lof_oe"] = round(float(c["oe"]), 3)

            # 2. DepMap CRISPR
            dm = t.get("depMapEssentiality") or []
            all_eff = []
            lineage_means = []
            for lin in dm:
                effs = [s["geneEffect"] for s in (lin.get("screens") or []) if s.get("geneEffect") is not None]
                if effs:
                    all_eff.extend(effs)
                    if len(effs) >= 5:
                        lineage_means.append((lin.get("tissueName", ""), sum(effs) / len(effs)))
            if all_eff:
                n = len(all_eff)
                n_dep = sum(1 for e in all_eff if e < -0.5)
                pct = n_dep / n
                out["depmap_n_screens"] = n
                out["depmap_n_dep"] = n_dep
                out["depmap_pct_dep"] = round(pct, 4)
                out["depmap_min_effect"] = round(min(all_eff), 3)
                if lineage_means:
                    lineage_means.sort(key=lambda x: x[1])
                    out["depmap_top_lineage"] = f"{lineage_means[0][0]} ({lineage_means[0][1]:.2f})"
                if pct >= 0.75:
                    out["depmap_selectivity_class"] = "Pan-Essential (High Tox Risk)"
                elif pct >= 0.03:
                    out["depmap_selectivity_class"] = "Selective Dependency (Ideal)"
                elif min(all_eff) < -0.6:
                    out["depmap_selectivity_class"] = "Niche/Context Dependency"
                else:
                    out["depmap_selectivity_class"] = "Non-Essential in 2D Prolif"

            # 3. GTEx top tissues
            rows = (t.get("baselineExpression") or {}).get("rows") or []
            gtex = {}
            for row in rows:
                if row.get("datasourceId") == "gtex" and row.get("tissueBiosampleFromSource") and row.get("median") is not None:
                    gtex[row["tissueBiosampleFromSource"]] = float(row["median"])
            if gtex:
                top3 = sorted(gtex.items(), key=lambda x: x[1], reverse=True)[:3]
                out["gtex_top3_tissues"] = "; ".join([f"{k} ({v:.1f})" for k, v in top3])
                out["gtex_liver_tpm"] = round(max([v for k, v in gtex.items() if "liver" in k.lower()] or [0.0]), 1)
                out["gtex_brain_tpm"] = round(max([v for k, v in gtex.items() if "brain" in k.lower()] or [0.0]), 1)
                out["gtex_heart_tpm"] = round(max([v for k, v in gtex.items() if "heart" in k.lower()] or [0.0]), 1)
                out["gtex_blood_tpm"] = round(max([v for k, v in gtex.items() if "whole blood" in k.lower()] or [0.0]), 1)
            return out
        except Exception:
            time.sleep(1.0)
    return out


def avg_tpm_for_keywords(gtex_dict: dict, keywords: list) -> float:
    vals = []
    for k, v in gtex_dict.items():
        kl = k.lower()
        if any(kw in kl for kw in keywords):
            vals.append(v)
    return sum(vals) / len(vals) if vals else 0.0


def recommend_best_e3(ta_key: str, modality: str, e3_gtex: dict):
    """Select the optimal ligandable E3 ligase (or ASGPR for liver eTPD) maximizing disease/tox tissue TPM ratio."""
    if modality.startswith("eTPD"):
        if ta_key in {"MASH_Metabolic", "Cardiovascular"}:
            asgr1_liver = avg_tpm_for_keywords(e3_gtex.get("ASGR1", {}), ["liver"])
            asgr1_heart = avg_tpm_for_keywords(e3_gtex.get("ASGR1", {}), ["heart"])
            l2fc = math.log2((asgr1_liver + 1.0) / (asgr1_heart + 1.0))
            return "ASGR1 (Liver LYTAC/MoDE-A)", round(l2fc, 2), f"Liver TPM={asgr1_liver:.1f} vs Heart={asgr1_heart:.1f}"
        return "CI-M6PR / Tissue-AbTAC", 1.5, "Extracellular/Membrane lysosomal routing"

    cfg = TA_ORGAN_MAP[ta_key]
    best_e3 = "VHL"
    best_l2fc = -99.0
    best_detail = ""
    for e3_sym, gtex_dict in e3_gtex.items():
        if e3_sym == "ASGR1":
            continue
        dis_tpm = avg_tpm_for_keywords(gtex_dict, cfg["disease_kw"])
        tox_tpm = avg_tpm_for_keywords(gtex_dict, cfg["tox_kw"])
        if dis_tpm < 5.0:
            continue
        l2fc = math.log2((dis_tpm + 1.0) / (tox_tpm + 1.0))
        if l2fc > best_l2fc:
            best_l2fc = l2fc
            best_e3 = e3_sym
            best_detail = f"Disease TPM={dis_tpm:.1f} vs {cfg['tox_label']} TPM={tox_tpm:.1f}"
    return best_e3, round(best_l2fc, 2), best_detail


def main():
    print("1. Fetching GTEx baseline expression for 12 ligandable E3 ligases + ASGR1...")
    e3_gtex = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_gtex_tpm, ensg): sym for sym, ensg in LIGANDABLE_E3S.items()}
        for f in as_completed(futs):
            sym = futs[f]
            e3_gtex[sym] = f.result()
            print(f"   {sym}: {len(e3_gtex[sym])} GTEx tissues")

    e3_df = pd.DataFrame(e3_gtex).fillna(0.0).round(2)
    e3_df.index.name = "GTEx_Tissue"
    e3_csv = os.path.join(OUT_DIR, "e3_gtex_matrix.csv")
    e3_df.to_csv(e3_csv, encoding="utf-8-sig")

    print("\n2. Loading v2 targets and enriching with DepMap CRISPR + GTEx + LOF constraint...")
    df = pd.read_csv(V2_CSV)
    df = df[~df["symbol"].isin(EXTRA_LOF_EXCLUDE)].copy()

    unique_ensgs = df["ensembl_id"].dropna().unique().tolist()
    print(f"   Querying Open Targets v3 omics for {len(unique_ensgs)} unique targets...")
    omics_map = {}
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(fetch_target_v3_omics, eid): eid for eid in unique_ensgs}
        for f in as_completed(futs):
            eid = futs[f]
            omics_map[eid] = f.result()

    omics_df = pd.DataFrame.from_dict(omics_map, orient="index")
    omics_df.index.name = "ensembl_id"
    df = df.merge(omics_df, on="ensembl_id", how="left")

    # 3. Assign Optimal E3 Ligase Pairing & Recalculate S_TW_v3 and DPS_v3
    best_e3s, e3_l2fcs, e3_details = [], [], []
    for _, r in df.iterrows():
        e3, l2fc, det = recommend_best_e3(r["ta_key"], r["recommended_modality"], e3_gtex)
        best_e3s.append(e3)
        e3_l2fcs.append(l2fc)
        e3_details.append(det)

    df["recommended_E3_or_receptor"] = best_e3s
    df["e3_window_log2fc"] = e3_l2fcs
    df["e3_pairing_rationale"] = e3_details

    # Update S_TW_v3 using real E3 window + DepMap Pan-Essential safety penalty
    def calc_stw_v3(r):
        base = r["S_TW"]
        # Sigmoid transform of E3 log2FC window
        e3_bonus = 1.0 / (1.0 + math.exp(-0.7 * (r["e3_window_log2fc"] - 0.5)))
        pan_ess_penalty = 0.25 if r["depmap_selectivity_class"] == "Pan-Essential (High Tox Risk)" else 0.0
        return round(max(0.15, min(1.0, 0.55 * base + 0.45 * e3_bonus - pan_ess_penalty)), 4)

    # Update S_DoI_v3 in Oncology to boost Goldilocks Selective Dependency in DepMap
    def calc_sdoi_v3(r):
        s = r["S_DoI"]
        if r["ta_key"] == "Oncology":
            if r["depmap_selectivity_class"] == "Selective Dependency (Ideal)":
                s = min(1.0, s + 0.06)
            elif r["depmap_selectivity_class"] == "Pan-Essential (High Tox Risk)":
                s = max(0.0, s - 0.12)
        return round(s, 4)

    df["S_DoI_v3"] = df.apply(calc_sdoi_v3, axis=1)
    df["S_TW_v3"] = df.apply(calc_stw_v3, axis=1)

    ta_weights = {
        "Oncology": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
        "Autoimmune_Inflammation": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
        "CNS_Neurodegeneration": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
        "Cardiovascular": {"doi": 0.25, "deg": 0.25, "tw": 0.20, "clin": 0.30},
        "MASH_Metabolic": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
    }

    def calc_dps_v3(r):
        w = ta_weights[r["ta_key"]]
        return round(w["doi"] * r["S_DoI_v3"] + w["deg"] * r["S_Deg"] + w["tw"] * r["S_TW_v3"] + w["clin"] * r["S_Clin"], 4)

    df["DPS_v3"] = df.apply(calc_dps_v3, axis=1)

    # Re-rank within each TA
    re_ranked = []
    ta_dfs = {}
    for ta_key, grp in df.groupby("ta_key", sort=False):
        g = grp.sort_values(by=["DPS_v3", "ot_overall_score"], ascending=[False, False]).reset_index(drop=True)
        g["rank_in_ta"] = g.index + 1
        ta_dfs[ta_key] = g
        re_ranked.append(g)

    master_v3 = pd.concat(re_ranked, ignore_index=True)

    # Export CSV & Excel
    v3_csv = os.path.join(OUT_DIR, "tpd_targets_v3_all.csv")
    master_v3.to_csv(v3_csv, index=False, encoding="utf-8-sig")

    v3_xlsx = os.path.join(OUT_DIR, "tpd_targets_v3_by_ta.xlsx")
    with pd.ExcelWriter(v3_xlsx, engine="openpyxl") as writer:
        top_ws = [g[g["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(10) for g in ta_dfs.values()]
        pd.concat(top_ws, ignore_index=True).to_excel(writer, sheet_name="Top_Whitespace_v3", index=False)
        master_v3.to_excel(writer, sheet_name="All_Targets_v3", index=False)
        for ta_key, g in ta_dfs.items():
            g.to_excel(writer, sheet_name=ta_key[:31], index=False)
        e3_df.reset_index().to_excel(writer, sheet_name="E3_GTEx_Matrix", index=False)

    # Generate v3 summary markdown
    md = [
        "# 分治疗领域可降解靶点真实数据挖掘榜单（v3：融合 DepMap CRISPR + GTEx 组织特异 E3 配对）\n",
        "新增真实多组学维度：**DepMap 1,250+ 细胞系 CRISPR 依赖选择性**、**12 个可配体化 E3 连接酶 + ASGR1 的 GTEx 54 组织表达矩阵**、以及自动匹配的**最优减毒 E3 配对（$\log_2 \text{FC}$ 治疗窗）**。\n",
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

    md_path = os.path.join(OUT_DIR, "mining_summary_v3.md")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print(f"\nDone! Saved v3 outputs:\n  - {v3_csv}\n  - {v3_xlsx}\n  - {e3_csv}\n  - {md_path}")


if __name__ == "__main__":
    main()
