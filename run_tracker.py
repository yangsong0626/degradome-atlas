#!/usr/bin/env python3
"""
TPD Target Miner — Automated Periodic Tracker & Web Data Builder
Usage:
  python3 run_tracker.py                  # Full live API refresh + snapshot diff + rebuild web/data.js
  python3 run_tracker.py --build-web-only # Rebuild web/data.js & initial snapshot from existing v3 CSVs (fast, offline)
"""

import os
import sys
import json
import shutil
import argparse
import subprocess
from datetime import datetime, timezone
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "output")
HIST_DIR = os.path.join(OUT_DIR, "history")
WEB_DIR = os.path.join(BASE_DIR, "web")
os.makedirs(HIST_DIR, exist_ok=True)
os.makedirs(WEB_DIR, exist_ok=True)

SCORING_VERSION = "v4-coexpression-window"

V3_CSV = os.path.join(OUT_DIR, "tpd_targets_v3_all.csv")
E3_CSV = os.path.join(OUT_DIR, "e3_gtex_matrix.csv")


def run_live_pipeline():
    print("[Tracker] Step 1/3: Running Open Targets + UniProt + ClinicalTrials.gov v2 pipeline...")
    subprocess.run([sys.executable, os.path.join(BASE_DIR, "mine_tpd_targets.py")], check=True)
    print("[Tracker] Step 2/3: Running DepMap CRISPR + LOF constraint v3 enrichment...")
    subprocess.run([sys.executable, os.path.join(BASE_DIR, "enrich_v3_depmap_e3.py")], check=True)
    print("[Tracker] Step 3/3: Patching complete 54-tissue GTEx v8 E3 expression matrix...")
    subprocess.run([sys.executable, os.path.join(BASE_DIR, "patch_gtex_e3_v3.py")], check=True)


def compute_snapshot_diff(current_df: pd.DataFrame, reset_baseline: bool = False) -> dict:
    """Compare the current table against the latest snapshot to detect competitive alerts.

    `reset_baseline` archives a snapshot without emitting alerts. Use it after a
    scoring change: every DPS_v3 shift would otherwise be reported as a
    competitive event, which buries the handful of real ones. A diff is only
    meaningful between two runs of the same scoring version.
    """
    snaps = sorted([f for f in os.listdir(HIST_DIR) if f.startswith("snapshot_") and f.endswith(".csv")])
    now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    today_tag = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M")

    alerts = []
    prev_snap_name = None

    if snaps and not reset_baseline:
        prev_snap_name = snaps[-1]
        prev_df = pd.read_csv(os.path.join(HIST_DIR, prev_snap_name))
        prev_map = {(r["ta_key"], r["symbol"]): r for _, r in prev_df.iterrows()}

        for _, r in current_df.iterrows():
            key = (r["ta_key"], r["symbol"])
            if key not in prev_map:
                alerts.append({
                    "severity": "info",
                    "type": "NEW_TARGET",
                    "ta": r["ta_label"],
                    "symbol": r["symbol"],
                    "detail": f"新进入榜单（DPS_v3={r['DPS_v3']:.3f}，{r['competitive_tier']}）",
                })
                continue
            pr = prev_map[key]
            # 1. Urgent competitive alert: new clinical degrader trial appeared!
            if int(r["ct_degrader_total"]) > int(pr["ct_degrader_total"]):
                alerts.append({
                    "severity": "high",
                    "type": "NEW_DEGRADER_TRIAL",
                    "ta": r["ta_label"],
                    "symbol": r["symbol"],
                    "detail": f"新增降解剂临床试验：{int(pr['ct_degrader_total'])} → {int(r['ct_degrader_total'])}（蓝海窗口收窄）",
                })
            # 2. Opportunity alert: new failed/terminated inhibitor trial
            if int(r["ct_inhibitor_failed"]) > int(pr["ct_inhibitor_failed"]):
                alerts.append({
                    "severity": "medium",
                    "type": "NEW_INHIBITOR_FAILURE",
                    "ta": r["ta_label"],
                    "symbol": r["symbol"],
                    "detail": f"抑制剂新增终止/暂停临床：{int(pr['ct_inhibitor_failed'])} → {int(r['ct_inhibitor_failed'])}（潜在可救赎机会增强）",
                })
            # 3. Significant DPS_v3 mover
            delta = float(r["DPS_v3"]) - float(pr["DPS_v3"])
            if abs(delta) >= 0.03:
                alerts.append({
                    "severity": "info",
                    "type": "SCORE_SHIFT",
                    "ta": r["ta_label"],
                    "symbol": r["symbol"],
                    "detail": f"DPS_v3 显著变动：{float(pr['DPS_v3']):.3f} → {float(r['DPS_v3']):.3f} ({delta:+.3f})",
                })

    # Archive new snapshot if none exists or if different from latest
    new_snap_path = os.path.join(HIST_DIR, f"snapshot_{today_tag}.csv")
    if not snaps or prev_snap_name != os.path.basename(new_snap_path):
        shutil.copy2(V3_CSV, new_snap_path)
        snaps.append(os.path.basename(new_snap_path))

    diff_obj = {
        "last_updated": now_str,
        "previous_snapshot": prev_snap_name,
        "current_snapshot": os.path.basename(new_snap_path),
        "total_snapshots": len(snaps),
        "snapshot_list": snaps[-10:],
        "alert_count": len(alerts),
        "alerts": alerts,
        "baseline_reset": reset_baseline,
        "scoring_version": SCORING_VERSION,
    }
    with open(os.path.join(OUT_DIR, "tracker_diff.json"), "w", encoding="utf-8") as f:
        json.dump(diff_obj, f, ensure_ascii=False, indent=2)
    return diff_obj


def build_web_data_bundle(diff_obj: dict):
    """Package v3 targets, GTEx 54-tissue E3 matrix, and tracker metadata into web/data.js."""
    df = pd.read_csv(V3_CSV).fillna("")
    e3_df = pd.read_csv(E3_CSV).fillna(0.0)

    targets = df.to_dict(orient="records")
    e3_tissues = e3_df["GTEx_v8_Tissue"].tolist()
    e3_genes = [c for c in e3_df.columns if c != "GTEx_v8_Tissue"]
    e3_matrix = {}
    for _, row in e3_df.iterrows():
        t_name = row["GTEx_v8_Tissue"]
        e3_matrix[t_name] = {g: float(row[g]) for g in e3_genes}

    bundle = {
        "meta": diff_obj,
        "targets": targets,
        "e3_genes": e3_genes,
        "e3_tissues": e3_tissues,
        "e3_matrix": e3_matrix,
    }

    js_path = os.path.join(WEB_DIR, "data.js")
    with open(js_path, "w", encoding="utf-8") as f:
        f.write("// Auto-generated by run_tracker.py — do not edit manually\n")
        f.write("window.TPD_DATA = ")
        json.dump(bundle, f, ensure_ascii=False)
        f.write(";\n")
    print(f"[Tracker] Rebuilt {js_path} ({len(targets)} targets, {len(e3_tissues)} GTEx tissues, {len(e3_genes)} E3/receptors).")


def main():
    parser = argparse.ArgumentParser(description="TPD Target Miner Automated Periodic Tracker")
    parser.add_argument("--build-web-only", action="store_true", help="Skip live API pull; rebuild snapshot & web/data.js from current v3 CSVs")
    parser.add_argument(
        "--reset-baseline",
        action="store_true",
        help="Archive a snapshot without emitting alerts. Run this once after a scoring change.",
    )
    args = parser.parse_args()

    if not args.build_web_only:
        run_live_pipeline()

    if not os.path.exists(V3_CSV) or not os.path.exists(E3_CSV):
        raise FileNotFoundError("v3 CSV outputs not found. Run without --build-web-only first.")

    df = pd.read_csv(V3_CSV)
    diff_obj = compute_snapshot_diff(df, reset_baseline=args.reset_baseline)
    build_web_data_bundle(diff_obj)
    print(f"[Tracker] Completed! Alerts detected: {diff_obj['alert_count']} | Snapshot: {diff_obj['current_snapshot']}")


if __name__ == "__main__":
    main()
