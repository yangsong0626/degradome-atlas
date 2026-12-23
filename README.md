# DegradomeAtlas — *To Degrade or to Inhibit?*

> **A multi-therapeutic-area, public-data-driven discovery atlas & automated tracking framework for identifying protein targets where Targeted Protein Degradation (TPD) outperforms conventional small-molecule inhibition.**

---

## Why *DegradomeAtlas*?

With the clinical validation of heterobifunctional degraders (PROTACs, molecular glues, and extracellular LYTACs/MoDE-As), biopharma R&D is shifting from *"can we degrade it?"* to **"when does degradation genuinely beat inhibition—and where is the blue-ocean whitespace?"**

**DegradomeAtlas** integrates live public biomedical APIs into an interpretable **Degradation Priority Score (`DPS_v3`)** across **5 therapeutic tracks**:
1. **Oncology** (`MONDO_0004992`) — pseudokinase/scaffolding drivers, synthetic lethality, KRAS bypass resistance
2. **Autoimmune & Inflammation (I&I)** (`MONDO_0007179`) — immune signalosomes, JH2/Myddosome scaffolds, extracellular cytokines
3. **CNS & Neurodegeneration** (`MONDO_0005559`) — neuroinflammation & toxic-aggregate/multi-domain targets
4. **Cardiovascular** (`MONDO_0004995`) — vascular/fibrotic & secreted cardiometabolic targets
5. **MASH & Liver Fibrosis** (`MONDO_0007027`) — organ-restricted hepatic degradation (`ASGR1` / `DCAF11`)

---

## Core Data Architecture & Scoring (`DPS_v3`)

| Dimension | Live Public Data Sources | Key Signals Captured |
| :--- | :--- | :--- |
| **`S_DoI_v3`** (Degradation-over-Inhibition) | Open Targets v4, UniProt REST, DepMap CRISPR (1,250+ cell lines), ClinicalTrials.gov v2 | InterPro multi-domain scaffolding complexity, non-catalytic/pseudokinase/TF status, DepMap selective dependency, inhibitor clinical termination rate |
| **`S_Deg`** (Technical Degradability) | Open Targets PROTACtability (*The PROTACtable Genome*), UniProt | Ubiquitination evidence, small-molecule binder/pocket availability, subcellular modality routing (`UPS` vs `eTPD`) |
| **`S_TW_v3`** (E3 Therapeutic Window) | GTEx Portal API v2 (54 human tissues), DepMap Pan-Essentiality | Optimal pairing among **12 ligandable E3 ligases + `ASGR1`** maximizing $\log_2\text{FC}(\text{Disease Organ} / \text{Toxicity Organ})$, Pan-Essential safety penalty |
| **`S_Clin`** (Genetics & Whitespace) | Open Targets Genetics, ClinicalTrials.gov v2 (intervention-filtered) | Human genetic causality, rescuable failed-inhibitor targets, zero-clinical-degrader blue-ocean whitespace |

**Built-in Biological Guardrails**: Automatically excludes canonical tumor suppressors (TSGs), Mendelian recessive loss-of-function (LOF) genes, HLA/IG artifacts, and agonist-only targets (e.g., `GLP1R`, `PPARG`).

---

## Repository Structure

```text
degradome-atlas/
├── mine_tpd_targets.py        # Live Open Targets v4 + UniProt + ClinicalTrials.gov v2 pipeline
├── enrich_v3_depmap_e3.py     # DepMap CRISPR selectivity + gnomAD LOF constraint enrichment
├── patch_gtex_e3_v3.py        # Full 54-tissue GTEx v8 E3/ASGR1 expression matrix & optimal pairing
├── run_tracker.py             # Automated periodic refresh, snapshot diffing & competitive alert engine
├── web/                       # Zero-dependency interactive dashboard (open index.html directly)
│   ├── index.html             # Target Explorer, 54-tissue E3 Heatmap & Organ-Pair Calculator, Dossiers, Alerts
│   ├── app.js
│   ├── styles.css
│   └── data.js                # Auto-generated live bundle
├── docs/                      # Scientific methodology blueprint, TA atlas & Top 5 Target Dossiers
└── output/                    # Generated Excel/CSV tables, GTEx E3 matrix & historical snapshots
```

---

## Quick Start

### 1. Open the Interactive Dashboard
No build step or backend required — open [`web/index.html`](web/index.html) directly in any modern browser, or serve locally:
```bash
python3 -m http.server 8791 --directory web
# Open http://127.0.0.1:8791/
```

### 2. Run Automated Live Refresh & Competitive Tracking
```bash
pip install -r requirements.txt

# Full live API refresh + snapshot archive + competitive diff alerts + web bundle rebuild
python3 run_tracker.py

# Or rebuild web/data.js offline from existing output CSVs
python3 run_tracker.py --build-web-only
```

### 3. Schedule Weekly Automated Tracking (Cron)
```bash
# Every Monday at 08:00
0 8 * * 1 /usr/bin/env python3 /path/to/degradome-atlas/run_tracker.py >> /path/to/degradome-atlas/output/tracker.log 2>&1
```

---

## Highlighted Blue-Ocean Target Dossiers (`docs/target_dossiers_top5.md`)

- **P0 — `TGFBR1 (ALK5)` (MASH / Fibrosis)**: Rescuing systemic cardiac valve toxicity via hepatic `ASGR1` eTPD (`Liver 408.8` vs `Heart 0.2 TPM`, $\log_2\text{FC} = +8.31$).
- **P0 — `ERBB3 (HER3)` (Oncology)**: Pseudokinase pure-scaffolding hub driving EGFR/HER2 TKI resistance (`DepMap 100 selective lines, min -2.88`).
- **P1 — `TYK2 / IRAK1` (Autoimmune & I&I)**: Top human genetics (`0.98`) + `DCAF15` blood/immune enrichment (`+1.59 log2FC`) to clear both catalytic & scaffolding signaling.
- **P1 — `SOS1` (Pan-KRAS Oncology)**: Multi-domain GEF scaffold (`DepMap 195 selective lines, min -2.16`) with mature nanomolar warheads ready for PROTAC conversion.
- **P2 — `CSF1R` (CNS Neuroinflammation)**: Leveraging `CRBN` brain-over-liver gradient (`20.3` vs `9.8 TPM`) for pulsed microglial reset while mitigating pexidartinib hepatotoxicity.

---

## License

MIT License. Public data retrieved from [Open Targets Platform](https://platform.opentargets.org/), [GTEx Portal](https://gtexportal.org/), [UniProt](https://www.uniprot.org/), and [ClinicalTrials.gov](https://clinicaltrials.gov/).
