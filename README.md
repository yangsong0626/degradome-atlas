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
| **`S_TW_v3`** (Degradation Therapeutic Window) | GTEx Portal API v2 (54 human tissues, target **and** ligase), DepMap Pan-Essentiality | Optimal pairing among **12 ligandable E3 ligases + 4 uptake receptors** maximizing the **target x ligase co-expression** window (below), Pan-Essential safety penalty, explicit *no viable pairing* verdict |
| **`S_Clin`** (Genetics & Whitespace) | Open Targets Genetics, ClinicalTrials.gov v2 (intervention-filtered) | Human genetic causality, rescuable failed-inhibitor targets, zero-clinical-degrader blue-ocean whitespace |

### The therapeutic window is computed on target x ligase co-expression

A degrader only acts where the target and its E3 ligase (or uptake receptor) are
in the same cell: no ternary complex forms where either partner is missing. The
window is therefore the log2 ratio of a per-tissue limiting-reagent capacity

```
capacity(tissue) = min( target_TPM(tissue), ligase_TPM(tissue) )
window = log2( mean(capacity over disease organs) / mean(capacity over dose-limiting organs) )
```

Two consequences worth stating plainly:

- **An E3's own tissue gradient does not transfer to the target.** `ASGR1` is
  2,000-fold liver-over-heart (408.8 vs 0.29 TPM), but a target expressed at
  5 TPM in liver caps the achievable degradation at 5 TPM. The window describes
  the *pair*, never the receptor alone.
- **A target that is not expressed in the disease organ gets no window at all.**
  27 of 138 rows carry `No viable pairing`, with the reason distinguishing
  "the target itself is absent from the disease organ" from "no ligase
  co-expresses with it". That is a limit of GTEx bulk normal tissue, not a
  verdict on degradability -- haematological (`FLT3`), retinal (`PDE6A-H`) and
  tumour-restricted (`TERT`) targets are invisible to this matrix.

Hepatocyte receptors (`ASGR1`, `ASGR2`) are eligible only where the hepatocyte
is the degradation site: a liver indication, **or** a secreted protein
synthesised in the liver (`PCSK9`, `ANGPTL3`, `APOC3` act in plasma and are made
by hepatocytes, so their source organ is scored as the organ to reach, not as a
liability).

**Built-in Biological Guardrails** (`degradome_atlas/guardrails.py`): every excluded
gene is listed with the human phenotype that degrading it would reproduce, so an
entry can be argued with individually. Covers canonical tumour suppressors,
Mendelian LOF genes, **LOF channelopathies** (`KCNH2`/hERG, `KCNJ2`, `ATP1A2/3`,
`KCNQ1/2/4`, `SCN5A`, `CACNA1A`, `KCND3`, `SLC6A3`) and gene-family annotation
artefacts, matched by anchored pattern so that `ORAI1`, `ORMDL3`, `TRAF6`,
`TRAP1` and `RPS6KB1` are not deleted along with the olfactory receptors and
ribosomal proteins. gnomAD LOF constraint *flags* a target rather than vetoing
it: strong constraint means the direction of effect is load-bearing, and carries
a bounded `S_DoI` penalty unless gain-of-function biology is independently
validated.

---

## Repository Structure

```text
degradome-atlas/
├── degradome_atlas/           # Shared, unit-tested core (no network in scoring)
│   ├── tissues.py             # The 54 GTEx v8 tissue ids + per-area organ maps
│   ├── gtex.py                # GTEx Portal API v2 client; exact symbol match only
│   ├── scoring.py             # Pure window / S_TW_v3 / DPS_v3 functions
│   ├── guardrails.py          # LOF exclusions, each with its phenotype
│   └── http_client.py         # Retry + on-disk cache + run provenance
├── mine_tpd_targets.py        # Step 1: Open Targets v4 + UniProt + ClinicalTrials.gov v2
├── enrich_v3_depmap_e3.py     # Step 2: DepMap CRISPR, gnomAD constraint, target GTEx matrix
├── patch_gtex_e3_v3.py        # Step 3: E3 matrix, co-expression window, DPS_v3, re-ranking
├── run_tracker.py             # Periodic refresh, snapshot diffing, competitive alerts
├── audit_outputs.py           # Re-derives the shipped numbers; asserts the contract
├── tests/                     # pytest, network-free, runs under DEGRADOME_OFFLINE=1
├── web/                       # Zero-dependency dashboard (open index.html directly)
├── docs/
│   ├── audit_v3_to_v4.md      # Seven defects found in v3, with repro commands
│   ├── degradable_target_mining_blueprint.md
│   └── target_dossiers_top5.md
└── output/
    ├── tpd_targets_v3_all.csv     # Master table, re-ranked
    ├── target_gtex_matrix.csv     # 124 targets x 54 tissues
    ├── e3_gtex_matrix.csv         # 16 ligases/receptors x 54 tissues
    ├── provenance_*.json          # Endpoints, dataset versions, fetch timestamps
    └── history/                   # Snapshots for competitive diffing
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

### 3. Verify Before You Trust a Number
```bash
pip install -r requirements-dev.txt

# Unit tests: scoring, guardrails, GTEx parsing. No network.
DEGRADOME_OFFLINE=1 pytest -q

# Audit the committed tables themselves: re-derives DPS_v3 from its components,
# asserts that the window is target-specific, that no LOF-disease gene is
# ranked, and that hepatocyte receptors are only used on-organ.
python3 audit_outputs.py
```

Both run in CI on every push and pull request. `DEGRADOME_OFFLINE=1` turns a
cache miss into an error rather than a request, so a test can never quietly
depend on a live API.

### 4. Schedule Weekly Automated Tracking (Cron)
```bash
# Every Monday at 08:00
0 8 * * 1 /usr/bin/env python3 /path/to/degradome-atlas/run_tracker.py >> /path/to/degradome-atlas/output/tracker.log 2>&1
```

---

## Highlighted Target Dossiers (`docs/target_dossiers_top5.md`)

Numbers below are the v4 re-run. Two v3 dossier claims did not survive the
audit and are marked; see [`docs/audit_v3_to_v4.md`](docs/audit_v3_to_v4.md).

- **P0 — `SOS1` (Pan-KRAS Oncology)** — rank #1, `DPS_v3` 0.954. Multi-domain GEF
  scaffold, DepMap 195 selective lines (min −2.16), mature nanomolar warheads
  ready for PROTAC conversion. Best pairing `DCAF16` (+1.99), runner-up `CRBN`
  (+1.74).
- **P0 — `ERBB3 (HER3)` (Oncology)** — rank #4, `DPS_v3` 0.906. Pseudokinase pure
  scaffold driving EGFR/HER2 TKI resistance; DepMap 100 selective lines
  (min −2.88). Routed extracellularly via `IGF2R` (+1.64).
- **P1 — `TYK2` (Autoimmune & I&I)** — rank #3, `DPS_v3` 0.875. Open Targets
  genetics 0.98. `DCAF15` pairing (+1.69): joint capacity 40.2 TPM across
  spleen/blood/lymphocyte/gut versus 11.8 TPM in heart/liver/brain.
- **P1 — `PCSK9` (Cardiovascular)** — rank #4, `DPS_v3` 0.858. Secreted, acts in
  plasma, synthesised in hepatocytes, so the liver is scored as the organ to
  reach rather than as a liability; `DCAF11` (+2.40).
- **⚠ `TGFBR1 (ALK5)` (MASH / Cardiovascular)** — still rank #1 in both areas
  (0.870 / 0.949), but **the v3 rationale is withdrawn**. The v3 dossier argued
  that ASGR1's 2,000-fold liver-over-heart gradient routes around galunisertib's
  valve toxicity. That gradient belongs to the receptor, not the pair: TGFBR1 is
  4.93 TPM in liver and 3.15 TPM in heart, so the measured ASGR1 window is
  **+0.74, not +8.31**. The hypothesis may still hold, but it needs protein-level
  selectivity data in hepatocyte/stellate versus valve interstitial cells.
- **⚠ `CSF1R` (CNS Neuroinflammation)** — rank #3, `DPS_v3` 0.818. The v3 dossier
  cited a `CRBN` brain-over-liver gradient (20.3 vs 9.8 TPM), but the v3 pipeline
  had already routed CSF1R extracellularly and never used CRBN. Recomputed on
  real expression, CSF1R's best receptor window is **−1.40**: CI-M6PR routing
  favours the periphery over the brain for this target. Needs re-argument or
  withdrawal.

---

## Known Limitations

- **GTEx bulk normal tissue is the substrate for the window.** It has no bone
  marrow, no retina, and no tumour tissue, so haematological, ophthalmic and
  neoantigen-like targets cannot be scored. They are reported as
  `No viable pairing` with the reason stated, not silently dropped.
- **Median TPM is mRNA, not protein, and not cell-type resolved.** A
  macrophage-restricted ligase such as `MRC1` looks dilute in bulk tissue; a
  single-cell or proteomic layer would change the ordering.
- **Therapeutic-area organ maps are curated judgements**
  (`degradome_atlas/tissues.py`), validated against the GTEx v8 vocabulary but
  not against clinical PK. They are the most arguable input in the pipeline.
- **One release, one snapshot.** Open Targets association scores and
  ClinicalTrials.gov counts move; `output/provenance_*.json` records when each
  number was fetched and from which endpoint.

## License

[MIT](LICENSE). Public data retrieved from [Open Targets Platform](https://platform.opentargets.org/), [GTEx Portal](https://gtexportal.org/), [UniProt](https://www.uniprot.org/), [ClinicalTrials.gov](https://clinicaltrials.gov/), [DepMap](https://depmap.org/portal/) and [gnomAD](https://gnomad.broadinstitute.org/).
