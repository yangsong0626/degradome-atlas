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

Routing receptors are gated on **cell type, not organ label**:

- **Hepatocyte receptors** (`ASGR1`, `ASGR2`) act inside ASGPR-positive
  hepatocytes and nowhere else. For a *membrane or intracellular* target the
  cell carrying it must therefore be a hepatocyte. For a *secreted* target the
  degrader captures it in circulation and drags it to the liver, so the source
  organ is irrelevant — that route is reported but deliberately **not ranked**,
  because its limiting quantity is clearance kinetics, not tissue co-expression.
- **CNS receptors** (`SORT1`, `TREM2`) are offered only in CNS indications.
  `TFRC`, `LRP1` and `SLC3A2` are excluded: they are blood-brain-barrier
  *transcytosis* receptors acting at the endothelium, a separate module from the
  lysosome-routing receptor on the target cell, and bulk parenchymal TPM cannot
  measure transcytosis. Pairings with a CNS receptor say so in their rationale.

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
    ├── target_gtex_matrix.csv     # 170 targets x 54 tissues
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
- **P0 — `CSF1R` (CNS Neuroinflammation)** — rank #1, `DPS_v3` 0.860,
  **rationale rebuilt and now stronger than v3's**. The v3 dossier cited a `CRBN`
  brain-over-liver gradient the pipeline never used, and CI-M6PR routing measures
  −1.40 for this target. Routed instead through the target cell's own
  internalising receptor, `TREM2`: CSF1R and TREM2 are both microglia-restricted,
  joint capacity 8.5 TPM across brain regions versus 0.3 TPM in blood/liver/heart
  (+2.84). TREM2 is 0.22 TPM in liver, so pexidartinib's hepatotoxicity is avoided
  by construction rather than by dosing. Blood-brain-barrier transit is a separate
  module and is not scored here.
- **⚠ `TGFBR1 (ALK5)` (MASH / Cardiovascular)** — still rank #1 in both areas
  (0.870 / 0.949), but the blocker is **delivery, not selectivity**, and it is not
  a number that can be fixed. Three layers: ASGR1's 2,000-fold gradient belongs to
  the receptor, not the pair (measured window +0.74); the anti-fibrotic effect is
  exerted in hepatic stellate cells while the valve toxicity is exerted in valve
  interstitial cells, and both are TGF-β-driven myofibroblast transitions, so no
  organ-level window separates them; and an ASGPR degrader reaches hepatocytes
  only — the published hepatic-fibrosis LYTAC had to carry a separate antagonist
  arm for exactly that reason. There is no validated stellate-cell uptake
  receptor, which is now the first gate in the dossier's kill experiment.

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
- **A GTEx tissue is an anatomical organ, and toxicity often happens in a
  compartment inside it that bulk sampling never covers.** The clearest case is
  again `TGFBR1`: ALK5 immunohistochemistry localises to the heart *valves* and
  not to the myocardium, and GTEx has no heart-valve tissue — this pipeline's
  cardiovascular tox organ is `Heart_Left_Ventricle`, which is myocardium. For
  that whole target class the tox side of the window measures a compartment
  where the toxicity does not occur. No amount of window arithmetic fixes this;
  it is recorded in `tissues.py` and in the audit.
- **The candidate pool is now built on degradability, and what it drops is
  counted.** This was the atlas's largest defect and is fixed, but the fix is
  worth reading as a limitation of what came before: of 23 targets with a
  clinical-stage degrader, only 7 used to be in the atlas, and BTK -- three
  Phase 3 degrader trials -- was absent entirely. The cause was not a short seed
  list. `prefilter_and_prepare` ended with `return res[:30]` and gave curated
  seeds no exemption, so 26 of 63 seed symbols were fetched and then silently
  truncated; and the preliminary score it cut on put 60% of its weight on
  disease association, which is how 18 PDE paralogues entered a degrader atlas.
  See [`degradome_atlas/seeds.py`](degradome_atlas/seeds.py) and the fifth
  section of [`docs/competitive_landscape.md`](docs/competitive_landscape.md).
  All 23 are now in the pool and 0 blind spots remain.
- **Degradability is scored from Open Targets tractability buckets, which
  reflect research attention as much as biology.** "Database Ubiquitination" and
  "Literature" accrue to well-studied proteins. The score is normalised within
  routing class so that membrane and secreted targets are not ranked below every
  kinase on evidence they can never earn, but nothing corrects for attention
  bias itself. A genuinely degradable but understudied protein still scores low.
- **Protein-class keyword rules are broad by construction.** Three of them were
  each wrong for a whole enzyme family and each was carrying real score weight:
  `(not is_enzyme)` made every receptor a scaffold, `"helicase"` in the scaffold
  keyword list and `"dna-binding"` in the transcription-factor test each flagged
  WRN, a helicase and exonuclease with no transcription keyword at all. Together
  the latter two carried 0.25 of WRN's S_DoI and put it at Oncology #5; it is
  #13 without them. The rules that remain are narrower but still keyword rules.
- **Modality now follows a curated pathogenic species where one exists, and is
  marked where one does not.** `degradome_atlas/species.py` carries eight
  curated entries with citations. The previous version read
  `if is_intracellular or pr_any`, where `pr_any` was true for any PROTAC
  tractability bucket -- "Small Molecule Binder" included, which nearly every
  target has -- so a secreted protein was routed to a cytosolic E3 because it
  had a binder. 55 of 170 targets were annotated in both an intracellular and an
  extracellular compartment and all 55 went to the UPS, PCSK9 among them. Mixed
  annotations now carry an explicit `[species uncurated]` marker and are counted
  per area.
- **Modality was assigned from where the protein normally lives, not from where
  the pathogenic species is.** `parse_subcellular_modality` reads
  `subcellular_locations`, so NOTCH3 reads as a membrane receptor and is routed
  to a cytosolic E3 (RNF114). In CADASIL the species to clear is the shed,
  aggregated NOTCH3 ectodomain deposited around vascular smooth muscle as
  granular osmiophilic material (PubMed 19069156,
  [doi:10.1111/nan.12248](https://doi.org/10.1111/nan.12248)); no cytosolic E3
  reaches it. The same question has different answers for HTT (cytosolic
  aggregates, UPS is right), SNCA, MAPT and APP. A pathogenic-species layer is
  not implemented; see
  [`docs/whitespace_shortlist.md`](docs/whitespace_shortlist.md).
- **A wide window is not a window when the toxicity cell lives in the disease
  organ.** TUBB4A carries the widest window in the atlas (log2FC 4.78) purely
  because it is brain-enriched, and it is brain-enriched because
  oligodendrocytes and neurons need it
  ([doi:10.7554/eLife.52986](https://doi.org/10.7554/eLife.52986)). The screen
  excludes it by hand; the window arithmetic cannot.
- **`PSEUDOKINASES_AND_SCAFFOLDS` and `FAMILIES` are hand-maintained lists.**
  Both were hand-written rather than inferred, deliberately: inferring the
  scaffold flag from the Open Targets `approvedName` scored ERBB3 -- the
  canonical pseudokinase scaffold -- at zero, because it is named "erb-b2
  receptor tyrosine kinase 3". The lists are therefore correct where they reach
  and silent where they do not.
- **Bulk tissue cannot resolve cell type, and sometimes that is the whole
  question.** The clearest case in this release is `TGFBR1`: its anti-fibrotic
  effect is exerted in hepatic stellate cells while its valve toxicity is
  exerted in valve interstitial cells, and both are TGF-β-driven myofibroblast
  transitions. No organ-level window addresses that. See
  [`docs/audit_v3_to_v4.md`](docs/audit_v3_to_v4.md).
- **The competitive landscape is a curated file, not a query.**
  `data/clinical_degraders.csv` carries one row per clinical-stage asset with an
  NCT id, and `competitive_tier` and the whitespace term of `S_Clin` read it.
  It replaced a ClinicalTrials.gov free-text count that called six targets
  crowded on a word match — `TYR` collected 13 "degrader" trials from
  *tyrosine*. A curated file goes stale, so it carries an as-of date and
  `python3 compare_landscape.py --audit-tier` re-checks it.
- **One release, one snapshot.** Open Targets association scores and
  ClinicalTrials.gov counts move; `output/provenance_*.json` records when each
  number was fetched and from which endpoint.

## License

[MIT](LICENSE). Public data retrieved from [Open Targets Platform](https://platform.opentargets.org/), [GTEx Portal](https://gtexportal.org/), [UniProt](https://www.uniprot.org/), [ClinicalTrials.gov](https://clinicaltrials.gov/), [DepMap](https://depmap.org/portal/) and [gnomAD](https://gnomad.broadinstitute.org/).
