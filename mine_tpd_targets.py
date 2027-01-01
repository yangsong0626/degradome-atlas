#!/usr/bin/env python3
"""
TPD Target Miner v2: Multi-Therapeutic-Area Degradable Target Discovery Pipeline
Upgrades in v2:
  - Direction-of-Effect (GOF/Inhibition-Aligned) guardrail via Open Targets knownDrugs MOA
    (excludes Agonist-only targets like GLP1R/PPARG and flags/filters Mendelian LOF traps like SPAST/BRCA1)
  - Clean ClinicalTrials.gov v2 intervention-aware querying (eliminates short-symbol false positives like DES/TG)
  - Cached + retry-enabled UniProt REST enrichment (zero rate-limit Unknowns)

Outputs:
  - output/tpd_targets_by_ta.xlsx (Multi-sheet workbook by Therapeutic Area)
  - output/tpd_targets_all.csv (Master table)
  - output/mining_summary.md (Top Whitespace & Benchmark summary report)
"""

import os
import time
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
import pandas as pd

from degradome_atlas import guardrails, landscape, seeds as seedlib, species

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
CT_URL = "https://clinicaltrials.gov/api/v2/studies"
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{acc}.json"

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
os.makedirs(OUT_DIR, exist_ok=True)

THERAPEUTIC_AREAS = {
    "Oncology": {
        "efo_id": "MONDO_0004992",
        "label": "肿瘤学 (Oncology)",
        "weights": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
        "prefer_etpd": False,
        "seed_symbols": ["WRN", "PTK2", "AURKA", "PTPN11", "CDK2", "KAT6A", "SMARCA2", "BCL2L1", "SOS1", "MAPK1", "BTK", "ESR1", "AR", "BRAF", "STAT3", "BCL6", "RBM39", "KIF18A", "GSPT1", "BRD4", "CDK4", "IKZF1", "IKZF3", "MYB"],
    },
    "Autoimmune_Inflammation": {
        "efo_id": "MONDO_0007179",
        "label": "自身免疫与炎症 (Autoimmune & I&I)",
        "weights": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
        "prefer_etpd": False,
        "seed_symbols": ["IRAK4", "TYK2", "STAT6", "NLRP3", "RORC", "STING1", "RIPK1", "RIPK2", "PTPN22", "PTPN2", "IL12B", "CD40", "BTK", "STAT3", "JAK1", "SYK", "IRF5", "IKZF1", "IKZF3", "BRD4"],
    },
    "CNS_Neurodegeneration": {
        "efo_id": "MONDO_0005559",
        "label": "神经退行性 (CNS & Neurodegeneration)",
        "weights": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
        "prefer_etpd": False,
        "seed_symbols": ["LRRK2", "MAPT", "SNCA", "HTT", "TARDBP", "SOD1", "VCP", "APP", "BACE1", "RIPK1", "NLRP3", "TYK2", "GSK3B", "CSNK1D", "IRAK4", "BTK", "STAT6"],
    },
    "Cardiovascular": {
        "efo_id": "MONDO_0004995",
        "label": "心血管疾病 (Cardiovascular)",
        "weights": {"doi": 0.25, "deg": 0.25, "tw": 0.20, "clin": 0.30},
        "prefer_etpd": True,
        "seed_symbols": ["PCSK9", "ANGPTL3", "LPA", "APOC3", "FXI", "F11", "SOS1", "PTPN11", "ROCK2", "MYH7", "IL6", "NLRP3", "PDE5A", "BRD4", "STAT3"],
    },
    "MASH_Metabolic": {
        "efo_id": "MONDO_0007027",
        "label": "代谢与肝纤维化 (MASH / Metabolic)",
        "weights": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
        "prefer_etpd": True,
        "seed_symbols": ["PNPLA3", "HSD17B13", "DGAT2", "ACACA", "FASN", "MAP3K5", "CCR2", "CCR5", "LGALS3", "LOXL2", "TGFBR1", "NLRP3", "PCSK9", "PDE4B", "GCGR", "BRD4", "STAT3", "IRAK4"],
    },
}

# Biological guardrails live in degradome_atlas.guardrails: one auditable table,
# each entry naming the human phenotype that degrading the gene would reproduce.

# Global caches to prevent redundant API hits
UNIPROT_CACHE = {}
CTGOV_CACHE = {}


def fetch_opentargets_targets(efo_id: str, size: int = 200):
    query = """
    query($efoId: String!, $size: Int!) {
      disease(efoId: $efoId) {
        id
        name
        associatedTargets(page: {index: 0, size: $size}) {
          rows {
            score
            datatypeScores { id score }
            target {
              id
              approvedSymbol
              approvedName
              biotype
              proteinIds { id source }
              tractability { label modality value }
              subcellularLocations { location source }
              safetyLiabilities { event }
              hallmarks { attributes { name } }
              isEssential
              chemicalProbes { id isHighQuality }
              drugAndClinicalCandidates {
                rows {
                  maxClinicalStage
                  drug {
                    drugType
                    mechanismsOfAction { rows { actionType } }
                  }
                }
              }
            }
          }
        }
      }
    }
    """
    r = requests.post(OT_URL, json={"query": query, "variables": {"efoId": efo_id, "size": size}}, timeout=35)
    r.raise_for_status()
    data = r.json()
    if "errors" in data:
        raise RuntimeError(f"Open Targets error for {efo_id}: {data['errors']}")
    return data["data"]["disease"]["associatedTargets"]["rows"]


def fetch_target_by_symbol(symbol: str, efo_id: str):
    """Fetch a curated seed target from Open Targets if it fell outside top-200 default sort."""
    q_search = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits { id name }
      }
    }
    """
    rs = requests.post(OT_URL, json={"query": q_search, "variables": {"q": symbol}}, timeout=15).json()
    hits = rs.get("data", {}).get("search", {}).get("hits", [])
    if not hits:
        return None
    ensg = hits[0]["id"]

    q_t = """
    query($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        approvedName
        biotype
        proteinIds { id source }
        tractability { label modality value }
        subcellularLocations { location source }
        safetyLiabilities { event }
        hallmarks { attributes { name } }
        isEssential
        chemicalProbes { id isHighQuality }
        drugAndClinicalCandidates {
          rows {
            maxClinicalStage
            drug {
              drugType
              mechanismsOfAction { rows { actionType } }
            }
          }
        }
        associatedDiseases(page: {index: 0, size: 150}) {
          rows {
            score
            datatypeScores { id score }
            disease { id }
          }
        }
      }
    }
    """
    rt = requests.post(OT_URL, json={"query": q_t, "variables": {"id": ensg}}, timeout=20).json()
    t = rt.get("data", {}).get("target")
    if not t or t.get("approvedSymbol") != symbol:
        return None
    # Match disease score if present
    score = 0.35
    dt_scores = []
    for drow in (t.get("associatedDiseases", {}).get("rows") or []):
        if drow["disease"]["id"] == efo_id:
            score = drow["score"]
            dt_scores = drow.get("datatypeScores") or []
            break
    return {"score": score, "datatypeScores": dt_scores, "target": t}


def analyze_direction_of_effect(drug_cand_rows, sym, ta_key, seed_set):
    """Determine if inhibition/degradation is pharmacologically aligned (vs Agonist-only)."""
    moas = []
    for r in (drug_cand_rows or []):
        drug = r.get("drug") or {}
        for m in ((drug.get("mechanismsOfAction") or {}).get("rows") or []):
            if m.get("actionType"):
                moas.append(str(m["actionType"]).upper())
    has_inhib = any(any(k in m for k in ["INHIBITOR", "ANTAGONIST", "BLOCKER", "DEGRADER", "NEGATIVE", "ANTISENSE", "RNAI", "BINDER", "DISRUPTING"]) for m in moas)
    has_agonist = any(any(k in m for k in ["AGONIST", "ACTIVATOR", "OPENER", "POSITIVE"]) for m in moas)

    if sym in seed_set:
        return "Aligned (Validated GOF/Scaffold/Degradation)"
    if has_agonist and not has_inhib:
        return "EXCLUDE_AGONIST_ONLY"
    if has_inhib:
        return "Aligned (Inhibitor/Antagonist MOA Validated)"
    return "Unverified_Direction"


def parse_subcellular_modality(locations, tractability_map, prefer_etpd=False, symbol=""):
    """Pick the degradation route that can physically reach the target.

    Curated pathogenic species first (see degradome_atlas/species.py), then the
    location annotation. Two corrections from the v5 version:

    - ``pr_any`` no longer appears in the intracellular branch. It was true when
      any PROTAC tractability bucket was set -- including "Small Molecule
      Binder", which nearly every target has -- so it routed secreted proteins
      to a cytosolic E3 on the strength of having a binder. Whether a modality
      is feasible is not evidence about where the protein is.
    - A mixed intracellular/extracellular annotation no longer falls through to
      the UPS in silence. 55 of 170 atlas targets are annotated in both kinds of
      compartment and all 55 went to the UPS, PCSK9 among them. Mixed rows are
      now returned with an explicit ambiguity marker and counted.
    """
    loc_str = " | ".join(sorted({x["location"] for x in (locations or []) if x.get("location")}))
    loc_lower = loc_str.lower()
    is_intracellular = any(k in loc_lower for k in ["nucleus", "nucleoplasm", "cytosol", "cytoplasm", "mitochondri", "endoplasmic reticulum", "golgi", "intracellular", "lipid droplet"])
    is_secreted = "secreted" in loc_lower or "extracellular" in loc_lower

    # Which SIDE of the membrane, not merely "membrane". A degrader routed to the
    # lysosome needs something an antibody or uptake receptor can bind from
    # outside, so only an ectodomain counts. UniProt says which: "Single-pass
    # type I/II", "Multi-pass" and a GPI anchor (outer leaflet) all present an
    # ectodomain, while "Lipid-anchor" without GPI (myristoyl, palmitoyl,
    # farnesyl), "Peripheral membrane protein" and "Cytoplasmic side" do not.
    # Treating a bare "Cell membrane" as extracellular made SRC, LCK, KRAS and
    # BTK look like eTPD candidates; they are cytosolic kinases tethered to the
    # inner leaflet.
    has_ectodomain = (
        "cell surface" in loc_lower
        or "single-pass type" in loc_lower
        or "multi-pass membrane" in loc_lower
        or "gpi" in loc_lower
    )
    inner_leaflet_only = (
        ("lipid-anchor" in loc_lower and "gpi" not in loc_lower)
        or "peripheral membrane protein" in loc_lower
        or "cytoplasmic side" in loc_lower
    )
    is_membrane = has_ectodomain and not (inner_leaflet_only and not has_ectodomain)

    ab_tractable = any(tractability_map.get(("AB", k), False) for k in ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "UniProt loc high conf", "GO CC high conf"])

    # 1. Curated from the disease, with a citation. Outranks the annotation,
    #    because the annotation describes the bulk protein and the disease
    #    describes the population you have to clear.
    curated = species.route_for(symbol)
    if curated == species.ROUTE_ETPD:
        return ("eTPD (LYTAC / MoDE-A)" if is_secreted else "eTPD (LYTAC / AbTAC)"), loc_str
    if curated == species.ROUTE_UPS:
        return "UPS (PROTAC / Molecular Glue)", loc_str

    # 2. Unambiguous annotations.
    if is_secreted and not is_intracellular:
        return "eTPD (LYTAC / MoDE-A)", loc_str
    if is_membrane and not is_intracellular:
        if ab_tractable or prefer_etpd:
            return "eTPD (LYTAC / AbTAC)", loc_str
        return "UPS (PROTAC / Molecular Glue)", loc_str
    if is_intracellular and not (is_secreted or is_membrane):
        return "UPS (PROTAC / Molecular Glue)", loc_str

    # 3. Mixed. The route depends on which population drives the disease, and
    #    nothing here knows that. Keep the UPS default so ranking is unchanged,
    #    but say so: this is the queue for species.PATHOGENIC_SPECIES.
    if is_intracellular and (is_secreted or is_membrane):
        return "UPS (PROTAC / Molecular Glue) [species uncurated]", loc_str

    return "UPS (PROTAC / Molecular Glue)", loc_str


def fetch_uniprot_features(uniprot_acc: str, symbol: str = ""):
    if not uniprot_acc:
        return {"length": 0, "n_domains": 0, "is_enzyme": False, "is_tf_or_scaffold": False, "protein_class": "Unknown"}
    if uniprot_acc in UNIPROT_CACHE:
        return UNIPROT_CACHE[uniprot_acc]

    for attempt in range(3):
        try:
            r = requests.get(UNIPROT_URL.format(acc=uniprot_acc), timeout=15)
            if r.status_code == 429 or r.status_code >= 500:
                time.sleep(1.5 * (attempt + 1))
                continue
            if r.status_code != 200:
                break
            j = r.json()
            length = j.get("sequence", {}).get("length", 0)
            xrefs = j.get("uniProtKBCrossReferences", [])
            interpro_ids = {x.get("id") for x in xrefs if x.get("database") == "InterPro"}
            n_domains = len(interpro_ids)

            comments = j.get("comments", [])
            is_enzyme = any(c.get("commentType") == "CATALYTIC ACTIVITY" for c in comments)
            keywords = {k.get("name", "").lower() for k in j.get("keywords", [])}
            desc_text = json.dumps(j.get("proteinDescription", {})).lower()

            is_kinase = "kinase" in keywords or "kinase" in desc_text
            # "dna-binding" was in this list, so every helicase, nuclease,
            # polymerase and repair enzyme read as a transcription factor. WRN's
            # own UniProt keywords are "multifunctional enzyme", "helicase",
            # "exonuclease", "hydrolase", "nuclease" and not one transcription
            # term, yet it was flagged a TF on "dna-binding" alone. Binding DNA
            # is what these enzymes do to their substrate.
            is_tf = any(k in keywords for k in ["transcription", "transcription regulation", "activator", "repressor"])
            is_receptor = "receptor" in keywords
            # "helicase" was in this list and flagged WRN -- a helicase and
            # exonuclease whose catalytic activity is exactly what the published
            # inhibitors engage, and what MSI cells depend on. A catalytic
            # enzyme is not a scaffold because some members of its family also
            # scaffold. Removing it costs WRN 0.25 of S_DoI, which is the honest
            # number: the case for degrading WRN is resistance and catalytic
            # turnover, not "occupancy cannot remove its function".
            is_scaffold_kw = any(w in desc_text for w in ["adaptor", "adapter", "scaffold", "regulatory subunit", "transcription factor", "nuclear receptor", "inflammasome", "tau", "synuclein", "huntingtin", "patatin"])

            if is_kinase and n_domains >= 4:
                pclass = "Multi-domain Kinase (Catalytic + Scaffold)"
            elif is_kinase:
                pclass = "Kinase"
            elif is_tf and not is_enzyme:
                pclass = "Transcription Factor / Chromatin Regulator"
            elif is_enzyme and n_domains >= 5:
                pclass = "Multi-domain Enzyme (Catalytic + Scaffold)"
            elif is_enzyme:
                pclass = "Enzyme"
            elif is_receptor:
                pclass = "Receptor"
            else:
                pclass = "Non-enzymatic / Scaffold / Secreted"

            res = {
                "length": length,
                "n_domains": n_domains,
                "is_enzyme": is_enzyme,
                # What this flag is for: occupancy cannot remove the protein's
                # function, so degradation is the only route. It used to read
                # `(not is_enzyme) or is_tf or is_scaffold_kw or n_domains >= 5`,
                # which was True for 191 of 211 atlas rows -- 179 of them with a
                # small-molecule pocket, i.e. occupancy demonstrably works. Two
                # causes: `not is_enzyme` swept in every receptor, channel and
                # cytokine (AGTR1, CCR2, CCR5, GCGR, IL6R all have approved
                # occupancy antagonists), and `n_domains >= 5` double-counted,
                # since S_DoI already carries a 0.30 domain-count term of its own.
                # A multi-domain kinase is catalytic; having five domains is not
                # evidence that inhibiting it fails.
                "is_tf_or_scaffold": bool(
                    is_tf
                    or is_scaffold_kw
                    or symbol in seedlib.PSEUDOKINASES_AND_SCAFFOLDS
                    or (not is_enzyme and not is_receptor)
                ),
                "protein_class": pclass,
            }
            UNIPROT_CACHE[uniprot_acc] = res
            return res
        except Exception:
            time.sleep(1.0)
    return {"length": 0, "n_domains": 0, "is_enzyme": False, "is_tf_or_scaffold": False, "protein_class": "Unknown"}


def fetch_ctgov_stats(symbol: str, approved_name: str):
    """Intervention-aware ClinicalTrials.gov v2 query to prevent short-symbol false positives."""
    if symbol in CTGOV_CACHE:
        return CTGOV_CACHE[symbol]

    # For short symbols (<=3 chars like AR, TG, F11, WRN, VCP), pair with clean name or strict phrase
    clean_name = approved_name.split(",")[0].split("(")[0].strip()
    if len(symbol) <= 3 and clean_name:
        target_expr = f'("{symbol}" OR "{clean_name}")'
        deg_expr = f'"{clean_name}"' if symbol in {"AR", "TG", "DES", "TTN", "APP", "LPA", "F11"} else f'"{symbol}"'
    else:
        target_expr = f'"{symbol}"'
        deg_expr = f'"{symbol}"'

    stats = {"ct_inhibitor_total": 0, "ct_inhibitor_failed": 0, "ct_degrader_total": 0}
    try:
        r1 = requests.get(
            CT_URL,
            params={"query.intr": f"{target_expr} AND (inhibitor OR antagonist OR blocker)", "countTotal": "true", "pageSize": 1},
            timeout=12,
        )
        if r1.status_code == 200:
            stats["ct_inhibitor_total"] = r1.json().get("totalCount", 0) or 0

        if stats["ct_inhibitor_total"] > 0:
            r2 = requests.get(
                CT_URL,
                params={
                    "query.intr": f"{target_expr} AND (inhibitor OR antagonist OR blocker)",
                    "filter.overallStatus": "TERMINATED,SUSPENDED,WITHDRAWN",
                    "countTotal": "true",
                    "pageSize": 1,
                },
                timeout=12,
            )
            if r2.status_code == 200:
                stats["ct_inhibitor_failed"] = r2.json().get("totalCount", 0) or 0

        r3 = requests.get(
            CT_URL,
            params={
                "query.intr": f'{deg_expr} AND (PROTAC OR degrader OR "molecular glue" OR LYTAC)',
                "countTotal": "true",
                "pageSize": 1,
            },
            timeout=12,
        )
        if r3.status_code == 200:
            stats["ct_degrader_total"] = r3.json().get("totalCount", 0) or 0
    except Exception:
        pass

    CTGOV_CACHE[symbol] = stats
    return stats


def prefilter_and_prepare(ta_key: str, ta_cfg: dict, raw_rows: list):
    # A published dossier or a shipped top-5 rank is a curated commitment: it is
    # seeded like a hand-written seed, so a pool rebuild cannot silently retract it.
    seed_set = set(ta_cfg.get("seed_symbols", [])) | seedlib.published_commitments(ta_key)
    seen_syms = {r["target"]["approvedSymbol"] for r in raw_rows if r.get("target")}

    # Pull any missing curated seed targets (for positive-control calibration & known GOF/scaffold coverage)
    for s in seed_set:
        if s not in seen_syms:
            extra = fetch_target_by_symbol(s, ta_cfg["efo_id"])
            if extra:
                raw_rows.append(extra)
                seen_syms.add(s)

    candidates = []
    for row in raw_rows:
        t = row["target"]
        sym = t.get("approvedSymbol", "")
        if t.get("biotype") != "protein_coding":
            continue
        if not sym or guardrails.is_excluded(sym):
            continue

        # Check hallmarks for tumor suppressor in Oncology
        h_attrs = (t.get("hallmarks") or {}).get("attributes") or []
        h_names = {a.get("name", "").lower() for a in h_attrs}
        if ta_key == "Oncology" and ("suppressor" in h_names and "oncogene" not in h_names) and sym not in seed_set:
            continue

        kd_rows = (t.get("drugAndClinicalCandidates") or {}).get("rows") or []
        doe = analyze_direction_of_effect(kd_rows, sym, ta_key, seed_set)
        if doe == "EXCLUDE_AGONIST_ONLY":
            continue
        is_essential = bool(t.get("isEssential", False))
        has_hq_probe = any(p.get("isHighQuality") for p in (t.get("chemicalProbes") or []))

        dt_map = {x["id"]: x["score"] for x in (row.get("datatypeScores") or [])}
        gen_score = max(dt_map.get("genetic_association", 0.0), dt_map.get("somatic_mutation", 0.0))
        path_score = dt_map.get("affected_pathway", 0.0)
        drug_score = dt_map.get("known_drug", 0.0)
        lit_score = dt_map.get("literature", 0.0)

        # Require Direction-of-Effect alignment (either validated inhibitory MOA, or in seed set, or has SM clinical/ligand)
        t_map = {(x["modality"], x["label"]): bool(x["value"]) for x in (t.get("tractability") or [])}
        sm_clin = any(t_map.get(("SM", k), False) for k in ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical"])
        if doe == "Unverified_Direction" and not sm_clin and drug_score < 0.15:
            continue

        modality, loc_str = parse_subcellular_modality(t.get("subcellularLocations"), t_map, ta_cfg["prefer_etpd"], sym)

        uniprot_acc = ""
        for p in (t.get("proteinIds") or []):
            if p.get("source") == "uniprot_swissprot":
                uniprot_acc = p.get("id", "")
                break

        name_l = (t.get("approvedName") or "").lower()
        is_tf_or_scaffold = any(
            k in name_l for k in ("transcription factor", "scaffold", "adaptor", "pseudokinase")
        )
        n_safety_flags = len({s.get("event") for s in (t.get("safetyLiabilities") or []) if s.get("event")})
        pr_clin = any(t_map.get(("PR", k), False) for k in ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical"])
        pr_lit = t_map.get(("PR", "Literature"), False)
        pr_ub = t_map.get(("PR", "UniProt Ubiquitination"), False) or t_map.get(("PR", "Database Ubiquitination"), False)
        pr_hl = t_map.get(("PR", "Half-life Data"), False)
        pr_binder = t_map.get(("PR", "Small Molecule Binder"), False)
        sm_approved = t_map.get(("SM", "Approved Drug"), False)
        sm_ligand = any(t_map.get(("SM", k), False) for k in ["Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket"])

        # Disease association is a gate, not a ranking signal: see
        # degradome_atlas/seeds.py. A degrader atlas should rank its candidate
        # pool by degradability, or it fills up with whatever is most strongly
        # annotated to the indication (18 PDEs, 6 sarcomere proteins in v4).
        if sym not in seed_set and not seedlib.is_eligible(
            disease_association=row["score"], genetics_score=gen_score
        ):
            continue

        degradability = seedlib.degradability_score(
            pr_ubiquitination=pr_ub,
            pr_small_molecule_binder=pr_binder,
            pr_half_life=pr_hl,
            pr_literature=pr_lit,
            sm_ligand_or_pocket=sm_ligand,
            is_etpd=modality.startswith("eTPD"),
            is_scaffold_or_tf=is_tf_or_scaffold,
            symbol=sym,
        )
        prelim = degradability

        candidates.append({
            "ta_key": ta_key,
            "ta_label": ta_cfg["label"],
            "ensembl_id": t["id"],
            "symbol": sym,
            "name": t.get("approvedName", ""),
            "uniprot_acc": uniprot_acc,
            "direction_of_effect": doe,
            "ot_overall_score": round(row["score"], 4),
            "ot_genetics_score": round(gen_score, 4),
            "ot_pathway_score": round(path_score, 4),
            "ot_known_drug_score": round(drug_score, 4),
            "ot_literature_score": round(lit_score, 4),
            "recommended_modality": modality,
            "subcellular_locations": loc_str[:120],
            "pr_clinical_ot": pr_clin,
            "pr_literature_ot": pr_lit,
            "pr_ubiquitination": pr_ub,
            "pr_halflife_known": pr_hl,
            "pr_sm_binder": pr_binder,
            "sm_approved": sm_approved,
            "sm_clinical": sm_clin,
            "sm_ligand_or_pocket": sm_ligand,
            "n_safety_flags": n_safety_flags,
            "is_essential": is_essential,
            "has_hq_probe": has_hq_probe,
            "prelim_score": prelim,
        })

    # Deduplicate by symbol
    dedup = {}
    for c in candidates:
        if c["symbol"] not in dedup or c["prelim_score"] > dedup[c["symbol"]]["prelim_score"]:
            dedup[c["symbol"]] = c

    for c in dedup.values():
        c["degradability"] = c["prelim_score"]
    pool, report = seedlib.select_pool(list(dedup.values()), seed_set,
                                      protected=seedlib.protected_from_cap())

    print(f"    pool: {report['seeds_kept']} seeds + {report['discovered_kept']} discovered"
          f" = {len(pool)}")
    if report["seeds_missing"]:
        unresolved = sorted(seed_set - {c["symbol"] for c in pool})
        print(f"    WARNING: {report['seeds_missing']} curated seed(s) not resolved:"
              f" {', '.join(unresolved)}")
    if report["discovered_dropped_by_family_cap"]:
        print(f"    family cap dropped {report['discovered_dropped_by_family_cap']} paralogue(s)")
    if report["discovered_dropped_by_cap"]:
        print(f"    below cap: {report['discovered_dropped_by_cap']} discovered candidate(s)")
    return pool


def enrich_candidate(cand: dict):
    up = fetch_uniprot_features(cand["uniprot_acc"], cand.get("symbol", ""))
    ct = fetch_ctgov_stats(cand["symbol"], cand["name"])
    cand.update(up)
    cand.update(ct)
    return cand


def compute_dps(df: pd.DataFrame, weights: dict) -> pd.DataFrame:
    df = df.copy()
    if df.empty:
        return df

    # 1. S_DoI
    domain_norm = (df["n_domains"].clip(upper=10) / 10.0)
    non_cat_or_scaffold = df["is_tf_or_scaffold"].astype(float)
    inhib_fail_rate = df.apply(
        lambda r: min(1.0, (r["ct_inhibitor_failed"] / max(1, r["ct_inhibitor_total"])) * 2.5)
        if r["ct_inhibitor_total"] >= 2 else (0.35 if r["ct_inhibitor_failed"] >= 1 else 0.0),
        axis=1,
    )
    unmet_sm_gap = df.apply(
        lambda r: 1.0 if (not r["sm_approved"] and (r["ot_genetics_score"] >= 0.35 or r["ot_overall_score"] >= 0.35))
        else (0.55 if not r["sm_approved"] else 0.25),
        axis=1,
    )
    df["S_DoI"] = (
        0.30 * domain_norm
        + 0.25 * non_cat_or_scaffold
        + 0.25 * inhib_fail_rate
        + 0.20 * unmet_sm_gap
    ).clip(0, 1).round(4)

    # 2. S_Deg
    def calc_s_deg(r):
        if r["recommended_modality"].startswith("eTPD"):
            base = 0.65
            if r["sm_ligand_or_pocket"] or r["ot_known_drug_score"] > 0.2:
                base += 0.20
            if r["length"] >= 150:
                base += 0.15
            return min(1.0, base)
        score = 0.0
        if r["pr_ubiquitination"]:
            score += 0.35
        if r["pr_sm_binder"] or r["sm_ligand_or_pocket"] or r["sm_clinical"]:
            score += 0.35
        if r["pr_halflife_known"]:
            score += 0.15
        if r["pr_literature_ot"] or r["pr_clinical_ot"]:
            score += 0.15
        elif r["length"] >= 250:
            score += 0.08
        return min(1.0, score)

    df["S_Deg"] = df.apply(calc_s_deg, axis=1).round(4)
    df["pathogenic_species"] = df["symbol"].map(species.species_note)

    n_uncurated = int(df["recommended_modality"].str.contains(r"\[species uncurated\]").sum())
    if n_uncurated:
        uncurated = sorted(set(
            df.loc[df["recommended_modality"].str.contains(r"\[species uncurated\]"), "symbol"]
        ))
        print(f"  modality: {n_uncurated} row(s), {len(uncurated)} target(s) have a mixed "
              f"intracellular/extracellular annotation and no curated pathogenic species;"
              f" they keep the UPS default")
        print(f"    {', '.join(uncurated)}")
    print(f"  modality: {int(df['symbol'].isin(species.PATHOGENIC_SPECIES).sum())} row(s) "
          f"routed from a curated pathogenic species")

    # 3. S_TW
    df["S_TW"] = df["n_safety_flags"].apply(lambda n: round(max(0.25, 1.0 - 0.12 * min(n, 6)), 4))

    # 4. S_Clin. The whitespace term reads the curated landscape, never the
    #    CT.gov text-match count -- see degradome_atlas/landscape.py for why.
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

    df["DPS"] = (
        weights["doi"] * df["S_DoI"]
        + weights["deg"] * df["S_Deg"]
        + weights["tw"] * df["S_TW"]
        + weights["clin"] * df["S_Clin"]
    ).round(4)

    df = df.sort_values(by=["DPS", "ot_overall_score"], ascending=[False, False]).reset_index(drop=True)
    df.insert(0, "rank_in_ta", df.index + 1)
    return df


def main():
    all_dfs = []
    ta_dfs = {}

    for ta_key, ta_cfg in THERAPEUTIC_AREAS.items():
        print(f"\n[{ta_key}] Querying Open Targets ({ta_cfg['efo_id']})...")
        raw_rows = fetch_opentargets_targets(ta_cfg["efo_id"], size=200)
        cands = prefilter_and_prepare(ta_key, ta_cfg, raw_rows)
        print(f"  -> {len(raw_rows)} raw -> {len(cands)} direction-aligned candidates. Enriching via UniProt & CT.gov...")

        enriched = []
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(enrich_candidate, c) for c in cands]
            for f in as_completed(futs):
                enriched.append(f.result())

        df_ta = pd.DataFrame(enriched)
        df_ta = compute_dps(df_ta, ta_cfg["weights"])
        ta_dfs[ta_key] = df_ta
        all_dfs.append(df_ta)

        ws = df_ta[df_ta["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(5)
        print(f"  -> Top 5 Whitespace/Emerging in {ta_key}:")
        for _, r in ws.iterrows():
            print(f"     #{r['rank_in_ta']} {r['symbol']} | DPS={r['DPS']} | {r['competitive_tier']} | {r['recommended_modality']} | {r['protein_class']} | Inh={r['ct_inhibitor_total']}(fail:{r['ct_inhibitor_failed']})")

    master_df = pd.concat(all_dfs, ignore_index=True)
    cols = [
        "ta_key", "ta_label", "rank_in_ta", "symbol", "name", "DPS", "competitive_tier",
        "direction_of_effect", "recommended_modality", "protein_class",
        "S_DoI", "S_Deg", "S_TW", "S_Clin",
        "ot_overall_score", "ot_genetics_score", "ot_pathway_score", "ot_known_drug_score",
        "n_domains", "length", "is_enzyme", "is_tf_or_scaffold", "pathogenic_species",
        "pr_ubiquitination", "pr_sm_binder", "sm_ligand_or_pocket", "sm_approved", "pr_clinical_ot", "pr_literature_ot",
        "ct_inhibitor_total", "ct_inhibitor_failed", "ct_degrader_total",
        "clinical_degrader_phase", "n_safety_flags",
        "subcellular_locations", "ensembl_id", "uniprot_acc"
    ]
    master_df = master_df[cols]

    csv_path = os.path.join(OUT_DIR, "tpd_targets_all.csv")
    master_df.to_csv(csv_path, index=False, encoding="utf-8-sig")

    xlsx_path = os.path.join(OUT_DIR, "tpd_targets_by_ta.xlsx")
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
        summary_rows = []
        for ta_key, df_ta in ta_dfs.items():
            ws = df_ta[df_ta["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(10)
            summary_rows.append(ws[cols])
        pd.concat(summary_rows, ignore_index=True).to_excel(writer, sheet_name="Top_Whitespace_Summary", index=False)
        master_df.to_excel(writer, sheet_name="All_Targets", index=False)
        for ta_key, df_ta in ta_dfs.items():
            df_ta[cols].to_excel(writer, sheet_name=ta_key[:31], index=False)

    md_lines = [
        "# 分治疗领域可降解靶点真实数据挖掘榜单（v2：含作用方向校验）\n",
        "数据来源：Open Targets Platform GraphQL API v4 + UniProt REST API + ClinicalTrials.gov API v2（干预字段精准检索）。",
        "核心质控：已自动剔除经典抑癌基因（TSG）、孟德尔隐性功能缺失（LOF）基因及纯激动剂靶点（如 GLP1R/PPARG）。\n",
    ]
    for ta_key, df_ta in ta_dfs.items():
        ta_label = THERAPEUTIC_AREAS[ta_key]["label"]
        md_lines.append(f"\n## {ta_label}\n")
        ws = df_ta[df_ta["competitive_tier"] != "Benchmark (Clinical Degrader)"].head(8)
        bm = df_ta[df_ta["competitive_tier"] == "Benchmark (Clinical Degrader)"].head(6)

        md_lines.append("### Top 8 蓝海/早期潜力可降解靶点（尚无临床降解剂）\n")
        md_lines.append("| 排名 | 靶点 | DPS | 竞争格局 | 推荐模态 | 蛋白类型 | 结构域数 | OT综合/遗传分 | 抑制剂临床(终止) | 降解剂临床 |")
        md_lines.append("| :--- | :--- | :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: |")
        for _, r in ws.iterrows():
            tier_short = "蓝海 (无报道)" if r["competitive_tier"].startswith("Blue-Ocean") else "早期 (临床前)"
            md_lines.append(
                f"| #{r['rank_in_ta']} | **{r['symbol']}** | {r['DPS']:.3f} | {tier_short} | {r['recommended_modality']} | {r['protein_class']} | {r['n_domains']} | {r['ot_overall_score']:.2f} / {r['ot_genetics_score']:.2f} | {r['ct_inhibitor_total']} ({r['ct_inhibitor_failed']}) | {r['ct_degrader_total']} |"
            )

        if not bm.empty:
            md_lines.append(
                "\n**同领域临床降解标杆（用于模型校准）**："
                + "、".join([f"**{r['symbol']}** (DPS={r['DPS']:.3f}, CT_Deg={r['ct_degrader_total']})" for _, r in bm.iterrows()])
                + "\n"
            )

    md_path = os.path.join(OUT_DIR, "mining_summary.md")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(md_lines))

    print(f"\nDone! Saved v2 outputs:\n  - {csv_path}\n  - {xlsx_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
