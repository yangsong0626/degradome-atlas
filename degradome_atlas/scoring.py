"""Pure scoring functions for the Degradation Priority Score.

Every function here is deterministic and network-free so it can be unit-tested
against fixtures. Network access lives in :mod:`degradome_atlas.gtex`.

The degradation therapeutic window
----------------------------------
A degrader only acts in a tissue where the *target* and the *E3 ligase (or
uptake receptor)* are both present: no ternary complex forms where either
partner is missing. The window is therefore computed on a per-tissue
limiting-reagent proxy

    capacity(t) = min(target_TPM(t), e3_TPM(t))

and the window is the log2 ratio of mean capacity in disease organs over mean
capacity in dose-limiting organs.

This replaces the earlier formulation, which used the E3's own disease/tox TPM
ratio and ignored the target entirely. That version assigned every target in a
therapeutic area the same window value (two distinct values per area across 148
targets: one for UPS, one for eTPD), so the term carried no target-level
information, and it scored a hepatic ASGR1 pairing as the maximum possible
window for cardiac ion channels that are not expressed in liver at all.
"""

from __future__ import annotations

import math
from typing import Iterable, Mapping, Sequence

from .tissues import HEPATIC_DISEASE_TAS, TA_ORGAN_MAP

# TPM pseudocount: keeps log2 finite and damps ratios between near-zero values,
# where GTEx medians are not meaningfully distinguishable from noise.
TPM_PSEUDOCOUNT = 1.0

# A pairing is only reported when the target and the E3 are jointly present in
# the disease organ above this capacity (TPM). Below it there is no complex to
# form and the ratio is noise over noise.
MIN_DISEASE_CAPACITY_TPM = 1.0

TA_WEIGHTS: dict[str, dict[str, float]] = {
    "Oncology": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
    "Autoimmune_Inflammation": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
    "CNS_Neurodegeneration": {"doi": 0.35, "deg": 0.25, "tw": 0.15, "clin": 0.25},
    "Cardiovascular": {"doi": 0.25, "deg": 0.25, "tw": 0.20, "clin": 0.30},
    "MASH_Metabolic": {"doi": 0.30, "deg": 0.25, "tw": 0.20, "clin": 0.25},
}

# E3 ligases with a published, tractable small-molecule handle, plus ASGR1 as the
# hepatic uptake receptor for extracellular TPD.
LIGANDABLE_E3S: tuple[str, ...] = (
    "CRBN",
    "VHL",
    "DCAF16",
    "DCAF11",
    "DCAF15",
    "KLHDC2",
    "KEAP1",
    "FBXO22",
    "RNF114",
    "BIRC2",
    "XIAP",
    "MDM2",
)
# Lysosome-routing uptake receptors for extracellular TPD (LYTAC / MoDE-A /
# AbTAC). Their windows are computed from measured GTEx expression like any E3.
# The earlier pipeline assigned the broadly expressed CI-M6PR a hard-coded window
# of +1.5, which is not a measurement: IGF2R is expressed in every GTEx tissue
# (Liver 11.7, Heart_LV 11.9, Whole_Blood 35.7 TPM) and confers no tissue
# selectivity, so its real window is near zero.
#
# Hepatocyte-restricted receptors. Routing to hepatocytes is a delivery
# advantage only where the liver is the diseased organ.
HEPATIC_UPTAKE_RECEPTORS: tuple[str, ...] = ("ASGR1", "ASGR2")
# Broadly expressed or myeloid-restricted receptors, available in any indication.
GENERAL_UPTAKE_RECEPTORS: tuple[str, ...] = ("IGF2R", "MRC1")
UPTAKE_RECEPTORS: tuple[str, ...] = HEPATIC_UPTAKE_RECEPTORS + GENERAL_UPTAKE_RECEPTORS
# TFRC is deliberately excluded: transferrin-receptor brain shuttles exploit
# endothelial transcytosis, which bulk GTEx parenchymal TPM does not measure, so
# scoring it from this matrix would assert a window the data cannot support.

ALL_E3_AND_RECEPTORS: tuple[str, ...] = LIGANDABLE_E3S + UPTAKE_RECEPTORS

# Returned when no E3 clears MIN_DISEASE_CAPACITY_TPM. Not a recommendation.
NO_VIABLE_PAIRING = "No viable pairing (target/E3 co-expression below floor)"


def mean_tpm(expression: Mapping[str, float], tissues: Sequence[str]) -> float:
    """Mean TPM over an explicit tissue list; missing tissues count as 0."""
    if not tissues:
        return 0.0
    return sum(float(expression.get(t, 0.0)) for t in tissues) / len(tissues)


def coexpression_capacity(
    target_expr: Mapping[str, float],
    e3_expr: Mapping[str, float],
    tissues: Sequence[str],
) -> float:
    """Mean limiting-reagent capacity ``min(target, e3)`` over ``tissues``."""
    if not tissues:
        return 0.0
    total = 0.0
    for t in tissues:
        total += min(float(target_expr.get(t, 0.0)), float(e3_expr.get(t, 0.0)))
    return total / len(tissues)


def coexpression_window(
    target_expr: Mapping[str, float],
    e3_expr: Mapping[str, float],
    disease_tissues: Sequence[str],
    tox_tissues: Sequence[str],
) -> tuple[float, float, float]:
    """Return ``(log2fc, disease_capacity, tox_capacity)`` for one target/E3 pair."""
    dis = coexpression_capacity(target_expr, e3_expr, disease_tissues)
    tox = coexpression_capacity(target_expr, e3_expr, tox_tissues)
    l2fc = math.log2((dis + TPM_PSEUDOCOUNT) / (tox + TPM_PSEUDOCOUNT))
    return l2fc, dis, tox


# A secreted protein acts in plasma, so a degrader must reach the cells that
# make it. This is the share of total expression a single organ must carry for
# the pipeline to treat it as the site of synthesis.
PRODUCTION_ORGAN_MIN_SHARE = 0.25


def is_etpd(modality: str) -> bool:
    return str(modality).startswith("eTPD")


def production_organs(
    target_expr: Mapping[str, float], *, min_share: float = PRODUCTION_ORGAN_MIN_SHARE
) -> tuple[str, ...]:
    """Tissues carrying at least ``min_share`` of a gene's total GTEx expression."""
    total = sum(float(v) for v in target_expr.values())
    if total <= 0:
        return ()
    return tuple(
        t for t, v in sorted(target_expr.items(), key=lambda kv: -kv[1])
        if float(v) / total >= min_share
    )


def degradation_site_is_hepatic(
    ta_key: str, target_expr: Mapping[str, float], *, is_secreted: bool = False
) -> bool:
    """Whether the hepatocyte is where this target must be degraded.

    Two ways that holds: the liver is the diseased organ, or the target is a
    secreted protein synthesised predominantly in the liver. The second case is
    the validated one for cardiometabolic degraders -- PCSK9, ANGPTL3 and APOC3
    are hepatically made and act in plasma -- and keying ASGR1 eligibility only
    on the indication excluded them while still admitting cardiac ion channels,
    which are neither liver-made nor secreted.
    """
    if ta_key in HEPATIC_DISEASE_TAS:
        return True
    return bool(is_secreted and "Liver" in production_organs(target_expr))


def eligible_partners(
    ta_key: str,
    modality: str,
    target_expr: Mapping[str, float] | None = None,
    *,
    is_secreted: bool = False,
) -> tuple[str, ...]:
    """Which E3s / receptors may be paired with this target.

    Extracellular TPD does not use the ubiquitin-proteasome system, so cytosolic
    E3 ligases are not candidates. Hepatocyte receptors are candidates only
    where the hepatocyte is the degradation site; elsewhere they are an
    off-organ sink.
    """
    if not is_etpd(modality):
        return LIGANDABLE_E3S
    if degradation_site_is_hepatic(ta_key, target_expr or {}, is_secreted=is_secreted):
        return UPTAKE_RECEPTORS
    return GENERAL_UPTAKE_RECEPTORS


def scoring_organs(
    ta_key: str, target_expr: Mapping[str, float], *, is_secreted: bool = False
) -> tuple[tuple[str, ...], tuple[str, ...], str]:
    """``(disease_tissues, tox_tissues, tox_label)`` for one target.

    For a secreted target the organ to reach is where it is made, so the
    production organs replace the indication's organ list and are removed from
    the liability list -- degrading PCSK9 in the liver is the mechanism, not a
    hepatic toxicity.
    """
    cfg = TA_ORGAN_MAP[ta_key]
    disease: tuple[str, ...] = tuple(cfg["disease"])  # type: ignore[arg-type]
    tox: tuple[str, ...] = tuple(cfg["tox"])  # type: ignore[arg-type]
    label = str(cfg["tox_label"])

    if is_secreted:
        sources = production_organs(target_expr)
        if sources:
            disease = tuple(dict.fromkeys(disease + sources))
            tox = tuple(t for t in tox if t not in sources)
            label = f"{label} minus source organ(s) {'/'.join(sources)}"
    return disease, tox, label


def recommend_best_e3(
    ta_key: str,
    modality: str,
    target_expr: Mapping[str, float],
    e3_expr_by_symbol: Mapping[str, Mapping[str, float]],
    *,
    is_secreted: bool = False,
    min_disease_capacity: float = MIN_DISEASE_CAPACITY_TPM,
) -> tuple[str, float, str]:
    """Pick the partner maximising the target-specific co-expression window.

    Returns ``(partner, log2fc, rationale)``. When no partner clears
    ``min_disease_capacity`` the window is 0.0 and the partner is
    :data:`NO_VIABLE_PAIRING` -- an honest "we cannot place this one", not a
    silent fallback to a default ligase.
    """
    disease_tissues, tox_tissues, tox_label = scoring_organs(
        ta_key, target_expr, is_secreted=is_secreted
    )

    scored: list[tuple[float, str, float, float]] = []
    for symbol in eligible_partners(ta_key, modality, target_expr, is_secreted=is_secreted):
        e3_expr = e3_expr_by_symbol.get(symbol) or {}
        if not e3_expr:
            continue
        l2fc, dis, tox = coexpression_window(target_expr, e3_expr, disease_tissues, tox_tissues)
        if dis < min_disease_capacity:
            continue
        scored.append((l2fc, symbol, dis, tox))

    if not scored:
        target_in_disease = mean_tpm(target_expr, disease_tissues)
        if target_in_disease < min_disease_capacity:
            reason = (
                f"Target itself is {target_in_disease:.2f} TPM in {'/'.join(disease_tissues)} "
                "(GTEx bulk normal tissue): no window is computable, which is not the same "
                "as not degradable -- haematological, retinal and tumour-restricted targets "
                "are invisible to this matrix"
            )
        else:
            partner_kind = "uptake receptor" if is_etpd(modality) else "E3"
            reason = (
                f"Target reaches {target_in_disease:.1f} TPM in the disease organ but no "
                f"{partner_kind} co-expresses with it above {min_disease_capacity:.1f} TPM"
            )
        return NO_VIABLE_PAIRING, 0.0, reason

    scored.sort(key=lambda row: (-row[0], row[1]))
    l2fc, best, dis, tox = scored[0]
    runner_up = f" (2nd: {scored[1][1]} {scored[1][0]:+.2f})" if len(scored) > 1 else ""
    rationale = (
        f"min(target,{best}) capacity {dis:.1f} TPM in disease organ vs "
        f"{tox:.1f} TPM in {tox_label}{runner_up}"
    )
    return best, round(l2fc, 2), rationale


def e3_window_bonus(log2fc: float) -> float:
    """Squash a window log2FC into [0, 1]; 0.5 log2FC is the inflection point."""
    return 1.0 / (1.0 + math.exp(-0.7 * (log2fc - 0.5)))


def calc_s_tw_v3(
    s_tw_base: float,
    e3_window_log2fc: float,
    depmap_selectivity_class: str,
    *,
    pairing: str | None = None,
) -> float:
    """Blend the base tissue-window score with the target-specific E3 window.

    A target with no viable pairing keeps only its base score: an unroutable
    target has no demonstrated degradation window, so the E3 term contributes
    nothing rather than a default.
    """
    penalty = 0.25 if depmap_selectivity_class == "Pan-Essential (High Tox Risk)" else 0.0
    if pairing == NO_VIABLE_PAIRING:
        return round(max(0.15, min(1.0, 0.55 * float(s_tw_base) - penalty)), 4)
    bonus = e3_window_bonus(float(e3_window_log2fc))
    return round(max(0.15, min(1.0, 0.55 * float(s_tw_base) + 0.45 * bonus - penalty)), 4)


def calc_dps_v3(
    ta_key: str,
    s_doi_v3: float,
    s_deg: float,
    s_tw_v3: float,
    s_clin: float,
) -> float:
    w = TA_WEIGHTS[ta_key]
    return round(
        w["doi"] * float(s_doi_v3)
        + w["deg"] * float(s_deg)
        + w["tw"] * float(s_tw_v3)
        + w["clin"] * float(s_clin),
        4,
    )


def summarise_tissue_profile(expression: Mapping[str, float], top_n: int = 3) -> str:
    """``"Liver (408.8); Lung (12.1); ..."`` for the top expressing tissues."""
    ranked: Iterable[tuple[str, float]] = sorted(
        expression.items(), key=lambda kv: kv[1], reverse=True
    )
    return "; ".join(f"{t} ({v:.1f})" for t, v in list(ranked)[:top_n])
