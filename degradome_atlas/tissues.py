"""Canonical GTEx v8 tissue vocabulary and therapeutic-area organ maps.

Single source of truth. Every tissue reference in the pipeline must resolve to a
GTEx v8 ``tissueSiteDetailId`` listed in :data:`GTEX_V8_TISSUES`.

Why exact IDs instead of substring keywords
-------------------------------------------
The pre-refactor pipeline matched tissues with case-insensitive substring tests
against two *different* vocabularies at once: GTEx Portal IDs
(``Heart_Left_Ventricle``) in one module and Open Targets labels
(``heart - left ventricle``) in another. Keyword lists written for one silently
matched nothing in the other, and nothing failed loudly. Exact ID sets validated
against :data:`GTEX_V8_TISSUES` make that class of bug a startup error.

What this vocabulary cannot express
-----------------------------------
A GTEx tissue is an anatomical organ sampled in bulk. Toxicity frequently occurs
in a compartment inside that organ which the sampling never covers, and no organ
map can repair that.

The worked example is TGFBR1/ALK5. Its dose-limiting toxicity is a heart *valve*
lesion, and ALK5 immunohistochemistry localises to the valves and not to the
myocardium (Anderton et al. 2011, Toxicol Pathol 39:916-24,
doi:10.1177/0192623311416259). GTEx has no heart-valve tissue. The closest entry,
``Heart_Left_Ventricle``, is myocardium -- so for this target class the tox side
of the co-expression window measures a compartment where the toxicity does not
happen. The window is still computed, because the alternative is to report
nothing, but it does not speak to the valve risk.

Before trusting a window, check that the toxicity you care about actually occurs
in the tissue being sampled. Other known cases of the same shape: vascular
endothelium (no GTEx tissue; arteries are sampled whole), and toxicities carried
by a minority immune population inside a sampled organ.
"""

from __future__ import annotations

# The 54 GTEx v8 tissueSiteDetailId values returned by
# GET /api/v2/expression/medianGeneExpression?datasetId=gtex_v8
GTEX_V8_TISSUES: tuple[str, ...] = (
    "Adipose_Subcutaneous",
    "Adipose_Visceral_Omentum",
    "Adrenal_Gland",
    "Artery_Aorta",
    "Artery_Coronary",
    "Artery_Tibial",
    "Bladder",
    "Brain_Amygdala",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia",
    "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum",
    "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1",
    "Brain_Substantia_nigra",
    "Breast_Mammary_Tissue",
    "Cells_Cultured_fibroblasts",
    "Cells_EBV-transformed_lymphocytes",
    "Cervix_Ectocervix",
    "Cervix_Endocervix",
    "Colon_Sigmoid",
    "Colon_Transverse",
    "Esophagus_Gastroesophageal_Junction",
    "Esophagus_Mucosa",
    "Esophagus_Muscularis",
    "Fallopian_Tube",
    "Heart_Atrial_Appendage",
    "Heart_Left_Ventricle",
    "Kidney_Cortex",
    "Kidney_Medulla",
    "Liver",
    "Lung",
    "Minor_Salivary_Gland",
    "Muscle_Skeletal",
    "Nerve_Tibial",
    "Ovary",
    "Pancreas",
    "Pituitary",
    "Prostate",
    "Skin_Not_Sun_Exposed_Suprapubic",
    "Skin_Sun_Exposed_Lower_leg",
    "Small_Intestine_Terminal_Ileum",
    "Spleen",
    "Stomach",
    "Testis",
    "Thyroid",
    "Uterus",
    "Vagina",
    "Whole_Blood",
)

GTEX_V8_TISSUE_SET = frozenset(GTEX_V8_TISSUES)

# Organs where degradation is wanted (disease) vs. where it is a liability (tox),
# per therapeutic area. Tox organs are the dose-limiting ones for systemic
# degraders: marrow/blood, myocardium, liver, CNS.
TA_ORGAN_MAP: dict[str, dict[str, object]] = {
    "Oncology": {
        "disease": (
            "Lung",
            "Breast_Mammary_Tissue",
            "Colon_Transverse",
            "Colon_Sigmoid",
            "Pancreas",
            "Prostate",
            "Ovary",
            "Stomach",
        ),
        "tox": ("Whole_Blood", "Heart_Left_Ventricle", "Liver"),
        "tox_label": "Blood/Heart/Liver",
    },
    "Autoimmune_Inflammation": {
        "disease": (
            "Spleen",
            "Whole_Blood",
            "Cells_EBV-transformed_lymphocytes",
            "Small_Intestine_Terminal_Ileum",
            "Colon_Transverse",
        ),
        "tox": ("Heart_Left_Ventricle", "Liver", "Brain_Cortex"),
        "tox_label": "Heart/Liver/Brain",
    },
    "CNS_Neurodegeneration": {
        "disease": (
            "Brain_Cortex",
            "Brain_Frontal_Cortex_BA9",
            "Brain_Substantia_nigra",
            "Brain_Hippocampus",
            "Brain_Anterior_cingulate_cortex_BA24",
        ),
        "tox": ("Whole_Blood", "Liver", "Heart_Left_Ventricle"),
        "tox_label": "Blood/Liver/Heart",
    },
    "Cardiovascular": {
        "disease": (
            "Artery_Aorta",
            "Artery_Coronary",
            "Heart_Left_Ventricle",
            "Heart_Atrial_Appendage",
        ),
        "tox": ("Whole_Blood", "Brain_Cortex", "Kidney_Cortex", "Liver"),
        "tox_label": "Blood/Brain/Kidney/Liver",
    },
    "MASH_Metabolic": {
        "disease": ("Liver",),
        "tox": ("Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Whole_Blood", "Brain_Cortex"),
        "tox_label": "Heart/Blood/Brain",
    },
}

# Therapeutic areas whose disease organ is the liver, i.e. the only ones where an
# ASGR1-routed hepatic LYTAC/MoDE-A delivers the drug to the diseased organ.
# Pairing ASGR1 with a cardiac or neuronal target is an organ mismatch: the
# degrader concentrates where the target is not.
HEPATIC_DISEASE_TAS = frozenset({"MASH_Metabolic"})


class TissueVocabularyError(ValueError):
    """A tissue name is not a GTEx v8 tissueSiteDetailId."""


def validate_tissue_map(organ_map: dict[str, dict[str, object]] | None = None) -> None:
    """Raise if any organ map references a tissue GTEx v8 does not define."""
    organ_map = TA_ORGAN_MAP if organ_map is None else organ_map
    bad: list[str] = []
    for ta, cfg in organ_map.items():
        for role in ("disease", "tox"):
            for tissue in cfg[role]:  # type: ignore[index]
                if tissue not in GTEX_V8_TISSUE_SET:
                    bad.append(f"{ta}.{role}: {tissue!r}")
    if bad:
        raise TissueVocabularyError(
            "Unknown GTEx v8 tissueSiteDetailId(s): " + "; ".join(bad)
        )


validate_tissue_map()
