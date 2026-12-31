"""Biological guardrails: genes where degradation phenocopies human disease.

Targeted protein degradation removes protein. For a gene whose human
loss-of-function phenotype *is* the disease, a degrader reproduces the
pathogenic allele. These genes must not be ranked as opportunities, however
strong their disease association score.

Two mechanisms, deliberately separate:

``HARD_EXCLUDE``
    Curated genes with a dominant or recessive human LOF phenotype, each with
    the phenotype named so a reviewer can disagree with a specific entry rather
    than with an opaque blocklist.

``lof_constraint_flag``
    A generalisable rule over gnomAD LOF observed/expected. It flags, it does not
    exclude: strong LOF intolerance is evidence that losing the protein is
    costly, but many validated oncology targets are also constrained. A flag
    means "the direction of effect is load-bearing here, verify it", and applies
    a bounded penalty rather than a veto.
"""

from __future__ import annotations

import re

# ---------------------------------------------------------------------------
# Tumour suppressors and DNA-repair LOF drivers
# ---------------------------------------------------------------------------
TUMOUR_SUPPRESSORS: frozenset[str] = frozenset({
    "TP53", "BRCA1", "BRCA2", "RB1", "PTEN", "APC", "VHL", "ATM", "CHEK2", "PALB2",
    "CDKN2A", "NF1", "NF2", "MLH1", "MSH2", "MSH6", "PMS2", "STK11", "SMAD4", "BAP1",
    "FBXW7", "ARID1A", "SMARCA4", "KMT2D", "KMT2C", "CREBBP", "EP300", "MEN1", "WT1",
    "TSC1", "TSC2", "CDH1", "MUTYH", "RAD51C", "RAD51D", "BRIP1", "BARD1", "NBN",
    "POLD1", "POLE", "SDHB", "SDHD", "SDHA", "FH", "FLCN", "DICER1", "SUFU", "PTCH1",
    "TET2", "DNMT3A", "ASXL1", "RUNX1", "CEBPA", "GATA3", "STAG2", "BCOR", "PHF6",
    "SETD2", "PBRM1", "KDM6A", "CIC", "FUBP1", "ATRX", "DAXX", "SMARCB1", "KEAP1",
    "CUL3", "CASP8", "CYLD", "TNFAIP3", "FAT1", "NOTCH1", "MSH3", "FANCA", "FANCC",
    "FANCD2", "MAP3K1", "PIK3R1", "RAD51B", "BLM", "CBL",
})

# ---------------------------------------------------------------------------
# Mendelian LOF outside oncology: gene -> phenotype produced by losing it
# ---------------------------------------------------------------------------
MENDELIAN_LOF: dict[str, str] = {
    "SPAST": "Hereditary spastic paraplegia 4 (haploinsufficiency)",
    "ATP13A2": "Kufor-Rakeb syndrome / juvenile parkinsonism",
    "POLR3A": "Hypomyelinating leukodystrophy 7",
    "ABCD1": "X-linked adrenoleukodystrophy",
    "EIF2B5": "Vanishing white matter disease",
    "MPZ": "Charcot-Marie-Tooth 1B",
    "OPA1": "Autosomal dominant optic atrophy",
    "GBA1": "Gaucher disease; LOF raises Parkinson risk",
    "PRKN": "Autosomal recessive juvenile parkinsonism",
    "PINK1": "Autosomal recessive early-onset parkinsonism",
    "GRN": "Frontotemporal dementia (progranulin haploinsufficiency)",
    "SMN1": "Spinal muscular atrophy",
    "FXN": "Friedreich ataxia",
    "ACVRL1": "Hereditary haemorrhagic telangiectasia 2",
    "ENG": "Hereditary haemorrhagic telangiectasia 1",
    "SERPING1": "Hereditary angioedema (C1 inhibitor deficiency)",
    "TTN": "Dilated cardiomyopathy (truncating variants)",
    "DES": "Desminopathy / dilated cardiomyopathy",
    "LMNA": "Laminopathies, dilated cardiomyopathy with conduction disease",
    "MYBPC3": "Hypertrophic cardiomyopathy (haploinsufficiency)",
    "LDLR": "Familial hypercholesterolaemia",
    "APOB": "Familial hypobetalipoproteinaemia (biallelic LOF)",
    "ATP2C1": "Hailey-Hailey disease",
    "AIRE": "APECED / autoimmune polyendocrinopathy",
    "FOXP3": "IPEX syndrome",
    "CTLA4": "CTLA4 haploinsufficiency immune dysregulation",
    "IL2RA": "IL2RA deficiency, early-onset autoimmunity",
}

# ---------------------------------------------------------------------------
# Channelopathies and transporters whose LOF allele is the human disease.
#
# These were the gap found in the v3 ranking: four of them were ranked inside
# the Cardiovascular and CNS top 20, three inside the top 15, because the
# therapeutic-window term rewarded them for a hepatic ASGR1 pairing. Degrading
# hERG is the mechanism of acquired long-QT; degrading Kir2.1 reproduces
# Andersen-Tawil.
# ---------------------------------------------------------------------------
CHANNELOPATHY_LOF: dict[str, str] = {
    "KCNH2": "Long QT syndrome 2 / drug-induced torsades (hERG, Kv11.1)",
    "KCNQ1": "Long QT syndrome 1 / Jervell and Lange-Nielsen",
    "SCN5A": "Brugada syndrome, cardiac conduction disease (LOF allele)",
    "KCNJ2": "Andersen-Tawil syndrome (Kir2.1 LOF)",
    "ATP1A2": "Familial hemiplegic migraine 2",
    "ATP1A3": "Alternating hemiplegia of childhood, rapid-onset dystonia-parkinsonism",
    "CACNA1A": "Episodic ataxia 2, spinocerebellar ataxia 6",
    "KCNQ2": "Developmental and epileptic encephalopathy, benign familial neonatal epilepsy",
    "KCNQ4": "DFNA2 autosomal dominant hearing loss",
    "SLC6A3": "Dopamine transporter deficiency syndrome (infantile parkinsonism-dystonia)",
    "KCND3": "Spinocerebellar ataxia 19/22 (Kv4.3 LOF)",
}

HARD_EXCLUDE: dict[str, str] = {
    **{g: "Canonical tumour suppressor / DNA-repair LOF driver" for g in TUMOUR_SUPPRESSORS},
    **MENDELIAN_LOF,
    **CHANNELOPATHY_LOF,
}

# Gene-family annotation artefacts: HLA haplotypes, immunoglobulin and T-cell
# receptor segments, olfactory receptors, keratins, ribosomal proteins. These
# surface in association scans as mapping artefacts, not as targets.
#
# Matched by anchored pattern, not by bare prefix. A bare prefix list is too
# greedy to be safe here: "OR" removes ORAI1 (CRAC channel) and ORMDL3 (the
# asthma GWAS locus), "TRA" removes TRAF6 and TRAP1, "RPS" removes RPS6KB1 and
# "RPL" would remove nothing it should -- all of them druggable targets that the
# prefix rule deleted before they could be scored.
ARTEFACT_PATTERNS: tuple[str, ...] = (
    r"^HLA-[A-Z0-9]+$",          # HLA-A, HLA-DRB1
    r"^IG[HKL][VDJC]",           # IGHV3-23, IGKC, IGLV1-44
    r"^IGH[GAEMD]\d*$",          # IGHG1, IGHM
    r"^TR[ABGD][VDJC]\d",        # TRBV19, TRAC-like segments
    r"^OR\d+[A-Z]\d*$",          # OR4F5, OR2T11 (olfactory receptors)
    r"^KRT\d+[A-Z]*$",           # KRT1, KRT5
    r"^KRTAP\d",                 # keratin-associated proteins
    r"^RP[LS]\d+[A-Z]?\d?$",      # RPL13, RPL13A, RPS4Y1 -- but not RPS6KB1
    r"^MT-",                     # mitochondrial genome
)

_ARTEFACT_RE = re.compile("|".join(ARTEFACT_PATTERNS))

# gnomAD LOF observed/expected below this is strong LOF intolerance.
LOF_CONSTRAINT_FLAG_THRESHOLD = 0.35
# Bounded penalty applied to S_DoI for a flagged, non-GOF-validated target.
LOF_CONSTRAINT_PENALTY = 0.10

GOF_VALIDATED_DIRECTIONS: frozenset[str] = frozenset({
    "Aligned (Validated GOF/Scaffold/Degradation)",
})


def exclusion_reason(symbol: str) -> str | None:
    """Why this gene must not be ranked, or ``None`` if it may be."""
    if symbol in HARD_EXCLUDE:
        return HARD_EXCLUDE[symbol]
    if _ARTEFACT_RE.match(symbol):
        return "Gene-family annotation artefact (HLA/IG/TR/olfactory/keratin/ribosomal)"
    return None


def is_excluded(symbol: str) -> bool:
    return exclusion_reason(symbol) is not None


def lof_constraint_flag(lof_oe: float | None, direction_of_effect: str = "") -> bool:
    """True when LOF intolerance makes the direction of effect load-bearing.

    Targets with validated gain-of-function or scaffolding biology are not
    flagged: their disease allele is excess activity, so removing protein is the
    intended direction regardless of population constraint.
    """
    if lof_oe is None:
        return False
    try:
        oe = float(lof_oe)
    except (TypeError, ValueError):
        return False
    if direction_of_effect in GOF_VALIDATED_DIRECTIONS:
        return False
    return oe < LOF_CONSTRAINT_FLAG_THRESHOLD


def lof_constraint_penalty(lof_oe: float | None, direction_of_effect: str = "") -> float:
    return LOF_CONSTRAINT_PENALTY if lof_constraint_flag(lof_oe, direction_of_effect) else 0.0
