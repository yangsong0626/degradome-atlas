"""Where the species you have to clear actually is.

A degrader does not remove "a protein". It removes a particular population of
that protein, in a particular compartment, reachable by a particular route. The
atlas used to pick that route from UniProt's ``subcellularLocations``, which
lists everywhere the protein has ever been observed. Two things went wrong.

**1. A tractability bucket outranked the location.** The branch read
``if is_intracellular or pr_any: return "UPS"``, where ``pr_any`` is true when
any PROTAC tractability bucket is set -- "Small Molecule Binder" among them,
which nearly every target has. So a secreted protein with a binder was routed to
a cytosolic E3 because it had a binder. Feasibility of a modality is not
evidence about where the protein is.

**2. Every mixed-location protein went to the UPS.** 55 of 170 atlas targets are
annotated in both an intracellular and a membrane or secreted compartment, and
all 55 were routed to the UPS -- not one to eTPD. Eight of them carry an
explicit "Secreted" annotation: ACE, APOC3, IL18, LGALS3, LOXL2, MET, PCSK9 and
SNCA. PCSK9 is the canonical secreted target, with an approved antibody and a
published GalNAc LYTAC, and the atlas sent it to a cytosolic E3.

The worked case is NOTCH3. Its annotation reads "Cell membrane | Nucleoplasm |
Nucleus | Plasma membrane" -- all correct: it is a receptor, and its
intracellular domain does go to the nucleus after cleavage. But in CADASIL the
species to clear is neither of those. It is the shed ectodomain, aggregated into
granular osmiophilic material in the vascular basement membrane around smooth
muscle cells. No cytosolic E3 reaches it.

So routing is curated here, from the disease, with a citation -- and everything
not curated is counted, never silently defaulted.
"""

from __future__ import annotations

from collections.abc import Mapping

ROUTE_UPS = "UPS"
ROUTE_ETPD = "eTPD"

#: Where the disease-relevant population of each protein sits, and therefore
#: which route can reach it. Only entries that have been read out of the primary
#: literature belong here. Anything absent is reported as uncurated, not guessed.
#:
#: ``route``    -- which degradation route can physically reach the species.
#: ``species``  -- what you are actually clearing.
#: ``evidence`` -- where that was established.
PATHOGENIC_SPECIES: Mapping[str, dict[str, str]] = {
    "NOTCH3": {
        "route": ROUTE_ETPD,
        "species": "shed ectodomain aggregated as granular osmiophilic material "
                   "in the vascular basement membrane (CADASIL)",
        "evidence": "PubMed 19069156; immunogold EM doi:10.1111/nan.12248, which "
                    "also shows the extracellular chaperone clusterin does not "
                    "engage GOM although it does engage vascular amyloid-beta",
    },
    "PCSK9": {
        "route": ROUTE_ETPD,
        "species": "secreted circulating PCSK9 acting on cell-surface LDLR",
        "evidence": "GalNAc-conjugated LYTAC doi:10.1021/acschembio.6c00029",
    },
    "APOC3": {
        "route": ROUTE_ETPD,
        "species": "secreted circulating apolipoprotein C-III on triglyceride-rich "
                   "lipoproteins",
        "evidence": "UniProt Secreted; the approved agents against it "
                    "(olezarsen, volanesorsen) lower the circulating pool",
    },
    "LGALS3": {
        "route": ROUTE_ETPD,
        "species": "secreted galectin-3 in the extracellular matrix",
        "evidence": "UniProt Secreted; extracellular lattice formation is the "
                    "fibrotic mechanism",
    },
    "LOXL2": {
        "route": ROUTE_ETPD,
        "species": "secreted lysyl oxidase homolog 2 crosslinking extracellular "
                   "collagen",
        "evidence": "UniProt Secreted; the substrate is extracellular collagen, so "
                    "the catalytically relevant pool is outside the cell",
    },
    "IL18": {
        "route": ROUTE_ETPD,
        "species": "secreted mature IL-18 signalling at IL18R on other cells",
        "evidence": "UniProt Secreted; the pro-form is cytosolic but the signalling "
                    "species is released",
    },
    "HTT": {
        "route": ROUTE_UPS,
        "species": "intracellular polyglutamine-expanded huntingtin aggregates",
        "evidence": "UniProt Cytoplasm/Cytosol; inclusion bodies are intracellular, "
                    "so the UPS route the atlas already assigns is correct",
    },
    "MAPT": {
        "route": ROUTE_UPS,
        "species": "intracellular hyperphosphorylated tau (neurofibrillary tangles)",
        "evidence": "UniProt Cytoplasm; extracellular tau propagation exists but the "
                    "bulk pathogenic load is intracellular",
    },
}

#: Targets whose annotation is mixed and whose pathogenic species has NOT been
#: established from the literature. They keep the location-derived route, and the
#: pipeline prints how many there are, so the gap stays visible.
UNCURATED_NOTE = (
    "mixed intracellular/extracellular annotation, pathogenic species not curated"
)


def route_for(symbol: str) -> str | None:
    """The degradation route that can reach this target's pathogenic species."""
    entry = PATHOGENIC_SPECIES.get(symbol)
    return entry["route"] if entry else None


def species_note(symbol: str) -> str:
    """What is being cleared, and where that was established."""
    entry = PATHOGENIC_SPECIES.get(symbol)
    if not entry:
        return ""
    return f"{entry['species']} [{entry['evidence']}]"


def is_curated(symbol: str) -> bool:
    return symbol in PATHOGENIC_SPECIES
