"""Routing must follow the pathogenic species, not the bulk protein."""

from __future__ import annotations

import mine_tpd_targets as mine
from degradome_atlas import seeds, species


def locs(*names) -> list[dict]:
    return [{"location": n} for n in names]


def modality(location_names, tmap=None, prefer_etpd=False, symbol=""):
    return mine.parse_subcellular_modality(
        locs(*location_names), tmap or {}, prefer_etpd, symbol
    )[0]


# --- a tractability bucket must not outrank the location -------------------

def test_a_binder_does_not_make_a_secreted_protein_a_ups_target():
    """The branch read `if is_intracellular or pr_any`, where pr_any is true for
    any PROTAC bucket including "Small Molecule Binder" -- which nearly every
    target has. Whether a modality is feasible says nothing about location."""
    with_binder = {("PR", "Small Molecule Binder"): True}
    assert modality(["Secreted"], with_binder).startswith("eTPD")


# --- which side of the membrane --------------------------------------------

def test_an_inner_leaflet_kinase_is_not_an_etpd_target():
    """Treating a bare "Cell membrane" as extracellular made SRC, LCK, KRAS and
    BTK look like eTPD candidates. They are cytosolic kinases on the inner
    leaflet and no antibody reaches them."""
    for loc in ("Cell membrane ; Lipid-anchor ; Cytoplasmic side",
                "Cell membrane ; Peripheral membrane protein"):
        assert modality([loc, "Cytosol"]) == "UPS (PROTAC / Molecular Glue)"


def test_a_gpi_anchor_is_on_the_outer_leaflet():
    """GPI anchors face outwards, unlike myristoyl or farnesyl anchors."""
    assert modality(
        ["Apical cell membrane ; Lipid-anchor, GPI- anchor"], prefer_etpd=True
    ).startswith("eTPD")


def test_a_single_pass_receptor_presents_an_ectodomain():
    assert modality(
        ["Cell membrane ; Single-pass type I membrane protein"], prefer_etpd=True
    ).startswith("eTPD")


# --- the curated species outranks the annotation ---------------------------

def test_notch3_routes_to_etpd_despite_a_nuclear_annotation():
    """NOTCH3's annotation is correct -- it is a receptor whose intracellular
    domain goes to the nucleus. In CADASIL the species to clear is neither: it
    is the shed ectodomain aggregated in the vascular basement membrane."""
    assert species.route_for("NOTCH3") == species.ROUTE_ETPD
    assert modality(
        ["Cell membrane ; Single-pass type I membrane protein", "Nucleoplasm",
         "Nucleus", "Plasma membrane"],
        {("PR", "Small Molecule Binder"): True},
        symbol="NOTCH3",
    ).startswith("eTPD")


def test_pcsk9_routes_to_etpd():
    """The canonical secreted target, with an approved antibody and a published
    GalNAc LYTAC, was being routed to a cytosolic E3."""
    assert modality(
        ["Cell surface", "Cytoplasm", "Endoplasmic reticulum", "Secreted"],
        symbol="PCSK9",
    ).startswith("eTPD")


def test_htt_stays_on_the_ups_route():
    """Curation is not a licence to move everything: huntingtin aggregates are
    intracellular and the UPS route was already right."""
    assert species.route_for("HTT") == species.ROUTE_UPS
    assert modality(["Cytoplasm", "Cytosol"], symbol="HTT").startswith("UPS")


def test_every_curated_entry_carries_its_evidence():
    for symbol, entry in species.PATHOGENIC_SPECIES.items():
        assert entry["route"] in (species.ROUTE_UPS, species.ROUTE_ETPD), symbol
        assert entry["species"].strip(), symbol
        assert entry["evidence"].strip(), symbol
        assert species.species_note(symbol).endswith("]"), symbol


# --- mixed annotations are counted, not silently defaulted -----------------

def test_a_mixed_annotation_is_marked_not_silently_routed():
    """55 of 170 targets were annotated in both kinds of compartment and all 55
    went to the UPS without a word."""
    m = modality(
        ["Cell membrane ; Single-pass type I membrane protein", "Cytosol"],
        symbol="SOMERECEPTOR",
    )
    assert m.startswith("UPS")
    assert "species uncurated" in m


def test_an_uncurated_marker_still_reads_as_ups_downstream():
    """Every consumer tests startswith("eTPD"), so the marker must not flip a
    row's routing by accident."""
    from degradome_atlas import scoring

    m = modality(["Cell membrane ; Single-pass type I membrane protein", "Cytosol"])
    assert not scoring.is_etpd(m)


# --- correcting a modality must not delete the target ----------------------

def test_a_curated_target_is_protected_from_the_cap():
    """Re-routing NOTCH3 and IL18 changed their degradability score and dropped
    them out of the atlas the first time the species layer ran."""
    assert "NOTCH3" in seeds.protected_from_cap()
    pool, _ = seeds.select_pool(
        [{"symbol": "NOTCH3", "degradability": 0.0}]
        + [{"symbol": f"X{i}", "degradability": 1.0} for i in range(40)],
        seed_symbols=[],
        discovered_cap=3,
        protected=seeds.protected_from_cap(),
    )
    assert "NOTCH3" in {c["symbol"] for c in pool}


def test_protection_does_not_pull_a_target_into_an_area_it_was_not_found_in():
    """Adding the curated symbols to the per-area seed set made the pipeline
    fetch them for every area: NOTCH3 appeared in all five and MAPT turned up
    in MASH with a negative window."""
    pool, report = seeds.select_pool(
        [{"symbol": "OTHER", "degradability": 0.5}],
        seed_symbols=[],
        protected=seeds.protected_from_cap(),
    )
    assert {c["symbol"] for c in pool} == {"OTHER"}
    assert report["seeds_missing"] == 0
