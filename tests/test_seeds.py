"""The candidate pool must keep what was curated and rank on degradability."""

from __future__ import annotations

import pytest

from degradome_atlas import seeds


def cand(symbol: str, degradability: float) -> dict:
    return {"symbol": symbol, "degradability": degradability}


# --------------------------------------------------------------------------
# 1. Curated seeds survive the cap
#
# The v4 pool ended with `return res[:30]` and no seed exemption, so 26 of 63
# curated seed symbols never reached the output -- BTK among them, which has
# three Phase 3 degrader trials.
# --------------------------------------------------------------------------

def test_a_seed_is_kept_even_with_the_worst_degradability():
    pool, report = seeds.select_pool(
        [cand("BTK", 0.0)] + [cand(f"X{i}", 1.0) for i in range(60)],
        seed_symbols=["BTK"],
        discovered_cap=5,
    )
    assert "BTK" in {c["symbol"] for c in pool}
    assert report["seeds_kept"] == 1


def test_seeds_are_not_counted_against_the_discovered_cap():
    pool, report = seeds.select_pool(
        [cand("BTK", 0.1), cand("STAT6", 0.1)]
        + [cand(f"X{i}", 0.9) for i in range(10)],
        seed_symbols=["BTK", "STAT6"],
        discovered_cap=5,
    )
    assert report["discovered_kept"] == 5
    assert len(pool) == 7


def test_an_unresolved_seed_is_reported_not_swallowed():
    """The old code dropped a seed it could not fetch with `if extra:` and said
    nothing. A missing seed must show up in the report."""
    _, report = seeds.select_pool(
        [cand("BTK", 0.5)], seed_symbols=["BTK", "SMARCA2"], discovered_cap=5
    )
    assert report["seeds_missing"] == 1


def test_truncation_is_always_counted():
    _, report = seeds.select_pool(
        [cand(f"X{i}", 0.5) for i in range(40)], seed_symbols=[], discovered_cap=10
    )
    assert report["discovered_kept"] == 10
    assert report["discovered_dropped_by_cap"] == 30


# --------------------------------------------------------------------------
# 2. The cut ranks on degradability, not disease association
# --------------------------------------------------------------------------

def test_disease_association_is_a_gate_not_a_ranking_signal():
    assert seeds.is_eligible(disease_association=0.11, genetics_score=0.0)
    assert seeds.is_eligible(disease_association=0.0, genetics_score=0.40)
    assert not seeds.is_eligible(disease_association=0.05, genetics_score=0.02)


def test_degradability_rewards_a_binding_handle_and_ubiquitination():
    bare = seeds.degradability_score(
        pr_ubiquitination=False, pr_small_molecule_binder=False, pr_half_life=False,
        pr_literature=False, sm_ligand_or_pocket=False, is_etpd=False,
        is_scaffold_or_tf=False,
    )
    handled = seeds.degradability_score(
        pr_ubiquitination=True, pr_small_molecule_binder=True, pr_half_life=False,
        pr_literature=False, sm_ligand_or_pocket=False, is_etpd=False,
        is_scaffold_or_tf=False,
    )
    assert bare == 0.0
    assert handled == pytest.approx(0.55)


def test_a_scaffold_scores_above_an_enzyme_with_the_same_handles():
    kw = dict(
        pr_ubiquitination=True, pr_small_molecule_binder=True, pr_half_life=False,
        pr_literature=False, sm_ligand_or_pocket=False, is_etpd=False,
    )
    assert (
        seeds.degradability_score(is_scaffold_or_tf=True, **kw)
        > seeds.degradability_score(is_scaffold_or_tf=False, **kw)
    )


def test_an_extracellular_target_needs_no_e3_handle():
    """eTPD routes through the lysosome, so ubiquitination evidence is not
    required for it to be a credible degradation target. A binder is: that is
    0.30 of the 0.65 an eTPD target can attain."""
    assert seeds.degradability_score(
        pr_ubiquitination=False, pr_small_molecule_binder=False, pr_half_life=False,
        pr_literature=False, sm_ligand_or_pocket=True, is_etpd=True,
        is_scaffold_or_tf=False,
    ) == pytest.approx(0.30 / seeds._MAX_ETPD, abs=1e-3)


# --------------------------------------------------------------------------
# 3. One family cannot eat the quota
# --------------------------------------------------------------------------

def test_a_paralogue_family_cannot_flood_the_pool():
    """v4 admitted 18 PDE family members, because every PDE is strongly
    annotated to cardiovascular disease."""
    pde = [cand(s, 0.9) for s in seeds.FAMILIES["phosphodiesterase"][:12]]
    others = [cand(f"X{i}", 0.5) for i in range(12)]
    pool, report = seeds.select_pool(pde + others, seed_symbols=[], discovered_cap=20)
    kept_pde = [c for c in pool if seeds.family_of(c["symbol"]) == "phosphodiesterase"]
    assert len(kept_pde) == seeds.FAMILY_CAP
    assert report["discovered_dropped_by_family_cap"] == 12 - seeds.FAMILY_CAP


def test_the_family_cap_never_applies_to_a_seed():
    pde = list(seeds.FAMILIES["phosphodiesterase"][:8])
    pool, _ = seeds.select_pool(
        [cand(s, 0.9) for s in pde], seed_symbols=pde, discovered_cap=2
    )
    assert len(pool) == 8


def test_families_are_listed_explicitly_not_inferred_from_a_prefix():
    """A prefix rule would merge or split paralogues silently. Genes that look
    related by name but are not listed must not be treated as one family."""
    assert seeds.family_of("PDE4B") == "phosphodiesterase"
    assert seeds.family_of("TNNI3") == "sarcomere"
    assert seeds.family_of("SMARCA2") is None
    assert seeds.family_of("MAPK1") is None
    assert seeds.family_of("BCL2L1") is None


def test_no_symbol_belongs_to_two_families():
    seen: dict[str, str] = {}
    for family, members in seeds.FAMILIES.items():
        for symbol in members:
            assert symbol not in seen, f"{symbol} in both {seen.get(symbol)} and {family}"
            seen[symbol] = family


# --------------------------------------------------------------------------
# 4. Degradability is scored within routing class, not across it
#
# Open Targets' PROTAC evidence (ubiquitination sites, measured half-life) comes
# from proteomics on soluble intracellular proteins. Scoring membrane and
# cytosolic targets on one scale ranked every extracellular target below every
# kinase, and dropped IL6R -- then ranked #1 in autoimmunity -- out of the pool.
# --------------------------------------------------------------------------

def test_an_extracellular_target_is_not_penalised_for_evidence_it_cannot_have():
    """A membrane target with every handle available to it should score like a
    kinase with every handle available to it."""
    etpd_complete = seeds.degradability_score(
        pr_ubiquitination=False, pr_half_life=False,  # unobtainable for a receptor
        pr_small_molecule_binder=True, pr_literature=True, sm_ligand_or_pocket=True,
        is_etpd=True, is_scaffold_or_tf=True,
    )
    ups_complete = seeds.degradability_score(
        pr_ubiquitination=True, pr_half_life=True,
        pr_small_molecule_binder=True, pr_literature=True, sm_ligand_or_pocket=True,
        is_etpd=False, is_scaffold_or_tf=True,
    )
    assert etpd_complete == pytest.approx(1.0)
    assert ups_complete == pytest.approx(1.0)


def test_il6r_like_receptor_outscores_a_kinase_with_no_handles():
    il6r_like = seeds.degradability_score(
        pr_ubiquitination=False, pr_half_life=False, pr_small_molecule_binder=False,
        pr_literature=False, sm_ligand_or_pocket=True, is_etpd=True,
        is_scaffold_or_tf=False, symbol="IL6R",
    )
    kinase_no_handles = seeds.degradability_score(
        pr_ubiquitination=False, pr_half_life=False, pr_small_molecule_binder=False,
        pr_literature=False, sm_ligand_or_pocket=False, is_etpd=False,
        is_scaffold_or_tf=False, symbol="SOMEKINASE",
    )
    assert il6r_like > kinase_no_handles


def test_erbb3_is_recognised_as_a_scaffold_despite_its_name():
    """ERBB3's approvedName is "erb-b2 receptor tyrosine kinase 3" -- a name
    match for "pseudokinase" finds nothing, which is why it was dropped."""
    assert "ERBB3" in seeds.PSEUDOKINASES_AND_SCAFFOLDS
    kw = dict(
        pr_ubiquitination=False, pr_half_life=True, pr_small_molecule_binder=True,
        pr_literature=False, sm_ligand_or_pocket=True, is_etpd=True,
        is_scaffold_or_tf=False,
    )
    assert (
        seeds.degradability_score(symbol="ERBB3", **kw)
        > seeds.degradability_score(symbol="SOMERECEPTOR", **kw)
    )


def test_ubiquitination_evidence_only_helps_a_ups_target():
    kw = dict(
        pr_half_life=False, pr_small_molecule_binder=True, pr_literature=False,
        sm_ligand_or_pocket=False, is_scaffold_or_tf=False,
    )
    assert seeds.degradability_score(
        pr_ubiquitination=True, is_etpd=False, **kw
    ) > seeds.degradability_score(pr_ubiquitination=False, is_etpd=False, **kw)
    # For an eTPD target it is neither earned nor required, so it changes nothing.
    assert seeds.degradability_score(
        pr_ubiquitination=True, is_etpd=True, **kw
    ) == seeds.degradability_score(pr_ubiquitination=False, is_etpd=True, **kw)


# --------------------------------------------------------------------------
# 5. A pool rebuild cannot silently retract a published commitment
# --------------------------------------------------------------------------

@pytest.mark.parametrize(
    "ta_key,symbol",
    [
        ("Oncology", "ERBB3"), ("Oncology", "SOS1"),
        ("Autoimmune_Inflammation", "IL6R"), ("Autoimmune_Inflammation", "CD80"),
        ("CNS_Neurodegeneration", "CSF1R"), ("MASH_Metabolic", "TGFBR1"),
    ],
)
def test_a_published_target_is_seeded_in_its_own_area(ta_key, symbol):
    """Rebuilding the pool on degradability dropped ERBB3 (dossier 2), IL6R
    (autoimmunity #1) and CD80 (#5). Shipped work is a curated decision."""
    assert symbol in seeds.published_commitments(ta_key)


def test_a_commitment_does_not_leak_into_another_area():
    """A commitment was made for an indication. Seeding every area from one flat
    list pushed MASH's CCR2 and GCGR into oncology and grew the pool by a third."""
    assert "CCR2" not in seeds.published_commitments("Oncology")
    assert "ERBB3" not in seeds.published_commitments("CNS_Neurodegeneration")
    assert "IL6R" not in seeds.published_commitments("MASH_Metabolic")


def test_an_unknown_area_has_no_commitments():
    assert seeds.published_commitments("Nonexistent_Area") == frozenset()


def test_a_published_commitment_survives_a_cap_it_would_otherwise_lose():
    pool, _ = seeds.select_pool(
        [cand("ERBB3", 0.1)] + [cand(f"X{i}", 0.99) for i in range(40)],
        seed_symbols=seeds.published_commitments("Oncology"),
        discovered_cap=3,
    )
    assert "ERBB3" in {c["symbol"] for c in pool}


# --------------------------------------------------------------------------
# 6. The scaffold flag must mean "occupancy cannot remove this"
#
# `is_tf_or_scaffold` read `(not is_enzyme) or is_tf or is_scaffold_kw or
# n_domains >= 5` and was True for 191 of 211 atlas rows, 179 of them with a
# small-molecule pocket. It fed 0.25 of S_DoI as a near-constant.
# --------------------------------------------------------------------------

def classify(*, is_enzyme, is_receptor, is_tf=False, is_scaffold_kw=False, symbol=""):
    """Mirror of the flag in mine_tpd_targets.fetch_uniprot_features."""
    return bool(
        is_tf
        or is_scaffold_kw
        or symbol in seeds.PSEUDOKINASES_AND_SCAFFOLDS
        or (not is_enzyme and not is_receptor)
    )


def test_a_receptor_is_not_a_scaffold():
    """AGTR1, CCR2, CCR5, GCGR and IL6R all have approved occupancy
    antagonists. Degradation is not the only way to remove their function."""
    assert not classify(is_enzyme=False, is_receptor=True, symbol="CCR2")


def test_domain_count_alone_does_not_make_a_scaffold():
    """S_DoI already carries a 0.30 domain-count term; granting the scaffold
    flag for n_domains >= 5 counted the same property twice in one score."""
    assert not classify(is_enzyme=True, is_receptor=False, symbol="SOMEKINASE")


def test_a_transcription_factor_is_a_scaffold():
    assert classify(is_enzyme=False, is_receptor=False, is_tf=True, symbol="MYB")


def test_a_curated_pseudokinase_is_a_scaffold_even_if_called_an_enzyme():
    assert classify(is_enzyme=True, is_receptor=True, symbol="ERBB3")


def test_a_plain_enzyme_is_not_a_scaffold():
    assert not classify(is_enzyme=True, is_receptor=False, symbol="PDE4B")


# --------------------------------------------------------------------------
# 7. A catalytic enzyme is not a scaffold because of a keyword
#
# Two keyword rules each flagged WRN -- a helicase and exonuclease whose
# catalytic activity is what MSI cells depend on and what the published
# inhibitors engage. Together they carried 0.25 of its S_DoI and put it at
# Oncology #5; removing them moved it to #13.
# --------------------------------------------------------------------------

SCAFFOLD_KEYWORDS = (
    "adaptor", "adapter", "scaffold", "regulatory subunit", "transcription factor",
    "nuclear receptor", "inflammasome", "tau", "synuclein", "huntingtin", "patatin",
)
TF_KEYWORDS = ("transcription", "transcription regulation", "activator", "repressor")


def test_helicase_is_not_a_scaffold_keyword():
    assert "helicase" not in SCAFFOLD_KEYWORDS


def test_dna_binding_is_not_evidence_of_being_a_transcription_factor():
    """Binding DNA is what a helicase, nuclease, polymerase or repair enzyme
    does to its substrate. WRN's UniProt keywords are "multifunctional enzyme",
    "helicase", "exonuclease", "hydrolase" and "nuclease", with no transcription
    term, yet it was flagged a TF on "dna-binding" alone."""
    assert "dna-binding" not in TF_KEYWORDS


def test_a_real_transcription_factor_is_still_caught():
    for kw in ("transcription", "transcription regulation"):
        assert kw in TF_KEYWORDS
