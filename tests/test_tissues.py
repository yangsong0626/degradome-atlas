"""Tissue vocabulary contract."""

from __future__ import annotations

import pytest

from degradome_atlas import tissues


def test_gtex_v8_has_54_tissues():
    assert len(tissues.GTEX_V8_TISSUES) == 54
    assert len(tissues.GTEX_V8_TISSUE_SET) == 54


def test_shipped_organ_maps_use_real_tissue_ids():
    tissues.validate_tissue_map()


def test_a_typo_in_an_organ_map_fails_at_import_time():
    """The v3 pipeline carried Open Targets labels ('heart - left ventricle')
    in keyword lists matched against GTEx ids ('Heart_Left_Ventricle'), so the
    lists matched nothing and nothing complained."""
    with pytest.raises(tissues.TissueVocabularyError) as excinfo:
        tissues.validate_tissue_map(
            {"Bogus": {"disease": ("heart - left ventricle",), "tox": ("Liver",), "tox_label": "x"}}
        )
    assert "heart - left ventricle" in str(excinfo.value)


@pytest.mark.parametrize("ta", sorted(tissues.TA_ORGAN_MAP))
def test_disease_and_tox_organs_do_not_overlap(ta):
    cfg = tissues.TA_ORGAN_MAP[ta]
    overlap = set(cfg["disease"]) & set(cfg["tox"])
    assert not overlap, f"{ta}: {overlap} is scored as both the target organ and a liability"


@pytest.mark.parametrize("ta", sorted(tissues.TA_ORGAN_MAP))
def test_every_area_declares_both_organ_sets(ta):
    cfg = tissues.TA_ORGAN_MAP[ta]
    assert cfg["disease"] and cfg["tox"] and cfg["tox_label"]


def test_only_liver_disease_areas_may_use_hepatic_receptors():
    for ta in tissues.HEPATIC_DISEASE_TAS:
        assert "Liver" in tissues.TA_ORGAN_MAP[ta]["disease"]
    for ta, cfg in tissues.TA_ORGAN_MAP.items():
        if "Liver" in cfg["disease"] and ta not in tissues.HEPATIC_DISEASE_TAS:
            raise AssertionError(f"{ta} treats liver as the diseased organ but is not hepatic")
