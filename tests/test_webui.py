from pathlib import Path

import pytest

from pvspace.webui import PAGE, build_run_config, options


def _payload(**overrides):
    payload = {
        "particle": "proton", "structure": "screen_triple", "energy_MeV": 1.0,
        "fluence_cm2": 1e12, "coverglass_um": 150, "events": 100,
        "threads": 1, "max_step_nm": 10,
    }
    payload.update(overrides)
    return payload


def test_webui_builds_screening_stack_with_coverglass():
    config, request = build_run_config(_payload())
    assert [layer["material"] for layer in config["layers"]] == ["SiO2_NIST", "TRIPLE_CATION"]
    assert config["layers"][0]["thickness_nm"] == 150000
    assert request["threads"] == 1
    assert config["track_sample_events"] == 1
    assert config["adaptive_step_by_depth_bin"] is False


def test_webui_allows_explicit_preview_step_acceleration_only():
    config, _ = build_run_config(_payload(adaptive_step_by_depth_bin=True))
    assert config["adaptive_step_by_depth_bin"] is True


def test_webui_changes_antimony_absorber_and_thickness():
    config, _ = build_run_config(_payload(structure="antimony_sb2sse", coverglass_um=0))
    absorber = next(layer for layer in config["layers"] if layer["name"] == "absorber")
    assert absorber == {"name": "absorber", "material": "Sb2SSe_MID", "thickness_nm": 300}


def test_webui_rejects_extra_coverglass_for_tandem():
    with pytest.raises(ValueError, match="кварцевый"):
        build_run_config(_payload(structure="tandem", coverglass_um=50, max_step_nm=1000))


def test_webui_restricts_electron_energy():
    with pytest.raises(ValueError, match="energy_MeV"):
        build_run_config(_payload(particle="electron", energy_MeV=20))


def test_webui_options_contain_explanations_and_geometry_preview():
    triple = next(item for item in options()["structures"] if item["id"] == "screen_triple")
    assert "ABX₃" in triple["description_ru"]
    assert triple["layers"][0]["material"] == "TRIPLE_CATION"


def test_webui_links_large_russian_technical_manual():
    assert 'href="/manual"' in PAGE
    manual = Path(__file__).parents[1] / "docs" / "technical-manual-ru.html"
    text = manual.read_text(encoding="utf-8")
    assert 'lang="ru"' in text
    assert "Аудит запуска 313a5fe37899" in text
    assert "Формула TID" in text
