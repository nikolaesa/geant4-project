import json
from pathlib import Path

import pytest

from pvspace.io import read_json, validate_spectrum_rows


ROOT = Path(__file__).resolve().parents[1]


def test_material_formulas_have_positive_density_and_mass_fractions():
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    assert materials
    for material in materials.values():
        assert material["density_g_cm3"] > 0
        assert all(float(value) > 0 for value in material["atoms"].values())


def test_device_layers_are_known_and_positive():
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]
    for device in devices.values():
        assert device["layers"]
        for layer in device["layers"]:
            assert layer["material"] in materials
            assert layer["thickness_nm"] > 0


def test_campaign_materials_are_known():
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    campaign = read_json(ROOT / "config/campaigns/material_screening.json")
    for run in campaign["runs"]:
        assert run["material"] in materials
        assert run["energies_MeV"] == sorted(run["energies_MeV"])


def test_spectrum_validation_rejects_negative_flux():
    rows = [{"particle": "proton", "energy_MeV": "1", "flux_omni_cm-2_s-1_MeV-1": "-1", "percentile": "50"}]
    with pytest.raises(ValueError):
        validate_spectrum_rows(rows)


def test_fluence_campaign_has_no_orbit_or_temperature_model():
    campaign = read_json(ROOT / "config/campaigns/van_allen_benchmark.json")
    assert campaign["fluence_cm-2"] == [1e10, 1e11, 1e12, 1e13, 1e14]
    assert "proton_energies_MeV" in campaign
    assert "electron_energies_MeV" in campaign
    assert "mission" not in campaign


def test_orbital_campaign_is_deprecated():
    campaign = read_json(ROOT / "config/campaigns/molniya.json")
    assert campaign["status"] == "deprecated"
