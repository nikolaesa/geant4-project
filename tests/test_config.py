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
        assert materials[run["material"]].get("perovskite_active") is True
    assert {run["material"] for run in campaign["runs"]} == {"MAPbI3", "FAPbI3", "CsPbI3", "TRIPLE_CATION"}
    assert campaign["environment_mode"] == "van_allen_energy_grid"


def test_active_campaign_uses_exact_ae9_ap9_energy_grids():
    campaign = read_json(ROOT / "config/campaigns/material_screening.json")
    protons = [0.1,0.2,0.4,0.6,0.8,1,2,4,6,8,10,15,20,30,50,60,80,100,150,200,300,400,700,1200,2000]
    electrons = [0.04,0.07,0.1,0.25,0.5,0.75,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7,8.5,10]
    assert {tuple(run["energies_MeV"]) for run in campaign["runs"] if run["particle"] == "proton"} == {tuple(protons)}
    assert {tuple(run["energies_MeV"]) for run in campaign["runs"] if run["particle"] == "electron"} == {tuple(electrons)}


def test_final_device_campaign_covers_devices_and_both_charged_particles():
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]
    campaign = read_json(ROOT / "config/campaigns/final_device_response_gated.json")
    assert {run["particle"] for run in campaign["runs"]} == {"proton", "electron"}
    for run in campaign["runs"]:
        assert run["device_id"] in devices
        if "material" in run:
            assert run["material"] in materials
            assert sum(layer["name"] == run.get("material_layer", "absorber") for layer in devices[run["device_id"]]["layers"]) == 1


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


def test_assumed_material_densities_have_ranges_or_explicit_unknown_status():
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    for name, material in materials.items():
        if not material.get("density_assumed"):
            continue
        if "density_range_g_cm3" in material:
            low, high = material["density_range_g_cm3"]
            assert low <= material["density_g_cm3"] <= high, name
        else:
            assert "unknown" in material.get("density_range_status", "").lower(), name


def test_cai_4t_contains_both_active_absorbers_and_marks_unknowns():
    device = read_json(ROOT / "config/devices/devices.json")["devices"]["perovskite_sb2se3_4t_cai"]
    layers = {layer["name"]: layer for layer in device["layers"]}
    assert layers["perovskite_top"]["material"] == "FA0.85MA0.15PbI3"
    assert layers["Sb2Se3_bottom"]["material"] == "Sb2Se3"
    for layer in device["layers"]:
        if layer.get("assumed"):
            assert len(layer.get("range_nm", [])) == 2
