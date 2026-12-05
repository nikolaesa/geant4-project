from pathlib import Path

import pytest

from pvspace.damage import AVOGADRO
from pvspace.damage import damage_for_result
from pvspace.damage import nrt_displacements
from pvspace.io import read_json, write_json


ROOT = Path(__file__).resolve().parents[1]


def test_nrt_piecewise_formula_is_explicit_and_monotonic():
    assert nrt_displacements(9.9, 10) == 0
    assert nrt_displacements(10, 10) == 1
    assert nrt_displacements(24.9, 10) == 1
    assert nrt_displacements(25, 10) == 1
    assert nrt_displacements(100, 10) == 4


def test_thresholds_cover_three_single_cation_perovskites_and_mark_triple_br_gap():
    data = read_json(ROOT / "data/reference/threshold_displacement_energies.json")
    assert data["source"]["doi"] == "10.1103/PRXEnergy.4.013006"
    assert {"MAPbI3", "FAPbI3", "CsPbI3"}.issubset(data["materials"])
    assert "Br" in data["materials"]["TRIPLE_CATION"]["incomplete_elements"]


def test_every_registry_parameter_has_units_formula_and_external_source():
    registry = read_json(ROOT / "data/reference/parameter_registry.json")
    for item in registry["parameters"]:
        assert item["units"] and item["formula"] and item["source_url"]
        assert item["geant4"] and item["project"] and item["forbidden"]


def _damage_run(tmp_path: Path, name: str, *, with_recoil: bool) -> Path:
    result = tmp_path / name
    result.mkdir()
    materials = tmp_path / "materials.json"
    write_json(materials, {
        "materials": {
            "MAPbI3": {
                "density_g_cm3": 4.16,
                "atoms": {"C": 1, "H": 6, "N": 1, "Pb": 1, "I": 3},
            }
        }
    })
    write_json(result / "manifest.json", {
        "name": name,
        "particle": "proton",
        "energy_MeV": 1.0,
        "events": 100,
        "layers": [{"name": "absorber", "material": "MAPbI3",
                    "density_g_cm3": 4.16, "thickness_nm": 500}],
        "source_checksums": {"materials_file": {"path": str(materials)}},
    })
    (result / "layer_summary.csv").write_text(
        "layer,layer_name,niel_transport_MeV\n0,absorber,0.01\n",
        encoding="utf-8",
    )
    if with_recoil:
        # Headerless Geant4 recoil ntuple: one iodine PKA with 1 keV cascade energy.
        (result / "transport_nt_recoils.csv").write_text(
            "0,1,0,absorber,I53,53,127,0.001,0.001,250,protonInelastic\n",
            encoding="utf-8",
        )
    return result


def test_continuum_dpa_is_seed_independent_of_explicit_pka_presence(tmp_path):
    without = damage_for_result(
        _damage_run(tmp_path, "without", with_recoil=False),
        ROOT / "data/reference/threshold_displacement_energies.json", [1e12],
    ).iloc[0]
    with_one = damage_for_result(
        _damage_run(tmp_path, "with", with_recoil=True),
        ROOT / "data/reference/threshold_displacement_energies.json", [1e12],
    ).iloc[0]

    assert with_one["dpa_calculation_mode"] == "континуальная NRT-оценка из transport NIEL"
    assert with_one["dpa_central"] == pytest.approx(without["dpa_central"])
    assert without["dpa_explicit_pka_central"] == 0
    assert with_one["dpa_explicit_pka_central"] > 0


def test_continuum_dpa_scales_per_primary_niel_only_once(tmp_path):
    row = damage_for_result(
        _damage_run(tmp_path, "scale", with_recoil=False),
        ROOT / "data/reference/threshold_displacement_energies.json", [1e12],
    ).iloc[0]
    atoms = {"C": 1, "H": 6, "N": 1, "Pb": 1, "I": 3}
    masses = {"C": 12.011, "H": 1.008, "N": 14.007, "Pb": 207.2, "I": 126.90447}
    molar_mass = sum(atoms[symbol] * masses[symbol] for symbol in atoms)
    areal_atoms = 4.16 * 500e-7 / molar_mass * AVOGADRO * sum(atoms.values())
    thresholds = {"C": 11, "H": 11, "N": 11, "Pb": 8, "I": 9}
    niel_per_primary_eV = 0.01 / 100 * 1e6
    displacements_per_primary = sum(
        0.8 * niel_per_primary_eV * multiplicity / sum(atoms.values()) / (2 * thresholds[symbol])
        for symbol, multiplicity in atoms.items()
    )
    expected = displacements_per_primary * 1e12 / areal_atoms
    assert row["dpa_central"] == pytest.approx(expected)
