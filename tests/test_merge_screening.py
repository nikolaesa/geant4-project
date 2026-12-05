from pathlib import Path

import pandas as pd
import pytest

from pvspace.io import read_json, write_json
from pvspace.merge_screening import NEW, OLD, SEEDS, _sha256, merge
from pvspace.repeat_campaign import AGGREGATE_METRICS

ROOT = Path(__file__).resolve().parents[1]


def _fixture(tmp_path):
    old_registry = ROOT / "data/reference/materials_1mev_20runs_snapshot.json"
    new_registry = ROOT / "config/materials/materials.json"
    materials = read_json(new_registry)["materials"]
    cohorts = []
    for label, names, registry in (("old", OLD, old_registry), ("new", NEW, new_registry)):
        directory = tmp_path / label
        directory.mkdir()
        write_json(directory / "campaign_manifest.json", {"status": "completed"})
        rows = []
        for material in names:
            for seed in SEEDS:
                run = directory / material / str(seed)
                run.mkdir(parents=True)
                manifest = {"particle": "proton", "energy_MeV": 1.0, "seed": seed, "events": 100000,
                    "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1.0, "max_step_nm": 1.0,
                    "diagnostic_niel": False, "recoil_recording": True, "angular_distribution": "normal",
                    "metadata": {"fluence_cm-2": 1e12, "coverglass_um": 0.0},
                    "layers": [{"material": material, "thickness_nm": 500.0, "density_g_cm3": materials[material]["density_g_cm3"]}],
                    "source_checksums": {"materials_file": {"sha256": _sha256(registry)}},
                    "binary": {"sha256": "same-binary"}, "geant4_version": "same-version", "data_environment": {"G4LEDATA": "same"}}
                write_json(run / "manifest.json", manifest)
                row = {"material": material, "seed": seed, "energy_MeV": 1.0, "events": 100000,
                       "fluence_cm-2": 1e12, "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1.0,
                       "max_step_nm": 1.0, "run_dir": str(run), "dpa_calculation_mode": "NRT",
                       "dpa_status_ru": "недостаточно данных о E_d" if material in NEW else "первичные смещения"}
                row.update({metric: 1.0 for metric in AGGREGATE_METRICS})
                rows.append(row)
        pd.DataFrame(rows).to_csv(directory / "replicates.csv", index=False)
        cohorts.append(directory)
    return *cohorts, new_registry, old_registry


def test_merge_uses_three_old_seeds_and_preserves_originals(tmp_path):
    old, new, registry, snapshot = _fixture(tmp_path)
    original = (old / "replicates.csv").read_bytes()
    output = tmp_path / "combined"
    merge(old, new, output, registry, snapshot)
    assert len(pd.read_csv(output / "replicates.csv")) == 15
    assert len(pd.read_csv(output / "aggregate.csv")) == 5
    assert (old / "replicates.csv").read_bytes() == original
    assert read_json(output / "campaign_manifest.json")["status"] == "completed"
    with pytest.raises(ValueError, match="уже существует"):
        merge(old, new, output, registry, snapshot)


def test_merge_rejects_changed_engine_before_creating_output(tmp_path):
    old, new, registry, snapshot = _fixture(tmp_path)
    path = new / NEW[0] / str(SEEDS[0]) / "manifest.json"
    manifest = read_json(path)
    manifest["binary"]["sha256"] = "different-binary"
    write_json(path, manifest)
    output = tmp_path / "combined"
    with pytest.raises(ValueError, match="Различаются"):
        merge(old, new, output, registry, snapshot)
    assert not output.exists()
