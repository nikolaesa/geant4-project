import json
from pathlib import Path

from pvspace.comparison import compare, rank_against_history
from pvspace.library import validate_material, validate_structure
from pvspace import history


def test_user_material_and_structure_require_source_and_known_layer():
    material = validate_material({"id": "MyPvk", "name_ru": "Мой перовскит", "density_g_cm3": 4.2,
                                  "atoms": {"Cs": 1, "Pb": 1, "I": 3}, "source": "user measurement",
                                  "provenance": "user_supplied"})
    assert material["atoms"]["Pb"] == 1
    structure = validate_structure({"id": "my_cell", "name_ru": "Моя ячейка", "layers": [
        {"name": "absorber", "material": "MyPvk", "thickness_nm": 500, "role": "поглотитель"}
    ]}, {"MyPvk": material})
    assert structure["front_side"] == "first_layer"


def _run(root: Path, material: str, edep: float, *, energy: float = 1.0,
         fluence: float = 1e12, events: int = 100000,
         dpa: tuple[float, float, float] = (0.1, 0.2, 0.3),
         geant4_version: str = "Geant4 11.4.2",
         dpa_mode: str = "континуальная NRT-оценка") -> None:
    root.mkdir()
    config = {"name": material, "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
              "events": events, "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1, "max_step_nm": 1,
              "damage_model": "nrt_displacement_estimate", "study_scope": "perovskite_material",
              "environment_mode": "van_allen_energy_grid", "angular_distribution": "normal",
              "metadata": {"fluence_cm-2": fluence, "structure_id": "screen_test"},
              "layers": [{"name": "coverglass", "material": "SiO2_NIST", "thickness_nm": 150000},
                         {"name": "absorber", "material": material, "thickness_nm": 500}]}
    (root / "run.json").write_text(json.dumps(config), encoding="utf-8")
    (root / "manifest.json").write_text(json.dumps({
        "evidence_status": "validated", "geant4_version": geant4_version,
        "schema_version": 2, "damage_model": "nrt_displacement_estimate",
        "niel_definition": "transport=GetNonIonizingEnergyDeposit",
    }), encoding="utf-8")
    (root / "layer_summary.csv").write_text(
        "layer_name,edep_MeV,edep_standard_error_MeV,niel_transport_MeV,niel_transport_standard_error_MeV,events\n"
        f"absorber,{edep},{edep / events / 100},{edep / 10},{edep / events / 1000},{events}\n", encoding="utf-8")
    (root / "fluence_response.csv").write_text(
        f"layer_name,fluence_cm-2,areal_density_g_cm-2,tid_Gy,ddd_transport_MeV_g\nabsorber,{fluence},0.0002,1,2\n", encoding="utf-8")
    (root / "damage.csv").write_text(
        f"layer_name,dpa_min,dpa_central,dpa_max,status_ru,dpa_calculation_mode\n"
        f"absorber,{dpa[0]},{dpa[1]},{dpa[2]},ok,{dpa_mode}\n", encoding="utf-8")


def test_comparison_blocks_different_conditions_and_accepts_identical_ones(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _run(a, "MAPbI3", 1.0); _run(b, "FAPbI3", 10.0)
    result = compare([("a", a), ("b", b)])
    assert result["compatible"] is True
    assert result["metrics"]["edep_MeV_per_primary"]["status"]["a"] == "зелёный"
    config = json.loads((b / "run.json").read_text()); config["max_step_nm"] = 2; (b / "run.json").write_text(json.dumps(config))
    assert compare([("a", a), ("b", b)])["compatible"] is False


def test_incomplete_dpa_is_never_colour_ranked(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _run(a, "MAPbI3", 1.0); _run(b, "FAPbI3", 10.0)
    (a / "damage.csv").write_text(
        "layer_name,dpa_min,dpa_central,dpa_max,status_ru\n"
        "absorber,0.01,0.02,0.03,неполная DPA: отсутствует E_d Br\n", encoding="utf-8")
    result = compare([("a", a), ("b", b)])
    assert result["metrics"]["dpa_central"]["status"]["a"] == "серый"


def test_import_does_not_replace_same_history_identifier(tmp_path, monkeypatch):
    monkeypatch.setattr(history, "ROOT", tmp_path)
    monkeypatch.setattr(history, "DB", tmp_path / "results" / "history.sqlite")
    run = tmp_path / "run"; run.mkdir()
    (run / "run.json").write_text("{}", encoding="utf-8")
    archive = history.export_run("demo", run)
    first = history.import_archive(archive.read_bytes())
    second = history.import_archive(archive.read_bytes())
    assert first["id"] == "demo"
    assert second["id"].startswith("imported-demo-")


def test_zip_archive_excludes_step_tracks_unless_explicitly_requested(tmp_path, monkeypatch):
    monkeypatch.setattr(history, "ROOT", tmp_path)
    monkeypatch.setattr(history, "DB", tmp_path / "results" / "history.sqlite")
    run = tmp_path / "run"; run.mkdir()
    (run / "run.json").write_text("{}", encoding="utf-8")
    (run / "layer_summary.csv").write_text("layer_name\nabsorber\n", encoding="utf-8")
    (run / "transport_nt_steps.csv").write_text("many raw points", encoding="utf-8")
    compact = history.export_run("demo", run)
    import zipfile
    with zipfile.ZipFile(compact) as archive:
        assert "transport_nt_steps.csv" not in archive.namelist()
    full = history.export_run("demo", run, include_tracks=True)
    with zipfile.ZipFile(full) as archive:
        assert "transport_nt_steps.csv" in archive.namelist()
    imported = history.import_archive(full.read_bytes())
    assert imported["status"] == "импортировано"
    assert (Path(imported["path"]) / "run.json").exists()


def _catalog(*items: tuple[str, Path, str]) -> list[dict[str, str]]:
    return [{"id": run_id, "run_dir": str(root), "status": status} for run_id, root, status in items]


def test_automatic_ranking_finds_exact_conditional_and_incompatible_runs(tmp_path):
    target, exact, fluence_changed, energy_changed, failed = (
        tmp_path / name for name in ("target", "exact", "fluence", "energy", "failed")
    )
    _run(target, "MAPbI3", 1.0, dpa=(0.10, 0.20, 0.30))
    _run(exact, "FAPbI3", 2.0, dpa=(0.40, 0.50, 0.60))
    _run(fluence_changed, "CsPbI3", 1.5, fluence=1e13)
    _run(energy_changed, "TRIPLE_CATION", 1.5, energy=10.0)
    _run(failed, "MAPbI3", 1.0)

    result = rank_against_history("new", target, _catalog(
        ("new", target, "готово"), ("same", exact, "готово"),
        ("fluence", fluence_changed, "готово"), ("energy", energy_changed, "готово"),
        ("failed", failed, "ошибка"),
    ))

    assert result["counts"] == {"comparable": 1, "conditional": 1, "incompatible": 1}
    assert result["ignored_runs"] == 1
    assert result["headline_metric"] == "dpa_central"
    assert result["rankings"]["dpa_central"]["target"]["rank_min"] == 1
    assert result["rankings"]["dpa_central"]["target"]["rank_max"] == 1


def test_automatic_ranking_reports_uncertain_order_for_overlapping_intervals(tmp_path):
    target, other = tmp_path / "target", tmp_path / "other"
    _run(target, "MAPbI3", 1.0, dpa=(0.10, 0.20, 0.30))
    _run(other, "FAPbI3", 2.0, dpa=(0.25, 0.35, 0.45))
    result = rank_against_history("new", target, _catalog(
        ("new", target, "готово"), ("other", other, "готово"),
    ))
    rank = result["rankings"]["dpa_central"]["target"]
    assert (rank["rank_min"], rank["rank_max"]) == (1, 2)
    assert "точный порядок не утверждается" in result["rankings"]["dpa_central"]["conclusion_ru"]


def test_automatic_ranking_does_not_invent_dpa_or_a_place_without_analog(tmp_path):
    target = tmp_path / "target"
    _run(target, "MAPbI3", 1.0)
    (target / "damage.csv").unlink()
    alone = rank_against_history("new", target, _catalog(("new", target, "готово")))
    assert alone["headline_metric"] is None
    assert alone["rankings"]["dpa_central"]["available"] is False
    assert "место в рейтинге не присваивается" in alone["conclusion_ru"]


def test_model_version_change_is_only_conditionally_comparable(tmp_path):
    target, other = tmp_path / "target", tmp_path / "other"
    _run(target, "MAPbI3", 1.0, geant4_version="Geant4 11.4.2")
    _run(other, "FAPbI3", 2.0, geant4_version="Geant4 11.5.0")
    result = rank_against_history("new", target, _catalog(
        ("new", target, "готово"), ("other", other, "готово"),
    ))
    assert result["counts"]["conditional"] == 1
    assert "версия Geant4" in result["categories"]["conditional"][0]["reason_ru"]


def test_dpa_ranking_never_mixes_explicit_pka_and_continuum_modes(tmp_path):
    target, other = tmp_path / "target", tmp_path / "other"
    _run(target, "CsPbI3", 1.0, dpa_mode="явные PKA из Geant4")
    _run(other, "MAPbI3", 2.0, dpa_mode="континуальная NRT-оценка")
    result = rank_against_history("new", target, _catalog(
        ("new", target, "готово"), ("other", other, "готово"),
    ))
    dpa = result["rankings"]["dpa_central"]
    assert dpa["available"] is False
    assert "тем же режимом расчёта DPA" in dpa["reason_ru"]
    assert dpa["excluded"][0]["reason_ru"] == "другой режим получения DPA"
    assert result["headline_metric"] == "niel_transport_MeV_per_primary"


def test_legacy_continuum_dpa_is_visible_but_never_ranked(tmp_path):
    target, other = tmp_path / "target", tmp_path / "other"
    legacy = "континуальная NRT-оценка из transport NIEL; явный PKA-спектр отсутствует"
    _run(target, "MAPbI3", 1.0, dpa_mode=legacy)
    _run(other, "FAPbI3", 2.0, dpa_mode=legacy)
    result = rank_against_history("new", target, _catalog(
        ("new", target, "готово"), ("other", other, "готово"),
    ))
    assert result["rankings"]["dpa_central"]["available"] is False
    assert all("архивная нормировка" in item["reason_ru"]
               for item in result["rankings"]["dpa_central"]["excluded"])
    assert result["headline_metric"] == "niel_transport_MeV_per_primary"
    assert result["layer_vulnerability"]["metric"] != "dpa_central"
    manual = compare([("new", target), ("other", other)])
    assert manual["rows"][0]["dpa_central"] == 0.2
    assert manual["metrics"]["dpa_central"]["status"] == {"new": "серый", "other": "серый"}


def test_history_persists_normalized_experiment_document(tmp_path, monkeypatch):
    monkeypatch.setattr(history, "ROOT", tmp_path)
    monkeypatch.setattr(history, "DB", tmp_path / "results" / "history.sqlite")
    run = tmp_path / "run"
    _run(run, "CsPbI3", 3.0, dpa=(0.2, 0.3, 0.4))
    config = json.loads((run / "run.json").read_text(encoding="utf-8"))

    history.record("exp-1", run, "готово", config)

    document = json.loads((run / "experiment.json").read_text(encoding="utf-8"))
    assert document["experiment_id"] == "exp-1"
    assert document["irradiation"]["fluence_cm-2"] == 1e12
    absorber = next(layer for layer in document["results"]["layers"] if layer["role"] == "absorber")
    assert absorber["metrics"]["dpa"]["unit"] == "displacements/atom"
    assert absorber["metrics"]["dpa"]["uncertainty"]["type"] == "model_interval"
    saved = history.list_runs()
    assert saved[0]["absorber_material"] == "CsPbI3"
    assert saved[0]["fluence_cm2"] == 1e12
