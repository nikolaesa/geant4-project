import argparse
import json
from pathlib import Path
import re

import pandas as pd
import pytest

from pvspace.cli import cmd_fluence
from pvspace.comparison import compatibility, compare, rank_against_history, signature
from pvspace.silicon_niel import MODE, generate
from pvspace.webui import build_run_config

ROOT = Path(__file__).resolve().parents[1]


def payload(**kwargs):
    base = {"particle": "proton", "structure": "screen_si_control", "energy_MeV": 10.,
            "fluence_cm2": 1e12, "coverglass_um": 0, "events": 100000,
            "threads": 1, "max_step_nm": 10, "silicon_niel_mode": MODE}
    base.update(kwargs)
    return base


def test_ui_gate_material_particle_energy_and_cover():
    config, request = build_run_config(payload())
    assert config["study_scope"] == "silicon_control"
    assert config["silicon_niel_mode"] == request["silicon_niel_mode"] == MODE
    assert config["layers"][0]["material"] == "Si"
    with pytest.raises(ValueError, match="чистого кремния"):
        build_run_config(payload(structure="screen_mapbi3"))
    with pytest.raises(ValueError, match="чистого кремния"):
        build_run_config(payload(coverglass_um=75))
    with pytest.raises(ValueError, match="протоны"):
        build_run_config(payload(particle="electron"))
    with pytest.raises(ValueError, match="0,05–10"):
        build_run_config(payload(energy_MeV=11.))


def test_silicon_control_matches_published_run_schema():
    jsonschema = pytest.importorskip("jsonschema")
    config, _ = build_run_config(payload())
    schema = json.loads((ROOT / "config/schema/run.schema.json").read_text())
    jsonschema.validate(config, schema)
    bad = {**config, "study_scope": "perovskite_material"}
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(bad, schema)


def test_new_mode_and_legacy_not_silently_comparable():
    config, _ = build_run_config(payload())
    old = {**config, "silicon_niel_mode": "disabled"}
    verdict = compatibility(signature(config), signature(old))
    assert verdict["category"] == "conditional"
    assert "silicon_niel_mode" in verdict["differences"]


def test_silicon_cannot_be_manually_ranked_or_color_compared(tmp_path):
    config, _ = build_run_config(payload())
    (tmp_path / "run.json").write_text(json.dumps(config))
    write_fixture(tmp_path)
    result = rank_against_history("si", tmp_path, [])
    assert result["headline_metric"] is None
    assert "исключён" in result["conclusion_ru"]
    comparison = compare([("si1", tmp_path), ("si2", tmp_path)])
    assert not comparison["compatible"]
    assert "Кремниевый контроль исключён" in comparison["reason_ru"]


def write_fixture(root, unsupported=0):
    manifest = {"name": "test", "particle": "proton", "events": 2, "energy_MeV": 10,
                "silicon_niel_mode": MODE,
                "layers": [{"name": "silicon_control", "material": "Si", "density_g_cm3": 2., "thickness_nm": 500}]}
    (root / "manifest.json").write_text(json.dumps(manifest))
    (root / "transport_nt_silicon_niel.csv").write_text(
        f"#test\n0,silicon_control,2e-6,1e-6,3e-6,{unsupported},2,1e-8,1e-9,2e-8\n")
    (root / "transport_nt_silicon_niel_depth.csv").write_text("#test\n0,silicon_control,250,2e-6,1e-6,0\n")
    return manifest


def test_separate_estimator_normalization_and_covariant_error(tmp_path):
    write_fixture(tmp_path)
    result = generate(tmp_path, 1e12)["layers"][0]
    # areal mass = 10^-4 g/cm2; summed score = 3e-6 MeV / 2 primaries
    assert result["combined_effective_MeV_cm2_g"] == pytest.approx(.015)
    assert result["combined_ddd_MeV_g"] == pytest.approx(.015e12)
    assert result["combined_standard_error_MeV_cm2_g"] == pytest.approx(2e-4)
    assert result["energy_coverage_complete"]


def test_incomplete_energy_domain_returns_null_not_false_zero(tmp_path):
    write_fixture(tmp_path, unsupported=5)
    result = generate(tmp_path, 1e12)["layers"][0]
    assert not result["energy_coverage_complete"]
    assert result["combined_effective_MeV_cm2_g"] is None
    assert result["coulomb_ddd_MeV_g"] is None


def test_legacy_transport_ddd_suppressed_for_new_mode(tmp_path):
    write_fixture(tmp_path)
    pd.DataFrame([{"layer_name": "silicon_control", "edep_MeV": 1,
                   "niel_diagnostic_MeV": 0, "niel_transport_MeV": 0}]).to_csv(tmp_path / "layer_summary.csv", index=False)
    cmd_fluence(argparse.Namespace(response=str(tmp_path), fluence=["1e12"], output=str(tmp_path / "fluence.csv")))
    row = pd.read_csv(tmp_path / "fluence.csv").iloc[0]
    assert pd.isna(row["ddd_transport_MeV_g"])
    assert pd.isna(row["ddd_MeV_g"])


def test_silicon_mode_never_reuses_legacy_transport_for_dpa(tmp_path):
    from pvspace.damage import damage_for_result
    manifest = write_fixture(tmp_path)
    # A misleading material ID must not select the old perovskite thresholds.
    manifest["layers"][0]["material"] = "MAPbI3"
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    result = damage_for_result(tmp_path, ROOT / "data/reference/threshold_displacement_energies.json", [1e12])
    assert pd.isna(result.iloc[0]["dpa_central"])
    assert result.iloc[0]["status_ru"] == "DPA не рассчитана"


def test_mode_does_not_replace_existing_deposit_fields(tmp_path):
    manifest = write_fixture(tmp_path)
    manifest["silicon_niel_mode"] = "disabled"
    (tmp_path / "manifest.json").write_text(json.dumps(manifest))
    assert generate(tmp_path, 1e12) is None
    assert not (tmp_path / "silicon_niel.json").exists()


def test_srniel_hadronic_reference_matches_saved_rounded_sources():
    root = ROOT / "validation/silicon_10mev_20261129"
    pattern = r'<tr><td align="right">([^<]+)</td><td align="right">([^<]+)</td>'
    def table(name):
        return {float(x): float(y) for x, y in re.findall(pattern, (root / name).read_text())}
    coulomb = table("srniel_coulomb_005_10.html")
    total = table("srniel_total_005_10.html")
    reference = json.loads((ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json").read_text())
    assert reference["material"] == "Si" and reference["particle"] == "proton"
    assert reference["displacement_threshold_eV"] == 21
    assert set(coulomb) == set(total) == {row["energy_MeV"] for row in reference["grid"]}
    for row in reference["grid"]:
        e = row["energy_MeV"]
        assert row["hadronic_difference_MeV_cm2_g"] == pytest.approx(total[e] - coulomb[e], abs=1e-12)


def test_report_includes_si_model_without_equating_it_to_deposit(tmp_path):
    from pvspace.cli import cmd_report
    write_fixture(tmp_path)
    generate(tmp_path, 1e12)
    pd.DataFrame([{"layer_name": "silicon_control", "edep_MeV": 1,
                   "niel_diagnostic_MeV": 0, "niel_transport_MeV": 0}]).to_csv(tmp_path / "layer_summary.csv", index=False)
    output = tmp_path / "report.html"
    cmd_report(argparse.Namespace(results=str(tmp_path), output=str(output), language="ru"))
    report = output.read_text()
    assert "Контроль Si: отдельная исследовательская оценка" in report
    assert "адронный — из таблиц SR-NIEL" in report
    assert "их ноль при 10 МэВ не означает нулевое повреждение" in report


def test_science_method_is_available_from_the_served_form(monkeypatch):
    import io
    from pvspace import webui
    handlers = []

    class FakeServer:
        def __init__(self, address, handler):
            handlers.append(handler)
        def serve_forever(self):
            pass
        def server_close(self):
            pass

    monkeypatch.setattr(webui, "ThreadingHTTPServer", FakeServer)
    monkeypatch.setattr(webui, "reindex_existing_runs", lambda: None)
    webui.serve("127.0.0.1", 0, "/bin/true")
    handler = object.__new__(handlers[0])
    handler.wfile = io.BytesIO()
    handler.send_response = lambda *args: None
    handler.send_header = lambda *args: None
    handler.end_headers = lambda: None
    handler.path = "/silicon-niel-method"
    handler.do_GET()
    text = handler.wfile.getvalue().decode("utf-8")
    assert "Исследовательский режим протонного NIEL в кремнии" in text
    assert "не количество или энергия ядерных событий" in text
    assert 'href="/silicon-niel-method"' in webui.PAGE
