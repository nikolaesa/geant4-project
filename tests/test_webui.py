import io
from pathlib import Path

import pytest

from pvspace import webui
from pvspace.webui import (
    PAGE,
    Jobs,
    _read_outcome_frame,
    _outcome_markers,
    _roadmap_html,
    _track_rendering_info,
    _track_sample,
    build_run_config,
    options,
)


def _payload(**overrides):
    payload = {
        "particle": "proton", "structure": "screen_triple", "energy_MeV": 1.0,
        "fluence_cm2": 1e12, "coverglass_um": 150, "events": 100000,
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


def test_webui_records_documented_physics_list_and_rejects_unknown_one():
    config, request = build_run_config(_payload(physics_list="FTFP_BERT_EMZ"))
    assert config["physics_list"] == "FTFP_BERT_EMZ"
    assert request["physics_list"] == "FTFP_BERT_EMZ"
    assert {item["id"] for item in options()["physics_lists"]} == {
        "QGSP_BIC_AllHP", "QGSP_BIC_AllHP_EM0", "Shielding_EMZ", "FTFP_BERT_EMZ"}
    with pytest.raises(ValueError, match="Недопустимый physics list"):
        build_run_config(_payload(physics_list="imaginary_list"))


def test_webui_disables_preview_step_acceleration_for_public_full_runs():
    config, _ = build_run_config(_payload(adaptive_step_by_depth_bin=True))
    assert config["adaptive_step_by_depth_bin"] is False


def test_served_form_sends_selected_physics_without_hidden_adaptive_control(monkeypatch):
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
    handler.path = "/"
    handler.wfile = io.BytesIO()
    handler.send_response = lambda *args: None
    handler.send_header = lambda *args: None
    handler.end_headers = lambda: None
    handler.do_GET()
    page = handler.wfile.getvalue().decode("utf-8")
    assert 'id="physics"' in page
    assert "adaptive_step_by_depth_bin:false,physics_list:el('physics').value" in page
    assert "el('adaptive').checked" not in page


def test_webui_exposes_only_active_perovskite_screening_materials():
    ids = {item["id"] for item in options()["structures"]}
    assert {"screen_mapbi3", "screen_fapbi3", "screen_cspbi3", "screen_triple"}.issubset(ids)
    assert not any("sb2" in item for item in ids)


@pytest.mark.parametrize("structure, material", [("screen_fasni3", "FASnI3"), ("screen_mapbbr3", "MAPbBr3")])
def test_new_perovskite_screens_have_sourced_composition_and_no_fictitious_dpa(structure, material):
    config, request = build_run_config(_payload(structure=structure, coverglass_um=0))
    assert config["layers"] == [{"name": "absorber", "material": material, "thickness_nm": 500}]
    assert request["layers"][0]["density_g_cm3"] > 0
    assert material not in webui.read_json(webui.ROOT / "data/reference/threshold_displacement_energies.json")["materials"]


def test_webui_rejects_extra_coverglass_for_tandem():
    with pytest.raises(ValueError, match="входной стеклянный слой"):
        build_run_config(_payload(structure="tandem", coverglass_um=50, max_step_nm=1000))


def test_webui_keeps_perovskite_si_tandem_separate():
    config, request = build_run_config(_payload(structure="tandem", coverglass_um=0, max_step_nm=1000))
    assert config["study_scope"] == "perovskite_si_tandem"
    assert "отдельно" in request["structure"]


def test_webui_restricts_electron_energy():
    with pytest.raises(ValueError, match="energy_MeV"):
        build_run_config(_payload(particle="electron", energy_MeV=20))


def test_webui_builds_explicit_fe56_ion_in_experimental_mode():
    config, request = build_run_config(_payload(
        particle="ion", energy_MeV=1000, events=100000, threads=6,
        ion={"Z": 26, "A": 56, "charge_e": 26, "excitation_MeV": 0},
    ))
    assert config["particle"] == {"name": "ion", "energy_MeV": 1000.0, "direction": [0, 0, 1],
                                  "Z": 26, "A": 56, "charge_e": 26, "excitation_MeV": 0.0}
    assert request["particle_status_ru"].startswith("экспериментальный")
    assert options()["limits"]["threads"]["max"] == 6
    assert options()["limits"]["coverglass_um"] == [0, 75, 150, 300]


def test_webui_builds_custom_structure_snapshot():
    custom = {"id": "testcell", "name_ru": "Тестовая структура", "source": "test",
              "layers": [{"name": "absorber", "material": "MAPbI3", "thickness_nm": 500, "role": "поглотитель"}]}
    config, request = build_run_config(_payload(structure="custom", custom_structure=custom, events=100000, threads=6))
    assert [layer["name"] for layer in config["layers"]] == ["coverglass", "absorber"]
    assert request["structure"] == "Тестовая структура"


def test_webui_options_contain_explanations_and_geometry_preview():
    triple = next(item for item in options()["structures"] if item["id"] == "screen_triple")
    assert "ABX₃" in triple["description_ru"]
    assert triple["layers"][0]["material"] == "TRIPLE_CATION"


def test_webui_explains_primary_only_and_cascade_niel_separately():
    assert "Diagnostic NIEL, первичная частица" in PAGE
    assert "NIEL всего каскада" in PAGE
    assert "primary_niel_diagnostic_MeV" in PAGE


def test_webui_links_large_russian_technical_manual():
    assert 'href="/manual"' in PAGE
    manual = Path(__file__).parents[1] / "docs" / "technical-manual-ru.html"
    text = manual.read_text(encoding="utf-8")
    assert 'lang="ru"' in text
    assert "Что именно является объектом сравнения" in text
    assert "Полная ионизирующая доза TID" in text
    assert "протоны" in text and "электроны" in text


def test_webui_exposes_automatic_history_ranking_without_claiming_pce():
    assert "compactRanking" in PAGE
    assert "АВТОМАТИЧЕСКОЕ СРАВНЕНИЕ С ИСТОРИЕЙ" in PAGE
    ranking = Path(__file__).parents[1] / "docs" / "ranking-ru.html"
    text = ranking.read_text(encoding="utf-8")
    assert "COMPARISON ENGINE" in text
    assert "Разные физические величины не смешиваются" in text
    assert "остаточному КПД" in text


def test_webui_exposes_separate_user_guide_and_system_design_documents():
    root = Path(__file__).parents[1]
    assert 'href="/guide"' in PAGE
    assert 'href="/system-design"' in PAGE
    guide = (root / "docs" / "user-guide-ru.html").read_text(encoding="utf-8")
    design = (root / "docs" / "system-design-ru.html").read_text(encoding="utf-8")
    assert 'lang="ru"' in guide and "Быстрый запуск в браузере" in guide
    assert 'lang="ru"' in design and "Цепочка данных" in design


def test_webui_renders_and_links_russian_validation_roadmap():
    assert 'href="/roadmap"' in PAGE
    assert 'href="/lang-pilot"' in PAGE
    assert 'href="/parameters"' in PAGE
    assert 'href="/diploma-report"' in PAGE
    rendered = _roadmap_html("# Заголовок\n\n- пункт\n\n| A | B |\n|---|---|\n| 1 | 2 |")
    assert "<h1>Заголовок</h1>" in rendered
    assert "<li>пункт</li>" in rendered
    assert "<table>" in rendered


def test_outcome_markers_include_every_stopped_and_reflected_primary(tmp_path):
    (tmp_path / "transport_nt_outcomes.csv").write_text(
        "# metadata\n"
        "0,остановился,0.0,10.0,20.0,35.0\n"
        "1,прошёл,1.0,0.0,0.0,500.0\n"
        "2,отразился,0.5,-100.0,50.0,-1000.0\n"
        "3,остановился,0.0,30.0,40.0,45.0\n",
        encoding="utf-8",
    )
    markers = _outcome_markers(tmp_path)
    assert [item["event"] for item in markers["stopped"]] == [0, 3]
    assert markers["stopped"][0]["depth_nm"] == 35.0
    assert [item["event"] for item in markers["reflected"]] == [2]


def test_outcome_reader_accepts_both_legacy_and_event_statistics_formats(tmp_path):
    (tmp_path / "transport_nt_outcomes_legacy.csv").write_text(
        "0,прошёл,1,0,0,500\n", encoding="utf-8"
    )
    (tmp_path / "transport_nt_outcomes_new.csv").write_text(
        "1,остановился,0,1,2,300,310,0.05,300,2,0.004\n", encoding="utf-8"
    )
    frame = _read_outcome_frame(tmp_path).sort_values("event")
    assert list(frame["event"]) == [0, 1]
    assert frame.loc[frame["event"] == 1, "primary_path_nm"].iloc[0] == 310
    assert frame.loc[frame["event"] == 1, "escaped_kinetic_energy_MeV"].iloc[0] == 0.004
    assert frame.loc[frame["event"] == 0, "primary_path_nm"].isna().all()


def test_cancel_all_stops_running_and_invalidates_queue():
    class FakeProcess:
        def __init__(self):
            self.terminated = False

        def poll(self):
            return 0 if self.terminated else None

        def terminate(self):
            self.terminated = True

        def wait(self, timeout=None):
            return 0

    jobs = Jobs(Path("/bin/true"))
    process = FakeProcess()
    jobs.items = {
        "queued": {"status": "в очереди", "cancel_requested": False},
        "running": {"status": "моделирование Geant4", "cancel_requested": False},
        "ready": {"status": "готово", "cancel_requested": False},
    }
    jobs.processes = {"running": process}
    result = jobs.cancel_all()
    assert result == {"cancelled": 2, "queued": 1, "running": 1}
    assert process.terminated is True
    assert jobs.items["queued"]["status"] == "отменено"
    assert jobs.items["running"]["status"] == "отменено"
    assert jobs.items["ready"]["status"] == "готово"
    assert 'id="cancel-all"' in PAGE


def test_track_sample_represents_every_secondary_under_global_budget(tmp_path):
    (tmp_path / "run.json").write_text('{"track_sample_events": 1}', encoding="utf-8")
    (tmp_path / "transport_nt_outcomes.csv").write_text(
        "# metadata\n0,прошёл,1.0,0.0,0.0,500.0\n", encoding="utf-8"
    )
    rows = []
    for track_id, point_count in [(1, 100), (2, 20), (3, 20), (4, 20), (5, 20), (6, 20)]:
        particle = "proton" if track_id == 1 else "e-"
        for index in range(point_count):
            depth = index * 5.0
            rows.append(
                f"0,{track_id},0,absorber,{particle},{depth},1,0.001,0,0,0.001,1,0.999,{index},{track_id}"
            )
    (tmp_path / "transport_nt_steps.csv").write_text(
        "# metadata\n" + "\n".join(rows) + "\n", encoding="utf-8"
    )

    tracks = _track_sample(
        tmp_path, point_budget=50, max_primary_points=20, max_secondary_points=10
    )
    info = _track_rendering_info(tracks, tmp_path)

    assert [track["track"] for track in tracks] == [1, 2, 3, 4, 5, 6]
    assert all(track["rendered_points"] >= 2 for track in tracks if track["track"] != 1)
    assert info["secondary_tracks"] == 5
    assert info["raw_points"] == 200
    assert info["rendered_points"] <= 50
    assert info["selected_outcome"] == "прошёл"
    assert info["all_secondary_tracks_represented"] is True
    assert "drawSecondaryTracksBatch" in PAGE
