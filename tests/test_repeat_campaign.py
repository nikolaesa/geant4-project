from pathlib import Path

import pandas as pd
import pytest

from pvspace.io import read_json
from pvspace.io import write_json
from pvspace.repeat_campaign import _cases, _replicate_row, _validate_campaign, aggregate_replicates, build_rankings


ROOT = Path(__file__).resolve().parents[1]


def _replicates() -> pd.DataFrame:
    rows = []
    for material, base, status in (
        ("MAPbI3", 1.0, "первичные атомные смещения ожидаются"),
        ("FAPbI3", 2.0, "первичные атомные смещения ожидаются"),
        ("TRIPLE_CATION", 0.5, "неполная NRT-оценка: отсутствуют E_d для части состава"),
    ):
        for replicate, seed in enumerate((101, 202, 303, 404, 505), start=1):
            value = base + 0.1 * (replicate - 3)
            rows.append({
                "material": material, "energy_MeV": 1.0, "seed": seed,
                "replicate": replicate, "events": 100000, "fluence_cm-2": 1e12,
                "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1.0,
                "max_step_nm": 1.0, "dpa_calculation_mode": "континуальная NRT-оценка из transport NIEL",
                "dpa_status_ru": status,
                "edep_MeV_per_primary": value,
                "edep_ionizing_MeV_per_primary": value,
                "niel_diagnostic_MeV_per_primary": 0.0,
                "niel_transport_MeV_per_primary": value,
                "tid_Gy": value, "ddd_diagnostic_MeV_g": 0.0,
                "ddd_transport_MeV_g": value,
                "dpa_min": value * 0.8, "dpa_central": value,
                "dpa_max": value * 1.2, "pka_per_primary": 0.01,
                "dpa_explicit_pka_central": value * 0.5,
            })
    return pd.DataFrame(rows)


def test_fixed_campaign_contains_exactly_eighty_prescribed_runs():
    campaign = read_json(ROOT / "config/campaigns/perovskite_multiseed_4x4x5.json")
    cases = _cases(campaign)
    assert len(cases) == 80
    assert campaign["materials"] == ["MAPbI3", "FAPbI3", "CsPbI3", "TRIPLE_CATION"]
    assert campaign["energies_MeV"] == [0.1, 1.0, 10.0, 100.0]
    assert campaign["seeds"] == [101, 202, 303, 404, 505]
    assert campaign["events_per_seed"] == 100000
    assert campaign["absorber_thickness_nm"] == 500
    assert campaign["coverglass_um"] == 0
    assert campaign["production_cut_nm"] == campaign["max_step_nm"] == 1


def test_aggregate_uses_between_seed_sample_sd_and_student_interval():
    aggregate = aggregate_replicates(_replicates())
    row = aggregate[aggregate["material"] == "MAPbI3"].iloc[0]
    # Values [0.8, 0.9, 1.0, 1.1, 1.2] have sample SD sqrt(0.025).
    expected_sd = 0.025 ** 0.5
    expected_half_width = 2.776445105 * expected_sd / (5 ** 0.5)
    assert row["seed_count"] == 5
    assert row["dpa_central_seed_sd"] == pytest.approx(expected_sd)
    assert row["dpa_central_ci95_low"] == pytest.approx(1.0 - expected_half_width)
    assert row["dpa_central_ci95_high"] == pytest.approx(1.0 + expected_half_width)


def test_incomplete_triple_cation_is_excluded_only_from_dpa_ranking():
    rankings = build_rankings(aggregate_replicates(_replicates()))
    triple_dpa = rankings[(rankings["material"] == "TRIPLE_CATION") &
                          (rankings["metric"] == "dpa_central")].iloc[0]
    triple_niel = rankings[(rankings["material"] == "TRIPLE_CATION") &
                           (rankings["metric"] == "niel_transport_MeV_per_primary")].iloc[0]
    assert pd.isna(triple_dpa["central_rank"])
    assert "исключён" in triple_dpa["status_ru"]
    assert triple_niel["central_rank"] == 1


@pytest.mark.parametrize("particle", ["proton", "electron"])
def test_missing_thresholds_and_electron_are_not_given_fake_displacements(tmp_path, particle):
    materials_file = ROOT / "config/materials/materials.json"
    write_json(tmp_path / "manifest.json", {
        "name": "fixture", "particle": particle, "energy_MeV": 1.0, "events": 100,
        "layers": [{"name": "absorber", "material": "FASnI3", "density_g_cm3": 3.566, "thickness_nm": 500}],
        "source_checksums": {"materials_file": {"path": str(materials_file)}},
    })
    pd.DataFrame([{"layer_name": "absorber", "edep_MeV": 2.0,
                   "edep_ionizing_MeV": 1.9, "niel_transport_MeV": 0.1,
                   "niel_diagnostic_MeV": 0.1}]).to_csv(tmp_path / "layer_summary.csv", index=False)
    row = _replicate_row(tmp_path, {"material": "FASnI3", "energy_MeV": 1, "seed": 101, "replicate": 1},
                         1e12, ROOT / "data/reference/threshold_displacement_energies.json")
    assert pd.isna(row["dpa_central"])
    assert pd.isna(row["dpa_explicit_pka_central"])
    assert pd.isna(row["pka_count"])
    assert row["tid_Gy"] > 0
    if particle == "electron":
        assert pd.isna(row["ddd_transport_MeV_g"])
        assert "электронная" in row["dpa_status_ru"]


def test_electron_damage_scorer_is_not_promoted_to_a_ranking():
    reps = _replicates()
    reps["particle"] = "electron"
    rankings = build_rankings(aggregate_replicates(reps))
    for metric in ("dpa_central", "niel_transport_MeV_per_primary", "ddd_transport_MeV_g"):
        selected = rankings[rankings["metric"] == metric]
        assert selected["central_rank"].isna().all()
    assert rankings.loc[rankings["metric"] == "tid_Gy", "central_rank"].notna().all()


def test_pending_belt_campaigns_are_36_new_runs_without_triple_cation():
    paths = ["belt_screen_proton_0p1mev_5x3.json", "belt_screen_proton_1mev_new_2x3.json",
             "belt_screen_electron_1mev_5x3.json"]
    campaigns = [read_json(ROOT / "config/campaigns" / path) for path in paths]
    assert sum(len(_cases(campaign)) for campaign in campaigns) == 36
    assert all("TRIPLE_CATION" not in campaign["materials"] for campaign in campaigns)
    assert {campaign["particle"] for campaign in campaigns} == {"proton", "electron"}
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    for campaign in campaigns:
        assert campaign["status"] == "blocked_pending_material_evidence"
        with pytest.raises(SystemExit, match="источники параметров"):
            _validate_campaign(campaign, materials)
