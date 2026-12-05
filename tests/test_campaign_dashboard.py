import json
from pathlib import Path

import pandas as pd
import pytest

from pvspace.campaign_dashboard import campaign_file, campaign_results
from pvspace.io import write_json


def _campaign(root: Path) -> Path:
    directory = root / "example"
    directory.mkdir()
    write_json(directory / "campaign_progress.json", {"stage_ru": "готово", "completed_runs": 2, "total_runs": 2})
    write_json(directory / "campaign_manifest.json", {"status": "completed", "campaign": {"particle": "proton"},
                                                       "planned_runs": 2, "runs": [{}, {}]})
    pd.DataFrame([{"material": "MAPbI3", "energy_MeV": 1.0, "seed_count": 2,
                   "dpa_central_mean": 0.2, "dpa_complete": True},
                  {"material": "TRIPLE_CATION", "energy_MeV": 1.0, "seed_count": 2,
                   "dpa_central_mean": 0.1, "dpa_complete": False}]).to_csv(directory / "aggregate.csv", index=False)
    pd.DataFrame([{"material": "MAPbI3", "metric": "dpa_central", "value_mean": 0.2, "rank_min": 1},
                  {"material": "TRIPLE_CATION", "metric": "dpa_central", "value_mean": 0.1, "rank_min": None}]).to_csv(directory / "rankings.csv", index=False)
    return directory


def test_campaign_results_expose_saved_values_and_json_safe_missing_ranks(tmp_path):
    _campaign(tmp_path)
    result = campaign_results(tmp_path, "example")
    assert result["available"] is True
    assert result["runs_recorded"] == 2
    assert result["aggregate"][0]["dpa_central_mean"] == pytest.approx(0.2)
    assert result["rankings"][1]["rank_min"] is None
    json.dumps(result, allow_nan=False)


def test_campaign_dashboard_reports_missing_aggregate_and_restricts_file_paths(tmp_path):
    directory = _campaign(tmp_path)
    (directory / "rankings.csv").unlink()
    result = campaign_results(tmp_path, "example")
    assert result["available"] is False
    with pytest.raises(ValueError):
        campaign_file(tmp_path, "../example", "aggregate.csv")
    with pytest.raises(ValueError):
        campaign_file(tmp_path, "example", "../../other.json")
    assert campaign_file(tmp_path, "example", "aggregate.csv") == (directory / "aggregate.csv").resolve()
