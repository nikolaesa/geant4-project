import argparse
import json

import numpy as np
import pandas as pd
import pytest

from pvspace.calibration import bootstrap_predict, classify, fit_log_ddd
from pvspace.cli import cmd_score


def test_fit_requires_three_points():
    with pytest.raises(ValueError):
        fit_log_ddd([1.0, 2.0], [0.9, 0.8])


def test_fit_predicts_bounded_values():
    model = fit_log_ddd([1.0, 10.0, 100.0], [0.99, 0.90, 0.75])
    values = model.predict(np.array([1.0, 10.0, 100.0]))
    assert np.all(values >= 0)
    assert np.all(values <= 1.2)


def test_classification_requires_electron_gate():
    assert classify(0.9, 1.0, electron_gate=False, extrapolation_factor=1) == "insufficient_data"
    assert classify(0.9, 1.0, electron_gate=True, extrapolation_factor=1) == "promising"
    assert classify(0.9, 1.0, electron_gate=True, extrapolation_factor=11) == "insufficient_data"


def test_bootstrap_returns_confidence_interval():
    result = bootstrap_predict([1.0, 10.0, 100.0], [0.99, 0.90, 0.75], [0.01, 0.02, 0.03], 10.0, samples=200, seed=7)
    assert result["lower_95"] <= result["median"] <= result["upper_95"]


def test_geant4_linked_pce_is_blocked_by_failed_validation_gate(tmp_path):
    data = tmp_path / "pce.csv"
    pd.DataFrame({
        "device_id": ["same"] * 3,
        "particle": ["proton"] * 3,
        "energy_MeV": [0.1] * 3,
        "fluence_cm-2": [1e11, 1e12, 1e13],
        "ddd_MeV_g": [1e10, 1e11, 1e12],
        "remaining_factor": [0.9, 0.8, 0.6],
        "remaining_factor_sigma": [0.02, 0.02, 0.02],
    }).to_csv(data, index=False)
    gate = tmp_path / "benchmark.csv"
    pd.DataFrame({"статус": ["не пройден"], "gate_required": [True]}).to_csv(gate, index=False)
    output = tmp_path / "result.json"
    status = cmd_score(argparse.Namespace(
        data=str(data), mission_ddd=1e11, uncertainty=0.05,
        bootstrap_samples=100, seed=1, electron_gate=True,
        mode="geant4-linked", validation_gate=str(gate), output=str(output),
    ))
    assert status == 0
    result = json.loads(output.read_text())
    assert result["status"] == "insufficient_data"
    assert "validation gate" in result["reason"]
