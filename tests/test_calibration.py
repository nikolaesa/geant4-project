import numpy as np
import pytest

from pvspace.calibration import bootstrap_predict, classify, fit_log_ddd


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
