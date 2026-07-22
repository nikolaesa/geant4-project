from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class DDDModel:
    coefficient: float
    scale_MeV_g: float
    residual_rms: float
    n_points: int
    ddd_max_MeV_g: float

    def predict(self, ddd_MeV_g):
        values = np.asarray(ddd_MeV_g, dtype=float)
        prediction = 1.0 - self.coefficient * np.log10(1.0 + values / self.scale_MeV_g)
        return np.clip(prediction, 0.0, 1.2)


def bootstrap_predict(ddd_MeV_g, remaining_factor, sigma, target_ddd_MeV_g, *, samples: int = 2000, seed: int = 12345):
    """Return median and a 95% interval without treating Geant4 as PCE data.

    ``sigma`` is the reported experimental standard deviation for each point.
    The function intentionally rejects missing/zero uncertainty: a point estimate
    cannot be upgraded to a confidence interval by software.
    """
    x = np.asarray(ddd_MeV_g, dtype=float)
    y = np.asarray(remaining_factor, dtype=float)
    s = np.asarray(sigma, dtype=float)
    if x.size < 3 or s.size != x.size or np.any(~np.isfinite(s)) or np.any(s <= 0):
        raise ValueError("для bootstrap нужны минимум три точки DDD→PCE с ненулевой экспериментальной ошибкой")
    rng = np.random.default_rng(seed)
    predictions = []
    for _ in range(samples):
        sampled = np.clip(rng.normal(y, s), 1e-6, 1.2)
        try:
            model = fit_log_ddd(x, sampled)
        except ValueError:
            continue
        predictions.append(float(model.predict([target_ddd_MeV_g])[0]))
    if len(predictions) < max(100, samples // 4):
        raise ValueError("bootstrap не сошёлся")
    values = np.asarray(predictions)
    return {"median": float(np.median(values)), "lower_95": float(np.quantile(values, 0.025)), "upper_95": float(np.quantile(values, 0.975)), "samples": int(values.size)}


def fit_log_ddd(ddd_MeV_g, remaining_factor) -> DDDModel:
    """Fit the semi-empirical monotonic DDD curve used for qualified datasets.

    The fit is intentionally refused for fewer than three points. The caller
    must keep architecture and irradiation particle fixed.
    """
    from scipy.optimize import least_squares

    x = np.asarray(ddd_MeV_g, dtype=float)
    y = np.asarray(remaining_factor, dtype=float)
    if x.size < 3 or x.size != y.size:
        raise ValueError("at least three paired DDD/remaining-factor points are required")
    if np.any(x < 0) or np.any((y <= 0) | (y > 1.5)):
        raise ValueError("invalid DDD or remaining-factor values")
    scale0 = max(float(np.median(x[x > 0])) if np.any(x > 0) else 1.0, 1e-30)

    def residual(parameters):
        coefficient, log_scale = parameters
        scale = np.exp(log_scale)
        prediction = 1.0 - coefficient * np.log10(1.0 + x / scale)
        return prediction - y

    fit = least_squares(residual, x0=[0.1, np.log(scale0)], bounds=([0.0, -100.0], [10.0, 100.0]))
    coefficient, log_scale = fit.x
    residual_rms = float(np.sqrt(np.mean(fit.fun ** 2)))
    return DDDModel(float(coefficient), float(np.exp(log_scale)), residual_rms, int(x.size), float(np.max(x)))


def classify(lower_95: float, upper_95: float, *, electron_gate: bool, extrapolation_factor: float) -> str:
    if extrapolation_factor > 10.0:
        return "insufficient_data"
    if not electron_gate:
        return "insufficient_data"
    if lower_95 >= 0.80:
        return "promising"
    if upper_95 >= 0.80:
        return "borderline"
    return "not_recommended"


def classify_ru(status: str) -> str:
    return {
        "promising": "работает по принятому критерию",
        "borderline": "пограничный результат",
        "not_recommended": "не работает по принятому критерию",
        "insufficient_data": "недостаточно данных",
    }.get(status, "неизвестный статус")
