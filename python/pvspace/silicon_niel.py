"""Explicitly separate Si/proton model response from Geant4 deposited energy."""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import pandas as pd

from .io import read_json, write_json

MODE = "si_proton_hybrid_v1"
COLUMNS = ["layer", "layer_name", "coulomb_MeV_sum", "hadronic_reference_MeV_sum",
           "combined_MeV_sum", "unsupported_primary_path_nm", "events",
           "coulomb_mean_standard_error_MeV", "hadronic_mean_standard_error_MeV",
           "combined_mean_standard_error_MeV"]
DEPTH_COLUMNS = ["layer", "layer_name", "depth_nm", "coulomb_MeV_sum",
                 "hadronic_reference_MeV_sum", "unsupported_primary_path_nm"]


def _read_one(path: Path, columns: list[str]) -> pd.DataFrame:
    # A RadiationRun master row is already merged across worker runs. Never
    # sum worker ntuples as well, otherwise MT produces double counting.
    frame = pd.read_csv(path, comment="#", header=None)
    if frame.shape[1] != len(columns):
        raise ValueError(f"Unexpected silicon scorer schema in {path}")
    frame.columns = columns
    return frame


def generate(result_dir: Path, fluence: float) -> dict[str, Any] | None:
    manifest = read_json(result_dir / "manifest.json")
    if manifest.get("silicon_niel_mode", "disabled") != MODE:
        return None
    if not math.isfinite(fluence) or fluence < 0:
        raise ValueError("Silicon estimator requires a finite non-negative fluence")
    raw = _read_one(result_dir / "transport_nt_silicon_niel.csv", COLUMNS)
    depth = _read_one(result_dir / "transport_nt_silicon_niel_depth.csv", DEPTH_COLUMNS)
    layers = manifest["layers"]
    if len(raw) != len(layers) or len(set(raw["layer"].astype(int))) != len(layers):
        raise ValueError("Silicon estimator has missing/duplicate layer scores")
    results = []
    for row in raw.to_dict(orient="records"):
        index = int(row["layer"])
        if index < 0 or index >= len(layers):
            raise ValueError("Invalid silicon scorer layer index")
        layer = layers[index]
        if layer["name"] != row["layer_name"]:
            raise ValueError("Silicon scorer layer differs from manifest")
        events = int(row["events"])
        if events != int(manifest["events"]) or events <= 0:
            raise ValueError("Silicon estimator event count does not match manifest")
        areal = float(layer["density_g_cm3"]) * float(layer["thickness_nm"]) * 1e-7
        if not math.isfinite(areal) or areal <= 0:
            raise ValueError("Invalid silicon layer areal density")
        unsupported = float(row["unsupported_primary_path_nm"])
        if not math.isfinite(unsupported) or unsupported < 0:
            raise ValueError("Invalid unsupported path length in silicon estimator")
        valid = unsupported == 0.
        component_sum = float(row["coulomb_MeV_sum"]) + float(row["hadronic_reference_MeV_sum"])
        combined_sum = float(row["combined_MeV_sum"])
        # Geant4's CSV writer prints finite precision; allow its rounding only.
        if not math.isfinite(component_sum) or not math.isfinite(combined_sum) or not math.isclose(
                component_sum, combined_sum, rel_tol=1e-5, abs_tol=1e-20):
            raise ValueError("Silicon combined scorer does not match its separate components")
        result: dict[str, Any] = {
            "layer": index, "layer_name": layer["name"], "events": events,
            "energy_coverage_complete": valid,
            "unsupported_primary_path_nm": unsupported,
            "areal_density_g_cm2": areal,
        }
        for component in ("coulomb", "hadronic_reference", "combined"):
            total = float(row[f"{component}_MeV_sum"])
            if not math.isfinite(total) or total < 0:
                raise ValueError("Nonfinite or negative silicon estimator score")
            error_name = {"coulomb": "coulomb_mean_standard_error_MeV",
                          "hadronic_reference": "hadronic_mean_standard_error_MeV",
                          "combined": "combined_mean_standard_error_MeV"}[component]
            error = float(row[error_name])
            if not math.isfinite(error) or error < 0:
                raise ValueError("Nonfinite or negative silicon estimator standard error")
            result[f"{component}_MeV_per_primary"] = total/events if valid else None
            result[f"{component}_effective_MeV_cm2_g"] = total/events/areal if valid else None
            result[f"{component}_ddd_MeV_g"] = total/events/areal*fluence if valid else None
            result[f"{component}_standard_error_MeV_cm2_g"] = error/areal if valid else None
        results.append(result)
    output = {
        "mode": MODE, "validation_status": "research_model_comparison_not_experimental_validation",
        "primary_energy_domain_MeV": [0.05, 10.0], "displacement_threshold_eV": 21.0,
        "fluence_cm2": fluence, "layers": results,
        "definition_ru": "Оценка вдоль фактического пути первичного протона, не энерговыделение Geant4: кулоновская модель Geant4 плюс отдельный адронный табличный отклик SR-NIEL.",
        "limitations_ru": "Только чистый Si; адронный вклад — разность округлённых таблиц SR-NIEL, а не наблюдённые события Geant4; ноль в таблице может означать вклад ниже точности округления. Без переноса каскадов между слоями; статистические ошибки не включают модельную неопределённость. Не складывать с transport NIEL.",
    }
    write_json(result_dir / "silicon_niel.json", output)
    pd.DataFrame(results).to_csv(result_dir / "silicon_niel.csv", index=False)
    depth.to_csv(result_dir / "silicon_niel_depth.csv", index=False)
    return output
