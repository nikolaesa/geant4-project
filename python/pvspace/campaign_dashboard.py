"""Read completed local multi-seed campaigns without altering simulation data."""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

from .io import read_json


CAMPAIGN_FILES = frozenset({
    "report-ru.html", "campaign_manifest.json", "campaign_progress.json",
    "replicates.csv", "aggregate.csv", "rankings.csv",
})


def campaign_directory(results_root: Path, campaign_id: str) -> Path:
    """Resolve one existing immediate results child, refusing path traversal."""
    if not re.fullmatch(r"[A-Za-z0-9_.-]{1,100}", campaign_id) or campaign_id in {".", ".."}:
        raise ValueError("Некорректное имя кампании.")
    root = results_root.resolve()
    directory = (root / campaign_id).resolve()
    if directory.parent != root or not directory.is_dir():
        raise ValueError("Кампания не найдена.")
    return directory


def campaign_file(results_root: Path, campaign_id: str, filename: str) -> Path:
    """Expose only documented campaign outputs, never arbitrary local files."""
    if filename not in CAMPAIGN_FILES:
        raise ValueError("Файл кампании недоступен.")
    directory = campaign_directory(results_root, campaign_id)
    target = (directory / filename).resolve()
    if target.parent != directory or not target.is_file():
        raise ValueError("Файл кампании ещё не создан.")
    return target


def _records(frame: pd.DataFrame) -> list[dict[str, Any]]:
    return frame.astype(object).where(pd.notna(frame), None).to_dict(orient="records")


def _completed_energy_example(results_root: Path, aggregate: pd.DataFrame,
                              campaign_id: str) -> dict[str, Any] | None:
    """Show the one existing 0.1 MeV run only when provenance matches 1 MeV.

    The 0.1 MeV point is deliberately not promoted to a five-seed comparison.
    """
    if campaign_id != "perovskite-1mev-20seeds-20261126":
        return None
    prior = results_root / "perovskite-multiseed-20261019"
    old_dir = prior / "runs/MAPbI3/0p1MeV/seed101"
    new_dir = results_root / campaign_id / "runs/MAPbI3/1MeV/seed101"
    try:
        old_manifest = read_json(old_dir / "manifest.json")
        new_manifest = read_json(new_dir / "manifest.json")
        for key in ("events", "threads", "physics_list", "production_cut_nm", "max_step_nm",
                    "diagnostic_niel", "recoil_recording", "damage_model", "geant4_version"):
            if old_manifest.get(key) != new_manifest.get(key):
                return None
        if (old_manifest.get("particle") != "proton" or new_manifest.get("particle") != "proton"
                or old_manifest.get("energy_MeV") != 0.1 or new_manifest.get("energy_MeV") != 1.0
                or old_manifest.get("layers") != new_manifest.get("layers")):
            return None
        old_binary = old_manifest.get("binary", {}).get("sha256")
        new_binary = new_manifest.get("binary", {}).get("sha256")
        if not old_binary or old_binary != new_binary:
            return None
        old_materials = old_manifest.get("source_checksums", {}).get("materials_file", {}).get("sha256")
        new_materials = new_manifest.get("source_checksums", {}).get("materials_file", {}).get("sha256")
        if not old_materials or old_materials != new_materials:
            return None
        old_fluence = old_manifest.get("metadata", {}).get("fluence_cm-2")
        new_fluence = new_manifest.get("metadata", {}).get("fluence_cm-2")
        if not old_fluence or old_fluence != new_fluence:
            return None
        old_rows = pd.read_csv(prior / "replicates.csv")
        low = old_rows[(old_rows["material"] == "MAPbI3") & (old_rows["energy_MeV"] == 0.1)]
        high = aggregate[(aggregate["material"] == "MAPbI3") & (aggregate["energy_MeV"] == 1.0)]
        if len(low) != 1 or len(high) != 1:
            return None
        low_row, high_row = low.iloc[0], high.iloc[0]
        return {
            "material": "MAPbI3", "fluence_cm2": float(low_row["fluence_cm-2"]),
            "low_energy_MeV": 0.1, "low_seed_count": 1,
            "low_niel": float(low_row["niel_transport_MeV_per_primary"]),
            "low_tid_Gy": float(low_row["tid_Gy"]),
            "high_energy_MeV": 1.0, "high_seed_count": int(high_row["seed_count"]),
            "high_niel": float(high_row["niel_transport_MeV_per_primary_mean"]),
            "high_tid_Gy": float(high_row["tid_Gy_mean"]),
        }
    except (OSError, ValueError, KeyError, IndexError, pd.errors.ParserError):
        return None


def campaign_results(results_root: Path, campaign_id: str) -> dict[str, Any]:
    """Read aggregated results and ranking; never synthesize missing metrics."""
    directory = campaign_directory(results_root, campaign_id)
    progress_path = directory / "campaign_progress.json"
    progress = read_json(progress_path) if progress_path.is_file() else {}
    required = [directory / "aggregate.csv", directory / "rankings.csv",
                directory / "campaign_manifest.json"]
    if not all(path.is_file() for path in required):
        return {"id": campaign_id, "available": False, "progress": progress,
                "message_ru": "Итоговые таблицы ещё не готовы. Откройте прогресс кампании."}
    manifest = read_json(required[2])
    aggregate = pd.read_csv(required[0])
    rankings = pd.read_csv(required[1])
    if aggregate.empty or rankings.empty or manifest.get("status") != "completed":
        return {"id": campaign_id, "available": False, "progress": progress,
                "message_ru": "Кампания ещё не завершена или итоговые таблицы пусты."}
    return {
        "id": campaign_id,
        "available": True,
        "progress": progress,
        "campaign": manifest.get("campaign", {}),
        "completed_utc": manifest.get("completed_utc"),
        "planned_runs": manifest.get("planned_runs"),
        "runs_recorded": len(manifest.get("runs", [])),
        "aggregate": _records(aggregate),
        "rankings": _records(rankings),
        "energy_example": _completed_energy_example(results_root, aggregate, campaign_id),
    }
