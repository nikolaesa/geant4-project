"""SQLite experiment registry and safe ZIP exchange for local Geant4 runs.

The database is deliberately an index, not the scientific source of truth.
Every update also writes a self-contained ``experiment.json`` next to the raw
Geant4 artefacts.  Rankings can therefore be rebuilt after a comparison-policy
change without rerunning particle transport.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import sqlite3
import uuid
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .io import read_json, write_json


ROOT = Path(__file__).resolve().parents[2]
DB = ROOT / "results" / "pvspace-history.sqlite"
EXPERIMENT_SCHEMA_VERSION = 1
COMPARISON_POLICY_VERSION = "mvp-1"


def _safe_float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _csv_by_layer(path: Path) -> dict[str, dict[str, str]]:
    if not path.exists():
        return {}
    with path.open(encoding="utf-8", newline="") as stream:
        return {
            str(row.get("layer_name", "")): row
            for row in csv.DictReader(stream)
            if row.get("layer_name")
        }


def _metric(value: Any, unit: str, normalization: str, *,
            standard_error: Any = None, interval: tuple[Any, Any] | None = None,
            interpretation: str = "") -> dict[str, Any] | None:
    number = _safe_float(value)
    if number is None:
        return None
    result: dict[str, Any] = {
        "value": number, "unit": unit, "normalization": normalization,
    }
    error = _safe_float(standard_error)
    if error is not None:
        result["uncertainty"] = {"type": "standard_error", "value": max(0.0, error), "unit": unit}
    if interval is not None:
        low, high = (_safe_float(item) for item in interval)
        if low is not None and high is not None:
            result["uncertainty"] = {"type": "model_interval", "low": low, "high": high, "unit": unit}
    if interpretation:
        result["interpretation_ru"] = interpretation
    return result


def _layer_role(name: str) -> str:
    lowered = name.lower()
    if "absorber" in lowered:
        return "absorber"
    if "etl" in lowered:
        return "etl"
    if "htl" in lowered:
        return "htl"
    if "electrode" in lowered or lowered in {"au", "ag", "ito", "fto"}:
        return "electrode"
    if "cover" in lowered or "glass" in lowered:
        return "shielding"
    return "other"


def build_experiment_record(run_id: str, run_dir: Path, status: str,
                            config: dict[str, Any], note: str = "") -> dict[str, Any]:
    """Build the stable experiment interchange document from saved artefacts."""
    manifest = read_json(run_dir / "manifest.json") if (run_dir / "manifest.json").exists() else {}
    summary = _csv_by_layer(run_dir / "layer_summary.csv")
    fluence_rows = _csv_by_layer(run_dir / "fluence_response.csv")
    damage_rows = _csv_by_layer(run_dir / "damage.csv")
    silicon_path = run_dir / "silicon_niel.json"
    silicon_result = (read_json(silicon_path)
                      if config.get("silicon_niel_mode") == "si_proton_hybrid_v1" and silicon_path.exists()
                      else None)
    events = max(1, int(config.get("events", manifest.get("events", 1)) or 1))
    fluence = _safe_float(config.get("metadata", {}).get("fluence_cm-2"))
    layers: list[dict[str, Any]] = []
    result_layers: list[dict[str, Any]] = []
    for source in config.get("layers", []):
        name = str(source.get("name", ""))
        layer = {
            "name": name,
            "role": str(source.get("role") or _layer_role(name)),
            "material": source.get("material"),
            "thickness_nm": _safe_float(source.get("thickness_nm")),
        }
        layers.append(layer)
        scored = summary.get(name, {})
        dose = fluence_rows.get(name, {})
        damage = damage_rows.get(name, {})
        metrics: dict[str, Any] = {}
        for source_name, metric_name, unit, meaning in (
            ("edep_MeV", "energy_deposition", "MeV/primary", "полное энерговыделение на одну первичную частицу"),
            ("edep_ionizing_MeV", "ionizing_energy", "MeV/primary", "ионизирующая часть энерговыделения"),
            ("niel_diagnostic_MeV", "niel_diagnostic", "MeV/primary", "диагностический счётчик G4NIELCalculator"),
            ("niel_transport_MeV", "niel_transport", "MeV/primary", "transport non-ionizing energy всего каскада"),
        ):
            total = _safe_float(scored.get(source_name))
            error = _safe_float(scored.get(source_name.replace("_MeV", "_standard_error_MeV")))
            metric = _metric(
                total / events if total is not None else None,
                unit,
                "per_primary",
                # Native scorer stores the standard error of the event mean.
                standard_error=error,
                interpretation=meaning,
            )
            if metric:
                metrics[metric_name] = metric
        for source_name, error_name, metric_name, unit, meaning in (
            ("tid_Gy", "tid_standard_error_Gy", "tid", "Gy", "ионизирующая доза при сохранённом флюенсе"),
            ("ddd_transport_MeV_g", "ddd_transport_standard_error_MeV_g", "ddd_transport", "MeV/g", "transport DDD при сохранённом флюенсе"),
            ("absorbed_dose_total_Gy", "absorbed_dose_total_standard_error_Gy", "absorbed_dose_total", "Gy", "полная поглощённая доза"),
        ):
            metric = _metric(dose.get(source_name), unit, "at_recorded_fluence",
                             standard_error=dose.get(error_name), interpretation=meaning)
            if metric:
                metrics[metric_name] = metric
        dpa = _metric(
            damage.get("dpa_central"), "displacements/atom", "at_recorded_fluence",
            interval=(damage.get("dpa_min"), damage.get("dpa_max")),
            interpretation="NRT-оценка первичных смещений; не остаточная деградация PCE",
        )
        if dpa:
            dpa["status_ru"] = str(damage.get("status_ru", ""))
            dpa["restriction_ru"] = str(damage.get("restriction_ru", ""))
            dpa["calculation_mode"] = str(damage.get("dpa_calculation_mode", ""))
            metrics["dpa"] = dpa
        result_layers.append({**layer, "metrics": metrics})

    particle = dict(config.get("particle", {}))
    engine_version = str(manifest.get("geant4_version", "не зафиксирована"))
    model_version = {
        "engine": "Geant4",
        "engine_version": engine_version,
        "physics_list": config.get("physics_list", manifest.get("physics_list")),
        "damage_model": config.get("damage_model", manifest.get("damage_model")),
        **({"silicon_niel_mode": "si_proton_hybrid_v1"}
           if config.get("silicon_niel_mode", manifest.get("silicon_niel_mode")) == "si_proton_hybrid_v1" else {}),
        "manifest_schema": manifest.get("schema_version"),
    }
    return {
        "schema_version": EXPERIMENT_SCHEMA_VERSION,
        "comparison_policy_version": COMPARISON_POLICY_VERSION,
        "experiment_id": run_id,
        "status": status,
        "note": note,
        "device": {
            "name": config.get("name", run_id),
            "architecture": config.get("metadata", {}).get("structure_id", config.get("study_scope", "unspecified")),
            "study_scope": config.get("study_scope"),
            "layers": layers,
        },
        "irradiation": {
            "particle": particle.get("name"),
            "particle_spec": {key: particle.get(key) for key in ("Z", "A", "charge_e", "excitation_MeV") if key in particle},
            "energy_MeV": _safe_float(particle.get("energy_MeV")),
            "fluence_cm-2": fluence,
            "direction": particle.get("direction", [0, 0, 1]),
            "angular_distribution": config.get("angular_distribution", "normal"),
        },
        "simulation": {
            **model_version,
            "events": events,
            "seed": manifest.get("seed"),
            "threads": manifest.get("threads"),
            "production_cut_nm": _safe_float(config.get("production_cut_nm")),
            "max_step_nm": _safe_float(config.get("max_step_nm")),
            "binary_sha256": manifest.get("binary", {}).get("sha256"),
            "git_commit": manifest.get("runtime", {}).get("git_commit"),
        },
        "results": {
            "layers": result_layers,
            **({"silicon_niel": silicon_result} if silicon_result is not None else {}),
            "ranking_scope_ru": "Физический отклик и NRT-DPA; PCE не ранжируется без экспериментальной калибровки.",
        },
        "provenance": {
            "run_directory": str(run_dir),
            "created_utc": manifest.get("created_utc"),
            "source_checksums": manifest.get("source_checksums", {}),
        },
    }


def _connect() -> sqlite3.Connection:
    DB.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(DB)
    connection.execute("""CREATE TABLE IF NOT EXISTS runs (
        id TEXT PRIMARY KEY, created_utc TEXT NOT NULL, status TEXT NOT NULL,
        name TEXT, particle TEXT, energy_MeV REAL, events INTEGER, run_dir TEXT NOT NULL,
        config_json TEXT NOT NULL, note TEXT DEFAULT ''
    )""")
    columns = {row[1] for row in connection.execute("PRAGMA table_info(runs)")}
    migrations = {
        "updated_utc": "TEXT DEFAULT ''",
        "fluence_cm2": "REAL",
        "structure_id": "TEXT DEFAULT ''",
        "absorber_material": "TEXT DEFAULT ''",
        "model_version": "TEXT DEFAULT ''",
        "experiment_json": "TEXT DEFAULT '{}'",
    }
    for column, declaration in migrations.items():
        if column not in columns:
            connection.execute(f"ALTER TABLE runs ADD COLUMN {column} {declaration}")
    return connection


def record(run_id: str, run_dir: Path, status: str, config: dict[str, Any], note: str = "") -> None:
    particle = config.get("particle", {})
    now = datetime.now(timezone.utc).isoformat()
    experiment = build_experiment_record(run_id, run_dir, status, config, note)
    write_json(run_dir / "experiment.json", experiment)
    absorber = next((layer for layer in config.get("layers", [])
                     if "absorber" in str(layer.get("name", "")).lower()), {})
    simulation = experiment["simulation"]
    model_version = " | ".join(str(value) for value in (
        simulation.get("engine_version"), simulation.get("physics_list"), simulation.get("damage_model")
    ) if value not in (None, ""))
    with _connect() as connection:
        connection.execute("""INSERT INTO runs(
            id, created_utc, updated_utc, status, name, particle, energy_MeV,
            events, run_dir, config_json, note, fluence_cm2, structure_id,
            absorber_material, model_version, experiment_json
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(id) DO UPDATE SET
            updated_utc=excluded.updated_utc, status=excluded.status,
            note=excluded.note, run_dir=excluded.run_dir,
            config_json=excluded.config_json, fluence_cm2=excluded.fluence_cm2,
            structure_id=excluded.structure_id,
            absorber_material=excluded.absorber_material,
            model_version=excluded.model_version,
            experiment_json=excluded.experiment_json""",
        (run_id, now, now, status, config.get("name", ""), particle.get("name", ""),
         particle.get("energy_MeV"), config.get("events"), str(run_dir),
         json.dumps(config, ensure_ascii=False), note,
         config.get("metadata", {}).get("fluence_cm-2"),
         config.get("metadata", {}).get("structure_id", config.get("study_scope", "")),
         absorber.get("material", ""), model_version,
         json.dumps(experiment, ensure_ascii=False)))


def list_runs(limit: int = 200) -> list[dict[str, Any]]:
    with _connect() as connection:
        rows = connection.execute("""SELECT id,created_utc,updated_utc,status,name,particle,
            energy_MeV,fluence_cm2,events,structure_id,absorber_material,
            model_version,run_dir,note
            FROM runs ORDER BY created_utc DESC LIMIT ?""", (limit,)).fetchall()
    columns = ["id", "created_utc", "updated_utc", "status", "name", "particle",
               "energy_MeV", "fluence_cm2", "events", "structure_id",
               "absorber_material", "model_version", "run_dir", "note"]
    return [dict(zip(columns, row)) for row in rows]


def reindex_existing_runs(limit: int = 1000) -> int:
    """Backfill the MVP document/columns for completed pre-MVP history rows."""
    updated = 0
    for item in list_runs(limit):
        if item.get("status") not in {"готово", "импортировано"}:
            continue
        run_dir = Path(str(item.get("run_dir", "")))
        config_path = run_dir / "run.json"
        if not config_path.exists():
            continue
        try:
            record(str(item["id"]), run_dir, str(item["status"]),
                   read_json(config_path), str(item.get("note", "")))
            updated += 1
        except (OSError, ValueError, json.JSONDecodeError, sqlite3.DatabaseError):
            # A damaged historical row remains visible for audit and is not
            # allowed to prevent the local UI from starting.
            continue
    return updated


def _digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def export_run(run_id: str, run_dir: Path, include_tracks: bool = False) -> Path:
    if not (run_dir / "run.json").exists():
        raise ValueError("Нельзя архивировать запуск без run.json.")
    if not (run_dir / "experiment.json").exists():
        write_json(run_dir / "experiment.json", build_experiment_record(
            run_id, run_dir, "готово", read_json(run_dir / "run.json")
        ))
    archive_dir = ROOT / "results" / "archives"; archive_dir.mkdir(parents=True, exist_ok=True)
    target = archive_dir / f"pvspace-{run_id}.zip"
    include = [path for path in run_dir.rglob("*") if path.is_file() and path.name not in {"geant4.log"}
               and (include_tracks or not path.name.startswith("transport_nt_steps"))]
    checksums = {str(path.relative_to(run_dir)): _digest(path) for path in include}
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in include:
            archive.write(path, path.relative_to(run_dir))
        archive.writestr("pvspace-archive.json", json.dumps({"schema_version": 1, "run_id": run_id, "checksums": checksums,
                                                               "tracks_included": include_tracks}, ensure_ascii=False, indent=2))
    return target


def import_archive(content: bytes) -> dict[str, Any]:
    target = ROOT / "results" / "imports" / uuid.uuid4().hex[:12]
    target.mkdir(parents=True, exist_ok=False)
    temporary = target / "incoming.zip"; temporary.write_bytes(content)
    with zipfile.ZipFile(temporary) as archive:
        names = archive.namelist()
        if "pvspace-archive.json" not in names or "run.json" not in names:
            raise ValueError("ZIP не является архивом pvspace: нет run.json или контрольных сумм.")
        for name in names:
            path = Path(name)
            if path.is_absolute() or ".." in path.parts:
                raise ValueError("Небезопасный путь внутри ZIP.")
        info = json.loads(archive.read("pvspace-archive.json"))
        expected = info.get("checksums", {})
        for name, digest in expected.items():
            if name not in names or hashlib.sha256(archive.read(name)).hexdigest() != digest:
                raise ValueError(f"Контрольная сумма не совпала: {name}")
        archive.extractall(target)
    temporary.unlink(missing_ok=True)
    config = read_json(target / "run.json")
    original_id = str(info.get("run_id") or target.name)
    # Do not replace a local history record when an imported archive happens
    # to carry the same id.  Keep the source id in the provenance note.
    with _connect() as connection:
        exists = connection.execute("SELECT 1 FROM runs WHERE id = ?", (original_id,)).fetchone()
    run_id = original_id if not exists else f"imported-{original_id}-{uuid.uuid4().hex[:6]}"
    note = "ZIP проверен по контрольным суммам"
    if run_id != original_id:
        note += f"; исходный ID в архиве: {original_id}"
    record(run_id, target, "импортировано", config, note)
    return {"id": run_id, "source_id": original_id, "path": str(target), "status": "импортировано"}
