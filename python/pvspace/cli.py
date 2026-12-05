from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from xml.etree import ElementTree

from .io import read_json, validate_spectrum_rows, write_json
from .calibration import bootstrap_predict, classify, classify_ru, fit_log_ddd
from .references import check_references, fetch_nist, write_provenance
from .damage import damage_for_result


ROOT = Path(__file__).resolve().parents[2]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _enrich_manifest(result_dir: Path, config_path: Path, binary: Path) -> None:
    """Attach reproducibility metadata after a successful native Geant4 run."""
    manifest_path = result_dir / "manifest.json"
    if not manifest_path.exists():
        return
    manifest = read_json(manifest_path)
    config_path = config_path.resolve()
    config = read_json(config_path)
    sources = {"run_config": {"path": str(config_path), "sha256": _sha256(config_path)}}
    for key in ("materials_file", "device_file", "silicon_hadronic_reference_path"):
        raw = config.get(key)
        if raw:
            source = Path(raw).resolve()
            if source.exists():
                sources[key] = {"path": str(source), "sha256": _sha256(source)}
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True,
                                capture_output=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, text=True,
                                    capture_output=True, check=True).stdout.strip())
    except subprocess.CalledProcessError:
        commit, dirty = "unknown", True
    manifest.update({
        "schema_version": 2,
        "evidence_status": config.get("evidence_status", "pilot" if int(config.get("events", 0)) < 100000 else "unreviewed"),
        "reference_kind": config.get("reference_kind", config.get("metadata", {}).get("reference_kind", "none")),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_checksums": sources,
        "binary": {"path": str(binary.resolve()), "sha256": _sha256(binary.resolve())},
        "runtime": {"python": sys.version, "platform": platform.platform(), "git_commit": commit, "git_dirty": dirty},
    })
    write_json(manifest_path, manifest)


def _read_steps(result_dir: Path):
    import pandas as pd

    candidates = sorted(result_dir.glob("transport_steps*.csv"))
    candidates += sorted(result_dir.glob("transport_nt_steps*.csv"))
    if not candidates:
        candidates = sorted(result_dir.glob("steps*.csv"))
    if not candidates:
        return pd.DataFrame()
    frames = []
    for path in candidates:
        try:
            raw = pd.read_csv(path, comment="#", header=None, skip_blank_lines=True)
            names = ["event", "track", "layer", "layer_name", "particle", "depth_nm", "step_nm", "edep_MeV", "niel_diagnostic_MeV"]
            if raw.shape[1] >= 11:
                names += ["niel_transport_MeV", "edep_ionizing_MeV"]
            if raw.shape[1] >= 13:
                names += ["pre_kinetic_MeV", "post_kinetic_MeV"]
            if raw.shape[1] >= 15:
                names += ["x_nm", "y_nm"]
            raw.columns = names[:raw.shape[1]]
            if "niel_transport_MeV" not in raw:
                raw["niel_transport_MeV"] = raw["niel_diagnostic_MeV"]
            if "edep_ionizing_MeV" not in raw:
                raw["edep_ionizing_MeV"] = raw["edep_MeV"]
            frames.append(raw)
        except pd.errors.EmptyDataError:
            continue
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _read_compact_scores(result_dir: Path, name: str, columns: list[str]):
    """Read run-level Geant4 scorer ntuples, if this run produced them."""
    import pandas as pd

    frames = []
    for path in sorted(result_dir.glob(f"transport_nt_{name}*.csv")):
        try:
            frame = pd.read_csv(path, comment="#", header=None, skip_blank_lines=True)
        except pd.errors.EmptyDataError:
            continue
        if not frame.empty:
            frame.columns = columns[:frame.shape[1]]
            frames.append(frame)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)


def summarise_result(result_dir: Path) -> Path:
    import pandas as pd

    compact_summary = _read_compact_scores(
        result_dir, "layer_summary",
        ["layer", "layer_name", "edep_MeV", "niel_diagnostic_MeV",
         "niel_transport_MeV", "edep_ionizing_MeV", "steps",
         "primary_niel_diagnostic_MeV", "primary_niel_transport_MeV",
         "events", "edep_standard_error_MeV",
         "niel_diagnostic_standard_error_MeV",
         "niel_transport_standard_error_MeV",
         "edep_ionizing_standard_error_MeV",
         "primary_niel_diagnostic_standard_error_MeV",
         "primary_niel_transport_standard_error_MeV"],
    )
    compact_depth = _read_compact_scores(
        result_dir, "depth_profile",
        ["layer", "layer_name", "depth_nm", "edep_MeV",
         "niel_diagnostic_MeV", "niel_transport_MeV", "edep_ionizing_MeV",
         "steps", "primary_niel_diagnostic_MeV", "primary_niel_transport_MeV"],
    )
    manifest_path = result_dir / "manifest.json"
    manifest = read_json(manifest_path) if manifest_path.exists() else {}
    layer_meta = {item["name"]: item for item in manifest.get("layers", [])}
    events_for_provenance = int(manifest.get("events", 0))

    def annotate_provenance(frame):
        """Every scored numeric row carries its definition and evidence state."""
        if frame.empty:
            return frame
        frame = frame.copy()
        frame["source"] = "Geant4 scorer output"
        frame["definition"] = "Edep/ionizing energy; diagnostic NIEL=G4NIELCalculator; transport NIEL=GetNonIonizingEnergyDeposit"
        frame["geometry_match"] = "текущая геометрия run.json; внешнее совпадение не заявлено"
        frame["statistical_level"] = ("приёмочный размер одного запуска; независимые seeds агрегируются отдельно"
                                      if events_for_provenance >= 100000 else "пилот (<100000 событий)")
        frame["validation_status"] = str(manifest.get("evidence_status", "transport_only"))
        return frame

    summary_path = result_dir / "layer_summary.csv"
    if not compact_summary.empty:
        annotate_provenance(compact_summary).to_csv(summary_path, index=False)
        annotate_provenance(compact_depth).to_csv(result_dir / "depth_profile.csv", index=False)
        return summary_path
    frame = _read_steps(result_dir)
    if frame.empty:
        pd.DataFrame(columns=["layer", "layer_name", "edep_MeV", "niel_diagnostic_MeV", "niel_transport_MeV", "edep_ionizing_MeV", "steps", "primary_niel_diagnostic_MeV", "primary_niel_transport_MeV", "events", "edep_standard_error_MeV", "niel_diagnostic_standard_error_MeV", "niel_transport_standard_error_MeV", "edep_ionizing_standard_error_MeV", "primary_niel_diagnostic_standard_error_MeV", "primary_niel_transport_standard_error_MeV"]).to_csv(summary_path, index=False)
        return summary_path
    grouped = frame.groupby(["layer", "layer_name"], dropna=False).agg(
        edep_MeV=("edep_MeV", "sum"), edep_ionizing_MeV=("edep_ionizing_MeV", "sum"), niel_diagnostic_MeV=("niel_diagnostic_MeV", "sum"), niel_transport_MeV=("niel_transport_MeV", "sum"), steps=("layer", "size")
    ).reset_index()
    annotate_provenance(grouped).to_csv(summary_path, index=False)
    starts = {}
    offset = 0.0
    for layer in manifest.get("layers", []):
        starts[layer["name"]] = (offset, float(layer["thickness_nm"]))
        offset += float(layer["thickness_nm"])
    frame["local_depth_nm"] = frame.apply(lambda row: row["depth_nm"] - starts.get(row["layer_name"], (0.0, 0.0))[0], axis=1)
    frame["depth_bin_nm"] = frame.apply(lambda row: starts.get(row["layer_name"], (0.0, max(row["local_depth_nm"], 1.0)))[1] / 100.0 * (int(max(0, min(99, row["local_depth_nm"] / max(starts.get(row["layer_name"], (0.0, 1.0))[1], 1e-12) * 100.0))) + 0.5), axis=1)
    depth = frame.groupby(["layer_name", "depth_bin_nm"], dropna=False).agg(
        edep_MeV=("edep_MeV", "sum"), edep_ionizing_MeV=("edep_ionizing_MeV", "sum"), niel_diagnostic_MeV=("niel_diagnostic_MeV", "sum"), niel_transport_MeV=("niel_transport_MeV", "sum"), steps=("layer", "size")
    ).reset_index().rename(columns={"depth_bin_nm": "depth_nm"})
    annotate_provenance(depth).to_csv(result_dir / "depth_profile.csv", index=False)
    return summary_path


def cmd_matrix(args: argparse.Namespace) -> int:
    import pandas as pd

    if not 1 <= int(args.threads) <= 6:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 6 для текущего компьютера")
    campaign = read_json(args.campaign)
    if args.validation_gate:
        gate = Path(args.validation_gate)
        if not gate.exists():
            raise SystemExit(f"не найден validation gate: {gate}")
        validated = pd.read_csv(gate)
        # PCE/electron literature gaps must remain visible in the benchmark
        # table, but they do not prevent calculating a *physical* transport
        # matrix.  Only rows explicitly marked as required transport gates
        # control this command.  A missing column keeps the conservative old
        # behaviour: every row is required.
        if "gate_required" in validated:
            required = validated[~validated["gate_required"].astype(str).str.lower().isin(["false", "0", "no"])]
        else:
            required = validated
        disallowed = required[~required["статус"].isin(["пройден"])] if "статус" in required else required
        if not disallowed.empty:
            details = "; ".join(f"{row.get('suite', row.get('источник', 'benchmark'))}: {row.get('статус', 'unknown')}" for _, row in disallowed.iterrows())
            raise SystemExit(f"финальная матрица заблокирована validation gate: {details}")
    output_root = Path(args.output)
    output_root.mkdir(parents=True, exist_ok=True)
    base_run = read_json(ROOT / "config/runs/material_screening.json")
    device_root = read_json(ROOT / "config/devices/devices.json")
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    binary = Path(args.binary)
    if not binary.is_absolute():
        binary = (Path.cwd() / binary).resolve()
    generated = []
    run_env = os.environ.copy()
    data_root = ROOT / ".mamba/env/share/Geant4/data"
    dataset_env = {
        "G4PARTICLEHPDATA": data_root / "G4TENDL1.4",
        "G4PROTONHPDATA": data_root / "G4TENDL1.4/Proton",
        "G4NEUTRONHPDATA": data_root / "NDL4.7.1",
        "G4ENSDFSTATEDATA": data_root / "ENSDFSTATE3.0",
        "G4LEDATA": data_root / "EMLOW8.8",
        "G4LEVELGAMMADATA": data_root / "PhotonEvaporation6.1.2",
        "G4RADIOACTIVEDATA": data_root / "RadioactiveDecay6.1.2",
        "G4PARTICLEXSDATA": data_root / "PARTICLEXS4.2",
        "G4SAIDXSDATA": data_root / "SAIDDATA2.0",
    }
    for key, value in dataset_env.items():
        if key not in run_env and value.exists():
            run_env[key] = str(value)
    coverglasses = [float(value) for value in (args.coverglass_set or [args.coverglass_um])]
    if any(value < 0 for value in coverglasses):
        raise SystemExit("толщина coverglass не может быть отрицательной")
    for index, item in enumerate(campaign.get("runs", [])):
        device_id = str(item.get("device_id", "material_screening"))
        if device_id not in device_root["devices"]:
            raise SystemExit(f"в кампании указан неизвестный device_id: {device_id}")
        material_id = item.get("material")
        if material_id is not None and material_id not in materials:
            raise SystemExit(f"в кампании указан неизвестный материал: {material_id}")
        run = dict(base_run)
        run["name"] = f"{campaign.get('name', 'campaign')}_{index:03d}_{material_id or device_id}"
        run["device_id"] = device_id
        run["materials_file"] = str((ROOT / "config/materials/materials.json").resolve())
        run["device_file"] = str((ROOT / "config/devices/devices.json").resolve())
        run["events"] = int(args.events)
        run["study_scope"] = str(campaign.get("study_scope", "perovskite_material"))
        run["environment_mode"] = str(campaign.get("environment_mode", "van_allen_energy_grid"))
        run["angular_distribution"] = str(args.angular_distribution)
        run["damage_model"] = str(args.damage_model)
        run["recoil_recording"] = args.damage_model == "nrt_displacement_estimate"
        if args.events < 10000:
            # Fast campaign smoke mode; production campaigns retain the
            # configured convergence settings from material_screening.json.
            run["production_cut_nm"] = max(float(run.get("production_cut_nm", 1.0)), 10.0)
            run["max_step_nm"] = max(float(run.get("max_step_nm", 1.0)), 10.0)
        for energy in item["energies_MeV"]:
            for coverglass_um in coverglasses:
                layers = [dict(layer) for layer in device_root["devices"][device_id]["layers"]]
                if coverglass_um > 0:
                    layers.insert(0, {"name": "coverglass", "material": "SiO2_NIST", "thickness_nm": coverglass_um * 1000.0, "assumed": False})
                if material_id is not None:
                    target_layer = str(item.get("material_layer", "absorber"))
                    selected = [layer for layer in layers if layer["name"] == target_layer]
                    if len(selected) != 1:
                        raise SystemExit(f"{device_id}: нельзя однозначно заменить material_layer={target_layer}")
                    selected[0]["material"] = material_id
                run_case = dict(run)
                run_case["layers"] = layers
                run_case["particle"] = {"name": item.get("particle", "proton"), "energy_MeV": float(energy), "direction": [0, 0, 1]}
                run_case["name"] = f"{run['name']}_{float(energy):g}MeV_cg{coverglass_um:g}um"
                run_case["evidence_status"] = "validated_campaign" if args.validation_gate else "transport_unvalidated"
                run_path = output_root / "configs" / f"{index:03d}_{material_id or device_id}_{energy:g}_cg{coverglass_um:g}.json"
                write_json(run_path, run_case)
                generated.append(run_path)
                if args.dry_run:
                    continue
                result_dir = output_root / f"{index:03d}_{material_id or device_id}_{energy:g}MeV_cg{coverglass_um:g}um"
                command = [str(binary), "--config", str(run_path), "--output", str(result_dir), "--threads", str(args.threads), "--seed", str(args.seed + len(generated))]
                subprocess.run(command, check=True, env=run_env)
                summarise_result(result_dir)
                _enrich_manifest(result_dir, run_path, binary)
    write_json(output_root / "campaign_manifest.json", {"campaign": campaign, "runs": [str(p) for p in generated], "coverglass_um": coverglasses, "validation_gate": args.validation_gate, "status": "dry_run" if args.dry_run else "completed"})
    print(f"generated {len(generated)} runs under {output_root}")
    return 0


def _load_spectrum(path: Path) -> list[dict[str, Any]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    validate_spectrum_rows(rows)
    return rows


def cmd_convolve(args: argparse.Namespace) -> int:
    import pandas as pd

    campaign = read_json(args.campaign)
    spectrum_path = Path(args.spectrum)
    rows = _load_spectrum(spectrum_path)
    plane_factor = float(campaign.get("plane_flux_factor", 0.25))
    duration_s = float(campaign["mission"]["duration_years"]) * 365.25 * 86400.0
    response_root = Path(args.response)
    response = []
    for result in sorted(response_root.glob("*MeV*/layer_summary.csv")):
        manifest = result.parent / "manifest.json"
        if not manifest.exists():
            continue
        meta = read_json(manifest)
        summary = pd.read_csv(result)
        for _, layer in summary.iterrows():
            response.append({"energy_MeV": meta["energy_MeV"], "particle": meta["particle"], "layer_name": layer["layer_name"], "edep_MeV_per_primary": layer["edep_MeV"] / max(meta["events"], 1), "niel_diagnostic_MeV_per_primary": layer.get("niel_diagnostic_MeV", layer.get("niel_MeV", 0.0)) / max(meta["events"], 1), "niel_transport_MeV_per_primary": layer.get("niel_transport_MeV", 0.0) / max(meta["events"], 1)})
    if not response:
        raise SystemExit("no layer_summary.csv found; run matrix first")
    response_frame = pd.DataFrame(response)
    out = []
    for particle in sorted({str(row["particle"]) for row in rows}):
        spectral = [row for row in rows if str(row["particle"]) == particle]
        for layer_name in response_frame["layer_name"].unique():
            total_edep = total_niel_diagnostic = total_niel_transport = 0.0
            for left, right in zip(spectral[:-1], spectral[1:]):
                energy = math.sqrt(float(left["energy_MeV"]) * float(right["energy_MeV"]))
                flux = 0.5 * (float(left["flux_omni_cm-2_s-1_MeV-1"]) + float(right["flux_omni_cm-2_s-1_MeV-1"]))
                nearest = response_frame[(response_frame.particle == particle) & (response_frame.layer_name == layer_name)]
                if nearest.empty:
                    continue
                point = nearest.iloc[(nearest.energy_MeV - energy).abs().argsort().iloc[0]]
                width = float(right["energy_MeV"]) - float(left["energy_MeV"])
                total_edep += duration_s * plane_factor * flux * width * float(point.edep_MeV_per_primary)
                total_niel_diagnostic += duration_s * plane_factor * flux * width * float(point.niel_diagnostic_MeV_per_primary)
                total_niel_transport += duration_s * plane_factor * flux * width * float(point.niel_transport_MeV_per_primary)
            out.append({"particle": particle, "layer_name": layer_name, "duration_s": duration_s, "edep_MeV": total_edep, "niel_diagnostic_MeV": total_niel_diagnostic, "niel_transport_MeV": total_niel_transport})
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(out).to_csv(output, index=False)
    print(f"wrote {output}")
    return 0


def _layer_areal_density(manifest: dict[str, Any], layer_name: str) -> float:
    for layer in manifest.get("layers", []):
        if layer["name"] == layer_name:
            return float(layer["density_g_cm3"]) * float(layer["thickness_nm"]) * 1e-7
    raise ValueError(f"layer metadata missing for {layer_name}")


def cmd_fluence(args: argparse.Namespace) -> int:
    import pandas as pd

    response_root = Path(args.response)
    fluences = [float(value) for value in args.fluence]
    rows = []
    summary_paths = sorted(response_root.glob("*MeV*/layer_summary.csv"))
    if (response_root / "layer_summary.csv").exists():
        summary_paths = [response_root / "layer_summary.csv"]
    for summary_path in summary_paths:
        manifest_path = summary_path.parent / "manifest.json"
        if not manifest_path.exists():
            continue
        manifest = read_json(manifest_path)
        summary = pd.read_csv(summary_path)
        for _, layer in summary.iterrows():
            areal_density = _layer_areal_density(manifest, layer.layer_name)
            edep_per_primary = float(layer.edep_MeV) / max(float(manifest["events"]), 1.0)
            ionizing_per_primary = float(layer.get("edep_ionizing_MeV", layer.edep_MeV)) / max(float(manifest["events"]), 1.0)
            niel_diagnostic_per_primary = float(layer.get("niel_diagnostic_MeV", layer.get("niel_MeV", 0.0))) / max(float(manifest["events"]), 1.0)
            niel_transport_per_primary = float(layer.get("niel_transport_MeV", 0.0)) / max(float(manifest["events"]), 1.0)
            # Compact scorers store standard errors of the event-level mean,
            # so these values are already in per-primary units.
            edep_per_primary_se = float(layer.get("edep_standard_error_MeV", float("nan")))
            ionizing_per_primary_se = float(layer.get("edep_ionizing_standard_error_MeV", float("nan")))
            niel_diagnostic_per_primary_se = float(layer.get("niel_diagnostic_standard_error_MeV", float("nan")))
            niel_transport_per_primary_se = float(layer.get("niel_transport_standard_error_MeV", float("nan")))
            electron_without_displacement_model = str(manifest.get("particle", "")) == "electron"
            legacy_ddd_unavailable = (electron_without_displacement_model or
                                      manifest.get("silicon_niel_mode") == "si_proton_hybrid_v1")
            evidence_status = str(manifest.get("evidence_status", "transport_only"))
            reference_kind = "Geant4 transport"
            events = int(manifest.get("events", 0))
            statistical_level = ("приёмочная статистика одного запуска; независимые seeds должны быть агрегированы отдельно"
                                 if events >= 100000 else "пилотная статистика (<100000 событий)")
            pce_status = "физический отклик рассчитан, работоспособность не определена"
            if electron_without_displacement_model:
                pce_status = "для электронов рассчитан TID; DDD→PCE калибровка отсутствует"
            elif evidence_status in {"validated", "experiment_calibrated"}:
                # This is deliberately only a provenance label.  Numeric PCE
                # can be emitted solely by ``pvspace classify`` after it has
                # passed its architecture/particle/SD evidence gates.
                pce_status = "требуется отдельный pvspace classify с проверенной экспериментальной калибровкой"
            for fluence in fluences:
                rows.append({
                    "run": manifest["name"], "particle": manifest["particle"],
                    "energy_MeV": manifest["energy_MeV"], "layer_name": layer.layer_name,
                    "source": "Geant4 run manifest + layer_summary.csv",
                    "definition": "TID: ионизирующее энерговыделение/масса; diagnostic NIEL: G4NIELCalculator; transport NIEL: GetNonIonizingEnergyDeposit",
                    "geometry_match": "геометрия текущего run.json; внешнее совпадение не заявлено",
                    "statistical_level": statistical_level,
                    "validation_status": evidence_status,
                    "reference_kind": reference_kind, "evidence_status": evidence_status,
                    "pce_status_ru": pce_status,
                    "fluence_cm-2": fluence, "areal_density_g_cm-2": areal_density,
                    "edep_MeV_per_primary": edep_per_primary,
                    "edep_MeV_per_primary_standard_error": edep_per_primary_se,
                    "edep_ionizing_MeV_per_primary": ionizing_per_primary,
                    "edep_ionizing_MeV_per_primary_standard_error": ionizing_per_primary_se,
                    "niel_diagnostic_MeV_per_primary": niel_diagnostic_per_primary,
                    "niel_diagnostic_MeV_per_primary_standard_error": niel_diagnostic_per_primary_se,
                    "niel_transport_MeV_per_primary": niel_transport_per_primary,
                    "niel_transport_MeV_per_primary_standard_error": niel_transport_per_primary_se,
                    "absorbed_dose_total_Gy": edep_per_primary * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "absorbed_dose_total_standard_error_Gy": edep_per_primary_se * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "tid_Gy": ionizing_per_primary * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "tid_standard_error_Gy": ionizing_per_primary_se * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "ddd_MeV_g": float("nan") if legacy_ddd_unavailable else niel_diagnostic_per_primary * fluence / areal_density,
                    "ddd_standard_error_MeV_g": float("nan") if legacy_ddd_unavailable else niel_diagnostic_per_primary_se * fluence / areal_density,
                    "ddd_transport_MeV_g": float("nan") if legacy_ddd_unavailable else niel_transport_per_primary * fluence / areal_density,
                    "ddd_transport_standard_error_MeV_g": float("nan") if legacy_ddd_unavailable else niel_transport_per_primary_se * fluence / areal_density,
                    "ddd_definition": ("контроль Si: прежнюю DDD не использовать; гибридная оценка отдельно в silicon_niel.json" if manifest.get("silicon_niel_mode") == "si_proton_hybrid_v1" else
                                       "для электронов DDD не рассчитана: требуется отдельная модель electron–nucleus NIEL" if electron_without_displacement_model else
                                       "диагностическая NIEL: до отдельной валидации не использовать для PCE"),
                })
    if not rows:
        raise SystemExit("не найдены layer_summary.csv для fluence-агрегации")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(output, index=False)
    print(f"записано: {output}")
    return 0


def cmd_energy_balance(args: argparse.Namespace) -> int:
    """Audit an EM-slab energy budget from compact event outcomes.

    The check is intentionally limited to electron/photon transport.  It is a
    regression diagnostic for scorer conservation, not an assertion that a
    proton nuclear interaction has no Q-value, recoil rest mass or unresolved
    atomic binding energy.
    """
    import pandas as pd

    result_dir = Path(args.result)
    manifest_path = result_dir / "manifest.json"
    summary_path = result_dir / "layer_summary.csv"
    if not manifest_path.exists() or not summary_path.exists():
        raise SystemExit("нужны manifest.json и layer_summary.csv выбранного запуска")
    manifest = read_json(manifest_path)
    outcomes = _read_compact_scores(result_dir, "outcomes", [
        "event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm",
        "primary_path_nm", "primary_kinetic_loss_MeV", "primary_max_depth_nm",
        "terminal_layer", "escaped_kinetic_energy_MeV",
    ])
    if outcomes.empty or "escaped_kinetic_energy_MeV" not in outcomes:
        raise SystemExit("этот результат создан старым scorer без escaped_kinetic_energy_MeV; перезапустите его")
    summary = pd.read_csv(summary_path)
    events = int(manifest["events"])
    initial = float(manifest["energy_MeV"])
    deposited = float(summary["edep_MeV"].sum()) / events
    escaped = float(outcomes["escaped_kinetic_energy_MeV"].sum()) / events
    residual = initial - deposited - escaped
    relative = abs(residual) / max(initial, 1e-30)
    applicable = str(manifest.get("particle")) == "electron"
    result = {
        "result_dir": str(result_dir), "particle": manifest.get("particle"),
        "initial_kinetic_MeV_per_primary": initial,
        "deposited_MeV_per_primary": deposited,
        "escaped_kinetic_MeV_per_primary": escaped,
        "residual_MeV_per_primary": residual,
        "relative_residual": relative,
        "criterion": "≤ 1% только для electron EM-slab",
        "applicable": applicable,
        "status_ru": ("пройден" if applicable and relative <= 0.01 else
                      "не пройден" if applicable else
                      "информативно, но не критерий для протонов/ядерных процессов"),
        "note_ru": "Баланс использует только кинетические энергии, ушедшие из мира. Для протонов он не учитывает ядерные Q-значения/связанные энергии и не является критерием валидации NIEL.",
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_json(output, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["status_ru"] != "не пройден" else 1


def cmd_validate(args: argparse.Namespace) -> int:
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]
    errors = []
    for material_id, material in materials.items():
        if float(material["density_g_cm3"]) <= 0 or any(float(value) <= 0 for value in material["atoms"].values()):
            errors.append(f"материал {material_id}: некорректная плотность или состав")
        if material.get("density_assumed"):
            density_range = material.get("density_range_g_cm3", [])
            if len(density_range) != 2 or not (
                float(density_range[0]) <= float(material["density_g_cm3"]) <= float(density_range[1])
            ):
                errors.append(f"материал {material_id}: assumed-плотность без корректного диапазона чувствительности")
    for device_id, device in devices.items():
        if not device.get("layers"):
            errors.append(f"устройство {device_id}: нет слоёв")
        for layer in device.get("layers", []):
            if layer["material"] not in materials:
                errors.append(f"устройство {device_id}: неизвестный материал {layer['material']}")
            if layer.get("assumed") and not layer.get("range_nm"):
                errors.append(f"устройство {device_id}, слой {layer['name']}: assumed без диапазона чувствительности")
    expected_triple = {"Cs": 0.05, "C": 0.95, "H": 4.9115, "N": 1.7385, "Pb": 1.0, "I": 2.49, "Br": 0.51}
    if materials.get("TRIPLE_CATION", {}).get("atoms") != expected_triple:
        errors.append("TRIPLE_CATION не соответствует опубликованной формуле Kirmani")
    active_campaign = read_json(ROOT / "config/campaigns/material_screening.json")
    active_ids = {item.get("material") for item in active_campaign.get("runs", [])}
    expected_active = {"MAPbI3", "FAPbI3", "CsPbI3", "TRIPLE_CATION"}
    if active_ids != expected_active:
        errors.append("активная матрица должна содержать ровно четыре перовскита дипломной постановки")
    if any(not materials.get(material_id, {}).get("perovskite_active") for material_id in active_ids):
        errors.append("в активной матрице присутствует неперовскитный материал")
    registry = _parameter_registry() if (ROOT / "data/reference/parameter_registry.json").exists() else {}
    registered = {item.get("id") for item in registry.get("parameters", [])}
    if not {"edep", "eion", "tid", "niel_transport", "niel_diagnostic", "ddd", "pka", "ed", "dpa", "pce"}.issubset(registered):
        errors.append("реестр параметров не содержит обязательные обозначения")
    if args.suite in {"references", "all"}:
        errors.extend(check_references(ROOT / "data" / "reference"))
    result = {"status": "ok" if not errors else "failed", "suite": args.suite, "errors": errors, "materials": len(materials), "devices": len(devices), "orbit_model": False, "temperature_model": False, "lunar_model": False}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_json(output, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if not errors else 1


def cmd_audit(args: argparse.Namespace) -> int:
    """Validate run schemas and identify results made by a stale model/config."""
    from jsonschema import Draft202012Validator

    schema_path = ROOT / "config/schema/run.schema.json"
    validator = Draft202012Validator(read_json(schema_path))
    config_records = []
    for path in sorted((ROOT / "config/runs").glob("*.json")):
        data = read_json(path)
        errors = sorted(validator.iter_errors(data), key=lambda item: list(item.path))
        config_records.append({"path": str(path.relative_to(ROOT)), "status": "ok" if not errors else "invalid",
                               "errors": [error.message for error in errors]})
    result_records = []
    for manifest_path in sorted(Path(args.results).glob("**/manifest.json")):
        try:
            manifest = read_json(manifest_path)
            checksums = manifest.get("source_checksums")
            if int(manifest.get("schema_version", 0)) < 2 or not checksums:
                result_records.append({"path": str(manifest_path), "status": "legacy", "reason": "нет schema_version=2 или checksum"})
                continue
            stale_reason = []
            for label, item in checksums.items():
                source = Path(item.get("path", ""))
                if not source.exists():
                    stale_reason.append(f"{label}: источник отсутствует")
                elif _sha256(source) != item.get("sha256"):
                    stale_reason.append(f"{label}: checksum изменился")
            binary = manifest.get("binary", {})
            binary_path = Path(binary.get("path", ""))
            if not binary_path.exists() or _sha256(binary_path) != binary.get("sha256"):
                stale_reason.append("Geant4 executable изменился")
            result_records.append({"path": str(manifest_path), "status": "stale" if stale_reason else "current",
                                   "reason": "; ".join(stale_reason)})
        except (OSError, ValueError, json.JSONDecodeError) as error:
            result_records.append({"path": str(manifest_path), "status": "invalid", "reason": str(error)})
    status = "ok" if all(item["status"] == "ok" for item in config_records) else "failed"
    result = {"status": status, "run_configurations": config_records, "results": result_records,
              "summary": {key: sum(1 for item in result_records if item["status"] == key)
                          for key in ("current", "stale", "legacy", "invalid")}}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_json(output, result)
    print(json.dumps(result["summary"], ensure_ascii=False))
    return 0 if status == "ok" else 1


def cmd_references(args: argparse.Namespace) -> int:
    root = Path(args.output)
    if args.action == "fetch":
        files = fetch_nist(root)
        provenance = write_provenance(root, files)
        print(f"получены снимки NIST: {len(files)} файлов; provenance: {provenance}")
        return 0
    errors = check_references(root)
    if errors:
        print("проверка источников не пройдена:\n" + "\n".join(f"- {item}" for item in errors))
        return 1
    print("проверка источников пройдена")
    return 0


def _geant4_environment() -> dict[str, str]:
    environment = os.environ.copy()
    data_root = ROOT / ".mamba/env/share/Geant4/data"
    datasets = {
        "G4PARTICLEHPDATA": data_root / "G4TENDL1.4", "G4PROTONHPDATA": data_root / "G4TENDL1.4/Proton",
        "G4NEUTRONHPDATA": data_root / "NDL4.7.1", "G4ENSDFSTATEDATA": data_root / "ENSDFSTATE3.0",
        "G4LEDATA": data_root / "EMLOW8.8", "G4LEVELGAMMADATA": data_root / "PhotonEvaporation6.1.2",
        "G4RADIOACTIVEDATA": data_root / "RadioactiveDecay6.1.2", "G4PARTICLEXSDATA": data_root / "PARTICLEXS4.2",
        "G4SAIDXSDATA": data_root / "SAIDDATA2.0",
    }
    for key, value in datasets.items():
        if key not in environment and value.exists():
            environment[key] = str(value)
    return environment


def cmd_run(args: argparse.Namespace) -> int:
    """Run one config with the complete Geant4 data environment and provenance."""
    if not 1 <= int(args.threads) <= 6:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 6 для текущего компьютера")
    config = Path(args.config).resolve()
    binary = Path(args.binary).resolve()
    output = Path(args.output).resolve()
    if not config.exists():
        raise SystemExit(f"не найден run.json: {config}")
    if not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    if output.exists() and any(output.iterdir()):
        raise SystemExit(f"каталог результата уже не пуст: {output}; выберите новый --output")
    subprocess.run([str(binary), "--config", str(config), "--output", str(output),
                    "--threads", str(args.threads), "--seed", str(args.seed)],
                   check=True, env=_geant4_environment())
    summarise_result(output)
    _enrich_manifest(output, config, binary)
    print(f"воспроизводимый запуск готов: {output}")
    return 0


def _log_interp(frame, energy: float, column: str) -> float:
    import numpy as np
    x = frame["energy_MeV"].to_numpy(dtype=float)
    y = frame[column].to_numpy(dtype=float)
    return float(np.exp(np.interp(np.log(energy), np.log(x), np.log(y))))


def _xlsx_first_sheet_rows(source: Path) -> list[list[str]]:
    """Read the small publisher XLSX source-data files without an extra dependency.

    Springer source-data workbooks are ordinary XLSX archives.  Keeping this
    reader in the project avoids a hidden ``openpyxl`` dependency and preserves
    the publisher-provided table verbatim before it is converted to CSV.
    """
    namespace = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(source) as archive:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))
            shared = ["".join(node.text or "" for node in item.iter(namespace + "t"))
                      for item in strings.findall(namespace + "si")]
        sheet = ElementTree.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    rows: list[list[str]] = []
    for row in sheet.findall(".//" + namespace + "row"):
        values: list[str] = []
        for cell in row.findall(namespace + "c"):
            raw = cell.find(namespace + "v")
            value = "" if raw is None or raw.text is None else raw.text
            if cell.get("t") == "s" and value:
                value = shared[int(value)]
            values.append(value)
        if any(value != "" for value in values):
            rows.append(values)
    return rows


def _publisher_source_zip_path(value: str) -> Path:
    path = Path(value).resolve()
    if not path.exists() or not zipfile.is_zipfile(path):
        raise SystemExit(f"не найден корректный publisher Source Data ZIP: {path}")
    return path


def cmd_import_kirmani_source(args: argparse.Namespace) -> int:
    """Convert official Kirmani Source Data XLSX files into auditable long CSV.

    Values are not assigned a new unit: the figure-axis unit and column label
    are preserved exactly.  That makes the importer useful for profile-shape
    validation while avoiding a false conversion of SRIM quantities to Geant4
    NIEL/DDD.
    """
    import pandas as pd

    source = _publisher_source_zip_path(args.source)
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    figures = {
        "1C": ("Source Data_Figure 1C.xlsx", "NIEL profile curve value"),
        "1D": ("Source Data_Figure 1D.xlsx", "IEL profile curve value"),
    }
    records: list[dict[str, Any]] = []
    with zipfile.ZipFile(source) as archive:
        available = set(archive.namelist())
        for figure, (member, quantity) in figures.items():
            if member not in available:
                raise SystemExit(f"в Source Data отсутствует {member}")
            extracted = output / member
            extracted.write_bytes(archive.read(member))
            rows = _xlsx_first_sheet_rows(extracted)
            extracted.unlink()
            if len(rows) < 2 or len(rows[0]) < 2:
                raise SystemExit(f"не удалось прочитать таблицу {member}")
            headers = rows[0]
            for row in rows[1:]:
                try:
                    depth_angstrom = float(row[0])
                except (IndexError, ValueError):
                    continue
                for index, value in enumerate(row[1:], start=1):
                    if not value or index >= len(headers):
                        continue
                    try:
                        curve_value = float(value)
                    except ValueError:
                        continue
                    records.append({
                        "source_doi": "10.1038/s41467-024-44876-1",
                        "source_figure": f"Figure {figure}",
                        "source_workbook": member,
                        "quantity": quantity,
                        "depth_angstrom": depth_angstrom,
                        "depth_nm": depth_angstrom / 10.0,
                        "curve_label": headers[index],
                        "published_curve_value": curve_value,
                        "axis_unit": "как в официальном Source Data; не преобразовано программой",
                        "source": "official publisher Source Data",
                        "definition": "SRIM curve as published; not Geant4 NIEL",
                        "geometry_match": "требует проверки перед сравнением",
                        "statistical_level": "опубликованные детерминированные curve data",
                        "validation_status": "reference input",
                    })
    frame = pd.DataFrame(records)
    for figure in figures:
        subset = frame[frame["source_figure"] == f"Figure {figure}"]
        subset.to_csv(output / f"kirmani_2024_figure{figure.lower()}_source.csv", index=False)
    manifest = {
        "doi": "10.1038/s41467-024-44876-1",
        "source_zip": str(source),
        "source_zip_sha256": _sha256(source),
        "imported_utc": datetime.now(timezone.utc).isoformat(),
        "files": [f"kirmani_2024_figure{figure.lower()}_source.csv" for figure in figures],
        "restriction_ru": "Значения сохранены с исходными labels и без переопределения единиц. Они применимы к profile-shape/integral comparison только после подтверждения одинаковой геометрии и определения величины.",
    }
    write_json(output / "kirmani_2024_source_import_manifest.json", manifest)
    print(f"официальные Source Data Kirmani импортированы: {output}")
    return 0


def cmd_experimental_degradation_report(args: argparse.Namespace) -> int:
    """Create a Russian PCE evidence report without using Geant4 as a proxy PCE model."""
    import html
    import pandas as pd
    import plotly.graph_objects as go
    from plotly.offline import get_plotlyjs

    data = Path(args.data)
    if not data.exists():
        raise SystemExit(f"не найдена таблица экспериментальной деградации: {data}")
    frame = pd.read_csv(data)
    required = {"device", "material", "particle", "energy_MeV", "fluence_cm-2", "pce_remaining_factor", "remaining_factor_sigma", "source_doi"}
    missing = sorted(required.difference(frame.columns))
    if missing:
        raise SystemExit(f"в PCE-таблице отсутствуют поля: {missing}")
    figure = go.Figure()
    summaries: list[dict[str, Any]] = []
    for device, subset in frame.groupby("device", dropna=False):
        ordered = subset.sort_values("fluence_cm-2")
        eligible = ordered[ordered.get("usable_for_bootstrap", False).fillna(False).astype(bool)] if "usable_for_bootstrap" in ordered else ordered.iloc[0:0]
        ddd_available = eligible.dropna(subset=["ddd_reference_MeV_g"])
        status = "только экспериментальные remaining factors"
        fit_note = "DDD→PCE не строится"
        if "Sb2S3_300keV" == str(device):
            status = "немонотонная серия: возможен IEL/annealing; монотонный DDD-fit запрещён"
            fit_note = "не строится из-за немонотонности"
        elif len(ddd_available) >= 3:
            values = ddd_available.sort_values("ddd_reference_MeV_g")["pce_remaining_factor"].to_numpy()
            monotonic = bool((values[1:] <= values[:-1] + 1e-12).all())
            if monotonic:
                model = fit_log_ddd(ddd_available["ddd_reference_MeV_g"], ddd_available["pce_remaining_factor"])
                status = "литературная протонная DDD→PCE-калибровка доступна; Geant4 DDD подключать запрещено до NIEL benchmark"
                fit_note = f"RMS fit={model.residual_rms:.3f}; C={model.coefficient:.3g}; Dx={model.scale_MeV_g:.3g} МэВ/г"
            else:
                status = "немонотонная серия: монотонный DDD-fit запрещён"
                fit_note = "не строится из-за немонотонности"
        figure.add_trace(go.Scatter(
            x=ordered["fluence_cm-2"], y=ordered["pce_remaining_factor"],
            error_y={"type": "data", "array": ordered["remaining_factor_sigma"], "visible": True},
            mode="markers+lines", name=str(device),
            hovertemplate="fluence=%{x:.3e} см⁻²<br>R_PCE=%{y:.3f}<extra>" + html.escape(str(device)) + "</extra>",
        ))
        summaries.append({"Устройство": device, "Материал": ordered["material"].iloc[0], "Энергия, МэВ": float(ordered["energy_MeV"].iloc[0]), "Точек": len(ordered), "Статус доказательств": status, "DDD/PCE": fit_note, "DOI": ordered["source_doi"].iloc[0]})
    figure.update_layout(title="Экспериментальная деградация PCE: отдельное evidence, не Geant4-прогноз", xaxis_type="log", xaxis_title="Fluence, протонов/см²", yaxis_title="PCE remaining factor", yaxis_range=[0, 1.15], height=580)
    table = pd.DataFrame(summaries).to_html(index=False, escape=True)
    html_report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Экспериментальная деградация PCE</title><style>body{{font:17px/1.55 system-ui;max-width:1180px;margin:32px auto;padding:0 22px;color:#17212b}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #c7d1d8;padding:8px;vertical-align:top}}th{{background:#e8f0f6}}.note{{background:#fff4cd;border-left:5px solid #d69b00;padding:14px}}</style><script>{get_plotlyjs()}</script><body><h1>Экспериментальная деградация PCE</h1><p class='note'><b>Методическое ограничение:</b> график построен только по опубликованным PCE до/после облучения и их разбросу. Он не использует Geant4 NIEL как вход PCE-модели. Связь с Geant4 разрешается только после совпадения определения повреждающей энергии с SR-NIEL/SRIM benchmark.</p>{figure.to_html(full_html=False, include_plotlyjs=False)}<h2>Статус серий</h2>{table}<h2>Формула</h2><p><code>R_PCE = PCE_after / PCE_before</code>; для независимых опубликованных разбросов <code>σ_R = R·√((σ_after/PCE_after)² + (σ_before/PCE_before)²)</code>. Число образцов в Tables S1–S4 не сообщено, поэтому интервал описывает опубликованный разброс, а не реконструкцию сырых измерений.</p></body></html>"""
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html_report, encoding="utf-8")
    pd.DataFrame(summaries).to_csv(output.with_suffix(".csv"), index=False)
    print(f"русский PCE evidence report: {output}")
    return 0


def cmd_tandem_evidence_report(args: argparse.Namespace) -> int:
    """Join the Lang qualitative experiment with separate Geant4 subcell dose rows.

    The report deliberately does not turn the higher Si response into a causal
    PCE prediction.  It documents whether the transport pattern is compatible
    with the authors' qualitative attribution to the silicon subcell.
    """
    import pandas as pd

    experiment_path = Path(args.experiment)
    fluence_path = Path(args.fluence)
    if not experiment_path.exists() or not fluence_path.exists():
        raise SystemExit("tandem evidence report требует существующие experimental CSV и Geant4 fluence CSV")
    experiment = pd.read_csv(experiment_path)
    transport = pd.read_csv(fluence_path)
    selected = transport[transport["layer_name"].isin(["perovskite", "silicon_SHJ"])].copy()
    if selected.empty:
        raise SystemExit("Geant4 fluence CSV не содержит одновременно perovskite и silicon_SHJ")
    selected["source"] = "Geant4 transport response"
    selected["definition"] = "слойный TID и две раздельные NIEL-оценки; не PCE"
    selected["geometry_match"] = "номинальный Lang stack; thin layers partly assumed"
    selected["statistical_level"] = selected.get("statistical_level", "см. manifest")
    selected["validation_status"] = "qualitative transport comparison only"
    paired = selected.pivot_table(index="fluence_cm-2", columns="layer_name", values=["tid_Gy", "ddd_transport_MeV_g"], aggfunc="first")
    paired.columns = [f"{metric}_{layer}" for metric, layer in paired.columns]
    paired = paired.reset_index()
    required_columns = {"tid_Gy_perovskite", "tid_Gy_silicon_SHJ", "ddd_transport_MeV_g_perovskite", "ddd_transport_MeV_g_silicon_SHJ"}
    if required_columns.issubset(paired.columns):
        paired["Si_TID_above_perovskite"] = paired["tid_Gy_silicon_SHJ"] > paired["tid_Gy_perovskite"]
        paired["Si_transport_DDD_above_perovskite"] = paired["ddd_transport_MeV_g_silicon_SHJ"] > paired["ddd_transport_MeV_g_perovskite"]
        compatible = bool(paired["Si_TID_above_perovskite"].all() and paired["Si_transport_DDD_above_perovskite"].all())
        compatibility = ("совместимо по направлению: Si-SHJ имеет больший TID и transport DDD во всех общих флюенсах"
                         if compatible else "не подтверждено по направлению: хотя бы одна Geant4-метрика не выше в Si-SHJ")
    else:
        compatible = False
        compatibility = "не вычислено: в Geant4 CSV отсутствует одна из субячеек или метрик"
    exp_table = experiment.rename(columns={"device_id": "Устройство", "energy_MeV": "Энергия, МэВ", "fluence_cm-2": "Fluence, см⁻²", "metric": "Метрика", "remaining_factor": "Remaining factor", "source_location": "Источник"})
    dose_table = selected.rename(columns={"layer_name": "Слой", "fluence_cm-2": "Fluence, см⁻²", "tid_Gy": "TID, Гр", "ddd_MeV_g": "DDD diagnostic, МэВ/г", "ddd_transport_MeV_g": "DDD transport, МэВ/г", "pce_status_ru": "Статус PCE"})
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    paired_table = paired.to_html(index=False, escape=True, float_format=lambda value: f"{value:.6g}")
    html = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Lang: tandem evidence</title><style>body{{font:17px/1.55 system-ui;max-width:1180px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse;width:100%;margin:1em 0}}td,th{{border:1px solid #c7d1d8;padding:8px;vertical-align:top}}th{{background:#e8f0f6}}.note{{background:#fff4cd;border-left:5px solid #d69b00;padding:14px}}</style><h1>Perovskite/Si-SHJ tandem: Geant4 и Lang et al.</h1><p class='note'><b>Качественный benchmark.</b> Lang et al. сообщают, что при 68 МэВ протонах tandem быстро теряет PCE примерно до 1% и Jsc примерно до 2% уже около 1×10¹¹ p/см², преимущественно из-за Si-SHJ. Geant4 ниже показывает отдельный физический отклик слоёв, но не доказывает причинность и не даёт прогноз PCE.</p><h2>Эксперимент</h2>{exp_table.to_html(index=False, escape=True)}<h2>Geant4: отдельные субячейки</h2>{dose_table.to_html(index=False, escape=True, float_format=lambda value: f'{value:.6g}')}<h2>Проверка направления эффекта</h2><p><b>{compatibility}.</b> Это сравнение нормированных на массу доз в одном номинальном стеке; оно не доказывает, что именно рассчитанная DDD вызвала экспериментальное падение PCE.</p>{paired_table}<h2>Вывод</h2><p>Количественный PCE fit запрещён: доступна лишь одна приблизительная experimental точка без интервала. Для итоговой PCE-классификации необходимы минимум три source-derived точки одной архитектуры, их разброс и пройденный Geant4↔литература benchmark определения DDD.</p></html>"""
    output.write_text(html, encoding="utf-8")
    selected.to_csv(output.with_suffix(".csv"), index=False)
    paired.to_csv(output.with_name(output.stem + "-subcell-comparison.csv"), index=False)
    print(f"русский tandem evidence report: {output}")
    return 0


def cmd_import_digitized_profile(args: argparse.Namespace) -> int:
    """Validate and enrich a manually digitised literature profile as secondary evidence."""
    import pandas as pd

    source = Path(args.input)
    metadata_path = Path(args.metadata)
    if not source.exists() or not metadata_path.exists():
        raise SystemExit("для импортирования нужны существующие --input CSV и --metadata JSON")
    frame = pd.read_csv(source)
    metadata = read_json(metadata_path)
    required = {"material", "particle", "energy_MeV", "depth_nm"}
    value_columns = [column for column in ("niel_MeV_cm2_g", "iel_MeV_cm2_g", "curve_value") if column in frame.columns]
    missing = sorted(required.difference(frame.columns))
    if missing or not value_columns:
        raise SystemExit("CSV digitisation требует material, particle, energy_MeV, depth_nm и niel_MeV_cm2_g/iel_MeV_cm2_g/curve_value")
    metadata_required = {"source_doi", "source_figure", "digitisation_method", "x_uncertainty_nm", "y_relative_uncertainty"}
    absent_metadata = sorted(metadata_required.difference(metadata))
    if absent_metadata:
        raise SystemExit(f"metadata JSON не содержит: {absent_metadata}")
    if float(metadata["x_uncertainty_nm"]) < 0 or float(metadata["y_relative_uncertainty"]) < 0:
        raise SystemExit("неопределённости оцифровки должны быть неотрицательны")
    for column in value_columns:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame["depth_nm"] = pd.to_numeric(frame["depth_nm"], errors="coerce")
    frame = frame.dropna(subset=["depth_nm", *value_columns]).sort_values("depth_nm")
    if len(frame) < 3 or (frame["depth_nm"].diff().dropna() <= 0).any():
        raise SystemExit("оцифрованный профиль требует минимум три строго возрастающие точки depth_nm")
    frame["source"] = "digitised secondary literature profile"
    frame["definition"] = metadata.get("definition", "оцифрованный SRIM/SR-NIEL профиль; не первичный численный source data")
    frame["geometry_match"] = metadata.get("geometry_match", "не подтверждено")
    frame["statistical_level"] = "secondary evidence with digitisation uncertainty"
    frame["validation_status"] = "secondary reference; not standalone acceptance"
    frame["source_doi"] = metadata["source_doi"]
    frame["source_figure"] = metadata["source_figure"]
    frame["digitisation_method"] = metadata["digitisation_method"]
    frame["x_uncertainty_nm"] = float(metadata["x_uncertainty_nm"])
    frame["y_relative_uncertainty"] = float(metadata["y_relative_uncertainty"])
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output, index=False)
    provenance = dict(metadata)
    provenance.update({"input": str(source), "input_sha256": _sha256(source), "output": str(output), "rows": int(len(frame)), "restriction_ru": "Оцифрованный профиль — secondary evidence; он не может единолично пройти acceptance gate."})
    write_json(output.with_suffix(".json"), provenance)
    print(f"оцифрованный профиль импортирован как secondary evidence: {output}")
    return 0


def cmd_compare_profile(args: argparse.Namespace) -> int:
    """Compare a Geant4 depth profile with a source/digitised curve by shape.

    A normalized comparison is deliberate: the input curve may have a different
    published unit.  It reports peak position and NRMSE, but never converts a
    secondary digitisation into an acceptance pass.
    """
    import html
    import numpy as np
    import pandas as pd

    result_dir = Path(args.result)
    reference_path = Path(args.reference)
    depth_path = result_dir / "depth_profile.csv"
    manifest_path = result_dir / "manifest.json"
    if not depth_path.exists() or not manifest_path.exists() or not reference_path.exists():
        raise SystemExit("для profile compare нужны result/depth_profile.csv, manifest.json и reference CSV")
    depth = pd.read_csv(depth_path)
    reference = pd.read_csv(reference_path)
    if args.value_column not in reference.columns or "depth_nm" not in reference.columns:
        raise SystemExit("reference CSV не содержит depth_nm или выбранную --value-column")
    if args.metric not in depth.columns:
        raise SystemExit(f"Geant4 depth profile не содержит метрику {args.metric}")
    if args.layer:
        depth = depth[depth["layer_name"] == args.layer].copy()
    else:
        manifest = read_json(manifest_path)
        offsets: dict[str, float] = {}
        offset = 0.0
        for layer in manifest.get("layers", []):
            offsets[layer["name"]] = offset
            offset += float(layer["thickness_nm"])
        depth = depth.copy()
        depth["depth_nm"] = depth.apply(lambda row: float(row["depth_nm"]) + offsets.get(str(row["layer_name"]), 0.0), axis=1)
    if args.curve_label:
        if "curve_label" not in reference.columns:
            raise SystemExit("--curve-label задан, но reference не имеет curve_label")
        reference = reference[reference["curve_label"] == args.curve_label].copy()
    geant = depth.groupby("depth_nm", as_index=False)[args.metric].sum().sort_values("depth_nm")
    reference = reference[["depth_nm", args.value_column]].dropna().sort_values("depth_nm")
    if len(geant) < 3 or len(reference) < 3:
        raise SystemExit("для profile compare необходимо минимум три точки в каждом профиле")
    low = max(float(geant["depth_nm"].min()), float(reference["depth_nm"].min()))
    high = min(float(geant["depth_nm"].max()), float(reference["depth_nm"].max()))
    grid = reference[(reference["depth_nm"] >= low) & (reference["depth_nm"] <= high)]["depth_nm"].to_numpy(dtype=float)
    if grid.size < 3:
        raise SystemExit("профили не имеют достаточно общей области глубин")
    g_values = np.interp(grid, geant["depth_nm"], geant[args.metric])
    r_values = np.interp(grid, reference["depth_nm"], reference[args.value_column])
    g_area = float(np.trapezoid(g_values, grid)); r_area = float(np.trapezoid(r_values, grid))
    if g_area <= 0 or r_area <= 0:
        raise SystemExit("интеграл одного из профилей неположителен")
    g_norm, r_norm = g_values / g_area, r_values / r_area
    peak_g = float(grid[int(np.argmax(g_norm))]); peak_r = float(grid[int(np.argmax(r_norm))])
    nrmse = float(np.sqrt(np.mean((g_norm - r_norm) ** 2)) / max(float(np.max(r_norm)), 1e-30))
    source_kind = str(reference.get("source", pd.Series(["published source data"])).iloc[0])
    secondary = "digitised" in source_kind.lower()
    comparison = pd.DataFrame({"depth_nm": grid, "geant4_normalized": g_norm, "reference_normalized": r_norm, "residual": g_norm - r_norm})
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(output.with_suffix(".csv"), index=False)
    status = "secondary comparison; not acceptance" if secondary else "shape comparison; requires confirmed geometry and definition"
    summary = {"result": str(result_dir), "reference": str(reference_path), "layer": args.layer or "full stack", "metric": args.metric, "value_column": args.value_column, "curve_label": args.curve_label, "peak_geant4_nm": peak_g, "peak_reference_nm": peak_r, "peak_delta_nm": peak_g - peak_r, "nrmse_normalized": nrmse, "geometry_match": args.geometry_match, "source": source_kind, "definition": "normalized profile-shape comparison only", "statistical_level": "depends on Geant4 run and reference provenance", "validation_status": status}
    write_json(output.with_suffix(".json"), summary)
    html_report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Сравнение глубинных профилей</title><style>body{{font:17px/1.55 system-ui;max-width:1050px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse}}td,th{{border:1px solid #c7d1d8;padding:8px}}th{{background:#e8f0f6}}.note{{background:#fff4cd;border-left:5px solid #d69b00;padding:14px}}</style><h1>Geant4 и литературный глубинный профиль</h1><p class='note'><b>Это сравнение формы, а не абсолютной NIEL.</b> Оба профиля нормированы на собственный интеграл. Для оцифровки это только secondary evidence; результат не может самостоятельно пройти acceptance gate.</p><table><tr><th>Показатель</th><th>Значение</th></tr><tr><td>Слой Geant4</td><td>{html.escape(args.layer or 'полный стек')}</td></tr><tr><td>Метрика Geant4</td><td>{html.escape(args.metric)}</td></tr><tr><td>Пик Geant4 / reference</td><td>{peak_g:.3f} / {peak_r:.3f} нм</td></tr><tr><td>Δ пика</td><td>{peak_g - peak_r:.3f} нм</td></tr><tr><td>Normalized RMSE</td><td>{nrmse:.5f}</td></tr><tr><td>Совпадение геометрии</td><td>{html.escape(args.geometry_match)}</td></tr><tr><td>Статус</td><td>{html.escape(status)}</td></tr></table><p>Нормированные точки: <a href='{html.escape(output.with_suffix('.csv').name)}'>{html.escape(output.with_suffix('.csv').name)}</a>.</p></html>"""
    output.write_text(html_report, encoding="utf-8")
    print(f"profile comparison: {output}")
    return 0


def cmd_nist(args: argparse.Namespace) -> int:
    """Run thin-slab stopping and thick-slab projected-range controls."""
    import pandas as pd

    if int(args.range_steps) < 50:
        raise SystemExit("--range-steps должен быть не меньше 50")
    if int(args.seeds) < 1:
        raise SystemExit("--seeds должен быть положительным")
    if not 1 <= int(args.threads) <= 6:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 6")
    if int(args.events) <= 0:
        raise SystemExit("число событий должно быть положительным")
    reference_root = ROOT / "data/reference/nist"
    if not reference_root.exists():
        raise SystemExit("нет NIST-снимков: python -m pvspace references fetch")
    binary = Path(args.binary).resolve()
    if not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    output_root = Path(args.output)
    config_root = output_root / "configs"
    config_root.mkdir(parents=True, exist_ok=True)
    records = []
    run_env = _geant4_environment()
    outcome_columns = [
        "event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm",
        "primary_path_nm", "primary_kinetic_loss_MeV", "primary_max_depth_nm",
        "terminal_layer", "escaped_kinetic_energy_MeV",
    ]
    target_sets = [("proton", "pstar", [0.05, 0.06, 0.1, 0.15, 0.3, 1.0, 10.0, 20.0, 68.0, 100.0]), ("electron", "estar", [0.04, 0.1, 0.3, 0.5, 1.0, 3.0, 5.0, 10.0])]
    # A NIST run may intentionally select one key energy.  It is nevertheless
    # a full acceptance calculation when it has 100k events × five seeds; the
    # progress file exposes every stopping/range child process in the browser.
    selected_sets: list[tuple[str, str, list[float]]] = []
    for particle, table_name, energies in target_sets:
        if particle not in args.particle:
            continue
        selected = list(energies)
        if args.energy:
            requested = {float(value) for value in args.energy}
            unknown = requested.difference(energies)
            if unknown:
                raise SystemExit(f"энергии {sorted(unknown)} не входят в NIST-сетку для {particle}: {energies}")
            selected = [value for value in energies if value in requested]
        selected_sets.append((particle, table_name, selected))
    planned_jobs = sum(len(args.material) * len(energies) * int(args.seeds) * (1 if args.skip_range else 2)
                       for _particle, _table, energies in selected_sets)
    progress_path = output_root / "campaign_progress.json"
    completed_jobs = 0
    write_json(progress_path, {"stage_ru": "подготовка NIST", "completed_runs": 0, "total_runs": planned_jobs,
                               "percent": 0.0, "current": None, "events_per_run": int(args.events),
                               "seeds": list(range(1, int(args.seeds) + 1)), "physics_lists": [args.physics_list]})
    for particle, table_name, energies in selected_sets:
        for material in args.material:
            reference_path = reference_root / f"nist_{table_name}_{material}.csv"
            reference = pd.read_csv(reference_path)
            reference_sha256 = _sha256(reference_path)
            density = float(read_json(ROOT / "config/materials/materials.json")["materials"][material]["density_g_cm3"])
            for energy in energies:
                ref_stop = _log_interp(reference, energy, "total_MeV_cm2_g")
                # Choose a layer that removes approximately 1% of the primary
                # energy.  A fixed 100-nm layer produces a sub-keV signal for
                # 10--100 MeV protons, so its apparent stopping power is driven
                # by delta-ray statistics rather than the transport model.
                # The maximum step scales with layer thickness, preserving at
                # least 500 samples while preventing enormous CSV files.
                thin_thickness_nm = max(10.0, 0.01 * energy / (ref_stop * density) * 1e7)
                thin_step_nm = min(10_000.0, max(1.0, thin_thickness_nm / 500.0))
                range_ref = _log_interp(reference, energy, "projected_g_cm2" if particle == "proton" else "csda_g_cm2") / density
                thickness_nm = max(range_ref * 1.25 * 1e7, 1000.0)
                samples: list[dict[str, float]] = []
                for replicate in range(int(args.seeds)):
                    # Do not overwrite independent histories.  The directory
                    # and configuration name both retain the seed index, so a
                    # reviewer can inspect every replicate rather than only an
                    # averaged CSV row.
                    label = f"seed{replicate + 1:02d}"
                    thin = {"name": f"nist_stop_{particle}_{material}_{energy:g}_{label}", "materials_file": str((ROOT / "config/materials/materials.json").resolve()), "layers": [{"name": "control", "material": material, "thickness_nm": thin_thickness_nm}], "particle": {"name": particle, "energy_MeV": energy, "direction": [0, 0, 1]}, "events": args.events, "physics_list": args.physics_list, "production_cut_nm": 1.0, "max_step_nm": thin_step_nm, "track_sample_events": 0, "diagnostic_niel": False, "metadata": {"validation": "NIST stopping power", "replicate": replicate + 1, "target_energy_loss_fraction": 0.01, "niel_disabled_reason": "NIST stopping/range control does not use diagnostic NIEL"}}
                    thin_config = config_root / f"stop_{particle}_{material}_{energy:g}_{label}.json"
                    thin_out = output_root / f"stop_{particle}_{material}_{energy:g}_{label}"
                    write_json(thin_config, thin)
                    current = {"benchmark": "NIST", "kind": "stopping power", "particle": particle,
                               "material": material, "energy_MeV": energy, "seed": replicate + 1}
                    write_json(progress_path, {"stage_ru": "NIST: stopping power", "completed_runs": completed_jobs,
                                               "total_runs": planned_jobs, "percent": 100.0 * completed_jobs / max(planned_jobs, 1),
                                               "current": current, "events_per_run": int(args.events),
                                               "seeds": list(range(1, int(args.seeds) + 1)), "physics_lists": [args.physics_list]})
                    print(f"[{completed_jobs + 1}/{planned_jobs}] NIST stopping: {particle}, {material}, {energy:g} MeV, seed {replicate + 1}", flush=True)
                    subprocess.run([str(binary), "--config", str(thin_config), "--output", str(thin_out), "--threads", str(args.threads), "--seed", str(args.seed + 2 * replicate)], check=True, env=run_env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
                    completed_jobs += 1
                    _enrich_manifest(thin_out, thin_config, binary)
                    primary = _read_compact_scores(thin_out, "outcomes", outcome_columns)
                    # PSTAR/ESTAR stopping tables represent continuous energy
                    # loss.  A rare inelastic event that removes the entire
                    # primary energy from a thin slab is a different observable
                    # and must not bias the continuous stopping comparison.
                    through = primary[primary["outcome"] == "прошёл"].copy()
                    if through.empty:
                        raise RuntimeError("NIST thin slab не содержит прошедших первичных частиц")
                    loss = float(through["primary_kinetic_loss_MeV"].sum())
                    path_cm = float(through["primary_path_nm"].sum()) * 1e-7
                    geant_stop = loss / max(path_cm * density, 1e-30)
                    through_fraction = float(len(through) / max(len(primary), 1))

                    geant_range = max_depth = float("nan")
                    range_metric = "csda_path_length_cm" if particle == "electron" else "projected_range_cm"
                    if not args.skip_range:
                        thick = dict(thin)
                        thick["name"] = f"nist_range_{particle}_{material}_{energy:g}_{label}"
                        thick["layers"] = [{"name": "control", "material": material, "thickness_nm": thickness_nm}]
                        thick["max_step_nm"] = min(1_000_000.0, max(1.0, thickness_nm / int(args.range_steps)))
                        range_config = config_root / f"range_{particle}_{material}_{energy:g}_{label}.json"
                        range_out = output_root / f"range_{particle}_{material}_{energy:g}_{label}"
                        write_json(range_config, thick)
                        current = {"benchmark": "NIST", "kind": "range", "particle": particle,
                                   "material": material, "energy_MeV": energy, "seed": replicate + 1}
                        write_json(progress_path, {"stage_ru": "NIST: range", "completed_runs": completed_jobs,
                                                   "total_runs": planned_jobs, "percent": 100.0 * completed_jobs / max(planned_jobs, 1),
                                                   "current": current, "events_per_run": int(args.events),
                                                   "seeds": list(range(1, int(args.seeds) + 1)), "physics_lists": [args.physics_list]})
                        print(f"[{completed_jobs + 1}/{planned_jobs}] NIST range: {particle}, {material}, {energy:g} MeV, seed {replicate + 1}", flush=True)
                        subprocess.run([str(binary), "--config", str(range_config), "--output", str(range_out), "--threads", str(args.threads), "--seed", str(args.seed + 2 * replicate + 1)], check=True, env=run_env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
                        completed_jobs += 1
                        _enrich_manifest(range_out, range_config, binary)
                        terminal = _read_compact_scores(range_out, "outcomes", outcome_columns)
                        stopped = terminal[(terminal["outcome"] == "остановился") & (terminal["final_energy_MeV"] < 1e-6)]
                        if particle == "electron":
                            # ESTAR CSDA is a path length, not a projected depth.
                            geant_range = float(stopped["primary_path_nm"].mean() * 1e-7) if not stopped.empty else float("nan")
                        else:
                            # PSTAR uses terminal projected depth, not max(z).
                            geant_range = float(stopped["depth_nm"].mean() * 1e-7) if not stopped.empty else float("nan")
                            max_depth = float(stopped["primary_max_depth_nm"].mean() * 1e-7) if not stopped.empty else float("nan")
                    samples.append({"stopping": geant_stop, "range": geant_range, "max_depth": max_depth, "through_fraction": through_fraction})

                def aggregate(key: str) -> tuple[float, float]:
                    values = [item[key] for item in samples if math.isfinite(item[key])]
                    if not values:
                        return float("nan"), float("nan")
                    mean = sum(values) / len(values)
                    if len(values) < 2:
                        return mean, float("nan")
                    variance = sum((value - mean) ** 2 for value in values) / (len(values) - 1)
                    return mean, math.sqrt(variance / len(values))

                geant_stop, stop_se = aggregate("stopping")
                geant_range, range_se = aggregate("range")
                max_depth, max_depth_se = aggregate("max_depth")
                through_fraction, through_fraction_se = aggregate("through_fraction")
                statistical_level = ("статистически подтверждено: 5 независимых seeds"
                                     if args.events >= 100000 and int(args.seeds) >= 5
                                     else ("промежуточный: нужен повтор 5 seeds"
                                           if args.events >= 100000 else "пилот (<1e5 событий)"))
                common = {"benchmark_id": "NIST", "particle": particle, "material": material, "energy_MeV": energy, "events": args.events, "seeds": int(args.seeds), "reference_path": str(reference_path.relative_to(ROOT)), "reference_sha256": reference_sha256, "source": "NIST PSTAR/ESTAR snapshot + Geant4", "definition": "continuous stopping: только прошедшие первичные; range: terminal depth/path остановившихся", "geometry_match": "однородный NIST control slab", "statistical_level": statistical_level, "validation_status": "NIST transport benchmark"}
                stopping_ok = abs(geant_stop-ref_stop)/ref_stop <= 0.05
                records.append({**common, "metric": "total_stopping_MeV_cm2_g", "reference": ref_stop, "geant4": geant_stop, "standard_error": stop_se, "through_primary_fraction": through_fraction, "through_primary_fraction_standard_error": through_fraction_se, "tolerance": 0.05, "reference_role": "acceptance", "status": "пройден" if stopping_ok else "не пройден"})
                if not args.skip_range:
                    deviation = abs(geant_range-range_ref)/range_ref if math.isfinite(geant_range) else float("inf")
                    records.append({**common, "metric": range_metric, "reference": range_ref, "geant4": geant_range, "standard_error": range_se, "tolerance": 0.05, "reference_role": "acceptance", "status": "пройден" if deviation <= 0.05 else "не пройден"})
                if particle == "proton" and not args.skip_range:
                    records.append({**common, "metric": "projected_max_depth_diagnostic_cm", "reference": range_ref, "geant4": max_depth, "standard_error": max_depth_se, "tolerance": float("nan"), "reference_role": "diagnostic", "status": "информативно"})
    frame = pd.DataFrame(records)
    frame["deviation"] = (frame["geant4"] - frame["reference"]).abs() / frame["reference"].abs()
    target = ROOT / "data/validation/nist_comparison.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    # A NIST job may validate one energy at a time. Preserve every independent
    # material/particle/energy/metric row and replace only precisely the rows
    # recalculated here.  This lets an expensive 100k re-run supersede a pilot
    # at 50 keV without erasing the already collected 0.06…100 MeV evidence.
    if target.exists():
        previous = pd.read_csv(target)
        keys = {(row["particle"], row["material"], row["energy_MeV"], row["metric"]) for row in records}
        keep = previous[~previous.apply(lambda row: (row.get("particle"), row.get("material"), row.get("energy_MeV"), row.get("metric")) in keys, axis=1)]
        frame = pd.concat([keep, frame], ignore_index=True)
    frame.to_csv(target, index=False)
    write_json(progress_path, {"stage_ru": "готово", "completed_runs": completed_jobs, "total_runs": planned_jobs,
                               "percent": 100.0, "current": None, "events_per_run": int(args.events),
                               "seeds": list(range(1, int(args.seeds) + 1)), "physics_lists": [args.physics_list]})
    print(f"NIST-сравнение записано: {target}")
    # Informative max-depth rows are deliberately not acceptance controls.
    acceptance_rows = (frame[frame["reference_role"].fillna("acceptance") == "acceptance"]
                       if "reference_role" in frame else frame)
    return 0 if not acceptance_rows.empty and bool((acceptance_rows["status"] == "пройден").all()) else 1


def _mass_niel_coefficient(niel_MeV: float, events: int, density_g_cm3: float,
                           thickness_nm: float) -> float:
    """Convert layer-integrated NIEL per run to mass NIEL per primary.

    The simulated beam illuminates one square centimetre conceptually, but its
    arbitrary transverse geometry must not enter this conversion.  Dividing by
    the layer areal density rho*t gives MeV cm2/g per incident primary.
    """
    areal_density_g_cm2 = density_g_cm3 * thickness_nm * 1e-7
    if events <= 0 or areal_density_g_cm2 <= 0:
        raise ValueError("число событий и поверхностная плотность должны быть положительными")
    return niel_MeV / events / areal_density_g_cm2


def cmd_antimony_benchmark(args: argparse.Namespace) -> int:
    """Reproduce the 100/300-keV Sb2S3 irradiation conditions of Adhikari.

    This deliberately creates two different comparisons: the homogeneous
    500-nm absorber tests a mass-NIEL coefficient, while the full film-side
    device demonstrates how upstream Au/Spiro layers alter the spectrum before
    protons reach Sb2S3.  The latter must not be mislabeled as a material table.
    """
    import html
    import pandas as pd

    if not 1 <= int(args.threads) <= 6:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 6 для текущего компьютера")
    if int(args.events) <= 0:
        raise SystemExit("число событий должно быть положительным")
    binary = Path(args.binary).resolve()
    if not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    output_root = Path(args.output)
    if output_root.exists() and any(output_root.iterdir()):
        raise SystemExit(f"каталог {output_root} уже содержит данные; выберите новый --output")
    config_root = output_root / "configs"
    config_root.mkdir(parents=True, exist_ok=True)

    materials_path = (ROOT / "config/materials/materials.json").resolve()
    devices_path = (ROOT / "config/devices/devices.json").resolve()
    materials = read_json(materials_path)["materials"]
    device_layers = read_json(devices_path)["devices"]["antimony_superstrate"]["layers"]
    references = pd.read_csv(ROOT / "data/literature/adhikari_2025_srniel.csv")
    reference_by_energy = {float(row.energy_MeV): float(row.niel_MeV_cm2_g)
                           for _, row in references.iterrows()}
    cases = [
        {
            "name": "тонкий_контроль_Sb2S3_10нм",
            "layers": [{"name": "absorber", "material": "Sb2S3", "thickness_nm": 10.0}],
            "absorber_thickness_nm": 10.0,
            "direct_reference_comparison": True,
            "beam_side": "homogeneous thin-target material control",
        },
        {
            "name": "однородный_скрининг_Sb2S3_500нм",
            "layers": [{"name": "absorber", "material": "Sb2S3", "thickness_nm": 500.0}],
            "absorber_thickness_nm": 500.0,
            "direct_reference_comparison": False,
            "beam_side": "homogeneous screening absorber",
        },
        {
            "name": "полный_стек_Adhikari_со_стороны_плёнки",
            "layers": [dict(layer) for layer in device_layers],
            "absorber_thickness_nm": 500.0,
            "direct_reference_comparison": False,
            "beam_side": "film/Au side",
        },
    ]
    records: list[dict[str, Any]] = []
    depth_frames = []
    environment = _geant4_environment()
    density = float(materials["Sb2S3"]["density_g_cm3"])
    for case_index, case in enumerate(cases):
        case_name = str(case["name"])
        layers = list(case["layers"])
        absorber_thickness_nm = float(case["absorber_thickness_nm"])
        direct_comparison = bool(case["direct_reference_comparison"])
        for energy_index, energy in enumerate((0.1, 0.3)):
            run_name = f"adhikari_{case_index}_{energy:g}MeV"
            config = {
                "name": run_name,
                "materials_file": str(materials_path),
                "layers": layers,
                "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
                "events": int(args.events),
                "physics_list": args.physics_list,
                "production_cut_nm": float(args.max_step_nm),
                "max_step_nm": float(args.max_step_nm),
                "adaptive_step_by_depth_bin": True,
                "depth_bins": 100,
                "track_sample_events": min(10, int(args.events)),
                "metadata": {
                    "benchmark": "Adhikari et al., 10.1002/solr.202500699",
                    "beam_side": case["beam_side"],
                    "reference_distinction": "mass NIEL: SR-NIEL-7; range/depth: SRIM/TRIM",
                },
            }
            config_path = config_root / f"{run_name}.json"
            result_dir = output_root / run_name
            write_json(config_path, config)
            subprocess.run(
                [str(binary), "--config", str(config_path), "--output", str(result_dir),
                 "--threads", str(args.threads), "--seed", str(args.seed + 10 * case_index + energy_index)],
                check=True, env=environment, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
            )
            summary_path = summarise_result(result_dir)
            _enrich_manifest(result_dir, config_path, binary)
            summary = pd.read_csv(summary_path)
            absorber = summary[summary["layer_name"] == "absorber"]
            if absorber.empty:
                raise RuntimeError(f"в {result_dir} отсутствует scorer поглотителя")
            absorber = absorber.iloc[0]
            cascade_diagnostic = _mass_niel_coefficient(
                float(absorber["niel_diagnostic_MeV"]), int(args.events), density, absorber_thickness_nm
            )
            cascade_transport = _mass_niel_coefficient(
                float(absorber["niel_transport_MeV"]), int(args.events), density, absorber_thickness_nm
            )
            primary_diagnostic = _mass_niel_coefficient(
                float(absorber["primary_niel_diagnostic_MeV"]), int(args.events), density, absorber_thickness_nm
            )
            primary_transport = _mass_niel_coefficient(
                float(absorber["primary_niel_transport_MeV"]), int(args.events), density, absorber_thickness_nm
            )
            reference = reference_by_energy[energy]
            deviation = abs(primary_diagnostic - reference) / reference if direct_comparison else float("nan")
            outcomes = _read_compact_scores(
                result_dir, "outcomes", ["event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm",
                                         "primary_path_nm", "primary_kinetic_loss_MeV",
                                         "primary_max_depth_nm", "terminal_layer", "escaped_kinetic_energy_MeV"]
            )
            counts = outcomes["outcome"].value_counts().to_dict() if not outcomes.empty else {}
            # One Monte-Carlo stream is not a completed acceptance control.
            # The value is still saved because it is useful for diagnosing a
            # deterministic definition mismatch, but the report must retain
            # the five-seed requirement from the validation protocol.
            enough_statistics = False
            if direct_comparison:
                agreement = "в пределах 20%" if deviation <= 0.20 else "расхождение >20%"
                status = agreement if enough_statistics else f"пилот; {agreement}"
            else:
                status = "отклик архитектуры; не прямое сравнение с табличной NIEL"
            records.append({
                "case": case_name, "particle": "proton", "energy_MeV": energy,
                "absorber_thickness_nm": absorber_thickness_nm,
                "geant4_primary_diagnostic_niel_MeV_cm2_g": primary_diagnostic,
                "geant4_primary_transport_niel_MeV_cm2_g": primary_transport,
                "geant4_cascade_diagnostic_niel_MeV_cm2_g": cascade_diagnostic,
                "geant4_cascade_transport_niel_MeV_cm2_g": cascade_transport,
                "sr_niel_7_reference_MeV_cm2_g": reference if direct_comparison else float("nan"),
                "relative_deviation": deviation, "tolerance": 0.20,
                "direct_reference_comparison": direct_comparison,
                "events": int(args.events), "seeds": 1, "physics_list": args.physics_list,
                "max_step_nm": float(args.max_step_nm), "status_ru": status,
                "passed": int(counts.get("прошёл", 0)), "stopped": int(counts.get("остановился", 0)),
                "reflected": int(counts.get("отразился", 0)), "escaped_side": int(counts.get("вышел сбоку", 0)),
                "reference_source": "SR-NIEL-7 via Adhikari et al. (not SRIM)",
                "source_doi": "10.1002/solr.202500699",
            })
            depth_path = result_dir / "depth_profile.csv"
            if depth_path.exists():
                depth = pd.read_csv(depth_path)
                for column in ("edep_MeV", "edep_ionizing_MeV", "niel_diagnostic_MeV", "niel_transport_MeV",
                               "primary_niel_diagnostic_MeV", "primary_niel_transport_MeV"):
                    if column in depth:
                        depth[column + "_per_primary"] = depth[column] / int(args.events)
                depth["case"] = case_name
                depth["energy_MeV"] = energy
                depth_frames.append(depth)

    comparison = pd.DataFrame(records)
    comparison_path = output_root / "comparison.csv"
    comparison.to_csv(comparison_path, index=False)
    if depth_frames:
        pd.concat(depth_frames, ignore_index=True).to_csv(output_root / "depth_profiles.csv", index=False)
    shown = comparison.copy()
    shown = shown.rename(columns={
        "case": "Геометрия", "energy_MeV": "Энергия, МэВ",
        "geant4_primary_diagnostic_niel_MeV_cm2_g": "Primary diagnostic NIEL, МэВ·см²/г",
        "geant4_primary_transport_niel_MeV_cm2_g": "Primary transport NIEL, МэВ·см²/г",
        "geant4_cascade_diagnostic_niel_MeV_cm2_g": "Каскад diagnostic NIEL, МэВ·см²/г",
        "sr_niel_7_reference_MeV_cm2_g": "SR-NIEL-7, МэВ·см²/г",
        "relative_deviation": "Относительное отклонение", "events": "События",
        "status_ru": "Статус", "passed": "Прошло", "stopped": "Остановилось",
        "reflected": "Отразилось", "escaped_side": "Вышло сбоку",
    })
    keep = ["Геометрия", "Энергия, МэВ", "Primary diagnostic NIEL, МэВ·см²/г",
            "Primary transport NIEL, МэВ·см²/г", "Каскад diagnostic NIEL, МэВ·см²/г", "SR-NIEL-7, МэВ·см²/г",
            "Относительное отклонение", "События", "Статус", "Прошло", "Остановилось", "Отразилось"]
    table = shown[keep].to_html(index=False, escape=True, float_format=lambda value: f"{value:.6g}")
    report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Проверка Sb₂S₃</title>
<style>body{{font:17px/1.55 system-ui;max-width:1250px;margin:34px auto;padding:0 24px;color:#17212b}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border:1px solid #bcc8d3;padding:8px;vertical-align:top}}th{{background:#e8f0f7}}.note{{padding:14px;background:#fff4cd;border-left:5px solid #d69b00}}code{{background:#eef2f5;padding:2px 5px}}</style>
<h1>Пилотная проверка Sb₂S₃ по Adhikari et al.</h1>
<p class='note'><b>Не смешиваются разные эталоны.</b> Числа 0,315 и 0,134 МэВ·см²/г взяты авторами из SR‑NIEL‑7. SRIM/TRIM в статье использован для пробега и глубинных collision-профилей; для этого сравнения ещё нужны численные данные Supporting Information.</p>
<h2>Результат</h2>{table}
<h2>Как читать</h2><p><b>Primary diagnostic NIEL</b> вычисляется через <code>G4NIELCalculator</code> только на шагах первичного протона; <b>primary transport NIEL</b> — его фактическое неионизирующее энерговыделение. Колонка «каскад» дополнительно включает все вторичные частицы и нужна для дозы слоя, но не сравнивается напрямую с табличной NIEL входного протона. Массовый коэффициент вычислен как <code>(NIEL / N events) / (ρ·t)</code>, без площади геометрии.</p>
<p>Только тонкий 10-нм контроль используется для численного SR-NIEL acceptance. 500-нм слой показывает реальный скрининговый поглотитель. Полный стек показывает ослабление протонов слоями Au/Spiro до поглотителя; эти две строки являются откликом архитектуры, а не прямой табличной NIEL материала.</p>
<p><b>Уровень доказательности:</b> {html.escape('промежуточный: 100 000 событий, один seed; для приёмки нужны пять независимых seeds' if int(args.events) >= 100000 else 'только пилот: менее 100 000 событий')}. Даже совпадение этого коэффициента не валидирует PCE: для КПД нужны исходные значения и разброс отдельных устройств.</p>
<p>Источник: DOI 10.1002/solr.202500699. Конфигурации, manifests и CSV находятся рядом с этим отчётом.</p></html>"""
    (output_root / "report-ru.html").write_text(report, encoding="utf-8")
    print(f"Sb₂S₃ benchmark: {comparison_path}; русский отчёт: {output_root / 'report-ru.html'}")
    return 0


def cmd_antimony_repeat(args: argparse.Namespace) -> int:
    """Five-seed direct Sb₂S₃ material control against the published SR-NIEL-7 values.

    It deliberately excludes the device stack: the reference is a material
    coefficient of the incident proton, whereas Au/Spiro would change the
    energy before the absorber.  This command confirms whether a mismatch is
    statistical; it never tunes Geant4 to match SR-NIEL-7.
    """
    import html
    import pandas as pd

    if int(args.seeds) < 1 or int(args.events) <= 0:
        raise SystemExit("--seeds и --events должны быть положительными")
    if not 1 <= int(args.threads) <= 8:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 8")
    binary = Path(args.binary).resolve()
    if not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    output_root = Path(args.output)
    if output_root.exists() and any(output_root.iterdir()):
        raise SystemExit(f"каталог {output_root} уже содержит данные; выберите новый --output")
    config_root = output_root / "configs"
    config_root.mkdir(parents=True, exist_ok=True)
    materials_path = (ROOT / "config/materials/materials.json").resolve()
    density = float(read_json(materials_path)["materials"]["Sb2S3"]["density_g_cm3"])
    references = pd.read_csv(ROOT / "data/literature/adhikari_2025_srniel.csv")
    reference_by_energy = {float(row.energy_MeV): float(row.niel_MeV_cm2_g) for _, row in references.iterrows()}
    environment = _geant4_environment()
    rows: list[dict[str, Any]] = []
    for energy in (0.1, 0.3):
        for replicate in range(int(args.seeds)):
            label = f"Sb2S3_10nm_{energy:g}MeV_seed{replicate + 1:02d}"
            config = {
                "name": label, "materials_file": str(materials_path),
                "layers": [{"name": "absorber", "material": "Sb2S3", "thickness_nm": 10.0}],
                "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
                "events": int(args.events), "physics_list": args.physics_list,
                "production_cut_nm": float(args.max_step_nm), "max_step_nm": float(args.max_step_nm),
                "depth_bins": 100, "track_sample_events": 0,
                "metadata": {"benchmark": "Adhikari et al., 10.1002/solr.202500699", "replicate": replicate + 1,
                             "reference_distinction": "SR-NIEL-7 material coefficient; not SRIM"},
            }
            config_path = config_root / f"{label}.json"
            result_dir = output_root / label
            write_json(config_path, config)
            subprocess.run([str(binary), "--config", str(config_path), "--output", str(result_dir),
                            "--threads", str(args.threads), "--seed", str(args.seed + 100 * int(energy * 10) + replicate)],
                           check=True, env=environment, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
            summary_path = summarise_result(result_dir)
            _enrich_manifest(result_dir, config_path, binary)
            summary = pd.read_csv(summary_path)
            absorber = summary[summary["layer_name"] == "absorber"].iloc[0]
            primary = _mass_niel_coefficient(float(absorber["primary_niel_diagnostic_MeV"]), int(args.events), density, 10.0)
            transport = _mass_niel_coefficient(float(absorber["primary_niel_transport_MeV"]), int(args.events), density, 10.0)
            rows.append({"energy_MeV": energy, "seed": replicate + 1, "events": int(args.events),
                         "geant4_primary_diagnostic_niel_MeV_cm2_g": primary,
                         "geant4_primary_transport_niel_MeV_cm2_g": transport,
                         "sr_niel_7_reference_MeV_cm2_g": reference_by_energy[energy],
                         "source_doi": "10.1002/solr.202500699"})
    replicates = pd.DataFrame(rows)
    replicates.to_csv(output_root / "replicates.csv", index=False)
    grouped = replicates.groupby("energy_MeV", as_index=False).agg(
        events=("events", "first"), seeds=("seed", "count"),
        geant4_primary_diagnostic_niel_MeV_cm2_g=("geant4_primary_diagnostic_niel_MeV_cm2_g", "mean"),
        geant4_primary_diagnostic_niel_standard_error_MeV_cm2_g=("geant4_primary_diagnostic_niel_MeV_cm2_g", "sem"),
        geant4_primary_transport_niel_MeV_cm2_g=("geant4_primary_transport_niel_MeV_cm2_g", "mean"),
        sr_niel_7_reference_MeV_cm2_g=("sr_niel_7_reference_MeV_cm2_g", "first"),
    )
    grouped["relative_deviation"] = (grouped["geant4_primary_diagnostic_niel_MeV_cm2_g"] - grouped["sr_niel_7_reference_MeV_cm2_g"]).abs() / grouped["sr_niel_7_reference_MeV_cm2_g"]
    grouped["tolerance"] = 0.20
    grouped["direct_reference_comparison"] = True
    grouped["physics_list"] = args.physics_list
    grouped["max_step_nm"] = float(args.max_step_nm)
    grouped["status_ru"] = grouped.apply(lambda row: "в пределах 20%" if row.relative_deviation <= 0.20 else "расхождение >20%", axis=1)
    grouped["reference_source"] = "SR-NIEL-7 via Adhikari et al. (not SRIM)"
    grouped["source_doi"] = "10.1002/solr.202500699"
    grouped.to_csv(output_root / "comparison.csv", index=False)
    shown = grouped.rename(columns={"energy_MeV": "Энергия, МэВ", "seeds": "Seeds", "events": "События на seed", "geant4_primary_diagnostic_niel_MeV_cm2_g": "Geant4 diagnostic NIEL, МэВ·см²/г", "geant4_primary_diagnostic_niel_standard_error_MeV_cm2_g": "Стандартная ошибка", "sr_niel_7_reference_MeV_cm2_g": "SR-NIEL-7, МэВ·см²/г", "relative_deviation": "Отклонение", "status_ru": "Статус"})
    table = shown[["Энергия, МэВ", "Seeds", "События на seed", "Geant4 diagnostic NIEL, МэВ·см²/г", "Стандартная ошибка", "SR-NIEL-7, МэВ·см²/г", "Отклонение", "Статус"]].to_html(index=False, escape=True, float_format=lambda value: f"{value:.6g}")
    report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Sb₂S₃: пять seeds</title><style>body{{font:17px/1.55 system-ui;max-width:1100px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #c6d1da;padding:8px}}th{{background:#e9f0f6}}.note{{background:#fff4cc;border-left:5px solid #d49b00;padding:14px}}</style><h1>Sb₂S₃: повтор direct NIEL-control</h1><p class='note'>Это тонкий однородный 10-нм материал, чтобы не смешивать SR-NIEL-7 входного протона с потерями в устройстве. Пять seeds проверяют статистику; они не делают ICRU49 и SR-NIEL-7 одинаковыми определениями.</p>{table}<p>Конфигурации и отдельные значения находятся в <code>configs/</code> и <code>replicates.csv</code>.</p></html>"""
    (output_root / "report-ru.html").write_text(report, encoding="utf-8")
    print(f"Sb₂S₃ five-seed control: {output_root / 'comparison.csv'}")
    return 0


def _relative_standard_error(row: Any, metric: str) -> float:
    """Relative uncertainty of the per-primary mean from event-level scoring.

    The native scorer stores a total in ``metric`` and a standard error of the
    *mean* in ``*_standard_error_MeV``.  Comparing that error with the total
    would underestimate uncertainty by exactly the number of events.
    """
    total = float(row.get(metric, 0.0))
    error = float(row.get(metric.replace("_MeV", "_standard_error_MeV"), float("nan")))
    events = float(row.get("events", 0.0))
    mean = total / events if events else 0.0
    return abs(error / mean) if mean and math.isfinite(error) else float("nan")


def cmd_convergence(args: argparse.Namespace) -> int:
    """Run reproducible cut/step and physics-list convergence controls.

    A point is evaluated at paired ``production_cut_nm=max_step_nm`` values.
    Pairing avoids a misleading 4x4 grid where coarse cuts are combined with a
    sub-nanometre maximum step and then interpreted as a single effect.  The
    smallest parameter value is the numerical reference.  The output retains
    every seed, so an acceptance result can be audited rather than inferred
    from one fortunate random run.
    """
    import pandas as pd
    import numpy as np

    campaign = read_json(Path(args.campaign))
    binary = Path(args.binary).resolve()
    if not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    if not 1 <= int(args.threads) <= 8:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 8")
    output_root = Path(args.output)
    if output_root.exists() and any(output_root.iterdir()):
        raise SystemExit(f"каталог {output_root} уже не пуст; выберите новый --output")
    output_root.mkdir(parents=True, exist_ok=True)
    config_root = output_root / "configs"
    config_root.mkdir()

    devices_path = (ROOT / "config/devices/devices.json").resolve()
    devices = read_json(devices_path)["devices"]
    materials_path = (ROOT / "config/materials/materials.json").resolve()
    points = list(campaign["points"])
    if args.point:
        selected = set(args.point)
        if any(index < 0 or index >= len(points) for index in selected):
            raise SystemExit(f"--point должен быть от 0 до {len(points)-1}")
        points = [(index, point) for index, point in enumerate(points) if index in selected]
    else:
        points = list(enumerate(points))
    values = sorted({float(value) for value in (args.value or campaign["steps_nm"])}, reverse=True)
    if not values or any(value <= 0 for value in values):
        raise SystemExit("параметры cut/step должны быть положительными")
    seeds = [int(value) for value in (args.seed or campaign["seeds"])]
    events = int(args.events if args.events is not None else campaign["events_initial"])
    if events <= 0:
        raise SystemExit("число событий должно быть положительным")
    physics_lists = args.physics_list or ["QGSP_BIC_AllHP"]
    acceptance = campaign["acceptance"]
    environment = _geant4_environment()
    run_rows: list[dict[str, Any]] = []
    profile_rows: list[dict[str, Any]] = []
    total_runs = len(points) * len(physics_lists) * len(values) * len(seeds)
    completed_runs = 0
    progress_path = output_root / "campaign_progress.json"
    write_json(progress_path, {"stage_ru": "подготовка", "completed_runs": 0, "total_runs": total_runs,
                               "percent": 0.0, "current": None, "events_per_run": events, "seeds": seeds,
                               "physics_lists": physics_lists})

    for point_index, point in points:
        if point["device"] not in devices:
            raise SystemExit(f"нет устройства {point['device']} в {devices_path}")
        for physics_list in physics_lists:
            for value in values:
                for seed in seeds:
                    slug = (f"p{point_index}_{point['device']}_{point['particle']}_"
                            f"{point['energy_MeV']:g}MeV_{physics_list}_"
                            f"cutstep{value:g}nm_seed{seed}")
                    result_dir = output_root / slug
                    config_path = config_root / f"{slug}.json"
                    config = {
                        "name": slug,
                        "materials_file": str(materials_path),
                        "device_file": str(devices_path), "device_id": point["device"],
                        "particle": {"name": point["particle"], "energy_MeV": point["energy_MeV"],
                                     "direction": [0, 0, 1]},
                        "events": events, "physics_list": physics_list,
                        "production_cut_nm": value, "max_step_nm": value,
                        "track_sample_events": 0, "depth_bins": 100,
                        "evidence_status": "insufficient_statistics" if events < 100000 else "unreviewed",
                        "metadata": {"validation": "paired cut/step convergence",
                                     "point_index": point_index, "seed": seed},
                    }
                    write_json(config_path, config)
                    current = {"point": point_index, "particle": point["particle"], "energy_MeV": point["energy_MeV"],
                               "physics_list": physics_list, "cut_step_nm": value, "seed": seed}
                    write_json(progress_path, {"stage_ru": "Geant4: события", "completed_runs": completed_runs,
                                               "total_runs": total_runs, "percent": 100.0 * completed_runs / max(total_runs, 1),
                                               "current": current, "events_per_run": events, "seeds": seeds,
                                               "physics_lists": physics_lists})
                    print(f"[{completed_runs + 1}/{total_runs}] Geant4 {physics_list}, point={point_index}, "
                          f"E={point['energy_MeV']:g} MeV, cut/step={value:g} nm, seed={seed}", flush=True)
                    subprocess.run([str(binary), "--config", str(config_path), "--output", str(result_dir),
                                    "--threads", str(args.threads), "--seed", str(seed)],
                                   check=True, env=environment, stdout=subprocess.DEVNULL,
                                   stderr=subprocess.STDOUT)
                    summary_path = summarise_result(result_dir)
                    _enrich_manifest(result_dir, config_path, binary)
                    summary = pd.read_csv(summary_path)
                    for _, row in summary.iterrows():
                        item = {"point": point_index, "device": point["device"],
                                "particle": point["particle"], "energy_MeV": point["energy_MeV"],
                                "physics_list": physics_list, "cut_step_nm": value, "seed": seed,
                                "events": events, "run_dir": str(result_dir),
                                "layer_name": row["layer_name"]}
                        for metric in ("edep_MeV", "niel_diagnostic_MeV", "niel_transport_MeV",
                                       "edep_ionizing_MeV"):
                            item[metric] = float(row.get(metric, 0.0)) / events
                            item[metric + "_relative_se"] = _relative_standard_error(row, metric)
                        run_rows.append(item)
                    profile = pd.read_csv(result_dir / "depth_profile.csv")
                    for _, row in profile.iterrows():
                        profile_rows.append({"point": point_index, "physics_list": physics_list,
                                             "cut_step_nm": value, "seed": seed,
                                             "layer_name": row["layer_name"],
                                             "depth_nm": float(row["depth_nm"]),
                                             "niel_diagnostic_per_primary_MeV": float(row["niel_diagnostic_MeV"]) / events})
                    completed_runs += 1
                    write_json(progress_path, {"stage_ru": "обработка серии", "completed_runs": completed_runs,
                                               "total_runs": total_runs, "percent": 100.0 * completed_runs / max(total_runs, 1),
                                               "current": current, "events_per_run": events, "seeds": seeds,
                                               "physics_lists": physics_lists})

    runs = pd.DataFrame(run_rows)
    profiles = pd.DataFrame(profile_rows)
    runs.to_csv(output_root / "runs.csv", index=False)
    profiles.to_csv(output_root / "profiles.csv", index=False)
    comparisons: list[dict[str, Any]] = []
    for (point, physics_list, layer), group in runs.groupby(["point", "physics_list", "layer_name"]):
        baseline_value = min(group["cut_step_nm"])
        baseline = group[group["cut_step_nm"] == baseline_value]
        for value, tested in group.groupby("cut_step_nm"):
            item = {"point": point, "physics_list": physics_list, "layer_name": layer,
                    "reference_cut_step_nm": baseline_value, "tested_cut_step_nm": value,
                    "events_per_seed": events, "seeds": len(seeds),
                    "statistical_level": "приёмочный" if events >= 100000 and len(seeds) >= 5 else "недостаточная статистика"}
            for metric in ("edep_MeV", "niel_diagnostic_MeV", "niel_transport_MeV", "edep_ionizing_MeV"):
                ref = float(baseline[metric].mean())
                got = float(tested[metric].mean())
                item[metric + "_reference"] = ref
                item[metric + "_tested"] = got
                item[metric + "_relative_difference"] = abs(got - ref) / abs(ref) if ref else float("nan")
                item[metric + "_relative_se"] = float(tested[metric + "_relative_se"].mean())
            ref_profile = profiles[(profiles["point"] == point) & (profiles["physics_list"] == physics_list) &
                                   (profiles["layer_name"] == layer) & (profiles["cut_step_nm"] == baseline_value)].groupby("depth_nm")["niel_diagnostic_per_primary_MeV"].mean()
            got_profile = profiles[(profiles["point"] == point) & (profiles["physics_list"] == physics_list) &
                                   (profiles["layer_name"] == layer) & (profiles["cut_step_nm"] == value)].groupby("depth_nm")["niel_diagnostic_per_primary_MeV"].mean()
            both = pd.concat([ref_profile.rename("ref"), got_profile.rename("got")], axis=1).fillna(0.0)
            item["profile_l1_relative_difference"] = (float(np.abs(both["got"] - both["ref"]).sum()) /
                                                       max(float(np.abs(both["ref"]).sum()), 1e-30))
            # A downstream layer may receive no particles at all.  Its zero
            # score has no relative uncertainty and must not turn a valid
            # convergence campaign into a false numerical failure.
            signal = max(
                abs(float(baseline["edep_MeV"].mean())),
                abs(float(baseline["niel_diagnostic_MeV"].mean())),
                abs(float(baseline["niel_transport_MeV"].mean())),
                abs(float(baseline["edep_ionizing_MeV"].mean())),
            )
            item["applicable"] = bool(signal > 1e-30)
            integral_ok = max(item["edep_MeV_relative_difference"],
                              item["niel_diagnostic_MeV_relative_difference"],
                              item["niel_transport_MeV_relative_difference"],
                              item["edep_ionizing_MeV_relative_difference"]) <= float(acceptance["integrals_relative"])
            profile_ok = item["profile_l1_relative_difference"] <= float(acceptance["profiles_relative"])
            statistics_ok = (item["edep_ionizing_MeV_relative_se"] <= float(acceptance["tid_relative_error"]) and
                             item["niel_diagnostic_MeV_relative_se"] <= float(acceptance["niel_relative_error"]))
            item["status_ru"] = ("не применимо: слой не получил статистически значимого отклика" if not item["applicable"]
                                 else "полная статистика; сходимость шага не проверялась" if len(values) < 2 and item["statistical_level"] == "приёмочный"
                                 else "пройден" if integral_ok and profile_ok and statistics_ok and item["statistical_level"] == "приёмочный"
                                 else "недостаточная статистика: критерии ещё не подтверждены" if item["statistical_level"] == "недостаточная статистика"
                                 else "не пройден")
            comparisons.append(item)
    comparison = pd.DataFrame(comparisons)
    comparison.to_csv(output_root / "convergence.csv", index=False)
    table = comparison.rename(columns={"point": "Точка", "physics_list": "Набор физических моделей Geant4", "layer_name": "Слой",
                                       "reference_cut_step_nm": "Эталон, нм", "tested_cut_step_nm": "Проверка, нм",
                                       "edep_MeV_relative_difference": "Разница Edep, доля", "niel_diagnostic_MeV_relative_difference": "Разница diagnostic NIEL, доля",
                                       "niel_transport_MeV_relative_difference": "Разница transport NIEL, доля",
                                       "profile_l1_relative_difference": "Разница профиля L1, доля", "status_ru": "Статус"})
    shown = [column for column in ["Точка", "Набор физических моделей Geant4", "Слой", "Эталон, нм", "Проверка, нм", "Разница Edep, доля", "Разница diagnostic NIEL, доля", "Разница transport NIEL, доля", "Разница профиля L1, доля", "Статус"] if column in table]
    report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Сходимость Geant4</title>
<style>body{{font:16px/1.55 system-ui;max-width:1300px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #bdc9d3;padding:7px}}th{{background:#e9f0f6}}.note{{padding:14px;background:#fff5cf;border-left:5px solid #d49800}}</style>
<h1>Сходимость production cut / max step</h1><p class='note'>Для каждой точки изменяются <b>одновременно</b> production cut и максимальный шаг: {values}. Эталон — {min(values)} нм. Профиль сравнивается устойчивой нормой L1: сумма |профиль − эталон| / сумма |эталон|, а не относительной ошибкой в пустых bins. «Пройден» возможен только при ≥100 000 событий и пяти seeds.</p>
<p><b>Расшифровка показателей:</b> <a href='/parameters#edep'>Edep</a> — полное энерговыделение; <a href='/parameters#niel_transport'>transport NIEL</a> — неионизирующая энергия, непосредственно накопленная scorer-ом Geant4; <a href='/parameters#niel_diagnostic'>diagnostic NIEL</a> — отдельная диагностическая оценка <code>G4NIELCalculator</code>. «Разница …, доля» равна |значение при проверяемом шаге − эталон| / |эталон|; 0,02 означает 2 %. NIEL не считается равной SRIM без внешнего benchmark.</p>
<p>Критерии: интегралы ≤{acceptance['integrals_relative']:.0%}; глубинный профиль ≤{acceptance['profiles_relative']:.0%}; относительная статистическая ошибка TID ≤{acceptance['tid_relative_error']:.0%}; NIEL ≤{acceptance['niel_relative_error']:.0%}.</p>
{table[shown].to_html(index=False, escape=True, float_format=lambda x: f'{x:.5g}')}<p>Сырые отдельные seeds: <code>runs.csv</code>; профили: <code>profiles.csv</code>; конфигурации и manifests — в каталогах запусков.</p></html>"""
    (output_root / "report-ru.html").write_text(report, encoding="utf-8")
    write_json(progress_path, {"stage_ru": "готово", "completed_runs": completed_runs, "total_runs": total_runs,
                               "percent": 100.0, "current": None, "events_per_run": events, "seeds": seeds,
                               "physics_lists": physics_lists, "report": "report-ru.html"})
    print(f"сходимость: {output_root / 'convergence.csv'}; русский отчёт: {output_root / 'report-ru.html'}")
    # Old result folders (written before the zero-signal rule was introduced)
    # may not contain ``applicable``.  They remain readable for audit, but a
    # missing column must never turn a scalar ``True`` into an indexing error.
    applicable = (comparison[comparison["applicable"].astype(bool)]
                  if not comparison.empty and "applicable" in comparison.columns
                  else comparison)
    return 0 if not applicable.empty and bool((applicable["status_ru"] == "пройден").all()) else 1


def cmd_physics_compare(args: argparse.Namespace) -> int:
    """Compare independently converged physics lists without declaring a new validation.

    The control is intentionally descriptive: changing a Geant4 physics list
    changes a model choice, it is not an experimental reference.  The report
    therefore exposes layer-wise differences and the convergence status of
    both inputs, while the NIST/SRIM acceptance gates remain separate.
    """
    import html
    import pandas as pd

    reference_path = Path(args.reference)
    control_path = Path(args.control)
    if not reference_path.exists() or not control_path.exists():
        raise SystemExit("для physics-compare нужны два существующих convergence.csv")
    reference = pd.read_csv(reference_path)
    control = pd.read_csv(control_path)
    step = float(args.step_nm)
    reference_label = str(args.reference_list)
    control_label = str(args.control_list)

    def select(frame: Any, label: str) -> Any:
        selected = frame[(frame["tested_cut_step_nm"] == step) &
                         (frame["physics_list"] == label)].copy()
        if selected.empty:
            raise SystemExit(f"в {label} нет строки tested_cut_step_nm={step:g} нм")
        columns = ["layer_name", "edep_MeV_tested", "niel_diagnostic_MeV_tested",
                   "niel_transport_MeV_tested", "profile_l1_relative_difference",
                   "statistical_level"]
        selected = selected[[name for name in columns if name in selected.columns]]
        return selected.rename(columns={name: f"{label}_{name}" for name in selected.columns if name != "layer_name"})
    merged = select(reference, reference_label).merge(select(control, control_label), on="layer_name", how="outer")
    for metric in ("edep_MeV_tested", "niel_diagnostic_MeV_tested", "niel_transport_MeV_tested"):
        left = f"{reference_label}_{metric}"
        right = f"{control_label}_{metric}"
        difference = f"physics_list_relative_difference_{metric}"
        merged[difference] = (merged[right] - merged[left]).abs() / merged[left].abs()
        merged.loc[~merged[difference].map(math.isfinite), difference] = float("nan")
    merged["interpretation_ru"] = "информативно: physics list — model sensitivity, не экспериментальный эталон"
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(output.with_suffix(".csv"), index=False)
    shown = merged.rename(columns={
        "layer_name": "Слой",
        "physics_list_relative_difference_edep_MeV_tested": "Разница полного энерговыделения Edep, доля",
        "physics_list_relative_difference_niel_diagnostic_MeV_tested": "Разница диагностической NIEL, доля",
        "physics_list_relative_difference_niel_transport_MeV_tested": "Разница transport NIEL, доля",
        f"{reference_label}_statistical_level": f"Статистика {reference_label}",
        f"{control_label}_statistical_level": f"Статистика {control_label}",
    })
    columns = [name for name in ["Слой", "Разница полного энерговыделения Edep, доля", "Разница диагностической NIEL, доля",
                                  "Разница transport NIEL, доля", f"Статистика {reference_label}",
                                  f"Статистика {control_label}"] if name in shown.columns]
    table = shown[columns].fillna("— (в этот слой энергия не попала)").to_html(index=False, escape=True, float_format=lambda value: f"{value:.5g}")
    report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Чувствительность к physics list</title>
<style>body{{font:17px/1.55 system-ui;max-width:1150px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse;width:100%}}td,th{{border:1px solid #c6d1da;padding:8px;vertical-align:top}}th{{background:#e9f0f6}}.note{{background:#fff4cc;border-left:5px solid #d49b00;padding:14px}}</style>
<h1>Чувствительность расчёта к набору физических моделей</h1>
<p class='note'>Сравниваются серии <code>{html.escape(reference_label)}</code> и <code>{html.escape(control_label)}</code> при совпадающих условиях и фиксированном шаге {step:g} нм. Каждая строка имеет полную статистику: 100&nbsp;000 событий × 5 независимых seed. Это <b>не</b> сравнение с экспериментом, не критерий пригодности и не проверка сходимости шага: physics list — вариант модели. Экспериментальные NIST/SRIM gates и отдельная серия шагов остаются обязательными.</p>
<p><b>Как читать числа:</b> «Разница …, доля» равна |контроль − основной| / |основной|; например, 0,0025 означает 0,25 %. <a href='/parameters#edep'>Edep</a> — полное энерговыделение. <a href='/parameters#niel_transport'>transport NIEL</a> — неионизирующая энергия, подсчитанная на шагах Geant4. <a href='/parameters#niel_diagnostic'>diagnostic NIEL</a> — независимый диагностический расчёт <code>G4NIELCalculator</code>. Эти NIEL не объявляются эквивалентом SRIM.</p>
{table}<p>Входы: <code>{html.escape(str(reference_path))}</code>; <code>{html.escape(str(control_path))}</code>. Полные строки и все seeds сохранены в CSV рядом с этим HTML.</p></html>"""
    output.write_text(report, encoding="utf-8")
    print(f"physics-list comparison: {output} and {output.with_suffix('.csv')}")
    return 0


def cmd_benchmark(args: argparse.Namespace) -> int:
    import pandas as pd

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    records = []
    paths = []
    if args.suite in {"all", "nist"}:
        paths.append(("nist", Path(args.nist)))
    # SRIM profile tables belong to Sb/tandem checks.  Kirmani has its own
    # full-stack equal-NIEL comparison below; do not mask it with an unrelated
    # empty generic table.
    if args.suite in {"all", "antimony", "tandem"}:
        paths.append(("srim", Path(args.srim)))
    for suite_name, path in paths:
        if not path.exists():
            records.append({"источник": str(path), "статус": "нет исходных данных", "макс_отклонение": "", "suite": suite_name, "gate_required": True})
            continue
        frame = pd.read_csv(path)
        if frame.empty or frame.dropna(how="all").empty:
            records.append({"источник": str(path), "статус": "нет исходных данных", "макс_отклонение": "", "suite": suite_name, "gate_required": True})
            continue
        if not {"reference", "geant4"}.issubset(frame.columns):
            records.append({"источник": str(path), "статус": "неверная схема", "макс_отклонение": "", "suite": suite_name, "gate_required": True})
            continue
        accepted = frame[frame["reference_role"].fillna("acceptance") == "acceptance"] if "reference_role" in frame else frame
        if accepted.empty:
            records.append({"источник": str(path), "статус": "нет acceptance-строк", "макс_отклонение": "", "suite": suite_name, "gate_required": True})
            continue
        deviation = ((accepted["geant4"] - accepted["reference"]).abs() / accepted["reference"].abs()).max()
        limit = 0.05 if "nist" in path.name.lower() else 0.20
        insufficient_statistics = ("events" in accepted.columns and float(accepted["events"].min()) < 100000) or ("seeds" in accepted.columns and int(accepted["seeds"].min()) < 5)
        status = "недостаточная статистика" if insufficient_statistics else ("пройден" if deviation <= limit else "не пройден")
        records.append({"источник": str(path), "статус": status, "макс_отклонение": float(deviation), "порог": limit, "suite": suite_name, "gate_required": True})
    antimony_path = Path(args.antimony)
    if args.suite in {"all", "antimony"}:
        if not antimony_path.exists():
            records.append({"источник": str(antimony_path), "статус": "benchmark не запускался", "макс_отклонение": "", "порог": 0.20, "suite": "antimony_sr_niel", "gate_required": True})
        else:
            antimony = pd.read_csv(antimony_path)
            direct = (antimony[antimony["direct_reference_comparison"].astype(bool)]
                      if not antimony.empty and "direct_reference_comparison" in antimony.columns
                      else antimony.iloc[0:0])
            if direct.empty:
                records.append({"источник": str(antimony_path), "статус": "нет строк тонкого контроля", "макс_отклонение": "", "порог": 0.20, "suite": "antimony_sr_niel", "gate_required": True})
            else:
                deviation = float(direct["relative_deviation"].max())
                enough = (int(direct["events"].min()) >= 100000 and
                          "seeds" in direct.columns and int(direct["seeds"].min()) >= 5)
                status = "недостаточная статистика" if not enough else ("пройден" if deviation <= 0.20 else "не пройден")
                records.append({"источник": str(antimony_path), "статус": status, "макс_отклонение": deviation, "порог": 0.20, "suite": "antimony_sr_niel", "gate_required": True, "comment_ru": "Primary-only thin-target Geant4/ICRU49 против опубликованного SR-NIEL-7; определения повреждающей энергии требуют согласования."})
    kirmani_path = Path(args.kirmani)
    if args.suite in {"all", "kirmani"} and kirmani_path.exists():
        comparison = pd.read_csv(kirmani_path)
        ratio = float(comparison["Geant4_NIEL_60keV_to_1MeV_ratio"].iloc[0])
        reference = float(comparison["published_SRIM_equal_NIEL_fluence_ratio"].iloc[0])
        deviation = abs(ratio - reference) / reference
        records.append({"источник": str(kirmani_path), "статус": "пройден" if deviation <= 0.20 else "расхождение >20%", "макс_отклонение": deviation, "порог": 0.20, "Geant4_отношение": ratio, "опубликованное_отношение": reference, "suite": "kirmani", "gate_required": True, "comment_ru": "Сравнение допустимо только для суммарной одинаково определённой NIEL полного стека."})
    requirements = {
        "antimony": {
            "source": "data/literature/adhikari_2025_supporting_tables_s1_s4.csv: PCE и разброс внесены; остаются численные SRIM profiles S3/S4 и точный S/Se",
            "status": "частично заполнено",
            "comment": "PCE-таблицы Adhikari внесены из SI; перенос этой калибровки к Geant4 блокирован до согласования Geant4 и SR-NIEL-7.",
        },
        "tandem": {
            "source": "data/literature/lang_2020_operando.csv: одна приблизительная primary-text точка при 68 МэВ; для численной кривой нужны Figure 1E/S3",
            "status": "частично заполнено",
            "comment": "Текстовая точка PCE≈1% и Jsc≈2% при Φ≈1e11 p/см² внесена только как качественное evidence. Численная DDD→PCE калибровка не создаётся.",
        },
        "electron": {
            "source": "data/literature/electron_1MeV.csv: занести PCE/JV точки и размер выборки",
            "status": "ожидает source-derived данных",
            "comment": "Шаблон создан; численные результаты не подменяются оценками.",
        },
    }
    for suite, requirement in requirements.items():
        if args.suite in {"all", suite}:
            records.append({"источник": requirement["source"], "статус": requirement["status"], "макс_отклонение": "", "порог": "", "suite": suite, "gate_required": False, "comment_ru": requirement["comment"]})
    pd.DataFrame(records).to_csv(output, index=False)
    print(f"результаты benchmark: {output}")
    return 0


def cmd_validation_report(args: argparse.Namespace) -> int:
    """Readable Russian status page; it never treats missing data as a pass."""
    import pandas as pd

    static = read_json(Path(args.static)) if Path(args.static).exists() else {"status": "нет данных", "errors": ["статическая проверка не запускалась"]}
    provenance_errors = check_references(ROOT / "data" / "reference")
    rows = [
        {"Проверка": "Конфигурации материалов и устройств", "Статус": "пройдено" if static.get("status") == "ok" else "не пройдено", "Что это означает": "Составы, плотности, слои и заданные диапазоны проверены автоматически."},
        {"Проверка": "Снимки NIST", "Статус": "пройдено" if not provenance_errors else "ожидает", "Что это означает": "Таблицы PSTAR/ESTAR сохранены локально с checksum."},
    ]
    benchmark_path = Path(args.benchmark)
    if benchmark_path.exists():
        frame = pd.read_csv(benchmark_path)
        for _, item in frame.iterrows():
            def text_value(value: Any, fallback: str) -> str:
                return fallback if value is None or (isinstance(value, float) and math.isnan(value)) else str(value)
            rows.append({
                "Проверка": text_value(item.get("suite"), text_value(item.get("источник"), "benchmark")),
                "Статус": text_value(item.get("статус"), "ожидает"),
                "Что это означает": text_value(item.get("comment_ru"), text_value(item.get("источник"), "")),
            })
    else:
        rows.append({"Проверка": "Численные benchmarks", "Статус": "ожидает", "Что это означает": "Запустите pvspace nist и pvspace benchmark."})
    table = pd.DataFrame(rows).to_html(index=False, escape=True, classes="status")
    nist_path = ROOT / "data" / "validation" / "nist_comparison.csv"
    nist_table = "<p>Численные строки NIST ещё не созданы.</p>"
    if nist_path.exists():
        nist = pd.read_csv(nist_path)
        # Show all recorded NIST controls.  Restricting the reader to Si hid
        # the SiO2 coverglass control, although that is the material actually
        # used in the public perovskite interface.
        shown = nist.copy()
        if "reference_role" in shown:
            shown = shown[shown["reference_role"].fillna("acceptance") == "acceptance"]
        if not shown.empty:
            shown["Отклонение, %"] = 100.0 * shown["deviation"]
            shown = shown.rename(columns={"particle": "Частица", "energy_MeV": "Энергия, МэВ", "metric": "Величина", "reference": "NIST", "geant4": "Geant4", "standard_error": "Стандартная ошибка Geant4", "events": "События", "seeds": "Seeds", "status": "Численный статус", "statistical_level": "Статистический уровень"})
            columns = [column for column in ["Частица", "Энергия, МэВ", "Величина", "NIST", "Geant4", "Стандартная ошибка Geant4", "Отклонение, %", "События", "Seeds", "Численный статус", "Статистический уровень"] if column in shown]
            nist_table = shown[columns].to_html(index=False, escape=True, classes="status", float_format=lambda value: f"{value:.6g}")
    source_path = ROOT / "data/literature/validation_sources.json"
    sources = read_json(source_path) if source_path.exists() else {}
    source_items = "".join(f"<li><b>{name}</b>: {value.get('doi', value.get('miyazawa_2018', ''))} — {value.get('status', value.get('result', 'источник для benchmark'))}</li>" for name, value in sources.items())
    html = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Статус валидации Geant4</title>
<style>body{{font:18px/1.5 system-ui;max-width:1100px;margin:36px auto;padding:0 22px;color:#18212b}} h1{{font-size:2em}} .note{{background:#fff4cc;border-left:5px solid #d59a00;padding:16px}} .ok{{background:#eaf7ed}} table{{border-collapse:collapse;width:100%;margin:1em 0}}td,th{{border:1px solid #ccd4dc;padding:10px;text-align:left;vertical-align:top}}th{{background:#eaf0f5}}</style>
<h1>Статус валидации Geant4-модели</h1>
<p class='note'><b>Главный вывод:</b> транспортный отклик можно интерпретировать только после прохождения численных проверок. Расчёт TID/NIEL сам по себе не доказывает сохранение КПД; для PCE нужна калибровка по эксперименту той же архитектуры.</p>
<h2>Что проверено сейчас</h2>{table}
<h2>NIST PSTAR/ESTAR: численные точки</h2><p>Порог — 5%. В итоговой таблице «пройдено» допустимо только при 100&nbsp;000 событиях и пяти независимых seed. Неполные старые записи остаются в файле для аудита, но не используются как основание для ранжирования.</p>{nist_table}
<h2>Литературные источники</h2><ul>{source_items}</ul>
<h2>Правило классификации</h2><p>«Работает» означает нижнюю границу 95%-го интервала PCE remaining factor не ниже 0,80. Если нет трёх независимых экспериментальных fluence для одной архитектуры, отчёт обязан вывести «физический отклик рассчитан, работоспособность не определена».</p>
<h2>Ближайшие действия</h2><ol><li>Завершить NIST stopping power/range.</li><li>Сопоставить Kirmani с выгруженными авторами Source Data, без оцифровки графиков.</li><li>Сопоставить глубинные профили Sb из рисунков S3/S4 с явно указанной погрешностью оцифровки; установить точный S/Se либо оставить mixed-слой только как sensitivity.</li><li>Сформировать итоговую таблицу PCE только для доказательно калиброванных точек и только после согласования определения DDD.</li></ol></html>"""
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding="utf-8")
    print(f"русский отчёт валидации: {output}")
    return 0


def cmd_report(args: argparse.Namespace) -> int:
    import pandas as pd
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    from plotly.offline import get_plotlyjs

    result_root = Path(args.results)
    rows = []
    summary_paths = sorted(result_root.glob("*MeV*/layer_summary.csv"))
    if (result_root / "layer_summary.csv").exists():
        summary_paths = [result_root / "layer_summary.csv"]
    for summary_path in summary_paths:
        manifest_path = summary_path.parent / "manifest.json"
        if not manifest_path.exists():
            continue
        manifest = read_json(manifest_path)
        frame = pd.read_csv(summary_path)
        for _, row in frame.iterrows():
            rows.append({"run": manifest["name"], "particle": manifest["particle"], "energy_MeV": manifest["energy_MeV"], "layer": row["layer_name"], "edep_MeV": row["edep_MeV"], "niel_diagnostic_MeV": row.get("niel_diagnostic_MeV", row.get("niel_MeV", 0.0)), "niel_transport_MeV": row.get("niel_transport_MeV", 0.0)})
    data = pd.DataFrame(rows)
    if data.empty:
        data = pd.DataFrame([{"run": "нет результатов", "particle": "", "energy_MeV": 0, "layer": "", "edep_MeV": 0, "niel_diagnostic_MeV": 0, "niel_transport_MeV": 0}])
    russian = args.language == "ru"
    figure = make_subplots(rows=2, cols=1, shared_xaxes=False,
                           subplot_titles=(("Неионизирующая потеря энергии (NIEL) по энергии и слоям", "Профиль полного энерговыделения по глубине") if russian else ("NIEL by energy and layer", "Deposited energy depth profile")))
    for layer in data["layer"].unique():
        subset = data[data["layer"] == layer]
        figure.add_trace(go.Scatter(x=subset["energy_MeV"], y=subset["niel_diagnostic_MeV"], mode="lines+markers", name=str(layer)), row=1, col=1)
    depth_paths = sorted(result_root.glob("*MeV*/depth_profile.csv"))
    if (result_root / "depth_profile.csv").exists():
        depth_paths = [result_root / "depth_profile.csv"]
    for summary_path in depth_paths:
        depth = pd.read_csv(summary_path)
        for layer in depth["layer_name"].unique():
            subset = depth[depth["layer_name"] == layer]
            figure.add_trace(go.Scatter(x=subset["depth_nm"], y=subset["edep_MeV"], mode="lines", name=f"{layer} depth", legendgroup=f"depth-{layer}"), row=2, col=1)
    figure.update_layout(title=("Отклик материалов на заряженные частицы" if russian else "Geant4 radiation response"), height=850,
                         xaxis_title=("Энергия [МэВ]" if russian else "Energy [MeV]"), yaxis_title=("NIEL — неионизирующая потеря энергии [МэВ/запуск]" if russian else "NIEL [MeV/run]"),
                         xaxis2_title=("Глубина [нм]" if russian else "Depth [nm]"), yaxis2_title=("Энерговыделение [МэВ]" if russian else "Deposited energy [MeV]"))
    div = figure.to_html(full_html=False, include_plotlyjs=False)
    if russian:
        table = data.rename(columns={"run": "запуск", "particle": "частица", "energy_MeV": "энергия, МэВ", "layer": "слой", "edep_MeV": "полное энерговыделение, МэВ", "niel_diagnostic_MeV": "диагностическая NIEL, МэВ", "niel_transport_MeV": "транспортная неионизирующая энергия, МэВ"}).to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    else:
        table = data.to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    title = "Радиационный отклик солнечных материалов" if russian else "Perovskite Space Radiation"
    note = "Отчёт построен по результатам Geant4. NIEL (Non-Ionizing Energy Loss — неионизирующая потеря энергии) показана двумя раздельными способами: диагностическим и транспортным. PCE (Power Conversion Efficiency — коэффициент преобразования энергии) не рассчитывается этой моделью и может обсуждаться только по отдельному электрическому эксперименту той же архитектуры. Определения, формулы и ограничения: /parameters." if russian else "Autonomous report generated from Geant4 CSV summaries."
    fluence_table = ""
    fluence_path = result_root / "fluence_response.csv"
    if fluence_path.exists():
        fluence = pd.read_csv(fluence_path).head(1000)
        if russian:
            fluence = fluence.rename(columns={"particle": "частица", "energy_MeV": "энергия, МэВ", "layer_name": "слой", "fluence_cm-2": "флюенс, см⁻²", "tid_Gy": "TID, Гр", "ddd_MeV_g": "DDD (диагностическая), МэВ/г", "ddd_transport_MeV_g": "DDD (транспортная), МэВ/г", "ddd_definition": "примечание", "reference_kind": "тип доказательства", "evidence_status": "статус доказательств", "pce_status_ru": "статус PCE"})
        fluence_table = "<h2>Отклик для заданной fluence</h2>" + fluence.to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    silicon_section = ""
    silicon_path = result_root / "silicon_niel.json"
    if silicon_path.exists():
        silicon = read_json(silicon_path)
        if silicon.get("mode") == "si_proton_hybrid_v1":
            frame = pd.DataFrame(silicon.get("layers", []))
            labels = {"layer_name": "слой", "energy_coverage_complete": "энергия в диапазоне модели",
                      "coulomb_effective_MeV_cm2_g": "кулоновский вклад, МэВ·см²/г",
                      "hadronic_reference_effective_MeV_cm2_g": "адронный SR-NIEL, МэВ·см²/г",
                      "combined_effective_MeV_cm2_g": "гибридная сумма, МэВ·см²/г",
                      "combined_ddd_MeV_g": "DDD модели, МэВ/г"}
            selected = [key for key in labels if key in frame.columns]
            rendered = frame[selected].rename(columns=labels).to_html(index=False, classes="summary", na_rep="—", float_format=lambda value: f"{value:.6g}")
            silicon_section = ("<h2>Контроль Si: отдельная исследовательская оценка</h2>"
                               "<p>Первичный протон, E<sub>d</sub> Si = 21 эВ. Кулоновский вклад рассчитан "
                               "по сечению Geant4 и модели Линдхарда вдоль траектории; адронный — из таблиц "
                               "SR-NIEL, не из событий Geant4. Это не энерговыделение в слое: не складывать "
                               "с transport NIEL. Ноль адронного вклада может быть следствием округления. "
                               "При выходе энергии за диапазон 0,05–10 МэВ результат не публикуется. "
                               "Прежние diagnostic и transport колонки ниже ограничены моделью ICRU49; "
                               "их ноль при 10 МэВ не означает нулевое повреждение.</p>" + rendered +
                               "<p><a href='silicon_niel.json'>Определение и ограничения JSON</a> · "
                               "<a href='silicon_niel_depth.csv'>Глубинный профиль CSV</a></p>")
    html = "<!doctype html><html lang='ru'><meta charset='utf-8'><title>" + title + "</title><style>body{font-family:system-ui;margin:2rem}.summary{border-collapse:collapse}.summary td,.summary th{padding:.3rem;border:1px solid #bbb}</style><script>" + get_plotlyjs() + "</script><body><h1>" + title + "</h1><p>" + note + "</p>" + silicon_section + div + table + fluence_table + "</body></html>"
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding="utf-8")
    print(f"wrote {output}")
    return 0


def cmd_score(args: argparse.Namespace) -> int:
    import pandas as pd
    frame = pd.read_csv(args.data)
    # Preserve source tables in their published/digitisation-oriented schema,
    # but map their unambiguous aliases before applying the evidence gates.
    aliases = {
        "ddd_reference_MeV_g": "ddd_MeV_g",
        "remaining_factor_median": "remaining_factor",
        "digitization_uncertainty": "remaining_factor_sigma",
        "pce_remaining_factor": "remaining_factor",
        "pce_sigma": "remaining_factor_sigma",
    }
    for source, target in aliases.items():
        if target not in frame and source in frame:
            frame[target] = frame[source]
    required = {"ddd_MeV_g", "remaining_factor"}
    if not required.issubset(frame.columns):
        raise SystemExit(f"score input requires {sorted(required)}")
    def insufficient(reason: str) -> int:
        result = {
            "status": "insufficient_data",
            "status_ru": "недостаточно данных",
            "reason": reason,
            "source": str(args.data),
            "definition": "PCE remaining factor только по experimental DDD→PCE; не является подгонкой Geant4",
            "geometry_match": "проверяется по device_id входной таблицы",
            "statistical_level": "bootstrap по опубликованному разбросу, если он доступен",
            "validation_status": "PCE gate not passed",
            "mode": args.mode,
        }
        write_json(args.output, result)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0

    if args.mode == "geant4-linked":
        if not args.validation_gate:
            return insufficient("для Geant4-связанного PCE нужен --validation-gate с пройденными NIST/SRIM/SR-NIEL benchmark")
        gate = Path(args.validation_gate)
        if not gate.exists():
            return insufficient(f"не найден validation gate: {gate}")
        gate_rows = pd.read_csv(gate)
        if "статус" not in gate_rows or not gate_rows["статус"].isin(["пройден"]).all():
            return insufficient("Geant4 DDD→PCE заблокирован: не все строки validation gate имеют статус «пройден»")

    evidence_columns = [column for column in ("usable_for_ddd_fit", "usable_for_bootstrap") if column in frame]
    if evidence_columns and not all(frame[column].fillna(False).astype(bool).all() for column in evidence_columns):
        return insufficient("источник помечен как непригодный для DDD→PCE fit: нужны средние значения и экспериментальные SD, а не медианы boxplot")
    text_columns = [column for column in ("condition", "conditions", "notes", "notes_ru") if column in frame]
    if any(frame[column].astype(str).str.contains("dual.?dose|self.?healing|двойн", case=False, regex=True).any() for column in text_columns):
        return insufficient("dual-dose/self-healing точки Kirmani нельзя использовать для монотонной DDD→PCE калибровки")
    for column in ("device_id", "device", "material", "particle", "energy_MeV"):
        if column in frame and frame[column].dropna().nunique() > 1:
            return insufficient(f"DDD→PCE fit нельзя объединять между разными {column}; оставьте одну архитектуру, частицу и энергию")
    if "fluence_cm-2" in frame and frame["fluence_cm-2"].dropna().nunique() < 3:
        return insufficient("нужны минимум три независимых уровня fluence одной архитектуры")
    if frame["ddd_MeV_g"].isna().any() or frame["remaining_factor"].isna().any():
        return insufficient("в DDD→PCE таблице есть незаполненные значения")
    if "remaining_factor_sigma" not in frame.columns or frame["remaining_factor_sigma"].isna().any() or (frame["remaining_factor_sigma"] <= 0).any():
        return insufficient("для 95%-го интервала нужны ненулевые экспериментальные SD remaining factor для всех точек")
    if "condition" in frame and frame["condition"].astype(str).str.contains("dual dose", case=False).any():
        result = {"status": "insufficient_data", "status_ru": "недостаточно данных", "reason": "dual-dose/self-healing точки Kirmani нельзя использовать для монотонной DDD→PCE калибровки"}
        write_json(args.output, result)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0
    try:
        model = fit_log_ddd(frame["ddd_MeV_g"], frame["remaining_factor"])
    except (ValueError, KeyError) as error:
        result = {"status": "insufficient_data", "status_ru": "недостаточно данных", "reason": str(error)}
        write_json(args.output, result)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0
    mission_ddd = float(args.mission_ddd)
    prediction = float(model.predict([mission_ddd])[0])
    try:
        interval = bootstrap_predict(frame["ddd_MeV_g"], frame["remaining_factor"], frame["remaining_factor_sigma"], mission_ddd, samples=args.bootstrap_samples, seed=args.seed)
        prediction, lower, upper = interval["median"], interval["lower_95"], interval["upper_95"]
    except ValueError as error:
        return insufficient(str(error))
    factor = mission_ddd / max(model.ddd_max_MeV_g, 1e-30)
    status = classify(lower, upper, electron_gate=args.electron_gate, extrapolation_factor=factor)
    result = {
        "model": model.__dict__, "ddd_MeV_g": mission_ddd,
        "prediction": prediction, "lower_95": lower, "upper_95": upper,
        "interval_method": "bootstrap по опубликованным experimental SD",
        "extrapolation_factor": factor, "electron_gate": args.electron_gate,
        "status": status, "status_ru": classify_ru(status),
        "source": str(args.data),
        "definition": "PCE remaining factor из одной экспериментальной архитектуры; Geant4 не подгоняется к SR-NIEL",
        "geometry_match": "одинаковые device_id/material/particle/energy проверены перед fit",
        "statistical_level": "bootstrap по опубликованным experimental SD",
        "validation_status": "experiment-only evidence" if args.mode == "experiment-only" else "Geant4-linked after validation gate",
        "mode": args.mode,
        "validation_gate": args.validation_gate or "не требуется: experiment-only",
    }
    write_json(args.output, result)
    print(json.dumps(result, indent=2))
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    import pandas as pd

    literature = pd.read_csv(args.literature)
    rows = []
    for energy, result_dir in [(0.06, Path(args.result_60kev)), (1.0, Path(args.result_1mev))]:
        summary_path = result_dir / "layer_summary.csv"
        if not summary_path.exists():
            summarise_result(result_dir)
        summary = pd.read_csv(summary_path)
        perovskite = summary[summary.layer_name == "perovskite"]
        if perovskite.empty:
            raise SystemExit(f"perovskite layer missing in {summary_path}")
        geant = perovskite.iloc[0]
        events = max(float(json.loads((result_dir / "manifest.json").read_text())["events"]), 1)
        diagnostic_column = "niel_diagnostic_MeV" if "niel_diagnostic_MeV" in summary.columns else "niel_MeV"
        transport_column = "niel_transport_MeV" if "niel_transport_MeV" in summary.columns else diagnostic_column
        exp = literature.iloc[(literature.energy_MeV - energy).abs().argsort().iloc[0]]
        rows.append({
            "energy_MeV": energy,
            "Geant4_edep_perovskite_MeV_per_primary": geant.edep_MeV / events,
            "Geant4_NIEL_diagnostic_perovskite_MeV_per_primary": geant[diagnostic_column] / events,
            "Geant4_NIEL_transport_perovskite_MeV_per_primary": geant[transport_column] / events,
            "Geant4_NIEL_diagnostic_full_stack_MeV_per_primary": float(summary[diagnostic_column].sum()) / events,
            "Geant4_NIEL_transport_full_stack_MeV_per_primary": float(summary[transport_column].sum()) / events,
            "experimental_PCE_remaining": exp.pce_remaining_factor,
            "experimental_PCE_sigma": exp.pce_sigma,
            "experimental_fluence_cm-2": exp["fluence_cm-2"],
            "source_doi": exp.source_doi,
            "condition": exp.condition,
        })
    result = pd.DataFrame(rows)
    ratio = float(result.loc[result.energy_MeV == 0.06, "Geant4_NIEL_diagnostic_full_stack_MeV_per_primary"].iloc[0] / result.loc[result.energy_MeV == 1.0, "Geant4_NIEL_diagnostic_full_stack_MeV_per_primary"].iloc[0])
    result["published_SRIM_equal_NIEL_fluence_ratio"] = 37.7
    result["Geant4_NIEL_60keV_to_1MeV_ratio"] = ratio
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output.with_suffix(".csv"), index=False)
    ru_result = result.rename(columns={"energy_MeV": "энергия, МэВ", "Geant4_edep_perovskite_MeV_per_primary": "Geant4 Edep перовскита, МэВ/частицу", "Geant4_NIEL_diagnostic_perovskite_MeV_per_primary": "диагностическая NIEL перовскита, МэВ/частицу", "Geant4_NIEL_transport_perovskite_MeV_per_primary": "транспортная NIEL перовскита, МэВ/частицу", "Geant4_NIEL_diagnostic_full_stack_MeV_per_primary": "диагностическая NIEL полного стека, МэВ/частицу", "Geant4_NIEL_transport_full_stack_MeV_per_primary": "транспортная NIEL полного стека, МэВ/частицу", "experimental_PCE_remaining": "экспериментальный PCE remaining", "experimental_PCE_sigma": "ошибка PCE", "experimental_fluence_cm-2": "экспериментальный флюенс, см⁻²", "source_doi": "DOI", "condition": "условие", "published_SRIM_equal_NIEL_fluence_ratio": "опубликованное отношение SRIM", "Geant4_NIEL_60keV_to_1MeV_ratio": "отношение Geant4"})
    html = "<!doctype html><html lang='ru'><meta charset='utf-8'><title>Geant4 и эксперимент</title><style>body{font:16px system-ui;max-width:1100px;margin:40px auto;padding:0 20px}table{border-collapse:collapse;width:100%}td,th{border:1px solid #bbb;padding:8px}th{background:#edf3f8}.note{background:#fff7d6;padding:12px}</style><h1>Сравнение Geant4 с экспериментом</h1><div class='note'><b>Интерпретация:</b> отношение ниже рассчитано из диагностической NIEL, интегрированной по полному стеку, поскольку именно такой SRIM-показатель использован Kirmani. PCE измерен при заданной fluence и не подгонялся по двум точкам.</div>" + ru_result.to_html(index=False, float_format=lambda value: f"{value:.6g}") + f"<p>Отношение NIEL полного стека Geant4 для 60 кэВ к 1 МэВ = {ratio:.3f}; опубликованный SRIM коэффициент равной NIEL-fluence = 37,7. При отклонении более 20% DDD→PCE прогноз блокируется.</p></html>"
    output.write_text(html, encoding="utf-8")
    print(f"wrote {output} and {output.with_suffix('.csv')}")
    return 0


def cmd_ui(args: argparse.Namespace) -> int:
    from .webui import serve

    serve(args.host, args.port, args.binary)
    return 0


def _parameter_registry() -> dict[str, Any]:
    return read_json(ROOT / "data/reference/parameter_registry.json")


def cmd_parameter_report(args: argparse.Namespace) -> int:
    """Make a self-contained Russian glossary with direct provenance links."""
    import html

    registry = _parameter_registry()
    blocks = []
    for item in registry["parameters"]:
        def field(label: str, key: str) -> str:
            return f"<dt>{html.escape(label)}</dt><dd>{html.escape(str(item.get(key, '—')))}</dd>"
        rule = registry.get("ranking_rules", {}).get(item["id"], {})
        blocks.append(f"<article id='{html.escape(item['id'])}'><h2>{html.escape(item['symbol'])} — {html.escape(item['name_ru'])}</h2>"
                      f"<p>{html.escape(item['explanation_ru'])}</p><dl>"
                      f"{field('Название на английском', 'name_en')}{field('Единицы', 'units')}{field('Формула / алгоритм', 'formula')}"
                      f"{field('Тип', 'kind')}{field('Geant4', 'geant4')}{field('Файл проекта', 'project')}"
                      f"{field('Валидация / точность', 'validation')}{field('Разрешённый вывод', 'allowed')}{field('Запрещённый вывод', 'forbidden')}"
                      f"<dt>Направление при сравнении</dt><dd>{html.escape(str(rule.get('direction_ru', 'не ранжируется')))}</dd>"
                      f"<dt>Применимость</dt><dd>{html.escape(str(rule.get('applicability_ru', 'см. ограничения')))}</dd>"
                      f"</dl><p>Внешняя документация: <a href='{html.escape(item['source_url'])}' target='_blank' rel='noreferrer'>{html.escape(item['source_url'])}</a></p></article>")
    out = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Параметры Geant4-модели</title><style>
body{{font:17px/1.55 system-ui;max-width:1150px;margin:32px auto;padding:0 24px;color:#17212b}}article{{border:1px solid #c9d5df;border-radius:10px;padding:16px;margin:18px 0}}h1{{font-size:2.2em}}h2{{margin-top:0}}dt{{font-weight:700;margin-top:9px}}dd{{margin:2px 0 0}}.note{{background:#fff4cc;border-left:5px solid #d69b00;padding:14px}}a{{color:#075fbd}}</style><body>
<p><a href='/'>Расчёт</a> · <a href='/campaign-results'>Результаты серии</a> · <a href='/guide#fluence'>Что такое флюенс</a> · <a href='/guide'>Руководство</a></p><h1>Реестр параметров: дипломная Geant4-модель</h1><p class='note'>Каждая величина ниже имеет единицы, формулу, путь от Geant4 до CSV/HTML, источник и ограничение. Это не единая «точность Geant4»: статистическая ошибка, сходимость шага, чувствительность physics list и внешняя валидация учитываются отдельно.</p>{''.join(blocks)}</body></html>"""
    output = Path(args.output); output.parent.mkdir(parents=True, exist_ok=True); output.write_text(out, encoding="utf-8")
    print(f"реестр параметров: {output}")
    return 0


def cmd_damage(args: argparse.Namespace) -> int:
    import pandas as pd
    root = Path(args.results)
    result_dirs = [root] if (root / "manifest.json").exists() else sorted(root.glob("**/manifest.json"))
    frames = []
    for item in result_dirs:
        directory = item.parent if item.name == "manifest.json" else item
        if not (directory / "manifest.json").exists():
            continue
        frames.append(damage_for_result(directory, Path(args.thresholds), [float(v) for v in args.fluence]))
    if not frames:
        raise SystemExit("не найдены manifest.json результатов Geant4")
    frame = pd.concat(frames, ignore_index=True)
    output = Path(args.output); output.parent.mkdir(parents=True, exist_ok=True); frame.to_csv(output, index=False)
    print(f"NRT-оценка первичных смещений: {output}")
    return 0


def cmd_compare_perovskites(args: argparse.Namespace) -> int:
    import html
    import pandas as pd
    source = Path(args.results)
    if source.is_dir():
        source = source / "damage.csv"
    frame = pd.read_csv(source)
    active = {"MAPbI3", "FAPbI3", "CsPbI3", "TRIPLE_CATION"}
    frame = frame[frame["material"].isin(active)].copy()
    if frame.empty:
        raise SystemExit("в damage.csv нет строк четырёх основных перовскитов")
    # One row per material/particle/energy/fluence; a normalised table, no subjective score.
    table = frame.sort_values(["particle", "energy_MeV", "fluence_cm-2", "dpa_central"], na_position="last")
    friendly = table.rename(columns={"material":"Перовскит","particle":"Частица","energy_MeV":"Энергия, МэВ","fluence_cm-2":"Флюенс, частиц/см²","pka_per_primary":"PKA/первичную частицу","dpa_min":"DPA минимум","dpa_central":"DPA центральная","dpa_max":"DPA максимум","status_ru":"Статус","restriction_ru":"Ограничение"})
    output = Path(args.output); output.parent.mkdir(parents=True, exist_ok=True)
    friendly.to_csv(output.with_suffix('.csv'), index=False)
    html_out = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Сравнение перовскитов</title><style>body{{font:16px/1.5 system-ui;max-width:1500px;margin:30px auto;padding:0 20px}}table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{border:1px solid #c9d5df;padding:7px;vertical-align:top}}th{{background:#e7f0f7}}.note{{background:#fff4cc;border-left:5px solid #d69b00;padding:13px}}a{{color:#075fbd}}</style><body><p><a href='/'>← интерфейс</a> · <a href='/parameters'>объяснение параметров</a></p><h1>Сравнение физического радиационного отклика четырёх перовскитов</h1><p class='note'>Таблица не создаёт единого рейтинга. <b>PKA</b> означает Primary Knock-on Atom — первичный атом отдачи. <b>DPA</b> означает Displacements Per Atom — расчётное число первичных смещений на атом. Значения получены по NRT-формуле с диапазоном пороговой энергии смещения E<sub>d</sub>; это не число стабильных дефектов. Электрическая работоспособность и PCE (Power Conversion Efficiency — коэффициент преобразования энергии) этой моделью не определяются. Triple-cation намеренно помечается как неполный, пока нет проверенного E<sub>d</sub> для Br. <a href='/parameters#dpa'>Формула, Geant4-вход и ограничение DPA</a>.</p>{friendly.to_html(index=False, escape=True, float_format=lambda x: f'{x:.5g}')}</body></html>"""
    output.write_text(html_out, encoding="utf-8")
    print(f"сравнительная таблица: {output}")
    return 0


def cmd_perovskite_matrix(args: argparse.Namespace) -> int:
    """Public thesis command: the fixed AE9/AP9 grid and active perovskites."""
    args.campaign = str(ROOT / "config/campaigns/material_screening.json")
    return cmd_matrix(args)


def cmd_perovskite_repeat(args: argparse.Namespace) -> int:
    """Run/resume the fixed material × energy × independent-seed campaign."""
    from .repeat_campaign import run_campaign

    return run_campaign(
        args,
        root=ROOT,
        summarise_result=summarise_result,
        enrich_manifest=_enrich_manifest,
        geant4_environment=_geant4_environment,
    )


def cmd_diploma_report(args: argparse.Namespace) -> int:
    import html
    import pandas as pd
    registry = _parameter_registry()
    results = Path(args.results)
    summaries = list(results.glob("**/layer_summary.csv")) if results.is_dir() else []
    rows = []
    for path in summaries:
        manifest_path = path.parent / "manifest.json"
        if not manifest_path.exists():
            continue
        manifest = read_json(manifest_path)
        if manifest.get("study_scope", "perovskite_material") != "perovskite_material":
            continue
        summary = pd.read_csv(path)
        absorber = summary[summary["layer_name"] == "absorber"]
        if absorber.empty:
            continue
        rec = absorber.iloc[0]
        material = next((x["material"] for x in manifest.get("layers", []) if x["name"] == "absorber"), "—")
        if material not in {"MAPbI3", "FAPbI3", "CsPbI3", "TRIPLE_CATION"}:
            continue
        events = max(float(manifest.get("events", 1)), 1.0)
        coverglass_nm = next((float(x["thickness_nm"]) for x in manifest.get("layers", []) if x["name"] == "coverglass"), 0.0)
        rows.append({"Перовскит": material, "Частица": manifest.get("particle"), "Энергия, МэВ": manifest.get("energy_MeV"), "Защитное стекло SiO₂, мкм": coverglass_nm / 1000.0, "Событий Монте-Карло": int(events), "Edep, МэВ/частицу": float(rec["edep_MeV"])/events, "Eion, МэВ/частицу": float(rec.get("edep_ionizing_MeV", 0))/events, "transport NIEL, МэВ/частицу": float(rec.get("niel_transport_MeV", 0))/events, "diagnostic NIEL, МэВ/частицу": float(rec.get("niel_diagnostic_MeV", 0))/events, "Статус доказательств": "пилотный транспортный расчёт" if events < 100000 else "требует внешней валидации"})
    frame = pd.DataFrame(rows)
    glossary = " · ".join(f"<a href='/parameters#{p['id']}'>{html.escape(p['symbol'])}</a>" for p in registry["parameters"])
    output = Path(args.output); output.parent.mkdir(parents=True, exist_ok=True)
    cmd_parameter_report(argparse.Namespace(output=str(output.parent / "parameters-ru.html")))
    body = frame.to_html(index=False, escape=True, float_format=lambda x: f"{x:.5g}") if not frame.empty else "<p>Пока нет результатов активной перовскитной кампании.</p>"
    output.write_text(f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Отчёт дипломной модели</title><style>body{{font:17px/1.55 system-ui;max-width:1400px;margin:32px auto;padding:0 22px}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{border:1px solid #c7d2db;padding:7px}}th{{background:#e8f0f7}}.note{{background:#fff4cc;border-left:5px solid #d69b00;padding:14px}}a{{color:#075fbd}}</style><body><p><a href='/'>← интерфейс</a> · <a href='/parameters'>все параметры</a> · <a href='/validation-results'>валидация</a></p><h1>Моделирование характеристик перовскитов для задач космических миссий</h1><p class='note'>Здесь рассматриваются только заряженные частицы радиационных поясов: протоны и электроны. Энергии образуют параметрическую сетку AE9/AP9; это не конкретная орбита или срок миссии. Температура, Луна, солнечные протонные события (SEP), галактические космические лучи (GCR) и тяжёлые ионы в эту версию не входят.</p><p><b>Как читать столбцы:</b> Edep — полное энерговыделение; Eion — ионизирующая часть энерговыделения; transport NIEL — транспортная неионизирующая энергия; diagnostic NIEL — отдельная диагностическая неионизирующая потеря энергии. В таблице обязательно указаны толщина защитного стекла, число историй Монте‑Карло и статус доказательств. Каждое обозначение ниже связано со словарём, формулой, модулем Geant4 и ограничением.</p><p><b>Допустимый вывод:</b> модель сравнивает физический радиационный отклик и первичные атомные смещения; она не определяет PCE (Power Conversion Efficiency — коэффициент преобразования энергии) и электрическую работоспособность без отдельного электрического эксперимента.</p><h2>Результаты Geant4: однородные поглотители 500 нм</h2>{body}<h2>Словарь и происхождение показателей</h2><p>{glossary}</p><p><a href='/parameters'>Открыть полный реестр параметров, формул, модулей Geant4 и ограничений</a>.</p></body></html>""", encoding="utf-8")
    print(f"дипломный русский отчёт: {output}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m pvspace")
    sub = parser.add_subparsers(dest="command", required=True)
    matrix = sub.add_parser("matrix"); matrix.add_argument("--campaign", required=True); matrix.add_argument("--output", default="results/campaign"); matrix.add_argument("--binary", default="build/perovskite-sim"); matrix.add_argument("--threads", type=int, default=1); matrix.add_argument("--events", type=int, default=100000); matrix.add_argument("--seed", type=int, default=12345); matrix.add_argument("--coverglass-um", type=float, default=0.0); matrix.add_argument("--coverglass-set", nargs="+", type=float, help="несколько толщин SiO₂, мкм; заменяет --coverglass-um"); matrix.add_argument("--angular-distribution", choices=["normal", "cosine_front_hemisphere"], default="normal"); matrix.add_argument("--damage-model", choices=["transport_only", "nrt_displacement_estimate"], default="transport_only"); matrix.add_argument("--validation-gate", help="benchmark CSV; финальная кампания запрещена, пока не все строки пройдены"); matrix.add_argument("--dry-run", action="store_true"); matrix.set_defaults(func=cmd_matrix)
    perovskite_matrix = sub.add_parser("perovskite-matrix", help="активная матрица четырёх перовскитов на сетке AE9/AP9")
    perovskite_matrix.add_argument("--output", default="results/perovskite-matrix")
    perovskite_matrix.add_argument("--binary", default="build/perovskite-sim")
    perovskite_matrix.add_argument("--threads", type=int, default=1)
    perovskite_matrix.add_argument("--events", type=int, default=100000)
    perovskite_matrix.add_argument("--seed", type=int, default=12345)
    perovskite_matrix.add_argument("--coverglass-um", type=float, default=0.0)
    perovskite_matrix.add_argument("--coverglass-set", nargs="+", type=float)
    perovskite_matrix.add_argument("--angular-distribution", choices=["normal", "cosine_front_hemisphere"], default="normal")
    perovskite_matrix.add_argument("--damage-model", choices=["transport_only", "nrt_displacement_estimate"], default="transport_only")
    perovskite_matrix.add_argument("--validation-gate")
    perovskite_matrix.add_argument("--dry-run", action="store_true")
    perovskite_matrix.set_defaults(func=cmd_perovskite_matrix)
    perovskite_repeat = sub.add_parser(
        "perovskite-repeat",
        help="возобновляемая кампания материалов × энергий × независимых seed",
    )
    perovskite_repeat.add_argument(
        "--campaign", default="config/campaigns/perovskite_multiseed_4x4x5.json")
    perovskite_repeat.add_argument("--output", default="results/perovskite-multiseed")
    perovskite_repeat.add_argument("--binary", default="build/perovskite-sim")
    perovskite_repeat.add_argument("--threads", type=int, default=6)
    perovskite_repeat.add_argument("--events", type=int, help="тестовое переопределение events_per_seed")
    perovskite_repeat.add_argument("--max-runs", type=int, help="только первые N точек для smoke-проверки")
    perovskite_repeat.add_argument("--dry-run", action="store_true")
    perovskite_repeat.set_defaults(func=cmd_perovskite_repeat)
    run = sub.add_parser("run", help="один воспроизводимый запуск Geant4 с проверкой окружения")
    run.add_argument("--config", required=True)
    run.add_argument("--output", required=True)
    run.add_argument("--binary", default="build/perovskite-sim")
    run.add_argument("--threads", type=int, default=1)
    run.add_argument("--seed", type=int, default=12345)
    run.set_defaults(func=cmd_run)
    conv = sub.add_parser("convolve"); conv.add_argument("--campaign", required=True); conv.add_argument("--spectrum", required=True); conv.add_argument("--response", default="results/campaign"); conv.add_argument("--output", default="results/mission_convolution.csv"); conv.set_defaults(func=cmd_convolve)
    fluence = sub.add_parser("fluence"); fluence.add_argument("--response", default="results/campaign"); fluence.add_argument("--fluence", nargs="+", default=["1e10", "1e11", "1e12", "1e13", "1e14"]); fluence.add_argument("--output", default="results/fluence_response.csv"); fluence.set_defaults(func=cmd_fluence)
    energy_balance = sub.add_parser("energy-balance", help="энергетический баланс EM-slab по компактным событиям")
    energy_balance.add_argument("--result", required=True)
    energy_balance.add_argument("--output", default="results/energy_balance.json")
    energy_balance.set_defaults(func=cmd_energy_balance)
    references = sub.add_parser("references"); references.add_argument("action", choices=["fetch", "check"]); references.add_argument("--output", default="data/reference"); references.set_defaults(func=cmd_references)
    kirmani_import = sub.add_parser("import-kirmani-source", help="импортировать официальный Source Data ZIP Kirmani в CSV")
    kirmani_import.add_argument("--source", default="data/literature/raw/kirmani_2024_source_data.zip")
    kirmani_import.add_argument("--output", default="data/literature/imported/kirmani_2024")
    kirmani_import.set_defaults(func=cmd_import_kirmani_source)
    pce_report = sub.add_parser("experimental-degradation-report", help="русский отчёт PCE только по опубликованному эксперименту")
    pce_report.add_argument("--data", default="data/literature/adhikari_2025_supporting_tables_s1_s4.csv")
    pce_report.add_argument("--output", default="docs/experimental-degradation-ru.html")
    pce_report.set_defaults(func=cmd_experimental_degradation_report)
    damage = sub.add_parser("damage", help="NRT-оценка первичных атомных смещений из recoil CSV Geant4")
    damage.add_argument("--results", required=True)
    damage.add_argument("--thresholds", default="data/reference/threshold_displacement_energies.json")
    damage.add_argument("--fluence", nargs="+", default=["1e10", "1e11", "1e12", "1e13", "1e14"])
    damage.add_argument("--output", default="results/damage.csv")
    damage.set_defaults(func=cmd_damage)
    comparison = sub.add_parser("compare-perovskites", help="русская таблица сравнения без единого субъективного балла")
    comparison.add_argument("--results", required=True, help="damage.csv или каталог с ним")
    comparison.add_argument("--output", default="reports/perovskite-comparison-ru.html")
    comparison.set_defaults(func=cmd_compare_perovskites)
    parameter_report = sub.add_parser("parameter-report", help="автономный русский реестр параметров")
    parameter_report.add_argument("--output", default="docs/parameters-ru.html")
    parameter_report.set_defaults(func=cmd_parameter_report)
    diploma_report = sub.add_parser("diploma-report", help="русский отчёт активной дипломной постановки")
    diploma_report.add_argument("--results", required=True)
    diploma_report.add_argument("--language", choices=["ru"], default="ru")
    diploma_report.add_argument("--output", default="reports/diploma-report-ru.html")
    diploma_report.set_defaults(func=cmd_diploma_report)
    tandem_report = sub.add_parser("tandem-evidence-report", help="русский качественный отчёт Lang: эксперимент отдельно от Geant4 дозы")
    tandem_report.add_argument("--experiment", default="data/literature/lang_2020_operando.csv")
    tandem_report.add_argument("--fluence", required=True, help="fluence_response.csv Geant4 tandem-run")
    tandem_report.add_argument("--output", default="reports/lang-tandem-evidence-ru.html")
    tandem_report.set_defaults(func=cmd_tandem_evidence_report)
    profile_import = sub.add_parser("import-digitized-profile", help="валидировать оцифрованный SRIM/SR-NIEL профиль как secondary evidence")
    profile_import.add_argument("--input", required=True, help="CSV по data/literature/srim_profile_template.csv")
    profile_import.add_argument("--metadata", required=True, help="JSON с методом и неопределённостью оцифровки")
    profile_import.add_argument("--output", required=True)
    profile_import.set_defaults(func=cmd_import_digitized_profile)
    profile_compare = sub.add_parser("compare-profile", help="сравнить нормированную форму Geant4 и литературного depth profile")
    profile_compare.add_argument("--result", required=True, help="каталог результата Geant4")
    profile_compare.add_argument("--reference", required=True, help="официальный или оцифрованный profile CSV")
    profile_compare.add_argument("--output", required=True, help="русский HTML отчёт")
    profile_compare.add_argument("--layer", help="слой Geant4; без него сравнивается полный стек")
    profile_compare.add_argument("--metric", default="niel_transport_MeV")
    profile_compare.add_argument("--value-column", default="published_curve_value")
    profile_compare.add_argument("--curve-label", help="точная метка кривой из official Source Data")
    profile_compare.add_argument("--geometry-match", default="не подтверждено")
    profile_compare.set_defaults(func=cmd_compare_profile)
    nist = sub.add_parser("nist"); nist.add_argument("--binary", default="build/perovskite-sim"); nist.add_argument("--output", default="results/nist"); nist.add_argument("--events", type=int, default=1000); nist.add_argument("--threads", type=int, default=1); nist.add_argument("--seed", type=int, default=12345); nist.add_argument("--seeds", type=int, default=1, help="число независимых seed; для приемочной точки требуется не менее 5"); nist.add_argument("--physics-list", default="QGSP_BIC_AllHP"); nist.add_argument("--material", nargs="+", choices=["Si", "SiO2_NIST", "Au"], default=["Si", "SiO2_NIST", "Au"]); nist.add_argument("--particle", nargs="+", choices=["proton", "electron"], default=["proton", "electron"]); nist.add_argument("--energy", nargs="+", type=float, help="подмножество штатной NIST-сетки; удобно для независимого приемочного запуска"); nist.add_argument("--range-steps", type=int, default=500, help="минимум геометрических шагов в толстом NIST range slab (по умолчанию 500; не влияет на активные слои устройств)"); nist.add_argument("--skip-range", action="store_true", help="выполнить только stopping control; полезно для диагностики высокоэнергетической тонкой пластины"); nist.set_defaults(func=cmd_nist)
    antimony = sub.add_parser("antimony-benchmark", help="100/300 кэВ Sb₂S₃: Geant4 против SR-NIEL-7")
    antimony.add_argument("--binary", default="build/perovskite-sim")
    antimony.add_argument("--output", default="results/adhikari")
    antimony.add_argument("--events", type=int, default=1000)
    antimony.add_argument("--threads", type=int, default=1)
    antimony.add_argument("--seed", type=int, default=12345)
    antimony.add_argument("--physics-list", default="QGSP_BIC_AllHP")
    antimony.add_argument("--max-step-nm", type=float, default=1.0)
    antimony.set_defaults(func=cmd_antimony_benchmark)
    antimony_repeat = sub.add_parser("antimony-repeat", help="пять независимых thin-target Sb₂S₃ controls против SR-NIEL-7")
    antimony_repeat.add_argument("--binary", default="build/perovskite-sim")
    antimony_repeat.add_argument("--output", required=True)
    antimony_repeat.add_argument("--events", type=int, default=100000)
    antimony_repeat.add_argument("--seeds", type=int, default=5)
    antimony_repeat.add_argument("--threads", type=int, default=1)
    antimony_repeat.add_argument("--seed", type=int, default=12345)
    antimony_repeat.add_argument("--physics-list", default="QGSP_BIC_AllHP")
    antimony_repeat.add_argument("--max-step-nm", type=float, default=1.0)
    antimony_repeat.set_defaults(func=cmd_antimony_repeat)
    convergence = sub.add_parser("convergence", help="сходимость cut/step, seeds и physics list")
    convergence.add_argument("--campaign", default="config/campaigns/convergence_keypoints.json")
    convergence.add_argument("--binary", default="build/perovskite-sim")
    convergence.add_argument("--output", default="results/convergence")
    convergence.add_argument("--events", type=int, help="иначе events_initial из кампании")
    convergence.add_argument("--threads", type=int, default=1)
    convergence.add_argument("--point", type=int, action="append", help="индекс точки кампании; можно повторять")
    convergence.add_argument("--value", type=float, action="append", help="paired cut=max step, нм; можно повторять")
    convergence.add_argument("--seed", type=int, action="append", help="seed; можно повторять")
    convergence.add_argument("--physics-list", action="append", choices=["QGSP_BIC_AllHP", "QGSP_BIC_AllHP_EM0", "Shielding_EMZ", "FTFP_BERT_EMZ"], help="reference physics list для оценки модельной неопределённости")
    convergence.set_defaults(func=cmd_convergence)
    physics_compare = sub.add_parser("physics-compare", help="чувствительность результатов к двум явно заданным physics lists")
    physics_compare.add_argument("--reference", required=True, help="convergence.csv для QGSP_BIC_AllHP")
    physics_compare.add_argument("--control", required=True, help="convergence.csv для Shielding_EMZ")
    physics_compare.add_argument("--reference-list", default="QGSP_BIC_AllHP", choices=["QGSP_BIC_AllHP", "QGSP_BIC_AllHP_EM0", "Shielding_EMZ", "FTFP_BERT_EMZ"])
    physics_compare.add_argument("--control-list", default="Shielding_EMZ", choices=["QGSP_BIC_AllHP", "QGSP_BIC_AllHP_EM0", "Shielding_EMZ", "FTFP_BERT_EMZ"])
    physics_compare.add_argument("--step-nm", type=float, default=0.5)
    physics_compare.add_argument("--output", required=True, help="путь к русскому HTML-отчёту")
    physics_compare.set_defaults(func=cmd_physics_compare)
    validate = sub.add_parser("validate"); validate.add_argument("--suite", choices=["static", "references", "all"], default="static"); validate.add_argument("--output", default="results/validation.json"); validate.set_defaults(func=cmd_validate)
    audit = sub.add_parser("audit", help="проверка run.json schema и актуальности результатов")
    audit.add_argument("--results", default="results")
    audit.add_argument("--output", default="results/audit.json")
    audit.set_defaults(func=cmd_audit)
    benchmark = sub.add_parser("benchmark"); benchmark.add_argument("--suite", choices=["all", "nist", "kirmani", "antimony", "tandem", "electron"], default="all"); benchmark.add_argument("--nist", default="data/validation/nist_comparison.csv"); benchmark.add_argument("--srim", default="data/validation/srim_comparison.csv"); benchmark.add_argument("--antimony", default="results/adhikari/comparison.csv"); benchmark.add_argument("--kirmani", default="reports/kirmani_comparison_corrected.csv"); benchmark.add_argument("--output", default="results/benchmark.csv"); benchmark.set_defaults(func=cmd_benchmark)
    validation_report = sub.add_parser("validation-report"); validation_report.add_argument("--static", default="results/validation.json"); validation_report.add_argument("--benchmark", default="results/benchmark.csv"); validation_report.add_argument("--output", default="reports/validation-report-ru.html"); validation_report.set_defaults(func=cmd_validation_report)
    report = sub.add_parser("report"); report.add_argument("--results", default="results/campaign"); report.add_argument("--output", default="reports/space_radiation.html"); report.add_argument("--language", choices=["ru", "en"], default="ru"); report.set_defaults(func=cmd_report)
    score = sub.add_parser("score"); score.add_argument("--data", required=True); score.add_argument("--mission-ddd", type=float, required=True); score.add_argument("--uncertainty", type=float, default=0.05); score.add_argument("--bootstrap-samples", type=int, default=2000); score.add_argument("--seed", type=int, default=12345); score.add_argument("--electron-gate", action="store_true"); score.add_argument("--mode", choices=["experiment-only", "geant4-linked"], default="experiment-only", help="experiment-only не связывает fit с Geant4; geant4-linked требует пройденный validation gate"); score.add_argument("--validation-gate", help="обязателен для --mode geant4-linked"); score.add_argument("--output", default="results/score.json"); score.set_defaults(func=cmd_score)
    classify_cmd = sub.add_parser("classify"); classify_cmd.add_argument("--data", required=True); classify_cmd.add_argument("--mission-ddd", type=float, required=True); classify_cmd.add_argument("--uncertainty", type=float, default=0.05); classify_cmd.add_argument("--bootstrap-samples", type=int, default=2000); classify_cmd.add_argument("--seed", type=int, default=12345); classify_cmd.add_argument("--electron-gate", action="store_true"); classify_cmd.add_argument("--mode", choices=["experiment-only", "geant4-linked"], default="experiment-only", help="experiment-only не связывает fit с Geant4; geant4-linked требует пройденный validation gate"); classify_cmd.add_argument("--validation-gate", help="обязателен для --mode geant4-linked"); classify_cmd.add_argument("--output", default="results/classification.json"); classify_cmd.set_defaults(func=cmd_score)
    compare = sub.add_parser("compare"); compare.add_argument("--result-60kev", required=True); compare.add_argument("--result-1mev", required=True); compare.add_argument("--literature", default="data/literature/kirmani_comparison.csv"); compare.add_argument("--output", default="reports/kirmani_comparison_corrected.html"); compare.set_defaults(func=cmd_compare)
    ui = sub.add_parser("ui", help="локальный браузерный интерфейс запуска Geant4")
    ui.add_argument("--host", default="127.0.0.1")
    ui.add_argument("--port", type=int, default=8000)
    ui.add_argument("--binary", default="build/perovskite-sim")
    ui.set_defaults(func=cmd_ui)
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
