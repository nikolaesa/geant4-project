from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

from .io import read_json, validate_spectrum_rows, write_json
from .calibration import bootstrap_predict, classify, classify_ru, fit_log_ddd
from .references import check_references, fetch_nist, write_provenance


ROOT = Path(__file__).resolve().parents[2]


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
         "niel_transport_MeV", "edep_ionizing_MeV", "steps"],
    )
    compact_depth = _read_compact_scores(
        result_dir, "depth_profile",
        ["layer", "layer_name", "depth_nm", "edep_MeV",
         "niel_diagnostic_MeV", "niel_transport_MeV", "edep_ionizing_MeV",
         "steps"],
    )
    manifest_path = result_dir / "manifest.json"
    manifest = read_json(manifest_path) if manifest_path.exists() else {}
    layer_meta = {item["name"]: item for item in manifest.get("layers", [])}
    summary_path = result_dir / "layer_summary.csv"
    if not compact_summary.empty:
        compact_summary.to_csv(summary_path, index=False)
        compact_depth.to_csv(result_dir / "depth_profile.csv", index=False)
        return summary_path
    frame = _read_steps(result_dir)
    if frame.empty:
        pd.DataFrame(columns=["layer", "layer_name", "edep_MeV", "niel_diagnostic_MeV", "niel_transport_MeV", "edep_ionizing_MeV", "steps"]).to_csv(summary_path, index=False)
        return summary_path
    grouped = frame.groupby(["layer", "layer_name"], dropna=False).agg(
        edep_MeV=("edep_MeV", "sum"), edep_ionizing_MeV=("edep_ionizing_MeV", "sum"), niel_diagnostic_MeV=("niel_diagnostic_MeV", "sum"), niel_transport_MeV=("niel_transport_MeV", "sum"), steps=("layer", "size")
    ).reset_index()
    grouped.to_csv(summary_path, index=False)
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
    depth.to_csv(result_dir / "depth_profile.csv", index=False)
    return summary_path


def cmd_matrix(args: argparse.Namespace) -> int:
    campaign = read_json(args.campaign)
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
    for index, item in enumerate(campaign.get("runs", [])):
        material_id = item["material"]
        run = dict(base_run)
        coverglass_tag = f"_cg{args.coverglass_um:g}um" if float(args.coverglass_um) > 0 else ""
        run["name"] = f"{campaign.get('name', 'campaign')}_{index:03d}_{material_id}{coverglass_tag}"
        run["device_id"] = "material_screening"
        run["particle"] = item.get("particle", "proton")
        run["materials_file"] = str((ROOT / "config/materials/materials.json").resolve())
        run["device_file"] = str((ROOT / "config/devices/devices.json").resolve())
        run["events"] = int(args.events)
        if args.events < 10000:
            # Fast campaign smoke mode; production campaigns retain the
            # configured convergence settings from material_screening.json.
            run["production_cut_nm"] = max(float(run.get("production_cut_nm", 1.0)), 10.0)
            run["max_step_nm"] = max(float(run.get("max_step_nm", 1.0)), 10.0)
        run["particle"] = {"name": item.get("particle", "proton"), "energy_MeV": float(item["energies_MeV"][0]), "direction": [0, 0, 1]}
        layers = [dict(layer) for layer in device_root["devices"]["material_screening"]["layers"]]
        if float(args.coverglass_um) > 0:
            layers.insert(0, {"name": "coverglass", "material": "SiO2", "thickness_nm": float(args.coverglass_um) * 1000.0})
        for layer in layers:
            if layer["name"] == "absorber":
                layer["material"] = material_id
        run["layers"] = layers
        for energy in item["energies_MeV"]:
            run["particle"]["energy_MeV"] = float(energy)
            run_path = output_root / "configs" / f"{index:03d}_{material_id}_{energy:g}.json"
            write_json(run_path, run)
            generated.append(run_path)
            if args.dry_run:
                continue
            result_dir = output_root / f"{index:03d}_{material_id}_{energy:g}MeV_cg{args.coverglass_um:g}um"
            command = [str(binary), "--config", str(run_path), "--output", str(result_dir), "--threads", str(args.threads), "--seed", str(args.seed + len(generated))]
            subprocess.run(command, check=True, env=run_env)
            summarise_result(result_dir)
    write_json(output_root / "campaign_manifest.json", {"campaign": campaign, "runs": [str(p) for p in generated]})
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
            electron_without_displacement_model = str(manifest.get("particle", "")) == "electron"
            for fluence in fluences:
                rows.append({
                    "run": manifest["name"], "particle": manifest["particle"],
                    "energy_MeV": manifest["energy_MeV"], "layer_name": layer.layer_name,
                    "fluence_cm-2": fluence, "areal_density_g_cm-2": areal_density,
                    "edep_MeV_per_primary": edep_per_primary,
                    "edep_ionizing_MeV_per_primary": ionizing_per_primary,
                    "niel_diagnostic_MeV_per_primary": niel_diagnostic_per_primary,
                    "niel_transport_MeV_per_primary": niel_transport_per_primary,
                    "absorbed_dose_total_Gy": edep_per_primary * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "tid_Gy": ionizing_per_primary * fluence * 1.602176634e-13 / (areal_density * 1e-3),
                    "ddd_MeV_g": float("nan") if electron_without_displacement_model else niel_diagnostic_per_primary * fluence / areal_density,
                    "ddd_transport_MeV_g": float("nan") if electron_without_displacement_model else niel_transport_per_primary * fluence / areal_density,
                    "ddd_definition": "для электронов DDD не рассчитана: требуется отдельная модель electron–nucleus NIEL" if electron_without_displacement_model else "диагностическая NIEL: до отдельной валидации не использовать для PCE",
                })
    if not rows:
        raise SystemExit("не найдены layer_summary.csv для fluence-агрегации")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(output, index=False)
    print(f"записано: {output}")
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    materials = read_json(ROOT / "config/materials/materials.json")["materials"]
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]
    errors = []
    for material_id, material in materials.items():
        if float(material["density_g_cm3"]) <= 0 or any(float(value) <= 0 for value in material["atoms"].values()):
            errors.append(f"материал {material_id}: некорректная плотность или состав")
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
    if args.suite in {"references", "all"}:
        errors.extend(check_references(ROOT / "data" / "reference"))
    result = {"status": "ok" if not errors else "failed", "suite": args.suite, "errors": errors, "materials": len(materials), "devices": len(devices), "orbit_model": False, "temperature_model": False, "lunar_model": False}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_json(output, result)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if not errors else 1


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


def _log_interp(frame, energy: float, column: str) -> float:
    import numpy as np
    x = frame["energy_MeV"].to_numpy(dtype=float)
    y = frame[column].to_numpy(dtype=float)
    return float(np.exp(np.interp(np.log(energy), np.log(x), np.log(y))))


def cmd_nist(args: argparse.Namespace) -> int:
    """Run thin-slab stopping and thick-slab projected-range controls."""
    import pandas as pd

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
    target_sets = [("proton", "pstar", [0.05, 0.06, 0.1, 0.15, 0.3, 1.0, 10.0, 20.0, 68.0, 100.0]), ("electron", "estar", [0.04, 0.1, 0.3, 0.5, 1.0, 3.0, 5.0, 10.0])]
    for particle, table_name, energies in target_sets:
        if particle not in args.particle:
            continue
        for material in args.material:
            reference = pd.read_csv(reference_root / f"nist_{table_name}_{material}.csv")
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
                thin = {"name": f"nist_stop_{particle}_{material}_{energy:g}", "materials_file": str((ROOT / "config/materials/materials.json").resolve()), "layers": [{"name": "control", "material": material, "thickness_nm": thin_thickness_nm}], "particle": {"name": particle, "energy_MeV": energy, "direction": [0, 0, 1]}, "events": args.events, "physics_list": args.physics_list, "production_cut_nm": 1.0, "max_step_nm": thin_step_nm, "metadata": {"validation": "NIST stopping power", "target_energy_loss_fraction": 0.01}}
                thin_config = config_root / f"stop_{particle}_{material}_{energy:g}.json"
                thin_out = output_root / f"stop_{particle}_{material}_{energy:g}"
                write_json(thin_config, thin)
                subprocess.run([str(binary), "--config", str(thin_config), "--output", str(thin_out), "--threads", str(args.threads), "--seed", str(args.seed)], check=True, env=run_env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
                steps = _read_steps(thin_out)
                primary = steps[(steps["track"] == 1) & (steps["particle"] == ("e-" if particle == "electron" else "proton"))]
                loss = float((primary["pre_kinetic_MeV"] - primary["post_kinetic_MeV"]).sum())
                path_cm = float(primary["step_nm"].sum()) * 1e-7
                # Both loss and path are summed over all primaries; the event
                # count therefore cancels and must not be applied a second time.
                geant_stop = loss / max(path_cm * density, 1e-30)
                stopping_ok = abs(geant_stop-ref_stop)/ref_stop <= 0.05
                records.append({"benchmark_id": "NIST", "particle": particle, "material": material, "energy_MeV": energy, "metric": "total_stopping_MeV_cm2_g", "reference": ref_stop, "geant4": geant_stop, "tolerance": 0.05, "events": args.events, "statistical_level": "приёмочный" if args.events >= 100000 else "пилот (<1e5 событий)", "status": "пройден" if stopping_ok else "не пройден"})

                range_ref = _log_interp(reference, energy, "projected_g_cm2" if particle == "proton" else "csda_g_cm2") / density
                thickness_nm = max(range_ref * 1.25 * 1e7, 1000.0)
                thick = dict(thin)
                thick["name"] = f"nist_range_{particle}_{material}_{energy:g}"
                thick["layers"] = [{"name": "control", "material": material, "thickness_nm": thickness_nm}]
                # Use the same event count as stopping-power control.  A
                # reduced value is allowed only when the caller deliberately
                # requests a pilot run; it cannot obtain an acceptance status.
                thick["events"] = args.events
                # The low-energy range is only hundreds of nm: a 100-nm step
                # biases its terminal depth.  At large ranges use >=10,000
                # steps, which is sufficient for a 5% projected-range check.
                thick["max_step_nm"] = min(100000.0, max(1.0, thickness_nm / 10000.0))
                range_config = config_root / f"range_{particle}_{material}_{energy:g}.json"
                range_out = output_root / f"range_{particle}_{material}_{energy:g}"
                write_json(range_config, thick)
                subprocess.run([str(binary), "--config", str(range_config), "--output", str(range_out), "--threads", str(args.threads), "--seed", str(args.seed + 1)], check=True, env=run_env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
                steps = _read_steps(range_out)
                primary = steps[(steps["track"] == 1) & (steps["particle"] == ("e-" if particle == "electron" else "proton"))]
                terminal = primary.groupby("event", as_index=False).agg(depth_nm=("depth_nm", "max"), post_kinetic_MeV=("post_kinetic_MeV", "last"))
                stopped = terminal[terminal["post_kinetic_MeV"] < 1e-6]
                geant_range = float(stopped["depth_nm"].mean() * 1e-7) if not stopped.empty else float("nan")
                deviation = abs(geant_range-range_ref)/range_ref if math.isfinite(geant_range) else float("inf")
                range_ok = deviation <= 0.05
                records.append({"benchmark_id": "NIST", "particle": particle, "material": material, "energy_MeV": energy, "metric": "projected_range_cm", "reference": range_ref, "geant4": geant_range, "tolerance": 0.05, "events": thick["events"], "statistical_level": "приёмочный" if thick["events"] >= 100000 else "пилот (<1e5 событий)", "status": "пройден" if range_ok else "не пройден"})
    frame = pd.DataFrame(records)
    frame["deviation"] = (frame["geant4"] - frame["reference"]).abs() / frame["reference"].abs()
    target = ROOT / "data/validation/nist_comparison.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    # A NIST job may validate one material/particle at a time.  Preserve
    # completed independent groups and replace only the group recalculated by
    # this invocation; this prevents the last job from silently erasing the
    # previous Si/SiO2/Au evidence.
    if target.exists():
        previous = pd.read_csv(target)
        pairs = {(row["particle"], row["material"]) for row in records}
        keep = previous[~previous.apply(lambda row: (row.get("particle"), row.get("material")) in pairs, axis=1)]
        frame = pd.concat([keep, frame], ignore_index=True)
    frame.to_csv(target, index=False)
    print(f"NIST-сравнение записано: {target}")
    return 0 if bool((frame["status"] == "пройден").all()) else 1


def cmd_benchmark(args: argparse.Namespace) -> int:
    import pandas as pd

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    records = []
    paths = []
    if args.suite in {"all", "nist"}:
        paths.append(Path(args.nist))
    # SRIM profile tables belong to Sb/tandem checks.  Kirmani has its own
    # full-stack equal-NIEL comparison below; do not mask it with an unrelated
    # empty generic table.
    if args.suite in {"all", "antimony", "tandem"}:
        paths.append(Path(args.srim))
    for path in paths:
        if not path.exists():
            records.append({"источник": str(path), "статус": "нет исходных данных", "макс_отклонение": ""})
            continue
        frame = pd.read_csv(path)
        if frame.empty or frame.dropna(how="all").empty:
            records.append({"источник": str(path), "статус": "нет исходных данных", "макс_отклонение": ""})
            continue
        if not {"reference", "geant4"}.issubset(frame.columns):
            records.append({"источник": str(path), "статус": "неверная схема", "макс_отклонение": ""})
            continue
        deviation = ((frame["geant4"] - frame["reference"]).abs() / frame["reference"].abs()).max()
        limit = 0.05 if "nist" in path.name.lower() else 0.20
        insufficient_statistics = "events" in frame.columns and float(frame["events"].min()) < 100000
        status = "недостаточная статистика" if insufficient_statistics else ("пройден" if deviation <= limit else "не пройден")
        records.append({"источник": str(path), "статус": status, "макс_отклонение": float(deviation), "порог": limit, "suite": "nist" if "nist" in path.name.lower() else "srim"})
    kirmani_path = Path(args.kirmani)
    if args.suite in {"all", "kirmani"} and kirmani_path.exists():
        comparison = pd.read_csv(kirmani_path)
        ratio = float(comparison["Geant4_NIEL_60keV_to_1MeV_ratio"].iloc[0])
        reference = float(comparison["published_SRIM_equal_NIEL_fluence_ratio"].iloc[0])
        deviation = abs(ratio - reference) / reference
        records.append({"источник": str(kirmani_path), "статус": "пройден" if deviation <= 0.20 else "расхождение >20%", "макс_отклонение": deviation, "порог": 0.20, "Geant4_отношение": ratio, "опубликованное_отношение": reference, "suite": "kirmani", "comment_ru": "Сравнение допустимо только для суммарной одинаково определённой NIEL полного стека."})
    requirements = {
        "antimony": "data/literature/adhikari_pce_template.csv: заполнить Supporting Tables S1-S5 и SRIM-профили S3/S4",
        "tandem": "data/literature/lang_2020_operando.csv: оцифровать Figure 1E/S3 с ошибкой оцифровки",
        "electron": "data/literature/electron_1MeV.csv: занести PCE/JV точки и размер выборки",
    }
    for suite, requirement in requirements.items():
        if args.suite in {"all", suite}:
            records.append({"источник": requirement, "статус": "ожидает source-derived данных", "макс_отклонение": "", "порог": "", "suite": suite, "comment_ru": "Шаблон создан; численные результаты не подменяются оценками."})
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
            rows.append({"Проверка": str(item.get("suite", item.get("источник", "benchmark"))), "Статус": str(item.get("статус", "ожидает")), "Что это означает": str(item.get("comment_ru", item.get("источник", "")))})
    else:
        rows.append({"Проверка": "Численные benchmarks", "Статус": "ожидает", "Что это означает": "Запустите pvspace nist и pvspace benchmark."})
    table = pd.DataFrame(rows).to_html(index=False, escape=True, classes="status")
    source_path = ROOT / "data/literature/validation_sources.json"
    sources = read_json(source_path) if source_path.exists() else {}
    source_items = "".join(f"<li><b>{name}</b>: {value.get('doi', value.get('miyazawa_2018', ''))} — {value.get('status', value.get('result', 'источник для benchmark'))}</li>" for name, value in sources.items())
    html = f"""<!doctype html><html lang='ru'><meta charset='utf-8'><title>Статус валидации Geant4</title>
<style>body{{font:18px/1.5 system-ui;max-width:1100px;margin:36px auto;padding:0 22px;color:#18212b}} h1{{font-size:2em}} .note{{background:#fff4cc;border-left:5px solid #d59a00;padding:16px}} .ok{{background:#eaf7ed}} table{{border-collapse:collapse;width:100%;margin:1em 0}}td,th{{border:1px solid #ccd4dc;padding:10px;text-align:left;vertical-align:top}}th{{background:#eaf0f5}}</style>
<h1>Статус валидации Geant4-модели</h1>
<p class='note'><b>Главный вывод:</b> транспортный отклик можно интерпретировать только после прохождения численных проверок. Расчёт TID/NIEL сам по себе не доказывает сохранение КПД; для PCE нужна калибровка по эксперименту той же архитектуры.</p>
<h2>Что проверено сейчас</h2>{table}
<h2>Литературные источники</h2><ul>{source_items}</ul>
<h2>Правило классификации</h2><p>«Работает» означает нижнюю границу 95%-го интервала PCE remaining factor не ниже 0,80. Если нет трёх независимых экспериментальных fluence для одной архитектуры, отчёт обязан вывести «физический отклик рассчитан, работоспособность не определена».</p>
<h2>Ближайшие действия</h2><ol><li>Завершить NIST stopping power/range.</li><li>Пересчитать Kirmani после исправления состава и интегрировать NIEL по полному стеку.</li><li>Ввести Supporting Tables Sb и оцифровать profiles/PCE с указанной погрешностью.</li><li>Сформировать итоговую таблицу PCE только для доказательно калиброванных точек.</li></ol></html>"""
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
                           subplot_titles=(("NIEL по энергии и слоям", "Профиль энерговыделения по глубине") if russian else ("NIEL by energy and layer", "Deposited energy depth profile")))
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
                         xaxis_title=("Энергия [МэВ]" if russian else "Energy [MeV]"), yaxis_title=("NIEL [МэВ/запуск]" if russian else "NIEL [MeV/run]"),
                         xaxis2_title=("Глубина [нм]" if russian else "Depth [nm]"), yaxis2_title=("Энерговыделение [МэВ]" if russian else "Deposited energy [MeV]"))
    div = figure.to_html(full_html=False, include_plotlyjs=False)
    if russian:
        table = data.rename(columns={"run": "запуск", "particle": "частица", "energy_MeV": "энергия, МэВ", "layer": "слой", "edep_MeV": "полное энерговыделение, МэВ", "niel_diagnostic_MeV": "диагностическая NIEL, МэВ", "niel_transport_MeV": "транспортная неионизирующая энергия, МэВ"}).to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    else:
        table = data.to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    title = "Радиационный отклик солнечных материалов" if russian else "Perovskite Space Radiation"
    note = "Отчёт построен по результатам Geant4. Диагностическая NIEL и транспортная неионизирующая энергия показаны раздельно; вывод о PCE допустим только после литературной калибровки." if russian else "Autonomous report generated from Geant4 CSV summaries."
    fluence_table = ""
    fluence_path = result_root / "fluence_response.csv"
    if fluence_path.exists():
        fluence = pd.read_csv(fluence_path).head(1000)
        if russian:
            fluence = fluence.rename(columns={"particle": "частица", "energy_MeV": "энергия, МэВ", "layer_name": "слой", "fluence_cm-2": "флюенс, см⁻²", "tid_Gy": "TID, Гр", "ddd_MeV_g": "DDD (диагностическая), МэВ/г", "ddd_transport_MeV_g": "DDD (транспортная), МэВ/г", "ddd_definition": "примечание"})
        fluence_table = "<h2>Отклик для заданной fluence</h2>" + fluence.to_html(index=False, classes="summary", float_format=lambda value: f"{value:.6g}")
    html = "<!doctype html><html lang='ru'><meta charset='utf-8'><title>" + title + "</title><style>body{font-family:system-ui;margin:2rem}.summary{border-collapse:collapse}.summary td,.summary th{padding:.3rem;border:1px solid #bbb}</style><script>" + get_plotlyjs() + "</script><body><h1>" + title + "</h1><p>" + note + "</p>" + div + table + fluence_table + "</body></html>"
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding="utf-8")
    print(f"wrote {output}")
    return 0


def cmd_score(args: argparse.Namespace) -> int:
    import pandas as pd
    frame = pd.read_csv(args.data)
    required = {"ddd_MeV_g", "remaining_factor"}
    if not required.issubset(frame.columns):
        raise SystemExit(f"score input requires {sorted(required)}")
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
    if "remaining_factor_sigma" in frame.columns:
        try:
            interval = bootstrap_predict(frame["ddd_MeV_g"], frame["remaining_factor"], frame["remaining_factor_sigma"], mission_ddd, samples=args.bootstrap_samples, seed=args.seed)
            prediction, lower, upper = interval["median"], interval["lower_95"], interval["upper_95"]
        except ValueError as error:
            result = {"status": "insufficient_data", "status_ru": "недостаточно данных", "reason": str(error)}
            write_json(args.output, result)
            print(json.dumps(result, ensure_ascii=False, indent=2))
            return 0
    else:
        lower = max(0.0, prediction - float(args.uncertainty))
        upper = min(1.2, prediction + float(args.uncertainty))
    factor = mission_ddd / max(model.ddd_max_MeV_g, 1e-30)
    status = classify(lower, upper, electron_gate=args.electron_gate, extrapolation_factor=factor)
    result = {"model": model.__dict__, "ddd_MeV_g": mission_ddd, "prediction": prediction, "lower_95": lower, "upper_95": upper, "interval_method": "bootstrap" if "remaining_factor_sigma" in frame.columns else "ручная неопределённость (не является bootstrap)", "extrapolation_factor": factor, "electron_gate": args.electron_gate, "status": status, "status_ru": classify_ru(status)}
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m pvspace")
    sub = parser.add_subparsers(dest="command", required=True)
    matrix = sub.add_parser("matrix"); matrix.add_argument("--campaign", required=True); matrix.add_argument("--output", default="results/campaign"); matrix.add_argument("--binary", default="build/perovskite-sim"); matrix.add_argument("--threads", type=int, default=1); matrix.add_argument("--events", type=int, default=100000); matrix.add_argument("--seed", type=int, default=12345); matrix.add_argument("--coverglass-um", type=float, default=0.0); matrix.add_argument("--dry-run", action="store_true"); matrix.set_defaults(func=cmd_matrix)
    conv = sub.add_parser("convolve"); conv.add_argument("--campaign", required=True); conv.add_argument("--spectrum", required=True); conv.add_argument("--response", default="results/campaign"); conv.add_argument("--output", default="results/mission_convolution.csv"); conv.set_defaults(func=cmd_convolve)
    fluence = sub.add_parser("fluence"); fluence.add_argument("--response", default="results/campaign"); fluence.add_argument("--fluence", nargs="+", default=["1e10", "1e11", "1e12", "1e13", "1e14"]); fluence.add_argument("--output", default="results/fluence_response.csv"); fluence.set_defaults(func=cmd_fluence)
    references = sub.add_parser("references"); references.add_argument("action", choices=["fetch", "check"]); references.add_argument("--output", default="data/reference"); references.set_defaults(func=cmd_references)
    nist = sub.add_parser("nist"); nist.add_argument("--binary", default="build/perovskite-sim"); nist.add_argument("--output", default="results/nist"); nist.add_argument("--events", type=int, default=1000); nist.add_argument("--threads", type=int, default=1); nist.add_argument("--seed", type=int, default=12345); nist.add_argument("--physics-list", default="QGSP_BIC_AllHP"); nist.add_argument("--material", nargs="+", choices=["Si", "SiO2_NIST", "Au"], default=["Si", "SiO2_NIST", "Au"]); nist.add_argument("--particle", nargs="+", choices=["proton", "electron"], default=["proton", "electron"]); nist.set_defaults(func=cmd_nist)
    validate = sub.add_parser("validate"); validate.add_argument("--suite", choices=["static", "references", "all"], default="static"); validate.add_argument("--output", default="results/validation.json"); validate.set_defaults(func=cmd_validate)
    benchmark = sub.add_parser("benchmark"); benchmark.add_argument("--suite", choices=["all", "nist", "kirmani", "antimony", "tandem", "electron"], default="all"); benchmark.add_argument("--nist", default="data/validation/nist_comparison.csv"); benchmark.add_argument("--srim", default="data/validation/srim_comparison.csv"); benchmark.add_argument("--kirmani", default="reports/kirmani_comparison_corrected.csv"); benchmark.add_argument("--output", default="results/benchmark.csv"); benchmark.set_defaults(func=cmd_benchmark)
    validation_report = sub.add_parser("validation-report"); validation_report.add_argument("--static", default="results/validation.json"); validation_report.add_argument("--benchmark", default="results/benchmark.csv"); validation_report.add_argument("--output", default="reports/validation-report-ru.html"); validation_report.set_defaults(func=cmd_validation_report)
    report = sub.add_parser("report"); report.add_argument("--results", default="results/campaign"); report.add_argument("--output", default="reports/space_radiation.html"); report.add_argument("--language", choices=["ru", "en"], default="ru"); report.set_defaults(func=cmd_report)
    score = sub.add_parser("score"); score.add_argument("--data", required=True); score.add_argument("--mission-ddd", type=float, required=True); score.add_argument("--uncertainty", type=float, default=0.05); score.add_argument("--bootstrap-samples", type=int, default=2000); score.add_argument("--seed", type=int, default=12345); score.add_argument("--electron-gate", action="store_true"); score.add_argument("--output", default="results/score.json"); score.set_defaults(func=cmd_score)
    classify_cmd = sub.add_parser("classify"); classify_cmd.add_argument("--data", required=True); classify_cmd.add_argument("--mission-ddd", type=float, required=True); classify_cmd.add_argument("--uncertainty", type=float, default=0.05); classify_cmd.add_argument("--bootstrap-samples", type=int, default=2000); classify_cmd.add_argument("--seed", type=int, default=12345); classify_cmd.add_argument("--electron-gate", action="store_true"); classify_cmd.add_argument("--output", default="results/classification.json"); classify_cmd.set_defaults(func=cmd_score)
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
