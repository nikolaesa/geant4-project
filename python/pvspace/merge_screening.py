"""Combine the two 1 MeV proton cohorts, without modifying source runs.

The old registry is an exact, checksum-verified snapshot; new materials are
allowed to be added but the old compositions must remain identical. No Geant4
calculation is performed here.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import pandas as pd

from .io import read_json, write_json
from .repeat_campaign import aggregate_replicates, build_rankings, _render_report

OLD = ("MAPbI3", "FAPbI3", "CsPbI3")
NEW = ("FASnI3", "MAPbBr3")
SEEDS = (101, 202, 303)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def merge(old_dir: Path, new_dir: Path, output: Path, materials_file: Path,
          old_materials_snapshot: Path) -> None:
    if output.exists():
        raise ValueError("Выходной каталог уже существует; выберите новый, чтобы сохранить данные")
    old_materials = read_json(old_materials_snapshot)["materials"]
    current_materials = read_json(materials_file)["materials"]
    if any(old_materials.get(name) != current_materials.get(name) for name in OLD):
        raise ValueError("Исходные определения старых материалов изменились")
    registry_hashes = (_sha256(old_materials_snapshot), _sha256(materials_file))
    frames = []
    runtime_signature = None
    for directory, names, expected_registry in ((old_dir, OLD, registry_hashes[0]),
                                                 (new_dir, NEW, registry_hashes[1])):
        campaign = read_json(directory / "campaign_manifest.json")
        if campaign.get("status") != "completed":
            raise ValueError("Объединять можно только завершённые кампании")
        frame = pd.read_csv(directory / "replicates.csv")
        chosen = frame[frame["material"].isin(names) & frame["seed"].isin(SEEDS) &
                       (frame["energy_MeV"] == 1.0)].copy()
        expected = {(name, seed) for name in names for seed in SEEDS}
        found = [(str(row.material), int(row.seed)) for row in chosen.itertuples()]
        if len(found) != len(expected) or set(found) != expected:
            raise ValueError("Нет полного набора уникальных материалов и seed")
        for row in chosen.itertuples():
            run_dir = Path(row.run_dir).resolve()
            if directory.resolve() not in run_dir.parents:
                raise ValueError("Каталог запуска находится вне своей кампании")
            manifest = read_json(run_dir / "manifest.json")
            meta, layers = manifest.get("metadata", {}), manifest.get("layers", [])
            checks = (manifest.get("particle") == "proton", manifest.get("energy_MeV") == 1.0,
                      manifest.get("seed") == int(row.seed), manifest.get("events") == 100000,
                      manifest.get("physics_list") == "QGSP_BIC_AllHP", manifest.get("production_cut_nm") == 1.0,
                      manifest.get("max_step_nm") == 1.0, manifest.get("diagnostic_niel") is False,
                      manifest.get("recoil_recording") is True, manifest.get("angular_distribution") == "normal",
                      meta.get("fluence_cm-2") == 1e12, meta.get("coverglass_um") == 0.0,
                      len(layers) == 1, len(layers) == 1 and layers[0].get("material") == row.material,
                      len(layers) == 1 and layers[0].get("thickness_nm") == 500.0,
                      len(layers) == 1 and layers[0].get("density_g_cm3") == current_materials[row.material]["density_g_cm3"],
                      int(row.events) == 100000, row.physics_list == "QGSP_BIC_AllHP",
                      row.production_cut_nm == 1.0, row.max_step_nm == 1.0,
                      manifest.get("source_checksums", {}).get("materials_file", {}).get("sha256") == expected_registry)
            if not all(checks):
                raise ValueError(f"Несопоставимый manifest: {run_dir}")
            binary = manifest.get("binary", {}).get("sha256")
            version = manifest.get("geant4_version")
            environment = manifest.get("data_environment")
            if not binary or not version or not environment:
                raise ValueError(f"Неполные сведения о версии модели: {run_dir}")
            signature = (binary, version, environment)
            if runtime_signature is None:
                runtime_signature = signature
            elif runtime_signature != signature:
                raise ValueError("Различаются binary, Geant4 или наборы физических данных")
        chosen["particle"] = "proton"
        frames.append(chosen)
    replicates = pd.concat(frames, ignore_index=True)
    aggregate = aggregate_replicates(replicates)
    rankings = build_rankings(aggregate)
    # Create the destination only after all input checks have succeeded.
    output.mkdir(parents=True, exist_ok=False)
    replicates.to_csv(output / "replicates.csv", index=False)
    aggregate.to_csv(output / "aggregate.csv", index=False)
    rankings.to_csv(output / "rankings.csv", index=False)
    spec = {"materials": [*OLD, *NEW], "energies_MeV": [1.0], "seeds": list(SEEDS),
            "particle": "proton", "events_per_seed": 100000, "fluence_cm-2": 1e12,
            "absorber_thickness_nm": 500, "coverglass_um": 0, "physics_list": "QGSP_BIC_AllHP",
            "production_cut_nm": 1.0, "max_step_nm": 1.0, "diagnostic_niel": False}
    _render_report(output, spec, aggregate, rankings)
    write_json(output / "campaign_manifest.json", {"status": "completed", "campaign": spec,
               "planned_runs": len(replicates), "runs": replicates[["material", "seed", "run_dir"]].to_dict(orient="records"),
               "sources": [str(old_dir.resolve()), str(new_dir.resolve())],
               "note_ru": "Объединены сохранённые результаты, Geant4 не запускался; входные каталоги не изменены."})
    write_json(output / "campaign_progress.json", {"stage_ru": "готово", "completed_runs": len(replicates),
               "total_runs": len(replicates), "percent": 100.0, "events_per_run": 100000,
               "seeds": list(SEEDS), "current": None})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--materials", type=Path, required=True)
    parser.add_argument("--old-materials-snapshot", type=Path, required=True)
    args = parser.parse_args()
    merge(args.old, args.new, args.output, args.materials, args.old_materials_snapshot)


if __name__ == "__main__":
    main()
