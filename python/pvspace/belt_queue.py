"""Sequential, restartable 10-seed series; historical inputs are copied, never edited."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

from .cli import _geant4_environment
from .io import read_json, write_json
from .repeat_campaign import _completed, _run_config

ROOT = Path(__file__).resolve().parents[2]
NAME = "belt-10seed-20261126"
OUT = ROOT / "results" / NAME
BINARY = ROOT / "build/perovskite-sim"
SEEDS = [101, 202, 303, 404, 505, 606, 707, 808, 909, 1010]
MATERIALS = ["MAPbI3", "FAPbI3", "CsPbI3_gamma", "MAPbBr3", "CsPbBr3", "FASnI3"]
SERIES = [("proton", 1.0), ("electron", 1.0), ("proton", 0.1),
          ("electron", 0.1), ("proton", 10.0), ("electron", 10.0)]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def slug(particle: str, energy: float) -> str:
    return NAME + "-" + particle + "-" + f"{energy:g}".replace(".", "p") + "MeV"


def campaign(particle: str, energy: float) -> dict:
    return {"name": slug(particle, energy), "materials": MATERIALS, "particle": particle,
            "energies_MeV": [energy], "seeds": SEEDS, "events_per_seed": 100000,
            "fluence_cm-2": 1e12, "absorber_thickness_nm": 500.0,
            "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1.0,
            "max_step_nm": 1.0, "depth_bins": 100, "diagnostic_niel": False,
            "explicit_pka_diagnostic": True, "materials_file": str(OUT / "materials_snapshot.json"),
            "thresholds_file": str(OUT / "thresholds_snapshot.json")}


def atomic_json(path: Path, value: dict) -> None:
    temporary = path.with_suffix(".tmp")
    write_json(temporary, value)
    temporary.replace(path)


def import_old(particle: str, energy: float, material: str, seed: int, destination: Path) -> bool:
    if particle != "proton" or material not in ("MAPbI3", "FAPbI3"):
        return False
    if energy == 1.0 and seed in SEEDS[:5]:
        source = ROOT / "results/perovskite-1mev-20seeds-20261126/runs" / material / "1MeV" / f"seed{seed}"
    elif energy == 0.1 and material == "MAPbI3" and seed == 101:
        source = ROOT / "results/perovskite-multiseed-20261019/runs/MAPbI3/0p1MeV/seed101"
    else:
        return False
    if destination.exists():
        return False
    old_snapshot = ROOT / "data/reference/materials_1mev_20runs_snapshot.json"
    if not (source / "manifest.json").is_file() or not old_snapshot.is_file():
        return False
    manifest = read_json(source / "manifest.json")
    case = {"material": material, "energy_MeV": energy, "seed": seed, "replicate": SEEDS.index(seed) + 1}
    expected = _run_config(campaign(particle, energy), case, 100000, OUT / "materials_snapshot.json")
    checks = manifest.get("source_checksums", {})
    old_config = Path(checks.get("run_config", {}).get("path", ""))
    old_materials = read_json(old_snapshot)["materials"]
    new_materials = read_json(OUT / "materials_snapshot.json")["materials"]
    old_env = manifest.get("data_environment", {})
    current_env = _geant4_environment()
    compatible = (_completed(source, case, expected)
                  and manifest.get("binary", {}).get("sha256") == digest(BINARY)
                  and checks.get("materials_file", {}).get("sha256") == digest(old_snapshot)
                  and old_config.is_file() and digest(old_config) == checks.get("run_config", {}).get("sha256")
                  and old_materials.get(material) == new_materials.get(material)
                  and manifest.get("layers", [{}])[0].get("density_g_cm3") == new_materials[material]["density_g_cm3"]
                  and manifest.get("threads") == 6 and manifest.get("diagnostic_niel") is False
                  and manifest.get("recoil_recording") is True and manifest.get("angular_distribution") == "normal"
                  and manifest.get("metadata", {}).get("fluence_cm-2") == 1e12
                  and manifest.get("metadata", {}).get("coverglass_um") == 0.0
                  and bool(old_env) and all(current_env.get(k) == v for k, v in old_env.items()))
    if not compatible:
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, destination)
    copied = read_json(destination / "manifest.json")
    copied["reuse_source_directory"] = str(source)
    copied["source_checksums"]["materials_file"]["original_path"] = copied["source_checksums"]["materials_file"]["path"]
    copied["source_checksums"]["materials_file"]["path"] = str(old_snapshot)
    write_json(destination / "manifest.json", copied)
    return True


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    for source, target in [(ROOT / "config/materials/materials.json", OUT / "materials_snapshot.json"),
                           (ROOT / "data/reference/threshold_displacement_energies.json", OUT / "thresholds_snapshot.json")]:
        if not target.exists():
            shutil.copy2(source, target)
    atomic_json(OUT / "queue_manifest.json", {"materials": MATERIALS, "seeds": SEEDS,
        "series": [{"id": slug(p, e), "particle": p, "energy_MeV": e} for p, e in SERIES],
        "events_per_run": 100000, "physics_list": "QGSP_BIC_AllHP", "threads": 6,
        "materials_sha256": digest(OUT / "materials_snapshot.json"),
        "thresholds_sha256": digest(OUT / "thresholds_snapshot.json"), "binary_sha256": digest(BINARY)})
    reused = 0
    for p, energy in SERIES:
        child = ROOT / "results" / slug(p, energy)
        for material in MATERIALS:
            for seed in SEEDS:
                dest = child / "runs" / material / (f"{energy:g}".replace(".", "p") + "MeV") / f"seed{seed}"
                if import_old(p, energy, material, seed, dest):
                    reused += 1
    prior = 0
    for p, energy in SERIES:
        name = slug(p, energy)
        child = ROOT / "results" / name
        child.mkdir(parents=True, exist_ok=True)
        config = OUT / (name + ".json")
        write_json(config, campaign(p, energy))
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT / "python")
        with (OUT / (name + ".log")).open("a", encoding="utf-8") as log:
            process = subprocess.Popen([sys.executable, "-u", "-m", "pvspace", "perovskite-repeat",
                "--campaign", str(config), "--output", str(child), "--binary", str(BINARY), "--threads", "6"],
                cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            while True:
                try:
                    progress = read_json(child / "campaign_progress.json")
                except (OSError, ValueError):
                    progress = {}
                completed = prior + int(progress.get("completed_runs", 0))
                current = progress.get("current")
                events_done = 0
                events_total = 0
                if current and progress.get("stage_ru") == "Geant4: события":
                    try:
                        events = read_json(Path(current["run_dir"]) / "progress.json")
                        events_done, events_total = int(events.get("completed", 0)), int(events.get("total", 0))
                    except (OSError, ValueError, KeyError):
                        pass
                fraction = min(1, events_done / events_total) if events_total else 0
                code = process.poll()
                payload = {"stage_ru": ("ошибка: очередь остановлена" if code not in (None, 0) else progress.get("stage_ru", "подготовка")),
                    "completed_runs": completed, "total_runs": 360, "percent": 100 * (completed + fraction) / 360,
                    "events_per_run": 100000, "current": {**(current or {}), "particle": p, "series": name},
                    "current_events_completed": events_done, "current_events_total": events_total,
                    "controller_pid": os.getpid(), "reused_imported": reused, "failed_runs": progress.get("failed_runs", []),
                    "series": [slug(a, b) for a, b in SERIES]}
                atomic_json(OUT / "campaign_progress.json", payload)
                if code is not None:
                    if code != 0:
                        return code
                    break
                time.sleep(3)
        prior += 60
    atomic_json(OUT / "campaign_progress.json", {"stage_ru": "готово", "completed_runs": 360, "total_runs": 360,
        "percent": 100, "events_per_run": 100000, "current": None, "reused_imported": reused,
        "controller_pid": os.getpid(), "series": [slug(a, b) for a, b in SERIES]})
    return 0


if __name__ == "__main__":
    sys.exit(main())
