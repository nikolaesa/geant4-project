"""Reproducible full-Geant4 Si control; never writes to the perovskite history."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "python"))
from pvspace.silicon_niel import generate  # noqa: E402

OUT = HERE / "hybrid_validation_runs"
BIN = HERE / "app_build/perovskite-sim"
SEED = 31001
CASES = [
    *[(f"e{energy:g}_seed{seed}", energy, thickness, 10, seed, 1, True)
      for energy, thickness in [(0.1, 50), (1., 500), (10., 500)]
      for seed in [31001, 31002, 31003]],
    ("e10_legacy_same_seed", 10., 500, 10, SEED, 1, False),
    ("e10_repeat_same_seed", 10., 500, 10, SEED, 1, True),
    ("e10_step1", 10., 500, 1, SEED, 1, True),
    ("e10_step50", 10., 500, 50, SEED, 1, True),
    ("e10_threads2", 10., 500, 10, SEED, 2, True),
    ("e005_outside_domain", .05, 500, 10, SEED, 1, True),
]


def run(case):
    name, energy, thickness, step, seed, threads, enabled = case
    directory = OUT / name
    if directory.exists():
        raise RuntimeError(f"Refusing to overwrite {directory}")
    directory.mkdir()
    config = {"name": name, "materials_file": str(ROOT / "config/materials/materials.json"),
              "layers": [{"name": "silicon_control", "material": "Si", "thickness_nm": thickness}],
              "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
              "events": 3000, "track_sample_events": 1, "physics_list": "QGSP_BIC_AllHP",
              "production_cut_nm": 1, "max_step_nm": step, "depth_bins": 10,
              "diagnostic_niel": True, "recoil_recording": True, "study_scope": "silicon_control",
              "silicon_niel_mode": "si_proton_hybrid_v1" if enabled else "disabled",
              "silicon_hadronic_reference_path": str(ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json"),
              "metadata": {"study": "isolated Si full transport control; not perovskite"}}
    config_path = directory / "input.json"
    config_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    env = os.environ.copy()
    data = ROOT / ".mamba/env/share/Geant4/data/G4TENDL1.4"
    env["G4PARTICLEHPDATA"], env["G4PROTONHPDATA"] = str(data), str(data / "Proton")
    command = [str(ROOT / ".tools/bin/micromamba"), "run", "-p", str(ROOT / ".mamba/env"),
               str(BIN), "--config", str(config_path), "--output", str(directory),
               "--threads", str(threads), "--seed", str(seed)]
    print("START", name, flush=True)
    with (directory / "run.log").open("w", encoding="utf-8") as log:
        subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    result = generate(directory, 1e12) if enabled else None
    print("DONE", name, json.dumps(result["layers"] if result else None), flush=True)
    return name


def main():
    OUT.mkdir(exist_ok=True)
    if not BIN.exists():
        raise RuntimeError(f"Missing isolated application build: {BIN}")
    # Two processes at most: Geant4 HP initialisation is memory intensive.
    with ThreadPoolExecutor(max_workers=2) as executor:
        list(executor.map(run, CASES))


if __name__ == "__main__":
    main()
