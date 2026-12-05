"""Isolated Geant4 silicon diagnostic; never writes under results/ or history."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = HERE / "baseline_runs_configured"
CASES = [(0.1, 50), (0.99, 500), (1.0, 500), (1.01, 500), (10.0, 500)]
SEEDS = [71001, 71002, 71003]
EVENTS = 5000


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for energy, thickness in CASES:
        for seed in SEEDS:
            name = f"p_{energy:g}MeV_seed{seed}"
            directory = OUT / name
            if directory.exists():
                raise RuntimeError(f"Refusing to overwrite existing run: {directory}")
            directory.mkdir()
            config = {
                "name": name,
                "materials_file": str(ROOT / "config/materials/materials.json"),
                "layers": [{"name": "silicon_control", "material": "Si", "thickness_nm": thickness}],
                "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
                "events": EVENTS, "track_sample_events": 1,
                "physics_list": "QGSP_BIC_AllHP", "production_cut_nm": 1,
                "max_step_nm": 10, "depth_bins": 10, "diagnostic_niel": True,
                "recoil_recording": True,
                "metadata": {"study": "separate silicon validation baseline; not perovskite"},
            }
            path = directory / "input.json"
            path.write_text(json.dumps(config, indent=2), encoding="utf-8")
            cmd = [str(ROOT / ".tools/bin/micromamba"), "run", "-p", str(ROOT / ".mamba/env"),
                   str(ROOT / "build/perovskite-sim"), "--config", str(path),
                   "--output", str(directory), "--threads", "1", "--seed", str(seed)]
            print(f"Running {name}", flush=True)
            env = os.environ.copy()
            data = ROOT / ".mamba/env/share/Geant4/data"
            env["G4PARTICLEHPDATA"] = str(data / "G4TENDL1.4")
            env["G4PROTONHPDATA"] = str(data / "G4TENDL1.4/Proton")
            with (directory / "run.log").open("w", encoding="utf-8") as log:
                subprocess.run(cmd, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            with (directory / "transport_nt_layer_summary.csv").open(encoding="utf-8") as f:
                data = list(csv.reader(line for line in f if not line.startswith("#")))
            if len(data) != 1:
                raise RuntimeError(f"Unexpected layer summary: {directory}")
            d = data[0]
            manifest = json.loads((directory / "manifest.json").read_text())
            density = manifest["layers"][0]["density_g_cm3"]
            mass_area = density * thickness * 1e-7
            row = {"energy_MeV": energy, "thickness_nm": thickness, "seed": seed,
                   "events": EVENTS, "density_g_cm3": density,
                   "primary_transport_sum_MeV": float(d[8]),
                   "all_tracks_transport_sum_MeV": float(d[4]),
                   "primary_diagnostic_sum_MeV": float(d[7]),
                   "primary_transport_mean_MeV_cm2_g_nominal": float(d[8]) / EVENTS / mass_area,
                   "all_tracks_transport_mean_MeV_cm2_g_nominal": float(d[4]) / EVENTS / mass_area,
                   "all_tracks_transport_se_MeV_cm2_g_nominal": float(d[12]) / mass_area,
                   "primary_diagnostic_mean_MeV_cm2_g_nominal": float(d[7]) / EVENTS / mass_area}
            rows.append(row)
            print(json.dumps(row), flush=True)
    with (HERE / "baseline_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
