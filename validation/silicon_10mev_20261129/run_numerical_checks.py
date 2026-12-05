"""Independent small Geant4 transport controls, separate from user history."""
import csv
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = HERE / "numerical_check_runs"
CASES = [("one_step10", 1., 10), ("one_step10_repeat", 1., 10),
         ("one_step1", 1., 1), ("one_step50", 1., 50),
         ("ten_step1", 10., 1), ("ten_step50", 10., 50),
         ("onepoint05_step10", 1.05, 10)]
EVENTS, SEED, THICKNESS, DENSITY = 2000, 94001, 500, 2.33


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for name, energy, step in CASES:
        path = OUT / name
        if path.exists():
            raise RuntimeError(f"Refusing to overwrite: {path}")
        path.mkdir()
        cfg = {"name": name, "materials_file": str(ROOT / "config/materials/materials.json"),
               "layers": [{"name": "silicon_control", "material": "Si", "thickness_nm": THICKNESS}],
               "particle": {"name": "proton", "energy_MeV": energy, "direction": [0, 0, 1]},
               "events": EVENTS, "track_sample_events": 1, "physics_list": "QGSP_BIC_AllHP",
               "production_cut_nm": 1, "max_step_nm": step, "depth_bins": 10,
               "diagnostic_niel": True, "recoil_recording": True,
               "metadata": {"study": "separate silicon numerical checks"}}
        config = path / "input.json"
        config.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
        env = os.environ.copy()
        data = ROOT / ".mamba/env/share/Geant4/data/G4TENDL1.4"
        env["G4PARTICLEHPDATA"], env["G4PROTONHPDATA"] = str(data), str(data / "Proton")
        cmd = [str(ROOT / ".tools/bin/micromamba"), "run", "-p", str(ROOT / ".mamba/env"),
               str(ROOT / "build/perovskite-sim"), "--config", str(config), "--output", str(path),
               "--threads", "1", "--seed", str(SEED)]
        print("Running", name, flush=True)
        with (path / "run.log").open("w", encoding="utf-8") as log:
            subprocess.run(cmd, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        with (path / "transport_nt_layer_summary.csv").open(encoding="utf-8") as f:
            data = list(csv.reader(line for line in f if not line.startswith("#")))
        if len(data) != 1:
            raise RuntimeError(f"Unexpected layer summary in {path}")
        values = data[0]
        factor = EVENTS * DENSITY * THICKNESS * 1e-7
        row = {"case": name, "energy_MeV": energy, "max_step_nm": step,
               "production_cut_nm": 1, "events": EVENTS, "seed": SEED,
               "primary_transport_nominal_MeV_cm2_g": float(values[8])/factor,
               "all_transport_nominal_MeV_cm2_g": float(values[4])/factor,
               "primary_diagnostic_nominal_MeV_cm2_g": float(values[7])/factor}
        print(json.dumps(row), flush=True)
        rows.append(row)
    with (HERE / "numerical_checks_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
