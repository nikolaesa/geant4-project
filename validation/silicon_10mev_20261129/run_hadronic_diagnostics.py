"""Record actual Geant4 nuclear recoil processes separately from SR-NIEL."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "python"))
from pvspace.silicon_niel import generate  # noqa: E402


def main():
    directory = HERE / "hadronic_process_control"
    directory.mkdir(exist_ok=False)
    config = {
        "name": "si_10MeV_50um_process_diagnostic", "materials_file": str(ROOT / "config/materials/materials.json"),
        "layers": [{"name": "silicon_control", "material": "Si", "thickness_nm": 50000}],
        "particle": {"name": "proton", "energy_MeV": 10, "direction": [0, 0, 1]},
        "events": 100000, "track_sample_events": 1, "physics_list": "QGSP_BIC_AllHP",
        "production_cut_nm": 1, "max_step_nm": 500, "depth_bins": 20,
        "diagnostic_niel": False, "recoil_recording": True, "study_scope": "silicon_control",
        "silicon_niel_mode": "si_proton_hybrid_v1",
        "silicon_hadronic_reference_path": str(ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json"),
        "metadata": {"study": "Geant4 recoil creation diagnostic; not a full hadronic NIEL calculation"}}
    path = directory / "input.json"
    path.write_text(json.dumps(config, indent=2), encoding="utf-8")
    data = ROOT / ".mamba/env/share/Geant4/data/G4TENDL1.4"
    env = os.environ.copy()
    env["G4PARTICLEHPDATA"], env["G4PROTONHPDATA"] = str(data), str(data / "Proton")
    command = [str(ROOT / ".tools/bin/micromamba"), "run", "-p", str(ROOT / ".mamba/env"),
               str(ROOT / "build/perovskite-sim"), "--config", str(path), "--output", str(directory),
               "--threads", "2", "--seed", "65031"]
    print("Running 100000 proton, 10 MeV, 50 µm Si hadronic-process diagnostic", flush=True)
    with (directory / "run.log").open("w", encoding="utf-8") as log:
        subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    model = generate(directory, 1e12)
    stats = {}
    for source in sorted(directory.glob("transport_nt_recoils*.csv")):
        with source.open(encoding="utf-8") as f:
            for row in csv.reader(line for line in f if not line.startswith("#")):
                if not row:
                    continue
                event, parent, z, a, kinetic, process = int(row[0]), int(row[1]), int(row[5]), int(row[6]), float(row[7]), row[10]
                key = f"{process} (parent={'primary' if parent == 1 else 'secondary'})"
                item = stats.setdefault(key, {"recoil_count": 0, "kinetic_energy_MeV_sum": 0.,
                                               "elements_Z": {}, "events": set()})
                item["recoil_count"] += 1
                item["kinetic_energy_MeV_sum"] += kinetic
                item["elements_Z"][str(z)] = item["elements_Z"].get(str(z), 0) + 1
                item["events"].add(event)
    for item in stats.values():
        item["events_with_recoils"] = len(item.pop("events"))
    output = {"events": 100000, "energy_MeV": 10, "thickness_nm": 50000,
              "recorded_nuclear_recoils_by_process": stats, "silicon_reference_model": model,
              "warning_ru": "Энергия зарегистрированных ядер отдачи до распределения между ионизацией и повреждениями. Это не полный адронный NIEL, не внесено в табличный адронный отклик и не складывается с ним. Доля незарегистрированных отдач и перенос вторичных частиц требуют отдельного анализа."}
    (directory / "process_summary.json").write_text(json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(output, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
