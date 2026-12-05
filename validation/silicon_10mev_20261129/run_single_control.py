"""Run one isolated analog single-scattering test and retain its Geant4 log."""
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def main():
    if len(sys.argv) != 6:
        raise SystemExit("usage: energy_MeV thickness_nm events seed NEW_LABEL")
    energy, thickness, events, seed, label = sys.argv[1:]
    if not label.replace("_", "").isalnum():
        raise ValueError("label must be alphanumeric/underscore")
    directory = HERE / "single_scattering_runs" / label
    directory.mkdir(parents=True, exist_ok=False)
    data = ROOT / ".mamba/env/share/Geant4/data/G4TENDL1.4"
    env = os.environ.copy()
    env["G4PARTICLEHPDATA"], env["G4PROTONHPDATA"] = str(data), str(data / "Proton")
    cmd = [str(ROOT / ".tools/bin/micromamba"), "run", "-p", str(ROOT / ".mamba/env"),
           str(HERE / "build/si_single_scattering"), energy, thickness, events, seed,
           str(directory / "result.json")]
    print("Running", label, flush=True)
    with (directory / "geant4.log").open("w", encoding="utf-8") as log:
        subprocess.run(cmd, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    print((directory / "result.json").read_text(), flush=True)


if __name__ == "__main__":
    main()
