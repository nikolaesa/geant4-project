"""Run the separate analytic benchmark and report SR-NIEL discrepancies."""
import csv
import io
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
env = dict(os.environ)
env["G4LEDATA"] = str(ROOT / ".mamba/env/share/Geant4/data/EMLOW8.8")
env["G4ENSDFSTATEDATA"] = str(ROOT / ".mamba/env/share/Geant4/data/ENSDFSTATE3.0")
env["LD_LIBRARY_PATH"] = str(ROOT / ".mamba/env/lib") + ":" + env.get("LD_LIBRARY_PATH", "")
result = subprocess.run([str(HERE / "silicon_geant4")], env=env, check=True, capture_output=True, text=True)
lines = result.stdout.splitlines()
print(lines[0])
computed = {float(row["energy_MeV"]): row for row in csv.DictReader(io.StringIO("\n".join(lines[1:]))) if row["bins"] == "4096"}
with (HERE / "srniel_si_reference.csv").open(newline="") as source:
    reference = list(csv.DictReader(source))
assert len(computed) == len(reference)
rows = []
for ref in reference:
    energy = float(ref["energy_MeV"])
    sr = float(ref["niel_MeV_cm2_g"])
    value = float(computed[energy]["niel_MeV_cm2_g"])
    alternative = float(computed[energy]["alt_MeV_cm2_g"])
    assert abs(value - alternative) / value < 1e-6
    rows.append((energy, sr, value, 100*(value/sr-1)))
destination = HERE / "comparison.csv"
with destination.open("w", newline="") as output:
    writer = csv.writer(output)
    writer.writerow(["energy_MeV", "sr_niel_MeV_cm2_g", "geant4_analytic_MeV_cm2_g", "relative_difference_percent"])
    writer.writerows(rows)
print("energy_MeV   SR-NIEL        Geant4 analytic  difference")
for energy, sr, value, difference in rows:
    print(f"{energy:10g} {sr:14.8g} {value:16.8g} {difference:+10.3f}%")
print("Saved", destination)
