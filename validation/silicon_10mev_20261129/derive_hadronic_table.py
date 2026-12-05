"""Reproduce the auxiliary Si/proton hadronic table from saved SR-NIEL pages."""
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DESTINATION = ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json"


def read_source(name, expected_mode):
    path = HERE / name
    raw = path.read_bytes()
    html = raw.decode("utf-8")
    required = ["Ions&Protons: SR-NIEL – 7 ver. 11.1 - 12.May.2026",
                "Displacement Threshold Energies [eV]: 21.00", expected_mode,
                "<SUP>1</SUP>H in Si"]
    if any(x not in html for x in required):
        raise ValueError(f"Source metadata does not match expected configuration: {name}")
    matches = re.findall(r'<tr><td align="right">([^<]+)</td><td align="right">([^<]+)</td>', html)
    data = {float(e): float(value) for e, value in matches}
    if not data:
        raise ValueError(f"No numerical table in {name}")
    return data, hashlib.sha256(raw).hexdigest()


def main():
    if DESTINATION.exists():
        raise FileExistsError(f"Refusing to overwrite {DESTINATION}")
    coulomb, c_hash = read_source("srniel_coulomb_005_10.html", "IonModel Selected : Only Coulomb")
    total, t_hash = read_source("srniel_total_005_10.html", "IonModel Selected : Hadron+Coulomb")
    if set(coulomb) != set(total):
        raise ValueError("Source energy grids differ; do not silently interpolate the source")
    grid = []
    for energy in sorted(total):
        difference = total[energy] - coulomb[energy]
        if difference < -1e-12:
            raise ValueError(f"Negative difference at {energy} MeV")
        grid.append({"energy_MeV": energy, "srniel_total_MeV_cm2_g": total[energy],
                     "srniel_coulomb_MeV_cm2_g": coulomb[energy],
                     "hadronic_difference_MeV_cm2_g": round(difference, 12)})
    output = {"schema_version": 1, "material": "Si", "particle": "proton",
              "displacement_threshold_eV": 21,
              "calculation": "SR-NIEL total minus Coulomb; values derived from rounded output",
              "interpolation": "linear in energy and hadronic response; no extrapolation",
              "status": "reference-model expectation; not measured hadronic interactions or Geant4 hadronic scoring",
              "generator": "SR-NIEL-7 version 11.1, 12 May 2026; hadronic no scaling",
              "source_coulomb": "validation/silicon_10mev_20261129/srniel_coulomb_005_10.html",
              "source_total": "validation/silicon_10mev_20261129/srniel_total_005_10.html",
              "source_coulomb_sha256": c_hash, "source_total_sha256": t_hash,
              "source_url": "https://www.sr-niel.asi.it/index.php/sr-niel-web-calculators/niel-calculator-for-electrons-protons-and-ions/protons-ions-niel-calculator",
              "grid": grid}
    DESTINATION.write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"{len(grid)} rows: {DESTINATION}")


if __name__ == "__main__":
    main()
