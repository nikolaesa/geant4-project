"""Negative tests of native config gates; rejects before initializing Geant4."""
import copy
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def main():
    label = sys.argv[1] if len(sys.argv) > 1 else "native_gate_checks"
    if not label.replace("_", "").isalnum():
        raise ValueError("invalid gate-check label")
    directory = HERE / label
    directory.mkdir(exist_ok=False)
    base = json.loads((HERE / "hybrid_smoke.json").read_text())
    base["materials_file"] = str(ROOT / "config/materials/materials.json")
    base["silicon_hadronic_reference_path"] = str(ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json")
    bad_reference = json.loads(Path(base["silicon_hadronic_reference_path"]).read_text())
    bad_reference["grid"][-1]["hadronic_difference_MeV_cm2_g"] += 1.
    bad_path = directory / "bad_reference.json"
    bad_path.write_text(json.dumps(bad_reference), encoding="utf-8")
    cases = []
    for name, change, expected in [
        ("electron", lambda c: c["particle"].update(name="electron"), "requires protons"),
        ("energy_11MeV", lambda c: c["particle"].update(energy_MeV=11.), "requires protons"),
        ("perovskite", lambda c: c["layers"][0].update(material="MAPbI3"), "pure silicon"),
        ("scope", lambda c: c.update(study_scope="perovskite_material"), "study_scope=silicon_control"),
        ("corrupt_reference", lambda c: c.update(silicon_hadronic_reference_path=str(bad_path)), "reference grid"),
    ]:
        config = copy.deepcopy(base)
        change(config)
        path = directory / f"{name}.json"
        path.write_text(json.dumps(config, indent=2), encoding="utf-8")
        process = subprocess.run([str(HERE / "app_build/perovskite-sim"), "--config", str(path),
                                  "--output", str(directory / (name + "_run"))],
                                 cwd=ROOT, capture_output=True, text=True)
        output = process.stdout + process.stderr
        if process.returncode == 0 or expected not in output:
            raise AssertionError(f"Gate {name} did not reject correctly: {output}")
        cases.append({"case": name, "exit_code": process.returncode, "reason": expected})
    (directory / "results.json").write_text(json.dumps(cases, indent=2), encoding="utf-8")
    print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
