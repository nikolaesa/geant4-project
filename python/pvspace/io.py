from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def read_json(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path: str | Path, value: Any) -> None:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def validate_spectrum_rows(rows: list[dict[str, Any]]) -> None:
    required = {"particle", "energy_MeV", "flux_omni_cm-2_s-1_MeV-1", "percentile"}
    if not rows:
        raise ValueError("spectrum is empty")
    if not required.issubset(rows[0]):
        raise ValueError(f"spectrum columns must contain {sorted(required)}")
    for particle in sorted({str(row["particle"]) for row in rows}):
        energies = [float(row["energy_MeV"]) for row in rows if str(row["particle"]) == particle]
        if any(energy <= 0 for energy in energies):
            raise ValueError("spectrum energies must be positive")
        if energies != sorted(energies):
            raise ValueError(f"energy bins for {particle} are not ascending")
    if any(float(row["flux_omni_cm-2_s-1_MeV-1"]) < 0 for row in rows):
        raise ValueError("spectrum flux cannot be negative")
