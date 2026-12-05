"""Снимки внешних эталонных данных и их происхождение.

Сетевой доступ нужен только для ``references fetch``. Все остальные команды
работают по сохранённым CSV/JSON, что делает расчёт воспроизводимым офлайн.
"""

from __future__ import annotations

import csv
import hashlib
import html
import json
import re
from datetime import date
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen


NIST_MATERIALS = {"Si": "014", "SiO2_NIST": "245", "Au": "079"}
PROTON_ENERGIES = [0.05, 0.06, 0.1, 0.15, 0.3, 1.0, 10.0, 20.0, 68.0, 100.0]
ELECTRON_ENERGIES = [0.04, 0.1, 0.3, 0.5, 1.0, 3.0, 5.0, 10.0]

LITERATURE = [
    {"id": "kirmani_2024", "doi": "10.1038/s41467-024-44876-1", "url": "https://www.nature.com/articles/s41467-024-44876-1", "use": "SRIM/NIEL, 60 кэВ и 1 МэВ, triple-cation"},
    {"id": "adhikari_2025", "doi": "10.1002/solr.202500699", "url": "https://doi.org/10.1002/solr.202500699", "use": "Sb₂S₃ и Sb₂(S,Se)₃, 100/300 кэВ"},
    {"id": "lang_2020", "doi": "10.1016/j.joule.2020.03.006", "url": "https://www.repository.cam.ac.uk/items/3494a081-09c8-4bab-b1ca-9b8dc96151b2", "use": "perovskite/Si-SHJ, 68 МэВ"},
    {"id": "miyazawa_2018", "doi": "10.1016/j.isci.2018.03.020", "url": "https://doi.org/10.1016/j.isci.2018.03.020", "use": "MAPbI₃/P3HT, электроны 1 МэВ"},
    {"id": "huang_2017", "doi": "10.1109/PVSC.2017.8366410", "url": "https://authors.library.caltech.edu/records/vcanw-22p25", "use": "электроны 1 МэВ, 10¹²–10¹⁶ см⁻²"},
]


def _request(url: str, fields: dict[str, str]) -> str:
    request = Request(url, data=urlencode(fields).encode("ascii"), headers={"User-Agent": "pvspace-validation/1.0"})
    with urlopen(request, timeout=45) as response:  # nosec B310: fixed NIST endpoint
        return response.read().decode("utf-8", errors="replace")


def _rows(page: str) -> list[list[float]]:
    rows: list[list[float]] = []
    for body in re.findall(r"<tr[^>]*>\s*(.*?)\s*</tr>", page, flags=re.S | re.I):
        cells = re.findall(r"<td[^>]*>\s*([^<]+?)\s*</td>", body, flags=re.S | re.I)
        if not cells:
            continue
        try:
            rows.append([float(html.unescape(cell).strip().replace("E", "e")) for cell in cells])
        except ValueError:
            continue
    return rows


def _write_csv(path: Path, header: list[str], values: list[list[float]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        # Fixed LF keeps source-derived CSV checksums stable across Linux/macOS
        # and avoids a meaningless full-file diff caused by csv's CRLF default.
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(values)


def fetch_nist(root: Path) -> list[Path]:
    raw = root / "raw"
    parsed = root / "nist"
    raw.mkdir(parents=True, exist_ok=True)
    parsed.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []
    for material, matno in NIST_MATERIALS.items():
        proton_page = _request("https://physics.nist.gov/cgi-bin/Star/ap_table.pl", {
            "prog": "PSTAR", "matno": matno, "GraphType": "StopPwr", "Graph1": "on", "Graph2": "on", "Graph3": "on",
            "Energies": "\n".join(map(str, PROTON_ENERGIES)),
        })
        proton_raw = raw / f"nist_pstar_{material}.html"
        proton_raw.write_text(proton_page, encoding="utf-8")
        proton_csv = parsed / f"nist_pstar_{material}.csv"
        _write_csv(proton_csv, ["energy_MeV", "electronic_MeV_cm2_g", "nuclear_MeV_cm2_g", "total_MeV_cm2_g", "csda_g_cm2", "projected_g_cm2", "detour_factor"], _rows(proton_page))
        created += [proton_raw, proton_csv]

        # ESTAR returns CSDA ranges in its default table; the requested grid is
        # obtained by log-log interpolation later in the validation code.
        electron_page = _request("https://physics.nist.gov/cgi-bin/Star/e_table.pl", {
            "matno": matno, "GraphType": "StopPwr", "Graph1": "on", "Graph2": "on", "Graph3": "on", "ShowDefault": "on",
        })
        electron_raw = raw / f"nist_estar_{material}.html"
        electron_raw.write_text(electron_page, encoding="utf-8")
        electron_csv = parsed / f"nist_estar_{material}.csv"
        _write_csv(electron_csv, ["energy_MeV", "collision_MeV_cm2_g", "radiative_MeV_cm2_g", "total_MeV_cm2_g", "csda_g_cm2", "radiation_yield", "density_effect"], _rows(electron_page))
        created += [electron_raw, electron_csv]
    return created


def write_provenance(root: Path, files: list[Path]) -> Path:
    records = []
    for path in files:
        if path.is_file():
            records.append({"path": str(path.relative_to(root.parent)), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    provenance = {
        "created": date.today().isoformat(),
        "nist": {"url": "https://physics.nist.gov/PhysRefData/Star/Text/PSTAR.html", "materials": NIST_MATERIALS, "proton_energies_MeV": PROTON_ENERGIES, "electron_energies_MeV": ELECTRON_ENERGIES},
        "literature": LITERATURE,
        "files": records,
        "rule": "Численные значения из статей добавляются только с номером таблицы/рисунка и методом оцифровки.",
    }
    out = root / "provenance.json"
    out.write_text(json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return out


def check_references(root: Path) -> list[str]:
    errors: list[str] = []
    provenance = root / "provenance.json"
    if not provenance.exists():
        return ["нет data/reference/provenance.json; запустите pvspace references fetch"]
    payload = json.loads(provenance.read_text(encoding="utf-8"))
    for item in payload.get("files", []):
        path = root.parent / item["path"]
        if not path.exists():
            errors.append(f"отсутствует снимок: {item['path']}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != item["sha256"]:
            errors.append(f"checksum не совпадает: {item['path']}")
    return errors
