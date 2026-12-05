"""Persistent local library for user-defined materials and layer stacks.

The library is a convenience catalogue, never the provenance record of a
calculation: every use is copied into ``run.json.material_overrides``.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from .io import read_json, write_json


ROOT = Path(__file__).resolve().parents[2]
LIBRARY_PATH = ROOT / "results" / "pvspace-user-library.json"
ID_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]{1,63}$")
ELEMENT_RE = re.compile(r"^[A-Z][a-z]?$" )


def _empty() -> dict[str, Any]:
    return {"schema_version": 1, "materials": {}, "structures": {}}


def load_library() -> dict[str, Any]:
    if not LIBRARY_PATH.exists():
        return _empty()
    data = read_json(LIBRARY_PATH)
    return {"schema_version": 1, "materials": dict(data.get("materials", {})),
            "structures": dict(data.get("structures", {}))}


def _identifier(value: Any, label: str) -> str:
    value = str(value or "").strip()
    if not ID_RE.fullmatch(value):
        raise ValueError(f"{label}: используйте латинский ID из 2–64 букв, цифр или _; первый символ — буква.")
    return value


def validate_material(record: dict[str, Any]) -> dict[str, Any]:
    material_id = _identifier(record.get("id"), "ID материала")
    name_ru = str(record.get("name_ru", "")).strip()
    if not name_ru:
        raise ValueError("Укажите русское название материала.")
    try:
        density = float(record["density_g_cm3"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("Плотность должна быть положительным числом в г/см³.") from error
    if not 0 < density <= 30:
        raise ValueError("Плотность должна быть в диапазоне 0…30 г/см³.")
    atoms_raw = record.get("atoms")
    if not isinstance(atoms_raw, dict) or not atoms_raw:
        raise ValueError("Укажите стехиометрию как непустой словарь элементов.")
    atoms: dict[str, float] = {}
    for symbol, count in atoms_raw.items():
        if not ELEMENT_RE.fullmatch(str(symbol)):
            raise ValueError(f"Недопустимое обозначение элемента: {symbol}.")
        try:
            numeric = float(count)
        except (TypeError, ValueError) as error:
            raise ValueError(f"Количество атомов {symbol} должно быть числом.") from error
        if not 0 < numeric <= 1000:
            raise ValueError(f"Количество атомов {symbol} должно быть в диапазоне 0…1000.")
        atoms[str(symbol)] = numeric
    provenance = str(record.get("provenance", "user_supplied"))
    if provenance not in {"published", "user_supplied", "assumed"}:
        raise ValueError("Происхождение должно быть published, user_supplied или assumed.")
    source = str(record.get("source", "")).strip()
    if not source:
        raise ValueError("Укажите источник или объяснение пользовательского значения.")
    density_range = record.get("density_range_g_cm3")
    if density_range is not None:
        if not isinstance(density_range, list) or len(density_range) != 2:
            raise ValueError("Диапазон плотности должен содержать две границы.")
        density_range = [float(value) for value in density_range]
        if density_range[0] <= 0 or density_range[0] > density_range[1]:
            raise ValueError("Некорректный диапазон плотности.")
    return {"id": material_id, "name_ru": name_ru, "density_g_cm3": density, "atoms": atoms,
            "phase": str(record.get("phase", "не указана")).strip() or "не указана",
            "source": source, "provenance": provenance,
            **({"density_range_g_cm3": density_range} if density_range else {}),
            **({"thresholds_eV": record["thresholds_eV"]} if isinstance(record.get("thresholds_eV"), dict) else {})}


def save_material(record: dict[str, Any]) -> dict[str, Any]:
    clean = validate_material(record)
    library = load_library()
    library["materials"][clean["id"]] = clean
    write_json(LIBRARY_PATH, library)
    return clean


def validate_structure(record: dict[str, Any], materials: dict[str, Any]) -> dict[str, Any]:
    structure_id = _identifier(record.get("id"), "ID структуры")
    name_ru = str(record.get("name_ru", "")).strip()
    if not name_ru:
        raise ValueError("Укажите русское название структуры.")
    layers = record.get("layers")
    if not isinstance(layers, list) or not layers:
        raise ValueError("Структура должна содержать хотя бы один слой.")
    seen: set[str] = set()
    clean_layers: list[dict[str, Any]] = []
    for position, layer in enumerate(layers, 1):
        name = _identifier(layer.get("name"), f"Имя слоя {position}")
        if name in seen:
            raise ValueError(f"Имя слоя повторяется: {name}.")
        seen.add(name)
        material = str(layer.get("material", ""))
        if material not in materials:
            raise ValueError(f"Слой {name}: неизвестный материал {material}.")
        try:
            thickness = float(layer["thickness_nm"])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"Слой {name}: толщина должна быть числом в нм.") from error
        if not 0 < thickness <= 10_000_000:
            raise ValueError(f"Слой {name}: толщина вне допустимого диапазона.")
        clean_layers.append({"name": name, "material": material, "thickness_nm": thickness,
                             "role": str(layer.get("role", "слой")).strip() or "слой"})
    absorber = str(record.get("absorber_layer", clean_layers[-1]["name"]))
    if absorber not in seen:
        raise ValueError("Поглощающий слой должен быть одним из слоёв структуры.")
    return {"id": structure_id, "name_ru": name_ru, "layers": clean_layers,
            "absorber_layer": absorber, "front_side": "first_layer", "source": str(record.get("source", "user supplied"))}


def save_structure(record: dict[str, Any], materials: dict[str, Any]) -> dict[str, Any]:
    clean = validate_structure(record, materials)
    library = load_library()
    library["structures"][clean["id"]] = clean
    write_json(LIBRARY_PATH, library)
    return clean
