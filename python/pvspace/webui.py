"""Локальный веб-интерфейс для запуска отдельных Geant4 расчётов.

Сервер намеренно привязан к 127.0.0.1: это инструмент для рабочего
компьютера, а не открытый удалённый сервис выполнения команд.
"""

from __future__ import annotations

import argparse
import base64
import html
import json
import re
import subprocess
import threading
import time
import uuid
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import unquote

import pandas as pd

from .cli import ROOT, _enrich_manifest, _geant4_environment, _read_steps, cmd_damage, cmd_fluence, cmd_report, summarise_result
from .io import read_json, write_json
from .library import load_library, save_material, save_structure, validate_structure
from .history import export_run, import_archive, list_runs, record as record_history, reindex_existing_runs
from .comparison import compare as compare_runs, rank_against_history
from .campaign_dashboard import campaign_file, campaign_results
from .silicon_niel import MODE as SILICON_NIEL_MODE, generate as generate_silicon_niel


PARTICLES = {
    "proton": {"label": "Протон", "min_energy": 0.05, "max_energy": 2000.0, "default_energy": 1.0},
    "electron": {"label": "Электрон", "min_energy": 0.04, "max_energy": 10.0, "default_energy": 1.0},
}

ION_LIMITS = {"label": "Пользовательский ион (экспериментальный режим)", "min_energy": 0.001,
              "max_energy": 100000.0, "default_energy": 1.0}

# A deliberately small, documented set for uncertainty studies. The choices
# are Geant4 reference lists; their spread is model uncertainty, not a search
# for a preferred numerical result.
PHYSICS_LISTS = {
    "QGSP_BIC_AllHP": {"label_ru": "QGSP_BIC_AllHP — основной", "role_ru": "основной результат",
                         "description_ru": "BIC/HP reference list; в этой версии Geant4 использует EM option 4."},
    "QGSP_BIC_AllHP_EM0": {"label_ru": "QGSP_BIC_AllHP_EM0 — контроль EM", "role_ru": "контроль EM-неопределённости",
                             "description_ru": "Та же BIC/HP основа, но стандартная EM option 0 вместо EM option 4."},
    "Shielding_EMZ": {"label_ru": "Shielding_EMZ — контроль экранирования", "role_ru": "контроль модели",
                        "description_ru": "Reference list Shielding с точной EM option 4; независимый контроль транспорта."},
    "FTFP_BERT_EMZ": {"label_ru": "FTFP_BERT_EMZ — контроль адронной модели", "role_ru": "контроль модели",
                        "description_ru": "FTFP/Bertini с EM option 4; проверяет альтернативную адронную каскадную модель."},
}


def _all_materials() -> dict[str, Any]:
    """Built-ins plus local user records in the same shape as materials.json."""
    base = dict(read_json(ROOT / "config/materials/materials.json")["materials"])
    for material_id, item in load_library()["materials"].items():
        base[material_id] = {"density_g_cm3": item["density_g_cm3"], "atoms": item["atoms"],
                             "source": item["source"], "provenance": item["provenance"],
                             "phase": item.get("phase", "не указана")}
    return base

# The native scorer used six columns before the event-level statistics update.
# Keep the reader backwards compatible so archived visualisations remain
# readable, while exposing the four additional transport observables in new
# runs.
OUTCOME_COLUMNS = [
    "event", "outcome", "final_energy_MeV", "x_nm", "y_nm", "depth_nm",
    "primary_path_nm", "primary_kinetic_loss_MeV", "primary_max_depth_nm",
    "terminal_layer", "escaped_kinetic_energy_MeV",
]

STRUCTURES = {
    "screen_mapbi3": {"label": "MAPbI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "MAPbI3", "thickness_nm": 500},
    "screen_fapbi3": {"label": "FAPbI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "FAPbI3", "thickness_nm": 500},
    "screen_triple": {"label": "Triple-cation — однородный поглотитель 500 нм", "kind": "screen", "material": "TRIPLE_CATION", "thickness_nm": 500},
    "screen_cspbi3": {"label": "CsPbI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "CsPbI3", "thickness_nm": 500},
    "screen_fasni3": {"label": "FASnI₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "FASnI3", "thickness_nm": 500},
    "screen_mapbbr3": {"label": "MAPbBr₃ — однородный поглотитель 500 нм", "kind": "screen", "material": "MAPbBr3", "thickness_nm": 500},
    "kirmani": {"label": "Полный triple-cation стек Kirmani", "kind": "device", "device": "triple_cation_kirmani"},
    "tandem": {"label": "Perovskite/Si-SHJ tandem Lang (отдельно от сравнения материалов)", "kind": "device", "device": "perovskite_si_shj", "embedded_cover": True},
    "screen_si_control": {"label": "Si — контрольная пластина 500 нм (не перовскит)", "kind": "screen", "material": "Si", "thickness_nm": 500},
    "screen_si_thin_control": {"label": "Si — тонкая контрольная пластина 50 нм (не перовскит)", "kind": "screen", "material": "Si", "thickness_nm": 50},
}

STRUCTURE_TEXT = {
    "screen_si_control": "Контрольный образец из чистого кремния для проверки модели; он не участвует в рейтинге перовскитов.",
    "screen_si_thin_control": "Тонкий контрольный образец Si: удобен для проверки низких энергий, когда протон сильно теряет энергию в 500-нм пластине. Не включается в рейтинг перовскитов.",
    "screen_mapbi3": "MAPbI₃ — гибридный галогенидный перовскит типа ABX₃: A = CH₃NH₃⁺ (MA), B = Pb²⁺, X = I⁻. Здесь моделируется только его 500-нм поглощающий слой.",
    "screen_fapbi3": "FAPbI₃ — гибридный галогенидный перовскит типа ABX₃: A = HC(NH₂)₂⁺ (FA), B = Pb²⁺, X = I⁻. Моделируется однородный 500-нм поглощающий слой; плотность имеет явно указанную чувствительность.",
    "screen_triple": "Triple-cation ABX₃: Cs₀․₀₅(MA₀․₁₇FA₀․₈₃)₀․₉₅Pb(I₀․₈₃Br₀․₁₇)₃. В A-позиции — Cs/MA/FA, в B — Pb, в X — I/Br; это основной перовскитный benchmark Kirmani.",
    "screen_cspbi3": "CsPbI₃ — полностью неорганический ABX₃-перовскит: Cs⁺ / Pb²⁺ / I⁻. Моделируется 500-нм поглощающий слой.",
    "screen_fasni3": "FASnI₃ — бессвинцовый оловянный перовскит FA / Sn / I. Плотность взята для объёмного кристалла и принята как приближение для плёнки; пороги DPA для этого материала не заданы.",
    "screen_mapbbr3": "MAPbBr₃ — бромидный перовскит MA / Pb / Br. Плотность измерена для объёмного кристалла и принята как приближение для плёнки; пороги DPA для этого материала не заданы.",
    "kirmani": "Полный NIP triple-cation элемент: Au / Spiro-OMeTAD / perovskite / SnO₂ / ITO / glass. Частица входит со стороны Au, как в benchmark Kirmani.",
    "tandem": "Монолитный tandem perovskite/Si-SHJ: верхняя перовскитная субячейка и нижняя кремниевая SHJ-субячейка соединены в одном стеке. Несколько тонких слоёв помечены как assumed и требуют sensitivity study.",
}


def _roadmap_html(markdown_text: str) -> str:
    """Render the trusted local Russian roadmap without a web dependency."""
    def inline(value: str) -> str:
        value = html.escape(value)
        value = re.sub(r"`([^`]+)`", r"<code>\1</code>", value)
        value = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", value)
        value = re.sub(r"\[([^]]+)\]\((https?://[^)]+)\)", r'<a href="\2">\1</a>', value)
        return value

    lines = markdown_text.splitlines()
    body: list[str] = []
    paragraph: list[str] = []
    list_kind: str | None = None
    in_code = False
    code: list[str] = []

    def flush_paragraph() -> None:
        if paragraph:
            body.append("<p>" + inline(" ".join(paragraph)) + "</p>")
            paragraph.clear()

    def close_list() -> None:
        nonlocal list_kind
        if list_kind:
            body.append(f"</{list_kind}>")
            list_kind = None

    index = 0
    while index < len(lines):
        line = lines[index]
        if line.startswith("```"):
            flush_paragraph(); close_list()
            if in_code:
                body.append("<pre><code>" + html.escape("\n".join(code)) + "</code></pre>")
                code.clear(); in_code = False
            else:
                in_code = True
            index += 1; continue
        if in_code:
            code.append(line); index += 1; continue
        heading = re.match(r"^(#{1,6})\s+(.+)$", line)
        if heading:
            flush_paragraph(); close_list()
            level = len(heading.group(1))
            body.append(f"<h{level}>{inline(heading.group(2))}</h{level}>")
            index += 1; continue
        if line.startswith("|") and index + 1 < len(lines) and re.match(r"^\|?\s*:?-+", lines[index + 1]):
            flush_paragraph(); close_list()
            headers = [cell.strip() for cell in line.strip("|").split("|")]
            index += 2
            rows = []
            while index < len(lines) and lines[index].startswith("|"):
                rows.append([cell.strip() for cell in lines[index].strip("|").split("|")])
                index += 1
            body.append("<table><thead><tr>" + "".join(f"<th>{inline(cell)}</th>" for cell in headers) + "</tr></thead><tbody>")
            for row in rows:
                body.append("<tr>" + "".join(f"<td>{inline(cell)}</td>" for cell in row) + "</tr>")
            body.append("</tbody></table>")
            continue
        bullet = re.match(r"^[-*]\s+(.+)$", line)
        numbered = re.match(r"^\d+\.\s+(.+)$", line)
        if bullet or numbered:
            flush_paragraph()
            wanted = "ul" if bullet else "ol"
            if list_kind != wanted:
                close_list(); body.append(f"<{wanted}>"); list_kind = wanted
            body.append(f"<li>{inline((bullet or numbered).group(1))}</li>")
            index += 1; continue
        if not line.strip():
            flush_paragraph(); close_list(); index += 1; continue
        paragraph.append(line.strip())
        index += 1
    flush_paragraph(); close_list()
    if in_code:
        body.append("<pre><code>" + html.escape("\n".join(code)) + "</code></pre>")
    return """<!doctype html><html lang='ru'><meta charset='utf-8'><title>План валидации модели</title>
<style>body{font:17px/1.58 system-ui;max-width:1150px;margin:34px auto;padding:0 24px;color:#17212b}h1{font-size:2.15em}h2{margin-top:1.7em;border-bottom:2px solid #d6e0e8;padding-bottom:.25em}h3{margin-top:1.4em}table{border-collapse:collapse;width:100%;font-size:14px}td,th{border:1px solid #bcc8d3;padding:8px;vertical-align:top}th{background:#e8f0f7}pre{background:#0b1725;color:#dce9f5;padding:15px;overflow:auto;border-radius:7px}code{background:#edf1f4;padding:2px 5px;border-radius:3px}pre code{background:none;padding:0}li{margin:.35em 0}a{color:#075fbd}</style>""" + "".join(body) + "</html>"


def _archive_report_bytes(path: Path) -> bytes:
    """Keep historical outputs intact while marking obsolete DPA processing."""
    notice = ('<div style="background:#fff2cd;border-left:5px solid #c88600;'
              'padding:16px;margin:16px 0;font:16px/1.5 system-ui">'
              '<b>Архивный отчёт.</b> Это предыдущие расчёты со своими условиями, '
              'а не итог последней серии шести материалов. Старые значения DPA могли быть получены '
              'по прежним формулам и нормировке и автоматически не пересчитаны. '
              '<a href="/latest-results">Открыть последние результаты</a>.</div>')
    content = path.read_text(encoding="utf-8")
    return content.replace("<body>", "<body>" + notice, 1).encode("utf-8")


def options() -> dict[str, Any]:
    structure_options = []
    for key, value in STRUCTURES.items():
        # The same builder used for a calculation supplies the browser preview;
        # thus the displayed layers cannot drift away from run.json.
        _, request = build_run_config({"particle": "proton", "structure": key, "energy_MeV": 1.0,
                                       "fluence_cm2": 1e12, "coverglass_um": 0, "events": 100000,
                                       "threads": 1, "max_step_nm": 1000 if key == "tandem" else 10})
        structure_options.append({"id": key, "label": value["label"], "embedded_cover": value.get("embedded_cover", False),
                                  "description_ru": STRUCTURE_TEXT[key], "layers": request["layers"]})
    user_library = load_library()
    return {
        "particles": [{"id": key, **value} for key, value in PARTICLES.items()],
        "physics_lists": [{"id": key, **value} for key, value in PHYSICS_LISTS.items()],
        "structures": structure_options,
        "user_materials": list(user_library["materials"].values()),
        "user_structures": list(user_library["structures"].values()),
        "fluence_cm2": [1e10, 1e11, 1e12, 1e13, 1e14],
        # Browser-originated calculations are intentionally full statistical
        # runs.  Small visual-only "pilot" calculations caused their output to
        # be confused with evidence, so the public interface does not expose
        # them.
        "limits": {"events": {"full_run": 100000, "min": 100000, "max": 100000}, "threads": {"min": 1, "max": 6}, "coverglass_um": [0, 75, 150, 300]},
    }


def _layer_metadata(layers: list[dict[str, Any]], materials: dict[str, Any]) -> list[dict[str, Any]]:
    result = []
    for layer in layers:
        material = materials[layer["material"]]
        result.append({
            "name": layer["name"], "material": layer["material"], "thickness_nm": float(layer["thickness_nm"]),
            "density_g_cm3": float(material["density_g_cm3"]), "atoms": material["atoms"], "source": material["source"],
        })
    return result


def _records(frame: pd.DataFrame) -> list[dict[str, Any]]:
    """JSON does not permit NaN; electron DDD is deliberately represented as null."""
    clean = frame.astype(object).where(pd.notna(frame), None)
    return clean.to_dict(orient="records")


def _number(payload: dict[str, Any], key: str, low: float, high: float) -> float:
    try:
        value = float(payload[key])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"Поле «{key}» должно быть числом.") from error
    if not low <= value <= high:
        raise ValueError(f"Поле «{key}» должно быть в диапазоне {low:g}…{high:g}.")
    return value


def build_run_config(payload: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Проверяет выбор из UI и создаёт строго параметрический run.json."""
    particle = str(payload.get("particle", ""))
    structure_id = str(payload.get("structure", ""))
    if particle not in {*PARTICLES, "ion"}:
        raise ValueError("Выберите протон, электрон или пользовательский ион.")
    custom_structure = payload.get("custom_structure")
    if structure_id not in STRUCTURES and not isinstance(custom_structure, dict):
        raise ValueError("Выберите структуру солнечного элемента или передайте структуру из конструктора.")
    particle_spec = PARTICLES.get(particle, ION_LIMITS)
    energy = _number(payload, "energy_MeV", particle_spec["min_energy"], particle_spec["max_energy"])
    events = int(_number(payload, "events", 100000, 100000))
    threads = int(_number(payload, "threads", 1, 6))
    fluence = _number(payload, "fluence_cm2", 1e8, 1e16)
    coverglass = _number(payload, "coverglass_um", 0, 300)
    max_step = _number(payload, "max_step_nm", 0.5, 100000)
    physics_list = str(payload.get("physics_list", "QGSP_BIC_AllHP"))
    if physics_list not in PHYSICS_LISTS:
        raise ValueError("Недопустимый physics list. Выберите вариант из интерфейса.")
    # The browser is an evidence-producing interface, not a quick-preview
    # mode.  Adaptive stepping remains a developer diagnostic only and cannot
    # be enabled from a user request.
    adaptive_step = False
    if particle == "ion":
        ion = payload.get("ion", payload.get("particle_spec", {}))
        z = int(_number(ion, "Z", 1, 92)); a = int(_number(ion, "A", z, 300)); charge = int(_number(ion, "charge_e", 0, z))
        excitation = _number(ion, "excitation_MeV", 0, 1000)
        if a < z:
            raise ValueError("Для пользовательского иона требуется A ≥ Z.")
    else:
        z = a = charge = 0; excitation = 0.0
    materials = _all_materials()
    devices = read_json(ROOT / "config/devices/devices.json")["devices"]

    if isinstance(custom_structure, dict):
        user_materials = {item["id"]: item for item in load_library()["materials"].values()}
        structure = validate_structure(custom_structure, {**materials, **user_materials})
        structure_id = "custom_" + structure["id"]
        layers = [dict(layer) for layer in structure["layers"]]
        structure_label = structure["name_ru"]
        structure_description = "Пользовательская многослойная структура. Вход частицы — через первый слой; значения материалов сохранены снимком в run.json."
        scope = "perovskite_device"
    else:
        structure = STRUCTURES[structure_id]
        structure_label = structure["label"]
        structure_description = STRUCTURE_TEXT[structure_id]
        scope = ("silicon_control" if structure_id in {"screen_si_control", "screen_si_thin_control"} else
                 "perovskite_si_tandem" if structure_id == "tandem" else
                 "perovskite_device" if structure_id == "kirmani" else "perovskite_material")
        layers = []

    if structure.get("embedded_cover") and coverglass > 0:
        raise ValueError("В выбранной структуре уже задан входной стеклянный слой; выберите 0 мкм дополнительного coverglass.")
    if not custom_structure and structure["kind"] == "screen":
        layers = [{"name": "absorber", "material": structure["material"], "thickness_nm": structure["thickness_nm"]}]
    elif not custom_structure:
        device_id = "antimony_superstrate" if structure["kind"] == "antimony" else structure["device"]
        layers = [dict(layer) for layer in devices[device_id]["layers"]]
        if structure["kind"] == "antimony":
            for layer in layers:
                if layer["name"] == "absorber":
                    layer["material"] = structure["material"]
                    layer["thickness_nm"] = structure["thickness_nm"]
    if coverglass > 0:
        layers.insert(0, {"name": "coverglass", "material": "SiO2_NIST", "thickness_nm": coverglass * 1000.0})
    for layer in layers:
        if layer["material"] not in materials:
            raise ValueError(f"Неизвестный материал слоя: {layer['material']}")

    silicon_mode = str(payload.get("silicon_niel_mode", "disabled"))
    if silicon_mode not in {"disabled", SILICON_NIEL_MODE}:
        raise ValueError("Неизвестный режим оценки NIEL для кремния.")
    if silicon_mode == SILICON_NIEL_MODE:
        if particle != "proton" or not 0.05 <= energy <= 10:
            raise ValueError("Контроль NIEL: нужны протоны с энергией 0,05–10 МэВ.")
        if any(set(materials[layer["material"]]["atoms"]) != {"Si"} for layer in layers):
            raise ValueError("Контроль NIEL пока поддерживает только слои чистого кремния без coverglass.")
        scope = "silicon_control"

    material_overrides = {material_id: value for material_id, value in materials.items()
                          if material_id in {str(layer["material"]) for layer in layers} and material_id in load_library()["materials"]}
    safe_name = f"ui_{structure_id}_{particle}_{energy:g}MeV"
    config = {
        "name": safe_name,
        "materials_file": str((ROOT / "config/materials/materials.json").resolve()),
        "layers": [{"name": layer["name"], "material": layer["material"], "thickness_nm": layer["thickness_nm"]} for layer in layers],
        "particle": {"name": particle, "energy_MeV": energy, "direction": [0, 0, 1],
                     **({"Z": z, "A": a, "charge_e": charge, "excitation_MeV": excitation} if particle == "ion" else {})},
        "events": events,
        # Totals and depth profiles are collected by exact C++ run scorers.
        # Only the first event's step rows are retained for the 3D display.
        "track_sample_events": 1,
        "adaptive_step_by_depth_bin": adaptive_step,
        "physics_list": physics_list,
        "production_cut_nm": min(1.0, max_step),
        "max_step_nm": max_step,
        "depth_bins": 100,
        "displacement_mode": True,
        "recoil_recording": True,
        "study_scope": scope,
        "environment_mode": "van_allen_energy_grid",
        "angular_distribution": str(payload.get("angular_distribution", "normal")),
        "damage_model": "nrt_displacement_estimate",
        "silicon_niel_mode": silicon_mode,
        **({"silicon_hadronic_reference_path": str((ROOT / "data/reference/srniel_si_proton_hadronic_20260512.json").resolve())}
           if silicon_mode == SILICON_NIEL_MODE else {}),
        "metadata": {"interface": "pvspace local UI", "structure_id": structure_id, "fluence_cm-2": fluence,
                     "particle_status_ru": "экспериментальный режим: тяжёлый ион требует отдельной валидации" if particle == "ion" else "основной режим",
                     "warning_ru": "Параметрическая энергия пояса Ван Аллена; не конкретная орбита или срок миссии."},
        **({"material_overrides": material_overrides} if material_overrides else {}),
    }
    return config, {
        "threads": threads, "fluence_cm2": fluence, "structure": structure_label,
        "particle": particle, "energy_MeV": energy, "events": events,
        "coverglass_um": coverglass, "physics_list": physics_list,
        "silicon_niel_mode": silicon_mode,
        "structure_description": structure_description, "layers": _layer_metadata(layers, materials),
        "statistics_mode": "полная статистика (100 000 событий)",
        "particle_status_ru": "экспериментальный: ион не входит в основной рейтинг" if particle == "ion" else "основной режим",
    }


def _read_visual_event_steps(result_dir: Path) -> pd.DataFrame:
    """Stream only the chosen visual event instead of loading a huge CSV.

    New UI runs save raw steps for event 0 only. Older runs may contain every
    event and reach many gigabytes; ordered Geant4 CSV chunks let us stop as soon
    as the chosen event has passed in each worker file.
    """
    columns = [
        "event", "track", "layer", "layer_name", "particle", "depth_nm",
        "step_nm", "edep_MeV", "niel_diagnostic_MeV", "niel_transport_MeV",
        "edep_ionizing_MeV", "pre_kinetic_MeV", "post_kinetic_MeV", "x_nm", "y_nm",
    ]
    target_event = 0
    try:
        config = read_json(result_dir / "run.json")
        saved_events = max(1, int(config.get("track_sample_events", 1)))
        outcomes = _read_outcome_frame(result_dir)
        passed = outcomes[(outcomes["outcome"] == "прошёл") & (outcomes["event"] < saved_events)]
        if not passed.empty:
            target_event = int(passed["event"].min())
    except (OSError, ValueError, json.JSONDecodeError):
        target_event = 0
    selected: list[pd.DataFrame] = []
    for path in sorted(result_dir.glob("transport_nt_steps*.csv")):
        try:
            chunks = pd.read_csv(path, comment="#", header=None, chunksize=100_000)
            for chunk in chunks:
                if chunk.empty:
                    continue
                chunk.columns = columns[:chunk.shape[1]]
                if "event" not in chunk:
                    continue
                current = chunk[chunk["event"] == target_event]
                if not current.empty:
                    selected.append(current)
                if float(chunk["event"].min()) > target_event or float(chunk["event"].max()) > target_event:
                    break
        except pd.errors.EmptyDataError:
            continue
    return pd.concat(selected, ignore_index=True) if selected else pd.DataFrame(columns=columns)


def _track_sample(result_dir: Path, point_budget: int = 30_000,
                  max_primary_points: int = 1_200,
                  max_secondary_points: int = 300) -> list[dict[str, Any]]:
    """Represent every track while keeping the browser payload bounded.

    Every secondary track of the selected event is retained. Long polylines are
    uniformly decimated under a global point budget; raw step CSV remains exact.
    """
    frame = _read_visual_event_steps(result_dir)
    if frame.empty:
        return []
    if "x_nm" not in frame:
        frame["x_nm"] = 0.0
        frame["y_nm"] = 0.0
    event_id = int(frame["event"].min())
    frame = frame[frame["event"] == event_id]
    groups = [(int(track_id), track) for track_id, track in frame.groupby("track", sort=True)]
    if not groups:
        return []

    targets: dict[int, int] = {}
    primary_id, primary = next((item for item in groups if item[0] == 1), groups[0])
    targets[primary_id] = min(len(primary), max_primary_points)
    secondaries = [item for item in groups if item[0] != primary_id]
    minimum = sum(min(2, len(track)) for _, track in secondaries)
    secondary_budget = max(0, point_budget - targets[primary_id])
    if minimum > secondary_budget:
        for track_id, track in secondaries:
            targets[track_id] = 1 if len(track) else 0
    else:
        remaining = secondary_budget - minimum
        total_weight = sum(max(0, len(track) - 2) for _, track in secondaries)
        for track_id, track in secondaries:
            base = min(2, len(track))
            extra = 0 if total_weight == 0 else int(remaining * max(0, len(track) - 2) / total_weight)
            targets[track_id] = min(len(track), max_secondary_points, base + extra)

    def evenly_spaced(track: pd.DataFrame, target: int) -> pd.DataFrame:
        if target <= 0 or track.empty:
            return track.iloc[0:0]
        if len(track) <= target:
            return track
        if target == 1:
            return track.iloc[[0]]
        indices = sorted({round(index * (len(track) - 1) / (target - 1)) for index in range(target)})
        return track.iloc[indices]

    result: list[dict[str, Any]] = []
    for track_id, track in groups:
        sample = evenly_spaced(track, targets.get(track_id, 1))
        if sample.empty:
            continue
        result.append({
            "event": event_id, "track": track_id,
            "particle": str(sample["particle"].iloc[0]),
            "raw_points": int(len(track)), "rendered_points": int(len(sample)),
            "points": sample[["x_nm", "y_nm", "depth_nm", "post_kinetic_MeV"]].round(4).values.tolist(),
        })
    return result


def _track_rendering_info(tracks: list[dict[str, Any]], result_dir: Path) -> dict[str, Any]:
    event_id = tracks[0]["event"] if tracks else None
    selected_outcome = None
    if event_id is not None:
        outcomes = _read_outcome_frame(result_dir)
        row = outcomes[outcomes["event"] == event_id]
        if not row.empty:
            selected_outcome = str(row.iloc[0]["outcome"])
    return {
        "event": event_id,
        "selected_outcome": selected_outcome,
        "selection": (
            "первый прошедший среди сохранённых событий"
            if selected_outcome == "прошёл"
            else "первое сохранённое событие; прошедшего среди сохранённых нет"
        ),
        "tracks_total": len(tracks),
        "secondary_tracks": sum(int(track["track"] != 1) for track in tracks),
        "raw_points": sum(int(track.get("raw_points", 0)) for track in tracks),
        "rendered_points": sum(int(track.get("rendered_points", 0)) for track in tracks),
        "all_secondary_tracks_represented": True,
    }


def _read_outcome_frame(result_dir: Path) -> pd.DataFrame:
    """Read all compact primary outcomes, including every MT worker file."""
    frames = []
    for path in sorted(result_dir.glob("transport_nt_outcomes*.csv")):
        raw = pd.read_csv(path, comment="#", header=None)
        if not raw.empty:
            raw.columns = OUTCOME_COLUMNS[:raw.shape[1]]
            frames.append(raw)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=OUTCOME_COLUMNS
    )


def _outcomes(result_dir: Path) -> tuple[dict[str, int], str]:
    frame = _read_outcome_frame(result_dir)
    if frame.empty:
        return {}, "не классифицирован"
    counts = {str(key): int(value) for key, value in frame["outcome"].value_counts().items()}
    first = frame.loc[frame["event"] == frame["event"].min(), "outcome"]
    return counts, (str(first.iloc[0]) if not first.empty else "не классифицирован")


def _outcome_markers(result_dir: Path) -> dict[str, list[dict[str, Any]]]:
    """Return every stopped/reflected primary as a compact browser marker.

    A stopped row contains the true stop position recorded at ``fStopAndKill``.
    For a reflected primary old and current files contain its backward world-exit
    position; the browser therefore draws an exit ray, not a fabricated collision
    point inside the stack.
    """
    frame = _read_outcome_frame(result_dir)
    result: dict[str, list[dict[str, Any]]] = {"stopped": [], "reflected": []}
    for outcome, key in (("остановился", "stopped"), ("отразился", "reflected")):
        subset = frame[frame["outcome"] == outcome]
        result[key] = [
            {
                "event": int(row.event), "x_nm": float(row.x_nm),
                "y_nm": float(row.y_nm), "depth_nm": float(row.depth_nm),
                "final_energy_MeV": float(row.final_energy_MeV),
            }
            for row in subset.itertuples(index=False)
        ]
    return result


def _secondary_track_count(result_dir: Path) -> int:
    frame = _read_visual_event_steps(result_dir)
    return int(frame.loc[frame["track"] != 1, "track"].nunique()) if not frame.empty else 0


class Jobs:
    def __init__(self, binary: Path) -> None:
        self.binary = binary
        self.items: dict[str, dict[str, Any]] = {}
        self.processes: dict[str, subprocess.Popen[Any]] = {}
        self.lock = threading.Lock()
        self.run_lock = threading.Lock()

    def start(self, payload: dict[str, Any]) -> dict[str, Any]:
        config, request = build_run_config(payload)
        job_id = uuid.uuid4().hex[:12]
        root = ROOT / "results" / "interface" / job_id
        root.mkdir(parents=True, exist_ok=False)
        config_path = root / "run.json"
        write_json(config_path, config)
        job = {
            "id": job_id, "status": "в очереди", "request": request, "run_dir": str(root),
            "error": None, "report": None, "events_total": int(config["events"]),
            "events_completed": 0, "progress_percent": 0.0, "elapsed_seconds": 0.0,
            "cancel_requested": False,
        }
        with self.lock:
            self.items[job_id] = job
        record_history(job_id, root, "в очереди", config)
        thread = threading.Thread(target=self._run, args=(job_id, config_path, root), daemon=True)
        thread.start()
        return job

    def get(self, job_id: str) -> dict[str, Any] | None:
        with self.lock:
            item = self.items.get(job_id)
            return dict(item) if item else None

    def _is_cancelled(self, job_id: str) -> bool:
        with self.lock:
            item = self.items.get(job_id)
            return bool(item and item.get("cancel_requested"))

    @staticmethod
    def _kill_if_needed(process: subprocess.Popen[Any]) -> None:
        try:
            process.wait(timeout=3.0)
        except subprocess.TimeoutExpired:
            process.kill()

    def cancel_all(self) -> dict[str, int]:
        """Cancel the active Geant4 process and invalidate every waiting job.

        Partial run directories are deliberately retained for diagnostics; this
        operation clears the logical execution queue, not research files.
        """
        terminal = {"готово", "ошибка", "отменено"}
        cancelled = queued = running = 0
        with self.lock:
            for job_id, item in self.items.items():
                if item.get("status") in terminal:
                    continue
                previous = str(item.get("status", ""))
                queued += int(previous == "в очереди")
                running += int(job_id in self.processes or previous in {"инициализация Geant4", "события Geant4", "моделирование Geant4", "обработка результатов"})
                item.update({"cancel_requested": True, "status": "отменено", "error": None})
                cancelled += 1
            processes = list(self.processes.values())
        for process in processes:
            if process.poll() is None:
                process.terminate()
                threading.Thread(target=self._kill_if_needed, args=(process,), daemon=True).start()
        for job_id, item in list(self.items.items()):
            if item.get("cancel_requested") and item.get("run_dir"):
                try:
                    record_history(job_id, Path(str(item["run_dir"])), "отменено", read_json(Path(str(item["run_dir"])) / "run.json"), "очередь очищена пользователем")
                except (OSError, ValueError, json.JSONDecodeError):
                    pass
        return {"cancelled": cancelled, "queued": queued, "running": running}

    def _run(self, job_id: str, config_path: Path, root: Path) -> None:
        with self.run_lock:  # no competing Geant4 jobs from one browser UI
            with self.lock:
                if self.items[job_id].get("cancel_requested"):
                    self.items[job_id]["status"] = "отменено"
                    record_history(job_id, root, "отменено", read_json(config_path), "отменён до запуска")
                    return
                self.items[job_id]["status"] = "инициализация Geant4"
            record_history(job_id, root, "инициализация Geant4", read_json(config_path))
            log_path = root / "geant4.log"
            try:
                request = self.get(job_id) or {}
                threads = int(request["request"]["threads"])
                started = time.monotonic()
                with log_path.open("w", encoding="utf-8") as log:
                    process = subprocess.Popen(
                        [str(self.binary), "--config", str(config_path), "--output", str(root), "--threads", str(threads), "--seed", "12345"],
                        cwd=ROOT, env=_geant4_environment(), stdout=log, stderr=subprocess.STDOUT,
                    )
                    with self.lock:
                        self.processes[job_id] = process
                        cancel_now = bool(self.items[job_id].get("cancel_requested"))
                    if cancel_now and process.poll() is None:
                        process.terminate()
                    while process.poll() is None:
                        self._update_progress(job_id, root, started)
                        time.sleep(0.25)
                    returncode = process.wait()
                with self.lock:
                    self.processes.pop(job_id, None)
                self._update_progress(job_id, root, started)
                if self._is_cancelled(job_id):
                    with self.lock:
                        self.items[job_id]["status"] = "отменено"
                    record_history(job_id, root, "отменено", read_json(config_path), "пользователь отменил расчёт")
                    return
                if returncode != 0:
                    raise RuntimeError(f"Geant4 завершился с кодом {returncode}. Подробности: {log_path}")
                with self.lock:
                    self.items[job_id].update({"status": "обработка результатов", "progress_percent": 100.0,
                                               "events_completed": int(self.items[job_id]["events_total"]),
                                               "elapsed_seconds": round(time.monotonic() - started, 1)})
                _enrich_manifest(root, config_path, self.binary)
                summarise_result(root)
                if self._is_cancelled(job_id):
                    return
                fluence = request["request"]["fluence_cm2"]
                silicon_result = generate_silicon_niel(root, float(fluence))
                cmd_fluence(argparse.Namespace(response=str(root), fluence=[str(fluence)], output=str(root / "fluence_response.csv")))
                cmd_damage(argparse.Namespace(results=str(root), thresholds=str(ROOT / "data/reference/threshold_displacement_energies.json"),
                                               fluence=[str(fluence)], output=str(root / "damage.csv")))
                cmd_report(argparse.Namespace(results=str(root), output=str(root / "report-ru.html"), language="ru"))
                summary = _records(pd.read_csv(root / "layer_summary.csv"))
                fluence_rows = _records(pd.read_csv(root / "fluence_response.csv"))
                damage_rows = _records(pd.read_csv(root / "damage.csv"))
                # A low-energy proton/electron can be stopped completely in
                # the front coverglass.  In that case a zero absorber score
                # is a physical shielding result, not evidence that all
                # perovskites are identical.  Put the warning next to the
                # structure description, where the browser already explains
                # the actual stack used for the run.
                absorber = next((row for row in summary if str(row.get("layer_name", "")).lower() == "absorber"), None)
                has_coverglass = any(str(layer.get("name", "")).lower() == "coverglass"
                                     and float(layer.get("thickness_nm", 0.0)) > 0
                                     for layer in request["request"].get("layers", []))
                if absorber and has_coverglass and abs(float(absorber.get("edep_MeV", 0.0))) < 1e-30:
                    request["request"]["structure_description"] += (
                        " Предупреждение результата: в этой конфигурации передний coverglass "
                        "поглотил/остановил частицы до поглощающего слоя; нулевой отклик "
                        "перовскита не пригоден для его цветового сравнения при этой энергии."
                    )
                outcome_counts, first_outcome = _outcomes(root)
                outcome_markers = _outcome_markers(root)
                tracks = _track_sample(root)
                track_rendering = _track_rendering_info(tracks, root)
                displayed_outcome = track_rendering.get("selected_outcome") or first_outcome
                # Persist the normalized experiment before ranking so the new
                # run participates in the same history query as older runs.
                record_history(job_id, root, "готово", read_json(config_path))
                try:
                    automatic_ranking = (None if read_json(config_path).get("study_scope") == "silicon_control"
                                         else rank_against_history(job_id, root, list_runs(1000)))
                except (OSError, ValueError, KeyError, pd.errors.ParserError) as ranking_error:
                    automatic_ranking = {
                        "target": {"id": job_id}, "headline_metric": None,
                        "conclusion_ru": "Результат сохранён, но автоматический рейтинг не построен.",
                        "error": str(ranking_error),
                    }
                with self.lock:
                    if self.items[job_id].get("cancel_requested"):
                        self.items[job_id]["status"] = "отменено"
                        return
                    self.items[job_id].update({
                        "status": "готово", "summary": summary, "fluence": fluence_rows, "damage": damage_rows,
                        "silicon_niel": silicon_result,
                        "geometry": {
                            "layers": request["request"]["layers"], "tracks": tracks,
                            "outcomes": outcome_counts, "first_outcome": displayed_outcome,
                            "outcome_markers": outcome_markers,
                            "secondary_tracks": _secondary_track_count(root),
                            "track_rendering": track_rendering,
                        },
                        "report": f"/files/{job_id}/report-ru.html",
                        "ranking": automatic_ranking,
                    })
            except Exception as error:  # surfaced to UI; original files stay in run directory
                with self.lock:
                    self.processes.pop(job_id, None)
                    if self.items[job_id].get("cancel_requested"):
                        self.items[job_id].update({"status": "отменено", "error": None})
                    else:
                        self.items[job_id].update({"status": "ошибка", "error": str(error)})
                record_history(job_id, root, "отменено" if self._is_cancelled(job_id) else "ошибка", read_json(config_path), str(error))

    def _update_progress(self, job_id: str, root: Path, started: float) -> None:
        completed = 0
        total = 0
        progress_file = root / "progress.json"
        try:
            progress = read_json(progress_file)
            completed = int(progress.get("completed", 0))
            total = int(progress.get("total", 0))
        except (FileNotFoundError, ValueError, json.JSONDecodeError):
            pass
        with self.lock:
            item = self.items.get(job_id)
            if not item:
                return
            total = total or int(item["events_total"])
            completed = min(completed, total)
            item.update({"events_completed": completed, "events_total": total,
                         "progress_percent": round(100.0 * completed / total, 1) if total else 0.0,
                         "elapsed_seconds": round(time.monotonic() - started, 1)})
            if completed > 0 and item.get("status") == "инициализация Geant4":
                item["status"] = "события Geant4"
            elapsed = max(0.001, time.monotonic() - started)
            if completed > 0:
                rate = completed / elapsed
                item["events_per_second"] = round(rate, 2)
                item["eta_seconds"] = round(max(0.0, (total - completed) / rate), 1)
            else:
                item["events_per_second"] = 0.0
                item["eta_seconds"] = None
            tid_error = progress.get("tid_relative_error_percent") if 'progress' in locals() else None
            niel_error = progress.get("niel_transport_relative_error_percent") if 'progress' in locals() else None
            item["tid_relative_error_percent"] = float(tid_error) if isinstance(tid_error, (int, float)) and tid_error >= 0 else None
            item["niel_transport_relative_error_percent"] = float(niel_error) if isinstance(niel_error, (int, float)) and niel_error >= 0 else None


def _visualization_data(result_dir: Path) -> dict[str, Any]:
    """Small, safe browser payload: geometry plus an actual Geant4 trace sample."""
    config = read_json(result_dir / "run.json")
    materials = read_json(Path(config["materials_file"]))["materials"]
    materials.update(config.get("material_overrides", {}))
    layers = _layer_metadata(config["layers"], materials)
    step_files = list(result_dir.glob("transport_nt_steps*.csv"))
    sample_size = sum(path.stat().st_size for path in step_files)
    tracks = _track_sample(result_dir)
    outcomes, first_outcome = _outcomes(result_dir)
    outcome_markers = _outcome_markers(result_dir)
    track_rendering = _track_rendering_info(tracks, result_dir)
    displayed_outcome = track_rendering.get("selected_outcome") or first_outcome
    audit: dict[str, Any] = {
        "event": None, "track": 1, "recorded_steps": 0, "layers": [],
        "initial_energy_MeV": None, "last_in_stack_energy_MeV": None,
        "outcome": displayed_outcome, "final_energy_MeV": None,
    }
    if sample_size <= 50 * 1024 * 1024:
        steps = _read_steps(result_dir)
        if not steps.empty:
            event_id = int(track_rendering["event"]) if track_rendering["event"] is not None else int(steps["event"].min())
            primary = steps[(steps["event"] == event_id) & (steps["track"] == 1)]
            if not primary.empty:
                audit.update({
                    "event": event_id,
                    "recorded_steps": int(len(primary)),
                    "layers": [str(value) for value in primary["layer_name"].drop_duplicates()],
                    "initial_energy_MeV": float(primary.iloc[0]["pre_kinetic_MeV"]),
                    "last_in_stack_energy_MeV": float(primary.iloc[-1]["post_kinetic_MeV"]),
                })
        outcome_frames = []
        for path in sorted(result_dir.glob("transport_nt_outcomes*.csv")):
            frame = pd.read_csv(path, comment="#", header=None)
            if not frame.empty:
                frame.columns = OUTCOME_COLUMNS[:frame.shape[1]]
                outcome_frames.append(frame)
        if outcome_frames:
            outcome_frame = pd.concat(outcome_frames, ignore_index=True)
            event_id = audit["event"] if audit["event"] is not None else int(outcome_frame["event"].min())
            row = outcome_frame[outcome_frame["event"] == event_id]
            if not row.empty:
                audit["outcome"] = str(row.iloc[0]["outcome"])
                audit["final_energy_MeV"] = float(row.iloc[0]["final_energy_MeV"])
    return {
        "id": result_dir.name, "particle": config["particle"]["name"],
        "energy_MeV": config["particle"]["energy_MeV"], "events": config["events"],
        "layers": layers, "tracks": tracks, "outcomes": outcomes,
        "outcome_markers": outcome_markers,
        "first_outcome": displayed_outcome,
        "first_event_audit": audit,
        "track_rendering": track_rendering,
        "raw_track_bytes": sample_size,
        "raw_tracks_omitted": False,
    }


VIS_PAGE = r"""<!doctype html><html lang="ru"><head><meta charset="utf-8"><title>Geant4: 3D-визуализация</title><style>
*{box-sizing:border-box}body{margin:0;background:#06111f;color:#e6f0fa;font:15px/1.4 system-ui,sans-serif;overflow:hidden}canvas{display:block;width:100vw;height:100vh;touch-action:none}.panel{position:fixed;z-index:2;top:18px;left:18px;width:360px;max-height:calc(100vh - 36px);overflow:auto;padding:16px;border:1px solid #26425d;border-radius:10px;background:#081729e8;box-shadow:0 8px 30px #0008}.source{position:fixed;z-index:2;right:18px;top:18px;padding:12px 15px;border-radius:8px;background:#941f2b;font-weight:800}.source small{display:block;font-weight:400}.legend{position:fixed;z-index:2;left:398px;bottom:16px;max-width:65vw;color:#c7d6e5}.legend span{display:inline-block;margin:3px 10px 3px 0}.dot{display:inline-block;width:11px;height:11px;margin-right:4px;border:1px solid #c9deef}.help{color:#9db7d2;font-size:13px}.audit{padding:9px;border:1px solid #26425d;border-radius:7px;background:#0c2035;font-size:13px}.audit b{color:#fff}a{color:#7fc8ff}button{margin-top:10px;padding:6px 10px;background:#155f9d;color:#fff;border:0;border-radius:5px;cursor:pointer}.ok{color:#48ed9c}.stop{color:#ff5c67}.reflect{color:#ffb33b}</style></head><body><canvas id="scene"></canvas><section class="panel"><b id="title">Загрузка…</b><p id="meta"></p><div id="outcomes"></div><div id="audit" class="audit"></div><p class="help">Это отдельная полноэкранная сцена: стек отображается как одна многослойная пластина с реальными треками Geant4. Мышь — вращение, колесо — масштаб.</p><button onclick="location.href='/'">Вернуться к расчёту</button></section><div class="source">ИСТОЧНИК → +Z<small>вход в первый слой</small></div><div id="legend" class="legend"></div><script>
let data,angY=-.72,angX=.42,zoom=1,drag;const c=document.getElementById('scene'),ctx=c.getContext('2d');function resize(){c.width=innerWidth*devicePixelRatio;c.height=innerHeight*devicePixelRatio;ctx.setTransform(devicePixelRatio,0,0,devicePixelRatio,0,0);draw()}addEventListener('resize',resize);function col(i){return ['#37b8e6','#7955e8','#ff9f43','#4ed4a6','#e85b8b','#90c65c','#d47eea','#51b5a4'][i%8]}function project(p){let[x,y,z]=p,cy=Math.cos(angY),sy=Math.sin(angY),cx=Math.cos(angX),sx=Math.sin(angX),xr=x*cy-z*sy,zr=x*sy+z*cy,yr=y*cx-zr*sx;zr=y*sx+zr*cx,q=3.2+zr;return [innerWidth/2+zoom*300*xr/q,innerHeight/2-zoom*300*yr/q,zr]}function poly(points,fill,stroke='#b8d5ee'){ctx.beginPath();points.forEach((p,i)=>{let q=project(p);i?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])});ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.stroke()}function draw(){if(!data)return;ctx.clearRect(0,0,innerWidth,innerHeight);ctx.fillStyle='#06111f';ctx.fillRect(0,0,innerWidth,innerHeight);let layers=data.layers,w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0),z=-.72,faces=[];layers.forEach((l,i)=>{let dz=1.44*w[i]/sum,z1=z+dz,a=[[-.9,-.55,z],[.9,-.55,z],[.9,.55,z],[-.9,.55,z]],b=a.map(p=>[p[0],p[1],z1]),fill=col(i);faces.push({p:a,f:fill+'30'},{p:b,f:fill+'38'},{p:[a[0],a[1],b[1],b[0]],f:fill+'45'},{p:[a[1],a[2],b[2],b[1]],f:fill+'52'},{p:[a[2],a[3],b[3],b[2]],f:fill+'42'},{p:[a[3],a[0],b[0],b[3]],f:fill+'35'});z=z1});faces.sort((a,b)=>a.p.reduce((s,p)=>s+project(p)[2],0)-b.p.reduce((s,p)=>s+project(p)[2],0));faces.forEach(x=>poly(x.p,x.f));let source=[0,0,-1.25],entry=[0,0,-.72];ctx.beginPath();let a=project(source),b=project(entry);ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.strokeStyle='#45f3a5';ctx.lineWidth=4;ctx.stroke();let total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0);(data.tracks||[]).forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),before=0;for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1);let vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]}before+=thick}return [0,0,0]});ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])});ctx.strokeStyle=i?'#ffb13b':data.first_outcome==='остановился'?'#ff5662':data.first_outcome==='отразился'?'#ffb13b':'#45f3a5';ctx.lineWidth=i?1:3;ctx.stroke()})}
function firstPrimaryTerminal(){let track=(data.tracks||[]).find(t=>t.track===1);if(!track||!track.points.length)return null;let p=track.points[track.points.length-1],layers=data.layers,total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),d=Math.max(0,Math.min(total,p[2])),before=0,w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0);for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1),vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]}before+=thick}return null}
const drawTransport=draw;draw=function(){drawTransport();if(!data)return;let start=firstPrimaryTerminal();if(!start)return;let outcome=data.first_outcome,target=null,label='';if(outcome==='прошёл'){target=[start[0],start[1],1.05];label='прошёл: вышел за последнюю пластину'}else if(outcome==='отразился'){target=[start[0],start[1],-1.2];label='отразился: вышел назад к источнику'}else if(outcome==='вышел сбоку'){target=[1.25,start[1],start[2]];label='вышел сбоку'}if(target){let a=project(start),b=project(target);ctx.save();ctx.setLineDash([7,5]);ctx.strokeStyle=outcome==='прошёл'?'#45f3a5':outcome==='отразился'?'#ffb13b':'#55a8ff';ctx.lineWidth=3;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();ctx.setLineDash([]);ctx.fillStyle=ctx.strokeStyle;ctx.font='13px system-ui';ctx.fillText(label,b[0]+8,b[1]-8);ctx.restore()}else{let a=project(start);ctx.fillStyle='#ff5662';ctx.beginPath();ctx.arc(a[0],a[1],7,0,7);ctx.fill();ctx.font='13px system-ui';ctx.fillText('остановился внутри стека',a[0]+10,a[1]-10)}};
function markerDepthPoint(m){let layers=data.layers||[],total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),d=Math.max(0,Math.min(total,Number(m.depth_nm)||0)),w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0),before=0;for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1),vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.88,Math.min(.88,Number(m.x_nm)/4e7*.88)),Math.max(-.54,Math.min(.54,Number(m.y_nm)/4e7*.54)),vz]}before+=thick}return [0,0,-.72]}
function drawOutcomeMarkers(){let marks=data.outcome_markers||{},stopped=marks.stopped||[],reflected=marks.reflected||[];ctx.save();stopped.forEach(m=>{let q=project(markerDepthPoint(m));ctx.fillStyle='#ff2638';ctx.strokeStyle='#ffd4d8';ctx.lineWidth=1;ctx.beginPath();ctx.arc(q[0],q[1],4,0,Math.PI*2);ctx.fill();ctx.stroke()});reflected.forEach(m=>{let x=Math.max(-.88,Math.min(.88,Number(m.x_nm)/1e8*.88)),y=Math.max(-.54,Math.min(.54,Number(m.y_nm)/1e8*.54)),a=project([0,0,-.72]),b=project([x,y,-1.18]);ctx.strokeStyle='#ff9f1c';ctx.fillStyle='#ff9f1c';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();let dx=b[0]-a[0],dy=b[1]-a[1],len=Math.max(1,Math.hypot(dx,dy)),ux=dx/len,uy=dy/len;ctx.beginPath();ctx.moveTo(b[0],b[1]);ctx.lineTo(b[0]-9*ux+4*uy,b[1]-9*uy-4*ux);ctx.lineTo(b[0]-9*ux-4*uy,b[1]-9*uy+4*ux);ctx.closePath();ctx.fill()});ctx.restore()}
function visualTrackPoints(t){let layers=data.layers,total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),w=layers.map(x=>Math.max(.08,Math.log10(Number(x.thickness_nm)+1))),sum=w.reduce((a,b)=>a+b,0);return (t.points||[]).map(p=>{let d=Math.max(0,Math.min(total,p[2])),before=0;for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1),vz=-.72+w.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*w[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]}before+=thick}return [0,0,0]})}
function drawSecondaryTracksBatch(tracks){ctx.save();ctx.beginPath();tracks.filter(t=>t.track!==1).forEach(t=>{let pts=visualTrackPoints(t);if(pts.length===1){let q=project(pts[0]);ctx.moveTo(q[0],q[1]);ctx.lineTo(q[0]+.15,q[1]+.15);return}pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])})});ctx.strokeStyle='rgba(255,177,59,.72)';ctx.lineCap='round';ctx.lineWidth=1.15;ctx.stroke();ctx.restore()}
const drawWithFirstOutcome=draw;draw=function(){if(!data){drawWithFirstOutcome();return}let all=data.tracks||[],primary=all.filter(t=>t.track===1);data.tracks=primary;drawWithFirstOutcome();data.tracks=all;drawSecondaryTracksBatch(all);drawOutcomeMarkers()};
async function init(){let id=location.pathname.split('/').pop();data=await(await fetch('/api/visualization/'+id)).json();let tr=data.track_rendering||{};document.getElementById('title').textContent=`${data.particle}, ${data.energy_MeV<1?data.energy_MeV*1000+' кэВ':data.energy_MeV+' МэВ'} → многослойная пластина`;document.getElementById('meta').textContent=`Событий расчёта: ${data.events}. Показано событие ${tr.event??'—'} (${tr.selection||'сохранённое событие'}).`;let o=data.outcomes||{};document.getElementById('outcomes').innerHTML=`<span class="ok">прошёл: ${o['прошёл']||0}</span> · <span class="stop">остановился: ${o['остановился']||0}</span> · <span class="reflect">отразился: ${o['отразился']||0}</span><p class="help"><b>Зелёная линия</b> — первичный трек. <b>Оранжевые линии</b> — все ${tr.secondary_tracks||0} вторичных track ID выбранного события. Для плавной работы ${tr.raw_points||0} CSV-точек равномерно сокращены до ${tr.rendered_points||0}; начало и конец длинных треков сохранены, исходный CSV не изменён. <b>Пунктир</b> лишь обозначает выход из стека. Счётчики исходов относятся ко всем ${data.events} событиям.</p>`;let a=data.first_event_audit||{},fmt=x=>x==null?'—':Number(x).toPrecision(7);document.getElementById('audit').innerHTML=`<b>Аудит показанного primary-трека</b><br>событие: ${a.event??tr.event??'—'}; track ID: ${a.track??1}; сохранено шагов: ${a.recorded_steps??0}<br>слои по порядку: ${(a.layers||[]).join(' → ')||'—'}<br>энергия: ${fmt(a.initial_energy_MeV)} → ${fmt(a.last_in_stack_energy_MeV)} МэВ внутри стека<br>отдельная запись исхода: <b>${a.outcome||data.first_outcome}</b>, E = ${fmt(a.final_energy_MeV)} МэВ`;document.getElementById('legend').innerHTML=data.layers.map((l,i)=>`<span><i class="dot" style="background:${col(i)}"></i>${i+1}. ${l.name} — ${Number(l.thickness_nm)>=1000?(Number(l.thickness_nm)/1000).toPrecision(4)+' мкм':Number(l.thickness_nm).toPrecision(4)+' нм'}</span>`).join('');resize()}c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;angY+=(e.clientX-drag[0])*.008;angX=Math.max(-1.2,Math.min(1.2,angX+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];draw()};c.onpointerup=()=>drag=null;c.onwheel=e=>{e.preventDefault();zoom=Math.max(.45,Math.min(2.4,zoom*(e.deltaY>0?.9:1.1)));draw()};init();</script></body></html>"""


PAGE = r"""<!doctype html><html lang="ru"><head><meta charset="utf-8"><title>Geant4: интерфейс моделирования</title>
<style>body{font:16px/1.45 system-ui,sans-serif;max-width:1150px;margin:32px auto;padding:0 18px;color:#17212b}h1{margin-bottom:.15em}.manual-link{display:inline-block;margin:8px 0 4px;padding:11px 15px;border-radius:7px;background:#5b21b6;color:#fff;text-decoration:none;font-weight:750}.manual-link:hover{background:#46188f}.note{background:#fff3cd;border-left:5px solid #d69e00;padding:14px;margin:18px 0}.grid{display:grid;grid-template-columns:repeat(2,minmax(220px,1fr));gap:16px;background:#f4f7fa;padding:20px;border-radius:10px}label{font-weight:650;display:grid;gap:5px}select,input,button{font:inherit;padding:8px}button{background:#0969da;color:white;border:0;border-radius:6px;cursor:pointer;font-weight:650}button:disabled{background:#8993a0}table{width:100%;border-collapse:collapse;margin-top:16px;font-size:.86em}td,th{border:1px solid #c8d1db;padding:7px;text-align:left;vertical-align:top}th{background:#e9f0f7}.bad{color:#af2424;font-weight:700}code{background:#eef1f4;padding:2px 4px}.split{display:grid;grid-template-columns:minmax(360px,1fr) minmax(330px,1fr);gap:20px;margin-top:22px}.panel{border:1px solid #cfd8e1;border-radius:10px;padding:15px}.progress{display:none;margin:8px 0 18px}.progress.visible{display:block}.progress-track{height:14px;background:#d8e1eb;border-radius:7px;overflow:hidden}.progress-fill{height:100%;width:0;background:linear-gradient(90deg,#0969da,#39a4e8);transition:width .2s}.progress-label{font-size:.9em;margin-top:4px}.scene-wrap{position:relative}.scene{width:100%;height:410px;background:linear-gradient(135deg,#0c1624,#172c43);border-radius:8px}.source-badge{position:absolute;right:14px;top:13px;padding:9px 12px;border-radius:7px;background:#901f2a;color:#fff;font-size:12px;font-weight:800;letter-spacing:.03em;box-shadow:0 3px 10px #0008;pointer-events:none}.source-badge b{font-size:15px;margin-left:5px}.source-badge small{display:block;font-size:10px;font-weight:500;letter-spacing:0;margin-top:2px}.layer-key{display:flex;flex-wrap:wrap;gap:6px 12px;padding:9px 0 1px;font-size:.82em;color:#34495e}.layer-key span{white-space:nowrap}.layer-key i{display:inline-block;width:11px;height:11px;margin-right:4px;border:1px solid #53616e;vertical-align:-1px}.legend{font-size:.9em;color:#53616e}.formula{background:#f4f7fa;padding:12px;border-radius:7px;overflow:auto}.layer-list{max-height:220px;overflow:auto}.outcome{font-weight:700;white-space:nowrap}.outcome.passed{color:#17875a}.outcome.stopped{color:#c12c38}.outcome.reflected{color:#b56800}.outcome.side{color:#176db6}.help{display:inline-grid;place-items:center;width:17px;height:17px;margin-left:4px;border-radius:50%;background:#1d65a6;color:#fff;font-size:12px;cursor:help;position:relative}.help:focus{outline:2px solid #f0ad31}.help::after{content:attr(data-tip);visibility:hidden;opacity:0;position:absolute;z-index:9;width:250px;left:-8px;top:24px;padding:9px;border-radius:7px;background:#10263b;color:#fff;font-size:12px;font-weight:400;line-height:1.35;box-shadow:0 4px 15px #0006;transition:opacity .12s}.help:hover::after,.help:focus::after{visibility:visible;opacity:1}@media(max-width:760px){.grid,.split{grid-template-columns:1fr}}</style></head><body>
<h1>Моделирование характеристик перовскитов для задач космических миссий</h1><p>Локальный интерфейс Geant4 для сравнения отклика перовскитных поглотителей на протоны и электроны радиационных поясов. Это параметрическая сетка энергий, а не конкретная орбита. Электрическая работоспособность и PCE (Power Conversion Efficiency — коэффициент преобразования энергии) здесь не предсказываются. <a href="#theory">Краткая теория ниже</a>.</p><p><a class="manual-link" href="/guide" target="_blank">Руководство пользователя</a> <a class="manual-link" href="/system-design" target="_blank">Как работает система</a> <a class="manual-link" href="/manual" target="_blank">Большой технический отчёт</a> <a class="manual-link" href="/parameters" target="_blank">Все параметры: формулы, Geant4 и точность</a> <a class="manual-link" href="/diploma-report" target="_blank">Дипломный отчёт</a> <a class="manual-link" href="/pilot-results" target="_blank">Пилот: 150 мкм SiO₂</a> <a class="manual-link" href="/pilot-damage" target="_blank">Пилот: смещения с SiO₂</a> <a class="manual-link" href="/direct-pilot-results" target="_blank">Пилот: прямое облучение</a> <a class="manual-link" href="/direct-pilot-damage" target="_blank">Пилот: смещения без стекла</a> <a class="manual-link" href="/roadmap" target="_blank">План валидации</a> <a class="manual-link" href="/validation-results" target="_blank">Текущие результаты валидации</a> <a class="manual-link" href="/lang-pilot" target="_blank">Perovskite/Si tandem: отдельный раздел</a></p>
<div class="note"><b>Научное ограничение:</b> TID (Total Ionizing Dose — полная ионизирующая доза) и NIEL (Non-Ionizing Energy Loss — неионизирующая потеря энергии) — результаты транспорта. Они не являются автоматическим прогнозом PCE; статус работоспособности появляется только после отдельной экспериментальной калибровки. <a href="/parameters">Открыть определения, формулы и исходные модули Geant4</a>.</div>
<form id="form" class="grid"><label>Частица <span class="help" tabindex="0" data-tip="Тип первичной частицы. Протоны и электроны проходят разный набор процессов; протонную PCE-калибровку нельзя автоматически переносить на электроны.">?</span><select id="particle"></select></label><label>Структура <span class="help" tabindex="0" data-tip="Можно выбрать одинаковый 500-нм поглотитель для сравнения составов либо полный литературный стек устройства.">?</span><select id="structure"></select></label><label>Энергия, МэВ <span class="help" tabindex="0" data-tip="Кинетическая энергия каждой первичной частицы на входе в стек. Это не fluence и не суммарная доза.">?</span><input id="energy" type="number" min="0.01" step="0.01"></label><label>Fluence, частиц/см² <span class="help" tabindex="0" data-tip="Число частиц, пересёкших 1 см². Geant4 рассчитывает отклик одной частицы, после чего TID/DDD линейно масштабируются на указанную fluence.">?</span><select id="fluence"></select></label><label>Coverglass SiO₂, мкм <span class="help" tabindex="0" data-tip="Защитное стекло добавляется первым слоем перед выбранной структурой. У тандема уже есть опубликованный кварцевый слой, поэтому дополнительное стекло отключено.">?</span><select id="cover"></select></label><label>Число первичных частиц <span class="help" tabindex="0" data-tip="Статистика Monte Carlo. 100–1000 частиц подходит для просмотра; для приёмочной валидации требуется не менее 100000 на точку.">?</span><input id="events" type="number" min="100" max="100000" value="1000" step="100"></label><label>Потоки Geant4 <span class="help" tabindex="0" data-tip="Число worker threads. Ограничено восемью; один поток удобен для точной повторяемости треков.">?</span><input id="threads" type="number" min="1" max="8" value="1"></label><label>Максимальный шаг, нм <span class="help" tabindex="0" data-tip="Строгий верхний предел шага во всех слоях. Он сохраняет одинаковое численное разрешение, но стекло в сотни микрометров делает расчёт долгим.">?</span><input id="step" type="number" min="0.5" max="100000" value="10" step="0.5"></label><label>Ускоренная сетка толстых слоёв <span class="help" tabindex="0" data-tip="Опциональный предварительный режим: в стекле/подложке используется до одной десятой 100-bin глубинного интервала. Он уменьшает число шагов, но пока не прошёл полную сходимость по поглотителю; не включайте его для итоговой валидации или дипломных чисел."><span><input id="adaptive" type="checkbox"> включить только для чернового просмотра</span></span></label><button id="run" type="submit">Запустить моделирование</button></form>
<p><button id="cancel-all" type="button" style="background:#b4232f">Отменить все моделирования и очистить очередь</button> <span class="help" tabindex="0" data-tip="Останавливает текущий процесс Geant4 и не позволяет ожидающим задачам запуститься. Частичные файлы не удаляются и остаются для диагностики.">?</span></p><p id="status"></p><div id="progress" class="progress" aria-live="polite"><div class="progress-track"><div id="progress-fill" class="progress-fill"></div></div><div id="progress-label" class="progress-label"></div></div><div class="split"><section class="panel"><h2>Стопка пластин и траектории <span class="help" tabindex="0" data-tip="Каждая цветная параллелограммная пластина — один физический слой из run.json. Это вид только с передней стороны: боковые и нижние грани намеренно не рисуются. Пластины разнесены исключительно для читабельности.">?</span></h2><label>Окраска слоёв <span class="help" tabindex="0" data-tip="Выберите рассчитанную величину. Светлый цвет означает большее значение в данном слое только для выбранного запуска; это не сравнение разных запусков.">?</span><select id="metric" disabled><option value="tid">TID, Гр</option><option value="edep">Полное энерговыделение</option><option value="ion">Ионизирующее энерговыделение</option><option value="niel">Diagnostic NIEL, весь каскад</option><option value="niel_transport">Transport NIEL, весь каскад</option><option value="primary_niel">Diagnostic NIEL, первичная частица</option><option value="primary_niel_transport">Transport NIEL, первичная частица</option></select></label><div class="scene-wrap"><canvas id="scene" class="scene" width="600" height="410"></canvas><div class="source-badge">ИСТОЧНИК <b>→ +Z</b><small>вход в первый слой</small></div></div><div id="layer-key" class="layer-key"></div><div id="scene-stats" class="note"><span class="outcome passed">Зелёный — прошёл</span>; <span class="outcome stopped">красный — остановился</span>; <span class="outcome reflected">оранжевый — отразился</span>; <span class="outcome side">голубой — вышел сбоку</span>. <span class="help" tabindex="0" data-tip="Исход фиксируется Geant4 для первичной частицы после её выхода из расчётного мира или остановки. Вторичные треки показаны оранжевым. До запуска отображается только геометрия.">?</span></div><p class="legend">Луч входит слева и проходит пластины строго по порядку: первая пластина — входной слой, например coverglass. Толщины показаны в подписи; визуальное расстояние между пластинами не является масштабом толщины.</p></section><section class="panel"><h2>Структура выбранного элемента <span class="help" tabindex="0" data-tip="Состав, плотность, толщина и источник показаны для каждого слоя. Это те же параметры, которые передаются в Geant4, а не художественная схема.">?</span></h2><p id="structure-text"></p><div id="layer-preview" class="layer-list"></div></section></div>
<section class="panel" id="theory"><details open><summary><b>Теория: что делает модель и как читать результат</b> <span class="help" tabindex="0" data-tip="Это краткая методика именно данной программы: от одного события Geant4 до дозы при заданной fluence.">?</span></summary><p><b>1. Геометрия.</b> Выбранная структура превращается в последовательность реальных слоёв с составом, плотностью и толщиной. Частица входит слева в первый слой (при выбранном coverglass — сначала в SiO₂), затем пересекает остальные слои.</p><p><b>2. Монте‑Карло транспорт.</b> Geant4 генерирует заданное число одинаковых первичных протонов или электронов с энергией <i>E</i>. Для каждого шага моделируются электромагнитные и ядерные взаимодействия из выбранного набора физических моделей. Программа суммирует, сколько энергии осталось в каждом слое и какие вторичные частицы возникли.</p><p><b>3. Почему «прошёл» не значит «панель не повреждена».</b> Тонкий перовскитный поглотитель обычно имеет толщину порядка 0,3–0,8 мкм. Протоны и электроны могут пройти через тонкий слой; исход зависит от энергии, состава и геометрии. При этом по пути они всё равно передают энергию и могут создавать радиационные дефекты. Статус «остановился» — характеристика траектории, а не критерий работоспособности панели.</p><p><b>4. Переход от одного события к облучению.</b> Geant4 считает отклик на одну частицу. Затем он линейно пересчитывается на выбранную fluence Φ (частиц/см²). Поверхностная плотность слоя: <code>σ = ρ·t·10⁻⁷</code>, где ρ в г/см³, t в нм. Это даёт величину на единицу массы, но не делает слои разной толщины автоматически сопоставимыми.</p><p><b>5. Что означает таблица.</b> <code>Edep</code> — вся переданная энергия; <code>Eion</code> — её ионизирующая часть; <code>TID</code> — поглощённая ионизирующая доза в Гр; <code>Transport NIEL</code> — неионизирующее энерговыделение; <code>Diagnostic NIEL</code> — отдельный диагностический расчёт только при включённом diagnostic_niel, иначе это копия transport; <code>DDD</code> — NIEL, нормированная на массу слоя и fluence. Глубинный профиль показывает, в какой части конкретного слоя эта энергия выделилась.</p><p><b>6. На что можно делать вывод.</b> TID/NIEL/DDD — физический отклик материала. Для вывода «панель работает» нужна отдельная экспериментальная калибровка зависимости <code>DDD → PCE</code> для той же архитектуры, частицы и энергии. Поэтому сайт не подменяет расчёт дозы автоматическим прогнозом КПД.</p></details></section>
<section class="panel"><h2>Что рассчитано и как это интерпретировать</h2><table><tr><th>Величина</th><th>Как получается</th><th>Что отражает / на что влияет</th></tr><tr><td>Полное энерговыделение <code>Edep</code>, МэВ</td><td>Σ <code>G4Step::GetTotalEnergyDeposit()</code> в слое.</td><td>Полная передача энергии; после массовой нормировки даёт полную поглощённую дозу.</td></tr><tr><td>Ионизирующее энерговыделение, МэВ</td><td><code>Eion = Edep − Enonion,transport</code>.</td><td>Ионизация, нагрев и возможные эффекты в интерфейсах; исходная величина для TID, но не число дефектов.</td></tr><tr><td>Diagnostic NIEL, МэВ</td><td>Σ <code>G4NIELCalculator</code> с ICRU49 nuclear-stopping model.</td><td>Диагностическая оценка энергии смещения; требует benchmark с SRIM/экспериментом.</td></tr><tr><td>Transport non-ionizing energy, МэВ</td><td>Σ <code>G4Step::GetNonIonizingEnergyDeposit()</code>.</td><td>Независимый транспортный счётчик неионизирующей энергии; показывается отдельно от diagnostic NIEL.</td></tr><tr><td>TID, Гр</td><td><div class="formula">σ = ρ·t·10⁻⁷ [г/см²]<br>TID = Eion/primary · Φ · 1.602176634·10⁻¹³ /(σ·10⁻³)</div></td><td>Ионизационная поглощённая доза конкретного слоя. Полная absorbed dose из Edep сохраняется отдельно.</td></tr><tr><td>DDD, МэВ/г</td><td><div class="formula">DDD = NIEL/primary · Φ / σ</div></td><td>Массово-нормированная повреждающая энергия. Не равна PCE и не превращается в PCE без калибровки. Для электронов намеренно «—».</td></tr></table></section>
<div id="result"></div><p class="legend">Для быстрых запусков raw CSV содержит выборку реальных шагов первого события для 3D. Все события без потери суммируются Geant4 в таблицах по слоям и глубинном профиле.</p>
<script>
let opts,geo=null,yaw=-.72,pitch=.48,drag=null,pollGeneration=0;const el=id=>document.getElementById(id),fmt=x=>Number(x).toExponential(4),nfmt=(x,k)=>x===null||x===undefined||Number.isNaN(Number(x))?'—':(k==='exp'?Number(x).toExponential(3):Number(x).toPrecision(6));
function option(s,v,t){let x=document.createElement('option');x.value=v;x.textContent=t;s.append(x)}
function esc(x){return String(x).replace(/[&<>]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]))}
function color(i,intensity=1){let h=(i*57+195)%360;return `hsla(${h},72%,${35+intensity*25}%,.82)`}
function selected(){return opts.structures.find(x=>x.id===el('structure').value)}
function showStructure(s){el('structure-text').textContent=s.description_ru;let h='<table><tr><th>Слой</th><th>Материал / состав</th><th>Толщина</th><th>Источник параметра</th></tr>';s.layers.forEach(l=>h+=`<tr><td>${esc(l.name)}</td><td><b>${esc(l.material)}</b><br>${esc(Object.entries(l.atoms).map(x=>x[0]+': '+x[1]).join(', '))}<br>ρ=${l.density_g_cm3} г/см³</td><td>${nfmt(l.thickness_nm,'num')} нм</td><td>${esc(l.source)}</td></tr>`);el('layer-preview').innerHTML=h+'</table>';drawScene({layers:s.layers,tracks:[]})}
async function init(){opts=await(await fetch('/api/options')).json();opts.particles.forEach(p=>option(el('particle'),p.id,p.label));opts.structures.forEach(s=>option(el('structure'),s.id,s.label));opts.fluence_cm2.forEach(x=>option(el('fluence'),x,fmt(x)));opts.limits.coverglass_um.forEach(x=>option(el('cover'),x,x));el('particle').onchange=setEnergy;el('structure').onchange=structureChanged;setEnergy();structureChanged();bindScene()}
function setEnergy(){let p=opts.particles.find(x=>x.id===el('particle').value);el('energy').value=p.default_energy;el('energy').min=p.min_energy;el('energy').max=p.max_energy}
function structureChanged(){let s=selected();el('cover').disabled=s.embedded_cover;if(s.embedded_cover){el('cover').value='0';el('step').value='1000'}else if(el('step').value==='1000')el('step').value='10';el('metric').disabled=true;showStructure(s)}
function project(p){let[x,y,z]=p,cy=Math.cos(yaw),sy=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);let xr=x*cy-z*sy,zr=x*sy+z*cy,yr=y*cp-zr*sp;zr=y*sp+zr*cp;let q=2.9+zr;return [300+210*xr/q,205-210*yr/q]}
function face(ctx,pts,fill,stroke){ctx.beginPath();pts.forEach((p,i)=>{let q=project(p);i?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.strokeStyle=stroke;ctx.stroke()}
function outcomeColor(x){return x==='прошёл'?'#39f59b':x==='остановился'?'#ff5364':x==='отразился'?'#ffae3d':x==='вышел сбоку'?'#55a8ff':'#fff'}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d');ctx.clearRect(0,0,c.width,c.height);ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let layers=g.layers||[],weights=layers.map(l=>Math.max(.07,Math.log10(Number(l.thickness_nm)+1)));let sum=weights.reduce((a,b)=>a+b,0),z=-1;let vals=(g.metric||{});layers.forEach((l,i)=>{let dz=2*weights[i]/sum,z1=z+dz,v=vals[l.name]||0,max=Math.max(1,...Object.values(vals)),int=.25+.75*Math.log10(1+v)/Math.log10(1+max);let a=[[-.82,-.55,z],[.82,-.55,z],[.82,.55,z],[-.82,.55,z]],b=a.map(p=>[p[0],p[1],z1]);face(ctx,[a[0],a[1],b[1],b[0]],color(i,int*.8),'#9bb0c3');face(ctx,[a[1],a[2],b[2],b[1]],color(i,int),'#9bb0c3');face(ctx,[b[0],b[1],b[2],b[3]],color(i,int*1.1),'#d8e7f3');let q=project([.88,.58,z+dz/2]);ctx.fillStyle='#eaf3fb';ctx.font='12px system-ui';ctx.fillText(l.name,q[0],q[1]);z=z1});let tracks=g.tracks||[];let maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>[.65*p[0]/maxxy,.45*p[1]/maxxy,-1+2*p[2]/Math.max(1,...tracks.flatMap(q=>q.points.map(r=>r[2])))]);ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:2.8;ctx.stroke();if(!i&&pts.length){let q=project(pts[pts.length-1]);ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Primary: цвет соответствует исходу; оранжевые: вторичные/выборка':'Предпросмотр геометрии — запустите расчёт для треков',12,24)}
function plateThickness(l){let n=Number(l.thickness_nm)||0;return n>=1000?`${(n/1000).toPrecision(4)} мкм`:`${n.toPrecision(4)} нм`}
function plateName(l){return l.name==='coverglass'?'CoverGlass (SiO₂)':l.name}
function polygon(ctx,points,fill){ctx.beginPath();points.forEach((p,i)=>i?ctx.lineTo(p[0],p[1]):ctx.moveTo(p[0],p[1]));ctx.closePath();ctx.fillStyle=fill;ctx.fill();ctx.lineWidth=1.4;ctx.strokeStyle='#b8d0e5';ctx.stroke()}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{};ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let n=Math.max(1,layers.length),left=105,right=45,step=n===1?0:(c.width-left-right-115)/(n-1),w=Math.min(120,Math.max(58,n===1?210:step*.9)),h=Math.min(190,Math.max(112,280-n*7)),skew=Math.min(24,w*.18),baseY=216,max=Math.max(1,...Object.values(vals).map(Number));let centers=[],starts=[],total=layers.reduce((a,l)=>a+(Number(l.thickness_nm)||0),0),acc=0;layers.forEach((l,i)=>{let x=n===1?195:left+i*step,y=baseY+(i-(n-1)/2)*8,v=Number(vals[l.name])||0,int=.25+.75*Math.log10(1+v)/Math.log10(1+max),points=[[x,y-h/2],[x+w,y-h/2-skew],[x+w,y+h/2-skew],[x,y+h/2]];polygon(ctx,points,color(i,int));let text=plateName(l),text2=plateThickness(l);ctx.fillStyle='#f6fbff';ctx.textAlign='center';ctx.font='700 12px system-ui';ctx.fillText(text,x+w/2,y-5);ctx.font='11px system-ui';ctx.fillText(text2,x+w/2,y+13);centers.push([x+w/2,y-skew/2]);starts.push(acc);acc+=Number(l.thickness_nm)||0});let key=layers.map((l,i)=>`<span><i style="background:${color(i,.72)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');el('layer-key').innerHTML=key;let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');if(layers.length){ctx.strokeStyle='#eaf3fb';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,baseY);ctx.lineTo(centers[0][0]-w*.58,baseY);ctx.stroke();ctx.fillStyle='#eaf3fb';ctx.beginPath();ctx.moveTo(centers[0][0]-w*.58,baseY);ctx.lineTo(centers[0][0]-w*.58-10,baseY-5);ctx.lineTo(centers[0][0]-w*.58-10,baseY+5);ctx.fill();ctx.fillStyle='#eaf3fb';ctx.textAlign='left';ctx.font='12px system-ui';ctx.fillText('пучок',20,baseY-10)}let tracks=g.tracks||[],maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let depth=Math.max(0,Math.min(total,p[2])),layer=Math.min(layers.length-1,starts.findIndex((s,k)=>depth<s+(Number(layers[k].thickness_nm)||0)));if(layer<0)layer=layers.length-1;let thickness=Math.max(1,Number(layers[layer].thickness_nm)||1),frac=(depth-starts[layer])/thickness,center=centers[layer]||[c.width/2,baseY];return [center[0]+(frac-.5)*w*.72,center[1]+Math.max(-20,Math.min(20,p[1]/maxxy*20))]});ctx.beginPath();pts.forEach((p,k)=>k?ctx.lineTo(...p):ctx.moveTo(...p));ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke();if(!i&&pts.length){let q=pts[pts.length-1];ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.textAlign='left';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Цвет линии — исход первичной частицы; оранжевые — вторичные':'Вид спереди: пластины разнесены для понятной структуры',12,25)}
function bindScene(){el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
function drawVolumePlate(ctx,front,edge,fill){let back=front.map(p=>[p[0]+edge[0],p[1]+edge[1]]);polygon(ctx,back,fill.replace('%,.82)', '%,.20)'));polygon(ctx,[front[0],front[3],back[3],back[0]],'rgba(120,180,220,.22)');polygon(ctx,[front[2],front[3],back[3],back[2]],'rgba(80,135,185,.24)');polygon(ctx,[front[1],back[1],back[2],front[2]],'rgba(120,180,220,.35)');polygon(ctx,[front[0],front[1],back[1],back[0]],'rgba(215,235,250,.25)');polygon(ctx,front,fill)}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{};ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);let n=Math.max(1,layers.length),left=105,right=45,step=n===1?0:(c.width-left-right-115)/(n-1),w=Math.min(120,Math.max(n>5?38:58,n===1?210:step*.86)),h=Math.min(190,Math.max(102,280-n*8)),slant=Math.sin(yaw)*Math.min(28,w*.22),height=h*(.82+.18*Math.cos(pitch)),edge=[10*Math.cos(yaw),-9*Math.sin(pitch)],baseY=216,max=Math.max(1,...Object.values(vals).map(Number)),centers=[],starts=[],total=layers.reduce((a,l)=>a+(Number(l.thickness_nm)||0),0),acc=0;layers.forEach((l,i)=>{let x=n===1?195:left+i*step,y=baseY+(i-(n-1)/2)*8,v=Number(vals[l.name])||0,int=.25+.75*Math.log10(1+v)/Math.log10(1+max),front=[[x,y-height/2],[x+w,y-height/2-slant],[x+w,y+height/2-slant],[x,y+height/2]];drawVolumePlate(ctx,front,edge,color(i,int));let label=n>5?String(i+1):plateName(l),sub=n>5?'':plateThickness(l);ctx.fillStyle='#f6fbff';ctx.textAlign='center';ctx.font='700 12px system-ui';ctx.fillText(label,x+w/2,y-5);ctx.font='11px system-ui';ctx.fillText(sub,x+w/2,y+13);centers.push([x+w/2+edge[0]/2,y-slant/2+edge[1]/2]);starts.push(acc);acc+=Number(l.thickness_nm)||0});el('layer-key').innerHTML=layers.map((l,i)=>`<span><i style="background:${color(i,.72)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');if(layers.length){ctx.strokeStyle='#eaf3fb';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(20,baseY);ctx.lineTo(centers[0][0]-w*.58,baseY);ctx.stroke();ctx.fillStyle='#eaf3fb';ctx.beginPath();ctx.moveTo(centers[0][0]-w*.58,baseY);ctx.lineTo(centers[0][0]-w*.58-10,baseY-5);ctx.lineTo(centers[0][0]-w*.58-10,baseY+5);ctx.fill();ctx.font='12px system-ui';ctx.textAlign='left';ctx.fillText('пучок',20,baseY-10)}let tracks=g.tracks||[],maxxy=Math.max(1,...tracks.flatMap(t=>t.points.map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1])))));tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),layer=starts.findIndex((s,k)=>d<s+(Number(layers[k].thickness_nm)||0));if(layer<0)layer=layers.length-1;let frac=(d-starts[layer])/Math.max(1,Number(layers[layer].thickness_nm)||1),center=centers[layer]||[c.width/2,baseY];return [center[0]+(frac-.5)*w*.72,center[1]+Math.max(-20,Math.min(20,p[1]/maxxy*20))]});ctx.beginPath();pts.forEach((p,k)=>k?ctx.lineTo(...p):ctx.moveTo(...p));ctx.strokeStyle=i?'#ffad3d':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke();if(!i&&pts.length){let q=pts[pts.length-1];ctx.fillStyle=outcomeColor(g.first_outcome);ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}});ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.textAlign='left';ctx.fillText(tracks.length?'Перетащите сцену: объёмный вид пластин поворачивается':'Перетащите сцену для объёмного поворота пластин',12,25)}
function bindScene(){let c=el('scene');c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.012;pitch=Math.max(-1.15,Math.min(1.15,pitch+(e.clientY-drag[1])*.01));drag=[e.clientX,e.clientY];if(geo)drawScene(geo)};c.onpointerup=()=>drag=null;c.onpointercancel=()=>drag=null;el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
function drawScene(g){geo=g;let c=el('scene'),ctx=c.getContext('2d'),layers=g.layers||[],vals=g.metric||{},weights=layers.map(l=>Math.max(.08,Math.log10(Number(l.thickness_nm)+1))),sum=weights.reduce((a,b)=>a+b,0),z=-.72,faces=[],hue=i=>(i*57+195)%360,shade=(i,a)=>`hsla(${hue(i)},72%,52%,${a})`;ctx.clearRect(0,0,c.width,c.height);ctx.fillStyle='#0c1624';ctx.fillRect(0,0,c.width,c.height);layers.forEach((l,i)=>{let dz=1.44*weights[i]/sum,z1=z+dz,a=[[-.9,-.55,z],[.9,-.55,z],[.9,.55,z],[-.9,.55,z]],b=a.map(p=>[p[0],p[1],z1]);faces.push({p:a,f:shade(i,.18)},{p:b,f:shade(i,.23)},{p:[a[0],a[1],b[1],b[0]],f:shade(i,.30)},{p:[a[1],a[2],b[2],b[1]],f:shade(i,.38)},{p:[a[2],a[3],b[3],b[2]],f:shade(i,.28)},{p:[a[3],a[0],b[0],b[3]],f:shade(i,.22)});z=z1});faces.sort((a,b)=>a.p.reduce((s,p)=>s+project(p)[2],0)-b.p.reduce((s,p)=>s+project(p)[2],0));faces.forEach(f=>face(ctx,f.p,f.f,'#b8d5ee'));let total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),starts=[],acc=0;layers.forEach(l=>{starts.push(acc);acc+=Number(l.thickness_nm)||0});let tracks=g.tracks||[],primaryEnd=null;tracks.forEach((t,i)=>{let pts=t.points.map(p=>{let d=Math.max(0,Math.min(total,p[2])),k=starts.findIndex((s,j)=>d<s+(Number(layers[j].thickness_nm)||0));if(k<0)k=layers.length-1;let frac=(d-starts[k])/Math.max(1,Number(layers[k].thickness_nm)||1),vz=-.72+weights.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*weights[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]});if(!i&&pts.length)primaryEnd=pts[pts.length-1];ctx.beginPath();pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(...q):ctx.moveTo(...q)});ctx.strokeStyle=i?'#ffb13b':outcomeColor(g.first_outcome);ctx.lineWidth=i?1:3;ctx.stroke()});let source=project([0,0,-1.25]),entry=project([0,0,-.72]);ctx.beginPath();ctx.moveTo(source[0],source[1]);ctx.lineTo(entry[0],entry[1]);ctx.strokeStyle='#45f3a5';ctx.lineWidth=3;ctx.stroke();if(primaryEnd&&g.first_outcome==='прошёл'){let a=project(primaryEnd),b=project([primaryEnd[0],primaryEnd[1],1.05]);ctx.setLineDash([6,4]);ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.strokeStyle='#45f3a5';ctx.stroke();ctx.setLineDash([])}else if(primaryEnd&&g.first_outcome==='остановился'){let q=project(primaryEnd);ctx.fillStyle='#ff5662';ctx.beginPath();ctx.arc(q[0],q[1],5,0,7);ctx.fill()}el('layer-key').innerHTML=layers.map((l,i)=>`<span><i style="background:${shade(i,.8)}"></i>${i+1}. ${esc(plateName(l))} — ${plateThickness(l)}</span>`).join('');let badge=document.querySelector('.source-badge small');if(badge)badge.textContent='вход: '+(layers[0]?plateName(layers[0]):'первый слой');ctx.fillStyle='#dbeafe';ctx.font='13px system-ui';ctx.fillText(tracks.length?'Та же 3D-геометрия, что на полноэкранной странице':'Предпросмотр: единая полупрозрачная многослойная пластина',12,24)}
function drawAllOutcomeMarkersMain(g){let ctx=el('scene').getContext('2d'),layers=g.layers||[],marks=g.outcome_markers||{},weights=layers.map(l=>Math.max(.08,Math.log10(Number(l.thickness_nm)+1))),sum=weights.reduce((a,b)=>a+b,0),total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0);function stopPoint(m){let d=Math.max(0,Math.min(total,Number(m.depth_nm)||0)),before=0;for(let k=0;k<layers.length;k++){let thick=Number(layers[k].thickness_nm);if(d<=before+thick||k===layers.length-1){let frac=(d-before)/Math.max(thick,1),vz=-.72+weights.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*weights[k]/sum;return [Math.max(-.88,Math.min(.88,Number(m.x_nm)/4e7*.88)),Math.max(-.54,Math.min(.54,Number(m.y_nm)/4e7*.54)),vz]}before+=thick}return [0,0,-.72]}ctx.save();(marks.stopped||[]).forEach(m=>{let q=project(stopPoint(m));ctx.fillStyle='#ff2638';ctx.strokeStyle='#ffe1e4';ctx.lineWidth=.8;ctx.beginPath();ctx.arc(q[0],q[1],3.5,0,Math.PI*2);ctx.fill();ctx.stroke()});(marks.reflected||[]).forEach(m=>{let x=Math.max(-.88,Math.min(.88,Number(m.x_nm)/1e8*.88)),y=Math.max(-.54,Math.min(.54,Number(m.y_nm)/1e8*.54)),a=project([0,0,-.72]),b=project([x,y,-1.16]);ctx.strokeStyle='#ff9f1c';ctx.fillStyle='#ff9f1c';ctx.lineWidth=1.8;ctx.beginPath();ctx.moveTo(...a);ctx.lineTo(...b);ctx.stroke();ctx.beginPath();ctx.arc(b[0],b[1],3,0,Math.PI*2);ctx.fill()});ctx.restore()}
function mainVisualTrackPoints(t,g){let layers=g.layers||[],total=layers.reduce((s,l)=>s+Number(l.thickness_nm),0),weights=layers.map(l=>Math.max(.08,Math.log10(Number(l.thickness_nm)+1))),sum=weights.reduce((a,b)=>a+b,0),starts=[],acc=0;layers.forEach(l=>{starts.push(acc);acc+=Number(l.thickness_nm)||0});return (t.points||[]).map(p=>{let d=Math.max(0,Math.min(total,p[2])),k=starts.findIndex((s,j)=>d<s+(Number(layers[j].thickness_nm)||0));if(k<0)k=layers.length-1;let frac=(d-starts[k])/Math.max(1,Number(layers[k].thickness_nm)||1),vz=-.72+weights.slice(0,k).reduce((s,x)=>s+1.44*x/sum,0)+frac*1.44*weights[k]/sum;return [Math.max(-.75,Math.min(.75,p[0]/1000)),Math.max(-.45,Math.min(.45,p[1]/1000)),vz]})}
function drawSecondaryTracksBatchMain(g,tracks){let ctx=el('scene').getContext('2d');ctx.save();ctx.beginPath();tracks.filter(t=>t.track!==1).forEach(t=>{let pts=mainVisualTrackPoints(t,g);if(pts.length===1){let q=project(pts[0]);ctx.moveTo(q[0],q[1]);ctx.lineTo(q[0]+.15,q[1]+.15);return}pts.forEach((p,k)=>{let q=project(p);k?ctx.lineTo(q[0],q[1]):ctx.moveTo(q[0],q[1])})});ctx.strokeStyle='rgba(255,177,59,.72)';ctx.lineCap='round';ctx.lineWidth=1.05;ctx.stroke();ctx.restore()}
const drawSceneWithFirstTrack=drawScene;drawScene=function(g){let all=g.tracks||[],primary=all.filter(t=>t.track===1),primaryView={...g,tracks:primary};drawSceneWithFirstTrack(primaryView);geo=g;drawSecondaryTracksBatchMain(g,all);drawAllOutcomeMarkersMain(g)};
function bindScene(){let c=el('scene');c.onpointerdown=e=>{drag=[e.clientX,e.clientY];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.008;pitch=Math.max(-1.2,Math.min(1.2,pitch+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];if(geo)drawScene(geo)};c.onpointerup=()=>drag=null;c.onpointercancel=()=>drag=null;el('metric').onchange=()=>{if(geo&&geo.metrics){geo.metric=geo.metrics[el('metric').value];drawScene(geo)}}}
el('form').onsubmit=async e=>{e.preventDefault();el('run').disabled=true;el('status').textContent='Создаётся задача…';el('result').innerHTML='';let p={particle:el('particle').value,structure:el('structure').value,energy_MeV:el('energy').value,fluence_cm2:el('fluence').value,coverglass_um:el('cover').value,events:el('events').value,threads:el('threads').value,max_step_nm:el('step').value,adaptive_step_by_depth_bin:el('adaptive').checked};let r=await fetch('/api/run',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(p)}),j=await r.json();if(!r.ok){el('status').innerHTML='<span class="bad">'+j.error+'</span>';el('run').disabled=false;return}poll(j.id,++pollGeneration)};
el('cancel-all').onclick=async()=>{let button=el('cancel-all');button.disabled=true;let r=await fetch('/api/jobs/cancel-all',{method:'POST'}),j=await r.json();pollGeneration++;el('run').disabled=false;el('progress').classList.remove('visible');el('status').textContent=r.ok?`Отменено задач: ${j.cancelled}; из очереди снято: ${j.queued}; активных остановлено: ${j.running}. Частичные файлы сохранены.`:`Ошибка отмены: ${j.error||'неизвестная ошибка'}`;button.disabled=false};
function showProgress(j){let active=j.status==='инициализация Geant4'||j.status==='события Geant4'||j.status==='обработка результатов',box=el('progress');box.classList.toggle('visible',active);if(!active)return;let percent=Math.max(0,Math.min(100,Number(j.progress_percent)||0));el('progress-fill').style.width=percent+'%';let seconds=Number(j.elapsed_seconds)||0;if(j.status==='обработка результатов'){el('progress-label').textContent='Geant4 завершён (100 %). Формируются компактные таблицы и HTML-отчёт…';return}if(j.status==='инициализация Geant4'){el('progress-label').textContent=`Инициализация Geant4: загружаются физические таблицы и строится геометрия; прошло ${seconds.toFixed(1)} с. События ещё не начались.`;return}let eta=Number(j.eta_seconds),rate=Number(j.events_per_second),te=Number(j.tid_relative_error_percent),ne=Number(j.niel_transport_relative_error_percent),tail=[];if(Number.isFinite(rate)&&rate>0)tail.push(`${rate.toFixed(1)} событий/с`);if(Number.isFinite(eta))tail.push(`остаток ≈ ${eta.toFixed(0)} с`);if(Number.isFinite(te))tail.push(`предварительная σ(TID) ${te.toFixed(2)} %`);if(Number.isFinite(ne))tail.push(`σ(transport NIEL) ${ne.toFixed(2)} %`);el('progress-label').textContent=`События Geant4: ${percent.toFixed(1)} % — обработано ${j.events_completed||0} из ${j.events_total||0} первичных частиц; прошло ${seconds.toFixed(1)} с.${tail.length?' '+tail.join('; ')+'.':''}`}
async function poll(id,generation){if(generation!==pollGeneration)return;let j=await(await fetch('/api/jobs/'+id)).json();if(generation!==pollGeneration)return;el('status').textContent='Статус: '+j.status;showProgress(j);if(j.status==='готово'){el('run').disabled=false;el('progress').classList.remove('visible');show(j);return}if(j.status==='ошибка'){el('run').disabled=false;el('progress').classList.remove('visible');el('status').innerHTML='<span class="bad">Ошибка: '+j.error+'</span>';return}if(String(j.status).startsWith('отмен')){el('run').disabled=false;el('progress').classList.remove('visible');el('status').textContent='Моделирование отменено. Частичные файлы запуска сохранены.';return}setTimeout(()=>poll(id,generation),1000)}
function outcomeClass(k){return k==='прошёл'?'passed':k==='остановился'?'stopped':k==='отразился'?'reflected':'side'}
function tip(t){return `<a class="help" href="/parameters" target="_blank" rel="noreferrer" tabindex="0" data-tip="${t} Подробнее — нажмите ? и откройте реестр параметров.">?</a>`}
function show(j){let rows=j.fluence||[],s=j.request,g=j.geometry;el('structure-text').textContent=s.structure_description;let sums={};(j.summary||[]).forEach(x=>sums[x.layer_name]=x);let metricSets={tid:{},edep:{},ion:{},niel:{},niel_transport:{}};rows.forEach(r=>metricSets.tid[r.layer_name]=Number(r.tid_Gy)||0);Object.values(sums).forEach(x=>{metricSets.edep[x.layer_name]=Number(x.edep_MeV)||0;metricSets.ion[x.layer_name]=Number(x.edep_ionizing_MeV)||0;metricSets.niel[x.layer_name]=Number(x.niel_diagnostic_MeV)||0;metricSets.niel_transport[x.layer_name]=Number(x.niel_transport_MeV)||0});el('metric').disabled=false;drawScene({layers:s.layers,tracks:g.tracks,first_outcome:g.first_outcome,outcome_markers:g.outcome_markers,metric:metricSets[el('metric').value],metrics:metricSets});let o=g.outcomes||{},stat=['прошёл','остановился','отразился','вышел сбоку'].map(k=>`<span class="outcome ${outcomeClass(k)}">${k}: ${o[k]||0}</span>`).join(' · ');el('scene-stats').innerHTML=`Исходы первичных: ${stat}. <b style="color:#d21f31">Красные точки: все остановившиеся</b>; <b style="color:#d87800">оранжевые лучи: все отражённые</b>. Вторичных треков первого события: ${g.secondary_tracks||0}. ${tip('Для остановившихся сохранена фактическая точка остановки. Для отражённых старые CSV содержат координату выхода назад из мира, поэтому оранжевый луч показывает направление выхода, а не выдуманную точку столкновения.')}`;let h='<h2>Все сохранённые величины Geant4 и производные дозы '+tip('Все численные значения ниже сохранены для текущего запуска. Окончательная работоспособность/PCE требует отдельной экспериментальной DDD→PCE калибровки.')+'</h2><p class="note">Физический отклик рассчитан. Работоспособность/PCE не определена без отдельной экспериментальной калибровки. Выберите величину над 3D-моделью: светлее = больше значение в этом слое.</p><table><tr><th>Слой '+tip('Logical volume и материал, для которого собраны отдельные значения.')+'</th><th>Edep, МэВ '+tip('Полная энергия, отданная частицей в слое.')+'</th><th>Eion, МэВ '+tip('Ионизирующая часть энерговыделения: Edep минус transport non-ionizing energy.')+'</th><th>NIEL diagnostic, МэВ '+tip('Оценка G4NIELCalculator; используйте после проверки с SRIM/экспериментом.')+'</th><th>NIEL transport, МэВ '+tip('GetNonIonizingEnergyDeposit: независимый транспортный счётчик.')+'</th><th>Шаги '+tip('Число Geant4 шагов, попавших в слой.')+'</th><th>σ, г/см² '+tip('Поверхностная плотность слоя: плотность × толщина. Нужна для нормировки TID и DDD.')+'</th><th>Полная доза, Гр '+tip('Полный Edep, нормированный на массу и fluence.')+'</th><th>TID, Гр '+tip('Ионизирующая Eion, нормированная на массу и выбранную fluence.')+'</th><th>DDD diagnostic, МэВ/г '+tip('Diagnostic NIEL, нормированный по поверхностной плотности и fluence.')+'</th><th>DDD transport, МэВ/г '+tip('Transport non-ionizing energy, нормированная по поверхностной плотности и fluence.')+'</th></tr>';rows.forEach(r=>{let x=sums[r.layer_name]||{};h+=`<tr><td>${esc(r.layer_name)}</td><td>${nfmt(x.edep_MeV,'exp')}</td><td>${nfmt(x.edep_ionizing_MeV,'exp')}</td><td>${nfmt(x.niel_diagnostic_MeV,'exp')}</td><td>${nfmt(x.niel_transport_MeV,'exp')}</td><td>${nfmt(x.steps,'num')}</td><td>${nfmt(r.areal_density_g_cm-2,'exp')}</td><td>${nfmt(r.absorbed_dose_total_Gy,'num')}</td><td>${nfmt(r.tid_Gy,'num')}</td><td>${nfmt(r.ddd_MeV_g,'exp')}</td><td>${nfmt(r.ddd_transport_MeV_g,'exp')}</td></tr>`});h+='</table><h3>Реальные треки Geant4 '+tip('В 3D показаны все вторичные track ID выбранного события. Длинные полилинии равномерно упрощены только для браузера; CSV не изменён. Таблица ограничена первыми 200 строками, чтобы не перегружать DOM.')+'</h3><table><tr><th>Track ID</th><th>Частица</th><th>Точек на экране / в CSV</th><th>Кинетическая энергия: начало → конец, МэВ</th></tr>';(g.tracks||[]).slice(0,200).forEach(t=>{let a=t.points[0],b=t.points[t.points.length-1];h+=`<tr><td>${t.track}</td><td>${esc(t.particle)}</td><td>${t.rendered_points||t.points.length} / ${t.raw_points||t.points.length}</td><td>${nfmt(a[3],'exp')} → ${nfmt(b[3],'exp')}</td></tr>`});h+='</table><p>Полный набор значений каждого шага (<code>event, track, layer, particle, depth, step, Edep, обе NIEL, Eion, pre/post kinetic energy, x, y</code>): <a href="/files/'+j.id+'/transport_nt_steps.csv" target="_blank">raw CSV Geant4</a>. Также: <a href="/files/'+j.id+'/run.json" target="_blank">run.json</a> · <a href="/files/'+j.id+'/manifest.json" target="_blank">manifest</a> · <a href="/files/'+j.id+'/depth_profile.csv" target="_blank">глубинный профиль</a>.</p>';if(j.report)h+=`<p><a href="${j.report}" target="_blank">Открыть подробный русский HTML-отчёт</a></p>`;el('result').innerHTML=h}
function energyText(x){let e=Number(x);return !Number.isFinite(e)?'—':e<1?`${(e*1000).toPrecision(4)} кэВ`:`${e.toPrecision(4)} МэВ`}
const showBase=show;show=function(j){showBase(j);let s=j.request||{},g=j.geometry||{},tr=g.track_rendering||{},cover=Number(s.coverglass_um),coverText=Number.isFinite(cover)?`${cover.toPrecision(4)} мкм${cover>=1000?` (${(cover/1000).toPrecision(4)} мм)`:''}`:'—';el('scene-stats').insertAdjacentHTML('beforeend',`<br><b>Показано событие ${tr.event??'—'}:</b> ${esc(tr.selection||'сохранённое событие')}; все ${tr.secondary_tracks||0} вторичных track ID представлены. Точки полилиний: ${tr.raw_points||0} в CSV → ${tr.rendered_points||0} на экране.`);el('result').insertAdjacentHTML('afterbegin',`<div class="note"><b>Фактически сохранённые параметры запуска:</b> ${esc(s.particle||'—')}, ${energyText(s.energy_MeV)}, ${s.events||'—'} первичных частиц, coverglass: ${coverText}. Эти значения прочитаны из <code>run.json</code>; 50 кэВ = 0,05 МэВ, а 150 мкм = 0,15 мм.</div><p><a href="/visualization/${j.id}" target="_blank">Открыть отдельную полноэкранную 3D-визуализацию этого запуска</a></p>`)};
const showWithPrimaryNiel=show;show=function(j){showWithPrimaryNiel(j);let rows=j.summary||[],pd={},pt={};rows.forEach(x=>{pd[x.layer_name]=Number(x.primary_niel_diagnostic_MeV)||0;pt[x.layer_name]=Number(x.primary_niel_transport_MeV)||0});if(geo&&geo.metrics){geo.metrics.primary_niel=pd;geo.metrics.primary_niel_transport=pt}let h='<h3>Отдельный NIEL первичной частицы '+tip('Эти scorer-ы суммируют только шаги track ID = 1. Они нужны для сравнения с табличной NIEL входной частицы; колонки выше включают весь каскад и используются для дозы слоя.')+'</h3><table><tr><th>Слой</th><th>Primary diagnostic NIEL, МэВ</th><th>Primary transport NIEL, МэВ</th><th>NIEL всего каскада, МэВ</th></tr>';rows.forEach(x=>h+=`<tr><td>${esc(x.layer_name)}</td><td>${nfmt(x.primary_niel_diagnostic_MeV,'exp')}</td><td>${nfmt(x.primary_niel_transport_MeV,'exp')}</td><td>${nfmt(x.niel_diagnostic_MeV,'exp')}</td></tr>`);h+='</table>';let d=j.damage||[];if(d.length){h+='<h3>Первичные атомные смещения: NRT-оценка '+tip('PKA — атом отдачи, зарегистрированный как вторичный nucleus в Geant4. DPA — смещений на атом; это не количество стабильных дефектов и не прогноз PCE.')+'</h3><p class="note">Расчёт использует опубликованный порог смещения E_d. Энергия отдачи берётся из Geant4 как консервативная энергия, доступная каскаду. Самовосстановление перовскита и электрические характеристики здесь не моделируются.</p><table><tr><th>Слой</th><th>PKA</th><th>DPA: минимум — центр — максимум</th><th>Статус</th><th>Ограничение</th></tr>';d.forEach(x=>h+=`<tr><td>${esc(x.layer_name)}</td><td>${nfmt(x.pka_count,'num')}</td><td>${nfmt(x.dpa_min,'exp')} — ${nfmt(x.dpa_central,'exp')} — ${nfmt(x.dpa_max,'exp')}</td><td>${esc(x.status_ru||'—')}</td><td>${esc(x.restriction_ru||'—')}</td></tr>`);h+='</table>'}el('result').insertAdjacentHTML('beforeend',h)};
function compactRanking(r,id){if(!r)return '';let counts=r.counts||{},metric=r.headline_metric,ranking=metric?(r.rankings||{})[metric]:null,target=ranking&&ranking.target,place=target?(target.rank_min===target.rank_max?`${target.rank_min}-е место из ${ranking.cohort_size}`:`места ${target.rank_min}–${target.rank_max} из ${ranking.cohort_size}`):'место не присвоено';let title=ranking&&ranking.available?`${esc(ranking.label_ru)}: ${place}`:'Место не присвоено';return `<section class="panel" style="margin-top:22px;border-left:5px solid #176db6"><p style="font-size:12px;font-weight:800;letter-spacing:.08em;color:#176db6">АВТОМАТИЧЕСКОЕ СРАВНЕНИЕ С ИСТОРИЕЙ</p><h2>${title}</h2><p>${esc(r.conclusion_ru||'Рейтинг недоступен.')}</p><p><b>Сопоставимых:</b> ${counts.comparable||0} · <b>условно:</b> ${counts.conditional||0} · <b>несопоставимых:</b> ${counts.incompatible||0}</p><p class="note">Меньшее значение NIEL характеризует меньшую неионизирующую энергию в модели; DPA — отдельная модельная оценка. Ни одно из них само по себе не доказывает сохранение КПД.</p><p><a href="/ranking/${id}" target="_blank">Открыть полный рейтинг, причины исключения и профиль слоёв</a> · <a href="/files/${id}/experiment.json" target="_blank">experiment.json</a></p></section>`}
const showWithAutomaticRanking=show;show=function(j){showWithAutomaticRanking(j);let caution=j.request&&j.request.particle==='proton'&&Number(j.request.energy_MeV)===10;if(caution){el('result').insertAdjacentHTML('afterbegin','<section class="panel note"><b>Протоны 10 МэВ:</b> transport NIEL и производные DDD/DPA требуют проверки физической модели. Автоматический рейтинг для этой точки не показан; ноль не означает отсутствие повреждений. <a href="/known-limitations">Подробнее</a>.</section>')}else el('result').insertAdjacentHTML('afterbegin',compactRanking(j.ranking,j.id))};
init();</script></body></html>"""

# New runs use a single continuum DPA calculation. Historic damage.csv files
# keep the method that was originally saved and must not be described as if
# they were automatically recomputed.
PAGE = PAGE.replace(
    "Расчёт использует опубликованный порог смещения E_d. Энергия отдачи берётся из Geant4 как консервативная энергия, доступная каскаду. Самовосстановление перовскита и электрические характеристики здесь не моделируются.",
    "DPA новых запусков — континуальная NRT-оценка из transport NIEL с распределением энергии по составу. Явные PKA и их отдельная оценка сохраняются как диагностика. Старые CSV сохраняют прежнюю формулу; не смешивайте разные режимы. Самовосстановление и электрические характеристики не моделируются.",
)
PAGE = PAGE.replace("r.areal_density_g_cm-2", "r['areal_density_g_cm-2']")

PAGE = PAGE.replace(
    '<label>Максимальный шаг, нм',
    '<label>Режим NIEL для кремния <select id="silicon-niel-mode">'
    '<option value="disabled">Обычный транспорт Geant4</option>'
    '<option value="si_proton_hybrid_v1">Si + протон: исследовательский контроль 0,05–10 МэВ</option>'
    '</select><small>Только чистый Si, без защитного стекла. Результат не входит в рейтинг перовскитов. <a href="/silicon-niel-method" target="_blank">Методика и источники</a>.</small></label>'
    '<label>Максимальный шаг, нм',
    1,
)
PAGE = PAGE.replace(
    'init();</script></body></html>',
    r'''const showBeforeSilicon=show;show=function(j){showBeforeSilicon(j);let x=j.silicon_niel;if(!x)return;let h='<section class="panel"><h2>Контроль Si: отдельная оценка NIEL</h2><p class="note">Только первичный протон, порог Si 21 эВ. Кулоновский вклад — сечение Geant4 и распределение Линдхарда; адронный вклад — табличная модель SR-NIEL, а не подсчёт событий Geant4. Это оценка вдоль траектории, не энерговыделение; не складывайте её со старым transport NIEL. При энергиях выше 1 МэВ ноль в старых колонках не означает нулевое повреждение: у ICRU49 в этом режиме есть ограничение. Не прогнозирует КПД.</p><table><tr><th>Слой</th><th>Кулоновский вклад, МэВ·см²/г</th><th>Адронная модель SR-NIEL, МэВ·см²/г</th><th>Сумма, МэВ·см²/г</th><th>Оценка DDD, МэВ/г</th><th>Статус</th></tr>';(x.layers||[]).forEach(a=>{h+=`<tr><td>${esc(a.layer_name)}</td><td>${nfmt(a.coulomb_effective_MeV_cm2_g,'exp')}</td><td>${nfmt(a.hadronic_reference_effective_MeV_cm2_g,'exp')}</td><td>${nfmt(a.combined_effective_MeV_cm2_g,'exp')}</td><td>${nfmt(a.combined_ddd_MeV_g,'exp')}</td><td>${a.energy_coverage_complete?'покрытие энергии полное':'неполно: траектория вышла за 0,05–10 МэВ'}</td></tr>`});h+='</table><p>Ноль адронного вклада может означать значение ниже точности округлённых таблиц. Погрешность в файле — статистика траекторий, не неопределённость модели. <a href="/files/'+j.id+'/silicon_niel.json" target="_blank">JSON с ограничениями</a> · <a href="/files/'+j.id+'/silicon_niel.csv" target="_blank">CSV</a> · <a href="/files/'+j.id+'/silicon_niel_depth.csv" target="_blank">по глубине</a>.</p></section>';el('result').insertAdjacentHTML('afterbegin',h)};init();</script></body></html>''',
    1,
)


def serve(host: str, port: int, binary: str) -> None:
    if host not in {"127.0.0.1", "localhost"}:
        raise ValueError("По соображениям безопасности интерфейс разрешено запускать только на 127.0.0.1/localhost.")
    resolved_binary = Path(binary)
    if not resolved_binary.is_absolute():
        resolved_binary = (ROOT / resolved_binary).resolve()
    if not resolved_binary.exists():
        raise FileNotFoundError(f"Не найден Geant4 executable: {resolved_binary}")
    # Upgrade completed pre-MVP rows in place. Raw results are untouched; only
    # the SQLite index and derived experiment.json document are refreshed.
    reindex_existing_runs()
    jobs = Jobs(resolved_binary)

    class Handler(BaseHTTPRequestHandler):
        def _json(self, status: int, payload: dict[str, Any]) -> None:
            encoded = json.dumps(payload, ensure_ascii=False, allow_nan=False).encode("utf-8")
            self.send_response(status); self.send_header("Content-Type", "application/json; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded)

        def do_GET(self) -> None:  # noqa: N802
            # Isolated research section: explicit allowlist, no access to the
            # simulation output directory or arbitrary filesystem paths.
            research_files = {
                "/sb2s3-niel": ("index.html", "text/html; charset=utf-8"),
                "/sb2s3-niel/results.json": ("results.json", "application/json; charset=utf-8"),
                "/sb2s3-niel/depth_100keV.csv": ("depth_100keV.csv", "text/csv; charset=utf-8"),
                "/sb2s3-niel/depth_300keV.csv": ("depth_300keV.csv", "text/csv; charset=utf-8"),
                "/sb2s3-niel/sr_niel_20ev_table.csv": ("sr_niel_20ev_table.csv", "text/csv; charset=utf-8"),
                "/sb2s3-niel/source.html": ("sr_niel_20ev_table.html", "text/html; charset=utf-8"),
            }
            if self.path in research_files:
                filename, content_type = research_files[self.path]
                try:
                    encoded = (ROOT / "research" / "sb2s3_niel" / filename).read_bytes()
                except OSError:
                    self._json(404, {"error": "Исследовательские данные пока не готовы."}); return
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", content_type); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/silicon-niel-method":
                document = ROOT / "docs" / "silicon_niel_mode_ru.md"
                encoded = _roadmap_html(document.read_text(encoding="utf-8")).encode("utf-8")
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/":
                dashboard = '''<section class="workspace"><div><p class="eyebrow">GEANT4 · локальная исследовательская среда</p><h1>Радиационный отклик перовскитов</h1><p>Настройте частицу и структуру, запустите расчёт и сравнивайте результаты при одинаковых условиях.</p></div><div class="workspace-actions"><a href="/latest-results">Последние результаты<br><small>шесть материалов · десять повторов</small></a><a href="/constructor">Создать материал<br><small>и многослойный стек</small></a><a href="/history">История и ZIP<br><small>отдельные запуски</small></a><a href="/guide#fluence">Плотность облучения<br><small>единицы и пример</small></a></div></section><section class="steps"><div><b>1. Настройте</b><span>частицу, энергию и структуру</span></div><div><b>2. Рассчитайте</b><span>100 000 событий в одном запуске</span></div><div><b>3. Проверьте</b><span>прогресс, результат и слои</span></div><div><b>4. Сопоставьте</b><span>результаты при одинаковых условиях</span></div></section><section class="note"><b>Последняя серия:</b> шесть составов, протоны и электроны, 0,1 / 1 / 10 МэВ, по десять повторов. Для протонных неионизирующих показателей при 10 МэВ необходима проверка; в основной обзор они не включены. <a href="/latest-results">Открыть результаты</a>.</section>'''
                navigation = '<p class="note"><b>Разделы:</b> <a href="/latest-results">Последняя серия</a> · <a href="/campaign-progress">Все кампании</a> · <a href="/validation-results">Проверка модели</a> · <a href="/sb2s3-niel">Sb₂S₃: Geant4 + SR-NIEL</a> · <a href="/physics-lists">Физические модели</a> · <a href="/parameters">Параметры</a> · <a href="/known-limitations">Ограничения</a> · <a href="/guide">Руководство</a>.</p>'
                main_page = (PAGE.replace('value="1000" step="100"', 'value="100000" min="100000" max="100000" step="100000"')
                              .replace('min="100" max="100000" value="1000" step="100"', 'min="100000" max="100000" value="100000" step="100000"')
                              .replace('100–1000 частиц подходит для просмотра; для приёмочной валидации требуется не менее 100000 на точку.', 'Для одного запуска используется 100 000 первичных частиц. Повторные запуски выполняются отдельной кампанией.')
                              .replace('min="0.5" max="100000" value="10" step="0.5"', 'min="0.5" max="100000" value="1" step="0.5"')
                              .replace('max="8" value="1"', 'max="6" value="6"')
                              .replace('Ограничено восемью', 'Ограничено шестью'))
                main_page = main_page.replace('Ускоренная сетка толстых слоёв', 'Ускоренная сетка толстых слоёв (отключена для полноценного расчёта)')
                main_page = main_page.replace('Fluence, частиц/см²', 'Флюенс, частиц/см²')
                main_page = re.sub(r'<label>Ускоренная сетка толстых слоёв \(отключена для полноценного расчёта\).*?</label>', '', main_page)
                main_page = re.sub(r'<input id="events"[^>]*>',
                                   '<input id="events" type="number" min="100000" max="100000" value="100000" step="100000" readonly>',
                                   main_page)
                main_page = re.sub(r'\s*<a class="manual-link" href="/[^"]*pilot[^"]*"[^>]*>[^<]*</a>', '', main_page)
                main_page = main_page.replace('<label>Максимальный шаг, нм',
                    '<label>Physics list <span class="help" tabindex="0" data-tip="Набор моделей взаимодействий Geant4. Основной список используйте для результата; контрольные варианты измеряют модельную неопределённость и не выбираются по принципу «какой лучше».">?</span><select id="physics"><option value="QGSP_BIC_AllHP">QGSP_BIC_AllHP — основной</option><option value="QGSP_BIC_AllHP_EM0">QGSP_BIC_AllHP_EM0 — контроль EM</option><option value="Shielding_EMZ">Shielding_EMZ — контроль</option><option value="FTFP_BERT_EMZ">FTFP_BERT_EMZ — контроль</option></select></label><label>Максимальный шаг, нм')
                main_page = main_page.replace("adaptive_step_by_depth_bin:el('adaptive').checked}", "adaptive_step_by_depth_bin:false,physics_list:el('physics').value,silicon_niel_mode:el('silicon-niel-mode').value}")
                main_page = main_page.replace('</head>', '''<style>
body{max-width:1280px;background:#f4f7fb;color:#15253b}.workspace{margin:0 -18px 24px;padding:34px max(28px,calc((100vw - 1200px)/2));background:radial-gradient(circle at 80% 15%,#2165a9,#0a203a 62%);color:#f5fbff;display:flex;gap:28px;justify-content:space-between;align-items:center}.workspace h1{font-size:clamp(29px,4vw,44px);margin:.1em 0}.workspace p{max-width:650px;color:#c7def2}.eyebrow{font-size:12px!important;font-weight:800;letter-spacing:.12em;color:#80cbff!important}.workspace-actions{display:grid;grid-template-columns:repeat(2,minmax(150px,1fr));gap:9px;min-width:360px}.workspace-actions a{padding:12px;border:1px solid #6a9dcc;border-radius:10px;background:#0d3459;color:#fff;text-decoration:none;font-weight:750}.workspace-actions a:hover{background:#145082}.workspace-actions small{font-weight:400;color:#b8d7f0}.steps{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin:0 0 22px}.steps div{background:#fff;border:1px solid #d6e1ed;border-radius:10px;padding:12px;box-shadow:0 2px 8px #17375c0c}.steps b,.steps span{display:block}.steps span{font-size:13px;color:#56677a;margin-top:3px}.grid{background:#fff;border:1px solid #d7e1ec;box-shadow:0 7px 22px #17375c14}.panel{background:#fff;box-shadow:0 4px 16px #17375c0b}.manual-link{background:#1e527f}.manual-link:hover{background:#123a60}.workspace+h1,.workspace+h1+p,.workspace+h1+p+p{display:none}@media(max-width:850px){.workspace{display:block}.workspace-actions{min-width:0;margin-top:18px}.steps{grid-template-columns:repeat(2,1fr)}}@media(max-width:500px){.workspace-actions,.steps{grid-template-columns:1fr}}</style></head>''')
                main_page = re.sub(r'<span class="help" tabindex="0" data-tip="([^"]*)">\?</span>',
                                   lambda match: '<a class="help" href="/parameters" target="_blank" rel="noreferrer" '
                                   f'data-tip="{match.group(1)} Подробнее — нажмите ? и откройте реестр параметров.">?</a>', main_page)
                encoded = main_page.replace('<body>', '<body>' + dashboard).replace("</body>", navigation + "</body>").encode("utf-8")
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/latest-results":
                document = ROOT / "docs" / "latest-results-ru.html"
                encoded = document.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/material-sources":
                document = ROOT / "docs" / "material-sources-ru.html"
                encoded = document.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path.startswith("/literature/"):
                allowed = {"zhou_2015_mapbi3_density.pdf", "fapbi3_2024_density.pdf", "cspbi3_gamma_crystal_density.pdf",
                           "tang_2020_supplement.pdf", "cspbbr3_2022_density.pdf", "tin_perovskites_crystal_review_2020.pdf"}
                name = self.path.removeprefix("/literature/")
                if name not in allowed:
                    self._json(404, {"error": "Публикация не найдена."}); return
                try:
                    encoded = (ROOT / "data" / "literature" / "articles" / name).read_bytes()
                except OSError:
                    self._json(404, {"error": "Файл публикации отсутствует."}); return
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "application/pdf"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/campaign-results" or self.path.startswith("/campaign-results/"):
                document = ROOT / "docs" / "campaign-results-ru.html"
                encoded = document.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path.startswith("/api/campaign-results/"):
                campaign_id = unquote(self.path.rsplit("/", 1)[-1])
                try:
                    self._json(200, campaign_results(ROOT / "results", campaign_id))
                except (OSError, ValueError, KeyError, pd.errors.ParserError, json.JSONDecodeError) as error:
                    self._json(404, {"error": str(error)})
                return
            if self.path.startswith("/campaigns/"):
                parts = self.path.split("/")
                if len(parts) != 4:
                    self._json(404, {"error": "Файл кампании не найден."}); return
                if parts[2] == "belt-10seed-20261126" and parts[3] == "report-ru.html":
                    self.send_response(HTTPStatus.SEE_OTHER); self.send_header("Location", "/latest-results"); self.end_headers(); return
                if parts[2] == "belt-10seed-20261126-proton-10MeV" and parts[3] == "report-ru.html":
                    # Preserve the report and CSVs on disk, but do not present its
                    # pre-audit NIEL/DDD/DPA ranking as a validated result.
                    message = ('<!doctype html><html lang="ru"><meta charset="utf-8">'
                               '<title>Архив результатов 10 МэВ</title><body style="font:17px/1.6 system-ui;max-width:900px;margin:3em auto;padding:0 1em">'
                               '<h1>Протоны, 10 МэВ: архив</h1><p>Исторический автоматический рейтинг transport NIEL и производных показателей '
                               'не показан: физическая модель требует проверки, а нулевые значения не доказывают отсутствие повреждений. '
                               'Исходные файлы сохранены.</p><p><a href="/campaign-results/belt-10seed-20261126-proton-10MeV">'
                               'Открыть доступную ионизирующую дозу</a> · '
                               '<a href="/campaigns/belt-10seed-20261126-proton-10MeV/aggregate.csv">Исходные средние CSV</a> · '
                               '<a href="/latest-results">Последнее сравнение</a></p></body></html>').encode("utf-8")
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(message))); self.end_headers(); self.wfile.write(message); return
                try:
                    result_file = campaign_file(ROOT / "results", unquote(parts[2]), unquote(parts[3]))
                    data = result_file.read_bytes()
                except (OSError, ValueError) as error:
                    self._json(404, {"error": str(error)}); return
                content_type = {".html": "text/html; charset=utf-8", ".json": "application/json; charset=utf-8",
                                ".csv": "text/csv; charset=utf-8"}.get(result_file.suffix, "text/plain; charset=utf-8")
                self.send_response(200); self.send_header("Content-Type", content_type); self.send_header("Content-Length", str(len(data))); self.end_headers(); self.wfile.write(data); return
            if self.path in {"/constructor", "/history", "/compare"}:
                document = ROOT / "docs" / {"/constructor": "constructor-ru.html", "/history": "history-ru.html", "/compare": "compare-ru.html"}[self.path]
                encoded = document.read_bytes()
                if self.path == "/compare":
                    notice = ('<div style="background:#eef5ff;border-left:4px solid #1769ad;padding:12px">'
                              'Здесь сравниваются отдельные сохранённые запуски. Исторические DPA могут использовать '
                              'другую нормировку и автоматически не пересчитаны. '
                              '<a href="/latest-results">Открыть последнюю серию</a>.</div>')
                    encoded = encoded.decode("utf-8").replace("<body>", "<body>" + notice, 1).encode("utf-8")
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path.startswith("/ranking/"):
                run_id = self.path.rsplit("/", 1)[-1]
                if re.fullmatch(r"[A-Za-z0-9-]+", run_id):
                    document = ROOT / "docs" / "ranking-ru.html"
                    if document.exists():
                        encoded = document.read_bytes()
                        self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Страница рейтинга не найдена."}); return
            if self.path == "/manual":
                manual = ROOT / "docs" / "technical-manual-ru.html"
                if manual.exists():
                    encoded = manual.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Большой технический отчёт не найден."}); return
            if self.path == "/guide":
                guide = ROOT / "docs" / "user-guide-ru.html"
                if guide.exists():
                    encoded = guide.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Руководство пользователя не найдено."}); return
            if self.path == "/system-design":
                design = ROOT / "docs" / "system-design-ru.html"
                if design.exists():
                    encoded = design.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Техническое описание системы не найдено."}); return
            if self.path in {"/parameters", "/parameters-ru.html"}:
                report = ROOT / "docs" / "parameters-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Реестр параметров не найден; выполните pvspace parameter-report."}); return
            if self.path in {"/needed-sources", "/needed-sources-ru.html"}:
                report = ROOT / "docs" / "needed-sources-ru.html"
                encoded = report.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path in {"/known-limitations", "/known-limitations-ru.html"}:
                report = ROOT / "docs" / "known-limitations-ru.html"
                encoded = report.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path in {"/physics-lists", "/physics-lists-ru.html"}:
                report = ROOT / "docs" / "physics-lists-ru.html"
                encoded = report.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path.startswith("/physics-list-results/"):
                key = self.path.rsplit("/", 1)[-1]
                reports = {"em0": "physics-list-full-60kev-em0-ru.html", "shielding": "physics-list-full-60kev-shielding-ru.html", "ftfp": "physics-list-full-60kev-ftfp-ru.html"}
                if key in reports and (ROOT / "docs" / reports[key]).exists():
                    encoded = (ROOT / "docs" / reports[key]).read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Сводный отчёт появится после окончания полной серии."}); return
            if self.path == "/campaign-progress":
                report = ROOT / "docs" / "campaigns-ru.html"
                encoded = report.read_bytes()
                self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
            if self.path == "/cut-step-results":
                report = ROOT / "results" / "cut-step-full-kirmani-60kev" / "report-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Полная серия сходимости ещё выполняется. Откройте /campaign-progress."}); return
            if self.path in {"/diploma-report", "/diploma-report-ru.html"}:
                report = ROOT / "docs" / "diploma-report-ru.html"
                if report.exists():
                    encoded = _archive_report_bytes(report)
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Дипломный отчёт не найден; выполните pvspace diploma-report."}); return
            if self.path == "/pilot-results":
                report = ROOT / "docs" / "representative-van-allen-pilot-ru.html"
                if report.exists():
                    encoded = _archive_report_bytes(report)
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Пилотный отчёт ещё формируется."}); return
            if self.path == "/pilot-damage":
                report = ROOT / "docs" / "representative-van-allen-damage-ru.html"
                if report.exists():
                    encoded = _archive_report_bytes(report)
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Таблица первичных смещений ещё формируется."}); return
            if self.path == "/direct-pilot-results":
                report = ROOT / "docs" / "direct-perovskite-damage-pilot-ru.html"
                if report.exists():
                    encoded = _archive_report_bytes(report)
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Отчёт прямого облучения ещё формируется."}); return
            if self.path == "/direct-pilot-damage":
                report = ROOT / "docs" / "direct-perovskite-damage-ru.html"
                if report.exists():
                    encoded = _archive_report_bytes(report)
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Таблица смещений прямого облучения ещё формируется."}); return
            if self.path == "/roadmap":
                roadmap = ROOT / "docs" / "roadmap_validation_ru.md"
                if roadmap.exists():
                    encoded = _roadmap_html(roadmap.read_text(encoding="utf-8")).encode("utf-8")
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "План валидации не найден."}); return
            if self.path == "/validation-results":
                report = ROOT / "docs" / "validation-results-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Отчёт с текущими результатами валидации не найден."}); return
            if self.path == "/experimental-degradation":
                report = ROOT / "docs" / "experimental-degradation-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Отчёт экспериментальной деградации не найден."}); return
            if self.path == "/kirmani-profile":
                report = ROOT / "reports" / "kirmani-profile-shape-60kev-20260801-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Отчёт профиля Kirmani не найден."}); return
            if self.path == "/adhikari-pilot":
                report = ROOT / "results" / "adhikari-thin-5seeds-20260801" / "report-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Пилотный отчёт Adhikari не найден."}); return
            if self.path == "/lang-pilot":
                report = ROOT / "docs" / "tandem-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Пилотный отчёт Lang не найден."}); return
            if self.path == "/physics-list":
                report = ROOT / "reports" / "physics-list-sb-100kev-20260801-ru.html"
                if report.exists():
                    encoded = report.read_bytes()
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Отчёт о чувствительности physics list не найден."}); return
            if self.path == "/api/options": self._json(200, options()); return
            if self.path.startswith("/api/campaign-progress/"):
                name = unquote(self.path.rsplit("/", 1)[-1])
                if not re.fullmatch(r"[A-Za-z0-9_.-]{1,100}", name):
                    self._json(400, {"error": "Некорректное имя каталога кампании."}); return
                progress = ROOT / "results" / name / "campaign_progress.json"
                if not progress.exists():
                    self._json(404, {"error": "Файл прогресса кампании ещё не создан."}); return
                payload = read_json(progress)
                # The controller reports completed seeds. While a Geant4 child
                # is active, merge its native event count for a continuously
                # moving browser bar rather than one jump per 100k-event seed.
                current = payload.get("current") or {}
                current_dir = Path(str(current.get("run_dir", ""))) if current.get("run_dir") else None
                current_progress = current_dir / "progress.json" if current_dir else None
                # Use the named active run when possible; an archived or paused
                # seed must not inflate progress of a different running seed.
                if current_progress and progress.parent.resolve() in current_progress.resolve().parents:
                    candidates = [current_progress] if current_progress.is_file() else []
                else:
                    candidates = sorted(progress.parent.rglob("progress.json"), key=lambda path: path.stat().st_mtime, reverse=True)
                if candidates:
                    try:
                        child = read_json(candidates[0])
                        child_done = int(child.get("completed", 0)); child_total = int(child.get("total", 0))
                        # A campaign can name its stage after the external benchmark
                        # (for example, "NIST: stopping power"), while the child
                        # process is still a Geant4 transport run.  Do not hide the
                        # event counter merely because the human-readable stage name
                        # does not start with the word "Geant4".
                        stage = str(payload.get("stage_ru", ""))
                        if child_total > 0 and stage != "готово" and not payload.get("paused") and not stage.startswith("останов"):
                            payload["current_events_completed"] = child_done
                            payload["current_events_total"] = child_total
                            fraction = min(1.0, max(0.0, child_done / child_total))
                            payload["percent"] = 100.0 * (int(payload.get("completed_runs", 0)) + fraction) / max(int(payload.get("total_runs", 1)), 1)
                    except (OSError, ValueError, json.JSONDecodeError):
                        pass
                self._json(200, payload); return
            if self.path == "/api/library":
                library = load_library()
                self._json(200, {"materials": list(library["materials"].values()), "structures": list(library["structures"].values()),
                                 "builtin_materials": [{"id": key, "name_ru": key, **value} for key, value in read_json(ROOT / "config/materials/materials.json")["materials"].items()]})
                return
            if self.path == "/api/history":
                self._json(200, list_runs())
                return
            if self.path.startswith("/api/ranking/"):
                run_id = self.path.rsplit("/", 1)[-1]
                catalog = {str(row["id"]): row for row in list_runs(1000)}
                item = catalog.get(run_id)
                if not item or item.get("status") not in {"готово", "импортировано"}:
                    self._json(404, {"error": "Завершённый эксперимент не найден в истории."}); return
                root = Path(str(item["run_dir"])).resolve()
                if ROOT / "results" not in root.parents or not (root / "run.json").exists():
                    self._json(400, {"error": "Некорректный каталог результата."}); return
                try:
                    self._json(200, rank_against_history(run_id, root, list(catalog.values())))
                except (OSError, ValueError, KeyError, pd.errors.ParserError) as error:
                    self._json(400, {"error": str(error)})
                return
            if self.path == "/api/campaigns":
                campaigns = []
                for progress in ROOT.glob("results/*/campaign_progress.json"):
                    try:
                        info = read_json(progress)
                        campaigns.append({"id": progress.parent.name, "stage_ru": info.get("stage_ru", "—"),
                                          "percent": info.get("percent", 0.0), "modified": progress.stat().st_mtime,
                                          "has_results": (progress.parent / "aggregate.csv").is_file() and (progress.parent / "rankings.csv").is_file(),
                                          "has_report": (progress.parent / "report-ru.html").is_file()})
                    except (OSError, ValueError, json.JSONDecodeError):
                        continue
                self._json(200, {"campaigns": sorted(campaigns, key=lambda item: item["modified"], reverse=True)})
                return
            if self.path == "/api/parameters":
                self._json(200, read_json(ROOT / "data/reference/parameter_registry.json"))
                return
            if self.path.startswith("/archives/"):
                filename = self.path.rsplit("/", 1)[-1]
                if re.fullmatch(r"pvspace-[A-Za-z0-9]+\.zip", filename):
                    archive = ROOT / "results" / "archives" / filename
                    if archive.exists():
                        data = archive.read_bytes(); self.send_response(200); self.send_header("Content-Type", "application/zip"); self.send_header("Content-Disposition", f'attachment; filename="{filename}"'); self.send_header("Content-Length", str(len(data))); self.end_headers(); self.wfile.write(data); return
                self._json(404, {"error": "Архив не найден."}); return
            if self.path.startswith("/visualization/"):
                run_id = self.path.rsplit("/", 1)[-1]
                if run_id.isalnum() and (ROOT / "results" / "interface" / run_id / "run.json").exists():
                    encoded = VIS_PAGE.encode("utf-8")
                    self.send_response(HTTPStatus.OK); self.send_header("Content-Type", "text/html; charset=utf-8"); self.send_header("Content-Length", str(len(encoded))); self.end_headers(); self.wfile.write(encoded); return
                self._json(404, {"error": "Визуализация запуска не найдена."}); return
            if self.path.startswith("/api/visualization/"):
                run_id = self.path.rsplit("/", 1)[-1]
                root = ROOT / "results" / "interface" / run_id
                if run_id.isalnum() and (root / "run.json").exists():
                    try:
                        self._json(200, _visualization_data(root))
                    except (OSError, ValueError, json.JSONDecodeError) as error:
                        self._json(500, {"error": str(error)})
                    return
                self._json(404, {"error": "Данные запуска не найдены."}); return
            if self.path.startswith("/api/jobs/"):
                job = jobs.get(self.path.rsplit("/", 1)[-1])
                self._json(200, job) if job else self._json(404, {"error": "Задача не найдена."})
                return
            if self.path.startswith("/files/"):
                parts = self.path.split("/")
                allowed = {"report-ru.html", "run.json", "manifest.json", "experiment.json", "layer_summary.csv", "depth_profile.csv", "fluence_response.csv", "damage.csv", "transport_nt_steps.csv", "geant4.log", "silicon_niel.json", "silicon_niel.csv", "silicon_niel_depth.csv"}
                if len(parts) == 4 and re.fullmatch(r"[A-Za-z0-9-]+", parts[2]) and parts[3] in allowed:
                    item = next((row for row in list_runs(1000) if str(row["id"]) == parts[2]), None)
                    run_root = Path(str(item["run_dir"])).resolve() if item else ROOT / "results" / "interface" / parts[2]
                    report = run_root / parts[3]
                    if ROOT / "results" in report.resolve().parents and report.exists():
                        data = report.read_bytes()
                        content_type = "text/html; charset=utf-8" if report.suffix == ".html" else "text/plain; charset=utf-8"
                        self.send_response(200); self.send_header("Content-Type", content_type); self.send_header("Content-Length", str(len(data))); self.end_headers(); self.wfile.write(data); return
                self._json(404, {"error": "Файл не найден."}); return
            self._json(404, {"error": "Неизвестный адрес."})

        def do_POST(self) -> None:  # noqa: N802
            if self.path == "/api/jobs/cancel-all":
                result = jobs.cancel_all()
                self._json(200, {**result, "status": "очередь очищена; активные задачи отменены"})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if length <= 0 or length > 70 * 1024 * 1024: raise ValueError("Некорректный размер запроса.")
                payload = json.loads(self.rfile.read(length).decode("utf-8"))
                if self.path == "/api/run":
                    job = jobs.start(payload); self._json(202, {"id": job["id"], "status": job["status"]}); return
                if self.path == "/api/library/material":
                    self._json(200, {"material": save_material(payload)}); return
                if self.path == "/api/library/structure":
                    self._json(200, {"structure": save_structure(payload, _all_materials())}); return
                if self.path == "/api/history/export":
                    run_id = str(payload.get("id", "")); item = next((row for row in list_runs(1000) if row["id"] == run_id), None)
                    if not item: raise ValueError("Запуск не найден в локальной истории.")
                    archive = export_run(run_id, Path(str(item["run_dir"])), bool(payload.get("include_tracks", False)))
                    self._json(200, {"filename": archive.name, "url": "/archives/" + archive.name}); return
                if self.path == "/api/history/import":
                    encoded = str(payload.get("archive_base64", ""))
                    if not encoded: raise ValueError("Не передан ZIP-архив.")
                    self._json(200, import_archive(base64.b64decode(encoded, validate=True))); return
                if self.path == "/api/compare":
                    identifiers = payload.get("ids", [])
                    if not isinstance(identifiers, list) or len(identifiers) < 2: raise ValueError("Выберите минимум два завершённых запуска.")
                    catalog = {row["id"]: row for row in list_runs(1000)}
                    roots: list[tuple[str, Path]] = []
                    for run_id in identifiers:
                        item = catalog.get(str(run_id))
                        if not item or item["status"] not in {"готово", "импортировано"}: raise ValueError("Сравнивать можно только завершённые или проверенные импортированные запуски из истории.")
                        root = Path(str(item["run_dir"])).resolve()
                        if ROOT / "results" not in root.parents or not (root / "run.json").exists(): raise ValueError("Некорректный каталог результата.")
                        roots.append((str(run_id), root))
                    self._json(200, compare_runs(roots)); return
                self._json(404, {"error": "Неизвестный адрес."}); return
            except (ValueError, json.JSONDecodeError, base64.binascii.Error) as error:
                self._json(400, {"error": str(error)})

        def log_message(self, _format: str, *_args: Any) -> None:  # noqa: D401
            return

    server = ThreadingHTTPServer((host, port), Handler)
    print(f"Интерфейс запущен: http://{host}:{port}/")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("Интерфейс остановлен.")
    finally:
        server.server_close()
