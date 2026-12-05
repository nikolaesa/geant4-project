"""Compatibility-aware comparison and automatic ranking of saved runs.

The module never invents a composite ``radiation_score``.  It first classifies
experimental conditions, then creates separate rankings for quantities with a
clear physical meaning.  Overlapping uncertainty intervals produce a range of
possible places instead of a false exact winner.
"""
from __future__ import annotations

from math import isfinite
from pathlib import Path
from typing import Any

import pandas as pd

from .io import read_json


LOWER_IS_BETTER = {
    "tid_Gy": "меньшая ионизирующая доза в поглотителе",
    "ddd_transport_MeV_g": "меньшая transport DDD в поглотителе",
    "dpa_central": "меньшая центральная NRT-оценка DPA",
    "edep_MeV_per_primary": "меньшее полное энерговыделение на первичную частицу",
    "niel_transport_MeV_per_primary": "меньшая transport NIEL на первичную частицу",
}

SIGNATURE_LABELS = {
    "particle": "частица", "ion": "параметры иона", "energy_MeV": "энергия",
    "direction": "направление", "angular_distribution": "угловой режим",
    "coverglass_nm": "coverglass", "absorber_thickness_nm": "толщина поглотителя",
    "physics_list": "physics list", "production_cut_nm": "production cut",
    "max_step_nm": "max step", "events": "число событий",
    "statistics_mode": "статистический режим", "fluence_cm2": "флюенс",
    "passive_layers": "пассивные слои или снимки материалов",
    "study_scope": "область исследования", "environment_mode": "режим облучения",
    "engine_version": "версия Geant4", "damage_model": "модель DPA",
    "manifest_schema": "версия схемы manifest", "niel_definition": "определение NIEL",
    "silicon_niel_mode": "модель оценки для кремния",
}

# A difference in these keys changes the physical/numerical problem enough to
# prohibit one ranking.  Conditional keys may become comparable after an
# explicit normalization or a model-version review, but are not silently mixed.
INCOMPATIBLE_KEYS = {
    "particle", "ion", "energy_MeV", "direction", "angular_distribution",
    "coverglass_nm", "physics_list", "production_cut_nm", "max_step_nm",
    "passive_layers", "study_scope", "environment_mode",
}
CONDITIONAL_KEYS = {
    "absorber_thickness_nm", "events", "statistics_mode", "fluence_cm2",
    "engine_version", "damage_model", "manifest_schema", "niel_definition", "silicon_niel_mode",
}

METRIC_INFO = {
    "dpa_central": {
        "label_ru": "NRT-DPA поглотителя", "unit": "смещений/атом",
        "meaning_ru": "оценка первичных атомных смещений при одинаковом флюенсе",
    },
    "niel_transport_MeV_per_primary": {
        "label_ru": "Transport NIEL поглотителя", "unit": "МэВ/primary",
        "meaning_ru": "неионизирующая энергия всего каскада на первичную частицу",
    },
    "ddd_transport_MeV_g": {
        "label_ru": "Transport DDD поглотителя", "unit": "МэВ/г",
        "meaning_ru": "массово-нормированная повреждающая энергия при одинаковом флюенсе",
    },
    "tid_Gy": {
        "label_ru": "TID поглотителя", "unit": "Гр",
        "meaning_ru": "ионизирующая доза при одинаковом флюенсе",
    },
    "edep_MeV_per_primary": {
        "label_ru": "Энерговыделение поглотителя", "unit": "МэВ/primary",
        "meaning_ru": "полное энерговыделение на первичную частицу",
    },
}


def _absorber(config: dict[str, Any]) -> dict[str, Any]:
    layers = config.get("layers", [])
    matches = [layer for layer in layers if "absorber" in str(layer.get("name", "")).lower()]
    return (matches or layers[-1:])[0] if layers else {}


def signature(config: dict[str, Any], manifest: dict[str, Any] | None = None) -> dict[str, Any]:
    manifest = manifest or {}
    particle = dict(config.get("particle", {}))
    ion = {key: particle.get(key) for key in ("Z", "A", "charge_e", "excitation_MeV") if key in particle}
    layers = config.get("layers", [])
    cover = next((layer for layer in layers if str(layer.get("name", "")).lower() == "coverglass"), None)
    active = _absorber(config)
    active_name = active.get("name")
    overrides = config.get("material_overrides", {})
    passive_layers = [{"name": layer.get("name"), "material": layer.get("material"),
                       "thickness_nm": layer.get("thickness_nm"),
                       "snapshot": overrides.get(str(layer.get("material")), {})}
                      for layer in layers if layer.get("name") != active_name]
    return {
        "particle": particle.get("name"), "ion": ion, "energy_MeV": particle.get("energy_MeV"),
        "direction": particle.get("direction", [0, 0, 1]), "angular_distribution": config.get("angular_distribution", "normal"),
        "coverglass_nm": (cover or {}).get("thickness_nm", 0.0), "absorber_thickness_nm": active.get("thickness_nm"),
        "physics_list": config.get("physics_list"), "production_cut_nm": config.get("production_cut_nm"),
        "max_step_nm": config.get("max_step_nm"), "events": config.get("events"),
        "statistics_mode": "один запуск от 100 000 событий" if int(config.get("events", 0)) >= 100000 else "предварительный",
        "fluence_cm2": config.get("metadata", {}).get("fluence_cm-2"), "passive_layers": passive_layers,
        "study_scope": config.get("study_scope"),
        "environment_mode": config.get("environment_mode"),
        "engine_version": manifest.get("geant4_version"),
        "damage_model": config.get("damage_model", manifest.get("damage_model")),
        "manifest_schema": manifest.get("schema_version"),
        "niel_definition": manifest.get("niel_definition"),
        "silicon_niel_mode": config.get("silicon_niel_mode", manifest.get("silicon_niel_mode", "disabled")),
    }


def compatibility(reference: dict[str, Any], candidate: dict[str, Any]) -> dict[str, Any]:
    """Classify two signatures without applying a hidden normalization."""
    different = [key for key in reference if reference.get(key) != candidate.get(key)]
    hard = [key for key in different if key in INCOMPATIBLE_KEYS]
    conditional = [key for key in different if key in CONDITIONAL_KEYS]
    unknown = [key for key in different if key not in INCOMPATIBLE_KEYS | CONDITIONAL_KEYS]
    if hard or unknown:
        category = "incompatible"
        reason = "Нельзя включить в единый рейтинг: различаются " + ", ".join(
            SIGNATURE_LABELS.get(key, key) for key in hard + unknown
        ) + "."
    elif conditional:
        category = "conditional"
        reason = "Требуется нормировка или проверка версии: различаются " + ", ".join(
            SIGNATURE_LABELS.get(key, key) for key in conditional
        ) + "."
    else:
        category = "comparable"
        reason = "Условия облучения, геометрия и расчётная модель сопоставимы."
    return {
        "category": category,
        "differences": different,
        "reason_ru": reason,
    }


def _finite(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if isfinite(number) else None


def _historical_continuum_dpa(row: dict[str, Any]) -> bool:
    """Identify the old continuum mode with an extra event normalization.

    Historic CSV remains untouched and visible for audit.  It cannot safely
    provide a DPA ranking until it has been recalculated from transport NIEL.
    """
    mode = str(row.get("dpa_calculation_mode", "")).lower()
    return "континуальная nrt-оценка" in mode and "явный pka-спектр отсутствует" in mode


def _layer_rows(root: Path, config: dict[str, Any]) -> list[dict[str, Any]]:
    """Return per-layer values used by the vulnerability panel."""
    summary = pd.read_csv(root / "layer_summary.csv") if (root / "layer_summary.csv").exists() else pd.DataFrame()
    fluence = pd.read_csv(root / "fluence_response.csv") if (root / "fluence_response.csv").exists() else pd.DataFrame()
    damage = pd.read_csv(root / "damage.csv") if (root / "damage.csv").exists() else pd.DataFrame()
    events = max(1, int(config.get("events", 1)))
    material_by_name = {str(layer.get("name")): layer.get("material") for layer in config.get("layers", [])}
    rows: list[dict[str, Any]] = []
    for layer in config.get("layers", []):
        name = str(layer.get("name", ""))
        score = summary[summary.get("layer_name", pd.Series(dtype=str)).astype(str) == name]
        dose = fluence[fluence.get("layer_name", pd.Series(dtype=str)).astype(str) == name]
        dpa = damage[damage.get("layer_name", pd.Series(dtype=str)).astype(str) == name]
        item: dict[str, Any] = {
            "layer": name, "material": material_by_name.get(name),
            "thickness_nm": _finite(layer.get("thickness_nm")),
        }
        if not score.empty:
            scored = score.iloc[0]
            total = _finite(scored.get("niel_transport_MeV"))
            item["niel_transport_MeV_per_primary"] = total / events if total is not None else None
        if not dose.empty:
            dosed = dose.iloc[0]
            item["tid_Gy"] = _finite(dosed.get("tid_Gy"))
            item["ddd_transport_MeV_g"] = _finite(dosed.get("ddd_transport_MeV_g"))
        if not dpa.empty:
            damaged = dpa.iloc[0]
            item["dpa_central"] = _finite(damaged.get("dpa_central"))
            item["dpa_min"] = _finite(damaged.get("dpa_min"))
            item["dpa_max"] = _finite(damaged.get("dpa_max"))
            item["dpa_status"] = str(damaged.get("status_ru", ""))
            item["dpa_calculation_mode"] = str(damaged.get("dpa_calculation_mode", ""))
        rows.append(item)
    return rows


def _result_row(run_id: str, root: Path) -> dict[str, Any]:
    config = read_json(root / "run.json")
    manifest = read_json(root / "manifest.json") if (root / "manifest.json").exists() else {}
    active = _absorber(config)
    layer_name = active.get("name")
    summary = pd.read_csv(root / "layer_summary.csv") if (root / "layer_summary.csv").exists() else pd.DataFrame()
    fluence = pd.read_csv(root / "fluence_response.csv") if (root / "fluence_response.csv").exists() else pd.DataFrame()
    damage = pd.read_csv(root / "damage.csv") if (root / "damage.csv").exists() else pd.DataFrame()
    score = summary[summary.get("layer_name", pd.Series(dtype=str)).astype(str) == str(layer_name)]
    dose = fluence[fluence.get("layer_name", pd.Series(dtype=str)).astype(str) == str(layer_name)]
    dpa = damage[damage.get("layer_name", pd.Series(dtype=str)).astype(str) == str(layer_name)]
    events = max(1, int(config.get("events", 1)))
    row: dict[str, Any] = {"id": run_id, "name": config.get("name", run_id), "material": active.get("material"),
                           "layer": layer_name, "signature": signature(config, manifest),
                           "validation_status": "модельная оценка", "layers": _layer_rows(root, config)}
    if not score.empty:
        item = score.iloc[0]
        for source, destination in (("edep_MeV", "edep_MeV_per_primary"), ("niel_transport_MeV", "niel_transport_MeV_per_primary")):
            total = _finite(item.get(source))
            if total is not None:
                row[destination] = total / events
            # The compact C++ scorer stores standard error of the event mean,
            # already in per-primary units; it must not be divided by N again.
            se = _finite(item.get(source.replace("_MeV", "_standard_error_MeV")))
            if se is not None:
                # Old hand-authored/legacy summaries omitted the ``events``
                # column and treated this field as an error of the total.
                row[destination + "_se"] = max(0.0, se if "events" in item.index else se / events)
    if not dose.empty:
        item = dose.iloc[0]
        row["tid_Gy"] = _finite(item.get("tid_Gy"))
        row["ddd_transport_MeV_g"] = _finite(item.get("ddd_transport_MeV_g"))
        areal_density = _finite(item.get("areal_density_g_cm-2"))
        fluence_value = _finite(item.get("fluence_cm-2"))
        if not score.empty and areal_density and fluence_value is not None:
            scored = score.iloc[0]
            ion_se = _finite(scored.get("edep_ionizing_standard_error_MeV"))
            niel_se = _finite(scored.get("niel_transport_standard_error_MeV"))
            if "events" not in scored.index:
                ion_se = ion_se / events if ion_se is not None else None
                niel_se = niel_se / events if niel_se is not None else None
            if ion_se is not None:
                row["tid_Gy_se"] = ion_se * fluence_value * 1.602176634e-13 / (areal_density * 1e-3)
            if niel_se is not None:
                row["ddd_transport_MeV_g_se"] = niel_se * fluence_value / areal_density
    if not dpa.empty:
        item = dpa.iloc[0]
        row.update({"dpa_min": _finite(item.get("dpa_min")), "dpa_central": _finite(item.get("dpa_central")),
                    "dpa_max": _finite(item.get("dpa_max")), "dpa_status": str(item.get("status_ru", "")),
                    "dpa_calculation_mode": str(item.get("dpa_calculation_mode", ""))})
    evidence = str(manifest.get("evidence_status", "pilot"))
    row["validation_status"] = "один seed; внешняя валидация не подтверждена" if events >= 100000 else "пилот"
    if evidence == "validated": row["validation_status"] = "валидировано"
    return row


def _metric_interval(row: dict[str, Any], metric: str) -> tuple[float, float, bool] | None:
    value = _finite(row.get(metric))
    if value is None:
        return None
    if metric == "dpa_central":
        status = str(row.get("dpa_status", "")).lower()
        if status.startswith("непол") or status.startswith("недостат") or _historical_continuum_dpa(row):
            return None
        low, high = _finite(row.get("dpa_min")), _finite(row.get("dpa_max"))
        if low is None or high is None:
            return value, value, False
        return min(low, high), max(low, high), True
    standard_error = _finite(row.get(metric + "_se"))
    if standard_error is None:
        return value, value, False
    return max(0.0, value - 1.96 * standard_error), value + 1.96 * standard_error, True


def _rank_metric(rows: list[dict[str, Any]], metric: str, target_id: str) -> dict[str, Any]:
    info = METRIC_INFO[metric]
    prepared: list[dict[str, Any]] = []
    target_row = next((row for row in rows if row["id"] == target_id), None)
    target_dpa_mode = str((target_row or {}).get("dpa_calculation_mode", ""))
    excluded: list[dict[str, str]] = []
    for row in rows:
        if metric == "dpa_central" and _historical_continuum_dpa(row):
            excluded.append({
                "id": row["id"], "material": str(row.get("material", "")),
                "reason_ru": "архивная нормировка DPA; требуется пересчёт из transport NIEL",
            })
            continue
        if metric == "dpa_central" and str(row.get("dpa_calculation_mode", "")) != target_dpa_mode:
            excluded.append({
                "id": row["id"], "material": str(row.get("material", "")),
                "reason_ru": "другой режим получения DPA",
            })
            continue
        interval = _metric_interval(row, metric)
        value = _finite(row.get(metric))
        if interval is None or value is None:
            if metric == "dpa_central":
                excluded.append({
                    "id": row["id"], "material": str(row.get("material", "")),
                    "reason_ru": "DPA отсутствует или неполна из-за неподтверждённых E_d",
                })
            continue
        low, high, uncertainty_available = interval
        prepared.append({
            "id": row["id"], "name": row.get("name"), "material": row.get("material"),
            "value": value, "lower": low, "upper": high,
            "uncertainty_available": uncertainty_available,
            "validation_status": row.get("validation_status"),
        })
    prepared.sort(key=lambda item: (item["value"], item["id"]))
    for central_rank, current in enumerate(prepared, start=1):
        current["central_rank"] = central_rank
        current["rank_min"] = 1 + sum(
            other["upper"] < current["lower"] for other in prepared if other is not current
        )
        current["rank_max"] = 1 + sum(
            other["lower"] <= current["upper"] for other in prepared if other is not current
        )
        current["overlaps"] = [
            other["id"] for other in prepared
            if other is not current and not (
                current["upper"] < other["lower"] or other["upper"] < current["lower"]
            )
        ]
        current["place_ru"] = (
            str(current["rank_min"])
            if current["rank_min"] == current["rank_max"]
            else f'{current["rank_min"]}–{current["rank_max"]}'
        )
    target = next((item for item in prepared if item["id"] == target_id), None)
    if target is None:
        return {
            **info, "available": False, "entries": prepared, "excluded": excluded,
            "reason_ru": "Для нового запуска метрика отсутствует или не прошла проверку применимости.",
        }
    if len(prepared) < 2:
        return {
            **info, "available": False, "entries": prepared, "target": target, "excluded": excluded,
            "reason_ru": ("Нет другого сопоставимого запуска с тем же режимом расчёта DPA; место не присваивается."
                          if metric == "dpa_central" else
                          "Нет другого сопоставимого запуска с этой метрикой; место не присваивается."),
        }
    confident = bool(target["uncertainty_available"] and not target["overlaps"])
    if target["rank_min"] == target["rank_max"]:
        place_text = f'{target["rank_min"]}-е место из {len(prepared)}'
    else:
        place_text = f'места {target["rank_min"]}–{target["rank_max"]} из {len(prepared)}'
    explanation = (
        f'Новый образец занимает {place_text} по метрике «{info["label_ru"]}».'
    )
    if target["overlaps"]:
        explanation += " Интервалы перекрываются, поэтому точный порядок не утверждается."
    elif not target["uncertainty_available"]:
        explanation += " Погрешность недоступна; порядок по точечной оценке считается предварительным."
    return {
        **info, "available": True, "entries": prepared, "target": target, "excluded": excluded,
        "cohort_size": len(prepared), "confident_order": confident,
        "conclusion_ru": explanation,
    }


def _metric_statuses(rows: list[dict[str, Any]], metric: str) -> dict[str, str]:
    statuses = {row["id"]: "серый" for row in rows}
    ranking = _rank_metric(rows, metric, rows[0]["id"] if rows else "")
    entries = ranking.get("entries", [])
    if len(entries) < 2:
        return statuses
    for item in entries:
        if not item["uncertainty_available"]:
            continue
        if item["rank_min"] == item["rank_max"] == 1:
            statuses[item["id"]] = "зелёный"
        elif item["rank_min"] == item["rank_max"] == len(entries):
            statuses[item["id"]] = "красный"
        else:
            statuses[item["id"]] = "жёлтый"
    return statuses


def compare(run_roots: list[tuple[str, Path]]) -> dict[str, Any]:
    """Compare an explicitly selected cohort; conditional cases stay blocked."""
    rows = [_result_row(run_id, root) for run_id, root in run_roots]
    if len(rows) < 2:
        return {"compatible": False, "category": "incompatible",
                "reason_ru": "Для сравнения выберите минимум два завершённых запуска.",
                "rows": rows, "metrics": {}}
    if any(row["signature"].get("study_scope") == "silicon_control" for row in rows):
        return {"compatible": False, "category": "incompatible",
                "reason_ru": "Кремниевый контроль исключён из рейтингов и цветового сравнения материалов; его результаты доступны отдельно.",
                "rows": rows, "metrics": {}}
    relations = [compatibility(rows[0]["signature"], row["signature"]) for row in rows[1:]]
    blocked = next((item for item in relations if item["category"] != "comparable"), None)
    if blocked:
        return {
            "compatible": False, "category": blocked["category"],
            "reason_ru": "Цветовое ранжирование заблокировано. " + blocked["reason_ru"],
            "differences": sorted({key for item in relations for key in item["differences"]}),
            "rows": rows, "metrics": {},
        }
    metrics: dict[str, Any] = {}
    for metric, meaning in LOWER_IS_BETTER.items():
        metrics[metric] = {
            "meaning_ru": meaning,
            "status": _metric_statuses(rows, metric),
        }
    green_by_row = {
        row["id"]: [metric for metric, spec in metrics.items()
                    if spec["status"].get(row["id"]) == "зелёный"]
        for row in rows
    }
    preferred = [
        row["id"] for row in rows
        if green_by_row[row["id"]]
        and not any(spec["status"].get(row["id"]) == "красный" for spec in metrics.values())
    ]
    conclusion = (
        "Условно предпочтителен по доступным физическим метрикам: " + ", ".join(preferred) + "."
        if len(preferred) == 1 else
        "Единственного лучшего материала нет: преимущества разделились, интервалы перекрываются или погрешность недоступна."
    )
    return {
        "compatible": True, "category": "comparable",
        "reason_ru": "Условия совпадают; цвета учитывают только доступную неопределённость.",
        "signature": rows[0]["signature"], "rows": rows,
        "metrics": metrics, "conclusion_ru": conclusion,
    }


def _layer_vulnerability(target: dict[str, Any]) -> dict[str, Any]:
    layers = [dict(item) for item in target.get("layers", [])]
    def applicable(layer: dict[str, Any], metric: str) -> bool:
        return (_metric_interval(layer, metric) is not None if metric == "dpa_central"
                else _finite(layer.get(metric)) is not None)

    metric = next((name for name in (
        "dpa_central", "ddd_transport_MeV_g", "niel_transport_MeV_per_primary"
    ) if any(applicable(layer, name) for layer in layers)), None)
    if metric is None:
        return {"available": False, "reason_ru": "Для слоёв нет поддерживаемой метрики повреждения.", "layers": layers}
    total = sum(max(0.0, _finite(layer.get(metric)) or 0.0)
                for layer in layers if applicable(layer, metric))
    for layer in layers:
        value = _finite(layer.get(metric)) if applicable(layer, metric) else None
        layer["selected_value"] = value
        layer["share_percent"] = 100.0 * max(0.0, value or 0.0) / total if total > 0 else None
    layers.sort(key=lambda item: item.get("selected_value") if item.get("selected_value") is not None else -1.0, reverse=True)
    return {
        "available": True, "metric": metric,
        "metric_label_ru": METRIC_INFO[metric]["label_ru"],
        "unit": METRIC_INFO[metric]["unit"], "layers": layers,
        "restriction_ru": "Это профиль распределения воздействия по слоям, а не доказательство остаточной эффективности устройства.",
    }


def rank_against_history(target_id: str, target_root: Path,
                         history_rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Find comparable historical runs and rank the target automatically."""
    target = _result_row(target_id, target_root)
    if target["signature"].get("study_scope") == "silicon_control":
        return {"target": {"id": target_id, "name": target.get("name"), "material": target.get("material"),
                           "signature": target.get("signature")},
                "policy_version": "mvp-1", "categories": {"comparable": [], "conditional": [], "incompatible": []},
                "counts": {"comparable": 0, "conditional": 0, "incompatible": 0},
                "ignored_runs": 0, "cohort_size": 0, "headline_metric": None, "rankings": {},
                "layer_vulnerability": {"available": False, "reason_ru": "Кремниевый контроль не ранжируется."},
                "device_resistance": {"available": False, "reason_ru": "Контроль Si не является оценкой эффективности устройства."},
                "conclusion_ru": "Кремниевый контроль исключён из рейтингов материалов."}
    categories: dict[str, list[dict[str, Any]]] = {
        "comparable": [], "conditional": [], "incompatible": [],
    }
    comparable_rows = [target]
    ignored = 0
    for history_item in history_rows:
        run_id = str(history_item.get("id", ""))
        if not run_id or run_id == target_id:
            continue
        if history_item.get("status") not in {"готово", "импортировано"}:
            ignored += 1
            continue
        root = Path(str(history_item.get("run_dir", "")))
        if not (root / "run.json").exists():
            ignored += 1
            continue
        try:
            candidate = _result_row(run_id, root)
        except (OSError, ValueError, KeyError, pd.errors.ParserError):
            ignored += 1
            continue
        relation = compatibility(target["signature"], candidate["signature"])
        categories[relation["category"]].append({
            "id": run_id, "name": candidate.get("name"),
            "material": candidate.get("material"),
            "reason_ru": relation["reason_ru"],
            "differences": relation["differences"],
            "validation_status": candidate.get("validation_status"),
        })
        if relation["category"] == "comparable":
            comparable_rows.append(candidate)
    rankings = {
        metric: _rank_metric(comparable_rows, metric, target_id)
        for metric in METRIC_INFO
    }
    headline_metric = next((metric for metric in (
        "dpa_central", "niel_transport_MeV_per_primary", "ddd_transport_MeV_g",
        "tid_Gy", "edep_MeV_per_primary"
    ) if rankings[metric].get("available")), None)
    if headline_metric:
        conclusion = rankings[headline_metric]["conclusion_ru"]
    elif categories["comparable"]:
        conclusion = "Сопоставимые эксперименты найдены, но общей применимой метрики для места в рейтинге нет."
    else:
        conclusion = "Сопоставимых предыдущих экспериментов нет; место в рейтинге не присваивается."
    return {
        "target": {
            "id": target_id, "name": target.get("name"), "material": target.get("material"),
            "validation_status": target.get("validation_status"),
            "signature": target.get("signature"),
        },
        "policy_version": "mvp-1",
        "categories": categories,
        "counts": {key: len(items) for key, items in categories.items()},
        "ignored_runs": ignored,
        "cohort_size": len(comparable_rows) if categories["comparable"] else 0,
        "headline_metric": headline_metric,
        "rankings": rankings,
        "layer_vulnerability": _layer_vulnerability(target),
        "device_resistance": {
            "available": False,
            "reason_ru": "Рейтинг остаточной эффективности/PCE отключён: нет проверенной DDD→PCE-калибровки для той же архитектуры и условий.",
        },
        "conclusion_ru": conclusion,
    }
