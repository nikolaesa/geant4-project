"""Reproducible multi-seed perovskite campaign and aggregation.

The campaign keeps every Geant4 run auditable and resume-safe.  Ranking rows
never combine energies and use continuum NRT-DPA as the primary displacement
metric; explicit PKA estimates are retained only as cascade diagnostics.
"""
from __future__ import annotations

import argparse
import html
import math
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

import pandas as pd

from .damage import damage_for_result
from .io import read_json, write_json


T95 = {
    1: float("nan"), 2: 12.706204736, 3: 4.30265273, 4: 3.182446305,
    5: 2.776445105, 6: 2.570581836, 7: 2.446911851, 8: 2.364624252,
    9: 2.306004135, 10: 2.262157163, 15: 2.144786688,
    20: 2.093024054, 30: 2.045229642,
}

AGGREGATE_METRICS = (
    "edep_MeV_per_primary", "edep_ionizing_MeV_per_primary",
    "niel_diagnostic_MeV_per_primary", "niel_transport_MeV_per_primary",
    "tid_Gy", "ddd_diagnostic_MeV_g", "ddd_transport_MeV_g",
    "dpa_min", "dpa_central", "dpa_max",
    "pka_per_primary", "dpa_explicit_pka_central",
)


def _t95(sample_count: int) -> float:
    if sample_count in T95:
        return T95[sample_count]
    if sample_count < 2:
        return float("nan")
    eligible = [n for n in T95 if n <= sample_count]
    return T95[max(eligible)] if sample_count <= 30 else 1.959963985


def _energy_slug(energy: float) -> str:
    return f"{energy:g}".replace(".", "p").replace("-", "m") + "MeV"


def _validate_campaign(campaign: dict[str, Any], materials: dict[str, Any]) -> None:
    if campaign.get("status") == "blocked_pending_material_evidence":
        raise SystemExit("Кампания приостановлена: источники параметров материалов требуют проверки и выбора пользователем.")
    required = ("materials", "energies_MeV", "seeds", "events_per_seed",
                "fluence_cm-2", "absorber_thickness_nm", "physics_list",
                "production_cut_nm", "max_step_nm")
    missing = [key for key in required if key not in campaign]
    if missing:
        raise SystemExit("в кампании отсутствуют поля: " + ", ".join(missing))
    unknown = [name for name in campaign["materials"] if name not in materials]
    if unknown:
        raise SystemExit("неизвестные материалы кампании: " + ", ".join(unknown))
    if len(set(campaign["materials"])) != len(campaign["materials"]):
        raise SystemExit("список материалов содержит дубликаты")
    if len(set(int(value) for value in campaign["seeds"])) != len(campaign["seeds"]):
        raise SystemExit("seed должны быть независимыми уникальными числами")
    if any(float(value) <= 0 for value in campaign["energies_MeV"]):
        raise SystemExit("энергии должны быть положительными")
    for key in ("events_per_seed", "fluence_cm-2", "absorber_thickness_nm",
                "production_cut_nm", "max_step_nm"):
        if float(campaign[key]) <= 0:
            raise SystemExit(f"{key} должен быть положительным")


def _cases(campaign: dict[str, Any]) -> list[dict[str, Any]]:
    result = []
    for material in campaign["materials"]:
        for energy in campaign["energies_MeV"]:
            for replicate, seed in enumerate(campaign["seeds"], start=1):
                result.append({"material": str(material), "energy_MeV": float(energy),
                               "seed": int(seed), "replicate": replicate})
    return result


def _run_config(campaign: dict[str, Any], case: dict[str, Any], events: int,
                materials_path: Path) -> dict[str, Any]:
    material = case["material"]
    energy = float(case["energy_MeV"])
    seed = int(case["seed"])
    return {
        "schema_version": 1,
        "name": f"{campaign.get('name', 'perovskite_multiseed')}_{material}_{energy:g}MeV_seed{seed}",
        "materials_file": str(materials_path),
        "layers": [{"name": "absorber", "material": material,
                    "thickness_nm": float(campaign["absorber_thickness_nm"])}],
        "particle": {"name": str(campaign.get("particle", "proton")),
                     "energy_MeV": energy, "direction": [0, 0, 1]},
        "events": events,
        "physics_list": str(campaign["physics_list"]),
        "production_cut_nm": float(campaign["production_cut_nm"]),
        "max_step_nm": float(campaign["max_step_nm"]),
        "track_sample_events": 0,
        "depth_bins": int(campaign.get("depth_bins", 100)),
        # Main DPA and ranking use the scorer-native transport NIEL.  Calling
        # G4NIELCalculator again at every 1 nm step is a separate diagnostic,
        # is not part of that definition and can be disabled by the campaign.
        "diagnostic_niel": bool(campaign.get("diagnostic_niel", False)),
        "recoil_recording": bool(campaign.get("explicit_pka_diagnostic", True)),
        "damage_model": "nrt_displacement_estimate",
        "study_scope": "perovskite_material",
        "environment_mode": "van_allen_energy_grid",
        "angular_distribution": "normal",
        "evidence_status": "unreviewed",
        "reference_kind": "none",
        "metadata": {
            "campaign": campaign.get("name", "perovskite_multiseed"),
            "fluence_cm-2": float(campaign["fluence_cm-2"]),
            "seed": seed,
            "replicate": int(case["replicate"]),
            "coverglass_um": 0.0,
            "ranking_dpa_mode": "continuum NRT from transport NIEL",
            "explicit_pka_role": "diagnostic only",
        },
    }


def _completed(result_dir: Path, case: dict[str, Any], config: dict[str, Any]) -> bool:
    required = (result_dir / "manifest.json", result_dir / "layer_summary.csv")
    if not all(path.exists() for path in required):
        return False
    try:
        manifest = read_json(result_dir / "manifest.json")
    except (OSError, ValueError):
        return False
    layers = manifest.get("layers", [])
    return (
        int(manifest.get("seed", -1)) == int(case["seed"])
        and int(manifest.get("events", -1)) == int(config["events"])
        and str(manifest.get("particle")) == str(config["particle"]["name"])
        and math.isclose(float(manifest.get("energy_MeV", -1)), float(case["energy_MeV"]))
        and len(layers) == 1
        and str(layers[0].get("material")) == str(case["material"])
        and math.isclose(float(layers[0].get("thickness_nm", -1)),
                         float(config["layers"][0]["thickness_nm"]))
        and str(manifest.get("physics_list")) == str(config["physics_list"])
        and math.isclose(float(manifest.get("production_cut_nm", -1)),
                         float(config["production_cut_nm"]))
        and math.isclose(float(manifest.get("max_step_nm", -1)),
                         float(config["max_step_nm"]))
    )


def _archive_partial(result_dir: Path) -> Path | None:
    if not result_dir.exists() or not any(result_dir.iterdir()):
        return None
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    archived = result_dir.with_name(result_dir.name + ".partial-" + stamp)
    suffix = 1
    while archived.exists():
        archived = result_dir.with_name(result_dir.name + f".partial-{stamp}-{suffix}")
        suffix += 1
    result_dir.rename(archived)
    return archived


def _fluence_frame(result_dir: Path, fluence: float) -> pd.DataFrame:
    manifest = read_json(result_dir / "manifest.json")
    is_electron = manifest.get("particle") == "electron"
    summary = pd.read_csv(result_dir / "layer_summary.csv")
    events = max(int(manifest["events"]), 1)
    layer_meta = {str(item["name"]): item for item in manifest.get("layers", [])}
    rows = []
    for _, layer in summary.iterrows():
        name = str(layer["layer_name"])
        meta = layer_meta[name]
        areal_density = float(meta["density_g_cm3"]) * float(meta["thickness_nm"]) * 1e-7
        edep = float(layer["edep_MeV"]) / events
        ionizing = float(layer.get("edep_ionizing_MeV", layer["edep_MeV"])) / events
        diagnostic = float(layer.get("niel_diagnostic_MeV", 0.0)) / events
        transport = float(layer.get("niel_transport_MeV", 0.0)) / events
        rows.append({
            "run": manifest["name"], "particle": manifest["particle"],
            "energy_MeV": manifest["energy_MeV"], "layer_name": name,
            "fluence_cm-2": fluence, "areal_density_g_cm-2": areal_density,
            "edep_MeV_per_primary": edep,
            "edep_ionizing_MeV_per_primary": ionizing,
            "niel_diagnostic_MeV_per_primary": diagnostic,
            "niel_transport_MeV_per_primary": transport,
            "tid_Gy": ionizing * fluence * 1.602176634e-13 / (areal_density * 1e-3),
            "ddd_MeV_g": float("nan") if is_electron else diagnostic * fluence / areal_density,
            "ddd_transport_MeV_g": float("nan") if is_electron else transport * fluence / areal_density,
            "definition": ("Для электронов DDD не рассчитана: нет отдельной модели electron–nucleus NIEL; TID из Eion"
                           if is_electron else "TID из Eion; DDD из Geant4 NIEL; без PCE-интерпретации"),
        })
    return pd.DataFrame(rows)


def _replicate_row(result_dir: Path, case: dict[str, Any], fluence: float,
                   thresholds_path: Path) -> dict[str, Any]:
    manifest = read_json(result_dir / "manifest.json")
    summary = pd.read_csv(result_dir / "layer_summary.csv")
    absorber = summary[summary["layer_name"].astype(str) == "absorber"].iloc[0]
    events = max(int(manifest["events"]), 1)
    fluence_frame = _fluence_frame(result_dir, fluence)
    fluence_frame.to_csv(result_dir / "fluence_response.csv", index=False)
    dose = fluence_frame[fluence_frame["layer_name"].astype(str) == "absorber"].iloc[0]
    damage_frame = damage_for_result(result_dir, thresholds_path, [fluence])
    if manifest.get("particle") == "electron":
        # This project's electron displacement model is not established.
        # Retain the transport scorer, but never promote it to DPA/DDD.
        for column in ("dpa_min", "dpa_central", "dpa_max", "dpa_explicit_pka_min",
                       "dpa_explicit_pka_central", "dpa_explicit_pka_max"):
            damage_frame[column] = float("nan")
        damage_frame["status_ru"] = "недостаточно данных: электронная модель смещений не подтверждена"
        damage_frame["restriction_ru"] = "Электронный DPA не рассчитан; используйте TID как отдельную метрику воздействия."
    damage_frame.to_csv(result_dir / "damage.csv", index=False)
    damage = damage_frame[damage_frame["layer_name"].astype(str) == "absorber"].iloc[0]
    return {
        "material": case["material"], "particle": str(manifest.get("particle", "")), "energy_MeV": float(case["energy_MeV"]),
        "seed": int(case["seed"]), "replicate": int(case["replicate"]),
        "events": events, "fluence_cm-2": fluence,
        "physics_list": manifest.get("physics_list"),
        "production_cut_nm": manifest.get("production_cut_nm"),
        "max_step_nm": manifest.get("max_step_nm"),
        "run_dir": str(result_dir),
        "edep_MeV_per_primary": float(absorber["edep_MeV"]) / events,
        "edep_ionizing_MeV_per_primary": float(absorber.get("edep_ionizing_MeV", absorber["edep_MeV"])) / events,
        "niel_diagnostic_MeV_per_primary": float(absorber.get("niel_diagnostic_MeV", 0.0)) / events,
        "niel_transport_MeV_per_primary": float(absorber.get("niel_transport_MeV", 0.0)) / events,
        "tid_Gy": float(dose["tid_Gy"]),
        "ddd_diagnostic_MeV_g": float(dose["ddd_MeV_g"]),
        "ddd_transport_MeV_g": float(dose["ddd_transport_MeV_g"]),
        "pka_count": int(damage["pka_count"]) if pd.notna(damage.get("pka_count")) else float("nan"),
        "pka_per_primary": float(damage["pka_per_primary"]) if pd.notna(damage.get("pka_per_primary")) else float("nan"),
        "dpa_min": float(damage["dpa_min"]) if pd.notna(damage.get("dpa_min")) else float("nan"),
        "dpa_central": float(damage["dpa_central"]) if pd.notna(damage.get("dpa_central")) else float("nan"),
        "dpa_max": float(damage["dpa_max"]) if pd.notna(damage.get("dpa_max")) else float("nan"),
        "dpa_explicit_pka_central": (float(damage["dpa_explicit_pka_central"])
                                      if pd.notna(damage.get("dpa_explicit_pka_central")) else float("nan")),
        "dpa_status_ru": str(damage.get("status_ru", "")),
        "dpa_calculation_mode": str(damage.get("dpa_calculation_mode", "")),
    }


def aggregate_replicates(replicates: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for (material, energy), group in replicates.groupby(["material", "energy_MeV"], sort=False):
        item: dict[str, Any] = {
            "material": material, "energy_MeV": float(energy),
            "particle": str(group["particle"].iloc[0]) if "particle" in group else "proton",
            "seed_count": int(group["seed"].nunique()),
            "events_per_seed": int(group["events"].iloc[0]),
            "total_events": int(group["events"].sum()),
            "fluence_cm-2": float(group["fluence_cm-2"].iloc[0]),
            "physics_list": str(group["physics_list"].iloc[0]),
            "production_cut_nm": float(group["production_cut_nm"].iloc[0]),
            "max_step_nm": float(group["max_step_nm"].iloc[0]),
            "dpa_calculation_mode": str(group["dpa_calculation_mode"].iloc[0]),
            "dpa_status_ru": str(group["dpa_status_ru"].iloc[0]),
        }
        for metric in AGGREGATE_METRICS:
            values = pd.to_numeric(group[metric], errors="coerce").dropna()
            count = int(len(values))
            mean = float(values.mean()) if count else float("nan")
            sd = float(values.std(ddof=1)) if count >= 2 else float("nan")
            se = sd / math.sqrt(count) if count >= 2 else float("nan")
            half = _t95(count) * se if count >= 2 else float("nan")
            item[metric + "_mean"] = mean
            item[metric + "_seed_sd"] = sd
            item[metric + "_seed_se"] = se
            item[metric + "_ci95_low"] = max(0.0, mean - half) if math.isfinite(half) else float("nan")
            item[metric + "_ci95_high"] = mean + half if math.isfinite(half) else float("nan")
        item["dpa_complete"] = not str(item["dpa_status_ru"]).lower().startswith(("непол", "недостат"))
        rows.append(item)
    return pd.DataFrame(rows)


def _rank_intervals(frame: pd.DataFrame, metric: str, *, dpa: bool = False) -> pd.DataFrame:
    prepared = []
    for _, row in frame.iterrows():
        center = float(row[metric + "_mean"])
        low = float(row[metric + "_ci95_low"])
        high = float(row[metric + "_ci95_high"])
        if not math.isfinite(low):
            low = center
        if not math.isfinite(high):
            high = center
        if dpa:
            low = min(low, float(row["dpa_min_mean"]))
            high = max(high, float(row["dpa_max_mean"]))
        prepared.append((str(row["material"]), center, low, high))
    output = []
    ordered = sorted(prepared, key=lambda item: item[1])
    central_rank = {material: rank for rank, (material, *_rest) in enumerate(ordered, start=1)}
    for material, center, low, high in prepared:
        better_certain = sum(1 for other, _c, _l, other_high in prepared
                             if other != material and other_high < low)
        better_possible = sum(1 for other, _c, other_low, _h in prepared
                              if other != material and other_low < high)
        output.append({"material": material, "value_mean": center,
                       "effective_interval_low": low, "effective_interval_high": high,
                       "central_rank": central_rank[material],
                       "rank_min": 1 + better_certain, "rank_max": 1 + better_possible})
    return pd.DataFrame(output)


def build_rankings(aggregate: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if "particle" in aggregate and aggregate["particle"].nunique() > 1:
        raise ValueError("Нельзя объединять разные частицы в одном рейтинге кампании")
    definitions = (
        ("dpa_central", "Континуальная NRT-DPA", True),
        ("niel_transport_MeV_per_primary", "Transport NIEL", False),
        ("ddd_transport_MeV_g", "Transport DDD", False),
        ("tid_Gy", "TID", False),
    )
    for energy, energy_frame in aggregate.groupby("energy_MeV", sort=True):
        for metric, label, is_dpa in definitions:
            active = energy_frame.copy()
            if is_dpa:
                active = active[active["dpa_complete"].astype(bool)]
            if "particle" in active and metric != "tid_Gy":
                active = active[active["particle"] != "electron"]
            active = active[pd.to_numeric(active[metric + "_mean"], errors="coerce").notna()]
            enough = len(active) >= 2 and (active["seed_count"] >= 2).all()
            ranked = _rank_intervals(active, metric, dpa=is_dpa) if enough else pd.DataFrame()
            by_material = {str(row["material"]): row for _, row in ranked.iterrows()}
            for _, source in energy_frame.iterrows():
                material = str(source["material"])
                if material not in by_material:
                    rows.append({"energy_MeV": float(energy), "metric": metric,
                                 "metric_label_ru": label, "material": material,
                                 "value_mean": source.get(metric + "_mean"),
                                 "effective_interval_low": float("nan"),
                                 "effective_interval_high": float("nan"),
                                 "central_rank": float("nan"), "rank_min": float("nan"),
                                 "rank_max": float("nan"),
                                 "status_ru": ("исключён: нет подтверждённой модели электронных смещений" if source.get("particle") == "electron" and metric != "tid_Gy"
                                               else "исключён: нет полной оценки DPA или недостаточно сопоставимых повторов/материалов")})
                    continue
                record = dict(by_material[material])
                record.update({"energy_MeV": float(energy), "metric": metric,
                               "metric_label_ru": label,
                               "status_ru": "место неопределённо в указанном диапазоне"
                               if int(record["rank_min"]) != int(record["rank_max"])
                               else "место различимо по интервалам"})
                rows.append(record)
    return pd.DataFrame(rows)


def _render_report(output_root: Path, campaign: dict[str, Any], aggregate: pd.DataFrame,
                   rankings: pd.DataFrame) -> None:
    dpa = rankings[rankings["metric"] == "dpa_central"].copy()
    dpa = dpa.rename(columns={
        "energy_MeV": "Энергия, МэВ", "material": "Материал",
        "value_mean": "DPA, среднее", "effective_interval_low": "Нижняя граница",
        "effective_interval_high": "Верхняя граница", "central_rank": "Место по среднему",
        "rank_min": "Место от", "rank_max": "Место до", "status_ru": "Статус",
    })
    niel = rankings[rankings["metric"] == "niel_transport_MeV_per_primary"].copy()
    niel = niel.rename(columns={
        "energy_MeV": "Энергия, МэВ", "material": "Материал",
        "value_mean": "Transport NIEL, МэВ/primary",
        "effective_interval_low": "95% CI, низ", "effective_interval_high": "95% CI, верх",
        "central_rank": "Место по среднему", "rank_min": "Место от",
        "rank_max": "Место до", "status_ru": "Статус",
    })
    dpa_columns = [column for column in ("Энергия, МэВ", "Материал", "DPA, среднее",
                   "Нижняя граница", "Верхняя граница", "Место по среднему",
                   "Место от", "Место до", "Статус") if column in dpa]
    niel_columns = [column for column in ("Энергия, МэВ", "Материал",
                    "Transport NIEL, МэВ/primary", "95% CI, низ", "95% CI, верх",
                    "Место по среднему", "Место от", "Место до", "Статус") if column in niel]
    expected = len(campaign["materials"]) * len(campaign["energies_MeV"]) * len(campaign["seeds"])
    report = f"""<!doctype html><html lang='ru'><meta charset='utf-8'>
<title>Межseed-сравнение перовскитов</title><style>
body{{font:16px/1.5 system-ui;max-width:1500px;margin:30px auto;padding:0 22px;color:#172333}}
table{{border-collapse:collapse;width:100%;font-size:13px;margin:14px 0 28px}}th,td{{border:1px solid #c7d2dc;padding:7px;vertical-align:top}}th{{background:#e9f1f7}}
.note{{background:#fff4cc;border-left:5px solid #d59a00;padding:14px}}code{{background:#edf2f6;padding:2px 5px}}a{{color:#075fbd}}</style><body>
<h1>Сравнение перовскитов: независимые seed</h1>
<p><b>Протокол:</b> {html.escape(str(campaign.get('particle', 'proton')))}, энергии {html.escape(str(campaign['energies_MeV']))} МэВ; поглотитель {float(campaign['absorber_thickness_nm']):g} нм без coverglass; флюенс {float(campaign['fluence_cm-2']):.3g} см⁻²; {int(campaign['events_per_seed']):,} событий × {len(campaign['seeds'])} seed; <code>{html.escape(str(campaign['physics_list']))}</code>; cut/step {float(campaign['production_cut_nm']):g}/{float(campaign['max_step_nm']):g} нм. Основной scorer — transport NIEL; дополнительный G4NIELCalculator: {'включён' if campaign.get('diagnostic_niel', False) else 'отключён, так как не участвует в DPA и существенно дублирует расчёт на каждом шаге'}.</p>
<p class='note'><b>Как читать сравнение.</b> Когда доступны подходящие пороги E<sub>d</sub>, DPA — континуальная NRT-оценка из transport NIEL; её интервал объединяет межseed 95% t-интервал и заданный диапазон порогов. Материалы без порогов не получают DPA. Для электронов DPA и DDD не рассчитываются без отдельной модели смещений; transport NIEL сохраняется лишь как сырой scorer. Места присваиваются только при наличии хотя бы двух материалов с повторными seed. Меньшее значение не гарантирует лучшее сохранение PCE.</p>
<h2>Основной рейтинг: континуальная NRT-DPA</h2>{dpa[dpa_columns].to_html(index=False, escape=True, float_format=lambda x: f'{x:.6g}')}
<h2>Контрольный рейтинг: transport NIEL</h2>{niel[niel_columns].to_html(index=False, escape=True, float_format=lambda x: f'{x:.6g}')}
<h2>Файлы аудита</h2><ul><li><a href='replicates.csv'>replicates.csv</a> — все отдельные seed и PKA-диагностика;</li><li><a href='aggregate.csv'>aggregate.csv</a> — среднее, межseed SD, SE и 95% t-интервал;</li><li><a href='rankings.csv'>rankings.csv</a> — отдельные рейтинги DPA, NIEL, DDD и TID;</li><li><a href='campaign_manifest.json'>campaign_manifest.json</a> — условия и перечень запусков.</li></ul>
<p>Ожидаемый объём полной серии: {expected} запусков. DPA — оценка первичных смещений, не число стабильных дефектов после рекомбинации или self-healing.</p></body></html>"""
    (output_root / "report-ru.html").write_text(report, encoding="utf-8")


def run_campaign(
    args: argparse.Namespace,
    *,
    root: Path,
    summarise_result: Callable[[Path], Path],
    enrich_manifest: Callable[[Path, Path, Path], None],
    geant4_environment: Callable[[], dict[str, str]],
) -> int:
    campaign_path = Path(args.campaign).resolve()
    campaign = read_json(campaign_path)
    materials_path = Path(campaign.get("materials_file", root / "config/materials/materials.json")).resolve()
    materials = read_json(materials_path)["materials"]
    _validate_campaign(campaign, materials)
    events = int(args.events if args.events is not None else campaign["events_per_seed"])
    if events <= 0:
        raise SystemExit("число событий должно быть положительным")
    if not 1 <= int(args.threads) <= 6:
        raise SystemExit("число Geant4 worker threads должно быть от 1 до 6")
    binary = Path(args.binary).resolve()
    if not args.dry_run and not binary.exists():
        raise SystemExit(f"не найден Geant4 executable: {binary}")
    output_root = Path(args.output).resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    config_root = output_root / "configs"
    config_root.mkdir(exist_ok=True)
    thresholds_path = Path(campaign.get("thresholds_file", root / "data/reference/threshold_displacement_energies.json")).resolve()
    all_cases = _cases(campaign)
    cases = all_cases[:int(args.max_runs)] if args.max_runs else all_cases
    progress_path = output_root / "campaign_progress.json"
    completed = 0
    failures: list[dict[str, Any]] = []
    replicate_rows: list[dict[str, Any]] = []
    manifest_runs: list[dict[str, Any]] = []

    def progress(stage: str, current: dict[str, Any] | None = None) -> None:
        write_json(progress_path, {
            "stage_ru": stage, "completed_runs": completed, "total_runs": len(cases),
            "percent": 100.0 * completed / max(len(cases), 1), "current": current,
            "events_per_run": events, "seeds": [int(value) for value in campaign["seeds"]],
            "physics_lists": [campaign["physics_list"]], "failed_runs": failures,
        })

    progress("подготовка")
    for index, case in enumerate(cases, start=1):
        energy_slug = _energy_slug(float(case["energy_MeV"]))
        relative = Path(str(case["material"])) / energy_slug / f"seed{int(case['seed'])}"
        result_dir = output_root / "runs" / relative
        config_path = config_root / str(case["material"]) / energy_slug / f"seed{int(case['seed'])}.json"
        config = _run_config(campaign, case, events, materials_path)
        write_json(config_path, config)
        current = {**case, "index": index, "run_dir": str(result_dir)}
        if args.dry_run:
            manifest_runs.append({**current, "status": "planned", "config": str(config_path)})
            completed += 1
            progress("созданы конфигурации", current)
            continue
        if _completed(result_dir, case, config):
            status = "reused"
            print(f"[{index}/{len(cases)}] уже готово: {case['material']} {case['energy_MeV']:g} MeV seed={case['seed']}", flush=True)
        else:
            archived = _archive_partial(result_dir)
            if archived:
                print(f"незавершённый каталог сохранён: {archived}", flush=True)
            result_dir.parent.mkdir(parents=True, exist_ok=True)
            progress("Geant4: события", current)
            print(f"[{index}/{len(cases)}] Geant4 {case['material']}, E={case['energy_MeV']:g} MeV, seed={case['seed']}", flush=True)
            try:
                with (result_dir.parent / (result_dir.name + ".geant4.log")).open("w", encoding="utf-8") as log:
                    subprocess.run([
                        str(binary), "--config", str(config_path), "--output", str(result_dir),
                        "--threads", str(args.threads), "--seed", str(case["seed"]),
                    ], check=True, env=geant4_environment(), stdout=log, stderr=subprocess.STDOUT)
                summarise_result(result_dir)
                enrich_manifest(result_dir, config_path, binary)
                shutil.copy2(config_path, result_dir / "run.json")
                status = "completed"
            except (OSError, subprocess.CalledProcessError, ValueError) as error:
                failure = {**current, "error": str(error)}
                failures.append(failure)
                progress("ошибка запуска", current)
                write_json(output_root / "campaign_manifest.json", {
                    "campaign": campaign, "campaign_file": str(campaign_path),
                    "planned_runs": len(all_cases), "selected_runs": len(cases),
                    "runs": manifest_runs, "failures": failures, "status": "failed",
                })
                raise SystemExit(f"кампания остановлена на {case}: {error}") from error
        # Post-processing is deliberately repeatable, including for reused runs.
        replicate_rows.append(_replicate_row(result_dir, case, float(campaign["fluence_cm-2"]), thresholds_path))
        manifest_runs.append({**current, "status": status, "config": str(config_path)})
        completed += 1
        progress("агрегация завершённого seed", current)
        pd.DataFrame(replicate_rows).to_csv(output_root / "replicates.csv", index=False)

    if args.dry_run:
        write_json(output_root / "campaign_manifest.json", {
            "campaign": campaign, "campaign_file": str(campaign_path),
            "planned_runs": len(all_cases), "selected_runs": len(cases),
            "runs": manifest_runs, "status": "dry_run",
        })
        progress("конфигурации готовы")
        print(f"создано конфигураций: {len(cases)}; каталог: {output_root}")
        return 0

    replicates = pd.DataFrame(replicate_rows)
    aggregate = aggregate_replicates(replicates)
    rankings = build_rankings(aggregate)
    replicates.to_csv(output_root / "replicates.csv", index=False)
    aggregate.to_csv(output_root / "aggregate.csv", index=False)
    rankings.to_csv(output_root / "rankings.csv", index=False)
    _render_report(output_root, {**campaign, "events_per_seed": events}, aggregate, rankings)
    write_json(output_root / "campaign_manifest.json", {
        "campaign": {**campaign, "events_per_seed": events},
        "campaign_file": str(campaign_path), "planned_runs": len(all_cases),
        "selected_runs": len(cases), "runs": manifest_runs, "failures": failures,
        "status": "completed", "completed_utc": datetime.now(timezone.utc).isoformat(),
        "outputs": ["replicates.csv", "aggregate.csv", "rankings.csv", "report-ru.html"],
    })
    progress("готово")
    print(f"готово: {output_root / 'report-ru.html'}")
    return 0
