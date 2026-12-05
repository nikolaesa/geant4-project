"""Build a concise evidence report from completed isolated Si controls."""
import json
import math
from pathlib import Path
import statistics

HERE = Path(__file__).resolve().parent
RUNS = HERE / "hybrid_validation_runs"
ANALOG = HERE / "single_scattering_runs"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def layer(label):
    obj = read(RUNS / label / "silicon_niel.json")
    return obj["layers"][0]


def main():
    destination = HERE / "hybrid_validation_report_ru.md"
    if destination.exists():
        raise FileExistsError(destination)
    if (RUNS / "e10_seed31001/transport_nt_outcomes.csv").read_bytes() != (RUNS / "e10_legacy_same_seed/transport_nt_outcomes.csv").read_bytes():
        raise AssertionError("Opt-in scorer changed Geant4 outcomes")
    if (RUNS / "e10_seed31001/transport_nt_layer_summary.csv").read_bytes() != (RUNS / "e10_legacy_same_seed/transport_nt_layer_summary.csv").read_bytes():
        raise AssertionError("Opt-in scorer changed legacy Geant4 scores")
    if (RUNS / "e10_seed31001/transport_nt_silicon_niel.csv").read_bytes() != (RUNS / "e10_repeat_same_seed/transport_nt_silicon_niel.csv").read_bytes():
        raise AssertionError("Fixed-seed repeat differs")
    invalid = layer("e005_outside_domain")
    assert not invalid["energy_coverage_complete"] and invalid["combined_effective_MeV_cm2_g"] is None
    labels = ["si10_50k_seed65011", "si10_100k_seed65012", "si10_100k_seed65013"]
    analog = [read(ANALOG / label / "result.json") for label in labels]
    count = sum(x["events"] for x in analog)
    mcmean = sum(x["events"]*x["coulomb_damage_MeV_cm2_g"] for x in analog)/count
    mcse = math.sqrt(sum((x["events"]*x["standard_error_MeV_cm2_g"])**2 for x in analog))/count
    ui = read(HERE / "ui_http_sandbox/http_validation.json")
    browser = read(HERE / "ui_browser_acceptance/browser_validation.json")
    assert ui["status"] == "готово" and ui["ranking"] is None and ui["legacy_ddd"] is None
    assert "Контроль Si: отдельная оценка NIEL" in browser["result_text"]
    lines = [
        "# Проверка нового режима NIEL для кремния", "",
        "Все тесты и файлы изолированы от прежних результатов перовскитов. "
        "Новый режим не перенастраивает физику переноса и не изменяет старые значения Edep/transport.", "",
        "## Полный Geant4-транспорт: сравнение с SR-NIEL", "",
        "Первичный протон, чистый Si, E_d = 21 эВ. Табличный SR-NIEL относится к входной энергии, "
        "а новая величина интегрирует отклик вдоль моделируемой траектории. При конечной толщине "
        "разница включает изменение энергии. Единицы — МэВ·см²/г.", "",
        "| Энергия, МэВ | Толщина, нм | Кулоновская оценка Geant4 | SR-NIEL Coulomb | Разница |",
        "|---:|---:|---:|---:|---:|",
    ]
    for label, energy, thickness, reference in [
        ("e0p1_thin5nm_seed31011", .1, 5, .4798),
        ("e1_thin50nm_seed31011", 1., 50, .063442),
        ("e10_seed31001", 10., 500, .0070895),
    ]:
        value = layer(label)["coulomb_effective_MeV_cm2_g"]
        lines.append(f"| {energy:g} | {thickness:g} | {value:.8g} | {reference:.8g} | {(value/reference-1)*100:+.2f}% |")
    ten = layer("e10_seed31001")
    lines += ["", f"Для 10 МэВ, 500 нм: кулоновская часть {ten['coulomb_effective_MeV_cm2_g']:.8g}; "
              f"адронный табличный вклад {ten['hadronic_reference_effective_MeV_cm2_g']:.8g}; "
              f"сумма {ten['combined_effective_MeV_cm2_g']:.8g}. "
              "Сумма SR-NIEL для тех же начальных условий — 0,0094037. Это сравнение "
              "частично круговое: адронная часть нового режима взята из SR-NIEL. "
              "Оценка не является прямым счётом адронных взаимодействий Geant4.", "",
              "Другая публикация, ECSS Table 9 по Summers, даёт 0,00789 МэВ·см²/г при 10 МэВ; "
              "различия моделей существенны и они не покрываются статистической ошибкой прогона.", "",
              "## Отдельный аналоговый Монте-Карло: только кулоновское рассеяние", "",
              "В отдельной программе выключены пересекающиеся процессы для протона и включён "
              "`G4IonCoulombScatteringModel`; энергия каждой отдачи выше 21 эВ взвешена по "
              "Линдхарду. Это отдельная физическая конфигурация, а не пользовательский physics list. "
              "Предполагается локальное поглощение энергии отдачи; ядерный вклад не включён.", "",
              "| Энергия, МэВ | Пластина, нм | Событий | Значение | Стандартная ошибка |",
              "|---:|---:|---:|---:|---:|"]
    for row in analog:
        lines.append(f"| 10 | 5000 | {row['events']} | {row['coulomb_damage_MeV_cm2_g']:.6g} | {row['standard_error_MeV_cm2_g']:.3g} |")
    one = read(ANALOG / "si1_50k_seed65021/result.json")
    lines.append(f"| 1 | 500 | {one['events']} | {one['coulomb_damage_MeV_cm2_g']:.6g} | {one['standard_error_MeV_cm2_g']:.3g} |")
    lines += ["", f"Три независимых seed при 10 МэВ, всего {count} первичных протонов: "
              f"{mcmean:.6g} ± {mcse:.2g} МэВ·см²/г (стандартная статистическая ошибка). "
              "Кулоновский интеграл при строго 10 МэВ: 0,00714566 МэВ·см²/г. "
              "В 5-мкм пластине протоны теряют часть энергии, а редкие большие передачи "
              "создают тяжёлый хвост; ошибка выборки не гарантирует отсутствие систематики.", "",
              "## Реальные ядерные отдачи Geant4 — отдельная диагностика", "",
              "В отдельной Si-пластине 50 мкм при 10 МэВ и 100 000 протонах записаны "
              "21 ядро отдачи Si от `hadElastic` и 21 от `protonInelastic` первичного "
              "протона; также сохранены 2 ядра от `CoulombScat`. Исходные события и "
              "сводка — `hadronic_process_control/`. Это зарегистрированные кинетические "
              "энергии отдач до учёта их ионизационных потерь, а не полный адронный NIEL. "
              "Они не складываются с адронной таблицей SR-NIEL и не заменяют её. "
              "В этой толстой мишени часть первичных траекторий вышла за нижнюю границу "
              "модели, поэтому полная гибридная сумма корректно возвращена как `null`.", "",
              "## Проверки интеграции", "",
              "- Три seed на каждую энергию 0,1 / 1 / 10 МэВ по 3000 частиц; "
              "дополнительные тонкие Si-мишени 5 и 50 нм — в `hybrid_validation_runs/`.",
              "- С тем же seed запуск с новым счётчиком и без него дал побайтно одинаковые "
              "исходы и старый `layer_summary`; повтор нового режима идентичен.",
              "- Шаг 1, 10 и 50 нм при 10 МэВ проверен на тех же номинальных условиях; "
              "есть также двухпоточный прогон.",
              "- При выходе ниже 0,05 МэВ сумма и её DDD становятся `null`, а длина "
              "неподдержанной части пути сохраняется.",
              "- Обычный локальный веб-сервер и реальный Firefox запустили отдельные "
              "прогоны по 100 000 частиц. Видны отдельные компоненты; старая DDD скрыта; "
              "рейтинг перовскитов для кремния не строится. Сервер и история при проверке были изолированы.",
              "- Изменение шага, статистику семян и согласие с родственной моделью нельзя "
              "расценивать как экспериментальную валидацию абсолютной физической точности.", "",
              "Исходные внешние страницы SR-NIEL и сгенерированная таблица сохраняют режим, "
              "порог и контрольные суммы; подробности — `README.md` и основной файл "
              "`../../docs/silicon_niel_mode_ru.md`.\n"]
    destination.write_text("\n".join(lines), encoding="utf-8")
    print(destination)


if __name__ == "__main__":
    main()
