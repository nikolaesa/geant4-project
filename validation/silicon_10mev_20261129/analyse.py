"""Generate an evidence-linked report once all isolated tests have completed."""
import csv
import re
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def reference_values(name):
    html = (HERE / name).read_text(encoding="utf-8")
    matches = re.findall(r'<tr><td align="right">([^<]+)</td><td align="right">([^<]+)</td>', html)
    return {float(e): float(v) for e, v in matches}


def main():
    base = rows("baseline_summary.csv")
    mc = rows("coulomb_samples.csv")
    quad = rows("coulomb_quadrature.csv")
    ref = reference_values("srniel_only_coulomb_21eV.html")
    total = reference_values("srniel_total_21eV.html")
    checks = rows("numerical_checks_summary.csv")
    nuclear = rows("nuclear_stopping_convergence.csv")
    energies = [0.1, 0.99, 1.0, 1.01, 10.0]
    assert len(base) == 15 and len(mc) == 45 and len(quad) == 45
    assert len(checks) == 7
    assert len(nuclear) == 15
    assert all(e in ref for e in energies)
    result = HERE / "report_ru.md"
    if result.exists():
        raise RuntimeError(f"Refusing to overwrite {result}")
    lines = [
        "# Контроль протонного NIEL на кремнии: результаты", "",
        "Это отдельная серия, не изменяющая и не включающая данные перовскитов.", "",
        "## 1. Сопоставимая величина: кулоновская часть", "",
        "Материал Si, протон, порог E_d = 21 эВ. Столбец «Отличие» показывает разницу "
        "интегрирования сечения Geant4 от внешнего SR-NIEL; обе модели родственные, "
        "поэтому это проверка согласованности, а не независимая экспериментальная валидация.", "",
        "| Энергия, МэВ | SR-NIEL, МэВ·см²/г | Geant4-сечение + Lindhard, интеграл | Отличие | MC: среднее 3 seed |",
        "|---:|---:|---:|---:|---:|",
    ]
    for e in energies:
        q = next(float(x["niel_coulomb_MeV_cm2_g"]) for x in quad
                 if float(x["energy_MeV"]) == e and float(x["threshold_eV"]) == 21 and int(x["bins"]) == 8192)
        ms = [float(x["niel_coulomb_MeV_cm2_g"]) for x in mc
              if float(x["energy_MeV"]) == e and float(x["threshold_eV"]) == 21]
        lines.append(f"| {e:g} | {ref[e]:.7g} | {q:.7g} | {(q/ref[e]-1)*100:+.2f}% | {statistics.mean(ms):.7g} |")
    lines += ["", "MC: три seed по 2 млн условных выборок отдачи выше порога. "
              "Таблица интеграла — 8192 интервала; 512 и 2048 находятся в CSV. "
              "Величина не содержит ядерных реакций и не является пролётом в геометрии. "
              "Сравнение с полной величиной Summers ниже не является проверкой только кулоновского вклада.", "",
              "ECSS, таблица 9: табличная модель Summers при 1 МэВ — 0,0638; "
              "при 10 МэВ — 0,00789 МэВ·см²/г (E_d = 21 эВ).", "",
              f"В отдельном запросе SR-NIEL при 10 МэВ получается Coulomb {ref[10.]:.7g}, "
              f"а Coulomb + hadronic {total[10.]:.7g} МэВ·см²/г. Это результаты данной "
              "конкретной версии и конфигурации SR-NIEL; физические модели источников различаются.", "",
              "## 2. Контроль существующего приложения", "",
              "Три seed по 5000 протонов на каждую точку. Пластина: 50 нм при 0,1 МэВ; "
              "500 нм при остальных энергиях; Si 2,33 г/см³; шаг 10 нм; cut 1 нм. "
              "Числа ниже — текущая энергия Geant4 на частицу, делённая на поверхностную "
              "плотность. **Это не тождественно пороговому NIEL из первой таблицы.**", "",
              "| Энергия, МэВ | Первичный transport, среднее 3 seed | Все треки, среднее 3 seed | Первичный diagnostic, среднее 3 seed |",
              "|---:|---:|---:|---:|"]
    for e in energies:
        b = [x for x in base if float(x["energy_MeV"]) == e]
        assert len(b) == 3
        primary = statistics.mean(float(x["primary_transport_mean_MeV_cm2_g_nominal"]) for x in b)
        all_tracks = statistics.mean(float(x["all_tracks_transport_mean_MeV_cm2_g_nominal"]) for x in b)
        diag = statistics.mean(float(x["primary_diagnostic_mean_MeV_cm2_g_nominal"]) for x in b)
        lines.append(f"| {e:g} | {primary:.7g} | {all_tracks:.7g} | {diag:.7g} |")
    lines += ["", "Исходные отдельные результаты, ошибки и семена — `baseline_summary.csv`, "
              "конфигурации и журналы — `baseline_runs_configured/`. Неопределённость "
              "редких вторичных событий при таком числе частиц может быть большой; нулевое "
              "наблюдение не означает нулевой физический вклад.", "",
              "Для контекста: NIST PSTAR для Si даёт ядерную тормозную способность "
              "0,9262 при 0,1 МэВ, 0,1385 при 1 МэВ и 0,01798 при 10 МэВ "
              "в МэВ·см²/г. Она не равна пороговому NIEL; PSTAR и ICRU49 используют "
              "родственные исходные модели. В слое конечной толщины энергия изменяется, "
              "поэтому сравнение с таблицей при начальной энергии приблизительное. "
              "Локальная исходная таблица — `../../data/reference/raw/nist_pstar_Si.html`.", "",
              "### Сравнение кулоновского сечения и NIST PSTAR по nuclear stopping", "",
              "Здесь интегрируется вся энергия отдачи без порога и без Lindhard, поэтому "
              "это nuclear stopping, не NIEL. Нижняя граница интегрирования "
              "численно стремится к нулю; таблица показывает 0,00001 эВ. "
              "Обе модели имеют общую физическую основу, это не независимые измерения.", "",
              "| Энергия, МэВ | PSTAR | Geant4-сечение | Отличие |", "|---:|---:|---:|---:|"]
    for e, nist in [(0.1, .9262), (1., .1385), (10., .01798)]:
        n = next(float(x["nuclear_stopping_MeV_cm2_g"]) for x in nuclear
                 if float(x["energy_MeV"]) == e and float(x["integration_lower_eV"]) == .00001)
        lines.append(f"| {e:g} | {nist:.7g} | {n:.7g} | {(n/nist-1)*100:+.2f}% |")
    lines += ["", "Другие нижние границы интегрирования сохранены в "
              "`nuclear_stopping_convergence.csv`. Единицы — МэВ·см²/г.", "",
              "### Дополнительный контроль шага и повторного seed", "",
              "2000 частиц, один фиксированный seed, 500 нм Si, cut 1 нм. Изменение шага "
              "также меняет последовательность случайных событий; это не полноценная "
              "оценка систематической погрешности.", "",
              "| Проверка | Энергия, МэВ | Шаг, нм | Первичный transport | Все треки |", "|---|---:|---:|---:|---:|"]
    for c in checks:
        lines.append(f"| {c['case']} | {float(c['energy_MeV']):g} | {float(c['max_step_nm']):g} | "
                     f"{float(c['primary_transport_nominal_MeV_cm2_g']):.7g} | "
                     f"{float(c['all_transport_nominal_MeV_cm2_g']):.7g} |")
    lines += ["", "Исходные файлы этих тестов находятся в `numerical_check_runs/`; "
              "`numerical_checks_summary.csv` содержит настройки и результаты.", "",
              "## 3. Чувствительность к E_d в кулоновском контрольном расчёте", "",
              "| Порог Si, эВ | 1 МэВ, интеграл | 10 МэВ, интеграл |", "|---:|---:|---:|"]
    for ed in [15., 21., 25.]:
        q = [next(float(x["niel_coulomb_MeV_cm2_g"]) for x in quad
                  if float(x["energy_MeV"]) == e and float(x["threshold_eV"]) == ed and int(x["bins"]) == 8192)
             for e in [1., 10.]]
        lines.append(f"| {ed:g} | {q[0]:.7g} | {q[1]:.7g} |")
    lines += ["", "E_d = 15 и 25 эВ — тест чувствительности кремния, не параметры перовскитов.", "",
              "## 4. Что это доказывает и чего не доказывает", "",
              "* В рабочей программе исходный непрерывный ядерный stopping ICRU49 "
              "имеет предел 1 МэВ. Первичный показатель выше этого предела не является полным NIEL; "
              "частицы 1,01 МэВ могут затормозиться ниже порога внутри пластины.",
              "* Кулоновское сечение Geant4 вместе с явно заданным порогом и моделью "
              "распределения энергии даёт проверяемый ненулевой кандидат на 10 МэВ. "
              "Это не исправление рабочей программы и не тест полного транспорта.",
              "* Остаток между кулоновским расчётом и полной табличной моделью нельзя "
              "автоматически приписывать ядерным реакциям: модели и приближения различаются.",
              "* Не установлены применимые к перовскитам пороги смещения, каскадная "
              "физика и связь с КПД. Этот контроль не валидирует рейтинги материалов.", "",
              "Источники, команды и ограничения: `README.md`; исходные внешние данные: "
              "`srniel_only_coulomb_21eV.html`, `reference.csv`.\n"]
    result.write_text("\n".join(lines), encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
