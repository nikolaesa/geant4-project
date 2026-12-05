# Независимая проверка Geant4 на кремнии: протоны

Эта папка отделена от `results/` и истории перовскитов. Старые результаты не изменяются.

## Опубликованные ориентиры

Таблица 9, ECSS-E-HB-10-12A / CEN-CLC/TR 17603-10-12:2021, стр. 67:
для Si и протонов по Summers при пороге смещения 21 эВ: 1 МэВ — 0,0638,
10 МэВ — 0,00789 МэВ·см²/г. Для 10 МэВ другая модель Akkerman даёт 0,00962;
в таблице её порог не указан. Источник:
https://www.physicsnorm.com/NewSamples/AENOR/118318166/UNE-CEN-CLC-TR-17603-10-12-2021-2.pdf

NASA также приводит 0,007885 МэВ·см²/г при 10 МэВ:
https://ntrs.nasa.gov/api/citations/20050206360/downloads/20050206360.pdf

Для сопоставимого кулоновского вклада сделан отдельный запрос к калькулятору
SR-NIEL (версия 11.1, 12.05.2026): протон, Si, E_d = 21 эВ, Only Coulomb,
диапазон 0,1–10 МэВ, дополнительные точки 0,99; 1; 1,01; 10 МэВ. Его
исходный ответ сохранён в `srniel_only_coulomb_21eV.html`; исходная страница:
https://www.sr-niel.asi.it/Simulation/334589niel_p.html
(временные результаты на сайте могут удаляться). Калькулятор:
https://www.sr-niel.asi.it/index.php/sr-niel-web-calculators/niel-calculator-for-electrons-protons-and-ions/protons-ions-niel-calculator

Они рассчитаны для энергии, переданной на смещения, с заданными физическими
предположениями. Деление нашей deposited energy на массу на единицу площади —
только диагностический показатель в тех же единицах, не тождественный
табличному пороговому NIEL. Совпадение само по себе не является валидацией.

## Контроль исходной конфигурации

`run_baseline.py` запускает текущий бинарник Geant4, пластины Si, три seed,
0,1/0,99/1/1,01/10 МэВ. Вблизи 1 МэВ отслеживается ограничение ICRU49.
Сохраняются полный журнал, конфигурация, выходы и сводка. Последнюю величину
нормируем на число частиц и номинальную поверхностную плотность; не называем
её подтверждённым табличным NIEL. Полная и первичная доли указаны отдельно.

Выполнение: `.mamba/env/bin/python validation/silicon_10mev_20261129/run_baseline.py`.
Повторный запуск в те же папки запрещён, чтобы не потерять данные.

## Исследовательский кулоновский контроль

`coulomb_control.cc` **не меняет физику приложения** и не моделирует пролёт
частиц через образец. Он вызывает сечение `G4IonCoulombCrossSection` из Geant4
11.4.2, выбирает отдачи выше указанного порога и оценивает энергию смещений
через модель Lindhard; выборка условная, учитывается нормировка полного
сечения выше порога. На каждую точку три seed по два миллиона выборок.
`coulomb_quadrature.cc` считает тот же интеграл по логарифмическим интервалам,
с 512, 2048 и 8192 интервалами. Это проверка реализации и сходимости, **не**
независимая модель. Результаты соответственно `coulomb_samples.csv` и
`coulomb_quadrature.csv`.

Повтор `coulomb_samples_repeat.csv` с теми же seed побайтно совпадает с
`coulomb_samples.csv` в данной среде. `nuclear_stopping_control.cc` отдельно
интегрирует полную энергию отдачи (без Lindhard) и проверяет ядерную тормозную
способность, а не NIEL, по NIST PSTAR. Сходимость по нижней границе интеграла:
`nuclear_stopping_convergence.csv`; она не является энергией смещения.
Пример исходной таблицы NIST уже есть в проекте:
`../../data/reference/raw/nist_pstar_Si.html`.

Распределение Линдхарда в форме по первичной статье:
https://www.osti.gov/pages/servlets/purl/1463333
Описание сечения и интеграла NIEL:
https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/elastic_scattering/ion_coulomb.html

Проверка чувствительности использует E_d = 15, 21 и 25 эВ только для Si;
эти тестовые значения не являются порогами перовскитов. Рассчитана только
кулоновская часть, без ядерных реакций и без переноса в реальной геометрии.
В частности, её нельзя сравнивать с полной суммой Coulomb + hadronic без
оговорки; SR-NIEL и Geant4 используют родственные физические приближения,
поэтому сходство не является независимым подтверждением природой.

Сборка и запуск в этой папке:

```
.tools/bin/micromamba run -p .mamba/env cmake -S validation/silicon_10mev_20261129 -B validation/silicon_10mev_20261129/build
.tools/bin/micromamba run -p .mamba/env cmake --build validation/silicon_10mev_20261129/build
.tools/bin/micromamba run -p .mamba/env validation/silicon_10mev_20261129/build/si_coulomb_control НОВЫЙ_ФАЙЛ.csv
.tools/bin/micromamba run -p .mamba/env validation/silicon_10mev_20261129/build/si_coulomb_quadrature ДРУГОЙ_НОВЫЙ_ФАЙЛ.csv
.tools/bin/micromamba run -p .mamba/env validation/silicon_10mev_20261129/build/si_nuclear_control ТРЕТИЙ_НОВЫЙ_ФАЙЛ.csv
```
