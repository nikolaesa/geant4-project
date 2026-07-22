# Радиационная работоспособность фотоэлектрических материалов

Параметрическая Geant4-модель воздействия заряженных частиц поясов Ван Аллена
на перовскитные, халькогенидные и perovskite/silicon фотоэлектрические стеки.
Орбитальный прогноз, температура и лунная поверхность в проект не входят.

## Быстрый старт

```bash
./scripts/setup_env.sh
./scripts/build.sh
.mamba/env/bin/python -m pip install -e .
G4PARTICLEHPDATA="$PWD/.mamba/env/share/Geant4/data/G4TENDL1.4" \
  .tools/bin/micromamba run -p .mamba/env ./build/perovskite-sim \
    --config config/runs/kirmani_60kev_compare.json \
    --output results/kirmani-60kev --threads 1 --seed 12345
```

Для physics list `QGSP_BIC_AllHP` требуется официальный набор `G4TENDL-1.4`.
Скрипт `scripts/setup_env.sh` загружает его в `.mamba/env/share/Geant4/data`,
а `scripts/run_smoke.sh` устанавливает `G4PARTICLEHPDATA` автоматически.
При ручном запуске задайте эту переменную явно.

Для установки `micromamba` используйте официальный bootstrap-инсталлятор или
системный пакет. Geant4 11.4.2, CMake и Python фиксируются в `environment.yml`.

## Интерфейсы

```text
perovskite-sim --config RUN.json --output DIR --threads N --seed UINT64
python -m pvspace validate
python -m pvspace matrix --campaign config/campaigns/material_screening.json
python -m pvspace fluence --response results/campaign
python -m pvspace references fetch
python -m pvspace validate --suite static
python -m pvspace nist --events 1000
python -m pvspace benchmark --suite nist
python -m pvspace validation-report --output reports/validation-report-ru.html
python -m pvspace classify --data data/literature/ddd_pce_template.csv --mission-ddd VALUE --output results/classification.json
python -m pvspace report --results results/campaign --language ru --output report.html
python -m pvspace ui --port 8000
```

## Браузерный интерфейс

После сборки запустите:

```bash
.mamba/env/bin/python -m pvspace ui --port 8000
```

Откройте [http://127.0.0.1:8000/](http://127.0.0.1:8000/) в браузере. В форме
можно выбрать протон или электрон, материал/полный стек, энергию, fluence,
coverglass, число частиц и шаг. Расчёт создаёт отдельную папку в
`results/interface/`, а после завершения показывает TID/NIEL/DDD по слоям и
ссылку на подробный русский HTML. В интерфейсе есть поворачиваемая 3D-схема
стека: геометрия берётся из того же `run.json`, а после запуска линии являются
сэмплом сохранённых Geant4 step-треков. Цвет главной траектории показывает её
фактический исход (`прошёл`, `остановился`, `отразился` или `вышел сбоку`), а
слои можно окрашивать по TID, Edep, Eion или двум отдельным NIEL-счётчикам.
Синие значки `?` раскрывают определение каждого параметра, формулу и физическое
ограничение интерпретации. Визуальная толщина слоёв сжимается логарифмически,
поэтому она не предназначена для измерения толщин.

Кнопка «Открыть большой технический отчёт» ведёт на `/manual`. Русский
многостраничный документ хранится в `docs/technical-manual-ru.html` и подробно
описывает путь от `run.json` через C++ actions и scorers до TID/DDD, треков,
визуализации, валидации и допустимых научных выводов.

В таблице интерфейса приводятся все текущие сохранённые величины по слоям:
`Edep`, ионизирующее энерговыделение, diagnostic/transport NIEL, число шагов,
поверхностная плотность, TID и обе версии DDD. Рядом показаны формулы и границы
интерпретации; PCE не подменяется транспортной величиной. Для проверки можно
открыть raw CSV каждого шага Geant4: в нём сохранены событие, трек, слой,
частица, глубина, длина шага, Edep, NIEL, pre/post kinetic energy и координаты
`x/y` для 3D-траектории.

### Время расчёта и прогресс

Интерфейс показывает фактическое число завершённых Geant4 событий и процент
выполнения во время запуска. Для запусков из браузера подробные step-строки
сохраняются только для первого события — это достаточно для честной 3D-трассы.
При этом TID, обе NIEL-величины, число шагов и 100-bin глубинный профиль
накапливаются Geant4 по **всем** событиям и записываются в компактные таблицы
`layer_summary.csv` и `depth_profile.csv`. Поэтому сокращение размера raw CSV
не меняет итоговые дозы.

Строгий `max step` по умолчанию действует во всех слоях. Опция «Ускоренная
сетка толстых слоёв» предназначена только для чернового просмотра: она пока
не должна использоваться для валидации или итоговых чисел диплома.

Интерфейс принимает подключения только с этого компьютера (`127.0.0.1`) и
запускает не более одной Geant4-задачи одновременно. Для electron-run DDD
показывается как «—», пока не валидирована отдельная electron–nucleus модель.

Все входы используют явные единицы: энергии в МэВ, толщины в нм, плотности
в г/см³. Каждый запуск создаёт manifest с версией Geant4, конфигурацией, seed
и статистикой. В многопоточном
CSV-режиме Geant4 создаёт файлы `transport_nt_steps_tN.csv`; анализатор
объединяет их автоматически.

## Научные границы

Geant4 рассчитывает транспорт, энерговыделение, TID, NIEL/DDD и вторичные
частицы. Он не выводит PCE автоматически. Remaining factors электрических
параметров подгружаются из опубликованных экспериментов и экстраполируются
только внутри валидированной области. Sb2S3 и Sb2(S,Se)3 — отдельные
халькогенидные comparators, а не перовскиты.

AE9/AP9 и орбитальная свёртка исключены из текущей постановки. Результаты
выражаются через заданную fluence и характерные энергии частиц поясов.
