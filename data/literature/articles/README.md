# Источники для отбора материалов и условий серии

## Источники, добавленные для исправленной статьи

- `tang_2020_supplement.pdf` — дополнительные материалы к статье Tang et al., DOI 10.1039/D0TA03648J. На **странице 3, таблица S1**, в столбце «0% doped» напечатано 3,665 г/см³ для нелегированных кристаллов MAPbBr₃; среднее и стандартное отклонение приведены по четырём образцам. Копия получена из [Internet Archive](https://web.archive.org/web/20220616013059id_/https://www.rsc.org/suppdata/d0/ta/d0ta03648j/d0ta03648j1.pdf), поскольку прямая ссылка издателя при проверке возвращала 404.
- `fapbi3_2024_density.pdf` — Shen et al., DOI 10.1038/s41566-024-01383-5, страница 9 PDF, раздел Methods: для FAPbI₃ указана плотность 4,10 г/см³. Авторы используют значение при расчёте; это не измерение нашей моделируемой плёнки.
- `zhou_2015_mapbi3_density.pdf` — Zhou et al., DOI 10.1039/C4TA07036D, четвёртая страница PDF: указана плотность MAPbI₃ 4,16 г/см³ при обсуждении изменения объёма материала.
- `cspbbr3_2022_density.pdf` — Skurlov et al., DOI 10.3390/nano12010151, страница 11 PDF, приложение A: для CsPbBr₃ напечатано расчётное значение 4,935 г/см³.
- `tavakoli_2015_thickness.pdf` — Tavakoli et al., DOI 10.1038/srep14083. Обсуждение выбора порядка 500 нм с учётом поглощения света и сбора носителей заряда для рассмотренных авторами устройств; не является доказательством оптимальности для всех наших материалов.
- `lang_2020_proton_fluence.pdf` — Lang et al., DOI 10.1016/j.joule.2020.03.006. В опытах использовано до 2·10¹² протонов/см² при 68 МэВ; это не идентичные условия облучения нашей модели.
- `kirmani_2024_ionization.pdf` — Kirmani et al., DOI 10.1038/s41467-024-44876-1; исследование вклада разных механизмов облучения в повреждение и восстановление характеристик.
- `kirmani_2022_conditions.pdf` — Kirmani et al., DOI 10.1016/j.joule.2022.03.004; методические рекомендации по радиационным испытаниям перовскитных элементов.
- `geant4_2003_agostinelli.pdf` — Agostinelli et al., DOI 10.1016/S0168-9002(03)01368-8, препринт базовой статьи Geant4 из репозитория CERN.
- `petrovai_2023_morphology.pdf` — Petrovai et al., DOI 10.3390/ma16072625; исследование роста кристаллов и разветвлённой морфологии, без доказательства связи морфологии с радиационной стойкостью.

Дополнительно для MAPbI₃ значение 4,16 г/см³ напечатано в [Zheng et al., DOI 10.1039/C5RA21250B](https://www.sic.cas.cn/kybm/skl/yjly/nyhj/sj/kycg/201607/W020190709523218341315.pdf). Копию именно этой работы получить не удалось; в статью включена другая работа Zhou et al., локальная копия которой приведена выше.

Файлы сохранены для работы в проекте с указанием происхождения. Они не доказывают пригодность выбранной модели Geant4 для предсказания КПД. Загруженные файлы — статьи авторов или доступные материалы источников; NASA handbook — справочник, а не статья.

1. `tin_perovskites_crystal_review_2020.pdf` — C. Gai et al., *The Low-Dimensional Three-Dimensional Tin Halide Perovskite*, Energies 13 (2020), 2, [DOI 10.3390/en13010002](https://doi.org/10.3390/en13010002), открытый обзор, Table 4: FASnI3, плотность 3,566 г/см³. Это кристаллографическая величина, не измерение конкретной 500-нм плёнки. DOI первоначальной структурной работы Stoumpos et al. приведён в библиографии обзора.
2. `schueller_2018_fasni3_crystal_structure.pdf` — E. C. Schueller et al., *Crystal Structure Evolution and Notable Thermal Expansion in Hybrid Perovskites Formamidinium Tin Iodide and Formamidinium Lead Bromide*, [DOI 10.1021/acs.inorgchem.7b02576](https://doi.org/10.1021/acs.inorgchem.7b02576), авторская версия из институционального репозитория. Данные о структуре и температурной зависимости, не пороги смещения для DPA.
3. `kulbak_2016_mapbbr3_solar_cells_arxiv.pdf` — M. Kulbak et al., *Cesium Enhances Long-Term Stability of Lead Bromide Perovskite-Based Solar Cells*, [DOI 10.1021/acs.jpclett.5b02597](https://doi.org/10.1021/acs.jpclett.5b02597), авторская версия arXiv:1511.07781. Содержит экспериментальное сравнение приборов MAPbBr3 и CsPbBr3; оно не является валидацией наших расчётов.
4. `nasa_hdbk_4002b_radiation_2022.pdf` — NASA-HDBK-4002B, [Mitigating In-Space Charging Effects](https://standards.nasa.gov/sites/default/files/standards/NASA/B/0/2022-06-07-NASA-HDBK-4002B-Approved.pdf), приложение B: справка об энергетических диапазонах моделей AE9/AP9. Это не спектр для выбранной орбиты.
5. `mapbbr3_density_article_2020.pdf` — W. Tang et al., *Substitutional doping of hybrid organic–inorganic perovskite crystals for thermoelectrics*, [DOI 10.1039/D0TA03648J](https://doi.org/10.1039/D0TA03648J), основная статья. Численная таблица плотностей находится отдельно в Supplementary Information, а не в этом PDF.
6. `miyazawa_2018_radiation_cells.pdf` — Y. Miyazawa et al., *Tolerance of Perovskite Solar Cell to High-Energy Particle Irradiations in Space Environment*, [DOI 10.1016/j.isci.2018.03.020](https://doi.org/10.1016/j.isci.2018.03.020). Эксперимент с 1 МэВ электронами и 50 кэВ протонами; реальные устройства и условия отличаются от нашей модели поглотителя.
7. `patent_us11312738_fa_cs_pbi_br_density.pdf` — патент США US11312738, [официальный текст и библиография](https://patents.google.com/patent/US11312738B2/en): номинальный FA0.67Cs0.33PbI2.4Br0.6, плотность порошка, соскобленного с изготовленных плёнок, 4,368 ± 0,003 г/см³. Это патент, не статья; прямое измерение плотности слоя выбранной в модели толщины 500 нм и пороги DPA не приведены.

Источник плотности MAPbBr3: Table S1 дополнительного материала к *Substitutional doping of hybrid organic–inorganic perovskite crystals for thermoelectrics*, [DOI 10.1039/D0TA03648J](https://doi.org/10.1039/D0TA03648J): недопированный монокристалл 3,665 ± 0,010 г/см³, четыре образца. Файл `tang_2020_supplement.pdf` получен из интернет-архива; первоначальная ссылка издателя при проверке возвращала 404. Разброс четырёх кристаллов не является диапазоном плотности тонких плёнок.

Дополнительные первичные статьи:

- Rasmetyeva et al., *Proton Irradiation on Halide Perovskites: Numerical Calculations*, [DOI 10.3390/nano14010001](https://doi.org/10.3390/nano14010001), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC10780994/): расчётное исследование SRIM/SCAPS. Это не измерение и не валидация нашего Geant4. Доступная PDF-копия из текущего окружения не получена.

## Значения плотности серии с десятью seed

Использованные значения — параметры однородной модели. Приведённые источники не являются измерениями каждой 500-нм плёнки из модели.

- MAPbI3: 4,16 г/см³, Johansson et al., [DOI 10.1039/C5TA08745G](https://doi.org/10.1039/C5TA08745G), расчёт с литературной плотностью на с. 4. Не утверждается, что она измерена для моделируемой плёнки.
- FAPbI3: 4,10 г/см³, Shen et al., *Efficient and stable perovskite solar cells with regulated depletion region*, [DOI 10.1038/s41566-024-01383-5](https://doi.org/10.1038/s41566-024-01383-5), [доступный текст](https://yylab.seas.ucla.edu/papers/NP%202024.pdf), Methods: использованная авторами плотность обычного FAPbI3. Это не измерение плотности нашей плёнки.
- γ-CsPbI3: 5,044 г/см³, Straus et al., [arXiv:1905.12486](https://arxiv.org/abs/1905.12486), Table 1 на странице 5 PDF, расчётная кристаллографическая плотность монокристалла; авторская копия `cspbi3_gamma_crystal_density.pdf`. Не смешивать с историческим CsPbI3 плотностью 4,83 г/см³.
- CsPbBr3: 4,935 г/см³, *Improved One- and Multiple-Photon Excited Photoluminescence from Cd2+-Doped CsPbBr3 Perovskite NCs*, [открытый текст](https://pmc.ncbi.nlm.nih.gov/articles/PMC8746976/), Appendix A: расчётная плотность нелегированных нанокристаллов по массе и объёму ячейки. Скачать PDF автоматически не удалось.
- MAPbBr3: 3,665 г/см³, Tang et al., таблица S1, [DOI 10.1039/D0TA03648J](https://doi.org/10.1039/D0TA03648J), четыре недопированных монокристалла.
- FASnI3: 3,566 г/см³, Gai et al., Table 4 на странице 14 PDF `tin_perovskites_crystal_review_2020.pdf`, [DOI 10.3390/en13010002](https://doi.org/10.3390/en13010002), кристаллографическое значение.

## Пороги смещения, отдельно от плотностей

- `martinez_duque_2025_perovskite_thresholds_prxenergy.pdf` — Martinez Duque et al., *Threshold Displacement Energies in Lead Halide Perovskites from Ab Initio Molecular Dynamics Simulations*, PRX Energy 4, 013006 (2025), [DOI 10.1103/PRXEnergy.4.013006](https://doi.org/10.1103/PRXEnergy.4.013006). Открытый PDF издателя; 19 страниц. Table I на странице статьи 013006-3 содержит усреднённые AIMD-пороги для тетрагонального MAPbI3, кубического FAPbI3 и орторомбического γ-CsPbI3. Это не измерения конкретных слоёв устройства; для органических катионов авторы рассматривают движение молекулы целиком. Эти значения нельзя подменять порогом кремния 21 эВ.
