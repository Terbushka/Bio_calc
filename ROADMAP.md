# Roadmap — biochem_calc

Документ описує плановий розвиток пакета від **v0.14** до **v0.25**.
Пріоритети впорядковані зверху вниз: критичні лабораторні бази →
спеціалізовані пакети → інфраструктура QoL. Терміни не прив'язані до
календаря — версія виходить, коли готові тести та документація.

Базовою лінією для цього плану є **v0.13.0** (2026-12-05): 12 модулів,
~70 публічних функцій, 48 CLI-команд, 635 тестів.

Поточна оцінка після v0.25: ~50 модулів, ~250 функцій, ~150 CLI-команд,
~1800+ тестів, покриття — білкова біохімія, ферментативна кінетика,
молекулярна біологія, хроматографія, мас-спектрометрія, клітинна
культура, статистика, біофізика, фармакологія.

---

## Критичний пріоритет — лабораторні бази

### v0.14 — Enzyme kinetics pack (~12 функцій)

| Функція | Що робить |
|---------|----------|
| `michaelis_menten_lineweaver_burk` | Km, Vmax через 1/[S] vs 1/v регресію |
| `michaelis_menten_hanes_woolf` | Km, Vmax через [S]/v vs [S] (менш зміщений) |
| `michaelis_menten_eadie_hofstee` | v vs v/[S] (статистично стабільний) |
| `mm_nonlinear_fit` | Levenberg-Marquardt пряма MM-регресія |
| `inhibition_type_detect` | За L-B патерном: parallel/intersecting/non-parallel |
| `competitive_inhibition_ki` | Km_app = Km(1+[I]/Ki), fit Ki |
| `noncompetitive_inhibition_ki` | Vmax_app = Vmax/(1+[I]/Ki) |
| `uncompetitive_inhibition_ki` | Km_app = Km/(1+[I]/Ki), Vmax_app те ж |
| `cheng_prusoff_ic50_to_ki` | Ki = IC50/(1+[S]/Km) для конкуретного |
| `kcat_calc` | kcat = Vmax/[E]total |
| `catalytic_efficiency` | kcat/Km |
| `hill_equation_fit` | n, K0.5 для кооперативних ферментів |

> Примітка: частково перетинається з наявним `kinetics.py` (v0.6).
> v0.14 розширює існуючі `lineweaver_burk`/`eadie_hofstee`/`hanes_woolf`
> додаванням Ki-фіту, Cheng-Prusoff, Hill — без дублювання API.

### v0.15 — PCR & qPCR pack (~10 функцій)

| Функція | Що робить |
|---------|----------|
| `primer_tm_nearest_neighbor` | Tm через термодинаміку найближчих сусідів (SantaLucia 1998) |
| `primer_tm_wallace` | Просте правило Wallace (2(A+T)+4(G+C)) |
| `primer_gc_content` | %GC + перевірка 40-60% |
| `primer_hairpin_check` | ΔG self-fold, Tm шпильки |
| `primer_dimer_check` | 3'-енд комплементарність, ΔG димера |
| `annealing_temperature` | Ta = 0.3·Tm_primer + 0.7·Tm_product − 14.9 |
| `pcr_yield_estimate` | N = N0·(1+eff)^cycles |
| `qpcr_ddct` | ΔΔCt → fold change |
| `qpcr_efficiency_from_slope` | Eff = 10^(−1/slope) − 1 |
| `rt_yield_from_rna` | cDNA маса з вхідної RNA |

> Примітка: `pcr.py` (v0.12) вже має `qpcr_efficiency` та
> `delta_delta_ct`. v0.15 додає дизайн праймерів (Tm-методи, hairpin,
> dimer) — відсутню сьогодні частину PCR-робочого процесу.

### v0.16 — Buffer & solution design pack (~8 функцій)

| Функція | Що робить |
|---------|----------|
| `buffer_capacity_beta` | β = dn/dpH, через dC/dpH |
| `buffer_ph_adjust_volume` | Об'єм HCl/NaOH для доведення pH від початкового |
| `ionic_strength_mixed` | I = 0.5·Σci·zi² для суміші |
| `debye_huckel_activity` | γ_i для заданого I (1-й, 2-й рівень) |
| `good_buffer_selector` | pKa в діапазоні, температурний коеф. |
| `osmolality_calc` | Σ(φ_i·n_i·C_i) для розчину |
| `henderson_hasselbalch_with_activity` | pH з активностями замість концентрацій |
| `multi_buffer_recipe` | Сумісна суміш буферів, фінальний pH |

> Примітка: доповнює `solutions.py` (v0.2). Наявні `buffer_capacity`,
> `ionic_strength`, `osmolarity` залишаються; v0.16 додає активності
> (Debye-Hückel), Good's buffer-селектор та multi-buffer рецепти.

### v0.17 — Statistics expansion pack (~10 функцій)

| Функція | Що робить |
|---------|----------|
| `anova_one_way` | F-статистика, p-value |
| `anova_two_way` | Фактори + взаємодія |
| `posthoc_tukey_hsd` | Попарні порівняння з HSD |
| `posthoc_dunnett` | vs контроль |
| `mann_whitney_u` | Непараметричний |
| `kruskal_wallis` | Непараметричний 1-way |
| `outlier_grubbs` | Виявлення, α=0.05 |
| `outlier_dixon_q` | Для малих n |
| `bland_altman` | Згода методів з CI |
| `power_analysis_ttest` | Мінімальний n для заданої потужності |

> Примітка: розширює `stats.py` (v0.10). Наявні `grubbs_test` та
> `dixon_q_test` залишаються як основні API; v0.17 додає ANOVA-родину,
> непараметрику та power analysis.

---

## Середній пріоритет — спеціалізовані пакети

### v0.18 — Mass spec & spectroscopy pack (~9 функцій)

| Функція | Що робить |
|---------|----------|
| `peptide_mz_calc` | m/z для заданого заряду, ізотоп. пакет |
| `peptide_isotope_pattern` | Predicted isotope envelope |
| `fragment_by_ions` | b-серія, y-серія для MS/MS |
| `beer_lambert_with_units` | A = ε·c·l з pint-перевіркою |
| `a280_a260_ratio` | Чистота білка/нуклеїнової |
| `fret_efficiency` | E = 1/(1+(r/R0)^6) |
| `forster_distance` | R0 з Q_D, J(λ), κ², n |
| `cd_secondary_structure` | % α/β/random з даних CD |
| `fluorescence_quantum_yield` | Φ_x через стандарт |

### v0.19 — Chromatography pack (~8 функцій)

| Функція | Що робить |
|---------|----------|
| `theoretical_plates` | N = 16(t_R/W)^2 |
| `resolution_chrom` | Rs = 2(t_R2−t_R1)/(W1+W2) |
| `selectivity_alpha` | α = k2'/k1' |
| `gradient_slope_calc` | Δ%B за CV |
| `desalting_dilution_cycles` | Залишкова концентрація після N циклів |
| `sec_kav_calc` | Kav = (Ve−V0)/(Vt−V0) |
| `sec_mw_estimate` | MW з Kav по калібровці |
| `affinity_breakthrough_cv10` | CV10 з isotherm |

### v0.20 — Molecular cloning pack (~9 функцій)

| Функція | Що робить |
|---------|----------|
| `restriction_digest_plan` | Units enzyme, time, partial vs complete |
| `ligation_vector_insert_ratio` | Оптимальний молярний ratio |
| `transformation_efficiency` | cfu/µg DNA |
| `crispr_grna_design` | PAM-скан, off-target scoring (базовий) |
| `codon_optimize` | Adaptation index для хоста |
| `dna_band_size_estimate` | З лентера через регресію |
| `overlap_pcr_plan` | Температура anneal-overlap |
| `golden_gate_assembly` | BsaI/BsmBI сайт-план, кількість фрагментів |
| `gibson_assembly_primers` | Tm overlap, довжина 20-40 nt |

### v0.21 — Cell culture pack (розширення, ~7 функцій)

| Функція | Що робить |
|---------|----------|
| `hemocytometer_count` | Концентрація з лічильників квадрантів, живучість |
| `split_ratio_calc` | Об'єм для пересіву на бажану щільність |
| `population_doublings` | PD = log2(N_final/N_initial) |
| `doubling_time_calc` | З лог-фази росту |
| `moi_calc` | Multiplicity of infection = virions/cell |
| `seeding_density_for_confluence` | Клітин/см² для цільового confluence в T год |
| `defined_media_recipe` | Об'єми компонентів з stock концентрацій |

> Примітка: `cell_culture.py` (v0.12) вже має базові підрахунок/doubling/
> MOI. v0.21 додає split-ratio, population doublings, confluence-based
> seeding та defined media recipe — відсутні зараз робочі процеси.

---

## Нижній пріоритет — біофізика / DMPK

### v0.22 — Biophysics pack (~7 функцій)

| Функція | Що робить |
|---------|----------|
| `stokes_einstein_rh` | Rh = kT/(6πηD) з D з DLS |
| `itc_fit_kd_dh` | Kd, ΔH, ΔS з ITC raw data |
| `spr_fit_kinetics` | kon, koff, Kd з сенсограм |
| `dsf_melting_temperature` | Tm з qPCR-флуоресценції vs T |
| `protein_solubility_estimate` | З гідропатії, pI |
| `aggregation_predictor` | Базовий score |
| `secondary_structure_from_cd` | CONTIN-стиль deconvolution |

### v0.23 — Pharmacology / DMPK pack (~6 функцій)

| Функція | Що робить |
|---------|----------|
| `dose_response_5pl` | 5PL-регресія для крутих кривих |
| `pA2_schild` | pA2 з Schild plot |
| `half_life_calc` | t1/2 = ln2/kel |
| `clearance_calc` | CL = Dose/AUC |
| `volume_distribution` | Vd = Dose/C0 |
| `bioavailability_f` | F = AUC_po/AUC_iv |

---

## Інфраструктура — QoL версії

### v0.24 — Reporting & export

| Команда/модуль | Що робить |
|---------------|----------|
| `--export-xlsx` | Будь-який результат у xlsx з таблицями |
| `--export-latex` | Фрагмент для pub-манускрипту |
| `--export-pdf` | PDF-звіт з таблицею результатів |
| `batch_from_csv` | Батч-режим: CSV in → CSV out |
| `run_log` | SQLite-журнал усіх викликів |
| `--reproducible` | Seed + version + git hash у output |

### v0.25 — Plate & experiment design

| Функція | Що робить |
|---------|----------|
| `plate_layout_96` | Генерація layout зі standard/sample/blank/blocking |
| `plate_layout_384` | Те ж для 384 |
| `randomize_block_design` | Блочна рандомізація |
| `plate_dilution_series` | Multi-well serial dilution planner |
| `reagent_volume_for_plate` | Загальний об'єм з overage % |

---

## Метрики після v0.25

- ~50 модулів, ~250 функцій, ~150 CLI-команд
- ~1800+ тестів
- Покриття: білкова біохімія, ферментативна кінетика, молекулярна
  біологія, хроматографія, мас-спектрометрія, клітинна культура,
  статистика, біофізика, фармакологія

## Рекомендована черга реалізації

1. **v0.14 Enzyme kinetics** — найчастіший запит після білкової біохімії
2. **v0.15 PCR/qPCR** — критично для молекулярних лабораторій
3. **v0.17 Statistics expansion** — підсилює всі інші пакети
4. **v0.16 Buffer design** — щоденна лабораторна рутина
5. **v0.20 Molecular cloning** — якщо лаба працює з ДНК
6. Решта за фокусом лабораторії

## Принципи додавання нових функцій

1. Жодного дублювання API: якщо функція вже є в існуючому модулі,
   нова версія розширює її, а не створює паралельну.
2. Кожна нова функція → мінімум 3 тести (щасливий шлях, граничний
   випадок, round-trip де доречно).
3. Кожна нова функція → запис у `CHANGELOG.md` та розділ у
   `EXPLANATIONS.md` з посиланням на першоджерело.
4. CLI-команда для кожної публічної функції з `--json` виводом.
5. `ruff` + `mypy --strict` + `pytest` зелені перед пакуванням zip.
