# Журнал змін (CHANGELOG)

Проєкт версіонується вручну: кожна версія — окремий архів
`biochem_calc_vX.Y.zip`. Нумерація за спрощеним SemVer:
друга цифра — нова функціональність, третя — виправлення багів.
Базовою лінією для порівняння є v0.1 — стан проєкту до введення тестів.

## [Unreleased] — об'єднання CLI та веб-інтерфейсу

### Додано
- **`biochem_calc_web/`** — Flask-інтерфейс до CLI (раніше окремий проєкт
  `biochem_calc_web`). Усі 51 команди CLI доступні у 9 модулях; форми
  підтримують числа, текст, списки значень, вибір (`choices`), булеві
  прапорці та повторювані прапорці (`--ion`, `--solute`, `--var`).
- Графіки для `lb-plot`, `kinetics`, `hill`, `4pl` (точки + підігнана крива).
- `tests/test_web.py` — узгодженість конфігу з CLI, кожен тип аргументів,
  end-to-end через Flask, `--help` усіх команд.

### Виправлено
- **`--help` падав з `ValueError`** (верхній рівень та команди `cv`,
  `gel-percent`, `pct-to-molarity`, `freeze`, `pcr-mastermix`, `qpcr-ct`,
  `fold-change`): неекранований `%` у help-рядках argparse замінено на `%%`.
- Приклад `bca` у README містив 4 точки, а команда вимагає ≥ 6.
- Веб викликав неіснуючі команди (`python -m biochem_calc <модуль> <команда>`);
  15 із 16 веб-команд не існували в CLI, а `serial` мав інші прапорці.
  Тепер конфіг будується з реального парсера.
- Веб запускав `python` із PATH замість `sys.executable` (міг бути інший
  інтерпретатор без залежностей); `PYTHONPATH` тепер вказує на корінь репозиторію.
- Значення форми, що починаються з «-», більше не сприймаються як прапорці CLI.
- `NaN`/`Infinity` у відповіді CLI більше не ламають `response.json()` у браузері.
- XSS в історії розрахунків (`innerHTML` без екранування); хардкод
  `secret_key` замінено на `SECRET_KEY` з середовища / випадковий ключ.

## [0.14.0] — 2026-12-08

### Додано
- **Розширено `biochem_calc/kinetics.py`** інгібувальною кінетикою та
  кооперативністю (5 функцій + 3 dataclass) — реалізація v0.14 з ROADMAP:
  * `competitive_inhibition_ki` + `KiFitResult` — глобальний нелінійний
    fit Ki з даних v(S) при кількох [I] для конкурентного інгібування
    (модель v = Vmax·S / (Km·(1+I/Ki) + S), Cornish-Bowden 2012, §4.4);
  * `noncompetitive_inhibition_ki` — те ж для чистого неконкурентного
    (α=1, v = Vmax·S / ((Km+S)·(1+I/Ki)));
  * `uncompetitive_inhibition_ki` — те ж для безконкурентного
    (v = Vmax·S / (Km + S·(1+I/Ki)), product-inhibition бісубстратних);
  * `cheng_prusoff_ic50_to_ki` + `ChengPrusoffResult` — перетворення
    IC50 → Ki для 4 типів інгібування (Yung-Chi & Prusoff 1973):
    competitive Ki = IC50/(1+[S]/Km), uncompetitive Ki = IC50/(1+Km/[S]),
    noncompetitive Ki = IC50, mixed з Ki' = α·Ki;
  * `hill_equation_fit` + `HillFitResult` — нелінійний fit рівняння
    Хілла v = Vmax·Sⁿ/(K0.5ⁿ+Sⁿ) для кооперативних ферментів
    (Weiss 1997); n>1 позитивна, n<1 негативна кооперативність.
- Внутрішня `_mm_inhib_model` та `_ki_fit_global` — спільна
  MM-з-інгібітором модель та глобальний fit-помічник (Levenberg-Marquardt
  через scipy.optimize.curve_fit).
- **CLI-команди (3 нові, 51 загалом)**: `ki-fit` (з `--inhibition-type`),
  `cheng-prusoff` (з `--ki-prime` для mixed), `hill`.
- 19 нових тестів (загалом **653**): відновлення Vmax/Km/Ki на
  синтетичних даних без шуму для 3 типів інгібування, Cheng-Prusoff
  аналітична перевірка для 4 типів, Hill n=1/2.5/0.6 кооперативність,
  перевірки відмов (n<4, негативні, неспівпадіння довжин).

### Змінено
- `biochem_calc/__init__.py`: +5 експортів (competitive/noncompetitive/
  uncompetitive_inhibition_ki, cheng_prusoff_ic50_to_ki, hill_equation_fit),
  `__version__` = "0.14.0".
- `biochem_calc/kinetics.py`: docstring модуля оновлено (7 груп замість 5).
- `biochem_calc/main.py`: +3 compute/render-пар, +3 підпарсери, +5
  імпортів з kinetics.
- `pyproject.toml`: version 0.13.0 → 0.14.0.
- README: +можливості v0.14 (1 блок), +3 приклади, лічильник 635→653.
- EXPLANATIONS: +розділ 19 «Fit Ki, Cheng-Prusoff та кооперативна
  кінетика»: чому глобальний fit кращий за попарний LB, чому IC50 ≠ Ki
  без вказання [S], різниця K0.5 та Km, межі кооперативності n.

## [0.13.0] — 2026-12-05

### Додано
- **Новий модуль `biochem_calc/electrophoresis.py`** — SDS-PAGE
  електрофорез білків (4 функції + 4 dataclass):
  * `gel_percentage_for_range` + `GelPercentResult` — вибір %T за
    MW-діапазоном (таблиця Laemmli 1970: 7%/10%/12%/15%/18%);
    градієнт 4-20% для широких діапазонів; tricine 16.5% для < 1 kDa;
  * `sds_page_recipe` + `SdsPageRecipeResult`/`GelRecipeComponent` —
    повний рецепт resolving (%T) + stacking (5%) з об'ємами water/
    acrylamide/Tris/SDS/APS/TEMED на N гелів з запасом 10%;
  * `laemmli_sample_buffer` + `SampleBufferRecipe` — SB 2×/4×/6×
    (Sambrook 2001 / Bio-Rad); 4×/6× з SDS порошком (інакше не влізе);
  * `sample_volume_for_load` + `SampleLoadResult` — об'єм зразка +
    SB + вода для target_µg у лунку (V_sample = µg/(mg/mL)).
- **Розширено `biochem_calc/proteins.py`** колориметрією (4 функції +
  4 dataclass):
  * `bradford_standard_curve` + `BradfordCurveResult` — лінійна регресія
    OD595 = slope×mass + intercept (Bradford 1976, 1-20 µg BSA);
  * `bradford_conc_from_od595` + `BradfordConcResult` — зворотна
    лінійна з перевіркою in_linear_range + dilution factor;
  * `bca_standard_curve` + `BcaCurveResult` — 4PL-регресія (Smith
    1985, 20-2000 µg/mL, перевикористовує four_pl_fit зі stats v0.10);
  * `bca_conc_from_od562` + `BcaConcResult` — зворотна 4PL з NaN при
    OD поза діапазоном калібрації.
- **Розширено `biochem_calc/solutions.py`** перерахунками (4 функції):
  * `ppm_to_molarity` — M = (ppm × ρ) / (MW × 1000) з корекцією густини;
  * `pct_wv_to_molarity` — M = (pct × 10) / MW;
  * `molarity_to_pct_wv` — зворотна, round-trip стабільна;
  * `specific_activity` — U/мг = µmol/хв / мг (стандарт IUBMB).
- **Новий модуль `biochem_calc/assays.py`** — ELISA (3 функції +
  3 dataclass):
  * `elisa_coat_concentration` + `CoatResult` — коатинг N лунок
    антигеном (target µg/mL × V × wells + запас 10%);
  * `antibody_dilution` + `AntibodyDilutionResult` — primary/secondary
    ab розведення 1:k з авто-проміжним при V_stock < 1 µL;
  * `elisa_blocker_recipe` + `BlockerRecipe` — BSA/skim_milk у PBS
    з попередженням про casein для фосфо-епітопів.
- **CLI-команди (12 нових, 48 загалом)**: `gel-percent`, `sds-recipe`,
  `sample-buffer`, `sample-load`, `bradford`, `bca`, `ppm-to-molarity`,
  `pct-to-molarity`, `specific-activity`, `elisa-coat`,
  `antibody-dilution`, `blocker`.
- 91 новий тест (загалом **635**): SDS-PAGE об'ємна консистентність,
  Bradford лінійність, BCA 4PL round-trip, ppm/M фізіологічний розчин
  (0.9% → 154 мM), ELISA coat + ab intermediate, blocker casein.

### Змінено
- `biochem_calc/__init__.py`: +19 експортів (assays + electrophoresis +
  bradford/bca + ppm/pct/specific_activity), `__version__` = "0.13.0".
- `proteins.py`: додано імпорт `linear_regression` та `four_pl_fit`
  зі stats (для колориметрії).
- `main.py`: +12 compute/render-пар, +12 підпарсерів.
- README: +можливості v0.13 (3 блоки), +12 прикладів, лічильник
  544→635, +2 модулі у дереві.
- EXPLANATIONS: +розділ 18 «SDS-PAGE та колориметрія»: чому 1e4 для
  гемоцитометра, Laemmli таблиця %T, чому 4×/6× SDS порошок, Bradford
  лінійний vs BCA 4PL, ELISA intermediate dilution, casein фосфо-епітопи.
- **Новий файл `ROADMAP.md`** — план розвитку v0.14–v0.25: критичні
  лабораторні бази (enzyme kinetics, PCR/qPCR, buffer design, stats),
  спеціалізовані пакети (mass spec, chromatography, cloning, cell
  culture), біофізика/DMPK, інфраструктура QoL (export, plate design).

## [0.12.0] — 2026-12-05

### Додано
- **Новий модуль `biochem_calc/cell_culture.py`** — клітинна культура
  (6 груп функцій, 13 публічних + 3 dataclass):
  * підрахунок камерою Горяєва (Improved Neubauer) —
    `count_cells_hemocytometer` + `CellCountResult` (density_live/dead/
    total, viability, total_cells); окремо `cell_viability` (live/(live+dead));
  * час подвоєння та µ — `doubling_time` (dt = t·ln2/ln(N/N0)) та
    `growth_rate` (µ = ln(N/N0)/t), зв'язок µ = ln(2)/dt;
  * посів — `culture_area` (T25/T75/T175/T225, 6/12/24/48/96-well),
    `seeding_density` (cells = density × area), `cells_to_seed` (об'єм
    суспензії = needed/stock);
  * кріопресервація — `freeze_recipe` + `FreezeRecipe` (DMSO+FBS+medium
    на N пробірок, 10% DMSO за замовч.) та `thaw_dilution` (розведення
    після відтаювання для зниження DMSO до безпечного рівня);
  * MOI — `moi_calc` (PFU×V/cells) + `fraction_infected` (Poisson
    1−e^−MOI) + `moi_for_target_fraction` (MOI = −ln(1−f));
  * довідник — `typical_doubling_time` (9 ліній: heLa/hepG2/hek293/cho/
    cos7/nih3t3/jurkat/ecoli/yeast, Freshney 2016).
- **Новий модуль `biochem_calc/pcr.py`** — PCR та qPCR (6 груп, 8 функцій
  + 4 dataclass):
  * mastermix — `pcr_mastermix` + `MastermixResult`/`MastermixComponent`
    (dNTP/MgCl₂/праймери/Taq/buffer/water з overhang, шаблон окремо);
  * розведення праймерів — `primer_dilution` (C1V1=C2V2 stock→working) та
    `primer_stock_to_working` (об'єм stock на 1 реакцію);
  * ефективність qPCR — `qpcr_efficiency` + `QpcrEfficiencyResult`
    (E = 10^(−1/slope) − 1 зі стандартної кривої, is_good при E∈90-110%);
  * маса ↔ копії — `mass_to_copy_number` (N = m·N_A/(bp·660)) та
    `copy_number_to_mass` (зворотна, round-trip стабільна);
  * Ct → концентрація — `ct_to_concentration` (C = 10^((Ct−b)/slope));
  * ΔΔCt — `delta_delta_ct` + `DeltaDeltaCtResult` (Livak 2^(−ΔΔCt) при
    E=1.0; автоматичне перемикання на Pfaffl при E≠1.0).
- **Константи в core.py**: `HEMOCYTOMETER_FACTOR` (1e4 мл⁻¹),
  `DNA_BP_MW` (660 г/моль), `GENOME_SIZES_BP` (6 геномів), `PCR_DEFAULT_CONC`
  (dNTP/MgCl₂/праймери/Taq/template), `TAQ_STOCK_CONC` (5 U/мкл),
  `TYPICAL_DOUBLING_TIME_H` (9 ліній), `FREEZE_DMSO_PCT`/`FREEZE_CELL_DENSITY`.
- **CLI-команди**: `cell-count`, `doubling-time`, `seeding`, `freeze`,
  `moi`, `pcr-mastermix`, `primer-dilution`, `qpcr-ct`, `fold-change`.
- 85 нових тестів (загалом **544**): гемоцитометр з dilution, µ=ln2/dt,
  Poisson зворотність, freeze рецепт, MOI, mastermix консистентність
  об'ємів, qPCR E=100%, mass↔copies round-trip, Livak/Pfaffl.

### Змінено
- `biochem_calc/__init__.py`: +21 експортів (cell_culture + pcr),
  `__version__` = "0.12.0".
- `main.py`: +9 compute/render-пар, +9 підпарсерів; додано `growth_rate`
  до cell_culture import.
- README: +можливості v0.12, +9 прикладів, лічильник 459→544, +2 модулі
  у дереві.
- EXPLANATIONS: +розділ 17 «Клітинна культура та PCR»: гемоцитометр,
  Poisson vs MOI, DMSO токсичність, mastermix C1V1, Livak vs Pfaffl.

## [0.11.0] — 2026-12-05

### Додано
- **Новий модуль `biochem_calc/kinetics.py`** — кінетика ферментів (5 груп
  функцій, 13 публічних + 2 dataclass):
  * пряме рівняння Michaelis-Menten — `michaelis_menten` (v = Vmax·[S]/
    (Km+[S]), скаляр або список);
  * нелінійний fit MM-параметрів — `fit_michaelis_menten` через
    `scipy.optimize.curve_fit` (Levenberg-Marquardt) + `MMFitResult`
    dataclass з Vmax, Km, їх σ (з коваріації) та R²;
  * лінійні перетворення для візуалізації — `lineweaver_burk`
    (1/v vs 1/[S]), `eadie_hofstee` (v vs v/[S]), `hanes_woolf`
    ([S]/v vs [S]); усі повертають `LinearKineticsResult` з x, y,
    slope, intercept, r²;
  * каталітична ефективність — `kcat` (Vmax/[E] у s⁻¹) та
    `catalytic_efficiency` (kcat/Km у M⁻¹s⁻¹; >1e8 = "кінетична
    досконалість" за Eickhorn 1990);
  * інгібування — `inhibition_apparent` (4 типи: competitive,
    noncompetitive, uncompetitive, mixed з α=Ki'/Ki) + `OutlierResult`
    dataclass; `classify_inhibition` — діагностика типу за співвідношенням
    Vmax_app/Vmax та Km_app/Km + `InhibitionDiagnosis` dataclass;
  * температурна залежність — `arrhenius_activation_energy` (Ea = −slope·R
    за лінеарізацією ln(k) vs 1/T) та `eyring_transition_state` (ΔH‡, ΔS‡,
    ΔG‡(298) за ln(k/T) vs 1/T через k_B/h).
- **Константи в core.py**: `R_GAS_J` (8.314 J/(mol·K), CODATA 2018),
  `K_BOLTZMANN`, `H_PLANCK` (для Eyring TST), `TYPICAL_KM_UM` (довідкові
  Km 8 ферментів з BRENDA), `TYPICAL_KCAT_RANGE` (1e-3..1e6 s⁻¹).
- **CLI-команди**: `kinetics` (--substrate + --vmax/--km для predict, або
  --rate для fit), `lb-plot` (--substrate --rate --method), `kcat`
  (--vmax --enzyme-conc [--km]), `inhibition` (apparent: --vmax --km
  --inhibitor --ki --inhibition-type [--alpha]; або --classify з
  --vmax-app --km-app), `arrhenius` (--temps --rates --method
  arrhenius|eyring).
- 61 новий тест (загалом **459**): відновлення Vmax/Km з ідеальних даних,
  аналітика LB/EH/HW нахилів та перетинів, 4 типи інгібування, змішане
  з α=1 ≈ неконкурентне, класифікація, Arrhenius (Ea=50 kJ/mol), Eyring
  (ΔH=45 kJ/mol, ΔS=10 J/mol·K).

### Змінено
- `biochem_calc/__init__.py`: +13 експортів kinetics, `__version__` =
  "0.11.0".
- `main.py`: +5 compute/render-пар, +5 підпарсерів; імпорт `kcat` під
  аліасом `kcat_func` (уникнення конфлікту з CLI-командою `kcat`).
- README: +можливості v0.11, +6 прикладів, лічильник 398→459, +структура
  модуля.
- EXPLANATIONS: +розділ 16 «Кінетика ферментів»: MM-рівняння, чому LB
  непридатний для fit, 4 типи інгібування, Arrhenius vs Eyring.

## [0.10.0] — 2026-12-05

### Додано
- **4PL-регресія** — `four_pl_fit` (stats.py): 4-параметрична логістична
  модель y = D + (A−D)/(1+(x/C)^B) для калібрувальних кривих ELISA/RIA.
  Реалізовано через `scipy.optimize.curve_fit`; повертає `FourPLResult`
  dataclass (A — бланк, B — Hill-коефіцієнт, C — EC50, D — плато) + R².
  Контрольна точка: на синтетичних даних без шуму точно відновлює
  A=0.1/B=1.5/C=5.0/D=2.5 з R²=1.0.
- **LOD/LOQ** — `lod_loq`: межа виявлення та кількісного визначення за
  ICH Q2(R1) (2005) та Currie (1999, Anal. Chim. Acta 391:127-134).
  LOD = 3.3·σ/slope, LOQ = 10·σ/slope. Множник 3.3 ≈ 3+1.645 дає
  α = β = 0.05 (односторонній тест). Параметри LOD_FACTOR/LOQ_FACTOR у
  core.py — для 3σ-правила.
- **CV% з рейтингом FDA** — `coefficient_of_variation`: CV = SD/mean·100,
  рейтинг intra (<10%) / inter (<15%) / lloq (<20%) / unstable (≥20%)
  за FDA Bioanalytical Guidance (2018).
- **Критерій Граббса** — `grubbs_test`: G = max|x−x̄|/s з таблицею
  критичних G(α=0.05, n=3..30) за Grubbs (1969, Technometrics 11:1-21)
  та NIST/SEMATECH §7.3.6. Повертає `OutlierResult` dataclass з value,
  G, G_crit, is_outlier. Обмеження: нормальний розподіл, n ≤ 30.
- **Q-критерій Діксона** — `dixon_q_test`: Q = |gap|/|range| з таблицею
  Rorabacher (1991, Anal. Chem. 63:139-146). Не вимагає нормальності,
  працює для n = 3..10. Перевіряє обидва екстремуми, повертає той, де
  Q більший.
- **Поширення похибки** — `propagate_error`: Gaussian-наближення
  σ_f² = Σ(∂f/∂x·σ)² з чисельними частинними похідними (центральна
  різниця, h=1e-6). Безпечний eval з обмеженим простором імен
  (sqrt/sin/cos/log/exp/...), заборонені токени (import/open/exec/__).
  Контроль: σ(xy) = √((y·σx)²+(x·σy)²) при x=2, y=3, σx=0.1, σy=0.05 →
  0.316.
- **Тест Шапіро-Вілком** — `shapiro_wilk`: W-статистика + p-value для
  перевірки нормальності. Попередник Граббса: при p < 0.05 Граббс
  некоректний — переходь на Діксона або рангові тести.
- **CLI-команди**: `stats` (--data [+ --x --y для регресії]), `4pl`
  (--x --y [+ --p0]), `lod-loq` (--slope --sd-blank), `cv` (--data),
  `grubbs` (--data [+ --alpha]), `dixon` (--data), `propagation`
  (--formula --var repeated), `normality-test` (--data). Вперше
  підключено stats до CLI (раніше basic_stats/linear_regression були
  лише бібліотечними).
- 46 нових тестів (загалом 398): відновлення 4PL-параметрів,
  LOQ/LOD = 10/3.3, рейтинги CV, Граббс з/без викида, Діксон з
  викидом, propagation xy/+/÷/√, Шапіро-Вілк нормальні/з викидом.

### Змінено
- `core.py`: +`GRUBBS_CRITICAL_05` (n=3..30), `DIXON_Q_CRITICAL_05`
  (n=3..10), `LOD_FACTOR`/`LOQ_FACTOR` (ICH Q2(R1)), `CV_*_THRESHOLD`
  (FDA 2018) — усі з посиланнями на першоджерела.
- `stats.py`: розширено з 2 до 9 функцій; +`FourPLResult`,
  `OutlierResult` dataclass; підключено scipy.optimize.curve_fit.
- `biochem_calc/__init__.py`: +9 експортів (basic_stats,
  linear_regression, four_pl_fit, lod_loq, coefficient_of_variation,
  grubbs_test, dixon_q_test, propagate_error, shapiro_wilk).
- `main.py`: +8 compute/render-пар; вперше stats у CLI.
- README: нові можливості та приклади для 8 нових команд, лічильник 398.

## [0.9.0] — 2026-12-05

### Додано
- **Бібліотека pKa буферів** — `buffer_pka` (solutions.py): pKa за 25 °C
  для 12 поширених буферів (tris, hepes, mops, pipes, mes, acetate,
  phosphate, bicarbonate, citrate, glycine, borate, carbonate) за
  Sambrook & Russell та Good et al. 1966. Case-insensitive, зі списком
  доступних у повідомленні помилки.
- **Буферна ємність за Van Slyke** — `buffer_capacity`: β =
  2.303·C·Ka·[H+]/(Ka+[H+])² (Van Slyke 1922, J. Biol. Chem. 52:525).
  Повертає dataclass `BufferCapacity` з β (моль/(л·од.pH)) та рейтингом
  low/moderate/high. β_max = 0.576·C при pH = pKa (тест з незалежним
  перерахунком); при pH = pKa ± 1 β падає до ~33% — фізична межа
  «ефективного діапазону» pKa ± 1.
- **Іонна сила** — `ionic_strength`: I = 0.5·Σ c_i·z_i² за Льюїсом-
  Рендаллом (1921). Таблиця `ION_CHARGES` у core.py покриває поширені
  іони (Na+, K+, Mg2+, Ca2+, Cl-, HPO4^2-, EDTA4- тощо); можна передати
  власний словник зарядів. Контрольна точка: 154 мМ NaCl → I = 0.154 M
  (фізіологічний розчин), PBS → I ≈ 0.16 M.
- **Осмолярність** — `osmolarity`: Osm/L = Σ c_i·n_i, де n_i — число
  частинок (NaCl → 2, CaCl2 → 3, глюкоза → 1). Повертає мОсм/л.
  Контрольні точки: 0.9% NaCl → 308 мОсм/л (ізотонічний), 5% глюкоза
  → 278 мОсм/л. Норма для клітинних культур ссавців: 280-320 мОсм/л.
- **Normality** — `normality`: N = M·n_eq. Для H2SO4 (2 eq), KMnO4 у
  кислому (5 eq), CaCl2 (2 eq за катіоном). Аналітична хімія та
  клінічні розчини кислот/відновників.
- **% розчини** — `percent_wv`, `percent_vv`, `percent_ww`: три види
  часток. w/v (маса/об'єм) — клінічна нотація «0.9% NaCl» = 0.9 г/100
  мл; v/v — «70% етанол» (доводять до мітки, не 70+30 через
  контракцію); w/w — концентровані кислоти (H2SO4 98% w/w), не залежить
  від температури.
- **Готові рецепти стандартних буферів** — `get_standard_buffer` +
  dataclass `StandardRecipe`: PBS (pH 7.4), TAE (pH 8.3), TBE (pH 8.3),
  TE (pH 8.0), LB (pH 7.0), 20× SSC (pH 7.0). Маси компонентів на 1 Л
  за Sambrook & Russell; `--volume-l` масштабує на будь-який об'єм.
- **CLI-команди**: `buffer-recipe` (--name, --volume-l), `capacity`
  (--ph, --buffer, --c-total, [+ --pka]), `ionic` (--ion repeated),
  `osm` (--solute repeated), `normality` (--molarity, --equivalents),
  `percent` (--kind wv/vv/ww, --mass, --volume).
- 78 нових тестів (загалом 352): β_max = 0.576·C, симетрія β навколо pKa,
  PBS I ≈ 0.16 M, 0.9% NaCl = 308 мОсм/л, рецепти PBS/TAE/TBE/TE/LB/SSC
  з незалежною перевіркою мас компонентів.

### Змінено
- `core.py`: +`BUFFER_PKA` (12 буферів), `BUFFER_MW` (20 компонентів),
  `STANDARD_BUFFER_RECIPES` (6 буферів), `ION_CHARGES` (18 іонів) — усі
  з посиланнями на джерела (Sambrook & Russell, Good et al. 1966,
  Sigma/TFS).
- `biochem_calc/__init__.py`: +9 експортів (buffer_pka, buffer_capacity,
  get_standard_buffer, ionic_strength, osmolarity, normality, percent_*).
- `main.py`: +6 compute/render-пар; compute/render-розділ збережено.
- README: нові можливості та приклади для 6 нових команд, лічильник 316.

## [0.8.0] — 2026-12-04

### Додано
- **Nearest-neighbor Tm за SantaLucia** — `calc_tm_nearest_neighbor`
  (nucleic_acids.py): модель SantaLucia & Hicks (2004), Annu Rev
  Biophys Biomol Struct 33:415-440 (узагальнення unified-1998, PNAS
  95:1460-1465). Рахує ΔH°, ΔS° як суму dinucleotide-стопок +
  поправки на ініціацію, термінальні A·T та симетрію; Tm — з
  концентраційною та сольовою поправкою. Повертає dataclass
  `NearestNeighborResult` (tm_c, delta_h, delta_s, oligo_conc_m,
  self_complementary). Таблиця NN_DNA_TABLE відтворена 1:1 з
  Bio.SeqUtils.MeltingTemp.DNA_NN4 (Biopython) — той самий підхід,
  що з pKa-шкалою EMBOSS: еталон — документований інструмент.
- **MW олігонуклеотиду** — `oligo_mw`: MW = Σ n_i·MW_i − 61.96 для
  5'-OH/3'-OH кінців (формула виробників олігосинтезу, документація
  IDT). Для мономера дає чистий нуклеозид (dA = 251.25).
- **Перерахунок µМ ↔ нг/µл для оліго** — `oligo_molarity_to_mass` та
  `oligo_mass_to_molarity`: стереотипна задача при ресуспендуванні
  синтезованого праймера (спектрофотометр дає µМ, протокол хоче нг/µл).
  Round-trip тест гарантує точну взаємність.
- **Tm з поправкою на формамід** — `calc_tm_with_formamide`:
  Tm_corrected = Tm_NN − 0.6·%formamide (Sadhu, J. Biosci. 6:817;
  Blake et al. 1996). Для SSCP/denaturing PAGE: дозволяє вести електро-
  форез при кімнатній температурі замість 60-80 °C.
- **Температура відпалу (T_a)** — `calc_annealing_temp`: два методи —
  Rychlik (1990, NAR 18:6409): T_a = 0.3·Tm(праймер) + 0.7·Tm(продукт)
  − 14.9; та simple: T_a = Tm − 5 °C (старт градієнта ПЦР).
- **CLI-команда `oligo`** — `--seq` + `--um` (→ нг/µл) або `--ng-ul`
  (→ µМ); виводить MW та перераховану концентрацію.
- **CLI-команда `anneal`** — `--primer-seq` [+ `--product-seq`] +
  `--method {rychlik,simple}`; авто-fallback з `rychlik` на `simple`
  при відсутності `--product-seq` з повідомленням у виводі.
- **Прапорці `nucleic --nn` / `--oligo-conc` / `--formamide`** —
  перемикають Tm-розрахунок з Wallace/basic на nearest-neighbor
  SantaLucia, з опціональною поправкою на формамід.
- 72 нових тести (загалом 274): Tm звіряється з незалежним перерахунком
  ΔH°/ΔS° (без залежності від Biopython), MW — з формулою IDT,
  round-trip µМ↔нг/µл — точна взаємність, формамід — ΔTm = 0.6·%,
  T_a — обидві формули окремо.

### Змінено
- `core.py`: нові константи з посиланнями на джерела — NN_DNA_TABLE
  (SantaLucia 2004), OLIGO_MW_BASES/CORRECTION (IDT),
  FORMAMIDE_TM_FACTOR (Sadhu/Blake), TA_RYCHLIK_*/TA_SIMPLE_MARGIN
  (Rychlik 1990).
- `biochem_calc/__init__.py`: 7 нових експортів (NN-Tm, формамід,
  T_a, MW оліго, molarity↔mass).
- `main.py`: `compute_nucleic` розгалужується за `--nn`;
  `compute_oligo`/`compute_anneal` дотримуються compute/render-розділу
  v0.7 (числа стабільні, формат — справа рендера).
- README: нові можливості та приклади `nucleic --nn`, `oligo`, `anneal`,
  лічильник 274.

## [0.7.0] — 2026-12-04

### Додано
- **ε280 за правилом Пейса** — `extinction_coeff_280` (proteins.py):
  ε280 = #Trp·5500 + #Tyr·1490 + #cystine·125 M^-1 см^-1 з самої
  послідовності (Pace et al. 1995, Protein Sci 4:2411-2423,
  PMID 8563639). Повертає dataclass `ExtinctionCoeffResult`: eps_molar,
  eps_mass ((мг/мл)^-1 см^-1), mw та лічильники Trp/Tyr/Cys/дисульфідів.
  Дисульфіди: "all" (усі Cys парами), "free" (відновлені) або явне
  число містків — з валідацією діапазону 0..n_cys//2.
- **Заряд та pI** — `net_charge` і `isoelectric_point`: дробовий заряд
  груп за Гендерсоном-Хассельбахом (шкала pKa EMBOSS у core.py), pI —
  бісекцією сумарного заряду на [0, 14]; монотонність Z(pH)
  гарантує збіжність. Зовнішня контрольна точка: pI(ADK) = 6.34
  (peptidechemistry.org) — реалізація дає 6.337.
- **A205, метод Скопса** — `calc_protein_conc_a205`: c (мг/мл) =
  A205/(31·l) — середнє для білків (Scopes 1974; Rice Bios211), для
  розведених зразків і білків без Trp/Tyr.
- **Корекція Warburg-Christian** — `calc_protein_conc_a280_a260`:
  c (мг/мл) = (1.55·A280 − 0.76·A260)/l (Layne 1957) — концентрація з
  урахуванням домішки нуклеїнових кислот.
- **Чистота білкового зразку** — `protein_purity_ratio` +
  `interpret_protein_purity`: A260/A280 < 0.6 — чистий білок;
  0.6-0.8 — прийнятно; > 0.8 — значна домішка НК (Trialtus
  Bioscience).
- **CLI-команда `protein`** — --seq [+ --a280] → MW, ε280 (Пейс),
  pI, заряд при pH 7, концентрація (M і мг/мл); --a260 + --a280 →
  чистота + корекція Warburg-Christian; --a205 → концентрація за
  Скопсом; --disulfides, --path; підтримка --json.
- 45 нових тестів (загалом 202): літерали пораховані незалежним
  скриптом, pI звірений із зовнішнім джерелом.

### Змінено
- `proteins.py`: валідація алфавіту винесена в `_validate_sequence` —
  MW, ε280 і заряд перевіряють вхід однаково (баг v0.1 типу «мовчки
  ігнорований X» не повернеться через білкову гілку).
- `core.py`: нові константи з посиланнями на джерела — внески Пейса,
  EPS_A205_MASS, коефіцієнти Warburg-Christian, pKa-шкала EMBOSS.
- `biochem_calc/__init__.py`: 6 нових експортів білкових функцій.
- README: білкові можливості, приклади `protein`, лічильник 202.

## [0.6.0] — 2026-12-03

### Додано
- **pyproject.toml** — повний PEP 621 маніфест: метадані, залежності,
  optional-dependencies (`dev`, `test`), entry point `biochem-calc =
  biochem_calc.main:main`, конфіг `pytest` / `ruff` / `mypy`.
- **biochem_calc/__main__.py** — підтримка `python -m biochem_calc
  <command>` без встановленого entry point.
- **biochem_calc/__init__.py** — експорт основних функцій пакета +
  `__version__` = "0.6.0"; дозволяє `from biochem_calc import
  dilution_c1v1, parse_quantity` як у звичайній бібліотеці.
- **ruff** (lint + format) та **mypy** у dev-залежностях; 26
  авто-виправлень імпорту/формату застосовано, 4 ручні (B904 chain
  exceptions, B905 `zip(..., strict=)`).

### Змінено
- **Реструктуризація на flat-layout**: корінь проєкту `biochem_calc/`
  (pyproject.toml, README, tests/) + внутрішній пакет
  `biochem_calc/biochem_calc/` з сорс-модулями. Було: пакет і тести
  в одній папці з плоскими імпортами. Стало: стандартна структура,
  яку розуміє `pip install -e .`.
- Усі імпорти переведені з плоских (`from exceptions import ...`) на
  кваліфіковані (`from biochem_calc.exceptions import ...`) — у сорсі
  та тестах.
- **Прибрано sys.path-хак** з `main.py` та `tests/conftest.py`: після
  `pip install -e .` пакет потрапляє у `sys.path` автоматично.
- `compute_buffer` / `compute_nucleic` анотовано як `dict[str, Any]` —
  mypy розрізняв словники зі змішаними типами значень (JSON-звіти зі
  str/float/None), тепер типізовано чесно.
- Винятки, що прокидаються з `except`-блоків, тепер використовують
  `raise ... from err` (B904): ланцюжок причин зберігається для дебагу.
- README: нова секція встановлення (`pip install -e ".[dev]"`), три
  способи запуску, оновлена структура проєкту, команди якості коду.

### Видалено
- `tests/__init__.py` — pytest у rootdir-режимі не потребує
  `__init__.py` у тестах, і його наявність конфліктувала з
  `testpaths = ["tests"]`.

## [0.5.0] — 2026-12-03

### Додано
- **units.py**: `parse_quantity()` — парсинг лабораторних записів з
  одиницями ("5 uM", "10 µM", "100 ng/ul", "1 ml", навіть "5uM" без
  пробілу) через pint. Голе число трактується в усталених одиницях
  аргумента (збережена сумісність: --volume 100 = 100 ul) або
  безрозмірне; помилки pint загортаються в `InvalidParameterError`
  з прикладами коректних записів; `expect=` перевіряє очікувану
  розмірність (молярність/об'єм/масова концентрація).
- **main.py — реструктуризація compute/render**: кожна команда тепер
  обчислює словник результатів (`compute_*`) і рендерить його окремо
  (`render_*`) — поділ "обчислення від подання", той самий принцип,
  що й у purity/interpret (v0.4).
- `--json` для всіх команд: машиночитний вивід (довгі назви одиниць,
  безрозмірні значення -> null); помилки в JSON-режимі теж машиночитні
  ({"error": ...} у stderr, exit 1).
- rich-таблиця для серійного розведення з одиницями в заголовках
  (компактні символи: µM, µl — у терміналі; довгі назви — у JSON).
- Аргументи з одиницями: units `--molarity "10 mM"`; dilution
  `--c1 "10 uM" --c2 "5 mg/ml" --v2 "100 ml"`; serial
  `--start "1000 uM" --volume "1 ml"`; buffer `--c_total "100 mM"
  --v_total "500 ml"`. Голі концентрації в dilution успадковують
  одиниці сусіднього аргумента; різні масштаби (mM vs uM) конвертуються
  pint до виклику перевіреної формули.
- 16 тестів `parse_quantity` (усього 157).

### Змінено
- `requirements.txt`: + rich>=13.0.
- Числа в JSON округляються до 4 значущих цифр (не знаків після коми —
  інакше 5e-6 M стало б 0.0).
- Вивід dilution/serial показує одиниці явно; текст "(одиниці v2)"
  більше не потрібен.

## [0.4.0] — 2026-12-03

### Додано
- **nucleic_acids.py**:
  - `gc_content()` — GC-склад у відсотках;
  - `reverse_complement()` — зворотний комплемент (паліндромні сайти
    переходять самі в себе);
  - `purity_ratio_a260_a280()` + `interpret_a260_a280()` — чистота
    препарату з вердиктом; еталони: ДНК ~1.8, РНК ~2.0, білок ~0.57;
  - `calc_tm_salt_corrected()` — Tm з поправкою на Na+, поведінка
    повторює OligoCalc (Kibbe, NAR 2007): <=14 нт — Wallace +
    16.6*log10([Na+]/0.05); >14 нт — форма Howley et al. (1979):
    100.5 + 41*GC/N - 820/N + 16.6*log10([Na+]); валідація (0, 1.0] М.
- **solutions.py**: `BufferRecipe` (frozen dataclass) + `buffer_recipe()` —
  наважки сухих компонентів буфера у грамах; частки форм беруться з
  перевіреної henderson_hasselbalch() (Tris pH 8.0: 8.42 г Tris-HCl +
  5.64 г Tris base на 1 л 0.1 М).
- **main.py**: команда buffer приймає `--mw-acid`/`--mw-base` і друкує
  рецепт у грамах; команда nucleic приймає `--a280` (purity ratio +
  вердикт), друкує GC-склад і зворотний комплемент, а з `--na-mm` —
  сольовий Tm.
- 43 нові тести (усього 141): значення пораховані незалежно, з
  інваріантом revcomp(revcomp(s)) == s та фіксацією розходження
  Howley vs basic (~9.4 °C для 32-мера при 50 мМ).

### Примітка
Сольова формула для >14 нт (Howley 1979) НЕ збігається з calc_tm_basic
навіть при однакових 50 мМ — це різні емпіричні регресії, як і в самому
OligoCalc. Розходження зафіксовано тестом і пояснено в EXPLANATIONS.md
(розділ 9). У CLI сольовий Tm друкується лише коли `--na-mm` ≠ 50.

## [0.3.0] — 2026-12-03

### Додано
- `exceptions.py` — власна ієрархія винятків: `BioChemError` (базовий;
  успадковує `ValueError` задля сумісності зі старим кодом) та нащадки
  `InvalidRatioError`, `InvalidParameterError`, `InvalidSequenceError`.
  Усі модулі тепер піднімають типізовані винятки замість голого
  `ValueError`, а CLI ловить один клас `BioChemError`.
- `TubeResult` — frozen dataclass у `solutions.py`: `serial_dilution()`
  повертає об'єкти з іменованими полями (`row.concentration`) замість
  словників (`row["concentration"]`): підказки IDE, помилки опечаток
  ловляться на етапі розробки, результат неможливо випадково перезаписати.
- `tests/test_exceptions.py` — фіксує контракт ієрархії винятків.
- Тести `test_serial_returns_tube_results` та `test_tube_result_is_frozen`.

### Змінено
- `main.py`: вивід команди serial читає атрибути `TubeResult`; обробка
  помилок ловить `BioChemError` замість `ValueError`.
- Валідаційні тести тепер перевіряють конкретні типи винятків
  (сильніша перевірка, ніж просто `ValueError`).

### Несумісність API
- `serial_dilution()` більше не повертає словники: `row["concentration"]`
  треба замінити на `row.concentration`. Інше API не змінилось:
  усі винятки — нащадки `ValueError`, тому `except ValueError`
  продовжує працювати.

## [0.2.0] — 2026-12-03

### Додано
- Повний тестовий набір: **93 тести**, по одному файлу на модуль:
  `tests/test_units.py` (12), `tests/test_proteins.py` (11),
  `tests/test_nucleic_acids.py` (30), `tests/test_stats.py` (13),
  розширений `tests/test_solutions.py` (27).
- `tests/conftest.py` — централізоване налаштування `sys.path`
  (замінило дублювання хака в кожному тест-файлі).
- Тести-інваріанти: геометрична прогресія концентрацій у серійному
  розведенні, сума transfer + buffer у кожній пробірці,
  SEM = SD / sqrt(n) у статистиці.
- Валідація алфавіту послідовностей у `nucleic_acids.py`
  (див. «Виправлено»: з'явилась після того, як тести впіймали баг).

### Виправлено
- **nucleic_acids.py — calc_tm_wallace() та calc_tm_basic():** символи
  поза A/T/G/C (X, N, U, пробіли) мовчки ігнорувались у розрахунку Tm:
  'ATGX' давав той самий результат, що й 'ATG', — лаборант отримував
  неправильну температуру відпалу праймера. Тепер невідомі символи
  викликають `ValueError` з переліком знайдених.
- **nucleic_acids.py — calc_na_conc_od260():** приймала від'ємну
  оптичну густину і повертала від'ємну концентрацію (фізично
  беззмістовно). Тепер `ValueError`.

### Видалено
- `tests/test_others.py` — розбитий на чотири файли по модулях.

### Примітка до протоколу
За початковою домовленістю v0.2 мала не чіпати файли v0.1, але перший
прогін тестів виявив реальні баги в `nucleic_acids.py` (7 червоних
тестів). Випускати версію з падаючими тестами гірше, ніж зробити
мінімальний задокументований bugfix, тому виправлення увійшло у v0.2.
Решта файлів v0.1 — без жодної зміни.

## [0.1.0] — базова лінія

Перший робочий стан проєкту до введення повного тестового набору:
`core.py`, `units.py`, `solutions.py`, `proteins.py`, `nucleic_acids.py`,
`stats.py`, CLI `main.py`, тест-файли `test_solutions.py` та
`test_others.py` (39 тестів), `EXPLANATIONS.md`, `requirements.txt`.
