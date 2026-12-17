# BioChem Lab Calculator

Лабораторний CLI-помічник для рутинних біохімічних розрахунків. Написаний
на чистому Python з мінімальними залежностями. Створений як навчальний
проєкт, але готовий до щоденного використання в лабораторії.

## Можливості

- **Конвертація одиниць** — молярність ↔ масова концентрація (через `pint`,
  з захистом від помилок масштабу).
- **Розведення** — класичне `C1V1 = C2V2` та **серійні розведення**
  для N пробірок з лабораторною нотацією `1:2`, `1:5`, `1:10`.
- **Буфери** — об'єми кислоти/основи за рівнянням Гендерсона-Хассельбаха
  та рецепт у грамах сухих компонентів (`buffer_recipe`).
- **Бібліотека буферів (v0.9)** — pKa 12 поширених буферів, **готові
  рецепти PBS/TAE/TBE/TE/LB/SSC** на будь-який об'єм, **буферна ємність**
  за Van Slyke (β = 2.303·C·Ka·H/(Ka+H)²), **іонна сила** (I = 0.5·Σc·z²),
  **осмолярність** (Osm = Σc·n), **normality** (N = M·n_eq) та **%
  розчини** (w/v, v/v, w/w).
- **Нуклеїнові кислоти** — концентрація за OD260 (dsDNA/ssDNA/RNA),
  температура плавлення праймерів (Wallace, базова, сольова поправка
  за OligoCalc/Howley та **nearest-neighbor за SantaLucia 2004** з
  поправкою на формамід), GC-склад, зворотний комплемент та чистота
  препарату за співвідношенням A260/A280.
- **Олігонуклеотиди (v0.8)** — MW оліго за формулою IDT та перерахунок
  µМ ↔ нг/µл (ресуспендування синтезованого праймера).
- **Температура відпалу (v0.8)** — `T_a` за Rychlik (0.3·Tm_p + 0.7·Tm_прод − 14.9)
  або simple (Tm − 5 °C) для старту градієнта ПЦР.
- **Білки** — ε280 з самої послідовності за правилом Пейса
  (Trp/Tyr/дисульфіди), MW, заряд та ізоелектрична точка (pI),
  концентрації за A280 і A205 (метод Скопса), чистота A260/A280 та
  корекція Warburg-Christian на домішку нуклеїнових кислот.
- **Статистика та QC (v0.10)** — середнє/SD/SEM, лінійна регресія (МНК),
  **4PL для ELISA/RIA** (y = D + (A−D)/(1+(x/C)^B)), **LOD/LOQ** за ICH
  Q2(R1) (3.3·σ/slope та 10·σ/slope), **CV%** з рейтингом FDA (intra/
  inter/lloq/unstable), **виявлення викидів** (Граббс для нормальних
  n≤30, Діксон для малих n≤10), **поширення похибки** (Gaussian-наближення
  з чисельними частинними похідними), **тест Шапіро-Вілком** на нормальність.
- **Кінетика ферментів (v0.11, v0.14)** — рівняння **Michaelis-Menten**
  (predict + нелінійний fit Vmax/Km), лінеаризації **Lineweaver-Burk /
  Eadie-Hofstee / Hanes-Woolf**, **kcat = Vmax/[E]** та каталітична
  ефективність kcat/Km, **4 типи інгібування** (конкурентне/неконкурентне/
  безконкурентне/змішане з α=Ki'/Ki) + діагностика типу, температурна
  залежність: **Arrhenius Ea** та **Eyring TST** (ΔH‡, ΔS‡, ΔG‡).
- **Інгібувальна кінетика (v0.14)** — глобальний **нелінійний fit Ki** з
  даних v(S) при кількох [I] для конкурентного/неконкурентного/
  безконкурентного типів (спільні Vmax/Km/Ki, Cornish-Bowden 2012),
  **Cheng-Prusoff IC50 → Ki** для 4 типів (Yung-Chi & Prusoff 1973),
  **рівняння Хілла** для кооперативних ферментів (n, K0.5; позитивна/
  негативна кооперативність, Weiss 1997).
- **Клітинна культура (v0.12)** — підрахунок **камерою Горяєва** (Improved
  Neubauer) + життєздатність (Trypan blue), **час подвоєння** dt та µ,
  **посів** (T25/T75/T175/T225, 6/12/24/48/96-well), **кріопресервація**
  (DMSO+FBS+medium рецепт, thaw dilution), **MOI** + частка заражених за
  **Poisson** (1−e^−MOI).
- **PCR та qPCR (v0.12)** — **mastermix** на N реакцій (dNTP/MgCl₂/праймери/
  Taq/buffer/water з overhang), розведення праймерів (C1V1=C2V2),
  **ефективність qPCR** зі стандартної кривої (E = 10^(−1/slope) − 1),
  **маса ↔ копії** dsDNA (m·N_A/(bp·660)), **Ct → концентрація**,
  **ΔΔCt** (Livak 2^(−ΔΔCt) / Pfaffl з корекцією ефективності).
- **SDS-PAGE (v0.13)** — вибір **%T за MW-діапазоном** (Laemmli 1970:
  7-18%, градієнт 4-20% для широких), повний **рецепт resolving+stacking
  гелю** на N гелів, **Laemmli sample buffer** 2×/4×/6× (з SDS порошком
  для 4×/6×), **об'єм зразка для завантаження** у лунку.
- **Колориметрія білків (v0.13)** — **Bradford** (лінійна крива 1-20 µg
  BSA, slope/intercept/R²), **BCA** (4PL-регресія 20-2000 µg/mL,
  зворотна 4PL для концентрації зразка).
- **Перерахунок концентрацій (v0.13)** — **ppm → M** (з корекцією
  густини), **%w/v ↔ M** (round-trip стабільний), **питома активність**
  U/мг (IUBMB).
- **ELISA (v0.13)** — **коатинг** планшета антигеном (target µg/mL ×
  wells + запас), **розведення антитіл** 1:k з авто-проміжним при
  V_stock < 1 µL, **блокуючий буфер** (BSA/skim_milk з попередженням
  про casein для фосфо-епітопів).
- **UX** — rich-таблиця серійного розведення, `--json` для скриптів та
  пайплайнів, аргументи з одиницями ("10 uM", "100 ng/ul", "500 ml").

## Встановлення

```bash
# 1. Створити та активувати віртуальне середовище
python3 -m venv .venv
source .venv/bin/activate        # Linux/macOS
# .venv\Scripts\activate         # Windows

# 2. Встановити пакет (v0.6: pyproject.toml + entry point)
pip install -e ".[dev]"          # з dev-залежностями (pytest, ruff, mypy)
# або просто:
pip install -e .                 # лише runtime-залежності
```

Після встановлення доступні три способи запуску:
- `biochem-calc <command>` — entry point (рекомендовано для пайплайнів);
- `python -m biochem_calc <command>` — модульний виклик без встановлення;
- імпорт як бібліотека: `from biochem_calc import dilution_c1v1, parse_quantity`.

## Веб-інтерфейс

Поруч із CLI є веб-застосунок на Flask (`biochem_calc_web/`). Він не містить
власної логіки обчислень: кожен розрахунок виконується викликом
`python -m biochem_calc <команда> ... --json`. Список команд, аргументів та
їхніх типів будується **автоматично з argparse-парсера CLI**, тож нова команда
у `main.py` з'являється у вебі без змін коду (до модуля «Інше», доки її не
додано до `MODULE_LAYOUT` у `biochem_calc_web/config.py`).

```bash
pip install -r requirements.txt     # включно з Flask
python biochem_calc_web/run.py      # відкриє http://127.0.0.1:8000/
```

Змінні середовища (необов'язкові): `PORT`, `SECRET_KEY`, `BIOCHEM_TIMEOUT`,
`BIOCHEM_CMD` / `BIOCHEM_MODULE` (як запускати CLI), `FLASK_DEBUG=1`.
Тести веб-частини: `pytest tests/test_web.py`.

## Використання

```bash
# Конвертація: одиниці можна писати прямо в аргументі
biochem-calc units --molarity "10 mM" --mw 500

# Розведення: 10 uM стоку до 1 uM, 100 мл — pint конвертує масштаб
biochem-calc dilution --c1 "10 uM" --c2 "1 uM" --v2 "100 ml"

# Голі числа працюють як раніше (одиниці "ті самі, що на вході")
biochem-calc dilution --c1 10 --c2 1 --v2 100

# Машиночитний JSON (помилки теж JSON — у stderr)
biochem-calc serial --start "1000 uM" --ratio 1:5 --steps 6 --json

# Серійне розведення: 1:5, 6 пробірок по 100 мкл, старт 1000 мкМ
biochem-calc serial --start 1000 --ratio 1:5 --steps 6 --volume 100

# Буфер Tris pH 8.0 (pKa 8.06), 0.1 M, 1 Л — об'єми та наважки у грамах
biochem-calc buffer --ph 8.0 --pka 8.06 --c_total 0.1 --v_total 1.0 \
    --mw-acid 157.6 --mw-base 121.14

# Готовий рецепт PBS на 500 мл (v0.9)
biochem-calc buffer-recipe --name PBS --volume-l 0.5

# Буферна ємність Tris 25 мМ при pH 8.0 (v0.9)
biochem-calc capacity --ph 8.0 --buffer tris --c-total 0.025

# Іонна сила фізіологічного розчину (v0.9)
biochem-calc ionic --ion "Na+:0.137" --ion "Cl-:0.137"

# Осмолярність 0.9% NaCl (v0.9) — ~308 мОсм/л, ізотонічний
biochem-calc osm --solute "NaCl:0.154:2"

# Normality 0.1 M H2SO4 (v0.9) — 0.2 N (2 еквіваленти)
biochem-calc normality --molarity 0.1 --equivalents 2

# 5% глюкози w/v (v0.9)
biochem-calc percent --kind wv --mass 5 --volume 100

# Статистика: mean/SD/SEM (v0.10)
biochem-calc stats --data 1.0 2.0 3.0 4.0 5.0

# Лінійна регресія для калібрувальної кривої (v0.10)
biochem-calc stats --data 0 0 0 0 0 --x 1 2 3 4 5 --y 10 19 31 42 50

# 4PL для ELISA-калібрування (v0.10)
biochem-calc 4pl --x 0.5 1 2 5 10 20 50 --y 2.6 2.55 2.4 1.3 0.4 0.15 0.1

# LOD/LOQ за ICH Q2(R1) (v0.10)
biochem-calc lod-loq --slope 100 --sd-blank 1.5

# CV% з рейтингом FDA (v0.10)
biochem-calc cv --data 10.0 10.2 9.9 10.1 10.0

# Виявлення викида: Граббс (v0.10)
biochem-calc grubbs --data 1.0 1.1 0.9 1.0 1.05 5.0

# Виявлення викида: Діксон для малих вибірок (v0.10)
biochem-calc dixon --data 10.0 10.1 10.2 10.1 25.0

# Поширення похибки: σ(xy) (v0.10)
biochem-calc propagation --formula "x*y" --var "x:2.0:0.1" --var "y:3.0:0.05"

# Тест на нормальність Шапіро-Вілком (v0.10)
biochem-calc normality-test --data 1.0 2.0 3.0 4.0 5.0

# Michaelis-Menten: передбачити v за Vmax/Km (v0.11)
biochem-calc kinetics --substrate 0 5 10 20 100 --vmax 100 --km 10

# Fit Vmax/Km з даних v(S) (v0.11)
biochem-calc kinetics --substrate 0.5 1 2 5 10 20 50 \
  --rate 4.5 8.3 14.3 25 33.3 40 45.5

# Lineweaver-Burk (або --method eadie-hofstee / hanes-woolf) (v0.11)
biochem-calc lb-plot --substrate 1 2 5 10 20 --rate 8.3 14.3 25 33.3 40

# kcat = Vmax/[E] та kcat/Km (v0.11)
biochem-calc kcat --vmax 1e-6 --enzyme-conc 2e-9 --km 1e-4

# Інгібування: уявні Vmax/Km за типом (v0.11)
biochem-calc inhibition --vmax 100 --km 10 --inhibitor 20 --ki 5 \
  --inhibition-type competitive

# Класифікація типу інгібування за Vmax_app/Km_app (v0.11)
biochem-calc inhibition --vmax 100 --km 10 --classify --vmax-app 100 --km-app 50

# Arrhenius Ea (або --method eyring для ΔH/ΔS) (v0.11)
biochem-calc arrhenius --temps 293 298 303 310 --rates 0.1 0.15 0.22 0.35

# Fit Ki за даними v(S) при кількох [I] (v0.14)
# 3 криві: [I]=0, 1.5, 3 мкМ, по 4 [S] кожна (12 точок)
biochem-calc ki-fit --substrates 1 2 4 8 1 2 4 8 1 2 4 8 \
  --velocities 3.33 5 6.67 7.5 1.82 2.86 4 4.7 1.11 1.82 2.67 3.33 \
  --inhibitors 0 0 0 0 1.5 1.5 1.5 1.5 3 3 3 3 --inhibition-type competitive

# Cheng-Prusoff: IC50 → Ki для конкурентного (Ki = IC50/(1+[S]/Km)) (v0.14)
biochem-calc cheng-prusoff --ic50 10 --substrate 10 --km 5

# Рівняння Хілла: кооперативна кінетика n, K0.5 (v0.14)
biochem-calc hill --substrates 0.2 0.5 1 2 4 8 16 \
  --velocities 0.025 0.146 0.5 1.486 3.902 6.78 8.756

# Підрахунок клітин камерою Горяєва (4 квадрати, Trypan 1:1) (v0.12)
biochem-calc cell-count --live 50 55 48 52 --dead 5 3 2 4 --dilution 2 --volume 5

# Час подвоєння: 1e5 → 8e5 за 48 год (v0.12)
biochem-calc doubling-time --n0 1e5 --n 8e5 --hours 48

# Посів T75: 1e4 клітин/см² (v0.12)
biochem-calc seeding --vessel T75 --density 1e4 --stock-density 5e5 --medium 10

# Freeze medium на 2 пробірки (10% DMSO + 40% FBS + 50% medium) (v0.12)
biochem-calc freeze --total-cells 2e6 --vials 2 --dmso-pct 10 --fbs-pct 40

# MOI та частка заражених за Poisson (v0.12)
biochem-calc moi --pfu-per-ml 1e8 --virus-volume 0.1 --cell-count 1e6

# PCR mastermix на 10 реакцій по 50 мкл (v0.12)
biochem-calc pcr-mastermix --n-reactions 10 --reaction-vol 50 --overhang 10

# Розведення праймера 100 → 10 µM у 200 мкл (v0.12)
biochem-calc primer-dilution --stock 100 --target 10 --target-vol 200

# qPCR: Ct → концентрація за стандартною кривою (v0.12)
biochem-calc qpcr-ct --ct 20 --slope -3.32 --intercept 35

# ΔΔCt відносної експресії (Livak, E=100%) (v0.12)
biochem-calc fold-change --ct-target-sample 20 --ct-ref-sample 15 \
  --ct-target-control 22 --ct-ref-control 15

# % акриламіду для MW-діапазону 30-100 kDa (Laemmli) (v0.13)
biochem-calc gel-percent --mw-min 30 --mw-max 100

# Рецепт SDS-PAGE 12% на 2 гелі 1 мм (v0.13)
biochem-calc sds-recipe --percent-t 12 --num-gels 2 --thickness 1.0

# Laemmli sample buffer 4× на 1 мл (з SDS порошком) (v0.13)
biochem-calc sample-buffer --conc-x 4 --volume 1000

# Об'єм зразка для завантаження 2 µg (stock 5 мг/мл, 4× SB) (v0.13)
biochem-calc sample-load --target-ug 2 --sample-conc 5 --sb-conc 4 --total-load 15

# Bradford: концентрація за OD595 + стандартна крива (v0.13)
biochem-calc bradford --standards "1:0.07 5:0.27 10:0.52 15:0.77 20:1.02" --od 0.5

# BCA: концентрація за OD562 + 4PL крива (v0.13)
biochem-calc bca --standards "20:0.05 100:0.24 250:0.55 500:1.0 1000:1.5 2000:1.98" --od 1.0

# 100 ppm NaCl → молярність (v0.13)
biochem-calc ppm-to-molarity --ppm 100 --mw 58.44

# 0.9% NaCl → молярність (фізіологічний розчин, 154 мM) (v0.13)
biochem-calc pct-to-molarity --direction to-molarity --pct 0.9 --mw 58.44

# Питома активність ферменту (5 U у 0.2 мг = 25 U/мг) (v0.13)
biochem-calc specific-activity --activity 5 --mass 0.2

# Коатинг ELISA 96-луночного планшета (2 µg/mL, stock 1 мг/мл) (v0.13)
biochem-calc elisa-coat --target-conc 2 --wells 96 --stock 1

# Розведення антитіла 1:1000 у 10 мл (v0.13)
biochem-calc antibody-dilution --stock 1 --dilution 1000 --volume 10000

# Блокуючий буфер 5% BSA у 20 мл (v0.13)
biochem-calc blocker --blocker-type BSA --pct 5 --volume 20

# ДНК: концентрація, чистота A260/A280, Tm, GC та зворотний комплемент
biochem-calc nucleic --od260 0.45 --a280 0.25 --type dsDNA --seq ATGCATGCATGCAT

# Tm з поправкою на сіль: 100 мМ Na+
biochem-calc nucleic --seq ATGCCGTAAGGCTTAATGCGC --na-mm 100

# Nearest-neighbor Tm (SantaLucia 2004) — точніше за Wallace/basic
biochem-calc nucleic --seq GCGTGAACTG --nn

# Tm з поправкою на формамід (SSCP/denaturing PAGE)
biochem-calc nucleic --seq GCGTGAACTG --nn --formamide 50

# MW олігонуклеотиду та перерахунок µМ -> нг/µл
biochem-calc oligo --seq GCGTGAACTG --um 0.25

# Зворотній перерахунок: 100 нг/µл -> µМ
biochem-calc oligo --seq GCGTGAACTG --ng-ul 100

# Температура відпалу: Rychlik (з послідовністю продукту)
biochem-calc anneal --primer-seq GCGTGAACTG --product-seq ATGCATGCATGCATGC

# T_a simple (без послідовності продукту) — старт градієнта ПЦР
biochem-calc anneal --primer-seq GCGTGAACTG --method simple

# Білок: MW, ε280 (Пейс), pI, заряд — і концентрація за A280
biochem-calc protein --seq MWCCSSY --a280 0.5

# Дисульфіди явно (усі відновлені) + концентрація за A205 (Скопс)
biochem-calc protein --seq WCCY --disulfides free --a205 0.31

# Чистота білкового зразку та корекція Warburg-Christian
biochem-calc protein --a260 0.4 --a280 0.8
```

## Тести та якість коду

```bash
pytest -q                      # 653 тестів
ruff check biochem_calc/ tests/   # лінтер
ruff format --check biochem_calc/ tests/  # перевірка формату
mypy biochem_calc/             # статична типізація
```

653 тестів, по одному файлу на модуль; `pyproject.toml` централізує налаштування
pytest/ruff/mypy, тести можна запускати з кореня проєкту:

```bash
pytest -v          # з кореня проєкту (testpaths = ["tests"])
```

Тестування будується на трьох прийомах: параметризовані значення з
реальних речовин (глюкоза, NaCl, BSA), тести-інваріанти (геометрична
прогресія концентрацій, сума об'ємів) і повне покриття шляхів помилок.
Валідація алфавіту послідовностей (A/T/G/C) з'явилась саме після того,
як тести впіймали баг: символи `X`/`N`/`U` мовчки ігнорувались у
розрахунку Tm. Валідаційні тести перевіряють конкретні типи винятків
з `exceptions.py` (`InvalidRatioError`, `InvalidSequenceError`),
а не просто `ValueError`. Числові очікування для формул v0.4 (наважки
Tris, Tm за Howley) зашиті незалежно порахованими константами, щоб
тести не були циркулярними; pI з v0.7 звірений із зовнішньою контрольною
точкою (pI(ADK) = 6.34 за шкалою EMBOSS, peptidechemistry.org).
Nearest-neighbor Tm з v0.8 звіряється з незалежним перерахунком
ΔH°/ΔS° (без залежності від Biopython), а таблиця NN_DNA_TABLE
відтворена 1:1 з Bio.SeqUtils.MeltingTemp.DNA_NN4.

## Структура проєкту

```
biochem_calc/                      # корінь проєкту
├── pyproject.toml                 # метадані, entry point, конфіг pytest/ruff/mypy
├── requirements.txt               # runtime-залежності (для сумісності)
├── README.md
├── CHANGELOG.md                   # Журнал змін по версіях (v0.1 -> ...)
├── EXPLANATIONS.md                # Лекція: під капотом формул
├── ROADMAP.md                     # План розвитку v0.14–v0.25
├── biochem_calc/                  # імпортований пакет
│   ├── __init__.py                # Експорт основних функцій + __version__
│   ├── __main__.py                # python -m biochem_calc
│   ├── core.py                    # Константи (MW, коефіцієнти, маси амінокислот)
│   ├── exceptions.py              # Ієрархія винятків: BioChemError та нащадки
│   ├── units.py                   # Конвертація одиниць через pint + parse_quantity
│   ├── solutions.py               # Розведення, серійні розведення (TubeResult), буфери, pKa-бібліотека, ємність, I, осмолярність, %, рецепти PBS/TAE/TBE/TE/LB/SSC
│   ├── proteins.py                # Пейс ε280, pI/заряд, A205, Warburg-Christian
│   ├── nucleic_acids.py           # OD260, Tm (Wallace/basic/Howley/SantaLucia), MW оліго, T_a, формамід
│   ├── stats.py                   # Статистика, регресія, 4PL, LOD/LOQ, CV%, Граббс/Діксон, propagation, Шапіро-Вілк
│   ├── kinetics.py                # MM, LB/EH/HW, kcat, інгібування (4 типи), fit Ki (3 типи), Cheng-Prusoff, Hill, Arrhenius/Eyring
│   ├── assays.py                  # ELISA: коатинг, розведення антитіл, блокуючий буфер
│   ├── cell_culture.py            # Гемоцитометр, viability, doubling time, seeding, freeze/thaw, MOI/Poisson
│   ├── electrophoresis.py         # SDS-PAGE: %T за MW, рецепт гелю, Laemmli SB, sample load
│   ├── pcr.py                     # mastermix, primer dilution, qPCR efficiency, mass↔copies, Ct→conc, ΔΔCt
│   └── main.py                    # CLI інтерфейс (compute_*/render_*)
└── tests/
    ├── conftest.py                # Спільні фікстури (sys.path-хак прибрано у v0.6)
    ├── test_exceptions.py         # Ієрархія винятків: контракт проєкту
    ├── test_solutions.py          # Розведення, серійні, буфери, pKa, ємність, I, осмолярність, %, рецепти
    ├── test_units.py              # Конвертації + parse_quantity + round-trip
    ├── test_proteins.py           # A280/A205, Пейс, pI, Warburg-Christian, чистота
    ├── test_nucleic_acids.py      # OD260, Tm (Wallace/basic/Howley/NN), MW оліго, T_a, формамід
    ├── test_stats.py              # SD/SEM, регресія, 4PL, LOD/LOQ, CV%, Граббс/Діксон, propagation, Шапіро-Вілк
    ├── test_kinetics.py           # MM predict/fit, LB/EH/HW, kcat, інгібування, fit Ki, Cheng-Prusoff, Hill, Arrhenius/Eyring
    ├── test_cell_culture.py       # Гемоцитометр, viability, doubling time, seeding, freeze, MOI/Poisson
    ├── test_pcr.py                # mastermix, primer dilution, qPCR eff, mass↔copies, ΔΔCt
    ├── test_electrophoresis.py    # %T за MW, рецепт гелю, Laemmli SB, sample load
    ├── test_assays.py             # ELISA: coat, antibody dilution, blocker
    └── (+ Bradford/BCA у test_proteins, +ppm/pct/SA у test_solutions)
```

## Деталі реалізації

Пояснення фізики та хімії за кожною формулою — у файлі
[EXPLANATIONS.md](EXPLANATIONS.md). Цей документ не лише описує *що*
робить код, а й *чому* там стоять саме ті числа, які обмеження мають
апроксимації, та де знаходяться пастки для необережного лаборанта.

## Дорожня карта

План розвитку на наступні версії (v0.14–v0.25) — у файлі
[ROADMAP.md](ROADMAP.md). Розбитий на три пріоритети:

- **Критичні лабораторні бази** — enzyme kinetics (v0.14), PCR/qPCR
  дизайн праймерів (v0.15), buffer design з активностями (v0.16),
  статистичне розширення ANOVA + непараметрика (v0.17);
- **Спеціалізовані пакети** — mass spec & spectroscopy (v0.18),
  chromatography (v0.19), molecular cloning (v0.20), розширення cell
  culture (v0.21);
- **Біофізика/DMPK + QoL** — biophysics (v0.22), pharmacology (v0.23),
  reporting & export (v0.24), plate & experiment design (v0.25).

Кожна нова функція розширює існуючий модуль без дублювання API, має
мінімум 3 тести, запис у CHANGELOG та розділ у EXPLANATIONS.

## Ліцензія

Навчальний проєкт. Використовуй вільно.
