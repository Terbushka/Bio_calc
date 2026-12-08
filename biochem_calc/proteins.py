"""Розрахунки для білків (v0.7).

П'ять груп функцій:

* концентрація за A280 за Бером-Ламбертом — `calc_protein_conc_a280`;
* концентрація за A205 (метод Скопса) — `calc_protein_conc_a205`, та
  з корекцією на домішку нуклеїнових кислот (Warburg-Christian) —
  `calc_protein_conc_a280_a260`;
* молекулярна вага за послідовністю — `calc_mw_from_sequence`;
* ε280 з самої послідовності за правилом Пейса — `extinction_coeff_280`
  (не потрібно шукати ε у статті: досить порахувати Trp/Tyr/Cys);
* заряд та ізоелектрична точка за шкалою pKa EMBOSS — `net_charge`
  і `isoelectric_point`.

Чистота білкового зразку: `protein_purity_ratio` + `interpret_protein_purity`
(дзеркало nucleic_acids.purity_ratio — там високе A260/A280 означає чисту
НК, тут навпаки: чим нижче, тим чистіший білок).
"""

from dataclasses import dataclass

from biochem_calc.core import (
    AA_MASSES,
    EPS_A205_MASS,
    EPS_CYSTINE_280,
    EPS_TRP_280,
    EPS_TYR_280,
    PKA_ACIDIC,
    PKA_BASIC,
    PKA_C_TERM,
    PKA_N_TERM,
    WARBURG_CHRISTIAN_A260,
    WARBURG_CHRISTIAN_A280,
    WATER_MW,
)
from biochem_calc.exceptions import InvalidParameterError, InvalidSequenceError
from biochem_calc.stats import four_pl_fit, linear_regression


def _validate_sequence(sequence: str) -> str:
    """Валідація алфавіту послідовності: регістр не має значення.

    Три функції модулі (MW, ε280, заряд) перевіряють вхід однаково, і
    хелпер гарантує, що "мовчки ігнорований X" — баг v0.1, впійманий
    тестами v0.2 для Tm ДНК, — не повернеться через білкову гілку.
    """
    sequence = sequence.upper()
    if not sequence:
        raise InvalidSequenceError("Послідовність не може бути порожньою")
    if not all(aa in AA_MASSES for aa in sequence):
        unknown = {aa for aa in sequence if aa not in AA_MASSES}
        raise InvalidSequenceError(f"Невідомі амінокислоти: {sorted(unknown)}")
    return sequence


# ---------- концентрації ----------


def calc_protein_conc_a280(
    absorbance: float, extinction_coeff: float, path_length: float = 1.0
) -> float:
    """Розрахунок концентрації білка за законом Бера-Ламберта.

    A = eps * c * l  =>  c = A / (eps * l)

    Args:
        absorbance: Оптична густина при 280 нм.
        extinction_coeff: Молярний коефіцієнт екстинкції (M^-1 см^-1).
        path_length: Довжина шляху кювети в см (зазвичай 1.0).

    Returns:
        Концентрація у М (моль/л).

    Raises:
        InvalidParameterError: Якщо extinction_coeff або path_length <= 0.
    """
    if extinction_coeff <= 0 or path_length <= 0:
        raise InvalidParameterError("Коефіцієнт та довжина шляху мають бути > 0")
    return absorbance / (extinction_coeff * path_length)


def calc_protein_conc_a205(
    absorbance: float,
    path_length: float = 1.0,
    extinction_coeff: float = EPS_A205_MASS,
) -> float:
    """Концентрація білка за A205 (метод Скопса, Rice Bios211).

    c (мг/мл) = A205 / (eps205 * l), де eps205 = 31 (мг/мл)^-1 см^-1 —
    середнє для білків. Пептидні зв'язки поглинають на 205 нм на порядок
    сильніше, ніж ароматичні залишки на 280 нм, тому метод годиться для
    розведених зразків і білків без Trp/Tyr. Нуклеїнові кислоти на 205 нм
    майже невидимі — зразок із домішкою ДНК тут бреше менше, ніж на A280.

    Args:
        absorbance: Оптична густина при 205 нм.
        path_length: Довжина шляху кювети в см.
        extinction_coeff: Питомий ε205 ((мг/мл)^-1 см^-1); 31 — середнє.

    Returns:
        Концентрація у мг/мл (не в М: ε205 — масовий коефіцієнт).

    Raises:
        InvalidParameterError: Якщо path_length або extinction_coeff <= 0.
    """
    if extinction_coeff <= 0 or path_length <= 0:
        raise InvalidParameterError("Коефіцієнт та довжина шляху мають бути > 0")
    return absorbance / (extinction_coeff * path_length)


def calc_protein_conc_a280_a260(
    a280: float, a260: float, path_length: float = 1.0
) -> float:
    """Концентрація білка з корекцією на домішку нуклеїнових кислот.

    Warburg-Christian (у викладі Layne 1957, Methods Enzymol 3:447):

        c (мг/мл) = (1.55 * A280 - 0.76 * A260) / l

    НК поглинають на обох довжинах хвиль; пара коефіцієнтів віднімає
    їх внесок, не потребуючи ні ε білка, ні кількості домішки. Для
    чистого зразка сходиться з A280-методом.

    Args:
        a280: Оптична густина при 280 нм.
        a260: Оптична густина при 260 нм.
        path_length: Довжина шляху кювети в см.

    Returns:
        Концентрація у мг/мл.

    Raises:
        InvalidParameterError: Якщо path_length <= 0.
    """
    if path_length <= 0:
        raise InvalidParameterError("Довжина шляху має бути > 0")
    return (WARBURG_CHRISTIAN_A280 * a280 - WARBURG_CHRISTIAN_A260 * a260) / path_length


# ---------- молекулярна вага ----------


def calc_mw_from_sequence(sequence: str) -> float:
    """Розрахунок молекулярної ваги білка за амінокислотною послідовністю.

    Реакція конденсації: при утворенні кожного пептидного зв'язку
    відщеплюється молекула води (H2O, 18.015 Da). Для ланцюга з N
    амінокислот утворюється N-1 пептидних зв'язків.

    Args:
        sequence: Послідовність у однолітерному коді (напр. "MKTAYIAK").

    Returns:
        Молекулярна вага в Da.

    Raises:
        InvalidSequenceError: Якщо послідовність порожня або містить
            невідомі амінокислоти.
    """
    sequence = _validate_sequence(sequence)
    mw_sum = sum(AA_MASSES[aa] for aa in sequence)
    return mw_sum - (len(sequence) - 1) * WATER_MW


# ---------- ε280 за правилом Пейса ----------


@dataclass
class ExtinctionCoeffResult:
    """Розрахунок ε280 за Пейсом: числа і лічильники хромофорів.

    eps_molar — головне число (M^-1 см^-1) для Бера-Ламберта; eps_mass —
    той самий коефіцієнт у масових одиницях ((мг/мл)^-1 см^-1):
    A = eps_mass * c(мг/мл) * l. Зручно, коли ε у статті подано "на мг".
    """

    eps_molar: float
    eps_mass: float
    mw: float
    n_trp: int
    n_tyr: int
    n_cys: int
    n_cystine: int


def extinction_coeff_280(
    sequence: str, disulfides: str | int = "all"
) -> ExtinctionCoeffResult:
    """ε280 за правилом Пейса (Pace et al. 1995, Protein Sci 4:2411):

        eps280 (M^-1 см^-1) = #Trp * 5500 + #Tyr * 1490 + #cystine * 125

    Формула виведена на 116 виміряних ε для 80 білків і надійна для
    нативного білка у воді; для білків без Trp похибка зростає (застереження
    самих авторів). "Cystine" — дисульфідний місток (пара Cys), а не вільний
    цистеїн: непарний залишок лишається без пари і не дає внеску.

    Args:
        sequence: Послідовність у однолітерному коді.
        disulfides: "all" — всі Cys парами (n_cystine = n_cys // 2);
            "free" — усі відновлені (0); або явне число містків.

    Returns:
        ExtinctionCoeffResult: eps_molar, eps_mass, mw та лічильники
        Trp/Tyr/Cys/дисульфідів.

    Raises:
        InvalidSequenceError: Порожня послідовність або невідомі букви.
        InvalidParameterError: disulfides не "all"/"free"/ціле число,
            або містків більше, ніж пар Cys (n_cys // 2).
    """
    sequence = _validate_sequence(sequence)
    n_trp = sequence.count("W")
    n_tyr = sequence.count("Y")
    n_cys = sequence.count("C")
    max_cystine = n_cys // 2

    if disulfides == "all":
        n_cystine = max_cystine
    elif disulfides == "free":
        n_cystine = 0
    else:
        try:
            n_cystine = int(str(disulfides))
        except ValueError as e:
            raise InvalidParameterError(
                f'disulfides: "all", "free" або ціле число 0..{max_cystine}, '
                f"отримано {disulfides!r}"
            ) from e
        if not 0 <= n_cystine <= max_cystine:
            raise InvalidParameterError(
                f"Дисульфідних містків може бути 0..{max_cystine} "
                f"(Cys залишків: {n_cys}); отримано {n_cystine}"
            )

    eps_molar = n_trp * EPS_TRP_280 + n_tyr * EPS_TYR_280 + n_cystine * EPS_CYSTINE_280
    mw = calc_mw_from_sequence(sequence)
    return ExtinctionCoeffResult(
        eps_molar=eps_molar,
        eps_mass=eps_molar / mw,
        mw=mw,
        n_trp=n_trp,
        n_tyr=n_tyr,
        n_cys=n_cys,
        n_cystine=n_cystine,
    )


# ---------- заряд та pI ----------


def net_charge(sequence: str, ph: float) -> float:
    """Сумарний заряд білка при заданому pH (шкала pKa EMBOSS).

    Кожна іонізована група несе дробовий заряд за Гендерсоном-
    Хассельбахом: основна +1/(1 + 10^(pH-pKa)), кисла
    -1/(1 + 10^(pKa-pH)). Заряд монотонно спадає з pH — саме на цій
    монотонності тримається пошук pI бісекцією.

    Args:
        sequence: Послідовність у однолітерному коді.
        ph: pH розчину.

    Returns:
        Заряд у одиницях елементарного заряду (може бути дробовим).

    Raises:
        InvalidSequenceError: Порожня послідовність або невідомі букви.
    """
    sequence = _validate_sequence(sequence)
    charge = 1.0 / (1.0 + 10.0 ** (ph - PKA_N_TERM))
    charge -= 1.0 / (1.0 + 10.0 ** (PKA_C_TERM - ph))
    for aa, pka in PKA_BASIC.items():
        charge += sequence.count(aa) / (1.0 + 10.0 ** (ph - pka))
    for aa, pka in PKA_ACIDIC.items():
        charge -= sequence.count(aa) / (1.0 + 10.0 ** (pka - ph))
    return charge


def isoelectric_point(sequence: str, tolerance: float = 1e-6) -> float:
    """pI — pH, за якого сумарний заряд білка дорівнює нулю.

    Заряд монотонний за pH, тому бісекція на [0, 14] гарантовано
    знаходить єдиний корінь — той самий підхід, що в інструментах
    покоління EMBOSS. Шкала pKa дає типовy невизначеність ±0.2-0.5 pH
    (порівняння шкал — peptidechemistry.org): pI — якісний дескриптор
    балансу заряду, а не константа.

    Args:
        sequence: Послідовність у однолітерному коді.
        tolerance: Точність pH, за якої бісекція зупиняється.

    Returns:
        pI у одиницях pH.

    Raises:
        InvalidSequenceError: Порожня послідовність або невідомі букви.
    """
    lo, hi = 0.0, 14.0
    while hi - lo > tolerance:
        mid = (lo + hi) / 2.0
        if net_charge(sequence, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


# ---------- чистота білкового зразку ----------


def protein_purity_ratio(a260: float, a280: float) -> float:
    """A260/A280 для білкового зразку: чистий білок дає ~0.5-0.6.

    Дзеркало nucleic_acids.purity_ratio_a260_a280: там ratio ~1.8-2.0
    означає чисту нуклеїнову кислоту, тут навпаки — чим нижчий ratio,
    тим чистіший білок (Trp/Tyr поглинають на 280 нм сильніше, ніж
    будь-що в білку на 260 нм).

    Args:
        a260: Оптична густина при 260 нм.
        a280: Оптична густина при 280 нм.

    Returns:
        Відношення A260/A280 (безрозмірне).

    Raises:
        InvalidParameterError: Якщо a280 <= 0 (ділення) або a260 < 0.
    """
    if a280 <= 0:
        raise InvalidParameterError("A280 має бути > 0")
    if a260 < 0:
        raise InvalidParameterError("A260 не може бути від'ємним")
    return a260 / a280


def interpret_protein_purity(ratio: float) -> str:
    """Вердикт щодо чистоти білка за співвідношенням A260/A280.

    Пороги: < 0.6 — чистий білок (Trialtus Bioscience); 0.6-0.8 —
    прийнятно, помітний внесок НК; > 0.8 — значна домішка нуклеїнових
    кислот (консенсус практичних керівництв; деталі — EXPLANATIONS.md).
    """
    if ratio < 0.6:
        return "чистий білок, домішка нуклеїнових кислот мінімальна"
    if ratio <= 0.8:
        return "прийнятно, але помітний внесок нуклеїнових кислот"
    return (
        "значна домішка нуклеїнових кислот: A280 завищено, "
        "скористайтеся корекцією Warburg-Christian"
    )


# ---------- колориметрія білків: Bradford / BCA (v0.13) ----------


@dataclass(frozen=True)
class BradfordCurveResult:
    """Стандартна крива Bradford (лінійна у 1-20 µg BSA).

    Модель: OD595 = slope × mass_ug + intercept. У лінійному діапазоні
    (1-20 µg) Bradford дає пряму; поза ним — плато (насичення барвника).
    """

    slope: float  # OD/µg
    intercept: float  # OD при 0 µg (бланк)
    r_squared: float  # якість регресії, > 0.98 — добре
    linear_range_ug: tuple[float, float]  # (min, max) µg


def bradford_standard_curve(
    standards: list[tuple[float, float]],
) -> BradfordCurveResult:
    """Побудувати стандартну криву Bradford за BSA точками.

    Bradford (1976) Anal Biochem 72:248-254: Coomassie G-250 зв'язується з
    Arg/Lys/Phe/Trp, перехід 465→595 нм. Лінійний діапазон 1-20 µg BSA у
    1 мл реагенту. За межами 20 µg — насичення; < 1 µg — шум бланка.

    Args:
        standards: Список (mass_µg, OD595), ≥ 4 точки, mass > 0.

    Returns:
        BradfordCurveResult зі slope, intercept, R², linear_range.

    Raises:
        InvalidParameterError: < 4 точок, mass ≤ 0, або всі OD однакові.
    """
    if len(standards) < 4:
        raise InvalidParameterError("потрібно ≥ 4 точки для регресії")
    masses = [s[0] for s in standards]
    ods = [s[1] for s in standards]
    if any(m <= 0 for m in masses):
        raise InvalidParameterError("усі mass_µg мають бути > 0")
    if len(set(ods)) < 2:
        raise InvalidParameterError("усі OD однакові — перевірте піпетування")

    reg = linear_regression(masses, ods)
    return BradfordCurveResult(
        slope=reg["slope"],
        intercept=reg["intercept"],
        r_squared=reg["r_squared"],
        linear_range_ug=(min(masses), max(masses)),
    )


@dataclass(frozen=True)
class BradfordConcResult:
    """Концентрація білка за OD595 зразка через Bradford криву."""

    mass_ug: float  # µg у кюветі
    conc_mg_ml: float  # мг/мл у вихідному зразку
    in_linear_range: bool  # чи OD у лінійному діапазоні
    note: str


def bradford_conc_from_od595(
    od_sample: float,
    curve: BradfordCurveResult,
    sample_volume_ul: float = 10.0,
    assay_volume_ml: float = 1.0,
    dilution_factor: float = 1.0,
) -> BradfordConcResult:
    """Концентрація білка за OD595 зразка через Bradford криву.

    mass_ug = (od_sample − intercept) / slope × dilution.
    conc_mg_ml = mass_ug / sample_volume_ul × 1000 (перерахунок на
    початковий об'єм зразка, бо в кюветі він розведений в assay_volume).

    Args:
        od_sample: OD595 зразка.
        curve: BradfordCurveResult (з bradford_standard_curve).
        sample_volume_ul: Об'єм зразка, доданого в кювету (мкл).
        assay_volume_ml: Загальний об'єм у кюветі (мл, default 1.0).
        dilution_factor: Якщо зразок попередньо розведено (default 1).

    Returns:
        BradfordConcResult з mass_ug, conc_mg_ml, in_linear_range, note.

    Raises:
        InvalidParameterError: od < 0, або sample_volume ≤ 0.
    """
    if od_sample < 0:
        raise InvalidParameterError("od_sample не може бути < 0")
    if sample_volume_ul <= 0 or assay_volume_ml <= 0:
        raise InvalidParameterError("об'єми мають бути > 0")
    if dilution_factor <= 0:
        raise InvalidParameterError("dilution_factor має бути > 0")

    mass_ug = (od_sample - curve.intercept) / curve.slope * dilution_factor
    # conc у кюветі = mass_ug / assay_volume_ml (мкг/мл = мг/л)
    # Перерахуємо на вихідний зразок: conc_original = conc_cuvette × assay/sample
    conc_cuvette_ug_ml = mass_ug / assay_volume_ml
    # conc у зразку = conc_cuvette × (assay_volume / sample_volume), у мг/мл
    conc_mg_ml = (conc_cuvette_ug_ml * assay_volume_ml / sample_volume_ul) / 1000.0

    lo, hi = curve.linear_range_ug
    in_range = lo <= mass_ug <= hi
    if not in_range:
        if mass_ug > hi:
            note = f"mass={mass_ug:.2f} µg > {hi} µg — розведіть зразок"
        else:
            note = f"mass={mass_ug:.2f} µg < {lo} µg — збільште об'єм зразка"
    else:
        note = "у лінійному діапазоні"

    return BradfordConcResult(
        mass_ug=mass_ug,
        conc_mg_ml=conc_mg_ml,
        in_linear_range=in_range,
        note=note,
    )


@dataclass(frozen=True)
class BcaCurveResult:
    """Стандартна крива BCA (4PL, діапазон 20-2000 µg/mL).

    BCA (Smith 1985) Anal Biochem 150:76-85: Cu²⁺→Cu⁺ редукція пептидних
    зв'язків + BCA утворює 562 нм комплекс. Ширший діапазон за Bradford,
    але сигмоїдна крива при високих концентраціях — тому 4PL.
    """

    a: float  # asymptote min (бланк)
    b: float  # slope (Hill)
    c: float  # EC50 (перегин, µg/mL)
    d: float  # asymptote max (плато)
    r_squared: float
    valid_range_ug_ml: tuple[float, float]


def bca_standard_curve(
    standards: list[tuple[float, float]],
) -> BcaCurveResult:
    """Побудувати стандартну криву BCA за точками (4PL-регресія).

    BCA реагент (Pierce 23225): 20-2000 µg/mL, інкубація 37°C 30 хв.
    4PL-модель: OD562 = D + (A − D) / (1 + (conc/C)^B). Потребує ≥ 6
    точок (для стійкості 4-параметричного фіту).

    Args:
        standards: Список (conc_µg/mL, OD562), ≥ 6 точок.

    Returns:
        BcaCurveResult з a/b/c/d, r_squared, valid_range.

    Raises:
        InvalidParameterError: < 6 точок, conc ≤ 0.
    """
    if len(standards) < 6:
        raise InvalidParameterError("для 4PL потрібно ≥ 6 точок")
    concs = [s[0] for s in standards]
    ods = [s[1] for s in standards]
    if any(c <= 0 for c in concs):
        raise InvalidParameterError("усі conc_µg_mL мають бути > 0")

    fit = four_pl_fit(concs, ods)
    return BcaCurveResult(
        a=fit.a_min,
        b=fit.b_slope,
        c=fit.c_ec50,
        d=fit.d_max,
        r_squared=fit.r_squared,
        valid_range_ug_ml=(min(concs), max(concs)),
    )


@dataclass(frozen=True)
class BcaConcResult:
    """Концентрація білка за OD562 зразка через BCA криву."""

    conc_ug_ml: float  # µg/mL у кюветі
    conc_mg_ml: float  # мг/мл у вихідному зразку
    in_valid_range: bool
    note: str


def bca_conc_from_od562(
    od_sample: float,
    curve: BcaCurveResult,
    dilution_factor: float = 1.0,
) -> BcaConcResult:
    """Концентрація білка за OD562 зразка через BCA криву (зворотна 4PL).

    Зворотна 4PL: conc = C × ((A − D)/(OD − D) − 1)^(1/B) × dilution.
    Перевір: OD має бути між A та D (інакше — поза діапазоном калібрації).

    Args:
        od_sample: OD562 зразка.
        curve: BcaCurveResult (з bca_standard_curve).
        dilution_factor: Якщо зразок попередньо розведено.

    Returns:
        BcaConcResult з conc_ug_ml, conc_mg_ml, in_valid_range, note.

    Raises:
        InvalidParameterError: od < 0, або dilution ≤ 0.
    """
    if od_sample < 0:
        raise InvalidParameterError("od_sample не може бути < 0")
    if dilution_factor <= 0:
        raise InvalidParameterError("dilution_factor має бути > 0")

    # Зворотна 4PL: x = C × ((A - D)/(y - D) - 1)^(1/B)
    # Перевірка: y має бути між A та D
    if od_sample <= min(curve.a, curve.d) or od_sample >= max(curve.a, curve.d):
        lo, hi = curve.valid_range_ug_ml
        return BcaConcResult(
            conc_ug_ml=float("nan"),
            conc_mg_ml=float("nan"),
            in_valid_range=False,
            note=(
                f"OD={od_sample:.3f} поза діапазоном калібрації "
                f"[{curve.a:.3f}, {curve.d:.3f}] — розведіть або "
                f"збільште зразок"
            ),
        )

    ratio = (curve.a - curve.d) / (od_sample - curve.d) - 1.0
    if ratio <= 0:
        lo, hi = curve.valid_range_ug_ml
        return BcaConcResult(
            conc_ug_ml=float("nan"),
            conc_mg_ml=float("nan"),
            in_valid_range=False,
            note="OD занадто близько до асимптоти — невизначено",
        )
    conc_ug_ml = curve.c * (ratio ** (1.0 / curve.b)) * dilution_factor
    conc_mg_ml = conc_ug_ml / 1000.0

    lo, hi = curve.valid_range_ug_ml
    in_range = lo <= conc_ug_ml <= hi
    if not in_range:
        note = (
            f"conc={conc_ug_ml:.1f} µg/mL поза [{lo}, {hi}] — "
            f"розведіть або змініть об'єм"
        )
    else:
        note = "у валідному діапазоні"

    return BcaConcResult(
        conc_ug_ml=conc_ug_ml,
        conc_mg_ml=conc_mg_ml,
        in_valid_range=in_range,
        note=note,
    )
