"""Розрахунки для нуклеїнових кислот: OD260, Tm, GC-склад,
зворотний комплемент та чистота препарату за A260/A280.

v0.8: nearest-neighbor Tm за SantaLucia (таблиця 2004 року — узагальнення
unified-1998), MW олігонуклеотиду, перерахунок nmol <-> µg, Tm з формамідом
та температура відпалу (T_a).
"""

import math
from dataclasses import dataclass

from biochem_calc.core import (
    EXTINCTION_COEFF_DNA_DS,
    EXTINCTION_COEFF_DNA_SS,
    EXTINCTION_COEFF_RNA,
    FORMAMIDE_TM_FACTOR,
    NN_DNA_TABLE,
    OLIGO_MW_BASES,
    OLIGO_MW_CORRECTION,
    R_GAS_CAL,
    TA_RYCHLIK_OFFSET,
    TA_RYCHLIK_W_PRIMER,
    TA_RYCHLIK_W_PRODUCT,
    TA_SIMPLE_MARGIN,
)
from biochem_calc.exceptions import InvalidParameterError, InvalidSequenceError

# Допустимий алфавіт для ДНК-послідовностей у формулах Tm.
VALID_BASES = frozenset("ATGC")

# Правила комплементарності Уотсона-Кріка (для reverse_complement).
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def _validate_sequence(sequence: str) -> str:
    """Приводить послідовність до верхнього регістру та перевіряє алфавіт.

    Без цієї перевірки невідомі символи (X, N, U, пробіли) мовчки
    ігноруються у розрахунках Tm: 'ATGX' давав би той самий результат,
    що й 'ATG', і праймер отримав би неправильну температуру відпалу.

    Raises:
        InvalidSequenceError: Якщо послідовність порожня або містить
            символи поза A/T/G/C.
    """
    seq = sequence.upper()
    if not seq:
        raise InvalidSequenceError("Послідовність не може бути порожньою")
    invalid = set(seq) - VALID_BASES
    if invalid:
        raise InvalidSequenceError(
            f"Невідомі нуклеотиди: {sorted(invalid)}. Допустимі: A, T, G, C"
        )
    return seq


def calc_na_conc_od260(od260: float, na_type: str = "dsDNA") -> float:
    """Концентрація нуклеїнових кислот за оптичною густиною при 260 нм.

    Лабораторне правило: OD260 = 1 відповідає 50 мкг/мл дволанцюгової ДНК,
    33 мкг/мл одноланцюгової ДНК, 40 мкг/мл РНК (див. EXPLANATIONS.md).

    Args:
        od260: Оптична густина при 260 нм (не може бути від'ємною).
        na_type: 'dsDNA', 'ssDNA' або 'RNA'.

    Returns:
        Концентрація у мкг/мл.

    Raises:
        InvalidParameterError: Якщо na_type не входить до переліку
            або od260 < 0 (від'ємна густина фізично беззмістовна).
    """
    if od260 < 0:
        raise InvalidParameterError("OD260 не може бути від'ємним.")
    coeffs = {
        "dsDNA": EXTINCTION_COEFF_DNA_DS,
        "ssDNA": EXTINCTION_COEFF_DNA_SS,
        "RNA": EXTINCTION_COEFF_RNA,
    }
    if na_type not in coeffs:
        raise InvalidParameterError(f"Невідомий тип. Доступні: {list(coeffs.keys())}")
    return od260 * coeffs[na_type]


def calc_tm_wallace(sequence: str) -> float:
    """Формула Уоллеса для Tm коротких олігонуклеотидів (< 14 нт).

    Tm = 2*(A+T) + 4*(G+C)

    Емпірична лінійна апроксимація: A-T дають 2 водневих зв'язки (2 градуси),
    G-C — 3 зв'язки (4 градуси). Працює лише для ланцюгів до ~14 нт,
    де ентропійні ефекти зрізу ще малі.

    Args:
        sequence: Послідовність олігонуклеотиду (тільки A/T/G/C).

    Returns:
        Температура плавлення у градусах Цельсія.

    Raises:
        InvalidSequenceError: Якщо довжина > 14, послідовність порожня
            або містить символи поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    if len(seq) > 14:
        raise InvalidSequenceError(
            "Формула Уоллеса застосова лише для олігонуклеотидів < 14 bp"
        )
    at_count = seq.count("A") + seq.count("T")
    gc_count = seq.count("G") + seq.count("C")
    return 2.0 * at_count + 4.0 * gc_count


def calc_tm_basic(sequence: str) -> float:
    """Базова формула для довших послідовностей (> 14 нт).

    Tm = 64.9 + 41 * (GC - 16.4) / N

    Вже враховує ентропію через ділення на загальну довжину N.
    Припускає 50 mM Na+. Для точніших розрахунків використовують
    nearest-neighbor моделі.

    Args:
        sequence: Послідовність довжиною > 14 нт (тільки A/T/G/C).

    Returns:
        Температура плавлення у градусах Цельсія.

    Raises:
        InvalidSequenceError: Якщо довжина <= 14 (треба Wallace),
            послідовність порожня або містить символи поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    n = len(seq)
    if n <= 14:
        raise InvalidSequenceError(
            "Для послідовностей <= 14 використовуйте calc_tm_wallace"
        )
    gc_count = seq.count("G") + seq.count("C")
    return 64.9 + 41.0 * (gc_count - 16.4) / n


def gc_content(sequence: str) -> float:
    """GC-склад послідовності у відсотках (0-100).

    G-C пари мають три водневі зв'язки (проти двох у A-T), тому вищий
    GC-склад означає вищу Tm і жорсткіші умови відпалу праймера.

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C).

    Returns:
        Відсоток G+C, від 0 до 100.

    Raises:
        InvalidSequenceError: Якщо послідовність порожня або містить
            символи поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    gc_count = seq.count("G") + seq.count("C")
    return 100.0 * gc_count / len(seq)


def reverse_complement(sequence: str) -> str:
    """Зворотний комплемент послідовності ДНК.

    Праймер на другу ланцюг "дивиться" у протилежний напрямок, тому
    робоча послідовність = complement(seq), прочитаний з кінця.
    Паліндромні сайти рестрикції (напр. "ATGCAT") переходять самі в себе —
    зручна перевірка, що правило застосоване правильно.

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C).

    Returns:
        Зворотний комплемент у верхньому регістрі.

    Raises:
        InvalidSequenceError: Якщо послідовність порожня або містить
            символи поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    return "".join(COMPLEMENT[base] for base in reversed(seq))


def purity_ratio_a260_a280(a260: float, a280: float) -> float:
    """Співвідношення поглинання при 260 та 280 нм — метрика чистоти препарату.

    Нуклеїнові кислоти мають максимум поглинання при 260 нм (ароматичні
    основи), білки — при 280 нм (залишки Trp/Tyr). Співвідношення показує,
    чого більше в препараті. Еталони: ДНК ~1.8, РНК ~2.0, чистий білок ~0.57.

    Args:
        a260: Оптична густина при 260 нм.
        a280: Оптична густина при 280 нм.

    Returns:
        Співвідношення a260 / a280.

    Raises:
        InvalidParameterError: Якщо a280 <= 0 (ділення на нуль) або a260 < 0.
    """
    if a280 <= 0:
        raise InvalidParameterError("A280 має бути > 0 (ділення на нуль).")
    if a260 < 0:
        raise InvalidParameterError("A260 не може бути від'ємним.")
    return a260 / a280


def interpret_a260_a280(ratio: float, prep_type: str = "DNA") -> str:
    """Текстова інтерпретація A260/A280 залежно від типу препарату.

    Розрахунок (purity_ratio_a260_a280) та інтерпретація розділені
    свідомо: числа стабільні, а лабораторні пороги — консенсус
    технічних бюлетенів (напр., NanoDrop T042), а не фізична константа.

    Args:
        ratio: Співвідношення A260/A280.
        prep_type: 'DNA', 'RNA' або 'protein'.

    Returns:
        Короткий вердикт для протоколу.

    Raises:
        InvalidParameterError: Якщо ratio < 0 або prep_type невідомий.
    """
    if ratio < 0:
        raise InvalidParameterError("Співвідношення не може бути від'ємним.")
    if prep_type == "DNA":
        if ratio < 1.7:
            return "Можливе забруднення білком/фенолом (еталон ~1.8)"
        if ratio <= 2.0:
            return "Чистота в нормі (еталон ~1.8)"
        return "Можливе забруднення РНК (еталон ~1.8)"
    if prep_type == "RNA":
        if ratio < 1.9:
            return "Можливе забруднення білком/фенолом (еталон ~2.0)"
        if ratio <= 2.1:
            return "Чистота в нормі (еталон ~2.0)"
        return "Вище еталона — можливе забруднення гуанідином/фенолом"
    if prep_type == "protein":
        if ratio < 0.5:
            return "Низьке співвідношення — нетипово для чистого білка"
        if ratio <= 0.65:
            return "Чистота в нормі (еталон ~0.57)"
        if ratio < 1.0:
            return "Можливе нуклеїнове забруднення"
        return "Сильне нуклеїнове забруднення"
    raise InvalidParameterError(
        f"Невідомий тип препарату: {prep_type!r}. Доступні: DNA, RNA, protein"
    )


def calc_tm_salt_corrected(sequence: str, na_conc_m: float = 0.05) -> float:
    """Tm з поправкою на концентрацію одновалентних катіонів (Na+/K+).

    Реалізація повторює поведінку OligoCalc (Kibbe, NAR 2007), який
    застосовує РІЗНІ формули залежно від довжини:
    - <= 14 нт: Wallace + 16.6 * log10([Na+]/0.05)
      (диференційна поправка; при 50 мМ збігається з calc_tm_wallace);
    - > 14 нт: Tm = 100.5 + 41 * GC/N - 820/N + 16.6 * log10([Na+])
      (форма Howley et al., 1979).

    Важливо: для довгих оліго форма Howley НЕ збігається з calc_tm_basic
    навіть при однакових 50 мМ — це різні емпіричні регресії (для
    32-мера різниця ~9.4 °C). Для суворих розрахунків використовуй
    nearest-neighbor моделі (SantaLucia 1998).

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C).
        na_conc_m: Концентрація одновалентних катіонів, моль/л (0 < na <= 1.0).

    Returns:
        Температура плавлення у градусах Цельсія.

    Raises:
        InvalidParameterError: Якщо na_conc_m поза (0, 1.0] М.
        InvalidSequenceError: Якщо послідовність порожня або містить
            символи поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    if not 0 < na_conc_m <= 1.0:
        raise InvalidParameterError(
            "Концентрація Na+ має бути в діапазоні (0, 1.0] М "
            "(типові лабораторні значення 0.05-0.2 М)"
        )
    at_count = seq.count("A") + seq.count("T")
    gc_count = seq.count("G") + seq.count("C")
    if len(seq) <= 14:
        wallace = 2.0 * at_count + 4.0 * gc_count
        return wallace + 16.6 * math.log10(na_conc_m / 0.05)
    return (
        100.5
        + 41.0 * gc_count / len(seq)
        - 820.0 / len(seq)
        + 16.6 * math.log10(na_conc_m)
    )


# =============================================================================
# v0.8 — nearest-neighbor Tm (SantaLucia), MW оліго, molarity↔mass, формамід, T_a
# =============================================================================

# Зворотна частина дуплексу для кожної dinucleotide-стопки. Таблиця
# SantaLucia 2004 записана як "XY/WZ", де X,Y — ланцюг 5'->3', а W,Z —
# комплементарний ланцюг 3'->5'. Для пошуку за стопкою нам треба лише
# верхній ланцюг: WZ = complement(Y) + complement(X) (порядок обертається,
# бо нижній ланцюг іде 3'->5').
_COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def _nn_key(dinuc: str) -> str:
    """Ключ SantaLucia для dinucleotide-стопки 5'-XY-3'.

    Таблиця NN_DNA_TABLE записана у нотації "XY/WZ", де W=complement(X),
    Z=complement(Y) — нижній ланцюг 3'->5'. Але в ній лише 10 унікальних
    стопок: для решти 6 dinucleotides (AC, AG, CC, TC, TG, TT) треба
    скористатись симетрією. Дуплекс 5'-XY-3'/3'-WZ-5' фізично ідентичний
    оберненому 5'-ZW-3'/3'-YX-5' (та сама стопка, прочитана з іншого
    кінця): нижній ланцюг "WZ" 3'->5' стає верхнім "ZW" 5'->3', тобто
    complement(Y)+complement(X). Тому спершу шукаємо прямий ключ, а при
    відсутності — обернений: "{compl(Y)}{compl(X)}/{Y}{X}".

    Args:
        dinuc: Двонуклеотид верхнього ланцюга, напр. "AA".

    Returns:
        Ключ виду "XY/WZ" для пошуку в NN_DNA_TABLE.
    """
    x, y = dinuc[0], dinuc[1]
    direct = f"{x}{y}/{_COMPLEMENT[x]}{_COMPLEMENT[y]}"
    if direct in NN_DNA_TABLE:
        return direct
    return f"{_COMPLEMENT[y]}{_COMPLEMENT[x]}/{y}{x}"


@dataclass(frozen=True)
class NearestNeighborResult:
    """Результат nearest-neighbor розрахунку Tm.

    Крім самого Tm повертаємо ΔH°, ΔS° та концентрацію, за яких рахували:
    користувач має бачити, звідки число, а не лише кінцевий градус —
    тим паче, що Tm залежить від [oligo] нелінійно через ln(CT/x).

    Значення НЕ округлюються тут — це compute-шар (принцип v0.7:
    «обчислення від подання»). Округлення робить рендер (main.py:_round)
    або --json-вивід.
    """

    tm_c: float
    delta_h: float  # kcal/mol (від'ємне — дуплекс екзотермічний)
    delta_s: float  # cal/(mol·K) (від'ємне — впорядкування)
    oligo_conc_m: float
    self_complementary: bool


def calc_tm_nearest_neighbor(
    sequence: str,
    oligo_conc_m: float = 250e-9,
    na_conc_m: float = 0.05,
    self_complementary: bool | None = None,
) -> NearestNeighborResult:
    """Tm олігонуклеотиду за nearest-neighbor моделлю SantaLucia (2004).

    Модель рахує термодинаміку дуплексу як суму стопок dinucleotide +
    поправки на ініціацію та термінальні A·T:

        ΔH°_total = ΔH°_init + Σ ΔH°_stack(i) + ΔH°_terminal_AT
        ΔS°_total = ΔS°_init + Σ ΔS°_stack(i) + ΔS°_terminal_AT [+ ΔS°_sym]

        Tm = ΔH°·1000 / (ΔS° + R·ln(CT/x)) − 273.15

    де CT — тотальна концентрація ланцюгів, x = 4 для некомплементарного
    дуплексу (CT ≈ концентрація обох ланцюгів порівну) і x = 1 для
    самокомплементарного (обидва ланцюги в одній молекулі). Зміщення
    на 273.15 переводить Кельвіни у Цельсії.

    Сольова поправка (SantaLucia 1998, розділ "salt correction"):
        ΔS°_salt = ΔS°_1M + 0.368·(N−1)·ln([Na+])
    де N−1 — число стопок. Це відрізняється від log10-поправок Wallace/
    Howley: NN-модель працює з ентропією, а не з самим Tm.

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C), довжина ≥ 2.
        oligo_conc_m: Тотальна концентрація оліго, моль/л (типово 250 нМ
            для ПЦР-праймерів; має бути > 0).
        na_conc_m: Концентрація одновалентних катіонів, моль/л (0, 1.0].
        self_complementary: Чи дуплекс читається тією ж послідовністю з
            обох ланцюгів (паліндром). None — автодовизначення: seq дорівнює
            своєму reverse_complement.

    Returns:
        NearestNeighborResult з Tm (°C), ΔH° (kcal/mol), ΔS° (cal/(mol·K)).

    Raises:
        InvalidSequenceError: Послідовність порожня, довжина < 2, або
            містить символи поза A/T/G/C.
        InvalidParameterError: oligo_conc_m ≤ 0 або na_conc_m поза (0, 1.0].

    References:
        SantaLucia J Jr, Hicks D (2004) Annu Rev Biophys Biomol Struct
        33:415-440; SantaLucia J Jr (1998) PNAS 95:1460-1465.
    """
    seq = _validate_sequence(sequence)
    if len(seq) < 2:
        raise InvalidSequenceError(
            "nearest-neighbor Tm потребує щонайменше 2 нуклеотиди "
            "(одна dinucleotide-стопка)"
        )
    if oligo_conc_m <= 0:
        raise InvalidParameterError(
            "Концентрація оліго має бути > 0 (типово 250 нМ для праймерів)"
        )
    if not 0 < na_conc_m <= 1.0:
        raise InvalidParameterError("Концентрація Na+ має бути в діапазоні (0, 1.0] М")

    # 1. Автотовизначення самокомплементарності.
    if self_complementary is None:
        self_comp = seq == reverse_complement(seq)
    else:
        self_comp = self_complementary

    # 2. Сума ΔH°, ΔS° по dinucleotide-стопках.
    dh = 0.0
    ds = 0.0
    for i in range(len(seq) - 1):
        dinuc = seq[i : i + 2]
        key = _nn_key(dinuc)
        if key not in NN_DNA_TABLE:
            # Теоретично недосяжно (усі 16 стопок є в таблиці), але захист.
            raise InvalidSequenceError(f"Стопка {dinuc!r} відсутня в таблиці NN")
        h, s = NN_DNA_TABLE[key]
        dh += h
        ds += s

    # 3. Ініціація дуплексу + термінальна поправка (штраф за A·T кінці).
    h_init, s_init = NN_DNA_TABLE["init"]
    dh += h_init
    ds += s_init
    for end_base in (seq[0], seq[-1]):
        if end_base in ("A", "T"):
            h_at, s_at = NN_DNA_TABLE["init_A/T"]
            dh += h_at
            ds += s_at
        # init_G/C — нуль, додавати нема чого.

    # 4. Ентропійний штраф симетрії для самокомплементарного дуплексу.
    if self_comp:
        ds += NN_DNA_TABLE["sym"][1]

    # 5. Сольова поправка SantaLucia 1998 (у ентропії, не в Tm).
    ds = ds + 0.368 * (len(seq) - 1) * math.log(na_conc_m)

    # 6. Tm = ΔH°·1000 / (ΔS° + R·ln(CT/x)) − 273.15.
    x = 1 if self_comp else 4
    tm_k = (dh * 1000.0) / (ds + R_GAS_CAL * math.log(oligo_conc_m / x))
    tm_c = tm_k - 273.15

    return NearestNeighborResult(
        tm_c=tm_c,
        delta_h=dh,
        delta_s=ds,
        oligo_conc_m=oligo_conc_m,
        self_complementary=self_comp,
    )


def oligo_mw(sequence: str) -> float:
    """Молекулярна вага одноланцюгового олігонуклеотиду (5'-OH/3'-OH), Da.

    MW = Σ n_i·MW_i − 61.96, де MW_i — залишок дезоксирибонуклеозид-
    монофосфату в ланцюзі (IDT). 61.96 = MW(HPO3) − MW(H2O) прибирає
    «зайвий» термінальний фосфат: у ланцюзі N нуклеотидів N−1 фосфодіефірних
    зв'язків, а сума залишків нараховує N фосфатів.

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C), довжина ≥ 1.

    Returns:
        Молекулярна вага в дальтонах.

    Raises:
        InvalidSequenceError: Послідовність порожня або містить символи
            поза A/T/G/C.
    """
    seq = _validate_sequence(sequence)
    mw = sum(OLIGO_MW_BASES[base] for base in seq) - OLIGO_MW_CORRECTION
    return mw


def oligo_molarity_to_mass(sequence: str, molarity_um: float) -> float:
    """Перерахунок молярної концентрації оліго у масову, нг/µл.

    Стереотипна задача при ресуспендуванні синтезованого праймера:
    спектрофотометр дає c у µМ, а протокол ПЦР хоче нг/µл (або навпаки).
    Ланцюжок: µМ → моль/л → г/л (× MW) → нг/µл (×1000/1000).

    Args:
        sequence: Послідовність ДНК (для розрахунку MW).
        molarity_um: Концентрація оліго у µМ (не може бути від'ємною).

    Returns:
        Концентрація у нг/µл.

    Raises:
        InvalidSequenceError: Послідовність порожня/містить невідомі символи.
        InvalidParameterError: molarity_um < 0.
    """
    if molarity_um < 0:
        raise InvalidParameterError("Концентрація не може бути від'ємною.")
    mw = oligo_mw(sequence)
    # µМ = µmol/L; µmol × Da[г/моль] = µг = 1000 нг; 1 L = 10^6 µл.
    # c[ng/µл] = c[µМ] × MW[Да] × 1000[нг/µг] / 1e6[µл/Л] = c[µМ] × MW / 1000.
    return molarity_um * mw / 1000.0


def oligo_mass_to_molarity(sequence: str, mass_ng_ul: float) -> float:
    """Перерахунок масової концентрації оліго у молярну, µМ (зворотна до
    ``oligo_molarity_to_mass``).

    Args:
        sequence: Послідовність ДНК (для розрахунку MW).
        mass_ng_ul: Концентрація оліго у нг/µл (не може бути від'ємною).

    Returns:
        Концентрація у µМ.

    Raises:
        InvalidSequenceError: Послідовність порожня/містить невідомі символи.
        InvalidParameterError: mass_ng_ul < 0.
    """
    if mass_ng_ul < 0:
        raise InvalidParameterError("Концентрація не може бути від'ємною.")
    mw = oligo_mw(sequence)
    # Зворотній перерахунок: c[µМ] = c[нг/µл] × 1000 / MW[Да].
    return mass_ng_ul * 1000.0 / mw


def calc_tm_with_formamide(
    sequence: str,
    oligo_conc_m: float = 250e-9,
    na_conc_m: float = 0.05,
    formamide_percent: float = 0.0,
    self_complementary: bool | None = None,
) -> NearestNeighborResult:
    """Tm дуплексу з поправкою на формамід у гелі (SSCP/denaturing PAGE).

    Формамід — денатурант: він дестабілізує водневі зв'язки пар основ,
    знижуючи Tm на ~0.6 °C за кожен 1% (v/v). Це дозволяє вести електро-
    форез при кімнатній температурі, який інакше вимагав би 60-80 °C.

        Tm_corrected = Tm_NN − 0.6 · %formamide

    Args:
        sequence: Послідовність ДНК (тільки A/T/G/C), довжина ≥ 2.
        oligo_conc_m: Тотальна концентрація оліго, моль/л.
        na_conc_m: Концентрація одновалентних катіонів, моль/л (0, 1.0].
        formamide_percent: Вміст формаміду, % v/v (0-100).
        self_complementary: Паліндромність (None — авто).

    Returns:
        NearestNeighborResult з Tm, вже зниженим на внесок формаміду.

    Raises:
        InvalidParameterError: formamide_percent поза [0, 100].
    """
    if not 0 <= formamide_percent <= 100:
        raise InvalidParameterError("Вміст формаміду має бути у [0, 100] % (v/v)")
    result = calc_tm_nearest_neighbor(
        sequence, oligo_conc_m, na_conc_m, self_complementary
    )
    corrected_tm = result.tm_c - FORMAMIDE_TM_FACTOR * formamide_percent
    return NearestNeighborResult(
        tm_c=corrected_tm,
        delta_h=result.delta_h,
        delta_s=result.delta_s,
        oligo_conc_m=result.oligo_conc_m,
        self_complementary=result.self_complementary,
    )


def calc_annealing_temp(
    primer_seq: str,
    product_seq: str | None = None,
    oligo_conc_m: float = 250e-9,
    na_conc_m: float = 0.05,
    method: str = "rychlik",
) -> float:
    """Оптимальна температура відпалу праймера (T_a), °C.

    Два методи, обидва — апроксимації:

    * ``"rychlik"`` (за умовчанням): T_a = 0.3·Tm(праймер) + 0.7·Tm(продукт)
      − 14.9 (Rychlik 1990, NAR 18:6409). Найточніше правило для градієнтного
      ПЦР: воно враховує, що праймер має відпалитись при нижчій температурі,
      ніж повноцінно розплести продукт. Потребує --product-seq.
    * ``"simple"``: T_a = Tm(праймер) − 5 °C — стартова точка градієнта,
      коли послідовність продукту невідома (довгий продукт, нечистий шаблон).

    Args:
        primer_seq: Послідовність праймера (довжина ≥ 2).
        product_seq: Послідовність амплікону для методу Rychlik. Якщо None
            і method="rychlik", автоматично переходить на "simple" з попередженням
            у значенні (не в цьому виклику — у CLI).
        oligo_conc_m: Тотальна концентрація праймера, моль/л.
        na_conc_m: Концентрація одновалентних катіонів, моль/л.
        method: "rychlik" або "simple".

    Returns:
        Оптимальна температура відпалу, °C.

    Raises:
        InvalidParameterError: method невідомий, або method="rychlik" при
            відсутньому product_seq.
        InvalidSequenceError: послідовності порожні/містять невідомі символи.
    """
    if method not in ("rychlik", "simple"):
        raise InvalidParameterError(
            f"Невідомий метод: {method!r}. Доступні: 'rychlik', 'simple'"
        )
    if method == "rychlik" and product_seq is None:
        raise InvalidParameterError(
            "Метод 'rychlik' потребує послідовність продукту (--product-seq); "
            "якщо вона невідома — використайте method='simple'"
        )

    tm_primer = calc_tm_nearest_neighbor(primer_seq, oligo_conc_m, na_conc_m).tm_c

    if method == "simple":
        return tm_primer - TA_SIMPLE_MARGIN

    # method == "rychlik": продукт зазвичай довший за праймер, тому його
    # NN-Tm рахуємо тією ж моделлю (для дуже довгих ампліконів > 100 bp
    # модель дещо завищує Tm, але для градієнта ПЦР це прийнятно).
    # Сюди ми потрапляємо лише при method="rychlik", а туди не пускає без
    # product_seq (вище) — assert допомагає mypy звузити str | None -> str.
    assert product_seq is not None
    tm_product = calc_tm_nearest_neighbor(product_seq, oligo_conc_m, na_conc_m).tm_c
    return (
        TA_RYCHLIK_W_PRIMER * tm_primer
        + TA_RYCHLIK_W_PRODUCT * tm_product
        - TA_RYCHLIK_OFFSET
    )
