"""Тести для модуля nucleic_acids: OD260 та Tm.

Стратегія:
- параметризовані значення для всіх трьох типів нуклеїнових кислот;
- Tm з ручним підрахунком AT/GC для обох формул;
- КЛЮЧОВІ тести валідації: символи поза A/T/G/C мають відкидатись,
  а не ігноруватись мовчки ('ATGX' != 'ATG' для Tm!);
- крайові випадки довжини (порожня, 14, 15 нт) і 0% GC.

v0.8 (nearest-neighbor Tm SantaLucia, MW оліго, molarity↔mass,
формамід, T_a): очікувані значення рахуються НЕЗАЛЕЖНИМ перерахунком
ΔH°/ΔS° вручну — той самий підхід, що й для salt-corrected Tm. Без
Biopython в залежностях (тести не прив'язані до зовнішньої бібліотеки),
але таблиця NN_DNA_TABLE відтворена 1:1 з Bio.SeqUtils.MeltingTemp.DNA_NN4.
"""

import math

import pytest

from biochem_calc.core import (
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
from biochem_calc.nucleic_acids import (
    calc_annealing_temp,
    calc_na_conc_od260,
    calc_tm_basic,
    calc_tm_nearest_neighbor,
    calc_tm_salt_corrected,
    calc_tm_wallace,
    calc_tm_with_formamide,
    gc_content,
    interpret_a260_a280,
    oligo_mass_to_molarity,
    oligo_molarity_to_mass,
    oligo_mw,
    purity_ratio_a260_a280,
    reverse_complement,
)

# ---------- calc_na_conc_od260 ----------


@pytest.mark.parametrize(
    "od260, na_type, expected",
    [
        (1.0, "dsDNA", 50.0),
        (1.0, "ssDNA", 33.0),
        (1.0, "RNA", 40.0),
        (0.45, "dsDNA", 22.5),
        (2.0, "RNA", 80.0),
        (0.0, "dsDNA", 0.0),  # бланк: нульова густина -> нульова концентрація
    ],
)
def test_od260_values(od260, na_type, expected):
    assert calc_na_conc_od260(od260, na_type) == pytest.approx(expected)


@pytest.mark.parametrize("na_type", ["protein", "dsdna", ""])
def test_od260_unknown_type(na_type):
    with pytest.raises(InvalidParameterError, match="Невідомий тип"):
        calc_na_conc_od260(1.0, na_type)


def test_od260_rejects_negative():
    """Від'ємна оптична густина фізично беззмістовна — має відкидатись."""
    with pytest.raises(InvalidParameterError, match="OD260"):
        calc_na_conc_od260(-1.0, "dsDNA")


# ---------- calc_tm_wallace ----------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("ATAT", 8.0),  # 4 AT, 0 GC -> 2*4
        ("GCGC", 16.0),  # 0 AT, 4 GC -> 4*4
        ("ATGC", 12.0),  # 2 AT, 2 GC -> 2*2 + 4*2
        ("ATATATATATATAT", 28.0),  # 14 нт, всі AT
        ("ATGCATGCATGCAT", 40.0),  # 14 нт: A+T=8, G+C=6 -> 2*8 + 4*6
    ],
)
def test_wallace_values(sequence, expected):
    assert calc_tm_wallace(sequence) == pytest.approx(expected)


def test_wallace_lowercase():
    assert calc_tm_wallace("atgc") == pytest.approx(12.0)


@pytest.mark.parametrize("sequence", ["", "ATGCATGCATGCATG"])  # порожня, 15 нт
def test_wallace_length_limits(sequence):
    with pytest.raises(ValueError):
        calc_tm_wallace(sequence)


@pytest.mark.parametrize("sequence", ["ATGX", "ATGU", "ATG N", "atgx"])
def test_wallace_rejects_invalid_bases(sequence):
    """Символи поза A/T/G/C мають відкидатись, а не ігноруватись мовчки.

    Це найнебезпечніший клас багів у лабораторному софті: 'ATGX'
    без перевірки дає той самий Tm, що й 'ATG' — і неправильну
    температуру відпалу праймера. (U теж відхиляється: формули
    Wallace/basic розраховані на ДНК-олігонуклеотиди.)
    """
    with pytest.raises(InvalidSequenceError, match="Невідомі нуклеотиди"):
        calc_tm_wallace(sequence)


# ---------- calc_tm_basic ----------


def test_basic_known_32mer():
    """'ATGC'*8: N=32, GC=16 -> 64.9 + 41*(16-16.4)/32 = 64.3875."""
    assert calc_tm_basic("ATGC" * 8) == pytest.approx(64.9 + 41.0 * (16 - 16.4) / 32)


def test_basic_all_at_15mer():
    """0% GC при N=15: Tm = 64.9 - 41*16.4/15 = 20.07 °C.

    Крайовий випадок: константа 16.4 у формулі занижує Tm для коротких
    AT-багатих оліго — це відома межа апроксимації (документована
    поведення, а не баг формули; фіксувати, щоб помітити, якщо зміниться).
    """
    assert calc_tm_basic("ATATATATATATATA") == pytest.approx(64.9 - 41.0 * 16.4 / 15)


def test_basic_all_gc_15mer():
    """100% GC при N=15: Tm = 64.9 + 41*(15-16.4)/15 = 61.07 °C."""
    assert calc_tm_basic("GCGCGCGCGCGCGCG") == pytest.approx(
        64.9 + 41.0 * (15 - 16.4) / 15
    )


def test_basic_lowercase():
    assert calc_tm_basic("atgc" * 8) == calc_tm_basic("ATGC" * 8)


@pytest.mark.parametrize("sequence", ["", "ATGCATGCATGCAT"])  # порожня, 14 нт
def test_basic_length_limits(sequence):
    with pytest.raises(ValueError):
        calc_tm_basic(sequence)


@pytest.mark.parametrize("sequence", ["ATGCATGCATGCATGX", "ATGCATGCATGCATGU"])
def test_basic_rejects_invalid_bases(sequence):
    """Та сама вимога валідації алфавіту, що й для Wallace."""
    with pytest.raises(InvalidSequenceError, match="Невідомі нуклеотиди"):
        calc_tm_basic(sequence)


# ---------- gc_content ----------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("ATGC", 50.0),  # 2 GC з 4
        ("ATAT", 0.0),  # 0 % GC
        ("GCGC", 100.0),  # 100 % GC
        ("ATGCATGCATGCATA", 40.0),  # 6 GC з 15 нт (40 %)
    ],
)
def test_gc_content_values(sequence, expected):
    assert gc_content(sequence) == pytest.approx(expected)


def test_gc_content_lowercase():
    assert gc_content("atgc") == pytest.approx(50.0)


@pytest.mark.parametrize("sequence", ["", "ATGX"])
def test_gc_content_rejects_invalid(sequence):
    with pytest.raises(InvalidSequenceError):
        gc_content(sequence)


# ---------- reverse_complement ----------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("ATGC", "GCAT"),  # комплемент TACG, прочитаний з кінця -> GCAT
        ("AAAC", "GTTT"),  # праймер на другу ланцюг
        ("ATGCAT", "ATGCAT"),  # паліндромний сайт: переходить сам у себе
        ("atgc", "GCAT"),  # lowercase на вході, верхній регістр на виході
    ],
)
def test_reverse_complement_values(sequence, expected):
    assert reverse_complement(sequence) == expected


def test_reverse_complement_double_is_identity():
    """Інваріант: revcomp(revcomp(s)) == s — комплементарність оборотна."""
    seq = "ATGCCGTAAGGCTT"
    assert reverse_complement(reverse_complement(seq)) == seq


@pytest.mark.parametrize("sequence", ["", "ATGU"])
def test_reverse_complement_rejects_invalid(sequence):
    with pytest.raises(InvalidSequenceError):
        reverse_complement(sequence)


# ---------- A260/A280 purity ----------


@pytest.mark.parametrize(
    "a260, a280, expected",
    [
        (1.44, 0.8, 1.8),  # "ідеальний" препарат ДНК
        (2.0, 1.0, 2.0),  # типова РНК
        (0.9, 1.5, 0.6),  # білковий препарат
    ],
)
def test_purity_ratio_values(a260, a280, expected):
    assert purity_ratio_a260_a280(a260, a280) == pytest.approx(expected)


@pytest.mark.parametrize("a260, a280", [(1.0, 0.0), (1.0, -0.5), (-1.0, 0.8)])
def test_purity_ratio_rejects_invalid(a260, a280):
    """A280 <= 0 (ділення на нуль) та від'ємні густини відкидаються."""
    with pytest.raises(InvalidParameterError):
        purity_ratio_a260_a280(a260, a280)


@pytest.mark.parametrize(
    "ratio, prep, match",
    [
        (1.8, "DNA", "в нормі"),
        (1.5, "DNA", "білком"),
        (2.1, "DNA", "РНК"),
        (2.05, "RNA", "в нормі"),
        (1.6, "RNA", "білком"),
        (2.3, "RNA", "гуанідином"),
        (0.57, "protein", "в нормі"),
        (1.2, "protein", "Сильне"),
    ],
)
def test_interpret_a260_a280_verdicts(ratio, prep, match):
    """Вердикти для всіх трьох типів препаратів (еталони 1.8 / 2.0 / 0.57)."""
    assert match in interpret_a260_a280(ratio, prep)


def test_interpret_a260_a280_unknown_prep():
    with pytest.raises(InvalidParameterError, match="Невідомий тип препарату"):
        interpret_a260_a280(1.8, "plasmid")


# ---------- calc_tm_salt_corrected ----------


def test_salt_tm_short_oligo_default_50mm_equals_wallace():
    """При еталонних 50 мМ диференційна поправка нульова: збіг з Wallace."""
    assert calc_tm_salt_corrected("ATGC") == pytest.approx(calc_tm_wallace("ATGC"))


def test_salt_tm_short_oligo_100mm():
    """ATGC при 100 мМ: Wallace 12 + 16.6*log10(0.1/0.05) = 16.997 °C."""
    assert calc_tm_salt_corrected("ATGC", 0.1) == pytest.approx(
        12.0 + 16.6 * math.log10(0.1 / 0.05)
    )


def test_salt_tm_long_oligo_100mm():
    """32-мер ATGC*8 за Howley: 100.5 + 41*16/32 - 820/32 + 16.6*log10(0.1)."""
    assert calc_tm_salt_corrected("ATGC" * 8, 0.1) == pytest.approx(
        100.5 + 41.0 * 16 / 32 - 820.0 / 32 + 16.6 * math.log10(0.1)
    )


def test_salt_tm_long_oligo_diverges_from_basic_at_same_50mm():
    """Документоване розходження родин: Howley > basic на ~9.4 °C для 32-мера.

    Це НЕ баг: 64.9-форма (basic) та 100.5/820-форма (Howley 1979) —
    різні емпіричні регресії, як і в самому OligoCalc. Розходження
    фіксуємо тестом, щоб побачити, якщо одна з формул зміниться.
    """
    seq = "ATGC" * 8
    diff = calc_tm_salt_corrected(seq, 0.05) - calc_tm_basic(seq)
    assert diff == pytest.approx(73.7779 - 64.3875, rel=1e-3)
    assert diff > 5.0  # розходження суттєве, про нього треба знати


@pytest.mark.parametrize("na_conc_m", [0.0, -0.05, 2.0])
def test_salt_tm_rejects_bad_salt(na_conc_m):
    with pytest.raises(InvalidParameterError, match="Концентрація Na+"):
        calc_tm_salt_corrected("ATGC" * 8, na_conc_m)


def test_salt_tm_rejects_invalid_bases():
    with pytest.raises(InvalidSequenceError):
        calc_tm_salt_corrected("ATGX" * 8)


# ============================================================================
# v0.8 — nearest-neighbor Tm (SantaLucia), MW оліго, molarity↔mass, формамід, T_a
# ============================================================================


# Допоміжна функція: незалежний перерахунок ΔH°/ΔS°/Tm, що повторює
# логіку calc_tm_nearest_neighbor, але з явним розписуванням кожного
# кроку. Якщо у реалізації з'явиться помилка (напр. переплутано direct/
# reverse-ключ), ця функція не збіжиться з очікуваним — тести впадуть.
_COMPL = {"A": "T", "T": "A", "G": "C", "C": "G"}


def _expected_nn_tm(seq, oligo_conc_m=250e-9, na_conc_m=0.05, self_comp=None):
    if self_comp is None:
        self_comp = seq == "".join(_COMPL[b] for b in reversed(seq))
    dh = NN_DNA_TABLE["init"][0]
    ds = NN_DNA_TABLE["init"][1]
    for i in range(len(seq) - 1):
        x, y = seq[i], seq[i + 1]
        direct = f"{x}{y}/{_COMPL[x]}{_COMPL[y]}"
        if direct in NN_DNA_TABLE:
            h, s = NN_DNA_TABLE[direct]
        else:
            rev = f"{_COMPL[y]}{_COMPL[x]}/{y}{x}"
            h, s = NN_DNA_TABLE[rev]
        dh += h
        ds += s
    for end in (seq[0], seq[-1]):
        if end in ("A", "T"):
            dh += NN_DNA_TABLE["init_A/T"][0]
            ds += NN_DNA_TABLE["init_A/T"][1]
    if self_comp:
        ds += NN_DNA_TABLE["sym"][1]
    ds = ds + 0.368 * (len(seq) - 1) * math.log(na_conc_m)
    x = 1 if self_comp else 4
    tm_k = (dh * 1000.0) / (ds + R_GAS_CAL * math.log(oligo_conc_m / x))
    return dh, ds, tm_k - 273.15, self_comp


# ---------- calc_tm_nearest_neighbor: значення ----------


@pytest.mark.parametrize(
    "seq",
    [
        "GCGTGAACTG",  # типовий 10-мер, не паліндром
        "CGTTGA",  # короткий, A/T-багатий
        "GCGC",  # короткий паліндром
        "ATATATAT",  # паліндром A-T
        "ACGTACGT",  # паліндром ACGT
        "GCGCGCGC",  # GC-багатий паліндром
        "ATCGATCGATCG",  # довший, не паліндром
    ],
)
def test_nn_tm_matches_independent_recalc(seq):
    """Tm, ΔH°, ΔS° збігаються з незалежним перерахунком формули SantaLucia."""
    r = calc_tm_nearest_neighbor(seq, 250e-9, 0.05)
    exp_dh, exp_ds, exp_tm, exp_self = _expected_nn_tm(seq)
    assert r.delta_h == pytest.approx(exp_dh, abs=1e-6)
    assert r.delta_s == pytest.approx(exp_ds, abs=1e-6)
    assert r.tm_c == pytest.approx(exp_tm, abs=1e-6)
    assert r.self_complementary == exp_self


def test_nn_tm_returns_dataclass_fields():
    """NearestNeighborResult несе всі 5 полів для користувача."""
    r = calc_tm_nearest_neighbor("GCGTGAACTG")
    assert hasattr(r, "tm_c")
    assert hasattr(r, "delta_h")
    assert hasattr(r, "delta_s")
    assert hasattr(r, "oligo_conc_m")
    assert hasattr(r, "self_complementary")


def test_nn_tm_default_concentration_is_250nm():
    """За умовчанням 250 нМ — стандарт ПЦР-праймера."""
    r = calc_tm_nearest_neighbor("GCGTGAACTG")
    assert r.oligo_conc_m == pytest.approx(250e-9)


def test_nn_tm_concentration_dependence():
    """Вища [oligo] -> вищий Tm (детермінант ln(CT/x) у знаменнику)."""
    low = calc_tm_nearest_neighbor("GCGTGAACTG", oligo_conc_m=10e-9).tm_c
    high = calc_tm_nearest_neighbor("GCGTGAACTG", oligo_conc_m=1000e-9).tm_c
    assert high > low


def test_nn_tm_salt_dependence():
    """Вища [Na+] -> вищий Tm (стабілізує дуплекс)."""
    low_salt = calc_tm_nearest_neighbor("GCGTGAACTG", na_conc_m=0.01).tm_c
    high_salt = calc_tm_nearest_neighbor("GCGTGAACTG", na_conc_m=0.5).tm_c
    assert high_salt > low_salt


def test_nn_tm_self_complementary_detection():
    """Паліндром GCGC дорівнює своєму reverse_complement — авто-виявлення."""
    r = calc_tm_nearest_neighbor("GCGC")
    assert r.self_complementary is True
    r2 = calc_tm_nearest_neighbor("GCGTGAACTG")
    assert r2.self_complementary is False


def test_nn_tm_self_comp_penalty_applied():
    """Самокомплементарний дуплекс отримує ΔS°_sym = -1.4 cal/(mol·K).

    Штраф симетрії додається лише до ентропії (ΔS стає більш від'ємним).
    Напрямок зміни самого Tm залежить від послідовності: при self_comp
    змінюється ще й x у ln(CT/x) з 4 на 1, і для коротких оліго цей
    ентропійно-концентраційний зсув може переважити ΔS-штраф. Тому
    твердження про Tm тут не робимо — лише про ΔS, який і є власне
    «штрафом симетрії» за визначенням SantaLucia.
    """
    auto = calc_tm_nearest_neighbor("GCGC")  # авто=True
    forced_false = calc_tm_nearest_neighbor("GCGC", self_complementary=False)
    # Без штрафу симетрії ΔS° вищий (менш від'ємний) рівно на 1.4.
    assert forced_false.delta_s > auto.delta_s
    assert auto.delta_s - forced_false.delta_s == pytest.approx(-1.4)
    # А от знаменник Tm змінюється двома шляхами: ΔS-штраф + ln(CT/4)->ln(CT/1).
    # Перевіримо лише, що обидва значення скінченні (немає ділення на нуль).
    assert math.isfinite(auto.tm_c)
    assert math.isfinite(forced_false.tm_c)


def test_nn_tm_gc_rich_higher_than_at_rich():
    """GC-багатий оліго плавиться вище за A/T-багатий тієї ж довжини."""
    gc = calc_tm_nearest_neighbor("GCGCGCGC", self_complementary=False).tm_c
    at = calc_tm_nearest_neighbor("ATATATAT", self_complementary=False).tm_c
    assert gc > at


def test_nn_tm_reverse_complement_gives_same_tm():
    """Дуплекс не залежить від того, який ланцюг взяли за верхній."""
    forward = calc_tm_nearest_neighbor("GCGTGAACTG").tm_c
    rc = reverse_complement("GCGTGAACTG")
    backward = calc_tm_nearest_neighbor(rc).tm_c
    assert forward == pytest.approx(backward, abs=1e-6)


# ---------- calc_tm_nearest_neighbor: валідація ----------


def test_nn_tm_rejects_empty():
    """Порожня послідовність відкидається ще на валідації алфавіту."""
    with pytest.raises(InvalidSequenceError, match="порожньою"):
        calc_tm_nearest_neighbor("")


def test_nn_tm_rejects_single_nucleotide():
    """1 нт — замало для NN (потрібна щонайменше 1 dinucleotide-стопка)."""
    with pytest.raises(InvalidSequenceError, match="щонайменше 2 нуклеотиди"):
        calc_tm_nearest_neighbor("A")


@pytest.mark.parametrize("seq", ["ATGX", "AUGC", "AT GC"])
def test_nn_tm_rejects_invalid_bases(seq):
    with pytest.raises(InvalidSequenceError):
        calc_tm_nearest_neighbor(seq)


@pytest.mark.parametrize("conc", [0.0, -1e-9])
def test_nn_tm_rejects_nonpositive_concentration(conc):
    with pytest.raises(InvalidParameterError, match="Концентрація оліго"):
        calc_tm_nearest_neighbor("GCGTGAACTG", oligo_conc_m=conc)


@pytest.mark.parametrize("na", [0.0, -0.05, 2.0])
def test_nn_tm_rejects_bad_salt(na):
    with pytest.raises(InvalidParameterError, match="Концентрація Na+"):
        calc_tm_nearest_neighbor("GCGTGAACTG", na_conc_m=na)


def test_nn_tm_all_16_dinucleotides_covered():
    """Жоден dinucleotide не має падати з 'Стопка відсутня'."""
    for a in "ATGC":
        for b in "ATGC":
            seq = a + b + "GCGT"  # гарантуємо довжину ≥ 2
            # Не повинно підняти InvalidSequenceError про стопку:
            calc_tm_nearest_neighbor(seq)


# ---------- oligo_mw ----------


@pytest.mark.parametrize(
    "seq, expected",
    [
        ("A", OLIGO_MW_BASES["A"] - OLIGO_MW_CORRECTION),
        ("T", OLIGO_MW_BASES["T"] - OLIGO_MW_CORRECTION),
        ("G", OLIGO_MW_BASES["G"] - OLIGO_MW_CORRECTION),
        ("C", OLIGO_MW_BASES["C"] - OLIGO_MW_CORRECTION),
        ("AT", OLIGO_MW_BASES["A"] + OLIGO_MW_BASES["T"] - OLIGO_MW_CORRECTION),
        (
            "GCGTGAACTG",
            sum(OLIGO_MW_BASES[b] for b in "GCGTGAACTG") - OLIGO_MW_CORRECTION,
        ),
    ],
)
def test_oligo_mw_values(seq, expected):
    assert oligo_mw(seq) == pytest.approx(expected)


def test_oligo_mw_monophosphate_formula():
    """Для 1-мера формула дає чистий нуклеозид (dA = 313.21 - 61.96 = 251.25)."""
    assert oligo_mw("A") == pytest.approx(251.25)


def test_oligo_mw_scales_linearly_after_correction():
    """Додавання 1 нуклеотиду додає його MW (константа -61.96 лишається одна)."""
    mw_short = oligo_mw("GCGT")
    mw_long = oligo_mw("GCGTA")
    assert mw_long - mw_short == pytest.approx(OLIGO_MW_BASES["A"])


@pytest.mark.parametrize("seq", ["", "ATGX", "a t"])
def test_oligo_mw_rejects_invalid(seq):
    with pytest.raises(InvalidSequenceError):
        oligo_mw(seq)


def test_oligo_mw_case_insensitive():
    assert oligo_mw("gctg") == pytest.approx(oligo_mw("GCTG"))


# ---------- oligo_molarity_to_mass / oligo_mass_to_molarity ----------


@pytest.mark.parametrize("conc_um", [0.0, 0.25, 1.0, 10.0, 100.0])
def test_molarity_mass_round_trip(conc_um):
    """Перетворення туди-назад повертає початкове значення (1 µМ ↔ нг/µл)."""
    seq = "GCGTGAACTG"
    mass = oligo_molarity_to_mass(seq, conc_um)
    back = oligo_mass_to_molarity(seq, mass)
    assert back == pytest.approx(conc_um)


def test_molarity_to_mass_known_value():
    """0.25 µМ × 3068.06 Да / 1000 = 0.767015 нг/µл (типовий праймер)."""
    seq = "GCGTGAACTG"
    mw = oligo_mw(seq)
    assert oligo_molarity_to_mass(seq, 0.25) == pytest.approx(0.25 * mw / 1000.0)


def test_mass_to_molarity_known_value():
    """Зворотній: 100 нг/µл × 1000 / MW = µМ."""
    seq = "GCGTGAACTG"
    mw = oligo_mw(seq)
    assert oligo_mass_to_molarity(seq, 100.0) == pytest.approx(100.0 * 1000.0 / mw)


def test_molarity_to_mass_zero_concentration():
    assert oligo_molarity_to_mass("GCGTGAACTG", 0.0) == 0.0


def test_mass_to_molarity_zero_concentration():
    assert oligo_mass_to_molarity("GCGTGAACTG", 0.0) == 0.0


@pytest.mark.parametrize("conc", [-0.1, -100.0])
def test_molarity_to_mass_rejects_negative(conc):
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        oligo_molarity_to_mass("GCGTGAACTG", conc)


@pytest.mark.parametrize("conc", [-0.1, -100.0])
def test_mass_to_molarity_rejects_negative(conc):
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        oligo_mass_to_molarity("GCGTGAACTG", conc)


def test_molarity_mass_invalid_sequence():
    with pytest.raises(InvalidSequenceError):
        oligo_molarity_to_mass("ATGX", 1.0)
    with pytest.raises(InvalidSequenceError):
        oligo_mass_to_molarity("ATGX", 1.0)


# ---------- calc_tm_with_formamide ----------


def test_formamide_zero_percent_equals_plain_nn_tm():
    """0% формаміду — Tm збігається зі звичайним NN."""
    seq = "GCGTGAACTG"
    plain = calc_tm_nearest_neighbor(seq).tm_c
    with_form = calc_tm_with_formamide(seq, formamide_percent=0.0).tm_c
    assert with_form == pytest.approx(plain, abs=1e-6)


@pytest.mark.parametrize("percent", [10.0, 25.0, 50.0, 80.0])
def test_formamide_lowers_tm_by_0_6_per_percent(percent):
    """Кожен 1% знижує Tm на 0.6 °C (Sadhu, Blake)."""
    seq = "GCGTGAACTG"
    base = calc_tm_with_formamide(seq, formamide_percent=0.0).tm_c
    lowered = calc_tm_with_formamide(seq, formamide_percent=percent).tm_c
    assert base - lowered == pytest.approx(FORMAMIDE_TM_FACTOR * percent)


def test_formamide_preserves_thermodynamics():
    """ΔH°, ΔS° не змінюються формамідом — знижується лише Tm."""
    seq = "GCGTGAACTG"
    plain = calc_tm_nearest_neighbor(seq)
    with_form = calc_tm_with_formamide(seq, formamide_percent=50.0)
    assert with_form.delta_h == pytest.approx(plain.delta_h)
    assert with_form.delta_s == pytest.approx(plain.delta_s)


@pytest.mark.parametrize("percent", [-0.1, 100.1, 200.0])
def test_formamide_rejects_out_of_range(percent):
    with pytest.raises(InvalidParameterError, match="формаміду"):
        calc_tm_with_formamide("GCGTGAACTG", formamide_percent=percent)


def test_formamide_rejects_invalid_sequence():
    with pytest.raises(InvalidSequenceError):
        calc_tm_with_formamide("ATGX", formamide_percent=10.0)


# ---------- calc_annealing_temp ----------


def test_anneal_simple_method():
    """T_a = Tm(праймер) - 5 °C."""
    seq = "GCGTGAACTG"
    tm = calc_tm_nearest_neighbor(seq).tm_c
    assert calc_annealing_temp(seq, method="simple") == pytest.approx(
        tm - TA_SIMPLE_MARGIN
    )


def test_anneal_rychlik_formula():
    """T_a = 0.3·Tm(праймер) + 0.7·Tm(продукт) - 14.9 (Rychlik 1990)."""
    primer = "GCGTGAACTG"
    product = "ATGC" * 50  # 200 bp амплікон
    tm_p = calc_tm_nearest_neighbor(primer).tm_c
    tm_prod = calc_tm_nearest_neighbor(product).tm_c
    expected = (
        TA_RYCHLIK_W_PRIMER * tm_p + TA_RYCHLIK_W_PRODUCT * tm_prod - TA_RYCHLIK_OFFSET
    )
    assert calc_annealing_temp(primer, product, method="rychlik") == pytest.approx(
        expected
    )


def test_anneal_simple_does_not_need_product():
    """Метод simple працює без product_seq."""
    ta = calc_annealing_temp("GCGTGAACTG", method="simple")
    assert isinstance(ta, float)


def test_anneal_rychlik_requires_product():
    with pytest.raises(InvalidParameterError, match=" послідовність продукту"):
        calc_annealing_temp("GCGTGAACTG", method="rychlik")


@pytest.mark.parametrize("method", ["basic", "wallace", "", "RYCHLIK"])
def test_anneal_rejects_unknown_method(method):
    with pytest.raises(InvalidParameterError, match="Невідомий метод"):
        calc_annealing_temp("GCGTGAACTG", method=method)


def test_anneal_rychlik_uses_lower_than_simple_when_product_high_tm():
    """Для довгого GC-багатого продукту Rychlik дає вищу T_a за simple."""
    primer = "GCGTGAACTG"
    product = "GCGC" * 50  # GC-багатий 200 bp
    rychlik = calc_annealing_temp(primer, product, method="rychlik")
    simple = calc_annealing_temp(primer, method="simple")
    # Rychlik з GC-багатим продуктом зміщує T_a вгору (0.7·Tm_продукту велике).
    assert rychlik > simple


def test_anneal_rejects_invalid_sequence():
    with pytest.raises(InvalidSequenceError):
        calc_annealing_temp("ATGX", method="simple")
    with pytest.raises(InvalidSequenceError):
        calc_annealing_temp("GCGTGAACTG", "ATGX", method="rychlik")
