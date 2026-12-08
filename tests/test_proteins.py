"""Тести для модуля proteins: A280, A205, Warburg-Christian, MW,
ε280 за правилом Пейса, заряд/pI та чистота білкового зразку,
колориметрія Bradford/BCA (v0.13)."""

import math

import pytest

from biochem_calc.exceptions import InvalidParameterError, InvalidSequenceError
from biochem_calc.proteins import (
    BcaConcResult,
    BcaCurveResult,
    BradfordConcResult,
    BradfordCurveResult,
    bca_conc_from_od562,
    bca_standard_curve,
    bradford_conc_from_od595,
    bradford_standard_curve,
    calc_mw_from_sequence,
    calc_protein_conc_a205,
    calc_protein_conc_a280,
    calc_protein_conc_a280_a260,
    extinction_coeff_280,
    interpret_protein_purity,
    isoelectric_point,
    net_charge,
    protein_purity_ratio,
)

# ---------- calc_protein_conc_a280 ----------


@pytest.mark.parametrize(
    "absorbance, eps, path, expected",
    [
        (1.0, 1.0, 1.0, 1.0),  # тривіальний випадок
        (1.0, 0.5, 2.0, 1.0),  # eps * l = 1: результат не змінюється
        (2.0, 10000.0, 1.0, 2e-4),  # типовий діапазон для білків
        (0.66, 43824.0, 1.0, 1.506e-5),  # ~1 мг/мл BSA (eps = 43,824 M^-1 см^-1)
    ],
)
def test_a280_values(absorbance, eps, path, expected):
    assert calc_protein_conc_a280(absorbance, eps, path) == pytest.approx(
        expected, rel=1e-3
    )


@pytest.mark.parametrize(
    "eps, path",
    [
        (0.0, 1.0),
        (-1.0, 1.0),
        (1000.0, 0.0),
        (1000.0, -2.0),
    ],
)
def test_a280_invalid_inputs(eps, path):
    with pytest.raises(ValueError):
        calc_protein_conc_a280(1.0, eps, path)


# ---------- calc_mw_from_sequence ----------


@pytest.mark.parametrize(
    "sequence, expected",
    [
        ("A", 89.09),  # мономер: вода не віднімається
        ("AA", 89.09 * 2 - 18.015),  # один пептидний зв'язок -> одна вода
        ("AG", 89.09 + 75.07 - 18.015),  # різні амінокислоти
        ("AAA", 89.09 * 3 - 2 * 18.015),  # n-1 = 2 зв'язки -> дві води
    ],
)
def test_mw_values(sequence, expected):
    assert calc_mw_from_sequence(sequence) == pytest.approx(expected, rel=1e-6)


def test_mw_lowercase_input():
    """Реєстр не має значення: 'mk' == 'MK' (K = Lys = 146.19, не плутати з L/Ile!)."""
    assert calc_mw_from_sequence("mk") == pytest.approx(
        149.21 + 146.19 - 18.015, rel=1e-6
    )


def test_mw_rejects_unknown_aa():
    with pytest.raises(ValueError, match="Невідомі"):
        calc_mw_from_sequence("AXG")


def test_mw_rejects_empty():
    with pytest.raises(ValueError):
        calc_mw_from_sequence("")


# ---------- extinction_coeff_280 (правило Пейса) ----------


@pytest.mark.parametrize(
    "sequence, disulfides, expected_eps, expected_cystine",
    [
        ("W", "all", 5500.0, 0),  # без Cys пар нема: cystine 0
        ("Y", "all", 1490.0, 0),
        ("WY", "all", 6990.0, 0),
        ("WCY", "all", 6990.0, 0),  # непарний Cys лишається вільним
        ("WCCY", "all", 7115.0, 1),  # 5500 + 1490 + 125
        ("WCCY", "free", 6990.0, 0),  # усі Cys відновлені
        ("WCCCCY", 2, 7240.0, 2),  # явні 2 містки: 6990 + 2*125
        ("WCCCCY", 0, 6990.0, 0),
    ],
)
def test_eps_pace_values(sequence, disulfides, expected_eps, expected_cystine):
    r = extinction_coeff_280(sequence, disulfides)
    assert r.eps_molar == expected_eps
    assert r.n_cystine == expected_cystine


def test_eps_pace_counters():
    """Лічильники хромофорів — незалежно від самих внесків."""
    r = extinction_coeff_280("MWCCSSY")
    assert (r.n_trp, r.n_tyr, r.n_cys) == (1, 1, 2)


def test_eps_pace_mass():
    """eps_mass = eps_molar / MW: 'W' -> 5500/204.23 = 26.9304."""
    r = extinction_coeff_280("W")
    assert r.eps_mass == pytest.approx(26.9304, rel=1e-4)
    assert r.mw == pytest.approx(204.23)


def test_eps_pace_integration_beer_lambert():
    # 'WCCY': eps = 7115, MW = 573.695 -> A280 = 0.5 дає 7.0274e-5 M.
    # c[M] * MW[г/моль] = г/л = мг/мл -> 0.040316 мг/мл.
    r = extinction_coeff_280("WCCY")
    c_m = calc_protein_conc_a280(0.5, r.eps_molar)
    assert c_m == pytest.approx(7.0274e-5, rel=1e-3)
    assert c_m * r.mw == pytest.approx(0.040316, rel=1e-3)


@pytest.mark.parametrize("disulfides", ["bogus", "1.5", None])
def test_eps_pace_bad_disulfides(disulfides):
    with pytest.raises(InvalidParameterError):
        extinction_coeff_280("WCCY", disulfides)


def test_eps_pace_too_many_disulfides():
    with pytest.raises(InvalidParameterError, match="0..1"):
        extinction_coeff_280("WCCY", 2)  # пар Cys тільки одна


def test_eps_pace_negative_disulfides():
    with pytest.raises(InvalidParameterError):
        extinction_coeff_280("WCCY", -1)


@pytest.mark.parametrize("sequence", ["", "WX", "WCCYX"])
def test_eps_pace_bad_sequence(sequence):
    with pytest.raises(InvalidSequenceError):
        extinction_coeff_280(sequence)


# ---------- net_charge / isoelectric_point ----------


def test_net_charge_extremes():
    # pH 0: заряджені N-термінь (+1) і Lys (+1); C-термінь і Asp ще нейтральні.
    assert net_charge("KD", 0.0) == pytest.approx(2.0, abs=0.001)
    # pH 14: заряджені C-термінь (-1) і Asp (-1); Lys і N-термінь розряджені.
    assert net_charge("KD", 14.0) == pytest.approx(-2.0, abs=0.001)


def test_net_charge_monotone():
    """Заряд монотонно спадає з pH — на цьому тримається бісекція pI."""
    seq = "MKRHDCEY"
    charges = [net_charge(seq, ph) for ph in (2.0, 7.0, 12.0)]
    assert charges[0] > charges[1] > charges[2]


def test_net_charge_composition_invariance():
    # Заряд залежить лише від складу, не від порядку залишків.
    assert net_charge("KRHD", 7.0) == pytest.approx(net_charge("DHRK", 7.0))


@pytest.mark.parametrize("sequence", ["KD", "MRHG", "DEKA", "WCCY"])
def test_pi_is_zero_charge_point(sequence):
    pi = isoelectric_point(sequence)
    assert abs(net_charge(sequence, pi)) < 1e-4


def test_pi_emboss_anchor():
    # Зовнішня контрольна точка: pI(ADK) за шкалою EMBOSS = 6.34
    # (peptidechemistry.org, гайд по pKa-шкалах).
    assert isoelectric_point("ADK") == pytest.approx(6.34, abs=0.05)


def test_pi_ordering():
    assert isoelectric_point("DDDD") < 4.0
    assert isoelectric_point("KKKK") > 11.0
    assert (
        isoelectric_point("DDDD") < isoelectric_point("ADK") < isoelectric_point("KKKK")
    )


def test_pi_composition_invariance():
    assert isoelectric_point("ADK") == pytest.approx(isoelectric_point("KDA"))


@pytest.mark.parametrize("sequence", ["", "KX"])
def test_charge_pi_bad_sequence(sequence):
    with pytest.raises(InvalidSequenceError):
        net_charge(sequence, 7.0)
    with pytest.raises(InvalidSequenceError):
        isoelectric_point(sequence)


# ---------- calc_protein_conc_a205 (метод Скопса) ----------


def test_a205_default_eps():
    assert calc_protein_conc_a205(0.31) == pytest.approx(0.01)
    assert calc_protein_conc_a205(1.24, path_length=2.0) == pytest.approx(0.02)


def test_a205_custom_eps():
    """Власний питомий ε205 (напр., виміряний для конкретного білка)."""
    assert calc_protein_conc_a205(0.62, extinction_coeff=62.0) == pytest.approx(0.01)


@pytest.mark.parametrize(
    "eps, path",
    [
        (0.0, 1.0),
        (-31.0, 1.0),
        (31.0, 0.0),
        (31.0, -1.0),
    ],
)
def test_a205_invalid_inputs(eps, path):
    with pytest.raises(InvalidParameterError):
        calc_protein_conc_a205(0.5, path_length=path, extinction_coeff=eps)


# ---------- calc_protein_conc_a280_a260 (Warburg-Christian) ----------


def test_wc_values():
    # Чистий зразок (A260 = 0): формула вироджується у 1.55 * A280.
    assert calc_protein_conc_a280_a260(1.0, 0.0) == pytest.approx(1.55)
    # Рівні поглинання: 1.55 - 0.76 = 0.79.
    assert calc_protein_conc_a280_a260(1.0, 1.0) == pytest.approx(0.79)
    # Типовий випадок: 1.55*0.8 - 0.76*0.4 = 0.936.
    assert calc_protein_conc_a280_a260(0.8, 0.4) == pytest.approx(0.936)
    # Напівсантиметрова кювета подвоює концентрацію: 1.872.
    assert calc_protein_conc_a280_a260(0.8, 0.4, 0.5) == pytest.approx(1.872)


def test_wc_correction_beats_naive():
    # Домішка НК завищує A280; корекція мусить давати менше за 1.55 * A280.
    assert calc_protein_conc_a280_a260(0.8, 0.4) < 1.55 * 0.8


def test_wc_invalid_path():
    with pytest.raises(InvalidParameterError):
        calc_protein_conc_a280_a260(0.8, 0.4, 0.0)


# ---------- чистота білкового зразку ----------


def test_purity_ratio_values():
    assert protein_purity_ratio(0.3, 0.6) == pytest.approx(0.5)
    assert protein_purity_ratio(0.0, 0.5) == pytest.approx(0.0)


@pytest.mark.parametrize("a260, a280", [(0.5, 0.0), (0.5, -1.0), (-0.1, 0.5)])
def test_purity_ratio_invalid(a260, a280):
    with pytest.raises(InvalidParameterError):
        protein_purity_ratio(a260, a280)


def test_interpret_protein_purity():
    # < 0.6 — чистий білок (Trialtus Bioscience).
    assert "чистий" in interpret_protein_purity(0.5)
    # 0.6-0.8 — прийнятно, помітний внесок НК.
    assert "прийнятно" in interpret_protein_purity(0.7)
    # > 0.8 — значна домішка НК: порада про Warburg-Christian в самому вердикті.
    verdict = interpret_protein_purity(0.9)
    assert "значна" in verdict and "Warburg-Christian" in verdict


# ---------- v0.13: колориметрія Bradford / BCA ----------


def _make_bradford_curve():
    """Лінійна: OD = 0.05 × mass + 0.02."""
    std = [(1, 0.07), (5, 0.27), (10, 0.52), (15, 0.77), (20, 1.02)]
    return bradford_standard_curve(std)


def test_bradford_curve_linear():
    c = _make_bradford_curve()
    assert c.slope == pytest.approx(0.05, rel=1e-3)
    assert c.intercept == pytest.approx(0.02, abs=1e-6)
    assert c.r_squared == pytest.approx(1.0, abs=1e-6)
    assert c.linear_range_ug == (1, 20)


def test_bradford_curve_returns_dataclass():
    assert isinstance(_make_bradford_curve(), BradfordCurveResult)


def test_bradford_curve_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 4"):
        bradford_standard_curve([(1, 0.1), (5, 0.3)])


def test_bradford_curve_rejects_zero_mass():
    with pytest.raises(InvalidParameterError, match="> 0"):
        bradford_standard_curve([(0, 0.1), (1, 0.2), (5, 0.3), (10, 0.5)])


def test_bradford_curve_rejects_same_od():
    with pytest.raises(InvalidParameterError, match="однакові"):
        bradford_standard_curve([(1, 0.5), (5, 0.5), (10, 0.5), (20, 0.5)])


def test_bradford_conc_in_linear_range():
    c = _make_bradford_curve()
    # OD 0.5 → mass = (0.5 - 0.02)/0.05 = 9.6 µg
    r = bradford_conc_from_od595(0.5, c, sample_volume_ul=10, assay_volume_ml=1.0)
    assert r.mass_ug == pytest.approx(9.6, rel=1e-3)
    assert r.in_linear_range is True


def test_bradford_conc_above_range_warns():
    c = _make_bradford_curve()
    # OD 1.5 → mass = (1.5 - 0.02)/0.05 = 29.6 µg > 20
    r = bradford_conc_from_od595(1.5, c, sample_volume_ul=10, assay_volume_ml=1.0)
    assert r.in_linear_range is False
    assert "розведіть" in r.note


def test_bradford_conc_below_range_warns():
    c = _make_bradford_curve()
    # OD 0.025 → mass = 0.1 µg < 1
    r = bradford_conc_from_od595(0.025, c, sample_volume_ul=10, assay_volume_ml=1.0)
    assert r.in_linear_range is False


def test_bradford_conc_with_dilution():
    c = _make_bradford_curve()
    r1 = bradford_conc_from_od595(0.5, c, sample_volume_ul=10)
    r2 = bradford_conc_from_od595(0.5, c, sample_volume_ul=10, dilution_factor=2)
    assert r2.mass_ug == pytest.approx(2 * r1.mass_ug)


def test_bradford_conc_rejects_negative_od():
    c = _make_bradford_curve()
    with pytest.raises(InvalidParameterError, match="< 0"):
        bradford_conc_from_od595(-0.1, c)


def test_bradford_conc_returns_dataclass():
    c = _make_bradford_curve()
    r = bradford_conc_from_od595(0.5, c, sample_volume_ul=10)
    assert isinstance(r, BradfordConcResult)


# ---------- BCA ----------


def _make_bca_curve():
    """4PL: A=0.05, B=1.0, C=200, D=2.0."""
    A, B, C, D = 0.05, 1.0, 200.0, 2.0
    concs = [20, 50, 100, 250, 500, 1000, 2000]
    ods = [D + (A - D) / (1 + (x / C) ** B) for x in concs]
    return bca_standard_curve(list(zip(concs, ods, strict=True)))


def test_bca_curve_recovers_parameters():
    bc = _make_bca_curve()
    assert bc.a == pytest.approx(0.05, abs=1e-3)
    assert bc.b == pytest.approx(1.0, abs=1e-3)
    assert bc.c == pytest.approx(200.0, abs=1e-3)
    assert bc.d == pytest.approx(2.0, abs=1e-3)
    assert bc.r_squared == pytest.approx(1.0, abs=1e-4)


def test_bca_curve_returns_dataclass():
    assert isinstance(_make_bca_curve(), BcaCurveResult)


def test_bca_curve_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 6"):
        bca_standard_curve([(10, 0.1), (50, 0.3), (100, 0.5)])


def test_bca_curve_rejects_zero_conc():
    pts = [(0, 0.1), (50, 0.3), (100, 0.5), (250, 0.8), (500, 1.2), (1000, 1.5)]
    with pytest.raises(InvalidParameterError, match="> 0"):
        bca_standard_curve(pts)


def test_bca_conc_in_valid_range():
    bc = _make_bca_curve()
    # OD 1.0 — в середині (між A=0.05 та D=2.0)
    r = bca_conc_from_od562(1.0, bc)
    assert r.in_valid_range is True
    # Зворотна 4PL: x = C × ((A-D)/(y-D) - 1)^(1/B)
    expected = 200.0 * ((0.05 - 2.0) / (1.0 - 2.0) - 1.0)
    assert r.conc_ug_ml == pytest.approx(expected, rel=1e-3)


def test_bca_conc_above_range_warns():
    bc = _make_bca_curve()
    # OD біля плато 1.9 → дуже висока концентрація > 2000
    r = bca_conc_from_od562(1.9, bc)
    assert r.in_valid_range is False


def test_bca_conc_outside_calibration_returns_nan():
    bc = _make_bca_curve()
    # OD нижче за A=0.05 — поза діапазоном калібрації
    r = bca_conc_from_od562(0.01, bc)
    assert math.isnan(r.conc_ug_ml)
    assert r.in_valid_range is False


def test_bca_conc_with_dilution():
    bc = _make_bca_curve()
    r1 = bca_conc_from_od562(1.0, bc)
    r2 = bca_conc_from_od562(1.0, bc, dilution_factor=5)
    assert r2.conc_ug_ml == pytest.approx(5 * r1.conc_ug_ml)


def test_bca_conc_rejects_negative_od():
    bc = _make_bca_curve()
    with pytest.raises(InvalidParameterError, match="< 0"):
        bca_conc_from_od562(-0.1, bc)


def test_bca_conc_returns_dataclass():
    bc = _make_bca_curve()
    r = bca_conc_from_od562(1.0, bc)
    assert isinstance(r, BcaConcResult)
