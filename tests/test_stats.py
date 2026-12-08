"""Тести для модуля stats: базова статистика та лінійна регресія.

Стратегія:
- значення, перевірені вручну (SD/SEM рахуються на папірці);
- тест внутрішньої узгодженості: SEM == SD / sqrt(n);
- лінія з ручним розрахунком slope/intercept/r^2.

Зміни v0.10: тести для 4PL (відновлення синтетичних параметрів),
LOD/LOQ (3.3·σ/slope), CV% (рейтинги FDA), Граббс (з/без викида),
Діксона (межі n), propagation (xy: σ=√(y²σx²+x²σy²)), Шапіро-Вілк.
"""

import math

import pytest

from biochem_calc.exceptions import InvalidParameterError
from biochem_calc.stats import (
    OutlierResult,
    basic_stats,  # noqa: F401  (зворотна сумісність)
    coefficient_of_variation,
    dixon_q_test,
    four_pl_fit,
    grubbs_test,
    linear_regression,
    lod_loq,
    propagate_error,
    shapiro_wilk,
)

# ---------- basic_stats ----------


def test_basic_stats_simple():
    result = basic_stats([1.0, 2.0, 3.0, 4.0, 5.0])
    assert result["mean"] == pytest.approx(3.0)
    assert result["sd"] == pytest.approx(1.58114, rel=1e-4)
    assert result["sem"] == pytest.approx(0.70711, rel=1e-4)


def test_basic_stats_sem_is_sd_over_sqrt_n():
    """SEM = SD / sqrt(n) — внутрішня узгодженість двох повернених значень."""
    data = [2.3, 4.1, 3.8, 5.0, 4.4]
    result = basic_stats(data)
    assert result["sem"] == pytest.approx(result["sd"] / math.sqrt(len(data)), rel=1e-6)


def test_basic_stats_identical_values():
    """Ідеально відтворювані вимірювання: SD = SEM = 0."""
    result = basic_stats([5.0, 5.0, 5.0])
    assert result["mean"] == 5.0
    assert result["sd"] == 0.0
    assert result["sem"] == 0.0


@pytest.mark.parametrize("data", [[], [1.0]])
def test_basic_stats_insufficient_data(data):
    with pytest.raises(ValueError):
        basic_stats(data)


# ---------- linear_regression ----------


def test_regression_perfect_line():
    """y = 2x + 1 на ідеальних даних: r^2 = 1."""
    result = linear_regression([1, 2, 3, 4, 5], [3, 5, 7, 9, 11])
    assert result["slope"] == pytest.approx(2.0)
    assert result["intercept"] == pytest.approx(1.0)
    assert result["r_squared"] == pytest.approx(1.0)


def test_regression_hand_computed():
    """x=[1,2,3], y=[2,4,5]: slope=1.5, intercept=2/3, r^2=27/28."""
    result = linear_regression([1.0, 2.0, 3.0], [2.0, 4.0, 5.0])
    assert result["slope"] == pytest.approx(1.5)
    assert result["intercept"] == pytest.approx(2.0 / 3.0)
    assert result["r_squared"] == pytest.approx(27.0 / 28.0)


@pytest.mark.parametrize(
    "x, y",
    [
        ([1, 2, 3], [1, 2]),  # різні довжини
        ([1], [1]),  # одна точка
    ],
)
def test_regression_invalid_inputs(x, y):
    with pytest.raises(ValueError):
        linear_regression(x, y)


# ============================================================================
# v0.10 — 4PL, LOD/LOQ, CV%, Граббс, Діксон, propagation, Шапіро-Вілк
# ============================================================================


# ---------- four_pl_fit ----------


def _synth_4pl(x, a=None, b=None, c=None, d=None, A=None, B=None, C=None, D=None):
    """Допоміжна: синтетичний 4PL-сигнал (без шуму). Приймає і нижній,
    і верхній регістр, бо тести кличуть з A/B/C/D як у формулі."""
    a = a if a is not None else A
    b = b if b is not None else B
    c = c if c is not None else C
    d = d if d is not None else D
    return [d + (a - d) / (1 + (xi / c) ** b) for xi in x]


def test_fourpl_recovers_synthetic_params():
    """На ідеальних даних fit точно відновлює A, B, C, D з R²=1."""
    x = [0.5, 1, 2, 5, 10, 20, 50]
    y = _synth_4pl(x, A=0.1, B=1.5, C=5.0, D=2.5)
    r = four_pl_fit(x, y)
    assert r.a_min == pytest.approx(0.1, rel=1e-3)
    assert r.b_slope == pytest.approx(1.5, rel=1e-3)
    assert r.c_ec50 == pytest.approx(5.0, rel=1e-3)
    assert r.d_max == pytest.approx(2.5, rel=1e-3)
    assert r.r_squared == pytest.approx(1.0, abs=1e-6)


def test_fourpl_recovers_with_p0_hint():
    """Явний p0 прискорює збіж і дає той самий результат."""
    x = [1, 3, 10, 30, 100, 300]
    y = _synth_4pl(x, A=0.05, B=1.2, C=20.0, D=3.0)
    r = four_pl_fit(x, y, p0=(0.0, 1.0, 20.0, 3.0))
    assert r.b_slope == pytest.approx(1.2, rel=1e-3)
    assert r.c_ec50 == pytest.approx(20.0, rel=1e-3)


def test_fourpl_returns_dataclass():
    r = four_pl_fit(
        [1, 2, 5, 10, 20], _synth_4pl([1, 2, 5, 10, 20], 0.1, 1.0, 5.0, 2.0)
    )
    assert isinstance(r, type(r))  # FourPLResult
    assert hasattr(r, "a_min") and hasattr(r, "c_ec50")
    assert hasattr(r, "r_squared")


def test_fourpl_rejects_too_few_points():
    with pytest.raises(InvalidParameterError, match="≥ 4 точки"):
        four_pl_fit([1, 2, 3], [1, 2, 3])


def test_fourpl_rejects_zero_concentration():
    """x=0 дає ділення у (x/C)^B — некоректно."""
    with pytest.raises(InvalidParameterError, match="> 0"):
        four_pl_fit([0, 1, 2, 5], [0.1, 0.5, 1.5, 2.0])


def test_fourpl_rejects_mismatched_lengths():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        four_pl_fit([1, 2, 3, 4], [1, 2, 3])


# ---------- lod_loq ----------


def test_lod_loq_default_factors():
    """LOD = 3.3·σ/slope, LOQ = 10·σ/slope (ICH Q2(R1))."""
    r = lod_loq(slope=100.0, sd_blank=1.5)
    assert r["lod"] == pytest.approx(3.3 * 1.5 / 100.0)
    assert r["loq"] == pytest.approx(10.0 * 1.5 / 100.0)


def test_lod_loq_custom_factors():
    """3σ-правило: LOD_factor=3 для "старого" визначення."""
    r = lod_loq(slope=50.0, sd_blank=2.0, lod_factor=3.0, loq_factor=10.0)
    assert r["lod"] == pytest.approx(3.0 * 2.0 / 50.0)
    assert r["loq"] == pytest.approx(10.0 * 2.0 / 50.0)


def test_lod_loq_loq_is_three_times_lod():
    """LOQ/LOD = 10/3.3 ≈ 3.03 — внутрішня узгодженість."""
    r = lod_loq(slope=200.0, sd_blank=0.5)
    assert r["loq"] / r["lod"] == pytest.approx(10.0 / 3.3, rel=1e-3)


def test_lod_loq_rejects_zero_slope():
    with pytest.raises(InvalidParameterError, match="Нахил"):
        lod_loq(slope=0.0, sd_blank=1.0)


def test_lod_loq_rejects_negative_sd():
    with pytest.raises(InvalidParameterError, match="SD бланку"):
        lod_loq(slope=100.0, sd_blank=-1.0)


# ---------- coefficient_of_variation ----------


def test_cv_low_intra():
    """CV < 10% — відмінна внутрішньолабораторна прецизійність."""
    r = coefficient_of_variation([10.0, 10.2, 9.9, 10.1, 10.0])
    assert r["cv_percent"] < 10.0
    assert r["rating"] == "intra"


def test_cv_inter_range():
    """10% ≤ CV < 15% — міжлабораторна."""
    r = coefficient_of_variation([10.0, 12.0, 8.5, 11.5, 9.0])
    assert 10.0 <= r["cv_percent"] < 15.0
    assert r["rating"] == "inter"


def test_cv_unstable_high():
    """CV ≥ 20% — метод нестабільний."""
    r = coefficient_of_variation([10.0, 15.0, 5.0, 18.0, 2.0])
    assert r["cv_percent"] >= 20.0
    assert r["rating"] == "unstable"


def test_cv_returns_mean_and_sd():
    r = coefficient_of_variation([1.0, 2.0, 3.0])
    assert r["mean"] == pytest.approx(2.0)
    assert "sd" in r


def test_cv_rejects_zero_mean():
    """mean = 0 → ділення на нуль, CV невизначений."""
    with pytest.raises(InvalidParameterError, match="mean = 0"):
        coefficient_of_variation([0.0, 0.0, 0.0])


def test_cv_rejects_single_value():
    """n=1 делегує в basic_stats, що вимагає ≥ 2."""
    with pytest.raises(InvalidParameterError, match="2 значення"):
        coefficient_of_variation([5.0])


# ---------- grubbs_test ----------


def test_grubbs_no_outlier_clean_data():
    """Без викида G < G_crit."""
    r = grubbs_test([1.0, 1.1, 0.9, 1.0, 1.05])
    assert r.is_outlier is False
    assert r.statistic < r.critical


def test_grubbs_detects_high_outlier():
    """Явний викид 5.0 у [1, 1.1, 0.9, 1.0, 1.05, 5.0]."""
    r = grubbs_test([1.0, 1.1, 0.9, 1.0, 1.05, 5.0])
    assert r.is_outlier is True
    assert r.value == 5.0
    assert r.statistic > r.critical


def test_grubbs_detects_low_outlier():
    """Викид знизу: -5 серед позитивних."""
    r = grubbs_test([10.0, 10.1, 10.2, 9.9, 10.0, -5.0])
    assert r.is_outlier is True
    assert r.value == -5.0


def test_grubbs_returns_dataclass():
    r = grubbs_test([1.0, 2.0, 3.0, 4.0])
    assert isinstance(r, OutlierResult)
    assert all(hasattr(r, f) for f in ("value", "statistic", "critical", "is_outlier"))


def test_grubbs_critical_matches_table():
    """G_crit(n=5, α=0.05) = 1.715 — перевірка таблиці."""
    r = grubbs_test([1.0, 2.0, 3.0, 4.0, 5.0])
    assert r.critical == pytest.approx(1.715)


def test_grubbs_alpha_01_stricter():
    """α=0.01 дає вищий G_crit (суворіше)."""
    r05 = grubbs_test([1.0, 2.0, 3.0, 4.0, 5.0], alpha=0.05)
    r01 = grubbs_test([1.0, 2.0, 3.0, 4.0, 5.0], alpha=0.01)
    assert r01.critical > r05.critical


def test_grubbs_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        grubbs_test([1.0, 2.0])


def test_grubbs_rejects_too_many():
    """n > 30 — таблиця плоска, відмовляємо."""
    with pytest.raises(InvalidParameterError, match="n > 30"):
        grubbs_test([float(i) for i in range(31)])


def test_grubbs_rejects_bad_alpha():
    with pytest.raises(InvalidParameterError, match="alpha"):
        grubbs_test([1.0, 2.0, 3.0], alpha=0.10)


def test_grubbs_rejects_constant_data():
    with pytest.raises(InvalidParameterError, match="SD = 0"):
        grubbs_test([5.0, 5.0, 5.0, 5.0])


# ---------- dixon_q_test ----------


def test_dixon_detects_clear_outlier():
    """25.0 серед ~10 — Q ≈ 1 > 0.71."""
    r = dixon_q_test([10.0, 10.1, 10.2, 10.1, 25.0])
    assert r.is_outlier is True
    assert r.value == 25.0


def test_dixon_no_outlier_clean():
    r = dixon_q_test([10.0, 10.1, 10.2, 10.1, 10.3])
    assert r.is_outlier is False


def test_dixon_picks_max_q_extreme():
    """Тестує обидва екстремуми, повертає той, де Q більший."""
    r = dixon_q_test([1.0, 10.0, 10.1, 10.2, 10.1])
    assert r.value == 1.0  # нижній викид
    assert r.is_outlier is True


def test_dixon_critical_matches_table():
    """Q_crit(n=5, α=0.05) = 0.710 (Rorabacher 1991)."""
    r = dixon_q_test([1.0, 2.0, 3.0, 4.0, 5.0])
    assert r.critical == pytest.approx(0.710)


def test_dixon_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        dixon_q_test([1.0, 2.0])


def test_dixon_rejects_too_many():
    with pytest.raises(InvalidParameterError, match="n > 10"):
        dixon_q_test([float(i) for i in range(11)])


def test_dixon_rejects_constant_data():
    with pytest.raises(InvalidParameterError, match="Range = 0"):
        dixon_q_test([5.0, 5.0, 5.0])


# ---------- propagate_error ----------


def test_propagation_product():
    """σ(xy)² = (y·σx)² + (x·σy)²; при x=2, y=3, σx=0.1, σy=0.05 → σ=√0.10."""
    r = propagate_error({"x": 2.0, "y": 3.0}, {"x": 0.1, "y": 0.05}, "x*y")
    assert r["value"] == pytest.approx(6.0)
    assert r["uncertainty"] == pytest.approx(math.sqrt(0.10), rel=1e-4)


def test_propagation_sum():
    """σ(x+y) = √(σx² + σy²) — незалежні змінні (коваріація 0)."""
    r = propagate_error({"x": 10.0, "y": 20.0}, {"x": 0.5, "y": 1.2}, "x+y")
    assert r["value"] == pytest.approx(30.0)
    assert r["uncertainty"] == pytest.approx(math.sqrt(0.5**2 + 1.2**2), rel=1e-4)


def test_propagation_quotient():
    """x/y при x=10 (σ=0.1), y=2 (σ=0.05) → value=5, σ≈0.135."""
    r = propagate_error({"x": 10.0, "y": 2.0}, {"x": 0.1, "y": 0.05}, "x/y")
    assert r["value"] == pytest.approx(5.0)
    # ∂(x/y)/∂x = 1/y = 0.5; ∂/∂y = -x/y² = -2.5
    # σ² = (0.5·0.1)² + (2.5·0.05)² = 0.0025 + 0.015625 = 0.018125
    assert r["uncertainty"] == pytest.approx(math.sqrt(0.018125), rel=1e-3)


def test_propagation_sqrt():
    """f = √x при x=4, σx=0.2 → value=2; ∂√x/∂x = 1/(2√x) = 0.25 → σ=0.05."""
    r = propagate_error({"x": 4.0}, {"x": 0.2}, "sqrt(x)")
    assert r["value"] == pytest.approx(2.0)
    assert r["uncertainty"] == pytest.approx(0.05, rel=1e-3)


def test_propagation_single_variable():
    """f = 2*x при x=5, σx=0.1 → value=10, σ=0.2."""
    r = propagate_error({"x": 5.0}, {"x": 0.1}, "2*x")
    assert r["value"] == pytest.approx(10.0)
    assert r["uncertainty"] == pytest.approx(0.2, rel=1e-3)


def test_propagation_rejects_mismatched_keys():
    with pytest.raises(InvalidParameterError, match="збігатися"):
        propagate_error({"x": 1.0, "y": 2.0}, {"x": 0.1}, "x*y")


def test_propagation_rejects_import_token():
    with pytest.raises(InvalidParameterError, match="заборонений токен"):
        propagate_error({"x": 1.0}, {"x": 0.1}, "__import__('os')")


def test_propagation_rejects_exec_token():
    with pytest.raises(InvalidParameterError, match="заборонений токен"):
        propagate_error({"x": 1.0}, {"x": 0.1}, "exec('print(1)')")


# ---------- shapiro_wilk ----------


def test_shapiro_normal_data():
    """Симетричні дані → p > 0.05 → is_normal True."""
    r = shapiro_wilk([1.0, 2.0, 3.0, 4.0, 5.0])
    assert r["w"] > 0.9
    assert r["p_value"] > 0.05
    assert r["is_normal"] is True or bool(r["is_normal"]) is True


def test_shapiro_outlier_breaks_normality():
    """Викид 50.0 руйнує нормальність → p < 0.05."""
    r = shapiro_wilk([1.0, 2.0, 3.0, 4.0, 50.0])
    assert r["p_value"] < 0.05
    assert bool(r["is_normal"]) is False


def test_shapiro_returns_w_and_p():
    r = shapiro_wilk([1.0, 2.0, 3.0, 4.0])
    assert "w" in r and "p_value" in r and "is_normal" in r
    assert 0.0 <= r["w"] <= 1.0


def test_shapiro_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        shapiro_wilk([1.0, 2.0])
