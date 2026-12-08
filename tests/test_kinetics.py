"""Тести для модуля kinetics (v0.14): Michaelis-Menten, лінійні
перетворення, kcat, інгібування, fit Ki, Cheng-Prusoff, Hill,
Arrhenius, Eyring TST.

Стратегія:
- синтетичні дані без шуму — точне відновлення параметрів;
- внутрішня узгодженість: v(Km) = Vmax/2, kcat = Vmax/[E];
- аналітичні формули лінійних перетворень (LB/EH/HW нахил/перетин);
- 4 типи інгібування — перевірка змін Vmax_app/Km_app;
- класифікація інгібування за співвідношенням Vmax/Km;
- fit Ki на синтетичних даних v(S, [I]) — відновлення Vmax/Km/Ki;
- Cheng-Prusoff IC50→Ki для 4 типів + аналітична перевірка;
- Hill на кооперативних даних — відновлення n, K0.5;
- Arrhenius та Eyring на синтетиці з відомими Ea/ΔH/ΔS.
"""

import numpy as np
import pytest

from biochem_calc.exceptions import InvalidParameterError
from biochem_calc.kinetics import (
    arrhenius_activation_energy,
    catalytic_efficiency,
    cheng_prusoff_ic50_to_ki,
    classify_inhibition,
    competitive_inhibition_ki,
    eadie_hofstee,
    eyring_transition_state,
    fit_michaelis_menten,
    hanes_woolf,
    hill_equation_fit,
    inhibition_apparent,
    kcat,
    lineweaver_burk,
    michaelis_menten,
    noncompetitive_inhibition_ki,
    uncompetitive_inhibition_ki,
)

# ---------- michaelis_menten (пряме рівняння) ----------


def test_mm_at_zero_substrate():
    """v(0) = 0 — немає субстрату, немає реакції."""
    assert michaelis_menten(0.0, 100.0, 10.0) == pytest.approx(0.0)


def test_mm_at_km_is_half_vmax():
    """v(Km) = Vmax·Km/(Km+Km) = Vmax/2 — визначення Km."""
    assert michaelis_menten(10.0, 100.0, 10.0) == pytest.approx(50.0)


def test_mm_saturates_to_vmax():
    """v(1000·Km) ≈ Vmax·(1000/1001) ≈ 0.999·Vmax."""
    assert michaelis_menten(10000.0, 100.0, 10.0) == pytest.approx(
        100.0 * 10000 / 10010, rel=1e-6
    )


def test_mm_list_input():
    """Список концентрацій → список швидкостей."""
    v = michaelis_menten([0, 5, 10, 20, 100], 100, 10)
    assert isinstance(v, list)
    assert v[0] == pytest.approx(0.0)
    assert v[2] == pytest.approx(50.0)  # Km = 10
    assert v[4] == pytest.approx(100 * 100 / 110)  # S=100


def test_mm_rejects_zero_vmax():
    with pytest.raises(InvalidParameterError, match="Vmax"):
        michaelis_menten(1.0, 0.0, 10.0)


def test_mm_rejects_zero_km():
    with pytest.raises(InvalidParameterError, match="Km"):
        michaelis_menten(1.0, 100.0, 0.0)


def test_mm_rejects_negative_substrate():
    with pytest.raises(InvalidParameterError, match="від'ємним"):
        michaelis_menten(-1.0, 100.0, 10.0)


# ---------- fit_michaelis_menten ----------


def test_fit_mm_recovers_exact_params():
    """На ідеальних даних fit точно відновлює Vmax та Km."""
    Vmax_true, Km_true = 50.0, 5.0
    s = [0.5, 1, 2, 5, 10, 20, 50]
    v = [Vmax_true * si / (Km_true + si) for si in s]
    r = fit_michaelis_menten(s, v)
    assert r.vmax == pytest.approx(Vmax_true, rel=1e-4)
    assert r.km == pytest.approx(Km_true, rel=1e-4)
    assert r.r_squared == pytest.approx(1.0, abs=1e-6)


def test_fit_mm_returns_dataclass():
    r = fit_michaelis_menten([1, 2, 5, 10, 20], [9, 16.7, 25, 33, 40])
    assert hasattr(r, "vmax") and hasattr(r, "km")
    assert hasattr(r, "vmax_std") and hasattr(r, "km_std")
    assert hasattr(r, "r_squared")


def test_fit_mm_with_p0_hint():
    """Явний p0 дає той самий результат на ідеальних даних."""
    s = [1, 2, 5, 10, 20]
    Vmax_true, Km_true = 100.0, 10.0
    v = [Vmax_true * si / (Km_true + si) for si in s]
    r = fit_michaelis_menten(s, v, p0=(100.0, 10.0))
    assert r.vmax == pytest.approx(Vmax_true, rel=1e-4)
    assert r.km == pytest.approx(Km_true, rel=1e-4)


def test_fit_mm_rejects_too_few_points():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        fit_michaelis_menten([1, 2], [1, 2])


def test_fit_mm_rejects_mismatched_lengths():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        fit_michaelis_menten([1, 2, 3], [1, 2])


def test_fit_mm_rejects_negative_substrate():
    with pytest.raises(InvalidParameterError, match="від'ємним"):
        fit_michaelis_menten([1, 2, -1], [1, 2, 1])


def test_fit_mm_rejects_negative_rate():
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        fit_michaelis_menten([1, 2, 3], [1, -2, 3])


# ---------- lineweaver_burk ----------


def test_lineweaver_burk_recovers_vmax_and_km():
    """На ідеальних даних LB-регресія точно дає Vmax, Km."""
    Vmax_true, Km_true = 50.0, 5.0
    s = [1, 2, 5, 10, 20]
    v = [Vmax_true * si / (Km_true + si) for si in s]
    r = lineweaver_burk(s, v)
    # slope = Km/Vmax, intercept = 1/Vmax
    assert r.slope == pytest.approx(Km_true / Vmax_true, rel=1e-6)
    assert r.intercept == pytest.approx(1.0 / Vmax_true, rel=1e-6)
    assert r.r_squared == pytest.approx(1.0, abs=1e-9)


def test_lineweaver_burk_x_is_inverse_s():
    """x = 1/[S] — перевірка лінеаризації."""
    r = lineweaver_burk([1, 2, 4], [10, 20, 40])
    assert r.x == pytest.approx([1.0, 0.5, 0.25])


def test_lineweaver_burk_rejects_zero_substrate():
    with pytest.raises(InvalidParameterError, match="∞"):
        lineweaver_burk([0, 1, 2], [1, 2, 3])


def test_lineweaver_burk_rejects_zero_rate():
    with pytest.raises(InvalidParameterError, match="∞"):
        lineweaver_burk([1, 2, 3], [0, 2, 3])


def test_lineweaver_burk_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 2"):
        lineweaver_burk([1], [1])


# ---------- eadie_hofstee ----------


def test_eadie_hofstee_slope_is_neg_km():
    """Нахил = −Km, перетин = Vmax."""
    Vmax_true, Km_true = 50.0, 5.0
    s = [1, 2, 5, 10, 20]
    v = [Vmax_true * si / (Km_true + si) for si in s]
    r = eadie_hofstee(s, v)
    assert r.slope == pytest.approx(-Km_true, rel=1e-6)
    assert r.intercept == pytest.approx(Vmax_true, rel=1e-6)


def test_eadie_hofstee_x_is_v_over_s():
    """x = v/[S]."""
    r = eadie_hofstee([1, 2, 4], [10, 16, 20])
    assert r.x[0] == pytest.approx(10.0)  # v[0]/s[0] = 10/1
    assert r.x[1] == pytest.approx(8.0)  # 16/2


def test_eadie_hofstee_rejects_zero_substrate():
    with pytest.raises(InvalidParameterError, match="∞"):
        eadie_hofstee([0, 1, 2], [1, 2, 3])


# ---------- hanes_woolf ----------


def test_hanes_woolf_recovers_vmax_and_km():
    """Нахил = 1/Vmax, перетин = Km/Vmax."""
    Vmax_true, Km_true = 50.0, 5.0
    s = [1, 2, 5, 10, 20]
    v = [Vmax_true * si / (Km_true + si) for si in s]
    r = hanes_woolf(s, v)
    assert r.slope == pytest.approx(1.0 / Vmax_true, rel=1e-6)
    assert r.intercept == pytest.approx(Km_true / Vmax_true, rel=1e-6)


def test_hanes_woolf_x_is_substrate():
    """x = [S]."""
    r = hanes_woolf([1, 2, 4], [10, 16, 20])
    assert r.x == pytest.approx([1.0, 2.0, 4.0])


def test_hanes_woolf_rejects_zero_rate():
    with pytest.raises(InvalidParameterError, match="∞"):
        hanes_woolf([1, 2, 3], [0, 2, 3])


def test_hanes_woolf_rejects_zero_substrate():
    with pytest.raises(InvalidParameterError, match="0"):
        hanes_woolf([0, 1, 2], [1, 2, 3])


# ---------- kcat та catalytic_efficiency ----------


def test_kcat_simple_division():
    """kcat = Vmax/[E]: Vmax=1e-6, [E]=2e-9 → 500 s⁻¹."""
    assert kcat(1e-6, 2e-9) == pytest.approx(500.0)


def test_kcat_returns_inverse_seconds():
    """Одиниці: Vmax (M/s) / [E] (M) = s⁻¹."""
    assert kcat(2e-5, 1e-8) == pytest.approx(2000.0)  # s⁻¹


def test_kcat_rejects_zero_vmax():
    with pytest.raises(InvalidParameterError, match="Vmax"):
        kcat(0.0, 1e-6)


def test_kcat_rejects_zero_enzyme():
    with pytest.raises(InvalidParameterError, match="активні сайти"):
        kcat(1e-6, 0.0)


def test_catalytic_efficiency_simple():
    """kcat/Km = 500/1e-4 = 5e6 M⁻¹s⁻¹."""
    assert catalytic_efficiency(500.0, 1e-4) == pytest.approx(5e6)


def test_catalytic_efficiency_high_is_perfect():
    """kcat/Km > 1e8 — "кінетична досконалість" (Eickhorn 1990)."""
    eff = catalytic_efficiency(1e5, 1e-3)  # 1e8 M⁻¹s⁻¹
    assert eff >= 1e8


def test_catalytic_efficiency_rejects_zero():
    with pytest.raises(InvalidParameterError, match="Km"):
        catalytic_efficiency(500.0, 0.0)


# ---------- inhibition_apparent ----------


def test_inhibition_competitive_only_km_changes():
    """Конкурентне: Km_app = Km·(1+[I]/Ki), Vmax_app = Vmax."""
    r = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=20.0,
        ki=5.0,
        inhibition_type="competitive",
    )
    assert r.vmax_app == pytest.approx(100.0)  # не змінився
    assert r.km_app == pytest.approx(10.0 * (1 + 20 / 5))  # 50
    assert r.factor_vmax == pytest.approx(1.0)
    assert r.factor_km == pytest.approx(5.0)


def test_inhibition_noncompetitive_only_vmax_changes():
    """Неконкурентне (α=1): Vmax_app = Vmax/(1+[I]/Ki), Km_app = Km."""
    r = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=20.0,
        ki=5.0,
        inhibition_type="noncompetitive",
    )
    assert r.vmax_app == pytest.approx(100.0 / 5.0)  # 20
    assert r.km_app == pytest.approx(10.0)
    assert r.factor_vmax == pytest.approx(0.2)
    assert r.factor_km == pytest.approx(1.0)


def test_inhibition_uncompetitive_both_drop():
    """Безконкурентне: обидва падають у (1+[I]/Ki) разів."""
    r = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=20.0,
        ki=5.0,
        inhibition_type="uncompetitive",
    )
    assert r.vmax_app == pytest.approx(100.0 / 5.0)  # 20
    assert r.km_app == pytest.approx(10.0 / 5.0)  # 2
    assert r.factor_vmax == pytest.approx(0.2)
    assert r.factor_km == pytest.approx(0.2)


def test_inhibition_uncompetitive_factors_equal():
    """Безконкурентне: factor_vmax == factor_km (обидва 1/(1+[I]/Ki))."""
    r = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=15.0,
        ki=5.0,
        inhibition_type="uncompetitive",
    )
    assert r.factor_vmax == pytest.approx(r.factor_km)


def test_inhibition_mixed_requires_alpha():
    """Mixed без alpha — помилка."""
    with pytest.raises(InvalidParameterError, match="alpha"):
        inhibition_apparent(
            vmax=100.0,
            km=10.0,
            inhibitor=20.0,
            ki=5.0,
            inhibition_type="mixed",
        )


def test_inhibition_mixed_rejects_bad_alpha():
    with pytest.raises(InvalidParameterError, match="alpha"):
        inhibition_apparent(
            vmax=100.0,
            km=10.0,
            inhibitor=20.0,
            ki=5.0,
            inhibition_type="mixed",
            alpha=-1.0,
        )


def test_inhibition_mixed_alpha_one_is_noncompetitive():
    """α=1 — змішане вироджується у неконкурентне."""
    r_mixed = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=20.0,
        ki=5.0,
        inhibition_type="mixed",
        alpha=1.0,
    )
    r_noncomp = inhibition_apparent(
        vmax=100.0,
        km=10.0,
        inhibitor=20.0,
        ki=5.0,
        inhibition_type="noncompetitive",
    )
    assert r_mixed.vmax_app == pytest.approx(r_noncomp.vmax_app, rel=1e-3)
    assert r_mixed.km_app == pytest.approx(r_noncomp.km_app, rel=1e-3)


def test_inhibition_zero_inhibitor_is_no_effect():
    """[I]=0 — інгібітор не працює, Vmax_app = Vmax, Km_app = Km."""
    for t in ["competitive", "noncompetitive", "uncompetitive"]:
        r = inhibition_apparent(
            vmax=100.0,
            km=10.0,
            inhibitor=0.0,
            ki=5.0,
            inhibition_type=t,
        )
        assert r.factor_vmax == pytest.approx(1.0)
        assert r.factor_km == pytest.approx(1.0)


def test_inhibition_rejects_negative_inhibitor():
    with pytest.raises(InvalidParameterError, match="від'ємним"):
        inhibition_apparent(
            vmax=100.0,
            km=10.0,
            inhibitor=-5.0,
            ki=5.0,
            inhibition_type="competitive",
        )


def test_inhibition_rejects_zero_ki():
    with pytest.raises(InvalidParameterError, match="> 0"):
        inhibition_apparent(
            vmax=100.0,
            km=10.0,
            inhibitor=5.0,
            ki=0.0,
            inhibition_type="competitive",
        )


# ---------- classify_inhibition ----------


def test_classify_competitive():
    d = classify_inhibition(vmax=100, km=10, vmax_app=100, km_app=50)
    assert d.type == "competitive"
    assert d.vmax_ratio == pytest.approx(1.0)
    assert d.km_ratio == pytest.approx(5.0)


def test_classify_noncompetitive():
    d = classify_inhibition(vmax=100, km=10, vmax_app=50, km_app=10)
    assert d.type == "noncompetitive"
    assert d.vmax_ratio == pytest.approx(0.5)
    assert d.km_ratio == pytest.approx(1.0)


def test_classify_uncompetitive():
    d = classify_inhibition(vmax=100, km=10, vmax_app=50, km_app=5)
    assert d.type == "uncompetitive"
    assert d.vmax_ratio == pytest.approx(0.5)
    assert d.km_ratio == pytest.approx(0.5)


def test_classify_mixed():
    d = classify_inhibition(vmax=100, km=10, vmax_app=60, km_app=15)
    assert d.type == "mixed"
    assert d.vmax_ratio < 1.0
    assert d.km_ratio != pytest.approx(1.0)


def test_classify_tolerance_aware():
    """При великому tolerance невелика зміна Vmax вважається "не змінився"."""
    # Vmax_app=92 → 8% зниження. Km_app=Km (Km не змінився).
    # tolerance=0.05 → 8% > 5% → Vmax вважається зміненим → noncompetitive.
    # tolerance=0.20 → 8% < 20% → Vmax НЕ змінений → конкурентного типу
    # немає (Km теж не змін.), тож "інгібітор неактивний" гілка → noncompetitive.
    d_strict = classify_inhibition(
        vmax=100, km=10, vmax_app=92, km_app=10, tolerance=0.05
    )
    d_loose = classify_inhibition(
        vmax=100, km=10, vmax_app=92, km_app=10, tolerance=0.20
    )
    # При tolerance=0.05 Vmax вважається зміненим (8% > 5%):
    # Vmax впав, Km не змінився → noncompetitive
    assert d_strict.type == "noncompetitive"
    # При tolerance=0.20 обидва параметри вважаються незміненими
    # (8% < 20% та 0% < 20%) → гілка "інгібітор неактивний" → noncompetitive
    assert d_loose.type == "noncompetitive"


def test_classify_rejects_zero_vmax():
    with pytest.raises(InvalidParameterError, match="> 0"):
        classify_inhibition(vmax=0, km=10, vmax_app=50, km_app=10)


def test_classify_rejects_bad_tolerance():
    with pytest.raises(InvalidParameterError, match="tolerance"):
        classify_inhibition(vmax=100, km=10, vmax_app=50, km_app=10, tolerance=0.0)
    with pytest.raises(InvalidParameterError, match="tolerance"):
        classify_inhibition(vmax=100, km=10, vmax_app=50, km_app=10, tolerance=1.5)


# ---------- arrhenius_activation_energy ----------


def test_arrhenius_recovers_ea():
    """Синтетика з Ea=50 kJ/mol, A=1e10 — fit відновлює Ea."""
    Ea_true, A_true = 50000.0, 1e10
    R = 8.314
    T = [293.0, 298.0, 303.0, 310.0]
    k = [A_true * np.exp(-Ea_true / (R * t)) for t in T]
    r = arrhenius_activation_energy(T, k)
    assert r["ea_kj"] == pytest.approx(50.0, rel=1e-3)
    assert r["r_squared"] == pytest.approx(1.0, abs=1e-9)


def test_arrhenius_returns_j_and_kj():
    r = arrhenius_activation_energy([293, 298, 303, 310], [1.0, 1.5, 2.2, 3.5])
    assert r["ea_j"] == pytest.approx(r["ea_kj"] * 1000)
    assert "ln_a" in r and "r_squared" in r


def test_arrhenius_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        arrhenius_activation_energy([293, 298], [1, 2])


def test_arrhenius_rejects_zero_temp():
    with pytest.raises(InvalidParameterError, match="> 0 K"):
        arrhenius_activation_energy([0, 298, 303], [1, 2, 3])


def test_arrhenius_rejects_zero_rate():
    with pytest.raises(InvalidParameterError, match="> 0"):
        arrhenius_activation_energy([293, 298, 303], [0, 2, 3])


def test_arrhenius_rejects_mismatched():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        arrhenius_activation_energy([293, 298, 303], [1, 2])


# ---------- eyring_transition_state ----------


def test_eyring_recovers_dh_and_ds():
    """Синтетика з ΔH=45 kJ/mol, ΔS=10 J/(mol·K) — fit відновлює обидва."""
    dh_true, ds_true = 45000.0, 10.0
    R = 8.314
    kB, h = 1.380649e-23, 6.62607015e-34
    T = [293.0, 298.0, 303.0, 310.0]
    k = [(kB * t / h) * np.exp(ds_true / R - dh_true / (R * t)) for t in T]
    r = eyring_transition_state(T, k)
    assert r["dh_kj"] == pytest.approx(45.0, rel=1e-3)
    assert r["ds_j"] == pytest.approx(10.0, rel=1e-3)
    assert r["r_squared"] == pytest.approx(1.0, abs=1e-9)


def test_eyring_returns_dg_at_298():
    """ΔG‡(298) = ΔH‡ − 298.15·ΔS‡ — перевірка консистентності."""
    r = eyring_transition_state([293, 298, 303, 310], [1.0, 1.5, 2.2, 3.5])
    assert "dg_j_298" in r
    # ΔG = ΔH − T·ΔS (у J)
    expected_dg = r["dh_j"] - 298.15 * r["ds_j"]
    assert r["dg_j_298"] == pytest.approx(expected_dg, rel=1e-6)


def test_eyring_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        eyring_transition_state([293, 298], [1, 2])


def test_eyring_rejects_zero_temp():
    with pytest.raises(InvalidParameterError, match="> 0 K"):
        eyring_transition_state([0, 298, 303], [1, 2, 3])


def test_eyring_rejects_mismatched():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        eyring_transition_state([293, 298, 303], [1, 2])


# =========================================================================
# v0.14: fit Ki за даними v(S) при кількох [I]
# =========================================================================


def _gen_inhib_data(vmax, km, ki, itype, s_list, i_list):
    """Генерує синтетичні v(S, [I]) без шуму для перевірки fit."""
    from biochem_calc.kinetics import _mm_inhib_model

    s_arr = np.array(s_list, dtype=float)
    i_arr = np.array(i_list, dtype=float)
    alpha = None if itype != "mixed" else 1.0
    v_arr = _mm_inhib_model(s_arr, i_arr, vmax, km, ki, itype, alpha)
    return s_arr.tolist(), v_arr.tolist(), i_arr.tolist()


def test_competitive_ki_fit_recovers_params():
    """Конкурентний fit Ki відновлює Vmax, Km, Ki з v(S, [I])."""
    Vmax, Km, Ki = 10.0, 2.0, 1.5
    s, v, i = _gen_inhib_data(
        Vmax, Km, Ki, "competitive",
        [1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8],  # 3 криві по 4 [S]
        [0, 0, 0, 0, 1.5, 1.5, 1.5, 1.5, 3.0, 3.0, 3.0, 3.0],
    )
    r = competitive_inhibition_ki(s, v, i)
    assert r.vmax == pytest.approx(Vmax, rel=1e-4)
    assert r.km == pytest.approx(Km, rel=1e-4)
    assert r.ki == pytest.approx(Ki, rel=1e-4)
    assert r.r_squared == pytest.approx(1.0, abs=1e-9)
    assert r.inhibition_type == "competitive"
    assert r.alpha is None


def test_noncompetitive_ki_fit_recovers_params():
    """Неконкурентний fit Ki відновлює Vmax, Km, Ki."""
    Vmax, Km, Ki = 10.0, 2.0, 1.5
    s, v, i = _gen_inhib_data(
        Vmax, Km, Ki, "noncompetitive",
        [1, 2, 4, 8] * 3,
        [0, 0, 0, 0, 1.5, 1.5, 1.5, 1.5, 3.0, 3.0, 3.0, 3.0],
    )
    r = noncompetitive_inhibition_ki(s, v, i)
    assert r.vmax == pytest.approx(Vmax, rel=1e-4)
    assert r.km == pytest.approx(Km, rel=1e-4)
    assert r.ki == pytest.approx(Ki, rel=1e-4)
    assert r.r_squared == pytest.approx(1.0, abs=1e-9)
    assert r.inhibition_type == "noncompetitive"


def test_uncompetitive_ki_fit_recovers_params():
    """Безконкурентний fit Ki відновлює Vmax, Km, Ki."""
    Vmax, Km, Ki = 10.0, 2.0, 1.5
    s, v, i = _gen_inhib_data(
        Vmax, Km, Ki, "uncompetitive",
        [1, 2, 4, 8] * 3,
        [0, 0, 0, 0, 1.5, 1.5, 1.5, 1.5, 3.0, 3.0, 3.0, 3.0],
    )
    r = uncompetitive_inhibition_ki(s, v, i)
    assert r.vmax == pytest.approx(Vmax, rel=1e-4)
    assert r.km == pytest.approx(Km, rel=1e-4)
    assert r.ki == pytest.approx(Ki, rel=1e-4)
    assert r.inhibition_type == "uncompetitive"


def test_ki_fit_rejects_too_few_points():
    with pytest.raises(InvalidParameterError, match="≥ 4"):
        competitive_inhibition_ki([1, 2, 3], [1, 2, 3], [0, 0, 0])


def test_ki_fit_rejects_mismatched():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        competitive_inhibition_ki([1, 2], [1], [0, 0])


def test_ki_fit_rejects_negative():
    with pytest.raises(InvalidParameterError, match="від'ємним"):
        competitive_inhibition_ki([1, 2, 3, 4], [1, 2, 3, 4], [0, 0, -1, 0])


# =========================================================================
# v0.14: Cheng-Prusoff IC50 → Ki
# =========================================================================


def test_cheng_prusoff_competitive():
    """Ki = IC50 / (1 + [S]/Km) для конкурентного."""
    r = cheng_prusoff_ic50_to_ki(
        ic50=10.0, substrate=10.0, km=5.0, inhibition_type="competitive"
    )
    # 1 + 10/5 = 3 → Ki = 10/3 ≈ 3.333
    assert r.ki == pytest.approx(10.0 / 3.0, rel=1e-9)
    assert r.inhibition_type == "competitive"
    assert "competitive" not in r.formula or "[S]/Km" in r.formula


def test_cheng_prusoff_uncompetitive():
    """Ki = IC50 / (1 + Km/[S]) для безконкурентного."""
    r = cheng_prusoff_ic50_to_ki(
        ic50=10.0, substrate=5.0, km=10.0, inhibition_type="uncompetitive"
    )
    # 1 + 10/5 = 3 → Ki = 10/3
    assert r.ki == pytest.approx(10.0 / 3.0, rel=1e-9)
    assert r.inhibition_type == "uncompetitive"


def test_cheng_prusoff_noncompetitive_independent_of_s():
    """Для неконкурентного Ki = IC50, не залежить від [S] та Km."""
    r = cheng_prusoff_ic50_to_ki(
        ic50=5.0, substrate=100.0, km=0.1, inhibition_type="noncompetitive"
    )
    assert r.ki == pytest.approx(5.0, rel=1e-9)


def test_cheng_prusoff_mixed_with_ki_prime():
    """Для mixed з Ki' → Ki = IC50 / (1 + [S]/Ki')."""
    r = cheng_prusoff_ic50_to_ki(
        ic50=10.0, substrate=10.0, km=5.0,
        inhibition_type="mixed", ki_prime=20.0,
    )
    # 1 + 10/20 = 1.5 → Ki = 10/1.5
    assert r.ki == pytest.approx(10.0 / 1.5, rel=1e-9)


def test_cheng_prusoff_rejects_zero_ic50():
    with pytest.raises(InvalidParameterError, match="IC50"):
        cheng_prusoff_ic50_to_ki(ic50=0, substrate=1, km=1)


def test_cheng_prusoff_rejects_zero_substrate():
    with pytest.raises(InvalidParameterError, match="\\[S\\]"):
        cheng_prusoff_ic50_to_ki(ic50=1, substrate=0, km=1)


# =========================================================================
# v0.14: Hill — кооперативна кінетика
# =========================================================================


def _gen_hill_data(vmax, k05, n, s_list):
    """Генерує v = Vmax·Sⁿ/(K0.5ⁿ + Sⁿ) без шуму."""
    s_arr = np.array(s_list, dtype=float)
    v_arr = vmax * s_arr**n / (k05**n + s_arr**n)
    return s_arr.tolist(), v_arr.tolist()


def test_hill_fit_recovers_noncooperative():
    """n=1 (некооперативний) — K0.5 ≈ Km, n ≈ 1."""
    Vmax, K05, n = 10.0, 2.0, 1.0
    s, v = _gen_hill_data(Vmax, K05, n, [0.5, 1, 2, 4, 8, 16])
    r = hill_equation_fit(s, v)
    assert r.vmax == pytest.approx(Vmax, rel=1e-4)
    assert r.k05 == pytest.approx(K05, rel=1e-4)
    assert r.n == pytest.approx(n, rel=1e-4)
    assert r.r_squared == pytest.approx(1.0, abs=1e-9)


def test_hill_fit_recovers_positive_coop():
    """n>1 (позитивна кооперативність, гемоглобін-подібна)."""
    Vmax, K05, n = 10.0, 2.0, 2.5
    s, v = _gen_hill_data(Vmax, K05, n, [0.2, 0.5, 1, 2, 4, 8, 16])
    r = hill_equation_fit(s, v)
    assert r.vmax == pytest.approx(Vmax, rel=1e-3)
    assert r.k05 == pytest.approx(K05, rel=1e-3)
    assert r.n == pytest.approx(n, rel=1e-3)
    assert r.n > 1.0


def test_hill_fit_recovers_negative_coop():
    """n<1 (негативна кооперативність)."""
    Vmax, K05, n = 10.0, 2.0, 0.6
    s, v = _gen_hill_data(Vmax, K05, n, [0.2, 0.5, 1, 2, 4, 8, 16])
    r = hill_equation_fit(s, v)
    assert r.vmax == pytest.approx(Vmax, rel=1e-3)
    assert r.k05 == pytest.approx(K05, rel=1e-3)
    assert r.n == pytest.approx(n, rel=1e-3)
    assert r.n < 1.0


def test_hill_fit_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        hill_equation_fit([1, 2], [1, 2])


def test_hill_fit_rejects_zero_substrate():
    with pytest.raises(InvalidParameterError, match="\\[S\\]"):
        hill_equation_fit([0, 1, 2], [0, 1, 2])


def test_hill_fit_rejects_negative_v():
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        hill_equation_fit([1, 2, 3], [1, -1, 3])

