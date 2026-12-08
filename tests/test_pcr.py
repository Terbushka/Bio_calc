"""Тести для модуля pcr (v0.12): mastermix, розведення праймерів,
ефективність qPCR, маса↔копії, Ct→conc, ΔΔCt.

Стратегія:
- синтетичні дані з відомими відповідями (C1V1=C2V2, Livak 2^(−ΔΔCt));
- внутрішня узгодженість: mass↔copies зворотні, ΔΔCt Livak при ΔΔCt=−2 → 4;
- крайні випадки (target > stock, slope ≥ 0, ефективності ≠ 1.0 → Pfaffl).
"""

import math

import pytest

from biochem_calc.exceptions import InvalidParameterError
from biochem_calc.pcr import (
    MastermixResult,
    QpcrEfficiencyResult,
    copy_number_to_mass,
    ct_to_concentration,
    delta_delta_ct,
    mass_to_copy_number,
    pcr_mastermix,
    primer_dilution,
    primer_stock_to_working,
    qpcr_efficiency,
)

# ---------- pcr_mastermix ----------


def test_mastermix_basic_components():
    mm = pcr_mastermix(n_reactions=10, reaction_vol_ul=50, overhang_pct=10)
    assert isinstance(mm, MastermixResult)
    assert mm.n_reactions == 10
    # Перевіримо, що buffer_10x 5 мкл/реакцію (50/10)
    buf = next(c for c in mm.components if c.name == "buffer_10x")
    assert buf.per_reaction_ul == pytest.approx(5.0)
    # dNTP: 200e-6/10e-3 × 50 = 1.0 мкл
    dntp = next(c for c in mm.components if c.name == "dNTP")
    assert dntp.per_reaction_ul == pytest.approx(1.0)


def test_mastermix_overhang_increases_total():
    mm0 = pcr_mastermix(n_reactions=10, reaction_vol_ul=50, overhang_pct=0)
    mm10 = pcr_mastermix(n_reactions=10, reaction_vol_ul=50, overhang_pct=10)
    # 10% overhang → total × 1.1
    assert mm10.mastermix_total_ul == pytest.approx(mm0.mastermix_total_ul * 1.1)


def test_mastermix_per_reaction_volume_consistency():
    """Сума всіх компонентів на реакцію = reaction_vol_ul."""
    mm = pcr_mastermix(n_reactions=5, reaction_vol_ul=25, template_volume_ul=1)
    total = sum(c.per_reaction_ul for c in mm.components) + mm.template_per_reaction_ul
    assert total == pytest.approx(25.0)


def test_mastermix_rejects_too_concentrated_components():
    """Якщо компоненти переповнюють реакцію — помилка."""
    # Кожен компонент по 100% об'єму — неможливо
    bad = {"dNTP": (1e-6, 1e-3)}  # 1 µM stock → 1 mM target (×1000 об'єму)
    with pytest.raises(InvalidParameterError, match="> об'єму реакції"):
        pcr_mastermix(n_reactions=1, reaction_vol_ul=50, components=bad)


def test_mastermix_rejects_zero_reactions():
    with pytest.raises(InvalidParameterError, match="n_reactions"):
        pcr_mastermix(n_reactions=0)


def test_mastermix_rejects_zero_stock():
    bad = {"dNTP": (0.0, 1e-6)}
    with pytest.raises(InvalidParameterError, match="stock"):
        pcr_mastermix(n_reactions=1, components=bad)


# ---------- primer_dilution ----------


def test_primer_dilution_basic():
    """100 µM → 10 µM у 200 мкл: stock = 10×200/100 = 20 мкл."""
    assert primer_dilution(100, 10, 200) == pytest.approx(20.0)


def test_primer_dilution_no_change():
    """100 → 100 — треба весь об'єм stock."""
    assert primer_dilution(100, 100, 200) == pytest.approx(200.0)


def test_primer_dilution_rejects_target_gt_stock():
    with pytest.raises(InvalidParameterError, match="розведення неможливе"):
        primer_dilution(10, 100, 200)


def test_primer_dilution_rejects_zero():
    with pytest.raises(InvalidParameterError):
        primer_dilution(0, 10, 200)


# ---------- primer_stock_to_working ----------


def test_primer_stock_to_working_basic():
    """10 µM stock → 0.2 µM у 50 мкл: V = 0.2×50/10 = 1.0 мкл."""
    assert primer_stock_to_working(10, 0.2, 50) == pytest.approx(1.0)


def test_primer_stock_to_working_rejects_target_gt_stock():
    with pytest.raises(InvalidParameterError, match="неможливо"):
        primer_stock_to_working(0.1, 1.0, 50)


def test_primer_stock_to_working_rejects_zero():
    with pytest.raises(InvalidParameterError):
        primer_stock_to_working(10, 0, 50)


# ---------- qpcr_efficiency ----------


def test_qpcr_efficiency_perfect():
    """E=100%: slope=−3.32, ідеальні дані → E≈1.0, R²=1.0."""
    concs = [1e-6, 1e-7, 1e-8, 1e-9, 1e-10]
    cts = [-3.32 * math.log10(c) + 35 for c in concs]
    r = qpcr_efficiency(concs, cts)
    assert r.efficiency == pytest.approx(1.0, rel=1e-3)
    assert r.slope == pytest.approx(-3.32, rel=1e-3)
    assert r.r_squared == pytest.approx(1.0, abs=1e-6)
    assert r.is_good is True


def test_qpcr_efficiency_returns_dataclass():
    r = qpcr_efficiency([1e-6, 1e-7, 1e-8], [20, 23.3, 26.6])
    assert isinstance(r, QpcrEfficiencyResult)


def test_qpcr_efficiency_rejects_too_few():
    with pytest.raises(InvalidParameterError, match="≥ 3"):
        qpcr_efficiency([1e-6, 1e-7], [20, 23])


def test_qpcr_efficiency_rejects_zero_conc():
    with pytest.raises(InvalidParameterError, match="> 0"):
        qpcr_efficiency([0, 1e-7, 1e-8], [20, 23, 26])


def test_qpcr_efficiency_rejects_mismatched():
    with pytest.raises(InvalidParameterError, match="довжини"):
        qpcr_efficiency([1e-6, 1e-7], [20, 23, 26])


def test_qpcr_efficiency_rejects_positive_slope():
    """Якщо Ct зростає з conc — slope > 0, помилка."""
    with pytest.raises(InvalidParameterError, match="зростає"):
        qpcr_efficiency([1e-6, 1e-7, 1e-8], [20, 18, 16])


# ---------- mass_to_copy_number / copy_number_to_mass ----------


def test_mass_to_copies_basic():
    """1 нг 3000 bp = 1e-9 × 6.022e23 / (3000 × 660) ≈ 3.04e8."""
    n = mass_to_copy_number(1.0, 3000)
    expected = 1e-9 * 6.02214076e23 / (3000 * 660)
    assert n == pytest.approx(expected, rel=1e-3)


def test_mass_to_copies_zero_mass():
    assert mass_to_copy_number(0.0, 3000) == pytest.approx(0.0)


def test_mass_to_copies_rejects_short_dna():
    with pytest.raises(InvalidParameterError, match="length_bp"):
        mass_to_copy_number(1.0, 0)


def test_mass_to_copies_rejects_negative():
    with pytest.raises(InvalidParameterError, match="< 0"):
        mass_to_copy_number(-1.0, 3000)


def test_copies_to_mass_basic():
    """Зворотна до mass_to_copy_number: 3.04e8 copies → ~1 нг."""
    n = mass_to_copy_number(1.0, 3000)
    m = copy_number_to_mass(n, 3000)
    assert m == pytest.approx(1.0, rel=1e-6)


def test_copies_to_mass_round_trip():
    """mass → copies → mass повертає початкову масу."""
    for mass in [0.5, 2.0, 10.0]:
        for length in [500, 3000, 50000]:
            n = mass_to_copy_number(mass, length)
            m_back = copy_number_to_mass(n, length)
            assert m_back == pytest.approx(mass, rel=1e-6)


def test_copies_to_mass_rejects_short():
    with pytest.raises(InvalidParameterError, match="length_bp"):
        copy_number_to_mass(1e6, 0)


# ---------- ct_to_concentration ----------


def test_ct_to_conc_basic():
    """Ct=20, slope=−3.32, int=35 → C = 10^((20−35)/(−3.32))."""
    c = ct_to_concentration(20.0, -3.32, 35.0)
    expected = 10.0 ** ((20.0 - 35.0) / -3.32)
    assert c == pytest.approx(expected, rel=1e-3)


def test_ct_to_conc_rejects_positive_slope():
    with pytest.raises(InvalidParameterError, match="slope"):
        ct_to_concentration(20, 3.32, 35)


def test_ct_to_conc_rejects_zero_slope():
    with pytest.raises(InvalidParameterError, match="slope"):
        ct_to_concentration(20, 0, 35)


# ---------- delta_delta_ct ----------


def test_ddct_livak_upregulated():
    """ΔΔCt = −2 → fold = 2^2 = 4 (upregulated 4×)."""
    r = delta_delta_ct(
        ct_target_sample=20,
        ct_ref_sample=15,
        ct_target_control=22,
        ct_ref_control=15,
    )
    assert r.delta_delta_ct == pytest.approx(-2.0)
    assert r.fold_change == pytest.approx(4.0)
    assert r.method == "livak"


def test_ddct_livak_downregulated():
    """ΔΔCt = +2 → fold = 2^(−2) = 0.25 (downregulated 4×)."""
    r = delta_delta_ct(
        ct_target_sample=22,
        ct_ref_sample=15,
        ct_target_control=20,
        ct_ref_control=15,
    )
    assert r.delta_delta_ct == pytest.approx(2.0)
    assert r.fold_change == pytest.approx(0.25)


def test_ddct_livak_no_change():
    """ΔΔCt = 0 → fold = 1.0."""
    r = delta_delta_ct(20, 15, 20, 15)
    assert r.delta_delta_ct == pytest.approx(0.0)
    assert r.fold_change == pytest.approx(1.0)


def test_ddct_pfaffl_when_efficiency_differs():
    """E_target ≠ 1.0 → метод Pfaffl."""
    r = delta_delta_ct(20, 15, 22, 15, efficiency_target=0.95, efficiency_ref=1.0)
    assert r.method == "pfaffl"
    # fold ≠ 4.0 (Livak), бо E_target=0.95 знижує ампліфікацію
    assert r.fold_change != pytest.approx(4.0)
    assert r.fold_change > 0


def test_ddct_rejects_zero_efficiency():
    with pytest.raises(InvalidParameterError, match="Ефективності"):
        delta_delta_ct(20, 15, 22, 15, efficiency_target=0.0)


def test_ddct_returns_dataclass():
    r = delta_delta_ct(20, 15, 22, 15)
    assert hasattr(r, "fold_change") and hasattr(r, "method")
    assert hasattr(r, "delta_delta_ct")
