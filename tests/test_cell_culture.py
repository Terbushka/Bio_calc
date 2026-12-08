"""Тести для модуля cell_culture (v0.12): гемоцитометр, життєздатність,
час подвоєння, посів, кріопресервація, MOI.

Стратегія:
- синтетичні дані з відомими аналітичними відповідями (hemocytometer,
  doubling time, MOI/Poisson);
- внутрішня узгодженість: µ = ln(2)/dt, mass ↔ copies зворотні;
- обробка крайніх випадків (порожні квадрати, N ≤ N0, DMSO+FBS > 100%).
"""

import math

import pytest

from biochem_calc.cell_culture import (
    CULTURE_AREAS_CM2,
    CellCountResult,
    FreezeRecipe,
    cell_viability,
    cells_to_seed,
    count_cells_hemocytometer,
    culture_area,
    doubling_time,
    fraction_infected,
    freeze_recipe,
    growth_rate,
    moi_calc,
    moi_for_target_fraction,
    seeding_density,
    thaw_dilution,
    typical_doubling_time,
)
from biochem_calc.exceptions import InvalidParameterError

# ---------- count_cells_hemocytometer ----------


def test_count_basic_with_dilution():
    """4 квадрати, середнє 50, dilution 2 → 50×2×1e4 = 1e6 клітин/мл."""
    r = count_cells_hemocytometer(
        live_counts=[50, 55, 48, 52], dead_counts=[5, 3, 2, 4], dilution=2.0
    )
    # avg_live = (50+55+48+52)/4 = 51.25; × 2 × 1e4 = 1.025e6
    assert r.density_live == pytest.approx(1.025e6)
    # avg_dead = (5+3+2+4)/4 = 3.5; × 2 × 1e4 = 70000
    assert r.density_dead == pytest.approx(70000)
    assert r.density_total == pytest.approx(1.095e6)
    assert r.viability == pytest.approx(1.025e6 / 1.095e6, rel=1e-4)


def test_count_with_volume_gives_total_cells():
    r = count_cells_hemocytometer(
        live_counts=[100, 100], dead_counts=[0, 0], dilution=1.0, volume_ml=5.0
    )
    # density_total = 100×1×1e4 = 1e6; total = 1e6 × 5 = 5e6
    assert r.total_cells == pytest.approx(5e6)


def test_count_no_volume_total_zero():
    r = count_cells_hemocytometer(
        live_counts=[100, 100], dead_counts=[0, 0], dilution=1.0
    )
    assert r.total_cells == 0.0


def test_count_all_dead_viability_zero():
    r = count_cells_hemocytometer(
        live_counts=[0, 0], dead_counts=[100, 100], dilution=2.0
    )
    assert r.viability == pytest.approx(0.0)
    assert r.density_live == pytest.approx(0.0)


def test_count_returns_dataclass():
    r = count_cells_hemocytometer([10, 20], [1, 2], dilution=2.0)
    assert isinstance(r, CellCountResult)
    assert hasattr(r, "density_live") and hasattr(r, "viability")


def test_count_rejects_mismatched_lengths():
    with pytest.raises(InvalidParameterError, match="однакову довжину"):
        count_cells_hemocytometer([1, 2, 3], [1, 2])


def test_count_rejects_zero_dilution():
    with pytest.raises(InvalidParameterError, match="dilution"):
        count_cells_hemocytometer([1, 2], [0, 0], dilution=0)


def test_count_rejects_all_empty():
    with pytest.raises(InvalidParameterError, match="порожні"):
        count_cells_hemocytometer([0, 0], [0, 0], dilution=2.0)


# ---------- cell_viability ----------


def test_viability_basic():
    assert cell_viability(90, 10) == pytest.approx(0.9)


def test_viability_all_live():
    assert cell_viability(100, 0) == pytest.approx(1.0)


def test_viability_all_dead():
    assert cell_viability(0, 100) == pytest.approx(0.0)


def test_viability_rejects_negative():
    with pytest.raises(InvalidParameterError, match="< 0"):
        cell_viability(-1, 10)


def test_viability_rejects_both_zero():
    with pytest.raises(InvalidParameterError, match="невизначено"):
        cell_viability(0, 0)


# ---------- doubling_time / growth_rate ----------


def test_doubling_time_3_generations_in_48h():
    """1e5 → 8e5 (3 подвоєння) у 48 год → dt = 16 год."""
    dt = doubling_time(1e5, 8e5, 48)
    assert dt == pytest.approx(16.0)


def test_growth_rate_equals_ln2_over_dt():
    dt = doubling_time(1e5, 8e5, 48)
    mu = growth_rate(1e5, 8e5, 48)
    assert mu == pytest.approx(math.log(2) / dt)


def test_doubling_time_rejects_n_not_growing():
    with pytest.raises(InvalidParameterError, match="не зростає"):
        doubling_time(1e5, 1e5, 24)


def test_doubling_time_rejects_n_decreasing():
    with pytest.raises(InvalidParameterError, match="не зростає"):
        doubling_time(1e6, 1e5, 24)


def test_doubling_time_rejects_zero():
    with pytest.raises(InvalidParameterError):
        doubling_time(0, 100, 24)


def test_growth_rate_rejects_zero_hours():
    with pytest.raises(InvalidParameterError, match="hours"):
        growth_rate(100, 200, 0)


# ---------- culture_area / seeding_density / cells_to_seed ----------


def test_culture_area_known_vessels():
    assert culture_area("T75") == 75.0
    assert culture_area("T25") == 25.0
    assert culture_area("6-well") == 9.6
    assert culture_area("96-well") == 0.32


def test_culture_area_unknown_raises():
    with pytest.raises(InvalidParameterError, match="Невідомий"):
        culture_area("T1000")


def test_seeding_density_basic():
    """1e4 клітин/см² × T75 (75 см²) = 7.5e5 клітин."""
    assert seeding_density(1e4, 75.0) == pytest.approx(7.5e5)


def test_seeding_density_rejects_zero_density():
    with pytest.raises(InvalidParameterError, match="cells_per_cm2"):
        seeding_density(0, 75.0)


def test_cells_to_seed_basic():
    """750k клітин потрібно, stock 5e5/мл → 1.5 мл суспензії."""
    vol = cells_to_seed(7.5e5, 5e5, medium_ml=10.0)
    assert vol == pytest.approx(1.5)


def test_cells_to_seed_rejects_insufficient_cells():
    """Потрібно 1e7, stock 1e6 у 10 мл = 1e7 — рівно на межі."""
    with pytest.raises(InvalidParameterError, match="не вистачить"):
        cells_to_seed(2e7, 1e6, medium_ml=10.0)


def test_cells_to_seed_rejects_zero_stock():
    with pytest.raises(InvalidParameterError, match="stock"):
        cells_to_seed(1e6, 0, medium_ml=10.0)


# ---------- freeze_recipe ----------


def test_freeze_basic_one_vial():
    """1 пробірка × 1e6 клітин: 10% DMSO + 90% FBS = 0.1 + 0.9 мл."""
    r = freeze_recipe(1e6, vials=1, dmso_pct=10.0, fbs_pct=90.0)
    assert r.total_volume_ml == pytest.approx(1.0)
    assert r.dmso_ml == pytest.approx(0.1)
    assert r.fbs_ml == pytest.approx(0.9)
    assert r.medium_ml == pytest.approx(0.0)
    assert r.cells_needed == pytest.approx(1e6)


def test_freeze_two_vials_with_medium():
    """2 пробірки, 10% DMSO + 40% FBS + 50% medium → 0.2 + 0.8 + 1.0 мл."""
    r = freeze_recipe(2e6, vials=2, dmso_pct=10.0, fbs_pct=40.0)
    assert r.total_volume_ml == pytest.approx(2.0)
    assert r.dmso_ml == pytest.approx(0.2)
    assert r.fbs_ml == pytest.approx(0.8)
    assert r.medium_ml == pytest.approx(1.0)
    assert r.cells_needed == pytest.approx(2e6)


def test_freeze_rejects_insufficient_cells():
    with pytest.raises(InvalidParameterError, match="Потрібно"):
        freeze_recipe(1e5, vials=2)  # треба 2e6, є 1e5


def test_freeze_rejects_pct_over_100():
    with pytest.raises(InvalidParameterError, match="> 100"):
        freeze_recipe(2e6, vials=2, dmso_pct=60, fbs_pct=60)


def test_freeze_rejects_zero_vials():
    with pytest.raises(InvalidParameterError, match="vials"):
        freeze_recipe(1e6, vials=0)


def test_freeze_returns_dataclass():
    r = freeze_recipe(1e6, vials=1)
    assert isinstance(r, FreezeRecipe)


# ---------- thaw_dilution ----------


def test_thaw_basic():
    """1e6 клітин → 1e5/мл: треба (1e6/1e5) − 1 = 9 мл."""
    assert thaw_dilution(1e6, 1e5, medium_ml=15.0) == pytest.approx(9.0)


def test_thaw_rejects_insufficient_medium():
    with pytest.raises(InvalidParameterError, match="середовища"):
        thaw_dilution(1e6, 1e5, medium_ml=5.0)  # треба 9, є 5


def test_thaw_rejects_density_too_high():
    """final_density > vial_cells/1мл — неможливо."""
    with pytest.raises(InvalidParameterError, match="неможливе"):
        thaw_dilution(1e6, 2e6, medium_ml=15.0)


def test_thaw_rejects_zero():
    with pytest.raises(InvalidParameterError):
        thaw_dilution(0, 1e5, medium_ml=15.0)


# ---------- MOI ----------


def test_moi_basic():
    """1e8 PFU/мл × 0.1 мл / 1e6 клітин = 10."""
    assert moi_calc(1e8, 0.1, 1e6) == pytest.approx(10.0)


def test_moi_one_per_cell():
    assert moi_calc(1e6, 1.0, 1e6) == pytest.approx(1.0)


def test_moi_rejects_zero():
    with pytest.raises(InvalidParameterError):
        moi_calc(0, 1.0, 1e6)


# ---------- Poisson: fraction_infected / moi_for_target_fraction ----------


def test_fraction_infected_moi_one():
    """MOI=1 → 1 − e^−1 = 0.632."""
    assert fraction_infected(1.0) == pytest.approx(1 - math.exp(-1))


def test_fraction_infected_zero_moi():
    assert fraction_infected(0.0) == pytest.approx(0.0)


def test_fraction_infected_high_moi_near_one():
    assert fraction_infected(10.0) == pytest.approx(1 - math.exp(-10))


def test_fraction_infected_rejects_negative():
    with pytest.raises(InvalidParameterError, match="< 0"):
        fraction_infected(-1.0)


def test_moi_for_target_95_pct():
    """95% зараження → MOI = −ln(0.05) ≈ 2.996."""
    assert moi_for_target_fraction(0.95) == pytest.approx(-math.log(0.05))


def test_moi_for_target_inverse_of_fraction():
    """moi_for_target_fraction(fraction_infected(m)) == m."""
    for m in [0.5, 1.0, 2.0, 5.0]:
        f = fraction_infected(m)
        assert moi_for_target_fraction(f) == pytest.approx(m, rel=1e-6)


def test_moi_for_target_rejects_zero():
    with pytest.raises(InvalidParameterError, match="у \\(0, 1\\)"):
        moi_for_target_fraction(0.0)


def test_moi_for_target_rejects_one():
    with pytest.raises(InvalidParameterError, match="у \\(0, 1\\)"):
        moi_for_target_fraction(1.0)


# ---------- typical_doubling_time ----------


def test_typical_dt_case_insensitive():
    assert typical_doubling_time("heLa") == 23.0
    assert typical_doubling_time("HEPG2") == 48.0
    assert typical_doubling_time("Ecoli") == 0.5


def test_typical_dt_rejects_unknown():
    with pytest.raises(InvalidParameterError, match="Невідома"):
        typical_doubling_time("unknown_line")


def test_culture_areas_dict_nonempty():
    assert len(CULTURE_AREAS_CM2) >= 5
    assert "T75" in CULTURE_AREAS_CM2
