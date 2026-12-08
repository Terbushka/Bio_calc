"""Тести для модуля electrophoresis (v0.13): SDS-PAGE.

Стратегія:
- аналітичні відповіді для gel_percentage (таблиця Laemmli);
- об'ємна консистентність рецепту гелю (сума = V_resolving);
- фіксовані рецепти SB 2×/4×/6× (долі з Sambrook & Bio-Rad);
- sample_volume: V_sample = µg/(mg/mL), SB для фінал 1×.
"""

import pytest

from biochem_calc.electrophoresis import (
    GEL_PERCENT_TABLE,
    GelPercentResult,
    SampleBufferRecipe,
    SdsPageRecipeResult,
    gel_percentage_for_range,
    laemmli_sample_buffer,
    sample_volume_for_load,
    sds_page_recipe,
)
from biochem_calc.exceptions import InvalidParameterError

# ---------- gel_percentage_for_range ----------


def test_gel_percent_in_table_range():
    """30-100 kDa → 12% (обидва кінці в діапазоні 10-200)."""
    r = gel_percentage_for_range(30, 100)
    assert r.percent_t == 12.0
    assert r.is_gradient is False


def test_gel_percent_small_proteins():
    """3-50 kDa — підходять 15% (3-100) і 18% (1-50); алгоритм бере середній."""
    r = gel_percentage_for_range(3, 50)
    assert r.percent_t in (15.0, 18.0)
    assert r.is_gradient is False


def test_gel_percent_large_proteins():
    """50-300 kDa → 7% (50-500) або 10% (20-300); обидва підходять."""
    r = gel_percentage_for_range(50, 300)
    assert r.percent_t in (7.0, 10.0)


def test_gel_percent_wide_range_gradient():
    """5-500 kDa (×100) → рекомендує градієнт 4-20%."""
    r = gel_percentage_for_range(5, 500)
    assert r.is_gradient is True
    assert r.percent_t == 0.0


def test_gel_percent_rejects_min_zero():
    with pytest.raises(InvalidParameterError, match="mw_min_kda"):
        gel_percentage_for_range(0, 100)


def test_gel_percent_rejects_max_le_min():
    with pytest.raises(InvalidParameterError, match="mw_max_kda"):
        gel_percentage_for_range(100, 100)


def test_gel_percent_returns_dataclass():
    r = gel_percentage_for_range(30, 100)
    assert isinstance(r, GelPercentResult)


def test_gel_table_has_expected_entries():
    """Таблиця Laemmli має 5 записів %T."""
    assert 7.0 in GEL_PERCENT_TABLE
    assert 12.0 in GEL_PERCENT_TABLE
    assert 18.0 in GEL_PERCENT_TABLE


# ---------- sds_page_recipe ----------


def test_sds_recipe_basic_12pct():
    """12% resolving: акриламіду = 12/30 × V_res = 0.4 × V_res."""
    rec = sds_page_recipe(
        percent_t=12,
        num_gels=1,
        gel_thickness_mm=1.0,
        gel_length_mm=80,
        gel_width_mm=80,
    )
    # V_resolving = 80×80×1×1×1.1 = 7040 µL
    assert rec.resolving_total_ul == pytest.approx(7040.0)
    # Stacking = 25% від resolving
    assert rec.stacking_total_ul == pytest.approx(1760.0)
    acryl = next(c for c in rec.components if c.name == "acrylamide_30pct_29to1")
    # 12/30 × 7040 = 2816 µL
    assert acryl.resolving_ul == pytest.approx(2816.0)


def test_sds_recipe_resolving_volumes_sum_to_total():
    """Сума resolving об'ємів = resolving_total_ul."""
    rec = sds_page_recipe(percent_t=10, num_gels=2)
    total = sum(c.resolving_ul for c in rec.components)
    assert total == pytest.approx(rec.resolving_total_ul)


def test_sds_recipe_stacking_volumes_sum_to_total():
    rec = sds_page_recipe(percent_t=15, num_gels=1)
    total = sum(c.stacking_ul for c in rec.components)
    assert total == pytest.approx(rec.stacking_total_ul)


def test_sds_recipe_two_gels_doubles_volume():
    r1 = sds_page_recipe(percent_t=12, num_gels=1)
    r2 = sds_page_recipe(percent_t=12, num_gels=2)
    assert r2.resolving_total_ul == pytest.approx(2 * r1.resolving_total_ul)


def test_sds_recipe_rejects_pct_out_of_range():
    with pytest.raises(InvalidParameterError, match="percent_t"):
        sds_page_recipe(percent_t=25)


def test_sds_recipe_rejects_zero_gels():
    with pytest.raises(InvalidParameterError, match="num_gels"):
        sds_page_recipe(percent_t=12, num_gels=0)


def test_sds_recipe_rejects_zero_thickness():
    with pytest.raises(InvalidParameterError, match="розміри"):
        sds_page_recipe(percent_t=12, gel_thickness_mm=0)


def test_sds_recipe_returns_dataclass():
    rec = sds_page_recipe(percent_t=12)
    assert isinstance(rec, SdsPageRecipeResult)
    assert hasattr(rec, "components")


def test_sds_recipe_stacking_always_5pct():
    """Stacking — завжди 5% незалежно від resolving %T."""
    rec = sds_page_recipe(percent_t=15)
    acryl_stk = next(c for c in rec.components if c.name == "acrylamide_30pct_29to1")
    # 5/30 × V_stk
    assert acryl_stk.stacking_ul == pytest.approx(5.0 / 30.0 * rec.stacking_total_ul)


# ---------- laemmli_sample_buffer ----------


def test_sb_2x_components_sum_to_total():
    sb = laemmli_sample_buffer(2, 1000)
    liquid = sum(v for n, v in sb.components.items() if not n.endswith("_mg"))
    assert liquid == pytest.approx(1000.0)


def test_sb_2x_has_correct_fractions():
    """2× SDS = 40% об'єму з 10% stock → фінал 4% SDS у 2×."""
    sb = laemmli_sample_buffer(2, 1000)
    assert sb.components["sds_10pct_ul"] == pytest.approx(400.0)
    assert sb.components["glycerol_ul"] == pytest.approx(200.0)


def test_sb_4x_uses_sds_powder():
    """4× SDS як порошок (бо 8% з 10% stock не влізе)."""
    sb = laemmli_sample_buffer(4, 1000)
    assert "sds_powder_mg" in sb.components
    assert sb.components["sds_powder_mg"] == pytest.approx(40.0)  # 40 мг/мл


def test_sb_6x_has_higher_sds_than_4x():
    sb4 = laemmli_sample_buffer(4, 1000)
    sb6 = laemmli_sample_buffer(6, 1000)
    assert sb6.components["sds_powder_mg"] > sb4.components["sds_powder_mg"]


def test_sb_rejects_invalid_conc():
    with pytest.raises(InvalidParameterError, match="conc_x"):
        laemmli_sample_buffer(3, 1000)


def test_sb_rejects_zero_volume():
    with pytest.raises(InvalidParameterError, match="total_volume"):
        laemmli_sample_buffer(2, 0)


def test_sb_returns_dataclass():
    sb = laemmli_sample_buffer(2, 1000)
    assert isinstance(sb, SampleBufferRecipe)


# ---------- sample_volume_for_load ----------


def test_sample_load_basic():
    """2 µg, 5 mg/mL, 4× SB → V_sample = 2/5 = 0.4 µL."""
    r = sample_volume_for_load(2.0, 5.0, 4, total_load_ul=15)
    assert r.sample_ul == pytest.approx(0.4)
    # SB = 0.4 / (4-1) = 0.1333
    assert r.sb_ul == pytest.approx(0.4 / 3, rel=1e-3)
    # water = 15 - 0.4 - 0.1333
    assert r.water_ul == pytest.approx(15 - 0.4 - 0.4 / 3, rel=1e-3)
    assert r.sb_final_x == 1


def test_sample_load_2x_sb_doubles_volume():
    """2× SB → V_SB = V_sample/(2-1) = V_sample (рівний об'єм)."""
    r = sample_volume_for_load(1.0, 1.0, 2, total_load_ul=10)
    assert r.sample_ul == pytest.approx(1.0)
    assert r.sb_ul == pytest.approx(1.0)


def test_sample_load_rejects_zero_target():
    with pytest.raises(InvalidParameterError, match="target_ug"):
        sample_volume_for_load(0, 5.0, 4)


def test_sample_load_rejects_zero_conc():
    with pytest.raises(InvalidParameterError, match="sample_conc"):
        sample_volume_for_load(2.0, 0, 4)


def test_sample_load_rejects_invalid_sb():
    with pytest.raises(InvalidParameterError, match="sb_conc_x"):
        sample_volume_for_load(2.0, 5.0, 3)


def test_sample_load_rejects_overflow():
    """V_sample + V_SB > total_load → помилка."""
    # 10 µg, 1 mg/mL → V_sample = 10 µL; SB 2× → +10 µL = 20 > 15
    with pytest.raises(InvalidParameterError, match="> total_load"):
        sample_volume_for_load(10.0, 1.0, 2, total_load_ul=15)
