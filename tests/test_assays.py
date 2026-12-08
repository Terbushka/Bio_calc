"""Тести для модуля assays (v0.13): ELISA-конкретні розрахунки.

Стратегія:
- аналітичні відповіді: coat (conc × V × n_wells), ab (V/k), blocker (pct × V/100);
- крайні випадки: низька stock_conc, занадто високе розведення (intermediate),
  невідомий blocker_type;
- узгодженість: total_volume = stock + buffer, final_conc = stock/k.
"""

import pytest

from biochem_calc.assays import (
    AntibodyDilutionResult,
    BlockerRecipe,
    CoatResult,
    antibody_dilution,
    elisa_blocker_recipe,
    elisa_coat_concentration,
)
from biochem_calc.exceptions import InvalidParameterError

# ---------- elisa_coat_concentration ----------


def test_coat_basic_96_wells():
    """2 µg/mL × 96 wells × 100 µL = 19.2 µg total."""
    r = elisa_coat_concentration(2.0, 96, 1.0, 100)
    assert r.per_well_ug == pytest.approx(0.2)
    assert r.total_ug == pytest.approx(19.2)
    # stock: 19.2 µg / (1 mg/mL = 1 µg/µL) = 19.2 µL
    assert r.stock_uL == pytest.approx(19.2)
    # buffer = total_volume (10560) - stock (19.2)
    assert r.buffer_uL == pytest.approx(10560 - 19.2)


def test_coat_returns_dataclass():
    r = elisa_coat_concentration(1.0, 8, 1.0)
    assert isinstance(r, CoatResult)


def test_coat_stock_plus_buffer_equals_total():
    r = elisa_coat_concentration(2.0, 96, 1.0, 100)
    assert r.stock_uL + r.buffer_uL == pytest.approx(r.total_volume_uL)


def test_coat_higher_conc_more_stock():
    r1 = elisa_coat_concentration(1.0, 96, 1.0)
    r5 = elisa_coat_concentration(5.0, 96, 1.0)
    assert r5.stock_uL > r1.stock_uL
    assert r5.total_ug == pytest.approx(5 * r1.total_ug)


def test_coat_rejects_zero_conc():
    with pytest.raises(InvalidParameterError, match="target_ug_ml"):
        elisa_coat_concentration(0, 96, 1.0)


def test_coat_rejects_zero_wells():
    with pytest.raises(InvalidParameterError, match="num_wells"):
        elisa_coat_concentration(1.0, 0, 1.0)


def test_coat_rejects_zero_stock():
    with pytest.raises(InvalidParameterError, match="stock_conc"):
        elisa_coat_concentration(1.0, 96, 0)


def test_coat_rejects_low_stock_conc():
    """Stock занадто розведена — не вистачить об'єму."""
    # 2 µg/mL × 96 × 100 = 19.2 µg; stock 0.0001 mg/mL = 0.1 µg/mL
    # → V_stock = 192000 µL > total 10560
    with pytest.raises(InvalidParameterError, match="занадто низька"):
        elisa_coat_concentration(2.0, 96, 0.0001, 100)


# ---------- antibody_dilution ----------


def test_ab_basic_1to1000():
    """1 mg/mL → 1:1000, 10 mL → stock=10 µL, final=1000 ng/mL."""
    r = antibody_dilution(1.0, 1000, 10000)
    assert r.stock_uL == pytest.approx(10.0)
    assert r.diluent_uL == pytest.approx(9990.0)
    assert r.final_conc_ng_ml == pytest.approx(1000.0)
    assert r.needs_intermediate is False


def test_ab_returns_dataclass():
    r = antibody_dilution(1.0, 1000, 10000)
    assert isinstance(r, AntibodyDilutionResult)


def test_ab_high_dilution_needs_intermediate():
    """1:50000, 5 mL → stock=0.1 µL < 1 → проміжне."""
    r = antibody_dilution(1.0, 50000, 5000)
    assert r.stock_uL == pytest.approx(0.1)
    assert r.needs_intermediate is True
    assert "проміжне" in r.note


def test_ab_stock_plus_diluent():
    r = antibody_dilution(1.0, 1000, 10000)
    assert r.stock_uL + r.diluent_uL == pytest.approx(10000)


def test_ab_higher_dilution_lower_final_conc():
    r1 = antibody_dilution(1.0, 1000, 10000)
    r2 = antibody_dilution(1.0, 10000, 10000)
    assert r2.final_conc_ng_ml < r1.final_conc_ng_ml


def test_ab_rejects_zero_stock():
    with pytest.raises(InvalidParameterError, match="stock_conc"):
        antibody_dilution(0, 1000, 10000)


def test_ab_rejects_zero_dilution():
    with pytest.raises(InvalidParameterError, match="dilution_factor"):
        antibody_dilution(1.0, 0, 10000)


def test_ab_rejects_zero_volume():
    with pytest.raises(InvalidParameterError, match="assay_volume"):
        antibody_dilution(1.0, 1000, 0)


# ---------- elisa_blocker_recipe ----------


def test_blocker_bsa_5pct_20ml():
    """5% BSA × 20 mL = 1.0 г."""
    r = elisa_blocker_recipe("BSA", 5.0, 20.0)
    assert r.blocker_g == pytest.approx(1.0)
    assert r.buffer_mL == pytest.approx(20.0)
    assert "фосфо" in r.note


def test_blocker_skim_milk_3pct():
    r = elisa_blocker_recipe("skim_milk", 3.0, 50.0)
    assert r.blocker_g == pytest.approx(1.5)
    assert "casein" in r.note


def test_blocker_returns_dataclass():
    r = elisa_blocker_recipe("BSA", 5.0, 20.0)
    assert isinstance(r, BlockerRecipe)


def test_blocker_higher_pct_more_mass():
    r1 = elisa_blocker_recipe("BSA", 1.0, 20.0)
    r5 = elisa_blocker_recipe("BSA", 5.0, 20.0)
    assert r5.blocker_g == pytest.approx(5 * r1.blocker_g)


def test_blocker_accepts_milk_alias():
    """'milk' → skim_milk."""
    r = elisa_blocker_recipe("milk", 3.0, 20.0)
    assert r.blocker_g == pytest.approx(0.6)


def test_blocker_rejects_unknown_type():
    with pytest.raises(InvalidParameterError, match="blocker_type"):
        elisa_blocker_recipe("gelatin", 5.0, 20.0)


def test_blocker_rejects_zero_pct():
    with pytest.raises(InvalidParameterError, match="pct"):
        elisa_blocker_recipe("BSA", 0, 20.0)


def test_blocker_rejects_zero_volume():
    with pytest.raises(InvalidParameterError, match="volume_ml"):
        elisa_blocker_recipe("BSA", 5.0, 0)
