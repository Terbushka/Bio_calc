"""Тести для модуля units: конвертації через pint.

Стратегія:
- параметризовані значення з реальних речовин (глюкоза, NaCl, білок);
- round-trip перевірка: конвертація туди-назад не змінює значення;
- санітарна перевірка самого pint (1000 мкг/мл == 1 г/л).
"""

import pytest

from biochem_calc.exceptions import InvalidParameterError
from biochem_calc.units import (
    mass_conc_to_ng_ul,
    molarity_to_mass_conc,
    parse_quantity,
    ureg,
)

# ---------- molarity_to_mass_conc ----------


@pytest.mark.parametrize(
    "molarity, mw, expected_g_l",
    [
        (1.0, 180.16, 180.16),  # 1 M глюкоза -> 180.16 г/л
        (0.5, 58.44, 29.22),  # 0.5 M NaCl -> 29.22 г/л
        (0.001, 1000.0, 1.0),  # 1 mM білка 1 kDa -> 1 г/л
        (0.02, 50.0, 1.0),  # 20 mM речовини 50 Da -> 1 г/л
    ],
)
def test_molarity_to_mass_conc_values(molarity, mw, expected_g_l):
    result = molarity_to_mass_conc(molarity, mw)
    assert result.to(ureg.gram / ureg.liter).magnitude == pytest.approx(expected_g_l)


def test_molarity_to_mass_conc_units():
    """Одиниці результату — г/л, а не 'голі' числа."""
    result = molarity_to_mass_conc(1.0, 180.16)
    assert result.units == ureg.gram / ureg.liter


@pytest.mark.parametrize("mw", [0.0, -5.0])
def test_molarity_to_mass_conc_invalid_mw(mw):
    with pytest.raises(ValueError, match="Молекулярна вага"):
        molarity_to_mass_conc(0.1, mw)


# ---------- mass_conc_to_ng_ul ----------


@pytest.mark.parametrize("value_ug_ml", [1.0, 50.0, 0.001, 123.456])
def test_mass_conc_round_trip(value_ug_ml):
    """мкг/мл -> нг/мкл зберігає числове значення (1:1 у лабораторних одиницях)."""
    result = mass_conc_to_ng_ul(value_ug_ml)
    assert result.to(ureg.nanogram / ureg.microliter).magnitude == pytest.approx(
        value_ug_ml
    )


def test_pint_cross_unit_identity():
    """Санітарна перевірка самого pint: 1000 мкг/мл == 1 г/л."""
    q = 1000.0 * ureg.microgram / ureg.milliliter
    assert q.to(ureg.gram / ureg.liter).magnitude == pytest.approx(1.0)


# ---------- parse_quantity ----------


@pytest.mark.parametrize(
    "text, expected_m",
    [
        ("5 uM", 5e-6),  # лабораторна нотація
        ("10 µM", 1e-5),  # юнікодний мікро
        ("5uM", 5e-6),  # без пробілу
        ("2 mM", 0.002),
        ("0.1 M", 0.1),
    ],
)
def test_parse_quantity_molarity(text, expected_m):
    q = parse_quantity(text)
    assert q.to("molar").magnitude == pytest.approx(expected_m)


def test_parse_quantity_mass_conc():
    """100 ng/ul == 100 ug/ml — лабораторні одиниці 1:1."""
    q = parse_quantity("100 ng/ul")
    assert q.to("microgram/milliliter").magnitude == pytest.approx(100.0)


@pytest.mark.parametrize(
    "text, expected_l",
    [
        ("1 L", 1.0),
        ("500 ml", 0.5),
        ("100 ul", 1e-4),
        ("1ml", 0.001),  # без пробілу
    ],
)
def test_parse_quantity_volume(text, expected_l):
    q = parse_quantity(text)
    assert q.to("liter").magnitude == pytest.approx(expected_l)


def test_parse_quantity_bare_with_default():
    """Голе число + default_unit -> значення в усталених одиницях.

    Так CLI зберігає зворотну сумісність: --volume 100 означає 100 ul,
    --molarity 0.01 означає 0.01 M.
    """
    q = parse_quantity("0.01", default_unit="M")
    assert q.to("molar").magnitude == pytest.approx(0.01)


def test_parse_quantity_bare_without_default_is_dimensionless():
    q = parse_quantity("10")
    assert q.dimensionless
    assert q.magnitude == pytest.approx(10.0)


def test_parse_quantity_unknown_unit():
    """Невідомі одиниці -> InvalidParameterError, а не крах pint назовні."""
    with pytest.raises(InvalidParameterError, match="розібрати величину"):
        parse_quantity("5 zorp")


def test_parse_quantity_wrong_dimension():
    """1 ml там, де чекають молярність -> зрозуміла помилка з прикладом."""
    with pytest.raises(InvalidParameterError, match="Очікую"):
        parse_quantity("1 ml", expect="molarity")


def test_parse_quantity_volume_expect_passes():
    """expect='volume' пропускає правильну розмірність (масштаб — справа конверсії)."""
    q = parse_quantity("250 ml", expect="volume")
    assert q.to("liter").magnitude == pytest.approx(0.25)


def test_parse_quantity_unicode_micro_liter():
    q = parse_quantity("10 µl")
    assert q.to("liter").magnitude == pytest.approx(1e-5)
