"""Тести ієрархії винятків (нове в v0.3).

Фіксує контракт: усі помилки проєкту — нащадки BioChemError, а
BioChemError — нащадок ValueError. Саме тому CLI може ловити один
клас і красиво друкувати повідомлення, а старий код з
`except ValueError` продовжує працювати без змін.
"""

import pytest

from biochem_calc.exceptions import (
    BioChemError,
    InvalidParameterError,
    InvalidRatioError,
    InvalidSequenceError,
)
from biochem_calc.nucleic_acids import calc_tm_wallace
from biochem_calc.solutions import dilution_c1v1, serial_dilution
from biochem_calc.units import molarity_to_mass_conc


def test_all_subclasses_of_biochem_error():
    assert issubclass(InvalidRatioError, BioChemError)
    assert issubclass(InvalidParameterError, BioChemError)
    assert issubclass(InvalidSequenceError, BioChemError)


def test_biochem_error_is_value_error():
    """Контракт сумісності: `except ValueError` у старому коді працює."""
    assert issubclass(BioChemError, ValueError)


def test_modules_raise_typed_exceptions():
    """Функції піднімають типізовані винятки, а не голий ValueError."""
    with pytest.raises(InvalidRatioError):
        serial_dilution(100.0, "banana", steps=5)
    with pytest.raises(InvalidParameterError):
        dilution_c1v1(0.0, 1.0, 100.0)
    with pytest.raises(InvalidSequenceError):
        calc_tm_wallace("ATGX")
    with pytest.raises(InvalidParameterError):
        molarity_to_mass_conc(0.1, mw=-5.0)
