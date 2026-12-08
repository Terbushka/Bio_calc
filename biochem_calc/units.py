"""Розумна конвертація одиниць на базі бібліотеки pint.

pint будує алгебраїчний граф розмірностей: замість ручного множення на 1000
він зводить мікрограми та мілілітри до базових SI (кілограм, метр кубічний)
і назад, виключаючи помилки масштабу на етапі виконання.
"""

import pint

from biochem_calc.exceptions import InvalidParameterError

# Спільний реєстр одиниць для всього пакета.
ureg = pint.UnitRegistry()


def molarity_to_mass_conc(molarity: float, mw: float) -> pint.Quantity:
    """Конвертує молярність (M) у масову концентрацію (г/л).

    Args:
        molarity: Молярність розчину в моль/л (M).
        mw: Молекулярна вага речовини в г/моль (Da).

    Returns:
        pint.Quantity у г/л.

    Raises:
        InvalidParameterError: Якщо mw <= 0.
    """
    if mw <= 0:
        raise InvalidParameterError("Молекулярна вага має бути більше нуля.")
    mass_conc = molarity * mw
    return mass_conc * ureg.gram / ureg.liter


def mass_conc_to_ng_ul(mass_conc_ug_ml: float) -> pint.Quantity:
    """Конвертує мкг/мл у нг/мкл — лабораторні одиниці для піпетування.

    Args:
        mass_conc_ug_ml: Концентрація у мкг/мл.

    Returns:
        pint.Quantity у нг/мкл.
    """
    quantity = mass_conc_ug_ml * ureg.microgram / ureg.milliliter
    return quantity.to(ureg.nanogram / ureg.microliter)


# Канонічні одиниці для перевірки очікуваної розмірності в parse_quantity.
_EXPECTED_DIMENSIONS = {
    "molarity": ("molar", "молярність (M, mM, uM, nM...)"),
    "volume": ("liter", "об'єм (L, ml, ul...)"),
    "mass_conc": (
        "microgram/milliliter",
        "масова концентрація (ug/ml, mg/ml, ng/ul...)",
    ),
}


def parse_quantity(
    text: str, default_unit: str | None = None, expect: str | None = None
) -> pint.Quantity:
    """Парсить лабораторний запис величини разом з одиницями.

    Приймає "5 uM", "10 µM", "100 ng/ul", "1 ml" (pint розуміє і запис
    без пробілу: "5uM"). Голе число трактується як значення в
    default_unit (якщо вона задана) або як безрозмірне число — так
    зберігається стара поведінка CLI "одиниці ті самі, що на вході".

    Args:
        text: Рядок аргументу, напр. "0.1 M" або "100".
        default_unit: Одиниці для голих чисел, напр. "M", "ul".
        expect: Очікувана розмірність: 'molarity', 'volume' або
            'mass_conc'. None — будь-яка (несумісність відловиться
            при конверсії на місці використання).

    Returns:
        pint.Quantity.

    Raises:
        InvalidParameterError: Якщо рядок не парситься (невідомі
            одиниці) або розмірність не відповідає expect.
    """
    text = str(text).strip()
    try:
        value = float(text)
    except ValueError:
        value = None
    if value is not None:
        # Голе число: застосовуємо усталені одиниці, якщо вони є.
        quantity = (
            ureg.Quantity(value, default_unit) if default_unit else ureg.Quantity(value)
        )
    else:
        try:
            quantity = ureg(text)
        except pint.errors.PintError as e:
            # UndefinedUnitError та інші помилки парсера pint —
            # назовні назавжди тільки InvalidParameterError.
            raise InvalidParameterError(
                f"Не можу розібрати величину {text!r}: {e}. "
                "Приклади: '10 uM', '100 ng/ul', '1 ml', '0.1 M'"
            ) from e
    if expect is not None:
        canonical, label = _EXPECTED_DIMENSIONS[expect]
        try:
            quantity.to(canonical)
        except pint.errors.DimensionalityError as e:
            raise InvalidParameterError(
                f"Очікую {label}, отримано {text!r} ({quantity.dimensionality})"
            ) from e
    return quantity
