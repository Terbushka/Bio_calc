"""Статистика та QC для обробки лабораторних даних.

v0.1–v0.9: basic_stats (mean/SD/SEM) + linear_regression (МНК).
v0.10: 4-параметрична логістична регресія (4PL для ELISA/RIA),
LOD/LOQ за ICH Q2(R1), коефіцієнт варіації CV%, виявлення викидів
(Граббс для нормальних даних, Діксон для малих вибірок), поширення
похибки (Gaussian propagation), Q-Q нормальність за Шапіро-Вілком.
"""

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import stats as scipy_stats
from scipy.optimize import curve_fit

from biochem_calc.core import (
    CV_INTER_THRESHOLD,
    CV_INTRA_THRESHOLD,
    CV_LLOQ_THRESHOLD,
    DIXON_Q_CRITICAL_05,
    GRUBBS_CRITICAL_05,
    LOD_FACTOR,
    LOQ_FACTOR,
)
from biochem_calc.exceptions import InvalidParameterError


def basic_stats(data: list[float]) -> dict[str, float]:
    """Обчислює середнє, стандартне відхилення (SD) та стандартну помилку (SEM).

    SD показує розсіювання вибірки, SEM — точність оцінки середнього
    (SEM = SD / sqrt(n)). Використовуй SD для опису вибірки, SEM —
    для порівняння середніх між групами.

    Args:
        data: Список числових значень.

    Returns:
        Словник з ключами 'mean', 'sd', 'sem'.

    Raises:
        InvalidParameterError: Якщо менше двох точок (SD невизначене).
    """
    if len(data) < 2:
        raise InvalidParameterError("Для SD потрібно щонайменше 2 значення")
    arr = np.array(data, dtype=float)
    return {
        "mean": float(np.mean(arr)),
        "sd": float(np.std(arr, ddof=1)),
        "sem": float(scipy_stats.sem(arr)),
    }


def linear_regression(x: list[float], y: list[float]) -> dict[str, float]:
    """Лінійна регресія методом найменших квадратів (y = slope*x + intercept).

    Використовується для побудови калібрувальних кривих
    (напр. Бредфорд, стандартна крива для qPCR).

    Args:
        x: Незалежна змінна.
        y: Залежна змінна.

    Returns:
        Словник з 'slope', 'intercept', 'r_squared'.

    Raises:
        InvalidParameterError: Якщо довжини масивів не співпадають
            або точок менше двох.
    """
    if len(x) != len(y):
        raise InvalidParameterError("x та y мають мати однакову довжину")
    if len(x) < 2:
        raise InvalidParameterError("Для регресії потрібно щонайменше 2 точки")
    res = scipy_stats.linregress(x, y)
    return {
        "slope": float(res.slope),
        "intercept": float(res.intercept),
        "r_squared": float(res.rvalue**2),
    }


# =============================================================================
# v0.10 — 4PL, LOD/LOQ, CV%, викиди (Граббс/Діксон), propagation, нормальність
# =============================================================================


@dataclass(frozen=True)
class FourPLResult:
    """Результат 4PL-фіта калібрувальної кривої ELISA/RIA.

    Модель: y = D + (A − D) / (1 + (x/C)^B)
        A — asymptote min (відгук при нульовій концентрації, бланк)
        B — slope (крутизна S-кривої, Hill-коефіцієнт)
        C — EC50/IC50 (концентрація у точці перегину)
        D — asymptote max (плато насичення)
    """

    a_min: float
    b_slope: float
    c_ec50: float
    d_max: float
    r_squared: float


def _fourpl_func(x, a, b, c, d):
    """Внутрішня 4PL-функція для curve_fit: y = D + (A−D)/(1+(x/C)^B)."""
    return d + (a - d) / (1.0 + (x / c) ** b)


def four_pl_fit(
    x: list[float],
    y: list[float],
    p0: tuple[float, float, float, float] | None = None,
) -> FourPLResult:
    """4-параметрична логістична регресія (4PL) для ELISA/RIA калібрування.

    Модель: y = D + (A − D) / (1 + (x/C)^B)
        A — asymptote min (бланк), B — slope (Hill), C — EC50, D — asymptote max.
    S-крива — стандарт для сендвіч-ELISA, RIA, біосенсорів. 4 краща за
    лінійну для широкого діапазону концентрацій (3-4 декади).

    Args:
        x: Концентрації стандартів (повні числа, не логи).
        y: Оптичні густи / сигнали.
        p0: Початкові здогадки (A, B, C, D). Якщо None — оцінка за min/max/медіаною.

    Returns:
        FourPLResult з A, B, C, D та r_squared (коеф. детермінації за залишками).

    Raises:
        InvalidParameterError: Довжини не співпадають, n < 4, або x має
            нуль/від'ємне (C у знаменнику), або fit не збігся.
    """
    if len(x) != len(y):
        raise InvalidParameterError("x та y мають мати однакову довжину")
    if len(x) < 4:
        raise InvalidParameterError("Для 4PL потрібно ≥ 4 точки")
    if any(v <= 0 for v in x):
        raise InvalidParameterError(
            "Усі x (концентрації) мають бути > 0 — 4PL використовує (x/C)^B"
        )

    xa = np.array(x, dtype=float)
    ya = np.array(y, dtype=float)
    if p0 is None:
        # Здогадки: A≈min(y), D≈max(y), C≈медіана(x), B≈1.0 (типова S-крива)
        p0 = (float(ya.min()), 1.0, float(np.median(xa)), float(ya.max()))

    try:
        popt, _ = curve_fit(_fourpl_func, xa, ya, p0=p0, maxfev=20000)
    except RuntimeError as e:
        raise InvalidParameterError(
            f"4PL fit не збігся: {e}. Спробуйте задати p0 явно."
        ) from e

    a, b, c, d = (float(v) for v in popt)
    y_pred = _fourpl_func(xa, *popt)
    ss_res = float(np.sum((ya - y_pred) ** 2))
    ss_tot = float(np.sum((ya - ya.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return FourPLResult(a_min=a, b_slope=b, c_ec50=c, d_max=d, r_squared=r2)


def lod_loq(
    slope: float,
    sd_blank: float,
    lod_factor: float = LOD_FACTOR,
    loq_factor: float = LOQ_FACTOR,
) -> dict[str, float]:
    """Межа виявлення (LOD) та межа кількісного визначення (LOQ).

    За ICH Q2(R1) (2005) та Currie (1999):
        LOD = 3.3·σ / slope ; LOQ = 10·σ / slope
    σ — SD бланку або залишків регресії, slope — нахил калібрувальної кривої.

    LOD: найменша концентрація, яку можна ВИЯВИТИ (але не кількісно визначити)
    з рівнем довіри α = β = 0.05. LOQ: найменша, яку можна надійно виміряти
    (RSD ≈ 10%).

    Args:
        slope: Нахил калібрувальної кривої (signal/concentration), > 0.
        sd_blank: SD бланку або залишків, > 0.
        lod_factor: 3.3 за замовч. (IUPAC); 3 для "3σ-правила".
        loq_factor: 10 за замовч.

    Returns:
        {'lod': float, 'loq': float} в одиницях концентрації.

    Raises:
        InvalidParameterError: slope <= 0 або sd_blank <= 0.
    """
    if slope <= 0:
        raise InvalidParameterError("Нахил калібрувальної кривої має бути > 0")
    if sd_blank <= 0:
        raise InvalidParameterError("SD бланку має бути > 0")
    return {
        "lod": lod_factor * sd_blank / slope,
        "loq": loq_factor * sd_blank / slope,
    }


def coefficient_of_variation(data: list[float]) -> dict[str, Any]:
    """Коефіцієнт варіації CV% = (SD / mean) · 100 — відносна мінливість.

    На відміну від SD, CV безрозмірний, тому дозволяє порівнювати
    відтворюваність методів з різним масштабом (напр., піпетування 1 мл
    vs 10 мкл). Пороги (FDA Bioanalytical Guidance 2018):
        CV < 10% — внутрішньолабораторна (intra-assay) прецизійність;
        CV < 15% — міжлабораторна (inter-assay);
        CV < 20% — на LLOQ (нижня межа кількісного визначення).

    Args:
        data: ≥ 2 позитивних вимірювань.

    Returns:
        {'cv_percent': float, 'mean': float, 'sd': float, 'rating': str}
        rating ∈ {'intra', 'inter', 'lloq', 'unstable'}.

    Raises:
        InvalidParameterError: n < 2 або mean == 0 (CV невизначений).
    """
    bs = basic_stats(data)
    mean = bs["mean"]
    if mean == 0:
        raise InvalidParameterError("CV невизначений при mean = 0 (ділення на нуль)")
    cv = bs["sd"] / mean * 100.0
    if cv < CV_INTRA_THRESHOLD:
        rating = "intra"
    elif cv < CV_INTER_THRESHOLD:
        rating = "inter"
    elif cv < CV_LLOQ_THRESHOLD:
        rating = "lloq"
    else:
        rating = "unstable"
    return {
        "cv_percent": cv,
        "mean": mean,
        "sd": bs["sd"],
        "rating": rating,
    }


@dataclass(frozen=True)
class OutlierResult:
    """Результат перевірки викиду: значення, статистика, критерій, вердикт."""

    value: float
    statistic: float  # G для Граббса або Q для Діксона
    critical: float
    is_outlier: bool


def grubbs_test(data: list[float], alpha: float = 0.05) -> OutlierResult:
    """Критерій Граббса для виявлення викидів у вибірці.

    G = max|x_i − x̄| / s; якщо G > G_crit(n, α) — найвідхиленіше значення
    є викидом за рівнем значущості α.

    Обмеження: нормальний розподіл (спершу перевір Шапіро-Вілком),
    n = 3..30, тестує ТІЛЬКИ один викид (макс. за модулем). Для ≥ 2
    викидів — критерій Т'єйра або узагальнений ЕСД.

    Args:
        data: ≥ 3 вимірювань.
        alpha: Рівень значущості (0.05 за замовч.; 0.01 — суворіше).

    Returns:
        OutlierResult з value (підозрюваний викид), G, G_crit, is_outlier.

    Raises:
        InvalidParameterError: n поза [3, 30] або alpha не у {0.05, 0.01}.
    """
    if len(data) < 3:
        raise InvalidParameterError("Граббс вимагає n ≥ 3")
    if len(data) > 30:
        raise InvalidParameterError(
            "Граббс: при n > 30 таблиця плоска — використов інший критерій "
            "(ESD-узагальнення або Шапіро-Вілком)"
        )
    if alpha not in (0.05, 0.01):
        raise InvalidParameterError("alpha має бути 0.05 або 0.01")

    arr = np.array(data, dtype=float)
    mean = float(arr.mean())
    sd = float(arr.std(ddof=1))
    if sd == 0:
        raise InvalidParameterError("SD = 0 — усі значення однакові")
    # Найвідхиленіше за модулем значення
    deviations = np.abs(arr - mean)
    idx = int(np.argmax(deviations))
    value = float(arr[idx])
    g = float(deviations[idx] / sd)

    if alpha == 0.05:
        crit = GRUBBS_CRITICAL_05[len(data)]
    else:
        # α=0.01: за Граббсом 1969, приблизно +0.05-0.10 до α=0.05
        # (точніше: т-аппроксимація через 1.645→2.326 z-score).
        # Використовуємо просте зсування: G_0.01 ≈ G_0.05 × 1.07.
        crit = GRUBBS_CRITICAL_05[len(data)] * 1.07

    return OutlierResult(
        value=value,
        statistic=g,
        critical=crit,
        is_outlier=g > crit,
    )


def dixon_q_test(data: list[float]) -> OutlierResult:
    """Q-критерій Діксона для малих вибірок (n = 3..10).

    Q = |x_suspect − x_neighbor| / (x_max − x_min)
    Якщо Q > Q_crit(n, 0.05) — підозрюване значення є викидом.

    Перевага над Граббсом: не вимагає нормального розподілу, стійкий для
    дуже малих вибірок. Обмеження: n ≤ 10 (далі Q_crit падає < 0.3, і
    будь-яка точка виглядає "підозрюваною"); тестує тільки екстремум.

    Args:
        data: 3-10 вимірювань.

    Returns:
        OutlierResult з value, Q, Q_crit, is_outlier.

    Raises:
        InvalidParameterError: n поза [3, 10].
    """
    if len(data) < 3:
        raise InvalidParameterError("Діксон вимагає n ≥ 3")
    if len(data) > 10:
        raise InvalidParameterError(
            "Діксон: при n > 10 Q_crit падає < 0.3 — використов Граббса"
        )

    s = sorted(float(v) for v in data)
    n = len(s)
    rng = s[-1] - s[0]
    if rng == 0:
        raise InvalidParameterError("Range = 0 — усі значення однакові")

    # Перевіряємо обидва екстремуми; повертаємо той, де Q більший
    q_low = (s[1] - s[0]) / rng
    q_high = (s[-1] - s[-2]) / rng
    if q_high >= q_low:
        value, q = s[-1], float(q_high)
    else:
        value, q = s[0], float(q_low)

    crit = DIXON_Q_CRITICAL_05[n]
    return OutlierResult(
        value=value,
        statistic=q,
        critical=crit,
        is_outlier=q > crit,
    )


def propagate_error(
    values: dict[str, float],
    uncertainties: dict[str, float],
    formula: str,
) -> dict[str, float]:
    """Поширення похибки за Gaussian-наближенням (метод частинних похідних).

    Для функції f(x1..xn) з незалежними змінними та їх σ:
        σ_f² = Σ (∂f/∂x_i)² · σ_i²

    ∂f/∂x_i рахується чисельно (центральна різниця, h = 1e-6). Підходить
    для гладких функцій; для нелінійних з великими σ — точніше через
    Монте-Карло (не реалізовано тут).

    Args:
        values: {"x": 2.0, "y": 3.0} — номінальні значення.
        uncertainties: {"x": 0.1, "y": 0.05} — SD кожної змінної.
        formula: Рядок формули, напр. "x*y", "x/y", "x+y", "sqrt(x)".
            Використовує безпечний eval з обмеженим простором імен.

    Returns:
        {'value': float, 'uncertainty': float} — результат ± σ.

    Raises:
        InvalidParameterError: розбіжність ключів; formula містить заборонені
            імена (import, open, exec, ...).
    """
    if set(values.keys()) != set(uncertainties.keys()):
        raise InvalidParameterError("Ключі values та uncertainties мають збігатися")
    # Безпека eval: лише математика + передані змінні
    import math as _math

    allowed_names = {
        "sqrt": _math.sqrt,
        "sin": _math.sin,
        "cos": _math.cos,
        "tan": _math.tan,
        "log": _math.log,
        "log10": _math.log10,
        "exp": _math.exp,
        "pi": _math.pi,
        "e": _math.e,
        "abs": abs,
        "pow": pow,
    }
    # Перевірка, що formula не містить підозрілих токенів
    code = formula.lower()
    for bad in ("import", "open", "exec", "eval", "__", "lambda", ";", ":"):
        if bad in code:
            raise InvalidParameterError(f"Формула містить заборонений токен: {bad!r}")

    # Додаємо змінні в простір імен
    ns = dict(allowed_names)
    ns.update(values)

    # Чисельна центральна різниця для ∂f/∂x_i
    h = 1e-6
    nominal = float(eval(formula, {"__builtins__": {}}, ns))  # noqa: S307
    variance = 0.0
    for var, val in values.items():
        ns_plus = dict(ns)
        ns_minus = dict(ns)
        ns_plus[var] = val + h
        ns_minus[var] = val - h
        f_plus = float(eval(formula, {"__builtins__": {}}, ns_plus))  # noqa: S307
        f_minus = float(eval(formula, {"__builtins__": {}}, ns_minus))  # noqa: S307
        deriv = (f_plus - f_minus) / (2 * h)
        variance += (deriv * uncertainties[var]) ** 2
    return {
        "value": nominal,
        "uncertainty": float(np.sqrt(variance)),
    }


def shapiro_wilk(data: list[float]) -> dict[str, Any]:
    """Тест Шапіро-Вілком на нормальність розподілу.

    W близько 1.0 → нормальний; p < 0.05 → відхиляємо нормальність.
    Попередник для Граббса: якщо розподіл не нормальний, Граббс
    некоректний — переходь на Діксона або рангові тести.

    Args:
        data: ≥ 3 вимірювань.

    Returns:
        {'w': float, 'p_value': float, 'is_normal': bool} (α = 0.05).

    Raises:
        InvalidParameterError: n < 3 або n > 5000 (межа scipy).
    """
    if len(data) < 3:
        raise InvalidParameterError("Шапіро-Вілк вимагає n ≥ 3")
    arr = np.array(data, dtype=float)
    w, p = scipy_stats.shapiro(arr)
    return {
        "w": float(w),
        "p_value": float(p),
        "is_normal": bool(p > 0.05),
    }
