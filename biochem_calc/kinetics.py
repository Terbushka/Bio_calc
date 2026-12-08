"""Кінетика ферментів (v0.14): Michaelis-Menten, лінійні перетворення,
kcat, типи інгібування, fit Ki, Cheng-Prusoff, Hill, Arrhenius та
Eyring TST.

Модуль розділено на 7 логічних груп:

* пряме рівняння Michaelis-Menten — ``michaelis_menten`` (передбачення v
  за відомими Vmax/Km);
* нелінійний fit MM-параметрів за даними v(S) — ``fit_michaelis_menten``;
* лінійні перетворення для візуалізації — ``lineweaver_burk``,
  ``eadie_hofstee``, ``hanes_woolf`` (повертають лінеаризовані точки +
  регресію для побудови діаграм);
* каталітична ефективність — ``kcat``, ``catalytic_efficiency``;
* інгібування (обчислення уявних Vmax/Km за відомого Ki) —
  ``inhibition_apparent``, ``classify_inhibition`` (4 типи:
  конкурентне, неконкурентне, неконкурентне змішане, безконкурентне);
* fit Ki з експерименту (v0.14) — ``competitive_inhibition_ki``,
  ``noncompetitive_inhibition_ki``, ``uncompetitive_inhibition_ki``
  (глобальний нелінійний fit за v(S) при кількох [I]),
  ``cheng_prusoff_ic50_to_ki`` (IC50 → Ki), ``hill_equation_fit``
  (кооперативна кінетика, n та K0.5);
* температурна залежність — ``arrhenius_activation_energy``,
  ``eyring_transition_state``.

Позначення: Vmax — максимальна швидкість (M/s для одиничного сайту,
мкмоль/(мл·хв) тощо — будь-які узгоджені одиниці), Km — константа
Міхаеліса (одиниці концентрації, як [S]), [S] — концентрація субстрату,
v — початкова швидкість реакції, [E] — концентрація ферменту в
активних сайтах, kcat — оборотне число (s⁻¹), Ki — константа
інгібування (дисоціації EI або ESI комплексу), n — коефіцієнт Хілла.
"""

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import curve_fit

from biochem_calc.core import H_PLANCK, K_BOLTZMANN, R_GAS_J
from biochem_calc.exceptions import InvalidParameterError

InhibitionType = Literal["competitive", "uncompetitive", "mixed", "noncompetitive"]


# ---------- пряме рівняння Michaelis-Menten ----------


def michaelis_menten(
    substrate: float | list[float],
    vmax: float,
    km: float,
) -> float | list[float]:
    """Рівняння Michaelis-Menten: v = Vmax·[S] / (Km + [S]).

    Базова модель ферментативної кінетики для одного субстрату. При
    [S] → ∞ v → Vmax (насичення); при [S] = Km v = Vmax/2 (Km —
    концентрація, де швидкість наполовину максимальна).

    Args:
        substrate: Концентрація субстрату [S] (скаляр або список).
        vmax: Максимальна швидкість (> 0).
        km: Константа Міхаеліса (> 0).

    Returns:
        Швидкість v (скаляр, якщо substrate — число; список, якщо список).

    Raises:
        InvalidParameterError: Vmax ≤ 0, Km ≤ 0 або [S] < 0.
    """
    if vmax <= 0:
        raise InvalidParameterError("Vmax має бути > 0")
    if km <= 0:
        raise InvalidParameterError("Km має бути > 0")

    def _v(s: float) -> float:
        if s < 0:
            raise InvalidParameterError("[S] не може бути від'ємним")
        return vmax * s / (km + s)

    if isinstance(substrate, (int, float)):
        return _v(float(substrate))
    return [float(_v(float(s))) for s in substrate]


# ---------- нелінійний fit MM-параметрів ----------


@dataclass(frozen=True)
class MMFitResult:
    """Результат нелінійного fit Michaelis-Menten.

    Vmax та Km відновлені з даних v(S) методом Левенберга-Марквардта
    (scipy.optimize.curve_fit). Стандартні похибки — з коваріаційної
    матриці (за умови, що n > 2). R² рахується за залишками.
    """

    vmax: float
    km: float
    vmax_std: float  # стандартна похибка Vmax (0, якщо не визначено)
    km_std: float  # стандартна похибка Km (0, якщо не визначено)
    r_squared: float


def _mm_func(s, vmax, km):
    """Внутрішня MM-функція для curve_fit."""
    return vmax * s / (km + s)


def fit_michaelis_menten(
    s: list[float],
    v: list[float],
    p0: tuple[float, float] | None = None,
) -> MMFitResult:
    """Нелінійний fit Michaelis-Menten: відновлює Vmax та Km з v(S).

    Використовує scipy.optimize.curve_fit (Levenberg-Marquardt). Кращий
    за Lineweaver-Burk, бо останній перекручує вагу точок (1/v на малих
    швидкостях дає великі похибки). LB-діаграма — для ВІЗУАЛІЗАЦІЇ, fit —
    для оцінки параметрів (Segel 1975, Cornish-Bowden 2012).

    Args:
        s: Концентрації субстрату (≥ 0, ≥ 3 точок, бажано 5-8 з розкидом).
        v: Початкові швидкості (одиниці v відповідають Vmax).
        p0: Початкові здогадки (Vmax, Km). None — max(v), s[argmax(v)].

    Returns:
        MMFitResult з Vmax, Km, їх σ, та R².

    Raises:
        InvalidParameterError: довжини не співпадають, n < 3, s < 0,
            v < 0, або fit не збігся.
    """
    if len(s) != len(v):
        raise InvalidParameterError("s та v мають мати однакову довжину")
    if len(s) < 3:
        raise InvalidParameterError("Для fit MM потрібно ≥ 3 точки")
    if any(si < 0 for si in s):
        raise InvalidParameterError("[S] не може бути від'ємним")
    if any(vi < 0 for vi in v):
        raise InvalidParameterError("v не може бути від'ємною")

    sa = np.array(s, dtype=float)
    va = np.array(v, dtype=float)
    if p0 is None:
        # Здогадки: Vmax ≈ max(v), Km ≈ концентрація в точці ~Vmax/2
        vmax0 = float(va.max())
        # медіана s як здогадка для Km (типова точка перегину)
        km0 = float(np.median(sa))
        p0 = (vmax0, km0)

    try:
        popt, pcov = curve_fit(_mm_func, sa, va, p0=p0, maxfev=20000)
    except RuntimeError as e:
        raise InvalidParameterError(
            f"MM fit не збігся: {e}. Спробуйте задати p0 явно."
        ) from e

    vmax, km = (float(popt[0]), float(popt[1]))
    # Стандартні похибки — діагональ коваріації (якщо визначена)
    try:
        perr = np.sqrt(np.diag(pcov))
        vmax_std, km_std = float(perr[0]), float(perr[1])
    except (ValueError, RuntimeWarning):
        vmax_std, km_std = 0.0, 0.0

    v_pred = _mm_func(sa, *popt)
    ss_res = float(np.sum((va - v_pred) ** 2))
    ss_tot = float(np.sum((va - va.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    return MMFitResult(vmax=vmax, km=km, vmax_std=vmax_std, km_std=km_std, r_squared=r2)


# ---------- лінійні перетворення для візуалізації ----------


@dataclass(frozen=True)
class LinearKineticsResult:
    """Результат лінійного перетворення: лінеаризовані точки + регресія.

    Для Lineweaver-Burk/Eadie-Hofstee/Hanes-Woolf повертає координати
    лінеаризованих точок (для діаграми) + slope/intercept/r².
    """

    x: list[float]
    y: list[float]
    slope: float
    intercept: float
    r_squared: float


def lineweaver_burk(s: list[float], v: list[float]) -> LinearKineticsResult:
    """Lineweaver-Burk (подвійна зворотна): 1/v = (Km/Vmax)·(1/[S]) + 1/Vmax.

    Найпоширеніше лінійне перетворення MM для ВІЗУАЛІЗАЦІЇ. Перетин з Y
    = 1/Vmax, з X = −1/Km, нахил = Km/Vmax. Для fit параметрів —
    непридатний: 1/v роздуває похибки на малих швидкостях (Cornish-Bowden
    2012). Використов ``fit_michaelis_menten`` для оцінки Vmax/Km.

    Args:
        s: Концентрації субстрату (всі > 0).
        v: Швидкості (всі > 0).

    Returns:
        LinearKineticsResult з x=1/[S], y=1/v, slope=Km/Vmax,
        intercept=1/Vmax, r².

    Raises:
        InvalidParameterError: довжини не співпадають, n < 2, s або v з 0.
    """
    if len(s) != len(v):
        raise InvalidParameterError("s та v мають мати однакову довжину")
    if len(s) < 2:
        raise InvalidParameterError("Для регресії потрібно ≥ 2 точки")
    if any(si == 0 for si in s):
        raise InvalidParameterError("Lineweaver-Burk: [S] = 0 дає 1/[S] = ∞")
    if any(vi == 0 for vi in v):
        raise InvalidParameterError("Lineweaver-Burk: v = 0 дає 1/v = ∞")

    x = [1.0 / si for si in s]
    y = [1.0 / vi for vi in v]
    return _linear_fit(x, y)


def eadie_hofstee(s: list[float], v: list[float]) -> LinearKineticsResult:
    """Eadie-Hofstee: v = −Km·(v/[S]) + Vmax.

    Перевага над Lineweaver-Burk: v та v/[S] не в знаменнику, тож
    похибки розподілені рівномірніше. Недолік: v фігурує в обох осях
    (кореляція), що перекручує оцінку σ. Перетин з Y = Vmax, нахил = −Km.

    Args:
        s: Концентрації субстрату (всі > 0).
        v: Швидкості.

    Returns:
        LinearKineticsResult з x=v/[S], y=v, slope=−Km, intercept=Vmax.

    Raises:
        InvalidParameterError: довжини не співпадають, n < 2, s з 0.
    """
    if len(s) != len(v):
        raise InvalidParameterError("s та v мають мати однакову довжину")
    if len(s) < 2:
        raise InvalidParameterError("Для регресії потрібно ≥ 2 точки")
    if any(si == 0 for si in s):
        raise InvalidParameterError("Eadie-Hofstee: [S] = 0 дає v/[S] = ∞")

    x = [vi / si for si, vi in zip(s, v, strict=True)]
    y = [float(vi) for vi in v]
    return _linear_fit(x, y)


def hanes_woolf(s: list[float], v: list[float]) -> LinearKineticsResult:
    """Hanes-Woolf: [S]/v = (1/Vmax)·[S] + Km/Vmax.

    Найменше перекручений з трьох лінійних перетворень (Cornish-Bowden
    рекомендує для оцінки параметрів, якщо нелінійний fit недоступний).
    Похибки рівномірні, бо [S]/v не вибухає на жодному кінці. Перетин з
    Y = Km/Vmax, нахил = 1/Vmax, перетин з X = −Km.

    Args:
        s: Концентрації субстрату (всі > 0).
        v: Швидкості (всі > 0).

    Returns:
        LinearKineticsResult з x=[S], y=[S]/v, slope=1/Vmax,
        intercept=Km/Vmax.

    Raises:
        InvalidParameterError: довжини не співпадають, n < 2, s або v з 0.
    """
    if len(s) != len(v):
        raise InvalidParameterError("s та v мають мати однакову довжину")
    if len(s) < 2:
        raise InvalidParameterError("Для регресії потрібно ≥ 2 точки")
    if any(si == 0 for si in s):
        raise InvalidParameterError("Hanes-Woolf: [S] = 0 тривіальна точка")
    if any(vi == 0 for vi in v):
        raise InvalidParameterError("Hanes-Woolf: v = 0 дає [S]/v = ∞")

    x = [float(si) for si in s]
    y = [si / vi for si, vi in zip(s, v, strict=True)]
    return _linear_fit(x, y)


def _linear_fit(x: list[float], y: list[float]) -> LinearKineticsResult:
    """Внутрішній МНК-помічник для лінійних перетворень."""
    xa = np.array(x, dtype=float)
    ya = np.array(y, dtype=float)
    # МНК: slope = cov(x,y)/var(x), intercept = mean(y) − slope·mean(x)
    mx, my = float(xa.mean()), float(ya.mean())
    sxx = float(np.sum((xa - mx) ** 2))
    if sxx == 0:
        raise InvalidParameterError("Усі x однакові — регресія невизначена")
    sxy = float(np.sum((xa - mx) * (ya - my)))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = float(np.sum((ya - (slope * xa + intercept)) ** 2))
    ss_tot = float(np.sum((ya - my) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return LinearKineticsResult(
        x=x, y=y, slope=slope, intercept=intercept, r_squared=r2
    )


# ---------- kcat та каталітична ефективність ----------


def kcat(vmax: float, enzyme_conc: float) -> float:
    """Оборотне число kcat = Vmax / [E] (s⁻¹).

    Кількість молекул субстрату, що перетворює одна молекула ферменту
    за секунду за насичення. "Молекула ферменту" — в ОДИНИЦЯХ АКТИВНИХ
    САЙТІВ: для олігомера [E] = сумарна концентрація сайтів, а не білка.
    Напр., тетрамер 1 мкМ = 4 мкМ активних сайтів.

    Args:
        vmax: Максимальна швидкість (M/s або узгоджені одиниці).
        enzyme_conc: Концентрація активних сайтів [E] (M).

    Returns:
        kcat у s⁻¹ (якщо Vmax у M/s та [E] у M).

    Raises:
        InvalidParameterError: Vmax ≤ 0 або [E] ≤ 0.
    """
    if vmax <= 0:
        raise InvalidParameterError("Vmax має бути > 0")
    if enzyme_conc <= 0:
        raise InvalidParameterError("[E] (активні сайти) має бути > 0")
    return vmax / enzyme_conc


def catalytic_efficiency(kcat: float, km: float) -> float:
    """Каталітична ефективність kcat/Km (M⁻¹·s⁻¹).

    Міра "ідеальності" ферменту при фізіологічно низьких [S] ≪ Km: там
    v ≈ (kcat/Km)·[E]·[S], тобто kcat/Km — ефективна константа 2-го
    порядку. Верхня межа — дифузійний ліміт ~10⁸-10⁹ M⁻¹·s⁻¹
    (carbonic anhydrase ~10⁷). kcat/Km > 10⁸ = "кінетична досконалість"
    (Eickhorn et al. 1990).

    Args:
        kcat: Оборотне число (s⁻¹).
        km: Константа Міхаеліса (M).

    Returns:
        kcat/Km у M⁻¹·s⁻¹.

    Raises:
        InvalidParameterError: kcat ≤ 0 або Km ≤ 0.
    """
    if kcat <= 0:
        raise InvalidParameterError("kcat має бути > 0")
    if km <= 0:
        raise InvalidParameterError("Km має бути > 0")
    return kcat / km


# ---------- інгібування ----------


@dataclass(frozen=True)
class InhibitionResult:
    """Уявні параметри за наявності інгібітора: Vmax_app, Km_app.

    Залежно від типу інгібування змінюється один або обидва параметри.
    Див. ``inhibition_apparent`` для деталей за типами.
    """

    vmax_app: float
    km_app: float
    inhibition_type: InhibitionType
    factor_vmax: float  # Vmax_app / Vmax (1.0 = не змінився)
    factor_km: float  # Km_app / Km (1.0 = не змінився)


def inhibition_apparent(
    vmax: float,
    km: float,
    inhibitor: float,
    ki: float,
    inhibition_type: InhibitionType,
    alpha: float | None = None,
) -> InhibitionResult:
    """Уявні Vmax/Km за наявності інгібітора (4 типи).

    Конкурентне: I зв'язується з вільним E (не з ES). Km_app = Km·(1+[I]/Ki),
    Vmax_app = Vmax (граничне насичення долає конкуренцію).

    Неконкурентне (чисте): I зв'язується з E та ES однаково (α=1).
    Vmax_app = Vmax/(1+[I]/Ki), Km_app = Km (зв'язування не впливає на
    affinity субстрату).

    Безконкурентне (uncompetitive): I зв'язується ТІЛЬКИ з ES.
    Vmax_app = Vmax/(1+[I]/Ki), Km_app = Km/(1+[I]/Ki) — обидва падають
    пропорційно (рідкісний тип, характерний для product inhibition
    бісубстратних реакцій).

    Змішане (mixed, α≠1): I зв'язується з E та ES з різною спорідненістю
    (α = Ki'/Ki — у скільки разів слабше до ES). Загальний випадок, з
    якого при α=1 випливає неконкурентне. Vmax_app = Vmax/(1+[I]/(α·Ki))
    наближено; точніше: Vmax_app = Vmax·α·Ki/(α·Ki + [I]),
    Km_app = Km·(α·Ki + [I]·α)/(α·Ki + [I]) — нижче використано
    загальну формулу Segel (1975).

    Args:
        vmax: Vmax без інгібітора (> 0).
        km: Km без інгібітора (> 0).
        inhibitor: Концентрація інгібітора [I] (≥ 0).
        ki: Константа інгібування Ki (> 0).
        inhibition_type: Один з 4 типів.
        alpha: Для mixed — α = Ki'/Ki (> 0, ≠ 1). Ігнорується для інших типів.

    Returns:
        InhibitionResult з Vmax_app, Km_app, типом та коеф. змін.

    Raises:
        InvalidParameterError: некоректні значення або α ≤ 0 для mixed.
    """
    if vmax <= 0 or km <= 0 or ki <= 0:
        raise InvalidParameterError("Vmax, Km, Ki мають бути > 0")
    if inhibitor < 0:
        raise InvalidParameterError("[I] не може бути від'ємним")

    i_ratio = inhibitor / ki  # [I]/Ki

    if inhibition_type == "competitive":
        # Km_app = Km·(1 + [I]/Ki); Vmax_app = Vmax
        km_app = km * (1.0 + i_ratio)
        vmax_app = vmax
    elif inhibition_type == "noncompetitive":
        # α = 1: Vmax_app = Vmax/(1 + [I]/Ki); Km_app = Km
        vmax_app = vmax / (1.0 + i_ratio)
        km_app = km
    elif inhibition_type == "uncompetitive":
        # Vmax_app = Vmax/(1 + [I]/Ki); Km_app = Km/(1 + [I]/Ki)
        denom = 1.0 + i_ratio
        vmax_app = vmax / denom
        km_app = km / denom
    elif inhibition_type == "mixed":
        if alpha is None:
            raise InvalidParameterError(
                "mixed інгібування вимагає параметра alpha (Ki'/Ki)"
            )
        if alpha <= 0:
            raise InvalidParameterError("alpha має бути > 0")
        # Загальна формула (Segel 1975, §3.II):
        # Vmax_app = Vmax / (1 + [I]/Ki)  ... наближено для α → ∞
        # Точна (рівняння 3.II.20): Vmax_app = Vmax·α·Ki'/(α·Ki' + [I])
        # де Ki' = α·Ki. Спрощено для UI: обидва фактори як нижче.
        ki_prime = alpha * ki
        vmax_app = vmax * ki_prime / (ki_prime + inhibitor)
        # Km_app: при mixed Vmax падає сильніше, ніж Km, якщо α>1
        # Km_app = Km·(Ki·(α·Ki + [I])) / (α·Ki·(Ki + [I]))
        km_app = km * (ki * (ki_prime + inhibitor)) / (ki_prime * (ki + inhibitor))
    else:  # pragma: no cover  (захист від тайпінгу)
        raise InvalidParameterError(f"Невідомий тип інгібування: {inhibition_type}")

    return InhibitionResult(
        vmax_app=vmax_app,
        km_app=km_app,
        inhibition_type=inhibition_type,
        factor_vmax=vmax_app / vmax,
        factor_km=km_app / km,
    )


@dataclass(frozen=True)
class InhibitionDiagnosis:
    """Діагноз типу інгібування за двома наборами параметрів.

    За Vmax та Km без інгібітора vs Vmax_app, Km_app з інгібітором —
    визначити тип. Використовує прості правила (зміни Vmax/Km у
    співвідношенні 1+[I]/Ki), для надійної діагностики потрібні дані
    при кількох [I] (див. Segel 1975, гл. 3).
    """

    type: InhibitionType
    vmax_ratio: float  # Vmax_app / Vmax
    km_ratio: float  # Km_app / Km
    rationale: str


def classify_inhibition(
    vmax: float,
    km: float,
    vmax_app: float,
    km_app: float,
    tolerance: float = 0.10,
) -> InhibitionDiagnosis:
    """Класифікує тип інгібування за зміною Vmax та Km.

    Порівнює параметри без інгібітора та з ним, повертає найімовірніший
    тип за співвідношенням змін:

    | Тип             | Vmax     | Km       |
    |-----------------|----------|----------|
    | competitive     | не змін. | зріс     |
    | uncompetitive   | впав     | впав     |
    | noncompetitive  | впав     | не змін. |
    | mixed           | впав     | змінився |

    Args:
        vmax, km: Параметри без інгібітора.
        vmax_app, km_app: Уявні параметри з інгібітором.
        tolerance: Відносний поріг "не змінився" (default 0.10 = 10%).

    Returns:
        InhibitionDiagnosis з типом, відношеннями, та обґрунтуванням.

    Raises:
        InvalidParameterError: Vmax, Km ≤ 0 або tolerance поза (0, 1).
    """
    if vmax <= 0 or km <= 0:
        raise InvalidParameterError("Vmax та Km мають бути > 0")
    if not (0 < tolerance < 1):
        raise InvalidParameterError("tolerance має бути у (0, 1)")

    vr = vmax_app / vmax  # Vmax_app/Vmax
    kr = km_app / km  # Km_app/Km
    vmax_changed = abs(vr - 1.0) > tolerance
    km_changed = abs(kr - 1.0) > tolerance
    km_up = kr > 1.0 + tolerance
    vmax_down = vr < 1.0 - tolerance
    km_down = kr < 1.0 - tolerance

    itype: InhibitionType
    if not vmax_changed and km_up:
        itype = "competitive"
        rat = f"Vmax_app/Vmax={vr:.2f} (~1), Km_app/Km={kr:.2f} (>1) — конкурентне"
    elif vmax_down and km_down:
        itype = "uncompetitive"
        rat = f"Vmax_app/Vmax={vr:.2f} (<1), Km_app/Km={kr:.2f} (<1) — безконкурентне"
    elif vmax_down and not km_changed:
        itype = "noncompetitive"
        rat = f"Vmax_app/Vmax={vr:.2f} (<1), Km_app/Km={kr:.2f} (~1) — неконкурентне"
    elif vmax_changed and km_changed:
        itype = "mixed"
        rat = (
            f"Vmax_app/Vmax={vr:.2f} (<1), Km_app/Km={kr:.2f} (≠1) — змішане "
            f"(α≠1; потрібно кілька [I] для точного α)"
        )
    else:
        # Випадок "обидва не змінились" — інгібітор не працює або [I] ≪ Ki
        itype = "noncompetitive"
        rat = (
            f"Vmax_app/Vmax={vr:.2f}, Km_app/Km={kr:.2f} — обидва ≈1: "
            f"інгібітор неактивний при цьому [I] (або [I] ≪ Ki)"
        )

    return InhibitionDiagnosis(type=itype, vmax_ratio=vr, km_ratio=kr, rationale=rat)


# ---------- fit Ki за даними при кількох [I] (v0.14) ----------
#
# На відміну від ``inhibition_apparent`` (обчислення уявних Vmax/Km за
# відомого Ki), тут Ki невідомий — його відновлюють із експерименту:
# серія v(S) при кількох фіксованих [I]. Підхід — глобальний нелінійний
# fit MM-моделі з інгібітором до всіх кривих одночасно (Cornish-Bowden
# 2012, гл. 4). Загальні Vmax, Km, Ki фітоміться разом, що дає
# незміщену оцінку Ki (на відміну від попарного LB-аналізу).


@dataclass(frozen=True)
class KiFitResult:
    """Результат глобального fit Ki за даними v(S) при кількох [I].

    Vmax та Km — спільні для всіх кривих (без інгібітора та з ним),
    Ki — константа інгібування. Стандартні похибки — з коваріації.
    R² рахується за всіма точками спільно.
    """

    vmax: float
    km: float
    ki: float
    vmax_std: float
    km_std: float
    ki_std: float
    r_squared: float
    inhibition_type: InhibitionType
    alpha: float | None  # для mixed — відновлений α


def _mm_inhib_model(
    s: np.ndarray,
    inhibitor: np.ndarray,
    vmax: float,
    km: float,
    ki: float,
    itype: InhibitionType,
    alpha: float | None,
) -> np.ndarray:
    """Внутрішня MM-модель з інгібітором для глобального fit.

    Конкурентне:  v = Vmax·S / (Km·(1+I/Ki) + S)
    Неконкурентне: v = Vmax·S / ((Km + S)·(1+I/Ki))
    Безконкурентне: v = Vmax·S / (Km + S·(1+I/Ki))  — обидва множники
    Змішане:      v = Vmax·S / (Km·(1+I/Ki) + S·(1+I/(α·Ki)))
    """
    if itype == "competitive":
        return vmax * s / (km * (1.0 + inhibitor / ki) + s)
    if itype == "noncompetitive":
        return vmax * s / ((km + s) * (1.0 + inhibitor / ki))
    if itype == "uncompetitive":
        denom = km + s * (1.0 + inhibitor / ki)
        return vmax * s / denom
    # mixed: α = Ki'/Ki
    a = alpha if alpha is not None else 1.0
    return vmax * s / (km * (1.0 + inhibitor / ki) + s * (1.0 + inhibitor / (a * ki)))


def _ki_fit_global(
    s: list[float],
    v: list[float],
    inhibitor: list[float],
    itype: InhibitionType,
    alpha_fixed: float | None,
) -> KiFitResult:
    """Спільний нелінійний fit Vmax/Km/Ki (внутрішній помічник).

    Args:
        s, v, inhibitor: паралельні масиви (S, v, [I]) — усі точки всіх
            кривих разом.
        itype: тип інгібування (визначає форму моделі).
        alpha_fixed: фіксований α для mixed; None означає fit α як 4-й
            параметр (тільки для mixed).

    Returns:
        KiFitResult.

    Raises:
        InvalidParameterError: перевірки входу або не збіжилось.
    """
    if len(s) != len(v) or len(s) != len(inhibitor):
        raise InvalidParameterError("s, v, inhibitor мають мати однакову довжину")
    if len(s) < 4:
        raise InvalidParameterError(
            "Для fit Ki потрібно ≥ 4 точок (бажано ≥ 2 [I] × ≥ 2 [S])"
        )
    if any(si < 0 for si in s):
        raise InvalidParameterError("[S] не може бути від'ємним")
    if any(vi < 0 for vi in v):
        raise InvalidParameterError("v не може бути від'ємною")
    if any(ii < 0 for ii in inhibitor):
        raise InvalidParameterError("[I] не може бути від'ємним")
    if itype not in ("competitive", "noncompetitive", "uncompetitive", "mixed"):
        raise InvalidParameterError(f"Невідомий тип інгібування: {itype}")

    sa = np.array(s, dtype=float)
    va = np.array(v, dtype=float)
    ia = np.array(inhibitor, dtype=float)

    # Початкові здогадки
    vmax0 = float(va.max())
    km0 = float(np.median(sa[sa > 0])) if np.any(sa > 0) else 1.0
    ki0 = float(np.median(ia[ia > 0])) if np.any(ia > 0) else 1.0

    fit_alpha = itype == "mixed" and alpha_fixed is None
    alpha_fit: float | None = alpha_fixed

    if fit_alpha:
        p0: tuple[float, ...] = (vmax0, km0, ki0, 1.0)

        def _wrap_mixed(_s_arr, _vmax, _km, _ki, _alpha):
            return _mm_inhib_model(_s_arr, ia, _vmax, _km, _ki, "mixed", _alpha)

        try:
            popt, pcov = curve_fit(_wrap_mixed, sa, va, p0=p0, maxfev=40000)
        except RuntimeError as e:
            raise InvalidParameterError(
                f"Ki fit не збігся: {e}. Спробуйте задати p0 або фіксований α."
            ) from e

        vmax, km, ki = (float(popt[0]), float(popt[1]), float(popt[2]))
        a_fit = float(popt[3])
        if a_fit <= 0:
            raise InvalidParameterError(
                f"Fit α = {a_fit} ≤ 0 — некоректний. Спробуйте фіксувати α."
            )
        alpha_fit = a_fit
    else:
        p0 = (vmax0, km0, ki0)

        def _model(_s_arr, _vmax, _km, _ki):
            return _mm_inhib_model(_s_arr, ia, _vmax, _km, _ki, itype, alpha_fixed)

        try:
            popt, pcov = curve_fit(_model, sa, va, p0=p0, maxfev=40000)
        except RuntimeError as e:
            raise InvalidParameterError(
                f"Ki fit не збігся: {e}. Спробуйте задати p0 або фіксований α."
            ) from e

        vmax, km, ki = (float(popt[0]), float(popt[1]), float(popt[2]))

    try:
        perr = np.sqrt(np.diag(pcov))
        vmax_std, km_std, ki_std = float(perr[0]), float(perr[1]), float(perr[2])
    except (ValueError, RuntimeWarning):
        vmax_std = km_std = ki_std = 0.0

    v_pred = _mm_inhib_model(sa, ia, vmax, km, ki, itype, alpha_fit)
    ss_res = float(np.sum((va - v_pred) ** 2))
    ss_tot = float(np.sum((va - va.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    return KiFitResult(
        vmax=vmax,
        km=km,
        ki=ki,
        vmax_std=vmax_std,
        km_std=km_std,
        ki_std=ki_std,
        r_squared=r2,
        inhibition_type=itype,
        alpha=alpha_fit,
    )


def competitive_inhibition_ki(
    s: list[float],
    v: list[float],
    inhibitor: list[float],
) -> KiFitResult:
    """Fit Ki для конкурентного інгібітора за даними v(S, [I]).

    Конкурентне інгібування: інгібітор зв'язується лише з вільним
    ферментом E, конкуруючи з субстратом. Km_app зростає, Vmax не
    змінюється. Модель: v = Vmax·[S] / (Km·(1+[I]/Ki) + [S]).

    Експеримент: ≥ 4 точок (S, v) при ≥ 2 різних [I], бажано з кривою
    без інгібітора ([I]=0). Глобальний нелінійний fit відновлює спільні
    Vmax, Km, Ki одночасно (Cornish-Bowden 2012, §4.4).

    Args:
        s: Концентрації субстрату [S] (усі точки всіх кривих разом).
        v: Початкові швидкості v (паралельно s).
        inhibitor: Концентрації інгібітора [I] (паралельно s; 0 = без I).

    Returns:
        KiFitResult з Vmax, Km, Ki, їх σ, R², тип = "competitive".

    Raises:
        InvalidParameterError: довжини не співпадають, n < 4, негативні
            значення, або fit не збігся.
    """
    return _ki_fit_global(s, v, inhibitor, "competitive", alpha_fixed=None)


def noncompetitive_inhibition_ki(
    s: list[float],
    v: list[float],
    inhibitor: list[float],
) -> KiFitResult:
    """Fit Ki для чистого неконкурентного інгібітора (α=1) за v(S, [I]).

    Неконкурентне (чисте, α=1): інгібітор зв'язується однаково з E та
    ES. Vmax падає, Km не змінюється. Модель:
    v = Vmax·[S] / ((Km + [S])·(1+[I]/Ki)).

    Args:
        s: Концентрації субстрату [S].
        v: Початкові швидкості v.
        inhibitor: Концентрації інгібітора [I] (0 = без I).

    Returns:
        KiFitResult з Vmax, Km, Ki, їх σ, R², тип = "noncompetitive".

    Raises:
        InvalidParameterError: перевірки входу або fit не збігся.
    """
    return _ki_fit_global(s, v, inhibitor, "noncompetitive", alpha_fixed=None)


def uncompetitive_inhibition_ki(
    s: list[float],
    v: list[float],
    inhibitor: list[float],
) -> KiFitResult:
    """Fit Ki для безконкурентного інгібітора за v(S, [I]).

    Безконкурентне (uncompetitive): інгібітор зв'язується лише з ES.
    Обидва Vmax та Km падають пропорційно. Модель:
    v = Vmax·[S] / (Km + [S]·(1+[I]/Ki)).

    Рідкісний тип, характерний для product-inhibition бісубстратних
    реакцій та інгібіторів, що специфічно стабілізують ES-комплекс
    (напр., літій у фосфоглюкомутазі).

    Args:
        s: Концентрації субстрату [S].
        v: Початкові швидкості v.
        inhibitor: Концентрації інгібітора [I] (0 = без I).

    Returns:
        KiFitResult з Vmax, Km, Ki, їх σ, R², тип = "uncompetitive".

    Raises:
        InvalidParameterError: перевірки входу або fit не збігся.
    """
    return _ki_fit_global(s, v, inhibitor, "uncompetitive", alpha_fixed=None)


# ---------- Cheng-Prusoff: IC50 → Ki (v0.14) ----------


@dataclass(frozen=True)
class ChengPrusoffResult:
    """Ki, перетворений з IC50 за Cheng-Prusoff, з позначкою типу."""

    ki: float
    ic50: float
    substrate: float
    km: float
    inhibition_type: InhibitionType
    formula: str


def cheng_prusoff_ic50_to_ki(
    ic50: float,
    substrate: float,
    km: float,
    inhibition_type: InhibitionType = "competitive",
    ki_prime: float | None = None,
) -> ChengPrusoffResult:
    """Перетворення IC50 → Ki за рівнянням Cheng-Prusoff.

    IC50 — концентрація інгібітора, що дає 50% інгібування при фіксованому
    [S]. Ki — термодинамічна константа дисоціації. Зв'язок залежить від
    типу інгібування (Yung-Chi & Prusoff 1973, Biochem. Pharmacol. 22:
    3099-3108):

    | Тип             | Ki =                                 |
    |-----------------|--------------------------------------|
    | competitive     | IC50 / (1 + [S]/Km)                  |
    | uncompetitive   | IC50 / (1 + Km/[S])                  |
    | noncompetitive  | IC50 (α=1, не залежить від [S])      |
    | mixed           | складна (див. нижче)                 |

    Для **mixed** з відомим α = Ki'/Ki:
        Ki = IC50 / (1 + [S]/(α·Km))  за Cheng-Prusoff узагальненням
    (Cortes 2001). Якщо α невідоме — повертає Ki для α=∞ (наближення
    конкурентного, але з позначкою у формулі).

    ВАЖЛИВО: IC50 залежить від [S] для конкурентного та безконкурентного;
    Ki — ні. Тому IC50 без вказання [S] та Km — НЕ інформативний для
    порівняння інгібіторів (Cer et al. 2009).

    Args:
        ic50: Концентрація інгібітора для 50% інгібування (> 0).
        substrate: Концентрація субстрату [S] у тесті (> 0).
        km: Константа Міхаеліса Km (> 0).
        inhibition_type: Тип інгібування.
        ki_prime: Для mixed — α·Ki = Ki'. Якщо None, α вважається ∞
            (конкурентне-подібне наближення).

    Returns:
        ChengPrusoffResult з Ki, вхідними даними, типом та формулою.

    Raises:
        InvalidParameterError: IC50 ≤ 0, [S] ≤ 0, Km ≤ 0, або
            competitive/uncompetitive з [S]=0 (безсенсовий тест).
    """
    if ic50 <= 0:
        raise InvalidParameterError("IC50 має бути > 0")
    if substrate <= 0:
        raise InvalidParameterError(
            "[S] має бути > 0 (IC50 без субстрату — безглуздий)"
        )
    if km <= 0:
        raise InvalidParameterError("Km має бути > 0")

    if inhibition_type == "competitive":
        ki = ic50 / (1.0 + substrate / km)
        formula = f"Ki = IC50 / (1 + [S]/Km) = {ic50:g} / (1 + {substrate:g}/{km:g})"
    elif inhibition_type == "uncompetitive":
        ki = ic50 / (1.0 + km / substrate)
        formula = f"Ki = IC50 / (1 + Km/[S]) = {ic50:g} / (1 + {km:g}/{substrate:g})"
    elif inhibition_type == "noncompetitive":
        ki = ic50
        formula = f"Ki = IC50 (α=1, не залежить від [S]) = {ic50:g}"
    elif inhibition_type == "mixed":
        if ki_prime is not None and ki_prime > 0:
            # Ki' = α·Ki; для mixed Ki = IC50 / (1 + [S]/(α·Km))
            # але α·Km = Ki'·Km/Ki → потрібен α. Спрощення Cortes:
            # Ki = IC50 / (1 + [S]/Ki'), де Ki' = α·Ki
            ki = ic50 / (1.0 + substrate / ki_prime)
            formula = (
                f"Ki = IC50 / (1 + [S]/Ki') = {ic50:g} "
                f"/ (1 + {substrate:g}/{ki_prime:g}) (mixed, Ki'={ki_prime:g})"
            )
        else:
            # α → ∞: наближення конкурентного
            ki = ic50 / (1.0 + substrate / km)
            formula = (
                f"Ki = IC50 / (1 + [S]/Km) ≈ {ic50:g} / (1 + {substrate:g}/{km:g}) "
                f"(mixed, α=∞ наближення — задайте ki_prime для точного)"
            )
    else:  # pragma: no cover
        raise InvalidParameterError(f"Невідомий тип: {inhibition_type}")

    return ChengPrusoffResult(
        ki=ki,
        ic50=ic50,
        substrate=substrate,
        km=km,
        inhibition_type=inhibition_type,
        formula=formula,
    )


# ---------- Hill: кооперативна кінетика (v0.14) ----------


@dataclass(frozen=True)
class HillFitResult:
    """Результат нелінійного fit рівняння Хілла.

    n (коефіцієнт Хілла) вказує на кооперативність:
    n = 1 — некооперативний (звичайна MM);
    n > 1 — позитивна кооперативність (напр., гемоглобін O₂ n≈2.8);
    n < 1 — негативна кооперативність (напр., інсуліновий рецептор).
    K0.5 — концентрація, де v = Vmax/2 (при n=1 дорівнює Km).
    """

    vmax: float
    k05: float
    n: float
    vmax_std: float
    k05_std: float
    n_std: float
    r_squared: float


def _hill_func(s: np.ndarray, vmax: float, k05: float, n: float) -> np.ndarray:
    """Внутрішня функція Хілла для curve_fit."""
    return vmax * s**n / (k05**n + s**n)


def hill_equation_fit(
    s: list[float],
    v: list[float],
    p0: tuple[float, float, float] | None = None,
) -> HillFitResult:
    """Нелінійний fit рівняння Хілла: v = Vmax·[S]ⁿ / (K0.5ⁿ + [S]ⁿ).

    Відновлює Vmax, K0.5 (концентрація напівнасичення) та n (коефіцієнт
    Хілла) з даних v(S). Для некооперативних ферментів n ≈ 1, K0.5 ≈ Km.
    Для кооперативних — n≠1: позитивна (n>1) або негативна (n<1)
    кооперативність (Weiss 1997, J. Theor. Biol. 188:57-70).

    Перевага над MM-fit: коректно описує сигмоїдні криві насичення
    (алостеричні ферменти, олігомери з кооперативним зв'язуванням).

    Args:
        s: Концентрації субстрату [S] (≥ 0, ≥ 3 точок, усі > 0 для fit).
        v: Початкові швидкості (≥ 0).
        p0: Початкові здогадки (Vmax, K0.5, n). None = (max(v),
            median(s), 1.0).

    Returns:
        HillFitResult з Vmax, K0.5, n, їх σ, R².

    Raises:
        InvalidParameterError: довжини не співпадають, n < 3, s ≤ 0,
            v < 0, або fit не збігся.
    """
    if len(s) != len(v):
        raise InvalidParameterError("s та v мають мати однакову довжину")
    if len(s) < 3:
        raise InvalidParameterError("Для fit Hill потрібно ≥ 3 точки")
    if any(si <= 0 for si in s):
        raise InvalidParameterError("[S] має бути > 0 (для Hill fit)")
    if any(vi < 0 for vi in v):
        raise InvalidParameterError("v не може бути від'ємною")

    sa = np.array(s, dtype=float)
    va = np.array(v, dtype=float)
    if p0 is None:
        vmax0 = float(va.max())
        k05_0 = float(np.median(sa))
        n0 = 1.0
        p0 = (vmax0, k05_0, n0)

    # Обмеження: Vmax > 0, K0.5 > 0, n > 0
    bounds = ([0.0, 0.0, 0.0], [np.inf, np.inf, np.inf])
    try:
        popt, pcov = curve_fit(_hill_func, sa, va, p0=p0, maxfev=40000, bounds=bounds)
    except RuntimeError as e:
        raise InvalidParameterError(
            f"Hill fit не збігся: {e}. Спробуйте задати p0 явно."
        ) from e

    vmax, k05, n = (float(popt[0]), float(popt[1]), float(popt[2]))
    try:
        perr = np.sqrt(np.diag(pcov))
        vmax_std, k05_std, n_std = float(perr[0]), float(perr[1]), float(perr[2])
    except (ValueError, RuntimeWarning):
        vmax_std = k05_std = n_std = 0.0

    v_pred = _hill_func(sa, *popt)
    ss_res = float(np.sum((va - v_pred) ** 2))
    ss_tot = float(np.sum((va - va.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    return HillFitResult(
        vmax=vmax,
        k05=k05,
        n=n,
        vmax_std=vmax_std,
        k05_std=k05_std,
        n_std=n_std,
        r_squared=r2,
    )


# ---------- температурна залежність: Arrhenius та Eyring ----------


def arrhenius_activation_energy(
    temps_k: list[float],
    rates: list[float],
) -> dict[str, float]:
    """Енергія активації Ea за Arrhenius: ln(k) = ln(A) − Ea/(R·T).

    Лінійна регресія ln(k) vs 1/T дає нахил = −Ea/R, отже Ea = −slope·R.
    T у кельвінах, k — константа швидкості (kcat або k_спост).

    Args:
        temps_k: Температури у Кельвінах (≥ 3 точок).
        rates: Константи швидкості (kcat або інша, > 0).

    Returns:
        {'ea_j': float, 'ea_kj': float, 'ln_a': float, 'r_squared': float}.

    Raises:
        InvalidParameterError: довжини не співпадають, n < 3, T ≤ 0, k ≤ 0.
    """
    if len(temps_k) != len(rates):
        raise InvalidParameterError("T та k мають мати однакову довжину")
    if len(temps_k) < 3:
        raise InvalidParameterError("Для Arrhenius потрібно ≥ 3 точки")
    if any(t <= 0 for t in temps_k):
        raise InvalidParameterError("T має бути > 0 K")
    if any(k <= 0 for k in rates):
        raise InvalidParameterError("k має бути > 0 (ln(0) = −∞)")

    x = [1.0 / t for t in temps_k]
    y = [np.log(k) for k in rates]
    res = _linear_fit(x, y)
    ea_j = -res.slope * R_GAS_J
    return {
        "ea_j": ea_j,
        "ea_kj": ea_j / 1000.0,
        "ln_a": res.intercept,
        "r_squared": res.r_squared,
    }


def eyring_transition_state(
    temps_k: list[float],
    rates: list[float],
) -> dict[str, float]:
    """Eyring TST: ΔH‡ та ΔS‡ за k/T = (k_B·T/h)·exp(−ΔG‡/RT).

    Лінеаризація: ln(k/T) = ln(k_B/h) + ΔS‡/R − ΔH‡/(R·T).
    Нахил = −ΔH‡/R, перетин = ln(k_B/h) + ΔS‡/R. Точніше за Arrhenius
    для ферментів, бо явно враховує T-залежність ентропії активації.

    Args:
        temps_k: Температури у Кельвінах (≥ 3 точок).
        rates: Константи швидкості k (kcat або інша, > 0).

    Returns:
        {'dh_j': ΔH‡ (J/mol), 'dh_kj': (kJ/mol), 'ds_j': ΔS‡ (J/(mol·K)),
        'dg_j_298': ΔG‡ при 298 K (J/mol), 'r_squared': float}.

    Raises:
        InvalidParameterError: довжини не співпадають, n < 3, T ≤ 0, k ≤ 0.
    """
    if len(temps_k) != len(rates):
        raise InvalidParameterError("T та k мають мати однакову довжину")
    if len(temps_k) < 3:
        raise InvalidParameterError("Для Eyring потрібно ≥ 3 точки")
    if any(t <= 0 for t in temps_k):
        raise InvalidParameterError("T має бути > 0 K")
    if any(k <= 0 for k in rates):
        raise InvalidParameterError("k має бути > 0")

    x = [1.0 / t for t in temps_k]
    y = [np.log(k / t) for k, t in zip(rates, temps_k, strict=True)]
    res = _linear_fit(x, y)
    dh_j = -res.slope * R_GAS_J  # ΔH‡ (J/mol)
    # intercept = ln(k_B/h) + ΔS‡/R  →  ΔS‡ = R·(intercept − ln(k_B/h))
    ln_kb_h = float(np.log(K_BOLTZMANN / H_PLANCK))
    ds_j = R_GAS_J * (res.intercept - ln_kb_h)  # ΔS‡ (J/(mol·K))
    # ΔG‡(298) = ΔH‡ − T·ΔS‡
    dg_j_298 = dh_j - 298.15 * ds_j
    return {
        "dh_j": dh_j,
        "dh_kj": dh_j / 1000.0,
        "ds_j": ds_j,
        "dg_j_298": dg_j_298,
        "r_squared": res.r_squared,
    }
