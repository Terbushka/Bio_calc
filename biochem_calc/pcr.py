"""Розрахунки для PCR та qPCR (v0.12).

Шість груп функцій:

* mastermix — ``pcr_mastermix`` для підготовки N реакцій: dNTP, MgCl₂,
  праймери, полімераза, буфер, шаблон;
* розведення праймерів — ``primer_dilution`` (stock → working) та
  ``primer_stock_to_working`` (об'єм stock для реакції);
* ефективність qPCR — ``qpcr_efficiency`` зі стандартної кривої
  ( Ct vs log(conc) );
* перерахунок маса ↔ копії — ``mass_to_copy_number`` та
  ``copy_number_to_mass`` (для dsDNA за довжиною bp);
* Ct → концентрація — ``ct_to_concentration`` зі стандартної кривої;
* ΔΔCt — ``delta_delta_ct`` для відносної експресії (Livak 2001) з
  опцією корекції за ефективністю (Pfaffl 2001).

Позначення: Ct — цикл порогу, E — ефективність (1.0 = 100%, ідеал 2×),
N₀/N — копії, bp — пар основ, N_A — число Авогадро.
"""

from dataclasses import dataclass

from biochem_calc.core import (
    AVOGADRO,
    DNA_BP_MW,
    PCR_DEFAULT_CONC,
    TAQ_STOCK_CONC,
)
from biochem_calc.exceptions import InvalidParameterError

# ---------- mastermix ----------


@dataclass(frozen=True)
class MastermixComponent:
    """Один компонент mastermix: назва, об'єм на реакцію, на всі реакції."""

    name: str
    stock_conc: float  # концентрація stock (у тих самих одиницях, що target)
    target_conc: float  # кінцева концентрація у реакції
    per_reaction_ul: float  # об'єм на 1 реакцію (мкл)
    total_ul: float  # на всі реакції + overhang (мкл)


@dataclass(frozen=True)
class MastermixResult:
    """Повний результат mastermix: список компонентів + загальний об'єм."""

    components: list[MastermixComponent]
    per_reaction_ul: float  # загальний об'єм реакції
    n_reactions: int
    overhang_pct: float  # "запас" у %
    mastermix_per_reaction_ul: float  # MM без шаблону на 1 реакцію
    mastermix_total_ul: float  # MM без шаблону на всі реакції
    template_per_reaction_ul: float  # об'єм шаблону на 1 реакцію


def pcr_mastermix(
    n_reactions: int,
    reaction_vol_ul: float = 50.0,
    overhang_pct: float = 10.0,
    components: dict[str, tuple[float, float]] | None = None,
    template_volume_ul: float = 1.0,
) -> MastermixResult:
    """Скласти PCR mastermix на N реакцій.

    За замовчуванням використовує ``PCR_DEFAULT_CONC`` (dNTP 200 µM,
    MgCl₂ 1.5 mM, праймери 200 нМ, Taq 1.25 U). Кожен компонент:
    (stock_conc, target_conc) → per_reaction = target/stock × V_reaction.
    Додає overhang (запас) для компенсації піпетування.

    Args:
        n_reactions: К-сть реакцій (≥ 1).
        reaction_vol_ul: Об'єм 1 реакції (мкл, default 50).
        overhang_pct: Запас у % (default 10).
        components: dict {name: (stock, target)}; None — дефолти.
        template_volume_ul: Об'єм шаблону на 1 реакцію (мкл, default 1).

    Returns:
        MastermixResult з компонентами, mastermix_per_reaction (без
        шаблону), та template_per_reaction.

    Raises:
        InvalidParameterError: n_reactions < 1, об'єм ≤ 0, overhang < 0.
    """
    if n_reactions < 1:
        raise InvalidParameterError("n_reactions має бути ≥ 1")
    if reaction_vol_ul <= 0:
        raise InvalidParameterError("reaction_vol_ul має бути > 0")
    if overhang_pct < 0:
        raise InvalidParameterError("overhang_pct не може бути < 0")
    if template_volume_ul < 0:
        raise InvalidParameterError("template_volume_ul не може бути < 0")

    if components is None:
        components = {
            "dNTP": (10e-3, PCR_DEFAULT_CONC["dNTP"]),  # 10 mM stock → 200 µM
            "MgCl2": (25e-3, PCR_DEFAULT_CONC["mgcl2"]),  # 25 mM → 1.5 mM
            "primer_fwd": (10e-6, PCR_DEFAULT_CONC["primer_fwd"]),
            "primer_rev": (10e-6, PCR_DEFAULT_CONC["primer_rev"]),
            "polymerase": (TAQ_STOCK_CONC, PCR_DEFAULT_CONC["polymerase"]),
        }

    factor = 1.0 + overhang_pct / 100.0
    n_total = n_reactions * factor
    comp_list: list[MastermixComponent] = []
    used_vol = 0.0
    for name, (stock, target) in components.items():
        if stock <= 0:
            raise InvalidParameterError(f"stock {name} має бути > 0")
        per_rxn = target / stock * reaction_vol_ul
        comp_list.append(
            MastermixComponent(
                name=name,
                stock_conc=stock,
                target_conc=target,
                per_reaction_ul=per_rxn,
                total_ul=per_rxn * n_total,
            )
        )
        used_vol += per_rxn

    # Буфер: 10× → 1× = 1/10 об'єму реакції (не у components, бо окремо)
    buffer_per_rxn = reaction_vol_ul / 10.0  # 10× buffer → 1×
    comp_list.insert(
        0,
        MastermixComponent(
            name="buffer_10x",
            stock_conc=10.0,  # умовно "10×"
            target_conc=1.0,
            per_reaction_ul=buffer_per_rxn,
            total_ul=buffer_per_rxn * n_total,
        ),
    )
    used_vol += buffer_per_rxn

    # Mastermix = усе окрім шаблону та води; вода компенсує
    mm_per_rxn = used_vol
    water_per_rxn = reaction_vol_ul - used_vol - template_volume_ul
    if water_per_rxn < 0:
        raise InvalidParameterError(
            f"Сума компонентів ({used_vol:.2f}) + template "
            f"({template_volume_ul}) > об'єму реакції ({reaction_vol_ul}) — "
            f"зменш концентрації або збільш reaction_vol"
        )
    comp_list.append(
        MastermixComponent(
            name="water",
            stock_conc=1.0,  # умовно
            target_conc=1.0,
            per_reaction_ul=water_per_rxn,
            total_ul=water_per_rxn * n_total,
        )
    )

    return MastermixResult(
        components=comp_list,
        per_reaction_ul=reaction_vol_ul,
        n_reactions=n_reactions,
        overhang_pct=overhang_pct,
        mastermix_per_reaction_ul=mm_per_rxn,
        mastermix_total_ul=mm_per_rxn * n_total,
        template_per_reaction_ul=template_volume_ul,
    )


# ---------- розведення праймерів ----------


def primer_dilution(
    stock_conc_um: float, target_conc_um: float, target_vol_ul: float
) -> float:
    """Об'єм stock-праймера для розведення до target: V_stock = C_t·V_t/C_s.

    C1V1 = C2V2 → V_stock = target_conc × target_vol / stock_conc.
    Решта — вода (або TE).

    Args:
        stock_conc_um: Концентрація stock (µM, напр. 100).
        target_conc_um: Бажана робоча концентрація (µM, напр. 10).
        target_vol_ul: Бажаний об'єм (мкл, напр. 100).

    Returns:
        Об'єм stock (мкл) для додавання; решта = target_vol − V_stock — вода.

    Raises:
        InvalidParameterError: концентрації/об'єм ≤ 0, або target > stock.
    """
    if stock_conc_um <= 0 or target_conc_um <= 0 or target_vol_ul <= 0:
        raise InvalidParameterError("Усі аргументи мають бути > 0")
    if target_conc_um > stock_conc_um:
        raise InvalidParameterError(
            f"target ({target_conc_um} µM) > stock ({stock_conc_um} µM) — "
            f"розведення неможливе"
        )
    return target_conc_um * target_vol_ul / stock_conc_um


def primer_stock_to_working(
    stock_conc_um: float, target_conc_um: float, reaction_vol_ul: float
) -> float:
    """Об'єм праймера на 1 реакцію: V = C_target·V_rxn / C_stock.

    Той самий C1V1=C2V2, але в контексті 1 реакції: скільки мкл stock
    праймера додати у reaction_vol_ul реакції, щоб отримати target_conc.

    Args:
        stock_conc_um: Stock праймера (µM).
        target_conc_um: Кінцева концентрація у реакції (µM).
        reaction_vol_ul: Об'єм реакції (мкл).

    Returns:
        Об'єм stock (мкл) на 1 реакцію.

    Raises:
        InvalidParameterError: будь-який аргумент ≤ 0, або target > stock.
    """
    if stock_conc_um <= 0 or target_conc_um <= 0 or reaction_vol_ul <= 0:
        raise InvalidParameterError("Усі аргументи мають бути > 0")
    if target_conc_um > stock_conc_um:
        raise InvalidParameterError("target_conc > stock_conc — неможливо")
    return target_conc_um * reaction_vol_ul / stock_conc_um


# ---------- ефективність qPCR ----------


@dataclass(frozen=True)
class QpcrEfficiencyResult:
    """Ефективність qPCR зі стандартної кривої.

    E — ефективність (1.0 = 100%, ідеал 2× за цикл). R² — з регресії
    Ct vs log10(conc). Наклон = −1/log2(E+1) = −1/(1+log2(E)). Для
    100% еф. нахил = −3.32 (−1/log10(2)).
    """

    efficiency: float  # 1.0 = 100%
    slope: float  # нахил Ct vs log10(conc), має бути від'ємним
    r_squared: float
    is_good: bool  # E у 90-110%, R² > 0.99


def qpcr_efficiency(
    concentrations: list[float], ct_values: list[float]
) -> QpcrEfficiencyResult:
    """Ефективність qPCR зі стандартної кривої.

    Лінійна регресія Ct = slope·log10(conc) + intercept. Ефективність:
    E = 10^(−1/slope) − 1. Ідеал: slope = −3.32, E = 1.0 (100%). Прийнятно:
    E у 90-110% (slope від −3.1 до −3.6).

    Args:
        concentrations: Концентрації стандартів (M, > 0).
        ct_values: Ct кожного стандарту.

    Returns:
        QpcrEfficiencyResult з E, slope, R², is_good.

    Raises:
        InvalidParameterError: довжини не співпадають, n < 3, conc ≤ 0.
    """
    if len(concentrations) != len(ct_values):
        raise InvalidParameterError("довжини мають співпадати")
    if len(concentrations) < 3:
        raise InvalidParameterError("для регресії потрібно ≥ 3 точки")
    if any(c <= 0 for c in concentrations):
        raise InvalidParameterError("concentrations мають бути > 0")

    import numpy as np

    x = np.log10(np.array(concentrations, dtype=float))
    y = np.array(ct_values, dtype=float)
    # МНК
    mx, my = float(x.mean()), float(y.mean())
    sxx = float(np.sum((x - mx) ** 2))
    if sxx == 0:
        raise InvalidParameterError("Усі concentrations однакові")
    sxy = float(np.sum((x - mx) * (y - my)))
    slope = sxy / sxx
    intercept = my - slope * mx
    ss_res = float(np.sum((y - (slope * x + intercept)) ** 2))
    ss_tot = float(np.sum((y - my) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    if slope >= 0:
        raise InvalidParameterError(
            f"slope = {slope:.3f} ≥ 0 — Ct зростає з концентрацією, "
            f"перевір порядок даних (має спадати)"
        )
    efficiency = 10.0 ** (-1.0 / slope) - 1.0
    is_good = 0.90 <= efficiency <= 1.10 and r2 > 0.99
    return QpcrEfficiencyResult(
        efficiency=efficiency, slope=slope, r_squared=r2, is_good=is_good
    )


# ---------- маса ↔ копії ----------


def mass_to_copy_number(mass_ng: float, length_bp: int) -> float:
    """Копії dsDNA з маси: N = (m × N_A) / (length × 660).

    1 нг плазміди 3000 bp = (1e-9 г × 6.022e23) / (3000 × 660) ≈ 3.04e11
    копій. Корисно для підготовки qPCR стандартів.

    Args:
        mass_ng: Маса dsDNA (нг).
        length_bp: Довжина у bp (≥ 1).

    Returns:
        К-сть копій (молекул).

    Raises:
        InvalidParameterError: mass < 0, length < 1.
    """
    if mass_ng < 0:
        raise InvalidParameterError("mass_ng не може бути < 0")
    if length_bp < 1:
        raise InvalidParameterError("length_bp має бути ≥ 1")
    mass_g = mass_ng * 1e-9
    mw = length_bp * DNA_BP_MW  # г/моль
    return mass_g * AVOGADRO / mw


def copy_number_to_mass(copies: float, length_bp: int) -> float:
    """Маса dsDNA з копій: m = N × length × 660 / N_A (нг).

    Зворотна до ``mass_to_copy_number``.

    Args:
        copies: К-сть молекул (≥ 0).
        length_bp: Довжина у bp (≥ 1).

    Returns:
        Маса у нг.

    Raises:
        InvalidParameterError: copies < 0, length < 1.
    """
    if copies < 0:
        raise InvalidParameterError("copies не може бути < 0")
    if length_bp < 1:
        raise InvalidParameterError("length_bp має бути ≥ 1")
    mw = length_bp * DNA_BP_MW  # г/мол
    mass_g = copies * mw / AVOGADRO
    return mass_g * 1e9  # → нг


# ---------- Ct → концентрація ----------


def ct_to_concentration(ct: float, slope: float, intercept: float) -> float:
    """Концентрація за Ct та стандартною кривою: log10(C) = (Ct − b)/slope.

    З регресії Ct = slope·log10(C) + intercept → C = 10^((Ct − b)/slope).
    Для точної оцінки використовуй ``qpcr_efficiency`` спершу для slope.

    Args:
        ct: Ct невідомого зразка.
        slope: Нахил стандартної кривої (від'ємний).
        intercept: Перетин Ct vs log10(C).

    Returns:
        Концентрація (у тих одиницях, що стандарти).

    Raises:
        InvalidParameterError: slope ≥ 0 (має бути від'ємним).
    """
    if slope >= 0:
        raise InvalidParameterError("slope має бути < 0 (Ct спадає з C)")
    log10_c = (ct - intercept) / slope
    return 10.0**log10_c


# ---------- ΔΔCt ----------


@dataclass(frozen=True)
class DeltaDeltaCtResult:
    """Відносна експресія за Livak (2001).

    fold_change = 2^(−ΔΔCt). Якщо efficiency_correction=True — замість 2
    використовує (1+E_target)/(1+E_ref) (метод Pfaffl 2001). ΔCt_sample,
    ΔCt_control — проміжні ΔCt для кожної групи.
    """

    delta_ct_sample: float  # Ct_target − Ct_ref, sample
    delta_ct_control: float  # Ct_target − Ct_ref, control
    delta_delta_ct: float  # ΔCt_sample − ΔCt_control
    fold_change: float  # 2^(−ΔΔCt) або Pfaffl
    method: str  # "livak" або "pfaffl"


def delta_delta_ct(
    ct_target_sample: float,
    ct_ref_sample: float,
    ct_target_control: float,
    ct_ref_control: float,
    efficiency_target: float = 1.0,
    efficiency_ref: float = 1.0,
) -> DeltaDeltaCtResult:
    """ΔΔCt: відносна експресія target vs reference (housekeeping) gene.

    За замовчуванням Livak (2001): fold = 2^(−ΔΔCt), припускає E=100%
    для обох генів. Якщо ефективності відрізняються — вказай їх, і метод
    автоматично перемкнеться на Pfaffl (2001):
    fold = (E_target)^(−ΔCt_target) / (E_ref)^(−ΔCt_ref).
    E тут у форматі "множник" (1.0 = 100%, ідеал).

    Args:
        ct_target_sample: Ct target у sample.
        ct_ref_sample: Ct reference (housekeeping) у sample.
        ct_target_control: Ct target у control.
        ct_ref_control: Ct reference у control.
        efficiency_target: E target (1.0 = 100%).
        efficiency_ref: E reference.

    Returns:
        DeltaDeltaCtResult з ΔCt, ΔΔCt, fold_change, методом.

    Raises:
        InvalidParameterError: efficiency ≤ 0.
    """
    if efficiency_target <= 0 or efficiency_ref <= 0:
        raise InvalidParameterError("Ефективності мають бути > 0")

    dct_sample = ct_target_sample - ct_ref_sample
    dct_control = ct_target_control - ct_ref_control
    ddct = dct_sample - dct_control

    use_pfaffl = abs(efficiency_target - 1.0) > 0.01 or abs(efficiency_ref - 1.0) > 0.01
    if use_pfaffl:
        # Pfaffl 2001: ratio = (E_target)^ΔCt_control−sample / (E_ref)^...
        # E тут — "множник": 1+E, де E=1 → 2.
        et = 1.0 + efficiency_target
        er = 1.0 + efficiency_ref
        # ΔCt_target (sample − control) та ΔCt_ref окремо
        dct_t = ct_target_sample - ct_target_control  # sample - control
        dct_r = ct_ref_sample - ct_ref_control
        fold = (et ** (-dct_t)) / (er ** (-dct_r))
        method = "pfaffl"
    else:
        fold = 2.0 ** (-ddct)
        method = "livak"

    return DeltaDeltaCtResult(
        delta_ct_sample=dct_sample,
        delta_ct_control=dct_control,
        delta_delta_ct=ddct,
        fold_change=fold,
        method=method,
    )
