"""Розрахунки для клітинної культури (v0.12).

Шість груп функцій:

* підрахунок клітин камерою Горяєва (Improved Neubauer) —
  ``count_cells_hemocytometer`` + життєздатність ``cell_viability``
  (Trypan blue exclusion);
* час подвоєння (doubling time) та питома швидкість росту —
  ``doubling_time`` та ``growth_rate`` (із ростового графіка);
* посів (seeding) — ``seeding_density`` та ``cells_to_seed`` для
  заданої площі культурації;
* кріопресервація — ``freeze_recipe`` (скласти freeze medium з DMSO та
  FBS) та ``thaw_dilution`` (розведення після відтаювання);
* MOI (multiplicity of infection) — ``moi_calc`` для вірусної
  трансдукції/інфекції з урахуванням частки заражених клітин (Poisson);
* перерахунок площ — ``culture_area`` (T25/T75/T175, 6/12/24/96-well).

Позначення: dt — час подвоєння (год), µ — питома швидкість росту
(1/год), N0/N — початкова/кінцева к-сть клітин, V — об'єм суспензії (мл),
MOI — multiplicity of infection (PFU на клітину).
"""

import math
from dataclasses import dataclass

from biochem_calc.core import (
    FREEZE_CELL_DENSITY_PER_ML,
    FREEZE_DMSO_PCT,
    HEMOCYTOMETER_FACTOR,
    HEMOCYTOMETER_SQUARES,
    TYPICAL_DOUBLING_TIME_H,
)
from biochem_calc.exceptions import InvalidParameterError

# ---------- підрахунок камерою Горяєва ----------


@dataclass(frozen=True)
class CellCountResult:
    """Результат підрахунку камерою Горяєва (Improved Neubauer).

    density_live/dead/total — клітин на мл у вихідній суспензії (з ураху-
    ванням розведення Trypan blue, зазвичай ×2). viability — частка
    живих (0..1). total_cells — абсолютна к-сть у пробі (density × V).
    """

    density_live: float  # живих клітин/мл
    density_dead: float  # мертвих клітин/мл
    density_total: float  # всього клітин/мл
    viability: float  # частка живих, 0..1
    total_cells: float  # у всьому об'ємі V


def count_cells_hemocytometer(
    live_counts: list[int],
    dead_counts: list[int],
    dilution: float = 2.0,
    volume_ml: float | None = None,
    squares: int = HEMOCYTOMETER_SQUARES,
) -> CellCountResult:
    """Підрахунок клітин камерою Горяєва (Improved Neubauer).

    Середнє на квадрат × розведення × 1e4 = клітин/мл. Життєздатність =
    живі/(живі+мертві). Trypan blue дає розведення ×2 (1:1 з барвником).

    Args:
        live_counts: К-сть живих (непофарбованих) клітин у кожному з
            рахункових квадратів (зазвичай 4).
        dead_counts: К-сть мертвих (синіх) у тих самих квадратах.
        dilution: Загальне розведення (default 2.0 — Trypan 1:1).
        volume_ml: Об'єм суспензії; якщо вказано — рахує total_cells.
        squares: К-сть квадратів (default 4; Improved Neubauer).

    Returns:
        CellCountResult з density_live/dead/total, viability, total_cells.

    Raises:
        InvalidParameterError: довжини не співпадають, розведення ≤ 0,
            squares < 1, або всі квадрати порожні (live+dead = 0).
    """
    if len(live_counts) != len(dead_counts):
        raise InvalidParameterError(
            "live_counts та dead_counts мають мати однакову довжину"
        )
    if squares < 1:
        raise InvalidParameterError("squares має бути ≥ 1")
    if dilution <= 0:
        raise InvalidParameterError("dilution має бути > 0")
    if len(live_counts) < 1:
        raise InvalidParameterError("потрібен хоча б 1 квадрат")
    if all(lv + dd == 0 for lv, dd in zip(live_counts, dead_counts, strict=True)):
        raise InvalidParameterError(
            "Усі квадрати порожні — перевірте навіску або мікроскоп"
        )

    # Середнє на квадрат (по всім квадратам рахунків)
    n = len(live_counts)
    avg_live = sum(live_counts) / n
    avg_dead = sum(dead_counts) / n
    factor = HEMOCYTOMETER_FACTOR * dilution
    density_live = avg_live * factor
    density_dead = avg_dead * factor
    density_total = density_live + density_dead
    viability = density_live / density_total if density_total > 0 else 0.0
    total_cells = density_total * volume_ml if volume_ml is not None else 0.0

    return CellCountResult(
        density_live=density_live,
        density_dead=density_dead,
        density_total=density_total,
        viability=viability,
        total_cells=total_cells,
    )


def cell_viability(live: int, dead: int) -> float:
    """Життєздатність = live/(live+dead) — частка, 0..1.

    Окрема функція для швидкої оцінки без повного підрахунку (напр., з
    автоматичного лічильника).

    Args:
        live: К-сть живих клітин.
        dead: К-сть мертвих клітин.

    Returns:
        Частка живих (0..1). 1.0 = 100% живих, 0.0 = усі мертві.

    Raises:
        InvalidParameterError: live або dead < 0, або обидва = 0.
    """
    if live < 0 or dead < 0:
        raise InvalidParameterError("live та dead не можуть бути < 0")
    if live + dead == 0:
        raise InvalidParameterError("live + dead = 0 — невизначено")
    return live / (live + dead)


# ---------- час подвоєння та швидкість росту ----------


def doubling_time(n0: float, n: float, hours: float) -> float:
    """Час подвоєння dt = hours·ln(2)/ln(N/N0).

    Експоненційна фаза: N(t) = N0·2^(t/dt) → dt = t·ln2/ln(N/N0). Для
    вирощування в логарифмічній фазі — найточніший спосіб оцінити
    швидкість росту. Перевір: dt > 0 (N > N0), інакше культура не росте.

    Args:
        n0: Початкова к-сть клітин (лог-фаза).
        n: Кінцева к-сть клітин (> N0).
        hours: Час між вимірами (год, > 0).

    Returns:
        dt у годинах.

    Raises:
        InvalidParameterError: N0 ≤ 0, N ≤ 0, hours ≤ 0, або N ≤ N0.
    """
    if n0 <= 0 or n <= 0:
        raise InvalidParameterError("N0 та N мають бути > 0")
    if hours <= 0:
        raise InvalidParameterError("hours має бути > 0")
    if n <= n0:
        raise InvalidParameterError(
            f"N ({n}) ≤ N0 ({n0}) — культура не зростає (чи лог-фаза?)"
        )
    return hours * math.log(2) / math.log(n / n0)


def growth_rate(n0: float, n: float, hours: float) -> float:
    """Питома швидкість росту µ = ln(N/N0)/hours (1/год).

    µ = ln(2)/dt. Експоненційна фаза: N(t) = N0·e^(µt). µ > 0 для
    ростучої культури. Зв'язок з dt: dt = ln(2)/µ.

    Args:
        n0: Початкова к-сть клітин.
        n: Кінцева к-сть клітин (> N0).
        hours: Час (год, > 0).

    Returns:
        µ у 1/год.

    Raises:
        InvalidParameterError: N0 ≤ 0, N ≤ 0, hours ≤ 0, або N ≤ N0.
    """
    if n0 <= 0 or n <= 0:
        raise InvalidParameterError("N0 та N мають бути > 0")
    if hours <= 0:
        raise InvalidParameterError("hours має бути > 0")
    if n <= n0:
        raise InvalidParameterError("N ≤ N0 — культура не зростає")
    return math.log(n / n0) / hours


# ---------- посів (seeding) ----------


# Площі культураційного пластику (см²). Стандарти Corning/Falcon.
# 6/12/24/96-well — типова площа лунки. T-flask — флакони.
CULTURE_AREAS_CM2 = {
    "T25": 25.0,
    "T75": 75.0,
    "T175": 175.0,
    "T225": 225.0,
    "6-well": 9.6,  # лунка
    "12-well": 4.0,
    "24-well": 2.0,
    "48-well": 1.0,
    "96-well": 0.32,
}


def culture_area(vessel: str) -> float:
    """Площа культурації за назвою посуду (см²).

    Args:
        vessel: "T25", "T75", "T175", "6-well", "96-well" тощо.

    Returns:
        Площа у см².

    Raises:
        InvalidParameterError: невідома назва.
    """
    if vessel not in CULTURE_AREAS_CM2:
        known = ", ".join(sorted(CULTURE_AREAS_CM2))
        raise InvalidParameterError(f"Невідомий посуд '{vessel}'. Відомі: {known}")
    return CULTURE_AREAS_CM2[vessel]


def seeding_density(cells_per_cm2: float, area_cm2: float) -> float:
    """К-сть клітин для посіву = density × area.

    Args:
        cells_per_cm2: Густота посіву (напр., 1e4 для HeLa).
        area_cm2: Площа посуду (см²) — див. ``culture_area``.

    Returns:
        К-сть клітин для посіву.

    Raises:
        InvalidParameterError: density або area ≤ 0.
    """
    if cells_per_cm2 <= 0:
        raise InvalidParameterError("cells_per_cm2 має бути > 0")
    if area_cm2 <= 0:
        raise InvalidParameterError("area_cm2 має бути > 0")
    return cells_per_cm2 * area_cm2


def cells_to_seed(
    total_cells_needed: float, cell_stock_density: float, medium_ml: float = 10.0
) -> float:
    """Об'єм суспензії для посіву = needed / stock_density × medium.

    К-сть клітин у посівному об'ємі відоме (з ``seeding_density``).
    Суспензія має густину stock_density (з підрахунку камерою).
    needed_volume = needed_cells / stock_density; решта — середовище.

    Args:
        total_cells_needed: Скільки клітин треба посадити (з seeding_density).
        cell_stock_density: Густина суспензії (клітин/мл, з гемоцитом.).
        medium_ml: Загальний об'єм середовища у посуді (default 10 мл).

    Returns:
        Об'єм суспензії (мл) для додавання в medium_ml.

    Raises:
        InvalidParameterError: needed ≤ 0, stock ≤ 0, medium ≤ 0, або
            needed > stock×medium (не вистачить клітин).
    """
    if total_cells_needed <= 0:
        raise InvalidParameterError("total_cells_needed має бути > 0")
    if cell_stock_density <= 0:
        raise InvalidParameterError("cell_stock_density має бути > 0")
    if medium_ml <= 0:
        raise InvalidParameterError("medium_ml має бути > 0")
    vol = total_cells_needed / cell_stock_density
    if vol > medium_ml:
        raise InvalidParameterError(
            f"Потрібно {vol:.3f} мл суспензії, але всього {medium_ml} мл — "
            f"не вистачить клітин (збільш stock або зменш needed)"
        )
    return vol


# ---------- кріопресервація ----------


@dataclass(frozen=True)
class FreezeRecipe:
    """Рецепт freeze medium для кріопресервації.

    DMSO 10% v/v + FBS (або середовище+FBS). Загальний об'єм — для
    вказаної к-сті кріопробірок по 1 мл кожна. Концентрація клітин —
    FREEZE_CELL_DENSITY_PER_ML (1e6/мл за замовч.).
    """

    total_volume_ml: float
    cell_density_per_ml: float
    dmso_ml: float
    fbs_ml: float
    medium_ml: float
    cells_needed: float  # загалом клітин


def freeze_recipe(
    total_cells: float,
    vials: int = 1,
    dmso_pct: float = FREEZE_DMSO_PCT,
    fbs_pct: float = 90.0,
    cell_density: float = FREEZE_CELL_DENSITY_PER_ML,
) -> FreezeRecipe:
    """Скласти freeze medium: DMSO + FBS + середовище на N пробірок.

    За замовч.: 10% DMSO + 90% FBS (багато лабораторій використовують
    10% DMSO + 40% FBS + 50% середовище — тоді fbs_pct=40, залишок
    середовище). Врахуй: DMSO токсичний при +4°C, додавай останнім,
    охолодженим. Розливай по 1 мл у кріопробірки.

    Args:
        total_cells: Загальна к-сть клітин для заморожування.
        vials: К-сть кріопробірок (default 1).
        dmso_pct: % v/v DMSO (default 10).
        fbs_pct: % v/v FBS (default 90; решта — середовище).
        cell_density: Клітин/мл у freeze medium (default 1e6).

    Returns:
        FreezeRecipe з об'ємами DMSO/FBS/medium та cells_needed.

    Raises:
        InvalidParameterError: total_cells ≤ 0, vials < 1, dmso+fbs > 100.
    """
    if total_cells <= 0:
        raise InvalidParameterError("total_cells має бути > 0")
    if vials < 1:
        raise InvalidParameterError("vials має бути ≥ 1")
    if dmso_pct < 0 or fbs_pct < 0:
        raise InvalidParameterError("відсотки не можуть бути < 0")
    if dmso_pct + fbs_pct > 100:
        raise InvalidParameterError("dmso_pct + fbs_pct > 100%")

    # Загальний об'єм: клітин на пробірку / густину, × vials, по 1 мл
    per_vial = cell_density  # 1e6 на пробірку (1 мл)
    total_vol = vials * 1.0  # 1 мл на пробірку
    # Перевірка: чи вистачить клітин
    cells_needed = vials * per_vial
    if total_cells < cells_needed:
        # Якщо клітин менше — зменшимо густину, але попередимо через
        # окрему перевірку: користувач має усвідомлювати
        raise InvalidParameterError(
            f"Потрібно {cells_needed:.2e} клітин ({vials}×{per_vial:.2e}), "
            f"але є лише {total_cells:.2e}"
        )
    medium_pct = 100.0 - dmso_pct - fbs_pct
    return FreezeRecipe(
        total_volume_ml=total_vol,
        cell_density_per_ml=per_vial,
        dmso_ml=total_vol * dmso_pct / 100.0,
        fbs_ml=total_vol * fbs_pct / 100.0,
        medium_ml=total_vol * medium_pct / 100.0,
        cells_needed=cells_needed,
    )


def thaw_dilution(vial_cells: float, final_density: float, medium_ml: float) -> float:
    """Розведення після відтаювання: скільки середовища додати.

    Після відтаювання 1 мл кріопробірки містить vial_cells клітин у 10%
    DMSO. DMSO токсичний — треба розбавити мінімум ×10 (до 1%). Скільки
    додати середовища, щоб отримати final_density.

    Args:
        vial_cells: К-сть клітин у пробірці (напр., 1e6).
        final_density: Бажана густина після розведення (клітин/мл).
        medium_ml: Доступний об'єм середовища для розведення (мл).

    Returns:
        Об'єм середовища для додавання (мл).

    Raises:
        InvalidParameterError: значення ≤ 0, або не вистачить середовища.
    """
    if vial_cells <= 0 or final_density <= 0 or medium_ml <= 0:
        raise InvalidParameterError("Усі аргументи мають бути > 0")
    final_vol = vial_cells / final_density  # бажаний загальний об'єм
    to_add = final_vol - 1.0  # мінус 1 мл самої пробірки
    if to_add < 0:
        raise InvalidParameterError(
            f"final_density ({final_density:.2e}) > vial_cells/1мл — "
            f"розведення неможливе (клітин забагато для 1 мл)"
        )
    if to_add > medium_ml:
        raise InvalidParameterError(
            f"Потрібно {to_add:.2f} мл середовища, але є лише {medium_ml}"
        )
    return to_add


# ---------- MOI (multiplicity of infection) ----------


def moi_calc(pfu_per_ml: float, virus_volume_ml: float, cell_count: float) -> float:
    """MOI = (PFU/ml × об'єм вірусу) / к-сть клітин.

    Multiplicity of infection — середня к-сть вірусних частинок на
    клітину. MOI = 1 → у середньому 1 PFU/клітина; за розподілом Пуассона
    63.2% клітин заражені (1 − e^−1). MOI = 5 → 99.3% заражені.

    Args:
        pfu_per_ml: Титр вірусу (PFU/мл).
        virus_volume_ml: Об'єм вірусу, доданого до клітин (мл).
        cell_count: К-сть клітин у лунці/флакону.

    Returns:
        MOI (безрозмірне).

    Raises:
        InvalidParameterError: будь-який аргумент ≤ 0.
    """
    if pfu_per_ml <= 0 or virus_volume_ml <= 0 or cell_count <= 0:
        raise InvalidParameterError("Усі аргументи мають бути > 0")
    return pfu_per_ml * virus_volume_ml / cell_count


def fraction_infected(moi: float) -> float:
    """Частка заражених клітин за розподілом Пуассона = 1 − e^(−MOI).

    За MOI=1: 63.2%; MOI=0.1: 9.5%; MOI=5: 99.3%. Це нижня межа —
    припускає, що кожен вірус знаходить клітину (100% ефективність).

    Args:
        moi: Multiplicity of infection (≥ 0).

    Returns:
        Частка заражених (0..1).

    Raises:
        InvalidParameterError: MOI < 0.
    """
    if moi < 0:
        raise InvalidParameterError("MOI не може бути < 0")
    return 1.0 - math.exp(-moi)


def moi_for_target_fraction(target_fraction: float) -> float:
    """MOI для заданої частки зараження: MOI = −ln(1 − fraction).

    Зворотна до ``fraction_infected``: напр., для 95% зараження потрібен
    MOI = −ln(0.05) ≈ 3.0; для 99% — MOI ≈ 4.6.

    Args:
        target_fraction: Бажана частка заражених (0 < fraction < 1).

    Returns:
        MOI.

    Raises:
        InvalidParameterError: fraction поза (0, 1).
    """
    if not (0 < target_fraction < 1):
        raise InvalidParameterError("target_fraction має бути у (0, 1)")
    return -math.log(1.0 - target_fraction)


# ---------- довідник: типовий dt ----------


def typical_doubling_time(cell_line: str) -> float:
    """Типовий час подвоєння для відомої лінії (год).

    Джерело: Freshney (2016) Culture of Animal Cells. Значення при
    37°C/5% CO₂ (ссавці), 30°C (дріжджі), 37°C/LB (E. coli).

    Args:
        cell_line: "heLa", "hek293", "cho", "ecoli", "yeast" тощо.

    Returns:
        dt у годинах.

    Raises:
        InvalidParameterError: невідома лінія.
    """
    key = cell_line.lower()
    if key not in TYPICAL_DOUBLING_TIME_H:
        known = ", ".join(sorted(TYPICAL_DOUBLING_TIME_H))
        raise InvalidParameterError(f"Невідома лінія '{cell_line}'. Відомі: {known}")
    return TYPICAL_DOUBLING_TIME_H[key]
