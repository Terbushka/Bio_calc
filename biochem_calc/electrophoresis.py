"""Розрахунки для SDS-PAGE електрофорезу білків (v0.13).

Чотири групи функцій:

* вибір % акриламіду за молекулярною масою —
  ``gel_percentage_for_range`` (таблиця Laemmli 1970);
* рецепт resolving + stacking гелю — ``sds_page_recipe`` (об'єми
  компонентів для заданого %T, товщини та к-сті гелів);
* рецепт Laemmli sample buffer 2×/4×/6× — ``laemmli_sample_buffer``;
* об'єм зразка для завантаження у лунку — ``sample_volume_for_load``
  (з урахуванням концентрації білка та кратності SB).

Позначення: %T — загальний % акриламіду (acrylamide + bis), MW —
молекулярна маса (kDa), SB — sample buffer, APS — persulfate амонію,
TEMED — каталізатор полімеризації.
"""

from dataclasses import dataclass

from biochem_calc.exceptions import InvalidParameterError

# ---------- вибір %T за діапазоном MW ----------


# Laemmli (1970) Nature 227:680-685: емпірична таблиця оптимального %T
# для розділення білків у діапазоні MW. Діапазон — це зона, де розділення
# лінійне (Rf vs log MW). Поза діапазоном — або стискає, або розмиває.
GEL_PERCENT_TABLE = {
    # %T: (MW_min kDa, MW_max kDa) — оптимальний роздільний діапазон
    7.0: (50.0, 500.0),
    10.0: (20.0, 300.0),
    12.0: (10.0, 200.0),
    15.0: (3.0, 100.0),
    18.0: (1.0, 50.0),
}


@dataclass(frozen=True)
class GelPercentResult:
    """Результат вибору %T за MW-діапазоном.

    percent_t — рекомендований % акриламіду. is_gradient — True, якщо
    діапазон занадто широкий для одного %T (потрібен градієнт 4-20%).
    notes — додаткові рекомендації.
    """

    percent_t: float
    is_gradient: bool
    notes: str


def gel_percentage_for_range(mw_min_kda: float, mw_max_kda: float) -> GelPercentResult:
    """Вибрати % акриламіду для розділення білків у заданому MW-діапазоні.

    За таблицею Laemmli (1970): 7% → 50-500 kDa, 10% → 20-300, 12% → 10-200,
    15% → 3-100, 18% → 1-50. Алгоритм: шукає %T, де обидва кінці діапазону
    потрапляють у роздільну зону; якщо ні — пропонує градієнт 4-20%.

    Args:
        mw_min_kda: Нижня межа MW (kDa, > 0).
        mw_max_kda: Верхня межа MW (kDa, > min).

    Returns:
        GelPercentResult з percent_t, is_gradient, notes.

    Raises:
        InvalidParameterError: mw_min ≤ 0, mw_max ≤ mw_min.
    """
    if mw_min_kda <= 0:
        raise InvalidParameterError("mw_min_kda має бути > 0")
    if mw_max_kda <= mw_min_kda:
        raise InvalidParameterError("mw_max_kda має бути > mw_min_kda")

    # Шукаємо %T, де обидва кінці потрапляють у роздільний діапазон
    candidates = []
    for pct, (lo, hi) in GEL_PERCENT_TABLE.items():
        if lo <= mw_min_kda and mw_max_kda <= hi:
            candidates.append(pct)

    if candidates:
        # Беремо середній %T (компроміс роздільної здатності vs швидкості)
        best = sorted(candidates)[len(candidates) // 2]
        return GelPercentResult(
            percent_t=best,
            is_gradient=False,
            notes=f"Оптимальний %T для {mw_min_kda}-{mw_max_kda} kDa (Laemmli 1970)",
        )

    # Якщо жоден не підходить — діапазон занадто широкий
    if mw_max_kda / mw_min_kda >= 10:
        return GelPercentResult(
            percent_t=0.0,
            is_gradient=True,
            notes=f"Діапазон {mw_min_kda}-{mw_max_kda} kDa занадто широкий "
            f"для одного %T — використайте градієнт 4-20%",
        )

    # Малі білки (< 1 kDa) — tricine-SDS-PAGE (Schägger 1987)
    if mw_max_kda < 1.0:
        return GelPercentResult(
            percent_t=16.5,
            is_gradient=False,
            notes="MW < 1 kDa — використайте tricine-SDS-PAGE 16.5% "
            "(Schägger & von Jagow 1987)",
        )

    # За замовчуванням — 12% (універсальний)
    return GelPercentResult(
        percent_t=12.0,
        is_gradient=False,
        notes=f"Універсальний 12% (діапазон {mw_min_kda}-{mw_max_kda} kDa "
        f"не точно вписується в таблицю Laemmli)",
    )


# ---------- рецепт resolving + stacking гелю ----------


@dataclass(frozen=True)
class GelRecipeComponent:
    """Один компонент рецепту гелю: назва, об'єм resolving, stacking."""

    name: str
    resolving_ul: float
    stacking_ul: float


@dataclass(frozen=True)
class SdsPageRecipeResult:
    """Повний рецепт resolving + stacking гелю.

    components — список GelRecipeComponent з об'ємами для кожної частини.
    resolving_total_ul / stacking_total_ul — загальні об'єми. percent_t —
    %T resolving (stacking завжди 5%).
    """

    percent_t: float
    num_gels: int
    components: list[GelRecipeComponent]
    resolving_total_ul: float
    stacking_total_ul: float
    polymerization_time_min: int


def sds_page_recipe(
    percent_t: float,
    num_gels: int = 1,
    gel_thickness_mm: float = 1.0,
    gel_length_mm: float = 80.0,
    gel_width_mm: float = 80.0,
) -> SdsPageRecipeResult:
    """Скласти рецепт SDS-PAGE resolving + stacking гелю.

    Laemmli (1970) система. Resolving (%T=вказане) + stacking (5%) гелі.
    Об'єм resolving = довжина × ширина × товщина × num_gels × 1.1 (запас).
    Stacking ≈ 25% від resolving. Компоненти (долі об'єму):
    - 30% acrylamide:bis (29:1) stock
    - 1.5M Tris pH 8.8 (resolving) / 0.5M Tris pH 6.8 (stacking)
    - 10% SDS, 10% APS (свіжий), TEMED

    Args:
        percent_t: %T resolving гелю (5..18).
        num_gels: К-сть гелів (≥ 1).
        gel_thickness_mm: Товщина (0.5/1.0/1.5 мм).
        gel_length_mm: Довжина resolving зони (мм, ~80).
        gel_width_mm: Ширина (мм, ~80 для міні-гелю).

    Returns:
        SdsPageRecipeResult з компонентами та об'ємами.

    Raises:
        InvalidParameterError: %T поза 5-18, num_gels < 1, товщина ≤ 0.
    """
    if not 5.0 <= percent_t <= 18.0:
        raise InvalidParameterError("percent_t має бути у 5..18")
    if num_gels < 1:
        raise InvalidParameterError("num_gels має бути ≥ 1")
    if gel_thickness_mm <= 0 or gel_length_mm <= 0 or gel_width_mm <= 0:
        raise InvalidParameterError("розміри гелю мають бути > 0")

    # Об'єм resolving: мм³ → мкл (1 мм³ = 1 мкл), запас 10%
    vol_resolving_ul = gel_length_mm * gel_width_mm * gel_thickness_mm * num_gels * 1.1
    # Stacking ≈ 1/4 від resolving
    vol_stacking_ul = vol_resolving_ul * 0.25

    # Долі компонентів resolving гелю (%T-залежні)
    # 30% stock → V_acryl = %T/30 × V_res
    # Tris 1.5M = 0.25 × V_res (фіксовано)
    # SDS 10% = 0.01 × V, APS 10% = 0.005 × V, TEMED = 0.002 × V
    acryl_frac_res = percent_t / 30.0
    water_frac_res = 1.0 - acryl_frac_res - 0.25 - 0.01 - 0.005 - 0.002

    # Stacking 5%: акриламіду менше, води більше
    acryl_frac_stk = 5.0 / 30.0
    # Stacking: Tris 0.5M = 0.125, SDS = 0.01, APS = 0.01, TEMED = 0.01
    water_frac_stk = 1.0 - acryl_frac_stk - 0.125 - 0.01 - 0.01 - 0.01

    components = [
        GelRecipeComponent(
            name="water",
            resolving_ul=water_frac_res * vol_resolving_ul,
            stacking_ul=water_frac_stk * vol_stacking_ul,
        ),
        GelRecipeComponent(
            name="acrylamide_30pct_29to1",
            resolving_ul=acryl_frac_res * vol_resolving_ul,
            stacking_ul=acryl_frac_stk * vol_stacking_ul,
        ),
        GelRecipeComponent(
            name="tris_1.5M_pH8.8",
            resolving_ul=0.25 * vol_resolving_ul,
            stacking_ul=0.0,  # у stacking — інший Tris
        ),
        GelRecipeComponent(
            name="tris_0.5M_pH6.8",
            resolving_ul=0.0,
            stacking_ul=0.125 * vol_stacking_ul,
        ),
        GelRecipeComponent(
            name="sds_10pct",
            resolving_ul=0.01 * vol_resolving_ul,
            stacking_ul=0.01 * vol_stacking_ul,
        ),
        GelRecipeComponent(
            name="aps_10pct_fresh",
            resolving_ul=0.005 * vol_resolving_ul,
            stacking_ul=0.01 * vol_stacking_ul,
        ),
        GelRecipeComponent(
            name="temed",
            resolving_ul=0.002 * vol_resolving_ul,
            stacking_ul=0.01 * vol_stacking_ul,
        ),
    ]

    return SdsPageRecipeResult(
        percent_t=percent_t,
        num_gels=num_gels,
        components=components,
        resolving_total_ul=vol_resolving_ul,
        stacking_total_ul=vol_stacking_ul,
        polymerization_time_min=30,
    )


# ---------- Laemmli sample buffer ----------


@dataclass(frozen=True)
class SampleBufferRecipe:
    """Рецепт Laemmli sample buffer заданої кратності (2×/4×/6×).

    Концентрації у фінальному 1× (після змішування зі зразком):
    62.5 mM Tris pH 6.8, 2% SDS, 10% гліцерин, 0.35 M β-ME, 0.025% BPB.
    Для 4×/6× — концентрації у 2/3 рази вищі.
    """

    conc_x: int
    total_volume_ul: float
    components: dict[str, float]  # µL кожного компонента


def laemmli_sample_buffer(conc_x: int, total_volume_ul: float) -> SampleBufferRecipe:
    """Скласти Laemmli sample buffer 2×/4×/6×.

    Використовує фіксовані рецепти (на 10 мл, масштабуються на total_volume):

    **2× Laemmli** (Sambrook & Russell 2001, §A8.42):
      - 0.5M Tris pH 6.8: 25% (фінал 125 mM)
      - 10% SDS: 40% (фінал 4%)
      - Гліцерин: 20% (фінал 20%)
      - β-ME: 5% (фінал 0.7 M)
      - 0.5% BPB: 5% (фінал 0.025%)
      - Вода: 5%

    **4× Laemmli** (адаптовано з Bio-Rad 1610737):
      - 1M Tris pH 6.8: 25% (фінал 250 mM)
      - SDS powder: 4 г/100 мл (фінал 4%; порошок, бо 8% з 20% stock не влізе)
      - Гліцерин: 40% (фінал 40%)
      - β-ME: 10% (фінал 1.4 M)
      - 1% BPB: 10% (фінал 0.1%)
      - Вода: 10%

    **6× Laemmli** (адаптовано):
      - 1.5M Tris pH 6.8: 25% (фінал 375 mM)
      - SDS powder: 6 г/100 мл (фінал 6%)
      - Гліцерин: 50% (фінал 50%; зменшено з 60% для розчинності)
      - β-ME: 15% (фінал 2.1 M)
      - 1.5% BPB: 10% (фінал 0.15%)
      - Вода: 0%

    β-ME токсичний (летальний LD50 ~340 мг/кг) — працюйте у витяжці,
    уникайте контакту зі шкірою. Альтернатива: DTT (0.1 M фінал у 1×).

    Args:
        conc_x: Кратність (2, 4 або 6).
        total_volume_ul: Загальний об'єм (мкл).

    Returns:
        SampleBufferRecipe з компонентами у мкл (SDS powder — у мг).

    Raises:
        InvalidParameterError: conc_x не у {2,4,6}, об'єм ≤ 0.
    """
    if conc_x not in (2, 4, 6):
        raise InvalidParameterError("conc_x має бути 2, 4 або 6")
    if total_volume_ul <= 0:
        raise InvalidParameterError("total_volume_ul має бути > 0")

    # Долі компонентів (на 10 мл) для кожної кратності
    # SDS у 2× — це 10% stock; у 4×/6× — порошок (позначка _mg)
    if conc_x == 2:
        fractions = {
            "tris_0.5M_pH6.8_ul": 0.25,
            "sds_10pct_ul": 0.40,
            "glycerol_ul": 0.20,
            "beta_mercaptoethanol_ul": 0.05,
            "bromophenol_blue_0.5pct_ul": 0.05,
            "water_ul": 0.05,
        }
    elif conc_x == 4:
        # SDS як порошок: 4 г / 100 мл = 40 мг/мл
        fractions = {
            "tris_1M_pH6.8_ul": 0.25,
            "sds_powder_mg": 0.04,  # 40 мг на 1 мл об'єму (г/100мл × 10)
            "glycerol_ul": 0.40,
            "beta_mercaptoethanol_ul": 0.10,
            "bromophenol_blue_1pct_ul": 0.10,
            "water_ul": 0.10,
        }
    else:  # 6×
        fractions = {
            "tris_1.5M_pH6.8_ul": 0.25,
            "sds_powder_mg": 0.06,  # 60 мг на 1 мл
            "glycerol_ul": 0.50,
            "beta_mercaptoethanol_ul": 0.15,
            "bromophenol_blue_1.5pct_ul": 0.10,
            "water_ul": 0.00,
        }

    components: dict[str, float] = {}
    for name, frac in fractions.items():
        if name.endswith("_mg"):
            # SDS powder: мг на 1 мл × об'єм (мкл) / 1000
            components[name] = frac * total_volume_ul
        else:
            components[name] = frac * total_volume_ul

    return SampleBufferRecipe(
        conc_x=conc_x,
        total_volume_ul=total_volume_ul,
        components=components,
    )


# ---------- об'єм зразка для завантаження ----------


@dataclass(frozen=True)
class SampleLoadResult:
    """Об'єми зразка, SB та води для завантаження у лунку.

    total_load_ul — фінальний об'єм (зразок + SB + вода), типовий 10-20 мкл.
    sb_final_x — фінальна кратність SB (завжди 1× після змішування).
    """

    sample_ul: float
    sb_ul: float
    water_ul: float
    total_load_ul: float
    sb_final_x: int  # завжди 1


def sample_volume_for_load(
    target_ug: float,
    sample_conc_mg_ml: float,
    sb_conc_x: int,
    total_load_ul: float = 15.0,
) -> SampleLoadResult:
    """Об'єм зразка + SB + вода для завантаження target_ug білка у лунку.

    Розрахунок:
    - V_sample = target_ug / sample_conc_mg_ml  (µg / (mg/mL) = µL)
    - V_SB = V_sample / (sb_conc_x − 1)  (щоб фінальне SB = 1×)
    - V_water = total_load − V_sample − V_SB

    Args:
        target_ug: Скільки білка завантажити (µg, 0.1-10 типово).
        sample_conc_mg_ml: Концентрація зразка (mg/mL, > 0).
        sb_conc_x: Кратність SB (2, 4 або 6).
        total_load_ul: Бажаний фінальний об'єм (мкл, default 15).

    Returns:
        SampleLoadResult з sample_ul, sb_ul, water_ul, total_load_ul.

    Raises:
        InvalidParameterError: значення ≤ 0, або об'єм зразка > total_load.
    """
    if target_ug <= 0:
        raise InvalidParameterError("target_ug має бути > 0")
    if sample_conc_mg_ml <= 0:
        raise InvalidParameterError("sample_conc_mg_ml має бути > 0")
    if sb_conc_x not in (2, 4, 6):
        raise InvalidParameterError("sb_conc_x має бути 2, 4 або 6")
    if total_load_ul <= 0:
        raise InvalidParameterError("total_load_ul має бути > 0")

    v_sample = target_ug / sample_conc_mg_ml  # µL
    v_sb = v_sample / (sb_conc_x - 1)  # щоб фінал = 1×
    v_water = total_load_ul - v_sample - v_sb

    if v_water < 0:
        raise InvalidParameterError(
            f"V_sample ({v_sample:.2f}) + V_SB ({v_sb:.2f}) = "
            f"{v_sample + v_sb:.2f} > total_load ({total_load_ul}) — "
            f"зменш target_ug або збільш total_load_ul"
        )

    return SampleLoadResult(
        sample_ul=v_sample,
        sb_ul=v_sb,
        water_ul=v_water,
        total_load_ul=total_load_ul,
        sb_final_x=1,
    )
