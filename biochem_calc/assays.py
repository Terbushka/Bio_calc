"""Розрахунки для ELISA та імуноаналізів (v0.13).

Три групи функцій:

* коатинг планшета антигеном — ``elisa_coat_concentration`` (скільки
  антигену та буферу змішати для покриття N лунок);
* розведення антитіл — ``antibody_dilution`` (primary/secondary ab,
  об'єм stock + буфер для заданого розведення);
* блокуючий буфер — ``elisa_blocker_recipe`` (BSA або skim milk у PBS).

Позначення: ab — антитіло, BSA — bovine serum albumin, skim milk —
знежирене молоко (casein), PBS — фосфатний буфер, ОД — оптична густина.
"""

from dataclasses import dataclass

from biochem_calc.exceptions import InvalidParameterError

# ---------- коатинг ----------


@dataclass(frozen=True)
class CoatResult:
    """Результат розрахунку коатингу ELISA планшета.

    per_well_ug — маса антигену на 1 лунку (µg). total_ug — на весь
    планшет. stock_uL — об'єм концентрованого антигену, buffer_uL —
    об'єм буферу для розведення.
    """

    per_well_ug: float
    total_ug: float
    stock_uL: float
    buffer_uL: float
    total_volume_uL: float


def elisa_coat_concentration(
    target_ug_ml: float,
    num_wells: int,
    stock_conc_mg_ml: float,
    volume_per_well_ul: float = 100.0,
) -> CoatResult:
    """Розрахувати коатинг ELISA планшета антигеном.

    Типова концентрація коатингу: 1-10 µg/мл у carbonate/bicarbonate
    буфері pH 9.6 (Danilov 2015). На лунку 100 мкл → 0.1-1 µg/лунка.
    Інкубація: 4°C ніч або 37°C 2 год. Розрахунок:
        per_well_ug = target × V_per_well / 1000
        total_ug = per_well × num_wells
        V_stock = total_ug / stock_conc (× запас 10%)

    Args:
        target_ug_ml: Бажана концентрація коатингу (µg/мл, 1-10 типово).
        num_wells: К-сть лунок (1-96, кратне 8 зручно).
        stock_conc_mg_ml: Концентрація stock антигену (мг/мл, > 0).
        volume_per_well_ul: Об'єм на лунку (мкл, default 100).

    Returns:
        CoatResult з per_well_ug, total_ug, stock_uL, buffer_uL.

    Raises:
        InvalidParameterError: значення ≤ 0, num_wells < 1.
    """
    if target_ug_ml <= 0:
        raise InvalidParameterError("target_ug_ml має бути > 0")
    if num_wells < 1:
        raise InvalidParameterError("num_wells має бути ≥ 1")
    if stock_conc_mg_ml <= 0:
        raise InvalidParameterError("stock_conc_mg_ml має бути > 0")
    if volume_per_well_ul <= 0:
        raise InvalidParameterError("volume_per_well_ul має бути > 0")

    per_well_ug = target_ug_ml * volume_per_well_ul / 1000.0  # µg
    total_ug = per_well_ug * num_wells
    # total volume + 10% запас
    total_volume_uL = volume_per_well_ul * num_wells * 1.1
    # stock_conc у мг/мл = µg/µL; V_stock = total_ug / (µg/µL)
    stock_uL = total_ug / stock_conc_mg_ml  # бо 1 мг/мл = 1 µg/µL
    buffer_uL = total_volume_uL - stock_uL

    if buffer_uL < 0:
        raise InvalidParameterError(
            f"stock_conc ({stock_conc_mg_ml} мг/мл) занадто низька — "
            f"потрібно {stock_uL:.1f} µL stock > загального об'єму "
            f"({total_volume_uL:.1f} µL)"
        )

    return CoatResult(
        per_well_ug=per_well_ug,
        total_ug=total_ug,
        stock_uL=stock_uL,
        buffer_uL=buffer_uL,
        total_volume_uL=total_volume_uL,
    )


# ---------- розведення антитіл ----------


@dataclass(frozen=True)
class AntibodyDilutionResult:
    """Результат розведення антитіла.

    stock_uL — об'єм концентрованого антитіла. diluent_uL — об'єм буферу.
    final_conc_ng_ml — фінальна концентрація (нг/мл). needs_intermediate
    — True, якщо пряме розведення дає < 1 мкл stock (потрібне проміжне).
    """

    stock_uL: float
    diluent_uL: float
    final_conc_ng_ml: float
    needs_intermediate: bool
    note: str


def antibody_dilution(
    stock_conc_mg_ml: float,
    dilution_factor: int,
    assay_volume_ul: float,
) -> AntibodyDilutionResult:
    """Розрахувати розведення первинного/вторинного антитіла.

    Типові розведення: primary 1:1000, secondary 1:5000-1:20000.
    V_stock = assay_volume / dilution_factor; решта — diluent (PBS+BSA).
    Якщо V_stock < 1 мкл — рекомендує проміжне розведення (серійне,
    щоб уникнути помилки піпетування 0.5 мкл).

    Args:
        stock_conc_mg_ml: Концентрація stock антитіла (мг/мл).
        dilution_factor: Коефіцієнт розведення (100..100000).
        assay_volume_ul: Загальний об'єм розчину (мкл).

    Returns:
        AntibodyDilutionResult з stock_uL, diluent_uL, final_conc.

    Raises:
        InvalidParameterError: значення ≤ 0.
    """
    if stock_conc_mg_ml <= 0:
        raise InvalidParameterError("stock_conc_mg_ml має бути > 0")
    if dilution_factor < 1:
        raise InvalidParameterError("dilution_factor має бути ≥ 1")
    if assay_volume_ul <= 0:
        raise InvalidParameterError("assay_volume_ul має бути > 0")

    stock_uL = assay_volume_ul / dilution_factor
    diluent_uL = assay_volume_ul - stock_uL
    # final_conc: мг/мл → нг/мл = × 1e6; /dilution
    final_conc_ng_ml = stock_conc_mg_ml * 1e6 / dilution_factor

    if stock_uL < 1.0:
        # Проміжне розведення: спочатку 1:100, потім із нього
        intermediate = 100
        intermediate_stock = assay_volume_ul / (dilution_factor / intermediate)
        note = (
            f"V_stock={stock_uL:.3f} µL < 1 µL — рекомендую проміжне "
            f"розведення 1:{intermediate} (V={intermediate_stock:.2f} µL), "
            f"потім із нього кінцеве"
        )
        return AntibodyDilutionResult(
            stock_uL=stock_uL,
            diluent_uL=diluent_uL,
            final_conc_ng_ml=final_conc_ng_ml,
            needs_intermediate=True,
            note=note,
        )

    return AntibodyDilutionResult(
        stock_uL=stock_uL,
        diluent_uL=diluent_uL,
        final_conc_ng_ml=final_conc_ng_ml,
        needs_intermediate=False,
        note=f"final conc = {final_conc_ng_ml:.1f} нг/мл",
    )


# ---------- блокуючий буфер ----------


@dataclass(frozen=True)
class BlockerRecipe:
    """Рецепт блокуючого буферу для ELISA/Western blot.

    blocker_g — маса блокатора (BSA або skim milk). buffer_mL — об'єм
    буферу (PBS або TBST). pct — фінальний % блокатора.
    """

    blocker_type: str
    pct: float
    blocker_g: float
    buffer_mL: float
    note: str


def elisa_blocker_recipe(
    blocker_type: str,
    pct: float,
    volume_ml: float,
) -> BlockerRecipe:
    """Скласти блокуючий буфер для ELISA/Western blot.

    Типові концентрації: 1-5% BSA або 3-5% skim milk у PBS/TBST.
    Вибір блокатора:
      - skim milk — дешевший, універсальний, але містить casein
        (фосфоепітопи → НЕ для antiphospho антитіл!);
      - BSA — дорожчий, але нейтральний для фосфо-епітопів;
      - 5% BSA для Western blot, 1-3% для ELISA.

    Args:
        blocker_type: "BSA" або "skim_milk".
        pct: Відсоток блокатора (1-5 типово).
        volume_ml: Загальний об'єм буферу (мл).

    Returns:
        BlockerRecipe з blocker_g, buffer_mL, note.

    Raises:
        InvalidParameterError: невідомий тип, pct ≤ 0, volume ≤ 0.
    """
    bt = blocker_type.lower().replace(" ", "_")
    if bt not in ("bsa", "skim_milk", "milk"):
        raise InvalidParameterError("blocker_type має бути 'BSA' або 'skim_milk'")
    if pct <= 0:
        raise InvalidParameterError("pct має бути > 0")
    if volume_ml <= 0:
        raise InvalidParameterError("volume_ml має бути > 0")

    blocker_g = pct * volume_ml / 100.0
    if bt == "bsa":
        note = "BSA: нейтральний для фосфо-епітопів; 5% для WB, 1-3% ELISA"
    else:
        note = "skim milk: дешевший, але містить casein — НЕ для antiphospho антитіл"

    return BlockerRecipe(
        blocker_type=blocker_type,
        pct=pct,
        blocker_g=blocker_g,
        buffer_mL=volume_ml,
        note=note,
    )
