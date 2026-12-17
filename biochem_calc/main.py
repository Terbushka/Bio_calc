"""CLI інтерфейс для біохімічного калькулятора.

Запуск (v0.6+):
    biochem-calc <command> [options] [--json]     # entry point
    python -m biochem_calc <command> [options]    # модульний виклик

v0.8: додано команди `oligo` (MW + µМ↔нг/µл) та `anneal` (T_a),
а в `nucleic` — прапорець `--nn` для nearest-neighbor Tm (SantaLucia
2004) та `--formamide` для поправки на формамід.

v0.5: кожна команда спершу обчислює звичайний словник результатів
(compute_*), а потім він рендериться — для людини (render_*, rich-таблиця
для серійного розведення) або для машини (--json). Поділ "обчислення
від подання" — той самий принцип, що й у purity_ratio/interpret: числа
стабільні, формат — справа рендера.

Аргументи концентрацій та об'ємів приймають одиниці: "10 uM",
"100 ng/ul", "1 ml", "500 ml". Голе число трактується в усталених
одиницях команди (див. --help): молярність -> M, об'єми серійного
розведення -> ul, буфер -> M та L, розведення -> безрозмірні
("одиниці ті самі, що на вході", як і в v0.1).
"""

import argparse
import json
import math
import sys
from typing import Any

from rich.console import Console
from rich.table import Table

from biochem_calc.assays import (
    antibody_dilution,
    elisa_blocker_recipe,
    elisa_coat_concentration,
)
from biochem_calc.cell_culture import (
    cells_to_seed,
    count_cells_hemocytometer,
    culture_area,
    doubling_time,
    fraction_infected,
    freeze_recipe,
    growth_rate,
    moi_calc,
    seeding_density,
)
from biochem_calc.electrophoresis import (
    gel_percentage_for_range,
    laemmli_sample_buffer,
    sample_volume_for_load,
    sds_page_recipe,
)
from biochem_calc.exceptions import BioChemError, InvalidParameterError
from biochem_calc.kinetics import (
    arrhenius_activation_energy,
    catalytic_efficiency,
    cheng_prusoff_ic50_to_ki,
    classify_inhibition,
    competitive_inhibition_ki,
    eadie_hofstee,
    eyring_transition_state,
    fit_michaelis_menten,
    hanes_woolf,
    hill_equation_fit,
    inhibition_apparent,
    lineweaver_burk,
    michaelis_menten,
    noncompetitive_inhibition_ki,
    uncompetitive_inhibition_ki,
)
from biochem_calc.kinetics import (
    kcat as kcat_func,
)
from biochem_calc.nucleic_acids import (
    calc_annealing_temp,
    calc_na_conc_od260,
    calc_tm_basic,
    calc_tm_nearest_neighbor,
    calc_tm_salt_corrected,
    calc_tm_wallace,
    calc_tm_with_formamide,
    gc_content,
    interpret_a260_a280,
    oligo_mass_to_molarity,
    oligo_molarity_to_mass,
    oligo_mw,
    purity_ratio_a260_a280,
    reverse_complement,
)
from biochem_calc.pcr import (
    ct_to_concentration,
    delta_delta_ct,
    pcr_mastermix,
    primer_dilution,
)
from biochem_calc.proteins import (
    bca_conc_from_od562,
    bca_standard_curve,
    bradford_conc_from_od595,
    bradford_standard_curve,
    calc_protein_conc_a205,
    calc_protein_conc_a280,
    calc_protein_conc_a280_a260,
    extinction_coeff_280,
    interpret_protein_purity,
    isoelectric_point,
    net_charge,
    protein_purity_ratio,
)
from biochem_calc.solutions import (
    buffer_capacity,
    buffer_pka,
    buffer_recipe,
    dilution_c1v1,
    get_standard_buffer,
    henderson_hasselbalch,
    ionic_strength,
    molarity_to_pct_wv,
    normality,
    osmolarity,
    pct_wv_to_molarity,
    percent_vv,
    percent_wv,
    percent_ww,
    ppm_to_molarity,
    serial_dilution,
    specific_activity,
)
from biochem_calc.stats import (
    basic_stats,
    coefficient_of_variation,
    dixon_q_test,
    four_pl_fit,
    grubbs_test,
    linear_regression,
    lod_loq,
    propagate_error,
    shapiro_wilk,
)
from biochem_calc.units import (
    mass_conc_to_ng_ul,
    molarity_to_mass_conc,
    parse_quantity,
    ureg,
)

CONSOLE = Console()


# ---------- форматування для звітів ----------


def _round(x: float, nd: int = 4) -> float:
    """Округлення до nd значущих цифр: прибирає шум 22.500000000000004.

    round() за десятковими знаками не підходить: 5e-6 M округлився б
    до 0.0, а значущі цифри зберігають порядок величини.
    """
    x = float(x)
    if x == 0:
        return 0.0
    digits = nd - int(math.floor(math.log10(abs(x)))) - 1
    return round(x, digits)


def _unit_str(q):
    """Одиниці Quantity як рядок для JSON; None для безрозмірних чисел."""
    return None if q.dimensionless else str(q.units)


def _fmt(value: float, unit) -> str:
    return f"{value:g}" if unit is None else f"{value:g} {_compact(unit)}"


def _compact(unit_str):
    """Компактний символ одиниць для людини: "micromolar" -> "µM".

    JSON лишає довгі назви (однозначно для машин), термінал — символи,
    як на коробці піпеткових типів.
    """
    return None if unit_str is None else format(ureg(unit_str).units, "~")


# ---------- compute: обчислення, повертають словники ----------


def compute_units(args) -> dict:
    molarity_q = parse_quantity(args.molarity, default_unit="M", expect="molarity")
    mass_q = molarity_to_mass_conc(molarity_q.to("M").magnitude, args.mw)
    ug_ml = mass_q.to(ureg.microgram / ureg.milliliter)
    ng_ul = mass_conc_to_ng_ul(ug_ml.magnitude)
    return {
        "command": "units",
        "molarity_M": _round(molarity_q.to("M").magnitude),
        "mw_g_mol": args.mw,
        "mass_conc_ug_ml": _round(ug_ml.magnitude),
        "mass_conc_ng_ul": _round(ng_ul.magnitude),
    }


def compute_dilution(args) -> dict:
    c1_q = parse_quantity(args.c1)
    c2_q = parse_quantity(args.c2)
    v2_q = parse_quantity(args.v2)
    # Змішувати голі числа з одиницями можна, але гола концентрація
    # успадковує одиниці іншої: "10 uM --c2 1" очевидно означає 1 uM.
    if c1_q.dimensionless and not c2_q.dimensionless:
        c1_q = ureg.Quantity(c1_q.magnitude, c2_q.units)
    elif c2_q.dimensionless and not c1_q.dimensionless:
        c2_q = ureg.Quantity(c2_q.magnitude, c1_q.units)
    # dilution_c1v1 працює з числами; конверсію масштабу (mM -> uM)
    # робить pint до виклику, а не всередині формули.
    c2_in_c1 = c2_q.to(c1_q.units).magnitude
    v1 = dilution_c1v1(c1_q.magnitude, c2_in_c1, v2_q.magnitude)
    return {
        "command": "dilution",
        "c1": _round(c1_q.magnitude),
        "c1_unit": _unit_str(c1_q),
        "c2": _round(c2_q.magnitude),
        "c2_unit": _unit_str(c2_q),
        "v1": _round(v1),
        "v1_unit": _unit_str(v2_q),
        "v2": _round(v2_q.magnitude),
        "solvent": _round(v2_q.magnitude - v1),
        "solvent_unit": _unit_str(v2_q),
    }


def compute_serial(args) -> dict:
    start_q = parse_quantity(args.start)
    volume_q = parse_quantity(args.volume, default_unit="ul")
    series = serial_dilution(
        start_q.magnitude, args.ratio, args.steps, volume_q.magnitude
    )
    return {
        "command": "serial",
        "start": _round(start_q.magnitude),
        "concentration_unit": _unit_str(start_q),
        "volume_unit": _unit_str(volume_q),
        "tubes": [
            {
                "tube": t.tube,
                "concentration": _round(t.concentration),
                "transfer_volume": _round(t.transfer_volume),
                "buffer_volume": _round(t.buffer_volume),
            }
            for t in series
        ],
    }


def compute_buffer(args) -> dict[str, Any]:
    c_total_q = parse_quantity(args.c_total, default_unit="M")
    v_total_q = parse_quantity(args.v_total, default_unit="L")
    c_m = c_total_q.to("M").magnitude
    v_l = v_total_q.to("L").magnitude
    v_base, v_acid = henderson_hasselbalch(args.ph, args.pka, c_m, v_l)
    result: dict[str, Any] = {
        "command": "buffer",
        "ph": args.ph,
        "pka": args.pka,
        "c_total_M": _round(c_m),
        "v_total_L": _round(v_l),
        "volume_base_ml": _round(v_base * 1000.0),
        "volume_acid_ml": _round(v_acid * 1000.0),
        "mass_acid_g": None,
        "mass_base_g": None,
    }
    if args.mw_acid and args.mw_base:
        recipe = buffer_recipe(args.ph, args.pka, c_m, v_l, args.mw_acid, args.mw_base)
        result["mass_acid_g"] = _round(recipe.mass_acid_g)
        result["mass_base_g"] = _round(recipe.mass_base_g)
    return result


def compute_buffer_recipe(args) -> dict[str, Any]:
    """v0.9: готовий рецепт стандартного буфера (PBS/TAE/TBE/TE/LB/SSC)."""
    recipe = get_standard_buffer(args.name, args.volume_l)
    return {
        "command": "buffer-recipe",
        "name": recipe.name,
        "target_pH": recipe.target_pH,
        "volume_L": _round(recipe.scale_factor),
        "components_per_L": recipe.components,
        "scaled_masses_g": {k: _round(v) for k, v in recipe.scaled_masses.items()},
    }


def compute_capacity(args) -> dict[str, Any]:
    """v0.9: буферна ємність за Van Slyke (β = 2.303·C·Ka·H/(Ka+H)²)."""
    pka = args.pka if args.pka is not None else buffer_pka(args.buffer)
    b = buffer_capacity(args.ph, pka, args.c_total)
    return {
        "command": "capacity",
        "buffer": args.buffer,
        "ph": args.ph,
        "pka": _round(pka),
        "c_total_M": _round(args.c_total),
        "beta": _round(b.beta, 6),
        "rating": b.rating,
    }


def compute_ionic(args) -> dict[str, Any]:
    """v0.9: іонна сила I = 0.5·Σ c_i·z_i².

    Args передаються як повторювані --ion "Na+:0.137".
    """
    if not args.ions:
        raise InvalidParameterError(
            "Потрібен принаймні один --ion 'формула:концентрація_М'"
        )
    conc: dict[str, float] = {}
    for spec in args.ions:
        try:
            ion, c_str = spec.split(":")
            conc[ion] = float(c_str)
        except (ValueError, AttributeError) as e:
            raise InvalidParameterError(
                f"Очікував формат 'Na+:0.137', отримав {spec!r}"
            ) from e
    return {
        "command": "ionic",
        "ions": conc,
        "ionic_strength_M": _round(ionic_strength(conc), 6),
    }


def compute_osm(args) -> dict[str, Any]:
    """v0.9: осмолярність Osm/L = Σ c_i · n_i."""
    if not args.solutes:
        raise InvalidParameterError(
            "Потрібен принаймні один --solute 'речовина:концентрація_М:частинок'"
        )
    sols: dict[str, tuple[float, int]] = {}
    for spec in args.solutes:
        parts = spec.split(":")
        if len(parts) != 3:
            raise InvalidParameterError(f"Очікував 'NaCl:0.154:2', отримав {spec!r}")
        try:
            sols[parts[0]] = (float(parts[1]), int(parts[2]))
        except ValueError as e:
            raise InvalidParameterError(f"Нечислове значення у {spec!r}") from e
    return {
        "command": "osm",
        "solutes": {k: list(v) for k, v in sols.items()},
        "osmolarity_mOsm_L": _round(osmolarity(sols), 4),
    }


def compute_normality(args) -> dict[str, Any]:
    """v0.9: нормальна концентрація N = M · n_eq."""
    n = normality(args.molarity, args.equivalents)
    return {
        "command": "normality",
        "molarity_M": _round(args.molarity),
        "equivalents": args.equivalents,
        "normality_N": _round(n),
    }


def compute_percent(args) -> dict[str, Any]:
    """v0.9: % розчину (w/v, v/v або w/w)."""
    result: dict[str, Any] = {
        "command": "percent",
        "kind": args.kind,
        "mass": args.mass,
        "volume": args.volume,
    }
    if args.kind == "wv":
        result["percent"] = _round(percent_wv(args.mass, args.volume))
    elif args.kind == "vv":
        result["percent"] = _round(percent_vv(args.mass, args.volume))
    else:  # ww
        result["percent"] = _round(percent_ww(args.mass, args.volume))
    return result


def compute_nucleic(args) -> dict[str, Any]:
    result: dict[str, Any] = {"command": "nucleic"}
    if args.od260:
        conc = calc_na_conc_od260(args.od260, args.na_type)
        result.update(na_type=args.na_type, od260=args.od260, conc_ug_ml=_round(conc))
    if args.a280:
        if not args.od260:
            raise InvalidParameterError(
                "Для чистоти A260/A280 потрібні і --od260, і --a280"
            )
        ratio = purity_ratio_a260_a280(args.od260, args.a280)
        prep = "RNA" if args.na_type == "RNA" else "DNA"
        result.update(
            a260_a280=_round(ratio), purity_verdict=interpret_a260_a280(ratio, prep)
        )
    if args.seq:
        result.update(
            sequence=args.seq,
            gc_percent=_round(gc_content(args.seq)),
            reverse_complement=reverse_complement(args.seq),
        )
        # v0.8: --nn перемикає на nearest-neighbor модель SantaLucia
        # (точніша за Wallace/basic, бо враховує стопки dinucleotide).
        if args.nn:
            if args.formamide:
                nn = calc_tm_with_formamide(
                    args.seq,
                    oligo_conc_m=args.oligo_conc,
                    na_conc_m=args.na_mm / 1000.0,
                    formamide_percent=args.formamide,
                )
                result.update(
                    tm_model="nearest-neighbor + formamide",
                    tm_c=_round(nn.tm_c),
                    delta_h=_round(nn.delta_h, 2),
                    delta_s=_round(nn.delta_s, 2),
                    formamide_percent=args.formamide,
                    self_complementary=nn.self_complementary,
                )
            else:
                nn = calc_tm_nearest_neighbor(
                    args.seq,
                    oligo_conc_m=args.oligo_conc,
                    na_conc_m=args.na_mm / 1000.0,
                )
                result.update(
                    tm_model="nearest-neighbor (SantaLucia 2004)",
                    tm_c=_round(nn.tm_c),
                    delta_h=_round(nn.delta_h, 2),
                    delta_s=_round(nn.delta_s, 2),
                    oligo_conc_nm=_round(nn.oligo_conc_m * 1e9),
                    self_complementary=nn.self_complementary,
                )
        else:
            # v0.1-0.7: проста Wallace/basic-апроксимація.
            tm = (
                calc_tm_wallace(args.seq)
                if len(args.seq) <= 14
                else calc_tm_basic(args.seq)
            )
            result.update(tm_model="wallace/basic", tm_c=_round(tm))
        if args.na_mm != 50.0 and not args.nn:
            tm_salt = calc_tm_salt_corrected(args.seq, args.na_mm / 1000.0)
            result.update(na_mm=args.na_mm, tm_salt_c=_round(tm_salt))
    return result


def compute_protein(args) -> dict[str, Any]:
    # Конкретні "неповні пари" повідомляють точніше за загальне "нічого
    # не задано", тому перевіряються першими: специфічне -> загальне.
    if args.a260 and not args.a280:
        raise InvalidParameterError("Для чистоти A260/A280 потрібні і --a260, і --a280")
    if args.a280 and not args.seq and not args.a260:
        raise InvalidParameterError(
            "A280 без --seq не дає концентрації (ε280 рахується за Пейсом); "
            "додайте --seq або пару --a260/--a280 для чистоти"
        )
    if not (args.seq or args.a205 or (args.a260 and args.a280)):
        raise InvalidParameterError(
            "Потрібна хоча б одна група аргументів: --seq [+ --a280], "
            "--a205 або --a260 разом з --a280"
        )
    result: dict[str, Any] = {"command": "protein"}
    if args.seq:
        ec = extinction_coeff_280(args.seq, args.disulfides)
        result.update(
            sequence=args.seq,
            mw_da=_round(ec.mw, 6),
            n_trp=ec.n_trp,
            n_tyr=ec.n_tyr,
            n_cys=ec.n_cys,
            n_cystine=ec.n_cystine,
            eps280_molar=_round(ec.eps_molar, 6),
            eps280_mass=_round(ec.eps_mass, 6),
            pi=_round(isoelectric_point(args.seq)),
            net_charge_ph7=_round(net_charge(args.seq, 7.0), 3),
        )
        if args.a280:
            conc_m = calc_protein_conc_a280(args.a280, ec.eps_molar, args.path)
            # c[M] * MW[г/моль] = г/л = мг/мл — концентрація в лабораторних одиницях
            result.update(
                a280=args.a280,
                conc_molar=_round(conc_m),
                conc_mg_ml=_round(conc_m * ec.mw),
            )
    if args.a260 and args.a280:
        ratio = protein_purity_ratio(args.a260, args.a280)
        result.update(
            a260=args.a260,
            a260_a280=_round(ratio),
            purity_verdict=interpret_protein_purity(ratio),
            conc_wc_mg_ml=_round(
                calc_protein_conc_a280_a260(args.a280, args.a260, args.path)
            ),
        )
    if args.a205:
        result.update(
            a205=args.a205,
            conc205_mg_ml=_round(calc_protein_conc_a205(args.a205, args.path)),
        )
    return result


def compute_oligo(args) -> dict[str, Any]:
    """v0.8: MW олігонуклеотиду + перерахунок µМ <-> нг/µл.

    Типова лабораторна задача при ресуспендуванні синтезованого праймера:
    синтезатор дає масу (нг), протокол хоче концентрацію (µМ), або навпаки.
    Залежно від того, який --mass чи --um задано, рахуємо відповідний напрямок.
    """
    mw = oligo_mw(args.seq)
    result: dict[str, Any] = {
        "command": "oligo",
        "sequence": args.seq,
        "length_nt": len(args.seq),
        "mw_da": _round(mw, 4),
    }
    if args.um is not None:
        mass = oligo_molarity_to_mass(args.seq, args.um)
        result.update(
            molarity_um=_round(args.um),
            mass_conc_ng_ul=_round(mass, 4),
        )
    if args.ng_ul is not None:
        molarity = oligo_mass_to_molarity(args.seq, args.ng_ul)
        result.update(
            mass_conc_ng_ul=_round(args.ng_ul),
            molarity_um=_round(molarity, 4),
        )
    return result


def compute_anneal(args) -> dict[str, Any]:
    """v0.8: оптимальна температура відпалу праймера (T_a).

    method='rychlik' потребує --product-seq; якщо його немає, автоматично
    переходимо на 'simple' (Tm-5) і повідомляємо про це у verdict.
    """
    method = args.method
    if method == "rychlik" and not args.product_seq:
        # Авто-fallback: Rychlik без продукту неможливий, simple — практикабельний.
        method = "simple"
        fallback = True
    else:
        fallback = False
    ta = calc_annealing_temp(
        args.primer_seq,
        args.product_seq,
        oligo_conc_m=args.oligo_conc,
        na_conc_m=args.na_mm / 1000.0,
        method=method,
    )
    return {
        "command": "anneal",
        "primer_seq": args.primer_seq,
        "product_seq": args.product_seq,
        "method": method,
        "method_requested": args.method,
        "fallback_to_simple": fallback,
        "oligo_conc_nm": _round(args.oligo_conc * 1e9),
        "na_mm": args.na_mm,
        "annealing_temp_c": _round(ta),
    }


# ---------- v0.10: stats & QC ----------


def compute_stats(args) -> dict[str, Any]:
    """v0.10: базова статистика (mean/SD/SEM) + лінійна регресія (МНК)."""
    data = [float(v) for v in args.data]
    result: dict[str, Any] = {"command": "stats", "data": data}
    if args.x and args.y:
        x = [float(v) for v in args.x]
        y = [float(v) for v in args.y]
        reg = linear_regression(x, y)
        result["regression"] = reg
    else:
        bs = basic_stats(data)
        result.update(bs)
    return result


def compute_4pl(args) -> dict[str, Any]:
    """v0.10: 4-параметрична логістична регресія (ELISA/RIA калібрування)."""
    x = [float(v) for v in args.x]
    y = [float(v) for v in args.y]
    p0 = None
    if args.p0:
        parts = [float(v) for v in args.p0.split(",")]
        if len(parts) != 4:
            raise InvalidParameterError("--p0 має бути 'A,B,C,D'")
        p0 = (parts[0], parts[1], parts[2], parts[3])
    r = four_pl_fit(x, y, p0=p0)
    return {
        "command": "4pl",
        "n_points": len(x),
        "A_min": _round(r.a_min, 6),
        "B_slope": _round(r.b_slope, 6),
        "C_ec50": _round(r.c_ec50, 6),
        "D_max": _round(r.d_max, 6),
        "r_squared": _round(r.r_squared, 6),
    }


def compute_lod_loq(args) -> dict[str, Any]:
    """v0.10: межа виявлення та кількісного визначення (ICH Q2(R1))."""
    r = lod_loq(args.slope, args.sd_blank, args.lod_factor, args.loq_factor)
    return {
        "command": "lod-loq",
        "slope": _round(args.slope),
        "sd_blank": _round(args.sd_blank),
        "lod_factor": args.lod_factor,
        "loq_factor": args.loq_factor,
        "lod": _round(r["lod"], 6),
        "loq": _round(r["loq"], 6),
    }


def compute_cv(args) -> dict[str, Any]:
    """v0.10: коефіцієнт варіації CV% з рейтингом FDA."""
    data = [float(v) for v in args.data]
    r = coefficient_of_variation(data)
    return {
        "command": "cv",
        "n": len(data),
        "mean": _round(r["mean"]),
        "sd": _round(r["sd"]),
        "cv_percent": _round(r["cv_percent"], 4),
        "rating": r["rating"],
    }


def compute_grubbs(args) -> dict[str, Any]:
    """v0.10: критерій Граббса для виявлення викидів."""
    data = [float(v) for v in args.data]
    r = grubbs_test(data, alpha=args.alpha)
    return {
        "command": "grubbs",
        "n": len(data),
        "alpha": args.alpha,
        "suspect_value": _round(r.value),
        "G_statistic": _round(r.statistic, 6),
        "G_critical": _round(r.critical, 4),
        "is_outlier": r.is_outlier,
    }


def compute_dixon(args) -> dict[str, Any]:
    """v0.10: Q-критерій Діксона для малих вибірок."""
    data = [float(v) for v in args.data]
    r = dixon_q_test(data)
    return {
        "command": "dixon",
        "n": len(data),
        "suspect_value": _round(r.value),
        "Q_statistic": _round(r.statistic, 6),
        "Q_critical": _round(r.critical, 4),
        "is_outlier": r.is_outlier,
    }


def compute_propagation(args) -> dict[str, Any]:
    """v0.10: поширення похибки за Gaussian-наближенням."""
    values: dict[str, float] = {}
    uncertainties: dict[str, float] = {}
    for pair in args.vars:
        # формат "x:2.0:0.1" — ім'я, значення, невизначеність
        parts = pair.split(":")
        if len(parts) != 3:
            raise InvalidParameterError(
                f"--var має бути 'name:value:uncertainty', отримав {pair!r}"
            )
        values[parts[0]] = float(parts[1])
        uncertainties[parts[0]] = float(parts[2])
    r = propagate_error(values, uncertainties, args.formula)
    return {
        "command": "propagation",
        "formula": args.formula,
        "values": values,
        "uncertainties": uncertainties,
        "result": _round(r["value"], 6),
        "result_uncertainty": _round(r["uncertainty"], 6),
    }


def compute_normality_test(args) -> dict[str, Any]:
    """v0.10: тест Шапіро-Вілком на нормальність."""
    data = [float(v) for v in args.data]
    r = shapiro_wilk(data)
    return {
        "command": "normality-test",
        "n": len(data),
        "W": _round(r["w"], 6),
        "p_value": _round(r["p_value"], 6),
        "is_normal": r["is_normal"],
    }


# ---------- v0.11: кінетика ферментів ----------


def compute_kinetics(args) -> dict[str, Any]:
    """v0.11: Michaelis-Menten — пряме рівняння або нелінійний fit."""
    s = [float(v) for v in args.substrate]
    if args.vmax is not None and args.km is not None:
        # Пряме рівняння: передбачити v за відомими Vmax/Km
        v = michaelis_menten(s, args.vmax, args.km)
        if isinstance(v, float):
            v = [v]
        return {
            "command": "kinetics",
            "mode": "predict",
            "vmax": _round(args.vmax),
            "km": _round(args.km),
            "substrate": s,
            "rate": [round(x, 6) for x in v],
        }
    # Fit: відновити Vmax/Km з v(S)
    if not args.rate:
        raise InvalidParameterError(
            "Без --vmax/--km потрібні --rate для fit MM-параметрів"
        )
    v = [float(x) for x in args.rate]
    p0 = None
    if args.p0:
        parts = [float(x) for x in args.p0.split(",")]
        if len(parts) != 2:
            raise InvalidParameterError("--p0 має бути 'Vmax,Km'")
        p0 = (parts[0], parts[1])
    r = fit_michaelis_menten(s, v, p0=p0)
    return {
        "command": "kinetics",
        "mode": "fit",
        "n_points": len(s),
        "vmax": _round(r.vmax, 6),
        "km": _round(r.km, 6),
        "vmax_std": _round(r.vmax_std, 6),
        "km_std": _round(r.km_std, 6),
        "r_squared": _round(r.r_squared, 6),
    }


def compute_lb_plot(args) -> dict[str, Any]:
    """v0.11: Lineweaver-Burk / Eadie-Hofstee / Hanes-Woolf — лінеаризація."""
    s = [float(v) for v in args.substrate]
    v = [float(x) for x in args.rate]
    method = args.method
    if method == "lineweaver-burk":
        r = lineweaver_burk(s, v)
        label_x, label_y = "1/[S]", "1/v"
        label_slope, label_int = "Km/Vmax", "1/Vmax"
    elif method == "eadie-hofstee":
        r = eadie_hofstee(s, v)
        label_x, label_y = "v/[S]", "v"
        label_slope, label_int = "-Km", "Vmax"
    elif method == "hanes-woolf":
        r = hanes_woolf(s, v)
        label_x, label_y = "[S]", "[S]/v"
        label_slope, label_int = "1/Vmax", "Km/Vmax"
    else:  # pragma: no cover
        raise InvalidParameterError(f"Невідомий метод: {method}")
    return {
        "command": "lb-plot",
        "method": method,
        "n_points": len(s),
        "x_label": label_x,
        "y_label": label_y,
        "x": [round(x, 6) for x in r.x],
        "y": [round(y, 6) for y in r.y],
        "slope": _round(r.slope, 6),
        "intercept": _round(r.intercept, 6),
        "slope_meaning": label_slope,
        "intercept_meaning": label_int,
        "r_squared": _round(r.r_squared, 6),
    }


def compute_kcat(args) -> dict[str, Any]:
    """v0.11: оборотне число kcat = Vmax/[E] та каталітична ефективність."""
    kc = kcat_func(args.vmax, args.enzyme_conc)
    result: dict[str, Any] = {
        "command": "kcat",
        "vmax": _round(args.vmax),
        "enzyme_conc": _round(args.enzyme_conc),
        "kcat": _round(kc, 6),
    }
    if args.km is not None:
        eff = catalytic_efficiency(kc, args.km)
        result["km"] = _round(args.km)
        result["catalytic_efficiency"] = _round(eff, 6)
        result["is_perfect"] = eff >= 1e8
    return result


def compute_inhibition(args) -> dict[str, Any]:
    """v0.11: уявні Vmax/Km за інгібітора або класифікація типу."""
    if args.classify:
        d = classify_inhibition(
            vmax=args.vmax,
            km=args.km,
            vmax_app=args.vmax_app,
            km_app=args.km_app,
            tolerance=args.tolerance,
        )
        return {
            "command": "inhibition",
            "mode": "classify",
            "vmax": _round(args.vmax),
            "km": _round(args.km),
            "vmax_app": _round(args.vmax_app),
            "km_app": _round(args.km_app),
            "vmax_ratio": _round(d.vmax_ratio, 4),
            "km_ratio": _round(d.km_ratio, 4),
            "type": d.type,
            "rationale": d.rationale,
        }
    # Розрахунок уявних параметрів за типом
    r = inhibition_apparent(
        vmax=args.vmax,
        km=args.km,
        inhibitor=args.inhibitor,
        ki=args.ki,
        inhibition_type=args.inhibition_type,
        alpha=args.alpha,
    )
    return {
        "command": "inhibition",
        "mode": "apparent",
        "vmax": _round(args.vmax),
        "km": _round(args.km),
        "inhibitor": _round(args.inhibitor),
        "ki": _round(args.ki),
        "inhibition_type": args.inhibition_type,
        "vmax_app": _round(r.vmax_app, 6),
        "km_app": _round(r.km_app, 6),
        "factor_vmax": _round(r.factor_vmax, 6),
        "factor_km": _round(r.factor_km, 6),
    }


def compute_arrhenius(args) -> dict[str, Any]:
    """v0.11: енергія активації Ea за Arrhenius або Eyring ΔH/ΔS."""
    t = [float(x) for x in args.temps]
    k = [float(x) for x in args.rates]
    if args.method == "arrhenius":
        r = arrhenius_activation_energy(t, k)
        return {
            "command": "arrhenius",
            "method": "arrhenius",
            "n_points": len(t),
            "ea_j": _round(r["ea_j"], 4),
            "ea_kj": _round(r["ea_kj"], 4),
            "ln_a": _round(r["ln_a"], 4),
            "r_squared": _round(r["r_squared"], 6),
        }
    # eyring
    r = eyring_transition_state(t, k)
    return {
        "command": "arrhenius",
        "method": "eyring",
        "n_points": len(t),
        "dh_j": _round(r["dh_j"], 4),
        "dh_kj": _round(r["dh_kj"], 4),
        "ds_j": _round(r["ds_j"], 4),
        "dg_j_298": _round(r["dg_j_298"], 4),
        "r_squared": _round(r["r_squared"], 6),
    }


# ---------- v0.14: fit Ki, Cheng-Prusoff, Hill ----------


def compute_ki_fit(args) -> dict[str, Any]:
    """v0.14: глобальний fit Ki за даними v(S) при кількох [I]."""
    s = [float(x) for x in args.substrates]
    v = [float(x) for x in args.velocities]
    inh = [float(x) for x in args.inhibitors]
    itype = args.inhibition_type

    if itype == "competitive":
        r = competitive_inhibition_ki(s, v, inh)
    elif itype == "noncompetitive":
        r = noncompetitive_inhibition_ki(s, v, inh)
    elif itype == "uncompetitive":
        r = uncompetitive_inhibition_ki(s, v, inh)
    else:  # pragma: no cover  (захист від тайпінгу)
        raise InvalidParameterError(
            "ki-fit підтримує лише competitive/noncompetitive/"
            f"uncompetitive, не {itype}"
        )

    result: dict[str, Any] = {
        "command": "ki-fit",
        "inhibition_type": itype,
        "n_points": len(s),
        "vmax": _round(r.vmax, 6),
        "km": _round(r.km, 6),
        "ki": _round(r.ki, 6),
        "vmax_std": _round(r.vmax_std, 6),
        "km_std": _round(r.km_std, 6),
        "ki_std": _round(r.ki_std, 6),
        "r_squared": _round(r.r_squared, 6),
    }
    if r.alpha is not None:
        result["alpha"] = _round(r.alpha, 6)
    return result


def compute_cheng_prusoff(args) -> dict[str, Any]:
    """v0.14: IC50 → Ki за Cheng-Prusoff."""
    r = cheng_prusoff_ic50_to_ki(
        ic50=args.ic50,
        substrate=args.substrate,
        km=args.km,
        inhibition_type=args.inhibition_type,
        ki_prime=args.ki_prime,
    )
    result: dict[str, Any] = {
        "command": "cheng-prusoff",
        "ic50": _round(args.ic50),
        "substrate": _round(args.substrate),
        "km": _round(args.km),
        "inhibition_type": args.inhibition_type,
        "ki": _round(r.ki, 6),
        "formula": r.formula,
    }
    if args.ki_prime is not None:
        result["ki_prime"] = _round(args.ki_prime)
    return result


def compute_hill(args) -> dict[str, Any]:
    """v0.14: нелінійний fit рівняння Хілла (кооперативна кінетика)."""
    s = [float(x) for x in args.substrates]
    v = [float(x) for x in args.velocities]
    r = hill_equation_fit(s, v)
    # Класифікація кооперативності за n
    if r.n > 1.10:
        coop = "позитивна (n > 1)"
    elif r.n < 0.90:
        coop = "негативна (n < 1)"
    else:
        coop = "некооперативна (n ≈ 1, MM-подібна)"
    return {
        "command": "hill",
        "n_points": len(s),
        "vmax": _round(r.vmax, 6),
        "k05": _round(r.k05, 6),
        "n": _round(r.n, 4),
        "vmax_std": _round(r.vmax_std, 6),
        "k05_std": _round(r.k05_std, 6),
        "n_std": _round(r.n_std, 4),
        "r_squared": _round(r.r_squared, 6),
        "cooperativity": coop,
    }


# ---------- v0.12: клітинна культура та PCR ----------


def compute_cell_count(args) -> dict[str, Any]:
    """v0.12: підрахунок клітин камерою Горяєва + життєздатність."""
    live = [int(x) for x in args.live]
    dead = [int(x) for x in args.dead]
    r = count_cells_hemocytometer(
        live_counts=live,
        dead_counts=dead,
        dilution=args.dilution,
        volume_ml=args.volume,
    )
    return {
        "command": "cell-count",
        "n_squares": len(live),
        "dilution": args.dilution,
        "density_live": _round(r.density_live, 2),
        "density_dead": _round(r.density_dead, 2),
        "density_total": _round(r.density_total, 2),
        "viability": _round(r.viability, 4),
        "viability_pct": _round(r.viability * 100, 2),
        "total_cells": _round(r.total_cells, 2) if args.volume else None,
    }


def compute_doubling_time(args) -> dict[str, Any]:
    """v0.12: час подвоєння та питома швидкість росту."""
    dt = doubling_time(args.n0, args.n, args.hours)
    mu = growth_rate(args.n0, args.n, args.hours)
    return {
        "command": "doubling-time",
        "n0": _round(args.n0),
        "n": _round(args.n),
        "hours": _round(args.hours),
        "doubling_time_h": _round(dt, 4),
        "growth_rate_per_h": _round(mu, 6),
        "generations": _round(args.hours / dt, 4),
    }


def compute_seeding(args) -> dict[str, Any]:
    """v0.12: посів — скільки клітин і який об'єм суспензії."""
    area = culture_area(args.vessel)
    needed = seeding_density(args.density, area)
    vol = cells_to_seed(needed, args.stock_density, medium_ml=args.medium)
    return {
        "command": "seeding",
        "vessel": args.vessel,
        "area_cm2": _round(area, 2),
        "density_per_cm2": _round(args.density),
        "cells_needed": _round(needed),
        "stock_density": _round(args.stock_density),
        "medium_ml": _round(args.medium),
        "suspension_volume_ml": _round(vol, 4),
        "medium_to_add_ml": _round(args.medium - vol, 4),
    }


def compute_freeze(args) -> dict[str, Any]:
    """v0.12: рецепт freeze medium для кріопресервації."""
    r = freeze_recipe(
        total_cells=args.total_cells,
        vials=args.vials,
        dmso_pct=args.dmso_pct,
        fbs_pct=args.fbs_pct,
    )
    return {
        "command": "freeze",
        "vials": args.vials,
        "total_cells": _round(args.total_cells),
        "cells_per_vial": _round(r.cells_needed / args.vials),
        "total_volume_ml": _round(r.total_volume_ml, 2),
        "dmso_ml": _round(r.dmso_ml, 3),
        "fbs_ml": _round(r.fbs_ml, 3),
        "medium_ml": _round(r.medium_ml, 3),
    }


def compute_moi(args) -> dict[str, Any]:
    """v0.12: MOI та частка заражених (Poisson)."""
    moi = moi_calc(args.pfu_per_ml, args.virus_volume, args.cell_count)
    frac = fraction_infected(moi)
    return {
        "command": "moi",
        "pfu_per_ml": _round(args.pfu_per_ml),
        "virus_volume_ml": _round(args.virus_volume),
        "cell_count": _round(args.cell_count),
        "moi": _round(moi, 4),
        "fraction_infected": _round(frac, 4),
        "fraction_infected_pct": _round(frac * 100, 2),
    }


def compute_pcr_mastermix(args) -> dict[str, Any]:
    """v0.12: PCR mastermix на N реакцій."""
    mm = pcr_mastermix(
        n_reactions=args.n_reactions,
        reaction_vol_ul=args.reaction_vol,
        overhang_pct=args.overhang,
        template_volume_ul=args.template_vol,
    )
    return {
        "command": "pcr-mastermix",
        "n_reactions": mm.n_reactions,
        "reaction_vol_ul": _round(mm.per_reaction_ul, 2),
        "overhang_pct": _round(mm.overhang_pct, 1),
        "components": [
            {
                "name": c.name,
                "per_reaction_ul": _round(c.per_reaction_ul, 3),
                "total_ul": _round(c.total_ul, 3),
            }
            for c in mm.components
        ],
        "mastermix_per_reaction_ul": _round(mm.mastermix_per_reaction_ul, 3),
        "mastermix_total_ul": _round(mm.mastermix_total_ul, 3),
        "template_per_reaction_ul": _round(mm.template_per_reaction_ul, 3),
    }


def compute_primer_dilution(args) -> dict[str, Any]:
    """v0.12: розведення праймера stock → working."""
    v_stock = primer_dilution(args.stock, args.target, args.target_vol)
    return {
        "command": "primer-dilution",
        "stock_conc_um": _round(args.stock),
        "target_conc_um": _round(args.target),
        "target_vol_ul": _round(args.target_vol),
        "stock_volume_ul": _round(v_stock, 3),
        "water_volume_ul": _round(args.target_vol - v_stock, 3),
    }


def compute_qpcr_ct(args) -> dict[str, Any]:
    """v0.12: Ct → концентрація за стандартною кривою."""
    conc = ct_to_concentration(args.ct, args.slope, args.intercept)
    return {
        "command": "qpcr-ct",
        "ct": _round(args.ct, 3),
        "slope": _round(args.slope, 4),
        "intercept": _round(args.intercept, 4),
        "concentration": _round(conc, 6),
    }


def compute_fold_change(args) -> dict[str, Any]:
    """v0.12: ΔΔCt — відносна експресія (Livak або Pfaffl)."""
    r = delta_delta_ct(
        ct_target_sample=args.ct_target_sample,
        ct_ref_sample=args.ct_ref_sample,
        ct_target_control=args.ct_target_control,
        ct_ref_control=args.ct_ref_control,
        efficiency_target=args.eff_target,
        efficiency_ref=args.eff_ref,
    )
    return {
        "command": "fold-change",
        "method": r.method,
        "delta_ct_sample": _round(r.delta_ct_sample, 4),
        "delta_ct_control": _round(r.delta_ct_control, 4),
        "delta_delta_ct": _round(r.delta_delta_ct, 4),
        "fold_change": _round(r.fold_change, 6),
        "interpretation": (
            "upregulated"
            if r.fold_change > 1.05
            else "downregulated"
            if r.fold_change < 0.95
            else "no_change"
        ),
    }


# ---------- v0.13: електрофорез, колориметрія, перерахунки, ELISA ----------


def compute_gel_percent(args) -> dict[str, Any]:
    """v0.13: вибір % акриламіду за MW-діапазоном."""
    r = gel_percentage_for_range(args.mw_min, args.mw_max)
    return {
        "command": "gel-percent",
        "mw_min_kda": _round(args.mw_min),
        "mw_max_kda": _round(args.mw_max),
        "percent_t": _round(r.percent_t, 1),
        "is_gradient": r.is_gradient,
        "notes": r.notes,
    }


def compute_sds_recipe(args) -> dict[str, Any]:
    """v0.13: рецепт resolving + stacking гелю."""
    rec = sds_page_recipe(
        percent_t=args.percent_t,
        num_gels=args.num_gels,
        gel_thickness_mm=args.thickness,
        gel_length_mm=args.length,
        gel_width_mm=args.width,
    )
    return {
        "command": "sds-recipe",
        "percent_t": _round(rec.percent_t, 1),
        "num_gels": rec.num_gels,
        "resolving_total_ul": _round(rec.resolving_total_ul, 1),
        "stacking_total_ul": _round(rec.stacking_total_ul, 1),
        "components": [
            {
                "name": c.name,
                "resolving_ul": _round(c.resolving_ul, 2),
                "stacking_ul": _round(c.stacking_ul, 2),
            }
            for c in rec.components
        ],
    }


def compute_sample_buffer(args) -> dict[str, Any]:
    """v0.13: рецепт Laemmli sample buffer 2×/4×/6×."""
    sb = laemmli_sample_buffer(args.conc_x, args.volume)
    return {
        "command": "sample-buffer",
        "conc_x": sb.conc_x,
        "total_volume_ul": _round(sb.total_volume_ul, 1),
        "components": {name: _round(v, 3) for name, v in sb.components.items()},
    }


def compute_sample_load(args) -> dict[str, Any]:
    """v0.13: об'єм зразка + SB + вода для завантаження."""
    r = sample_volume_for_load(
        target_ug=args.target_ug,
        sample_conc_mg_ml=args.sample_conc,
        sb_conc_x=args.sb_conc,
        total_load_ul=args.total_load,
    )
    return {
        "command": "sample-load",
        "target_ug": _round(args.target_ug, 3),
        "sample_conc_mg_ml": _round(args.sample_conc, 3),
        "sb_conc_x": args.sb_conc,
        "sample_ul": _round(r.sample_ul, 4),
        "sb_ul": _round(r.sb_ul, 4),
        "water_ul": _round(r.water_ul, 4),
        "total_load_ul": _round(r.total_load_ul, 2),
    }


def compute_bradford(args) -> dict[str, Any]:
    """v0.13: концентрація білка за Bradford (OD595 + стандартна крива)."""
    # standards парсимо з "mass:od mass:od ..."
    pairs = []
    for tok in args.standards.split():
        m, o = tok.split(":")
        pairs.append((float(m), float(o)))
    curve = bradford_standard_curve(pairs)
    r = bradford_conc_from_od595(
        args.od,
        curve,
        sample_volume_ul=args.sample_vol,
        assay_volume_ml=args.assay_vol,
        dilution_factor=args.dilution,
    )
    return {
        "command": "bradford",
        "curve_slope": _round(curve.slope, 6),
        "curve_intercept": _round(curve.intercept, 6),
        "curve_r_squared": _round(curve.r_squared, 6),
        "od_sample": _round(args.od, 4),
        "mass_ug": _round(r.mass_ug, 4),
        "conc_mg_ml": _round(r.conc_mg_ml, 6),
        "in_linear_range": r.in_linear_range,
        "note": r.note,
    }


def compute_bca(args) -> dict[str, Any]:
    """v0.13: концентрація білка за BCA (OD562 + 4PL крива)."""
    pairs = []
    for tok in args.standards.split():
        c, o = tok.split(":")
        pairs.append((float(c), float(o)))
    curve = bca_standard_curve(pairs)
    r = bca_conc_from_od562(args.od, curve, dilution_factor=args.dilution)
    return {
        "command": "bca",
        "curve_a": _round(curve.a, 6),
        "curve_b": _round(curve.b, 6),
        "curve_c": _round(curve.c, 4),
        "curve_d": _round(curve.d, 6),
        "curve_r_squared": _round(curve.r_squared, 6),
        "od_sample": _round(args.od, 4),
        "conc_ug_ml": None if r.conc_ug_ml != r.conc_ug_ml else _round(r.conc_ug_ml, 4),
        "conc_mg_ml": None if r.conc_mg_ml != r.conc_mg_ml else _round(r.conc_mg_ml, 6),
        "in_valid_range": r.in_valid_range,
        "note": r.note,
    }


def compute_ppm_to_molarity(args) -> dict[str, Any]:
    """v0.13: перерахунок ppm → M."""
    m = ppm_to_molarity(args.ppm, args.mw, args.density)
    return {
        "command": "ppm-to-molarity",
        "ppm": _round(args.ppm),
        "mw_g_mol": _round(args.mw),
        "density_g_ml": _round(args.density),
        "molarity_M": _round(m, 8),
        "molarity_mM": _round(m * 1000, 6),
    }


def compute_pct_to_molarity(args) -> dict[str, Any]:
    """v0.13: перерахунок %w/v ↔ M."""
    if args.direction == "to-molarity":
        m = pct_wv_to_molarity(args.pct, args.mw)
        return {
            "command": "pct-to-molarity",
            "direction": "to-molarity",
            "pct_wv": _round(args.pct),
            "mw_g_mol": _round(args.mw),
            "molarity_M": _round(m, 8),
            "molarity_mM": _round(m * 1000, 6),
        }
    pct = molarity_to_pct_wv(args.pct, args.mw)
    return {
        "command": "pct-to-molarity",
        "direction": "to-pct",
        "molarity_M": _round(args.pct),
        "mw_g_mol": _round(args.mw),
        "pct_wv": _round(pct, 6),
    }


def compute_specific_activity(args) -> dict[str, Any]:
    """v0.13: питома активність ферменту (U/мг)."""
    sa = specific_activity(args.activity, args.mass)
    return {
        "command": "specific-activity",
        "activity_umol_per_min": _round(args.activity),
        "mass_mg": _round(args.mass),
        "specific_activity_u_per_mg": _round(sa, 6),
    }


def compute_elisa_coat(args) -> dict[str, Any]:
    """v0.13: коатинг ELISA планшета антигеном."""
    r = elisa_coat_concentration(
        target_ug_ml=args.target_conc,
        num_wells=args.wells,
        stock_conc_mg_ml=args.stock,
        volume_per_well_ul=args.vol_per_well,
    )
    return {
        "command": "elisa-coat",
        "target_ug_ml": _round(args.target_conc),
        "num_wells": args.wells,
        "per_well_ug": _round(r.per_well_ug, 4),
        "total_ug": _round(r.total_ug, 3),
        "stock_uL": _round(r.stock_uL, 3),
        "buffer_uL": _round(r.buffer_uL, 1),
        "total_volume_uL": _round(r.total_volume_uL, 1),
    }


def compute_antibody_dilution(args) -> dict[str, Any]:
    """v0.13: розведення первинного/вторинного антитіла."""
    r = antibody_dilution(args.stock, args.dilution, args.volume)
    return {
        "command": "antibody-dilution",
        "stock_conc_mg_ml": _round(args.stock),
        "dilution_factor": args.dilution,
        "assay_volume_ul": _round(args.volume),
        "stock_uL": _round(r.stock_uL, 4),
        "diluent_uL": _round(r.diluent_uL, 2),
        "final_conc_ng_ml": _round(r.final_conc_ng_ml, 2),
        "needs_intermediate": r.needs_intermediate,
        "note": r.note,
    }


def compute_blocker(args) -> dict[str, Any]:
    """v0.13: блокуючий буфер для ELISA/Western."""
    r = elisa_blocker_recipe(args.blocker_type, args.pct, args.volume)
    return {
        "command": "blocker",
        "blocker_type": r.blocker_type,
        "pct": _round(r.pct),
        "blocker_g": _round(r.blocker_g, 3),
        "buffer_mL": _round(r.buffer_mL, 2),
        "note": r.note,
    }


# ---------- render: подання для людини ----------


def render_units(r: dict) -> None:
    print(f"Молярність: {r['molarity_M']:g} M (MW {r['mw_g_mol']:g} г/моль)")
    print(f"Масова концентрація: {r['mass_conc_ug_ml']:.2f} µg/ml")
    print(f"У лабораторних одиницях: {r['mass_conc_ng_ul']:.2f} ng/µl")


def render_dilution(r: dict) -> None:
    print(f"Взяти V1 = {_fmt(r['v1'], r['v1_unit'])}.")
    print(f"Додати розчинник: {_fmt(r['solvent'], r['solvent_unit'])}")


def render_serial(r: dict) -> None:
    conc_unit = _compact(r["concentration_unit"])
    vol_unit = _compact(r["volume_unit"])
    table = Table(title="Серійне розведення")
    table.add_column("Трубка", justify="right", style="cyan")
    table.add_column(
        "Концентрація" + (f", {conc_unit}" if conc_unit else ""),
        justify="right",
        style="green",
    )
    table.add_column(
        "Переносити" + (f", {vol_unit}" if vol_unit else ""), justify="right"
    )
    table.add_column("Буфер" + (f", {vol_unit}" if vol_unit else ""), justify="right")
    for row in r["tubes"]:
        table.add_row(
            str(row["tube"]),
            f"{row['concentration']:.4g}",
            f"{row['transfer_volume']:.1f}",
            f"{row['buffer_volume']:.1f}",
        )
    CONSOLE.print(table)


def render_buffer(r: dict) -> None:
    print(f"Для {r['v_total_L']:g} Л буфера (pH {r['ph']}):")
    print(f"  Об'єм основи (солі): {r['volume_base_ml']:.2f} мл")
    print(f"  Об'єм кислоти:       {r['volume_acid_ml']:.2f} мл")
    if r["mass_acid_g"] is not None:
        print(f"  Наважка кислотної форми: {r['mass_acid_g']:.2f} г")
        print(f"  Наважка основної форми:  {r['mass_base_g']:.2f} г")
    print("Після приготування — обов'язково перевір pH-метром!")


def render_buffer_recipe(r: dict) -> None:
    print(f"Рецепт {r['name']} на {r['volume_L']:g} Л (цільовий pH {r['target_pH']}):")
    for comp, mass in r["scaled_masses_g"].items():
        print(f"  {comp}: {mass:g} г")
    print("Розчинити у меншому об'ємi води, довести до мітки, перевірити pH.")


def render_capacity(r: dict) -> None:
    print(
        f"Буфер: {r['buffer']!r}, pH {r['ph']}, "
        f"pKa {r['pka']}, C = {r['c_total_M']:g} М"
    )
    print(f"Буферна ємність β = {r['beta']:g} моль/(л·од.pH)")
    print(f"  Рейтинг: {r['rating']} (<0.005 low, <0.02 moderate, інакше high)")


def render_ionic(r: dict) -> None:
    print("Іонний склад (М):")
    for ion, c in r["ions"].items():
        print(f"  {ion}: {c:g}")
    print(f"Іонна сила I = {r['ionic_strength_M']:g} М")
    if r["ionic_strength_M"] > 0.15:
        print("  (висока — перевір на сумісність з білком/клітинами)")


def render_osm(r: dict) -> None:
    print("Розчинені речовини (М × частинок):")
    for name, vals in r["solutes"].items():
        print(f"  {name}: {vals[0]:g} М × {vals[1]} частинок")
    print(f"Осмолярність = {r['osmolarity_mOsm_L']:g} мОсм/л")
    if 280 <= r["osmolarity_mOsm_L"] <= 320:
        print("  (ізотонічний для клітин ссавців)")
    elif r["osmolarity_mOsm_L"] < 280:
        print("  (гіпотонічний — ризик лізису клітин)")
    else:
        print("  (гіпертонічний — ризик плазмолізу)")


def render_normality(r: dict) -> None:
    print(
        f"{r['molarity_M']:g} М × {r['equivalents']} еквівалентів "
        f"= {r['normality_N']:g} N"
    )


def render_percent(r: dict) -> None:
    kind = r["kind"]
    labels = {
        "wv": ("маса_г", "об'єм_мл"),
        "vv": ("V_розч_мл", "V_заг_мл"),
        "ww": ("маса_розч_г", "маса_заг_г"),
    }
    a, b = labels[kind]
    print(f"Відсоток {kind}: {r['percent']:g} %")
    print(f"  ({a} = {r['mass']:g}, {b} = {r['volume']:g})")


def render_protein(r: dict) -> None:
    if "sequence" in r:
        print(f"Послідовність: {r['sequence']}")
        print(f"MW: {r['mw_da']:g} Da")
        print(
            f"ε280 (Пейс): {r['eps280_molar']:g} M^-1 см^-1 "
            f"= {r['eps280_mass']:g} (мг/мл)^-1 см^-1"
        )
        print(
            f"  Хромофори: Trp {r['n_trp']}, Tyr {r['n_tyr']}, "
            f"Cys {r['n_cys']} (дисульфідних містків: {r['n_cystine']})"
        )
        print(f"pI (EMBOSS): {r['pi']:.2f}")
        print(f"Заряд при pH 7.0: {r['net_charge_ph7']:+.3f}")
    if "conc_molar" in r:
        print(
            f"A280 = {r['a280']:g}: c = {r['conc_molar']:g} M "
            f"= {r['conc_mg_ml']:.3f} мг/мл"
        )
    if "a260_a280" in r:
        print(f"Чистота A260/A280: {r['a260_a280']:.2f} — {r['purity_verdict']}")
        print(f"  З корекцією Warburg-Christian: {r['conc_wc_mg_ml']:.3f} мг/мл")
    if "conc205_mg_ml" in r:
        print(
            f"A205 (Скопс): c = {r['conc205_mg_ml']:.3f} мг/мл "
            "(ε205 = 31 (мг/мл)^-1 см^-1)"
        )


def render_nucleic(r: dict) -> None:
    if "conc_ug_ml" in r:
        print(f"Концентрація {r['na_type']}: {r['conc_ug_ml']:.2f} µg/ml")
    if "a260_a280" in r:
        print(f"Чистота A260/A280: {r['a260_a280']:.2f} — {r['purity_verdict']}")
    if "sequence" in r:
        print(f"Послідовність: {r['sequence']}")
        print(f"GC-склад: {r['gc_percent']:.1f} %")
        print(f"Зворотний комплемент: {r['reverse_complement']}")
        model = r.get("tm_model", "wallace/basic")
        print(f"Tm ({model}): {r['tm_c']:.1f} °C")
        if "delta_h" in r:
            print(
                f"  ΔH° = {r['delta_h']:g} kcal/mol, ΔS° = {r['delta_s']:g} cal/(mol·K)"
            )
        if "oligo_conc_nm" in r:
            print(
                f"  [oligo] = {r['oligo_conc_nm']:g} нМ, "
                f"self-comp = {r['self_complementary']}"
            )
        if "formamide_percent" in r:
            print(f"  Формамід: {r['formamide_percent']:g} % (v/v)")
        if "tm_salt_c" in r:
            print(f"Tm з поправкою на Na+ ({r['na_mm']:g} мМ): {r['tm_salt_c']:.1f} °C")


def render_oligo(r: dict) -> None:
    print(f"Послідовність: {r['sequence']} ({r['length_nt']} нт)")
    print(f"MW: {r['mw_da']:g} Da")
    if "molarity_um" in r:
        print(f"Концентрація {r['molarity_um']:g} µМ = {r['mass_conc_ng_ul']:g} нг/µл")
    elif "mass_conc_ng_ul" in r:
        print(f"Концентрація {r['mass_conc_ng_ul']:g} нг/µл = {r['molarity_um']:g} µМ")


def render_anneal(r: dict) -> None:
    print(f"Праймер: {r['primer_seq']}")
    if r["product_seq"]:
        prod = r["product_seq"]
        shown = prod[:40] + ("..." if len(prod) > 40 else "")
        print(f"Продукт: {shown}")
    print(
        f"Метод: {r['method']}"
        + (
            " (авто-fallback з 'rychlik' — немає послідовності продукту)"
            if r["fallback_to_simple"]
            else f" (запитано: {r['method_requested']})"
        )
    )
    print(f"Умови: [primer] = {r['oligo_conc_nm']:g} нМ, Na+ = {r['na_mm']:g} мМ")
    print(f"Оптимальна T_a: {r['annealing_temp_c']:.1f} °C")


# ---------- render: stats & QC (v0.10) ----------


def render_stats(r: dict) -> None:
    if "mean" in r:
        print(f"Середнє: {r['mean']:g}")
        print(f"SD: {r['sd']:g}")
        print(f"SEM: {r['sem']:g}")
    if "regression" in r:
        reg = r["regression"]
        print(
            f"y = {reg['slope']:g}·x + {reg['intercept']:g} "
            f"(R² = {reg['r_squared']:.4f})"
        )


def render_4pl(r: dict) -> None:
    print(f"4PL-фіта ({r['n_points']} точок):")
    print(f"  A (asymptote min / бланк): {r['A_min']:g}")
    print(f"  B (slope / Hill):          {r['B_slope']:g}")
    print(f"  C (EC50):                  {r['C_ec50']:g}")
    print(f"  D (asymptote max):         {r['D_max']:g}")
    print(f"  R² = {r['r_squared']:.4f}")


def render_lod_loq(r: dict) -> None:
    print(f"Калібрування: slope = {r['slope']:g}, σ_blank = {r['sd_blank']:g}")
    print(
        f"LOD = {r['lod_factor']}·σ/slope = {r['lod']:g} "
        f"(концентрація виявлення, α=β=0.05)"
    )
    print(
        f"LOQ = {r['loq_factor']}·σ/slope = {r['loq']:g} "
        f"(надійне кільк. визначення, RSD~10%)"
    )


def render_cv(r: dict) -> None:
    print(f"n = {r['n']}, mean = {r['mean']:g}, SD = {r['sd']:g}")
    print(f"CV% = {r['cv_percent']:g}  —  рейтинг: {r['rating']}")
    print("  (intra<10%, inter<15%, lloq<20%, unstable≥20% за FDA 2018)")


def render_grubbs(r: dict) -> None:
    verdict = "ВИКИД" if r["is_outlier"] else "не викид"
    print(
        f"Граббс (n={r['n']}, α={r['alpha']}): "
        f"G = {r['G_statistic']:g} vs G_crit = {r['G_critical']:g} → {verdict}"
    )
    print(f"  Підозрюване значення: {r['suspect_value']:g}")


def render_dixon(r: dict) -> None:
    verdict = "ВИКИД" if r["is_outlier"] else "не викид"
    print(
        f"Діксон (n={r['n']}): "
        f"Q = {r['Q_statistic']:g} vs Q_crit = {r['Q_critical']:g} → {verdict}"
    )
    print(f"  Підозрюване значення: {r['suspect_value']:g}")


def render_propagation(r: dict) -> None:
    print(f"Формула: f = {r['formula']}")
    print("  Змінні:")
    for name in r["values"]:
        v = r["values"][name]
        u = r["uncertainties"][name]
        print(f"    {name} = {v:g} ± {u:g}")
    print(
        f"  Результат: {r['result']:g} ± {r['result_uncertainty']:g} "
        f"(Gaussian propagation, √Σ(∂f/∂x·σ)²)"
    )


def render_normality_test(r: dict) -> None:
    verdict = "нормальний" if r["is_normal"] else "НЕ нормальний"
    print(f"Шапіро-Вілк (n={r['n']}): W = {r['W']:g}, p = {r['p_value']:g} → {verdict}")
    if not r["is_normal"]:
        print("  (Граббс некоректний — використов Діксона або рангові тести)")


# ---------- render: кінетика (v0.11) ----------


def render_kinetics(r: dict) -> None:
    if r["mode"] == "predict":
        print(f"Michaelis-Menten: Vmax = {r['vmax']:g}, Km = {r['km']:g}")
        print("[S]    →    v")
        for s, v in zip(r["substrate"], r["rate"], strict=True):
            print(f"{s:g}    →  {v:g}")
    else:  # fit
        print(f"Fit Michaelis-Menten ({r['n_points']} точок):")
        print(f"  Vmax = {r['vmax']:g}  ± {r['vmax_std']:g}")
        print(f"  Km   = {r['km']:g}  ± {r['km_std']:g}")
        print(f"  R² = {r['r_squared']:.4f}")


def render_lb_plot(r: dict) -> None:
    print(f"Лінеаризація: {r['method']} ({r['n_points']} точок)")
    print(f"  {r['x_label']}    {r['y_label']}")
    for x, y in zip(r["x"], r["y"], strict=True):
        print(f"  {x:g}    {y:g}")
    print(
        f"  slope = {r['slope']:g} ({r['slope_meaning']}), "
        f"intercept = {r['intercept']:g} ({r['intercept_meaning']})"
    )
    print(f"  R² = {r['r_squared']:.4f}")


def render_kcat(r: dict) -> None:
    print(f"Vmax = {r['vmax']:g}, [E] = {r['enzyme_conc']:g}")
    print(f"kcat = Vmax/[E] = {r['kcat']:g} s⁻¹")
    if "catalytic_efficiency" in r:
        verdict = " (кінетична досконалість! ≥1e8)" if r["is_perfect"] else ""
        print(
            f"Km = {r['km']:g}, kcat/Km = {r['catalytic_efficiency']:g} "
            f"M⁻¹·s⁻¹{verdict}"
        )


def render_inhibition(r: dict) -> None:
    if r["mode"] == "classify":
        print("Класифікація типу інгібування:")
        print(f"  Без інгібітора: Vmax={r['vmax']:g}, Km={r['km']:g}")
        print(f"  З інгібітором:  Vmax_app={r['vmax_app']:g}, Km_app={r['km_app']:g}")
        print(f"  Vmax_app/Vmax = {r['vmax_ratio']:g}, Km_app/Km = {r['km_ratio']:g}")
        print(f"  → ТИП: {r['type']}")
        print(f"  {r['rationale']}")
    else:  # apparent
        print(f"Інгібування: {r['inhibition_type']}")
        print(f"  [I]={r['inhibitor']:g}, Ki={r['ki']:g} (α={r.get('alpha', '—')})")
        print(f"  Без інгібітора: Vmax={r['vmax']:g}, Km={r['km']:g}")
        print(
            f"  З інгібітором:  Vmax_app={r['vmax_app']:g} (×{r['factor_vmax']:g}), "
            f"Km_app={r['km_app']:g} (×{r['factor_km']:g})"
        )


def render_arrhenius(r: dict) -> None:
    if r["method"] == "arrhenius":
        print(f"Arrhenius ({r['n_points']} точок):")
        print(f"  Ea = {r['ea_kj']:g} kJ/mol ({r['ea_j']:g} J/mol)")
        print(f"  ln(A) = {r['ln_a']:g}")
        print(f"  R² = {r['r_squared']:.4f}")
    else:  # eyring
        print(f"Eyring TST ({r['n_points']} точок):")
        print(f"  ΔH‡ = {r['dh_kj']:g} kJ/mol ({r['dh_j']:g} J/mol)")
        print(f"  ΔS‡ = {r['ds_j']:g} J/(mol·K)")
        print(f"  ΔG‡(298K) = {r['dg_j_298']:g} J/mol")
        print(f"  R² = {r['r_squared']:.4f}")


# ---------- render: fit Ki, Cheng-Prusoff, Hill (v0.14) ----------


def render_ki_fit(r: dict) -> None:
    print(f"Fit Ki — {r['inhibition_type']} ({r['n_points']} точок):")
    print(f"  Vmax = {r['vmax']:g}  (σ = {r['vmax_std']:g})")
    print(f"  Km   = {r['km']:g}    (σ = {r['km_std']:g})")
    print(f"  Ki   = {r['ki']:g}    (σ = {r['ki_std']:g})")
    if "alpha" in r:
        print(f"  α    = {r['alpha']:g}  (mixed, відновлений)")
    print(f"  R² = {r['r_squared']:.4f}")


def render_cheng_prusoff(r: dict) -> None:
    print(f"Cheng-Prusoff — {r['inhibition_type']}:")
    print(f"  IC50 = {r['ic50']:g}, [S] = {r['substrate']:g}, Km = {r['km']:g}")
    if "ki_prime" in r:
        print(f"  Ki' (α·Ki) = {r['ki_prime']:g}")
    print(f"  Ki = {r['ki']:g}")
    print(f"  Формула: {r['formula']}")


def render_hill(r: dict) -> None:
    print(f"Рівняння Хілла ({r['n_points']} точок):")
    print(f"  Vmax = {r['vmax']:g}  (σ = {r['vmax_std']:g})")
    print(f"  K0.5 = {r['k05']:g}    (σ = {r['k05_std']:g})")
    print(f"  n    = {r['n']:g}     (σ = {r['n_std']:g})")
    print(f"  Кооперативність: {r['cooperativity']}")
    print(f"  R² = {r['r_squared']:.4f}")


# ---------- render: клітинна культура та PCR (v0.12) ----------


def render_cell_count(r: dict) -> None:
    print(f"Підрахунок ({r['n_squares']} квадратів, dilution ×{r['dilution']}):")
    print(f"  Живих:  {r['density_live']:g} клітин/мл")
    print(f"  Мертвих: {r['density_dead']:g} клітин/мл")
    print(f"  Всього:  {r['density_total']:g} клітин/мл")
    print(f"  Життєздатність: {r['viability_pct']:g}%")
    if r["total_cells"] is not None:
        print(f"  Усього у пробі: {r['total_cells']:g} клітин")


def render_doubling_time(r: dict) -> None:
    print(f"N0={r['n0']:g} → N={r['n']:g} за {r['hours']:g} год:")
    print(f"  Час подвоєння dt = {r['doubling_time_h']:g} год")
    print(f"  Питома швидкість µ = {r['growth_rate_per_h']:g}/год")
    print(f"  Поколінь: {r['generations']:g}")


def render_seeding(r: dict) -> None:
    print(f"Посів у {r['vessel']} ({r['area_cm2']:g} см²):")
    print(f"  Густина: {r['density_per_cm2']:g} клітин/см²")
    print(f"  Потрібно клітин: {r['cells_needed']:g}")
    print(
        f"  Stock {r['stock_density']:g}/мл → "
        f"{r['suspension_volume_ml']:g} мл суспензії"
    )
    print(f"  + {r['medium_to_add_ml']:g} мл середовища (разом {r['medium_ml']:g} мл)")


def render_freeze(r: dict) -> None:
    print(f"Freeze medium на {r['vials']} пробірок:")
    print(f"  Клітин на пробірку: {r['cells_per_vial']:g}")
    print(f"  Загальний об'єм: {r['total_volume_ml']:g} мл")
    print(f"  DMSO:    {r['dmso_ml']:g} мл")
    print(f"  FBS:     {r['fbs_ml']:g} мл")
    print(f"  Medium:  {r['medium_ml']:g} мл")


def render_moi(r: dict) -> None:
    print(
        f"MOI = ({r['pfu_per_ml']:g} PFU/мл × {r['virus_volume_ml']:g} мл) / "
        f"{r['cell_count']:g} клітин = {r['moi']:g}"
    )
    print(f"  Частка заражених (Poisson): {r['fraction_infected_pct']:g}%")


def render_pcr_mastermix(r: dict) -> None:
    print(f"Mastermix на {r['n_reactions']} реакцій × {r['reaction_vol_ul']:g} мкл:")
    print(f"  (запас {r['overhang_pct']:g}%)")
    print(f"  {'Компонент':<14} {'на реакцію':>12} {'на всі':>12}")
    for c in r["components"]:
        print(f"  {c['name']:<14} {c['per_reaction_ul']:>10.3f} {c['total_ul']:>10.3f}")
    print(f"  MM без шаблону: {r['mastermix_per_reaction_ul']:g} мкл/реакція")
    print(f"                   {r['mastermix_total_ul']:g} мкл на всі")
    print(f"  Шаблон: {r['template_per_reaction_ul']:g} мкл/реакція")


def render_primer_dilution(r: dict) -> None:
    print(
        f"Розведення праймера {r['stock_conc_um']:g} → {r['target_conc_um']:g} µM "
        f"у {r['target_vol_ul']:g} мкл:"
    )
    print(f"  Stock: {r['stock_volume_ul']:g} мкл")
    print(f"  Вода:  {r['water_volume_ul']:g} мкл")


def render_qpcr_ct(r: dict) -> None:
    print(f"Ct={r['ct']:g}, slope={r['slope']:g}, intercept={r['intercept']:g}")
    print(f"  → концентрація = {r['concentration']:g}")


def render_fold_change(r: dict) -> None:
    print(f"ΔΔCt ({r['method']}):")
    print(f"  ΔCt sample  = {r['delta_ct_sample']:g}")
    print(f"  ΔCt control = {r['delta_ct_control']:g}")
    print(f"  ΔΔCt        = {r['delta_delta_ct']:g}")
    print(f"  Fold change = {r['fold_change']:g}  ({r['interpretation']})")


# ---------- render: електрофорез, колориметрія, ELISA (v0.13) ----------


def render_gel_percent(r: dict) -> None:
    if r["is_gradient"]:
        print(f"MW {r['mw_min_kda']:g}-{r['mw_max_kda']:g} kDa → градієнт")
    else:
        print(f"MW {r['mw_min_kda']:g}-{r['mw_max_kda']:g} kDa → {r['percent_t']:g}% T")
    print(f"  {r['notes']}")


def render_sds_recipe(r: dict) -> None:
    print(f"SDS-PAGE {r['percent_t']:g}% × {r['num_gels']} гелів:")
    print(f"  Resolving: {r['resolving_total_ul']:g} µL")
    print(f"  Stacking:  {r['stacking_total_ul']:g} µL")
    print(f"  {'Компонент':<26} {'resolving':>10} {'stacking':>10}")
    for c in r["components"]:
        print(f"  {c['name']:<26} {c['resolving_ul']:>10.2f} {c['stacking_ul']:>10.2f}")


def render_sample_buffer(r: dict) -> None:
    print(f"Laemmli SB {r['conc_x']}× на {r['total_volume_ul']:g} мкл:")
    for name, vol in r["components"].items():
        unit = "мг" if name.endswith("_mg") else "мкл"
        print(f"  {name}: {vol:g} {unit}")


def render_sample_load(r: dict) -> None:
    print(
        f"Завантаження {r['target_ug']:g} µg (stock {r['sample_conc_mg_ml']:g} мг/мл):"
    )
    print(f"  Зразок: {r['sample_ul']:g} мкл")
    print(f"  SB {r['sb_conc_x']}×:  {r['sb_ul']:g} мкл")
    print(f"  Вода:   {r['water_ul']:g} мкл")
    print(f"  Разом:  {r['total_load_ul']:g} мкл")


def render_bradford(r: dict) -> None:
    print(f"Bradford: OD595={r['od_sample']:g}")
    print(f"  Крива: slope={r['curve_slope']:g}, R²={r['curve_r_squared']:.4f}")
    print(f"  Маса: {r['mass_ug']:g} µg → {r['conc_mg_ml']:g} мг/мл")
    flag = "✓" if r["in_linear_range"] else "⚠"
    print(f"  {flag} {r['note']}")


def render_bca(r: dict) -> None:
    print(f"BCA: OD562={r['od_sample']:g}")
    print(
        f"  4PL: A={r['curve_a']:g}, B={r['curve_b']:g}, "
        f"C={r['curve_c']:g}, D={r['curve_d']:g}, R²={r['curve_r_squared']:.4f}"
    )
    if r["conc_ug_ml"] is None:
        print(f"  ⚠ {r['note']}")
    else:
        print(f"  {r['conc_ug_ml']:g} µg/mL = {r['conc_mg_ml']:g} мг/мл")
        flag = "✓" if r["in_valid_range"] else "⚠"
        print(f"  {flag} {r['note']}")


def render_ppm_to_molarity(r: dict) -> None:
    print(f"{r['ppm']:g} ppm (MW {r['mw_g_mol']:g}, ρ {r['density_g_ml']:g}) →")
    print(f"  {r['molarity_M']:g} M = {r['molarity_mM']:g} мM")


def render_pct_to_molarity(r: dict) -> None:
    if r["direction"] == "to-molarity":
        print(
            f"{r['pct_wv']:g}% w/v (MW {r['mw_g_mol']:g}) → "
            f"{r['molarity_M']:g} M = {r['molarity_mM']:g} мM"
        )
    else:
        print(f"{r['molarity_M']:g} M (MW {r['mw_g_mol']:g}) → {r['pct_wv']:g}% w/v")


def render_specific_activity(r: dict) -> None:
    print(
        f"{r['activity_umol_per_min']:g} µmol/хв / {r['mass_mg']:g} мг = "
        f"{r['specific_activity_u_per_mg']:g} U/мг"
    )


def render_elisa_coat(r: dict) -> None:
    print(f"Коатинг {r['target_ug_ml']:g} µg/мл × {r['num_wells']} лунок:")
    print(f"  {r['per_well_ug']:g} µg/лунка, всього {r['total_ug']:g} µg")
    print(f"  Stock: {r['stock_uL']:g} µL + буфер {r['buffer_uL']:g} µL")


def render_antibody_dilution(r: dict) -> None:
    print(
        f"Ab {r['stock_conc_mg_ml']:g} мг/мл → 1:{r['dilution_factor']} "
        f"у {r['assay_volume_ul']:g} мкл:"
    )
    print(f"  Stock: {r['stock_uL']:g} µL + diluent {r['diluent_uL']:g} µL")
    print(f"  Фінал: {r['final_conc_ng_ml']:g} нг/мл")
    if r["needs_intermediate"]:
        print(f"  ⚠ {r['note']}")


def render_blocker(r: dict) -> None:
    print(f"{r['blocker_type']} {r['pct']:g}% у {r['buffer_mL']:g} мл:")
    print(f"  {r['blocker_g']:g} г {r['blocker_type']}")
    print(f"  ({r['note']})")


# ---------- парсер та запуск ----------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="BioChem Lab Calculator — лабораторний помічник"
    )
    # Спільні для всіх команд прапорці (parents-патерн argparse).
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "--json", action="store_true", help="Вивід у JSON для скриптів та пайплайнів"
    )
    subparsers = parser.add_subparsers(dest="command", help="Доступні команди")

    # --- units ---
    p_units = subparsers.add_parser(
        "units", parents=[common], help="Конвертація молярності у масову концентрацію"
    )
    p_units.add_argument(
        "--molarity",
        type=str,
        required=True,
        help='Молярність: "0.01", "10 mM" (голе число = M)',
    )
    p_units.add_argument(
        "--mw", type=float, required=True, help="Молекулярна вага (Da)"
    )

    # --- dilution ---
    p_dil = subparsers.add_parser(
        "dilution", parents=[common], help="Розведення C1V1 = C2V2"
    )
    p_dil.add_argument(
        "--c1",
        type=str,
        required=True,
        help='Концентрація стоку: "10 uM", "5 mg/ml" (голе число = безрозмірне)',
    )
    p_dil.add_argument(
        "--c2",
        type=str,
        required=True,
        help="Цільова концентрація (голе число успадковує одиниці C1)",
    )
    p_dil.add_argument(
        "--v2",
        type=str,
        required=True,
        help="Кінцевий об'єм: '100 ml' (голе число = одиниці V1/V2)",
    )

    # --- serial ---
    p_serial = subparsers.add_parser(
        "serial", parents=[common], help="Серійне розведення"
    )
    p_serial.add_argument(
        "--start", type=str, required=True, help='Концентрація стоку: "1000 uM"'
    )
    p_serial.add_argument(
        "--ratio", type=str, default="1:2", help="Крок: 1:2, 1:5, 1:10 (default: 1:2)"
    )
    p_serial.add_argument("--steps", type=int, required=True, help="Кількість пробірок")
    p_serial.add_argument(
        "--volume",
        type=str,
        default="100",
        help="Об'єм у пробірці: '100', '1 ml' (голе число = ul; default: 100)",
    )

    # --- buffer ---
    p_buf = subparsers.add_parser(
        "buffer", parents=[common], help="Буфер (Гендерсон-Хассельбах)"
    )
    p_buf.add_argument("--ph", type=float, required=True, help="Цільовий pH")
    p_buf.add_argument("--pka", type=float, required=True, help="pKa слабкої кислоти")
    p_buf.add_argument(
        "--c_total",
        type=str,
        required=True,
        help='Концентрація буфера: "0.1", "100 mM" (голе число = M)',
    )
    p_buf.add_argument(
        "--v_total",
        type=str,
        required=True,
        help="Загальний об'єм: '1', '500 ml' (голе число = L)",
    )
    p_buf.add_argument(
        "--mw-acid",
        dest="mw_acid",
        type=float,
        help="MW кислотної форми, г/моль (напр. Tris-HCl: 157.6) — "
        "вмикає рецепт у грамах",
    )
    p_buf.add_argument(
        "--mw-base",
        dest="mw_base",
        type=float,
        help="MW основної форми, г/моль (напр. Tris base: 121.14)",
    )

    # --- buffer-recipe (v0.9): готові рецепти PBS/TAE/TBE/TE/LB/SSC ---
    p_brec = subparsers.add_parser(
        "buffer-recipe",
        parents=[common],
        help="Готовий рецепт стандартного буфера (PBS/TAE/TBE/TE/LB/SSC) (v0.9)",
    )
    p_brec.add_argument(
        "--name",
        type=str,
        required=True,
        help="Назва буфера: PBS, TAE, TBE, TE, LB, SSC",
    )
    p_brec.add_argument(
        "--volume-l",
        dest="volume_l",
        type=float,
        default=1.0,
        help="Об'єм, Л (default: 1.0)",
    )

    # --- capacity (v0.9): буферна ємність Van Slyke ---
    p_cap = subparsers.add_parser(
        "capacity",
        parents=[common],
        help="Буферна ємність β за Van Slyke (v0.9)",
    )
    p_cap.add_argument("--ph", type=float, required=True, help="pH розчину")
    p_cap.add_argument(
        "--buffer",
        type=str,
        default="tris",
        help="Назва буфера з бібліотеки (tris, hepes, mops, acetate, ...)",
    )
    p_cap.add_argument(
        "--pka",
        type=float,
        help="Явний pKa (перевизначає --buffer)",
    )
    p_cap.add_argument(
        "--c-total",
        dest="c_total",
        type=float,
        required=True,
        help="Загальна концентрація буфера, М",
    )

    # --- ionic (v0.9): іонна сила ---
    p_ion = subparsers.add_parser(
        "ionic",
        parents=[common],
        help="Іонна сила I = 0.5·Σ c·z² (v0.9)",
    )
    p_ion.add_argument(
        "--ion",
        dest="ions",
        action="append",
        required=True,
        help="Іон у форматі 'Na+:0.137' (повторювати для кожного іона)",
    )

    # --- osm (v0.9): осмолярність ---
    p_osm = subparsers.add_parser(
        "osm",
        parents=[common],
        help="Осмолярність Osm/L = Σ c·n (v0.9)",
    )
    p_osm.add_argument(
        "--solute",
        dest="solutes",
        action="append",
        required=True,
        help="Речовина у форматі 'NaCl:0.154:2' (назва:М:частинок)",
    )

    # --- normality (v0.9): нормальна концентрація ---
    p_norm = subparsers.add_parser(
        "normality",
        parents=[common],
        help="Нормальна концентрація N = M · n_eq (v0.9)",
    )
    p_norm.add_argument("--molarity", type=float, required=True, help="Молярність, М")
    p_norm.add_argument(
        "--equivalents",
        type=int,
        required=True,
        help="Еквівалентів на моль (H2SO4=2, KMnO4(кисл.)=5, CaCl2=2)",
    )

    # --- percent (v0.9): w/v, v/v, w/w ---
    p_pct = subparsers.add_parser(
        "percent",
        parents=[common],
        help="Відсоток розчину: w/v, v/v або w/w (v0.9)",
    )
    p_pct.add_argument(
        "--kind",
        choices=["wv", "vv", "ww"],
        required=True,
        help="Тип частки: w/v (маса/об'єм), v/v, w/w",
    )
    p_pct.add_argument(
        "--mass",
        type=float,
        required=True,
        help="Маса/об'єм розчиненої речовини (г для wv/ww, мл для vv)",
    )
    p_pct.add_argument(
        "--volume",
        type=float,
        required=True,
        help="Загальний об'єм/маса (мл для wv/vv, г для ww)",
    )

    # --- nucleic ---
    p_na = subparsers.add_parser(
        "nucleic", parents=[common], help="Розрахунки для ДНК/РНК"
    )
    p_na.add_argument("--od260", type=float, help="Оптична густина при 260 нм")
    p_na.add_argument(
        "--type",
        dest="na_type",
        default="dsDNA",
        help="dsDNA, ssDNA, RNA (default: dsDNA)",
    )
    p_na.add_argument("--seq", type=str, help="Послідовність для Tm")
    p_na.add_argument(
        "--a280", type=float, help="Оптична густина при 280 нм (для чистоти A260/A280)"
    )
    p_na.add_argument(
        "--na-mm",
        dest="na_mm",
        type=float,
        default=50.0,
        help="Концентрація Na+ у мМ для сольової поправки Tm "
        "(default: 50 — тоді сольовий Tm не друкується)",
    )
    # v0.8: nearest-neighbor модель SantaLucia (точніша за Wallace/basic).
    p_na.add_argument(
        "--nn",
        action="store_true",
        help="Використати nearest-neighbor модель SantaLucia (2004) замість "
        "Wallace/basic — точніший Tm, враховує стопки dinucleotide",
    )
    p_na.add_argument(
        "--oligo-conc",
        dest="oligo_conc",
        type=float,
        default=250e-9,
        help="Тотальна концентрація оліго, М (для --nn; default: 250e-9 = 250 нМ)",
    )
    p_na.add_argument(
        "--formamide",
        type=float,
        help="Вміст формаміду, %% v/v (0-100) — знижує Tm на 0.6 °C за кожен 1%% "
        "(працює лише з --nn)",
    )

    # --- oligo (v0.8) ---
    p_oligo = subparsers.add_parser(
        "oligo", parents=[common], help="MW олігонуклеотиду та µМ <-> нг/µл (v0.8)"
    )
    p_oligo.add_argument(
        "--seq", type=str, required=True, help="Послідовність оліго (A/T/G/C)"
    )
    p_oligo.add_argument(
        "--um",
        type=float,
        help="Концентрація у µМ — перерахунок у нг/µл (або навпаки з --ng-ul)",
    )
    p_oligo.add_argument(
        "--ng-ul",
        dest="ng_ul",
        type=float,
        help="Концентрація у нг/µл — перерахунок у µМ",
    )

    # --- anneal (v0.8) ---
    p_anneal = subparsers.add_parser(
        "anneal", parents=[common], help="Температура відпалу праймера T_a (v0.8)"
    )
    p_anneal.add_argument(
        "--primer-seq",
        dest="primer_seq",
        type=str,
        required=True,
        help="Послідовність праймера (A/T/G/C, довжина >= 2)",
    )
    p_anneal.add_argument(
        "--product-seq",
        dest="product_seq",
        type=str,
        help="Послідовність амплікону для методу Rychlik (для 'simple' не потрібно)",
    )
    p_anneal.add_argument(
        "--method",
        choices=["rychlik", "simple"],
        default="rychlik",
        help="Метод: 'rychlik' (0.3*Tm_p + 0.7*Tm_prod - 14.9) або 'simple' "
        "(Tm-5); default: rychlik (авто-fallback на simple без --product-seq)",
    )
    p_anneal.add_argument(
        "--oligo-conc",
        dest="oligo_conc",
        type=float,
        default=250e-9,
        help="Тотальна концентрація праймера, М (default: 250e-9 = 250 нМ)",
    )
    p_anneal.add_argument(
        "--na-mm",
        dest="na_mm",
        type=float,
        default=50.0,
        help="Концентрація Na+ у мМ (default: 50)",
    )

    # --- protein ---
    p_prot = subparsers.add_parser(
        "protein", parents=[common], help="Розрахунки для білків"
    )
    p_prot.add_argument(
        "--seq", type=str, help="Послідовність: MW, ε280 (Пейс), pI, заряд при pH 7"
    )
    p_prot.add_argument(
        "--disulfides",
        default="all",
        help='"all" — усі Cys парами, "free" — усі відновлені, '
        'або число дисульфідних містків (default: "all")',
    )
    p_prot.add_argument(
        "--a280",
        type=float,
        help="OD280: з --seq — концентрація; з --a260 — чистота",
    )
    p_prot.add_argument("--a260", type=float, help="OD260 для чистоти A260/A280")
    p_prot.add_argument("--a205", type=float, help="OD205 — концентрація за Скопсом")
    p_prot.add_argument(
        "--path",
        type=float,
        default=1.0,
        help="Довжина шляху кювети, см (default: 1.0)",
    )

    # --- stats (v0.10): базова статистика та лінійна регресія ---
    p_st = subparsers.add_parser(
        "stats",
        parents=[common],
        help="Середнє/SD/SEM та лінійна регресія (МНК) (v0.10)",
    )
    p_st.add_argument(
        "--data",
        nargs="+",
        type=str,
        required=True,
        help="Числа через пробіл: 1.0 2.0 3.0 ...",
    )
    p_st.add_argument(
        "--x",
        nargs="+",
        type=str,
        help="Якщо задано з --y — лінійна регресія замість basic_stats",
    )
    p_st.add_argument("--y", nargs="+", type=str, help="Ось Y для регресії")

    # --- 4pl (v0.10): 4PL для ELISA/RIA ---
    p_4pl = subparsers.add_parser(
        "4pl",
        parents=[common],
        help="4PL-регресія для калібрувальних кривих ELISA/RIA (v0.10)",
    )
    p_4pl.add_argument(
        "--x",
        nargs="+",
        type=str,
        required=True,
        help="Концентрації стандартів (повні числа, >0)",
    )
    p_4pl.add_argument("--y", nargs="+", type=str, required=True, help="Сигнали (OD)")
    p_4pl.add_argument(
        "--p0",
        type=str,
        help="Початкові здогадки 'A,B,C,D' (опц.; авто — min/1/медіана/max)",
    )

    # --- lod-loq (v0.10): межа виявлення та кількісного визначення ---
    p_ll = subparsers.add_parser(
        "lod-loq",
        parents=[common],
        help="LOD та LOQ за ICH Q2(R1) (v0.10)",
    )
    p_ll.add_argument(
        "--slope",
        type=float,
        required=True,
        help="Нахил калібрувальної кривої (signal/concentration)",
    )
    p_ll.add_argument(
        "--sd-blank",
        dest="sd_blank",
        type=float,
        required=True,
        help="SD бланку або залишків регресії",
    )
    p_ll.add_argument(
        "--lod-factor",
        dest="lod_factor",
        type=float,
        default=3.3,
        help="Множник LOD (default: 3.3 за IUPAC)",
    )
    p_ll.add_argument(
        "--loq-factor",
        dest="loq_factor",
        type=float,
        default=10.0,
        help="Множник LOQ (default: 10)",
    )

    # --- cv (v0.10): коефіцієнт варіації ---
    p_cv = subparsers.add_parser(
        "cv",
        parents=[common],
        help="Коефіцієнт варіації CV%% з рейтингом FDA (v0.10)",
    )
    p_cv.add_argument(
        "--data",
        nargs="+",
        type=str,
        required=True,
        help="≥ 2 позитивних вимірювань",
    )

    # --- grubbs (v0.10): критерій Граббса ---
    p_gr = subparsers.add_parser(
        "grubbs",
        parents=[common],
        help="Критерій Граббса для виявлення викидів (v0.10)",
    )
    p_gr.add_argument(
        "--data",
        nargs="+",
        type=str,
        required=True,
        help="≥ 3 значень (нормальний розподіл, n ≤ 30)",
    )
    p_gr.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        choices=[0.05, 0.01],
        help="Рівень значущості (default: 0.05)",
    )

    # --- dixon (v0.10): Q-критерій Діксона ---
    p_dx = subparsers.add_parser(
        "dixon",
        parents=[common],
        help="Q-критерій Діксона для малих вибірок (v0.10)",
    )
    p_dx.add_argument(
        "--data",
        nargs="+",
        type=str,
        required=True,
        help="3-10 значень (без припущення нормальності)",
    )

    # --- propagation (v0.10): поширення похибки ---
    p_pr = subparsers.add_parser(
        "propagation",
        parents=[common],
        help="Поширення похибки за Gaussian-наближенням (v0.10)",
    )
    p_pr.add_argument(
        "--formula",
        type=str,
        required=True,
        help="Формула: 'x*y', 'x/y', 'sqrt(x)', 'x+y' ...",
    )
    p_pr.add_argument(
        "--var",
        dest="vars",
        action="append",
        required=True,
        help="Змінна 'name:value:uncertainty' (повторювати для кожної)",
    )

    # --- normality-test (v0.10): Шапіро-Вілк ---
    p_nl = subparsers.add_parser(
        "normality-test",
        parents=[common],
        help="Тест Шапіро-Вілком на нормальність (v0.10)",
    )
    p_nl.add_argument(
        "--data",
        nargs="+",
        type=str,
        required=True,
        help="≥ 3 значень для перевірки нормальності",
    )

    # --- kinetics (v0.11): Michaelis-Menten predict / fit ---
    p_kin = subparsers.add_parser(
        "kinetics",
        parents=[common],
        help="Michaelis-Menten: predict v(S) або fit Vmax/Km (v0.11)",
    )
    p_kin.add_argument(
        "--substrate",
        nargs="+",
        type=str,
        required=True,
        help="Концентрації субстрату [S]",
    )
    p_kin.add_argument(
        "--vmax",
        type=float,
        help="Vmax для predict (з --km); без — fit за --rate",
    )
    p_kin.add_argument(
        "--km",
        type=float,
        help="Km для predict (з --vmax); для kcat у fit не потрібен",
    )
    p_kin.add_argument(
        "--rate",
        nargs="+",
        type=str,
        help="Швидкості v для fit Vmax/Km з даних v(S)",
    )
    p_kin.add_argument(
        "--p0",
        type=str,
        help="Початкові здогадки 'Vmax,Km' для fit",
    )

    # --- lb-plot (v0.11): лінеаризація MM ---
    p_lb = subparsers.add_parser(
        "lb-plot",
        parents=[common],
        help="Lineweaver-Burk / Eadie-Hofstee / Hanes-Woolf (v0.11)",
    )
    p_lb.add_argument(
        "--substrate",
        nargs="+",
        type=str,
        required=True,
        help="[S]",
    )
    p_lb.add_argument(
        "--rate",
        nargs="+",
        type=str,
        required=True,
        help="v",
    )
    p_lb.add_argument(
        "--method",
        type=str,
        choices=["lineweaver-burk", "eadie-hofstee", "hanes-woolf"],
        default="lineweaver-burk",
        help="Метод лінеаризації (default: lineweaver-burk)",
    )

    # --- kcat (v0.11): оборотне число + каталітична ефективність ---
    p_kc = subparsers.add_parser(
        "kcat",
        parents=[common],
        help="Оборотне число kcat = Vmax/[E] та kcat/Km (v0.11)",
    )
    p_kc.add_argument("--vmax", type=float, required=True, help="Vmax (M/s)")
    p_kc.add_argument(
        "--enzyme-conc",
        dest="enzyme_conc",
        type=float,
        required=True,
        help="[E] активних сайтів (M)",
    )
    p_kc.add_argument(
        "--km",
        type=float,
        help="Km (M) — для kcat/Km; опц.",
    )

    # --- inhibition (v0.11): уявні Vmax/Km або класифікація ---
    p_inh = subparsers.add_parser(
        "inhibition",
        parents=[common],
        help="Уявні Vmax/Km за інгібітора або класифікація типу (v0.11)",
    )
    p_inh.add_argument("--vmax", type=float, required=True, help="Vmax без інгібітора")
    p_inh.add_argument("--km", type=float, required=True, help="Km без інгібітора")
    p_inh.add_argument(
        "--classify",
        action="store_true",
        help="Режим класифікації: потрібні --vmax-app, --km-app",
    )
    p_inh.add_argument(
        "--inhibitor",
        type=float,
        help="[I] — концентрація інгібітора (для режиму apparent)",
    )
    p_inh.add_argument(
        "--ki",
        type=float,
        help="Ki — константа інгібування (для apparent)",
    )
    p_inh.add_argument(
        "--inhibition-type",
        dest="inhibition_type",
        type=str,
        choices=["competitive", "noncompetitive", "uncompetitive", "mixed"],
        help="Тип інгібування (для apparent)",
    )
    p_inh.add_argument(
        "--alpha",
        type=float,
        help="α = Ki'/Ki для mixed (інакше ігнорується)",
    )
    p_inh.add_argument(
        "--vmax-app",
        dest="vmax_app",
        type=float,
        help="Vmax_app (для --classify)",
    )
    p_inh.add_argument(
        "--km-app",
        dest="km_app",
        type=float,
        help="Km_app (для --classify)",
    )
    p_inh.add_argument(
        "--tolerance",
        type=float,
        default=0.10,
        help="Відносний поріг 'не змінився' для classify (default: 0.10)",
    )

    # --- arrhenius (v0.11): Ea або Eyring ΔH/ΔS ---
    p_ar = subparsers.add_parser(
        "arrhenius",
        parents=[common],
        help="Arrhenius Ea або Eyring ΔH‡/ΔS‡ за T-залежністю k (v0.11)",
    )
    p_ar.add_argument(
        "--temps",
        nargs="+",
        type=str,
        required=True,
        help="Температури у Кельвінах (≥ 3)",
    )
    p_ar.add_argument(
        "--rates",
        nargs="+",
        type=str,
        required=True,
        help="Константи швидкості k (kcat або інша)",
    )
    p_ar.add_argument(
        "--method",
        type=str,
        choices=["arrhenius", "eyring"],
        default="arrhenius",
        help="Метод: arrhenius (Ea) або eyring (ΔH/ΔS) (default: arrhenius)",
    )

    # --- ki-fit (v0.14): глобальний fit Ki за v(S) при кількох [I] ---
    p_kif = subparsers.add_parser(
        "ki-fit",
        parents=[common],
        help="Fit Ki за даними v(S) при кількох [I] (v0.14)",
    )
    p_kif.add_argument(
        "--substrates",
        nargs="+",
        type=str,
        required=True,
        help="Концентрації [S] (усі точки всіх кривих разом)",
    )
    p_kif.add_argument(
        "--velocities",
        nargs="+",
        type=str,
        required=True,
        help="Швидкості v (паралельно --substrates)",
    )
    p_kif.add_argument(
        "--inhibitors",
        nargs="+",
        type=str,
        required=True,
        help="Концентрації [I] (паралельно; 0 = без інгібітора)",
    )
    p_kif.add_argument(
        "--inhibition-type",
        dest="inhibition_type",
        type=str,
        choices=["competitive", "noncompetitive", "uncompetitive"],
        default="competitive",
        help="Тип інгібування для моделі fit (default: competitive)",
    )

    # --- cheng-prusoff (v0.14): IC50 → Ki ---
    p_cp = subparsers.add_parser(
        "cheng-prusoff",
        parents=[common],
        help="IC50 → Ki за рівнянням Cheng-Prusoff (v0.14)",
    )
    p_cp.add_argument("--ic50", type=float, required=True, help="IC50 (> 0)")
    p_cp.add_argument(
        "--substrate", type=float, required=True, help="[S] у тесті (> 0)"
    )
    p_cp.add_argument("--km", type=float, required=True, help="Km (> 0)")
    p_cp.add_argument(
        "--inhibition-type",
        dest="inhibition_type",
        type=str,
        choices=["competitive", "noncompetitive", "uncompetitive", "mixed"],
        default="competitive",
        help="Тип інгібування (default: competitive)",
    )
    p_cp.add_argument(
        "--ki-prime",
        dest="ki_prime",
        type=float,
        help="Ki' = α·Ki для mixed (інакше α=∞ наближення)",
    )

    # --- hill (v0.14): кооперативна кінетика ---
    p_hl = subparsers.add_parser(
        "hill",
        parents=[common],
        help="Fit рівняння Хілла: кооперативна кінетика n, K0.5 (v0.14)",
    )
    p_hl.add_argument(
        "--substrates",
        nargs="+",
        type=str,
        required=True,
        help="Концентрації [S] (≥ 3, всі > 0)",
    )
    p_hl.add_argument(
        "--velocities",
        nargs="+",
        type=str,
        required=True,
        help="Швидкості v (паралельно --substrates)",
    )

    # --- cell-count (v0.12): гемоцитометр ---
    p_cc = subparsers.add_parser(
        "cell-count",
        parents=[common],
        help="Підрахунок клітин камерою Горяєва + життєздатність (v0.12)",
    )
    p_cc.add_argument(
        "--live",
        nargs="+",
        type=str,
        required=True,
        help="Живі (непофарбовані) у кожному квадраті",
    )
    p_cc.add_argument(
        "--dead",
        nargs="+",
        type=str,
        required=True,
        help="Мертві (сині Trypan) у кожному квадраті",
    )
    p_cc.add_argument(
        "--dilution",
        type=float,
        default=2.0,
        help="Розведення (default 2.0 — Trypan 1:1)",
    )
    p_cc.add_argument(
        "--volume",
        type=float,
        help="Об'єм суспензії (мл) для total_cells",
    )

    # --- doubling-time (v0.12) ---
    p_dt = subparsers.add_parser(
        "doubling-time",
        parents=[common],
        help="Час подвоєння та µ з ростового графіка (v0.12)",
    )
    p_dt.add_argument("--n0", type=float, required=True, help="Початкова к-сть")
    p_dt.add_argument("--n", type=float, required=True, help="Кінцева к-сть")
    p_dt.add_argument("--hours", type=float, required=True, help="Час (год)")

    # --- seeding (v0.12) ---
    p_sd = subparsers.add_parser(
        "seeding",
        parents=[common],
        help="Посів: скільки клітин і об'єм суспензії (v0.12)",
    )
    p_sd.add_argument(
        "--vessel",
        type=str,
        required=True,
        help="Посуд: T25/T75/T175/T225/6-well/12-well/24-well/96-well",
    )
    p_sd.add_argument(
        "--density",
        type=float,
        required=True,
        help="Клітин/см²",
    )
    p_sd.add_argument(
        "--stock-density",
        dest="stock_density",
        type=float,
        required=True,
        help="Густина суспензії (клітин/мл)",
    )
    p_sd.add_argument(
        "--medium",
        type=float,
        default=10.0,
        help="Об'єм середовища (мл)",
    )

    # --- freeze (v0.12) ---
    p_fr = subparsers.add_parser(
        "freeze",
        parents=[common],
        help="Рецепт freeze medium для кріопресервації (v0.12)",
    )
    p_fr.add_argument(
        "--total-cells",
        dest="total_cells",
        type=float,
        required=True,
        help="Загальна к-сть клітин для заморожування",
    )
    p_fr.add_argument("--vials", type=int, default=1, help="К-сть пробірок")
    p_fr.add_argument(
        "--dmso-pct",
        dest="dmso_pct",
        type=float,
        default=10.0,
        help="%% v/v DMSO (default 10)",
    )
    p_fr.add_argument(
        "--fbs-pct",
        dest="fbs_pct",
        type=float,
        default=90.0,
        help="%% v/v FBS (default 90; решта — medium)",
    )

    # --- moi (v0.12) ---
    p_moi = subparsers.add_parser(
        "moi",
        parents=[common],
        help="MOI (multiplicity of infection) + частка Poisson (v0.12)",
    )
    p_moi.add_argument(
        "--pfu-per-ml",
        dest="pfu_per_ml",
        type=float,
        required=True,
        help="Титр вірусу (PFU/мл)",
    )
    p_moi.add_argument(
        "--virus-volume",
        dest="virus_volume",
        type=float,
        required=True,
        help="Об'єм вірусу (мл)",
    )
    p_moi.add_argument(
        "--cell-count",
        dest="cell_count",
        type=float,
        required=True,
        help="К-сть клітин",
    )

    # --- pcr-mastermix (v0.12) ---
    p_mm = subparsers.add_parser(
        "pcr-mastermix",
        parents=[common],
        help="PCR mastermix на N реакцій (v0.12)",
    )
    p_mm.add_argument("--n-reactions", dest="n_reactions", type=int, required=True)
    p_mm.add_argument(
        "--reaction-vol",
        dest="reaction_vol",
        type=float,
        default=50.0,
        help="Об'єм реакції (мкл, default 50)",
    )
    p_mm.add_argument(
        "--overhang",
        type=float,
        default=10.0,
        help="%% запасу (default 10)",
    )
    p_mm.add_argument(
        "--template-vol",
        dest="template_vol",
        type=float,
        default=1.0,
        help="Об'єм шаблону на реакцію (мкл, default 1)",
    )

    # --- primer-dilution (v0.12) ---
    p_pd = subparsers.add_parser(
        "primer-dilution",
        parents=[common],
        help="Розведення праймера stock → working (v0.12)",
    )
    p_pd.add_argument("--stock", type=float, required=True, help="Stock (µM)")
    p_pd.add_argument("--target", type=float, required=True, help="Target (µM)")
    p_pd.add_argument(
        "--target-vol",
        dest="target_vol",
        type=float,
        required=True,
        help="Бажаний об'єм (мкл)",
    )

    # --- qpcr-ct (v0.12) ---
    p_qc = subparsers.add_parser(
        "qpcr-ct",
        parents=[common],
        help="Ct → концентрація за стандартною кривою (v0.12)",
    )
    p_qc.add_argument("--ct", type=float, required=True, help="Ct зразка")
    p_qc.add_argument(
        "--slope", type=float, required=True, help="Нахил (−3.32 для E=100%%)"
    )
    p_qc.add_argument(
        "--intercept",
        type=float,
        required=True,
        help="Перетин Ct vs log10(C)",
    )

    # --- fold-change (v0.12): ΔΔCt ---
    p_fc = subparsers.add_parser(
        "fold-change",
        parents=[common],
        help="ΔΔCt — відносна експресія (Livak/Pfaffl) (v0.12)",
    )
    p_fc.add_argument(
        "--ct-target-sample",
        dest="ct_target_sample",
        type=float,
        required=True,
        help="Ct target у sample",
    )
    p_fc.add_argument(
        "--ct-ref-sample",
        dest="ct_ref_sample",
        type=float,
        required=True,
        help="Ct reference у sample",
    )
    p_fc.add_argument(
        "--ct-target-control",
        dest="ct_target_control",
        type=float,
        required=True,
        help="Ct target у control",
    )
    p_fc.add_argument(
        "--ct-ref-control",
        dest="ct_ref_control",
        type=float,
        required=True,
        help="Ct reference у control",
    )
    p_fc.add_argument(
        "--eff-target",
        dest="eff_target",
        type=float,
        default=1.0,
        help="Ефективність target (1.0=100%%; ≠1 → Pfaffl)",
    )
    p_fc.add_argument(
        "--eff-ref",
        dest="eff_ref",
        type=float,
        default=1.0,
        help="Ефективність reference",
    )

    # --- gel-percent (v0.13): вибір %T за MW ---
    p_gp = subparsers.add_parser(
        "gel-percent",
        parents=[common],
        help="%% акриламіду за MW-діапазоном (Laemmli) (v0.13)",
    )
    p_gp.add_argument("--mw-min", dest="mw_min", type=float, required=True)
    p_gp.add_argument("--mw-max", dest="mw_max", type=float, required=True)

    # --- sds-recipe (v0.13): рецепт гелю ---
    p_sr = subparsers.add_parser(
        "sds-recipe",
        parents=[common],
        help="Рецепт resolving+stacking гелю SDS-PAGE (v0.13)",
    )
    p_sr.add_argument("--percent-t", dest="percent_t", type=float, required=True)
    p_sr.add_argument("--num-gels", dest="num_gels", type=int, default=1)
    p_sr.add_argument("--thickness", type=float, default=1.0, help="мм")
    p_sr.add_argument("--length", type=float, default=80.0, help="мм")
    p_sr.add_argument("--width", type=float, default=80.0, help="мм")

    # --- sample-buffer (v0.13): Laemmli SB ---
    p_sb = subparsers.add_parser(
        "sample-buffer",
        parents=[common],
        help="Рецепт Laemmli sample buffer 2×/4×/6× (v0.13)",
    )
    p_sb.add_argument(
        "--conc-x", dest="conc_x", type=int, required=True, choices=[2, 4, 6]
    )
    p_sb.add_argument("--volume", type=float, required=True, help="мкл")

    # --- sample-load (v0.13): об'єм для завантаження ---
    p_sl = subparsers.add_parser(
        "sample-load",
        parents=[common],
        help="Об'єм зразка + SB для завантаження у лунку (v0.13)",
    )
    p_sl.add_argument("--target-ug", dest="target_ug", type=float, required=True)
    p_sl.add_argument(
        "--sample-conc", dest="sample_conc", type=float, required=True, help="мг/мл"
    )
    p_sl.add_argument(
        "--sb-conc", dest="sb_conc", type=int, required=True, choices=[2, 4, 6]
    )
    p_sl.add_argument(
        "--total-load", dest="total_load", type=float, default=15.0, help="мкл"
    )

    # --- bradford (v0.13) ---
    p_bd = subparsers.add_parser(
        "bradford",
        parents=[common],
        help="Концентрація білка за Bradford (OD595 + крива) (v0.13)",
    )
    p_bd.add_argument(
        "--standards",
        type=str,
        required=True,
        help="Точки 'mass:od mass:od' напр. '1:0.07 5:0.27 10:0.52'",
    )
    p_bd.add_argument("--od", type=float, required=True, help="OD595 зразка")
    p_bd.add_argument(
        "--sample-vol", dest="sample_vol", type=float, default=10.0, help="мкл"
    )
    p_bd.add_argument(
        "--assay-vol", dest="assay_vol", type=float, default=1.0, help="мл"
    )
    p_bd.add_argument("--dilution", type=float, default=1.0)

    # --- bca (v0.13) ---
    p_bc = subparsers.add_parser(
        "bca",
        parents=[common],
        help="Концентрація білка за BCA (OD562 + 4PL крива) (v0.13)",
    )
    p_bc.add_argument(
        "--standards",
        type=str,
        required=True,
        help="Точки 'conc:od ...' напр. '20:0.1 100:0.5 500:1.2'",
    )
    p_bc.add_argument("--od", type=float, required=True, help="OD562 зразка")
    p_bc.add_argument("--dilution", type=float, default=1.0)

    # --- ppm-to-molarity (v0.13) ---
    p_pm = subparsers.add_parser(
        "ppm-to-molarity",
        parents=[common],
        help="Перерахунок ppm → молярність (v0.13)",
    )
    p_pm.add_argument("--ppm", type=float, required=True)
    p_pm.add_argument("--mw", type=float, required=True, help="г/моль")
    p_pm.add_argument("--density", type=float, default=1.0, help="г/мл")

    # --- pct-to-molarity (v0.13) ---
    p_pw = subparsers.add_parser(
        "pct-to-molarity",
        parents=[common],
        help="Перерахунок %%w/v ↔ молярність (v0.13)",
    )
    p_pw.add_argument(
        "--direction",
        choices=["to-molarity", "to-pct"],
        required=True,
    )
    p_pw.add_argument(
        "--pct", type=float, required=True, help="%% або M (залежно від direction)"
    )
    p_pw.add_argument("--mw", type=float, required=True, help="г/моль")

    # --- specific-activity (v0.13) ---
    p_sa = subparsers.add_parser(
        "specific-activity",
        parents=[common],
        help="Питома активність ферменту (U/мг) (v0.13)",
    )
    p_sa.add_argument("--activity", type=float, required=True, help="µmol/хв")
    p_sa.add_argument("--mass", type=float, required=True, help="мг білка")

    # --- elisa-coat (v0.13) ---
    p_ec = subparsers.add_parser(
        "elisa-coat",
        parents=[common],
        help="Коатинг ELISA планшета антигеном (v0.13)",
    )
    p_ec.add_argument(
        "--target-conc", dest="target_conc", type=float, required=True, help="µg/мл"
    )
    p_ec.add_argument("--wells", type=int, required=True)
    p_ec.add_argument("--stock", type=float, required=True, help="мг/мл")
    p_ec.add_argument(
        "--vol-per-well", dest="vol_per_well", type=float, default=100.0, help="мкл"
    )

    # --- antibody-dilution (v0.13) ---
    p_ad = subparsers.add_parser(
        "antibody-dilution",
        parents=[common],
        help="Розведення первинного/вторинного антитіла (v0.13)",
    )
    p_ad.add_argument("--stock", type=float, required=True, help="мг/мл")
    p_ad.add_argument("--dilution", type=int, required=True, help="1:k")
    p_ad.add_argument("--volume", type=float, required=True, help="мкл")

    # --- blocker (v0.13) ---
    p_bl = subparsers.add_parser(
        "blocker",
        parents=[common],
        help="Блокуючий буфер для ELISA/Western (v0.13)",
    )
    p_bl.add_argument(
        "--blocker-type",
        dest="blocker_type",
        type=str,
        required=True,
        choices=["BSA", "skim_milk", "milk"],
    )
    p_bl.add_argument("--pct", type=float, required=True)
    p_bl.add_argument("--volume", type=float, required=True, help="мл")

    return parser


COMPUTE = {
    "units": compute_units,
    "dilution": compute_dilution,
    "serial": compute_serial,
    "buffer": compute_buffer,
    "buffer-recipe": compute_buffer_recipe,
    "capacity": compute_capacity,
    "ionic": compute_ionic,
    "osm": compute_osm,
    "normality": compute_normality,
    "percent": compute_percent,
    "nucleic": compute_nucleic,
    "oligo": compute_oligo,
    "anneal": compute_anneal,
    "protein": compute_protein,
    "stats": compute_stats,
    "4pl": compute_4pl,
    "lod-loq": compute_lod_loq,
    "cv": compute_cv,
    "grubbs": compute_grubbs,
    "dixon": compute_dixon,
    "propagation": compute_propagation,
    "normality-test": compute_normality_test,
    "kinetics": compute_kinetics,
    "lb-plot": compute_lb_plot,
    "kcat": compute_kcat,
    "inhibition": compute_inhibition,
    "arrhenius": compute_arrhenius,
    "ki-fit": compute_ki_fit,
    "cheng-prusoff": compute_cheng_prusoff,
    "hill": compute_hill,
    "cell-count": compute_cell_count,
    "doubling-time": compute_doubling_time,
    "seeding": compute_seeding,
    "freeze": compute_freeze,
    "moi": compute_moi,
    "pcr-mastermix": compute_pcr_mastermix,
    "primer-dilution": compute_primer_dilution,
    "qpcr-ct": compute_qpcr_ct,
    "fold-change": compute_fold_change,
    "gel-percent": compute_gel_percent,
    "sds-recipe": compute_sds_recipe,
    "sample-buffer": compute_sample_buffer,
    "sample-load": compute_sample_load,
    "bradford": compute_bradford,
    "bca": compute_bca,
    "ppm-to-molarity": compute_ppm_to_molarity,
    "pct-to-molarity": compute_pct_to_molarity,
    "specific-activity": compute_specific_activity,
    "elisa-coat": compute_elisa_coat,
    "antibody-dilution": compute_antibody_dilution,
    "blocker": compute_blocker,
}
RENDER = {
    "units": render_units,
    "dilution": render_dilution,
    "serial": render_serial,
    "buffer": render_buffer,
    "buffer-recipe": render_buffer_recipe,
    "capacity": render_capacity,
    "ionic": render_ionic,
    "osm": render_osm,
    "normality": render_normality,
    "percent": render_percent,
    "nucleic": render_nucleic,
    "oligo": render_oligo,
    "anneal": render_anneal,
    "protein": render_protein,
    "stats": render_stats,
    "4pl": render_4pl,
    "lod-loq": render_lod_loq,
    "cv": render_cv,
    "grubbs": render_grubbs,
    "dixon": render_dixon,
    "propagation": render_propagation,
    "normality-test": render_normality_test,
    "kinetics": render_kinetics,
    "lb-plot": render_lb_plot,
    "kcat": render_kcat,
    "inhibition": render_inhibition,
    "arrhenius": render_arrhenius,
    "ki-fit": render_ki_fit,
    "cheng-prusoff": render_cheng_prusoff,
    "hill": render_hill,
    "cell-count": render_cell_count,
    "doubling-time": render_doubling_time,
    "seeding": render_seeding,
    "freeze": render_freeze,
    "moi": render_moi,
    "pcr-mastermix": render_pcr_mastermix,
    "primer-dilution": render_primer_dilution,
    "qpcr-ct": render_qpcr_ct,
    "fold-change": render_fold_change,
    "gel-percent": render_gel_percent,
    "sds-recipe": render_sds_recipe,
    "sample-buffer": render_sample_buffer,
    "sample-load": render_sample_load,
    "bradford": render_bradford,
    "bca": render_bca,
    "ppm-to-molarity": render_ppm_to_molarity,
    "pct-to-molarity": render_pct_to_molarity,
    "specific-activity": render_specific_activity,
    "elisa-coat": render_elisa_coat,
    "antibody-dilution": render_antibody_dilution,
    "blocker": render_blocker,
}


def main():
    parser = build_parser()
    args = parser.parse_args()

    if not args.command:
        parser.print_help()
        sys.exit(1)

    try:
        result = COMPUTE[args.command](args)
    except BioChemError as e:
        # Помилки теж частина контракту: у JSON-режимі вони машиночитні.
        if getattr(args, "json", False):
            print(json.dumps({"error": str(e)}, ensure_ascii=False), file=sys.stderr)
        else:
            print(f"ПОМИЛКА: {e}", file=sys.stderr)
        sys.exit(1)

    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        RENDER[args.command](result)


if __name__ == "__main__":
    main()
