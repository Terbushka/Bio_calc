"""Тести для модуля solutions: розведення, серійні розведення, буфери.

Стратегія:
- параметризовані значення + ручні розрахунки;
- тести-інваріанти: геометрична прогресія концентрацій,
  сума об'ємів у пробірці, сума об'ємів компонентів буфера;
- усі шляхи помилок з перевіркою КОНКРЕТНИХ типів винятків.

Зміни v0.3: serial_dilution повертає TubeResult (frozen dataclass),
тому доступ до полів — через атрибути (s.concentration), а не ключі
словника (s["concentration"]).

Зміни v0.9: тести для бібліотеки pKa, буферної ємності (β_max = 0.576·C),
іонної сили (фізіологічний PBS ~0.16 M), осмолярності (0.9% NaCl = 308
мОсм/л), normality, % (w/v, v/v, w/w) та готових рецептів PBS/TAE/TBE/
TE/LB/SSC з незалежною перевіркою мас компонентів.
"""

import dataclasses

import pytest

from biochem_calc.exceptions import InvalidParameterError, InvalidRatioError
from biochem_calc.solutions import (
    BufferCapacity,
    BufferRecipe,
    StandardRecipe,
    TubeResult,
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

# ---------- dilution_c1v1 ----------


@pytest.mark.parametrize(
    "c1, c2, v2, expected",
    [
        (10.0, 1.0, 100.0, 10.0),  # класика: 10x сток -> 1x
        (5.0, 2.5, 50.0, 25.0),  # половинне розведення
        (1.0, 1.0, 100.0, 100.0),  # C2 = C1: нічого не розбавляємо
        (10.0, 1.0, 1000.0, 100.0),  # масштабування об'єму
    ],
)
def test_dilution_values(c1, c2, v2, expected):
    assert dilution_c1v1(c1, c2, v2) == pytest.approx(expected)


def test_dilution_impossible_concentration():
    """C2 > C1 неможливо отримати розведенням — має впасти."""
    with pytest.raises(InvalidParameterError, match="Неможливо отримати"):
        dilution_c1v1(c1=1.0, c2=10.0, v2=100.0)


@pytest.mark.parametrize(
    "c1, c2, v2",
    [
        (0.0, 1.0, 100.0),  # нульовий сток
        (-10.0, 1.0, 100.0),  # від'ємний сток
        (10.0, 1.0, 0.0),  # нульовий об'єм
        (10.0, 1.0, -50.0),  # від'ємний об'єм
    ],
)
def test_dilution_invalid_inputs(c1, c2, v2):
    with pytest.raises(InvalidParameterError):
        dilution_c1v1(c1, c2, v2)


# ---------- serial_dilution ----------


def test_serial_two_fold():
    """1:2 серія з 4 пробірок: 1000, 500, 250, 125."""
    series = serial_dilution(start_conc=1000.0, ratio="1:2", steps=4)
    assert [s.concentration for s in series] == [1000.0, 500.0, 250.0, 125.0]


def test_serial_returns_tube_results():
    """v0.3: елементи серії — об'єкти TubeResult з іменованими полями."""
    series = serial_dilution(100.0, "1:2", steps=3)
    assert all(isinstance(t, TubeResult) for t in series)
    assert [t.tube for t in series] == [1, 2, 3]


def test_serial_ten_fold_volumes():
    """1:10 у пробірках по 200 мкл: переносимо 20 мкл + 180 мкл буфера."""
    series = serial_dilution(100.0, "1:10", steps=3, volume_per_tube=200.0)
    assert series[1].transfer_volume == 20.0
    assert series[1].buffer_volume == 180.0
    assert series[2].concentration == 1.0


def test_serial_first_tube_is_stock():
    """Перша пробірка — чистий сток: 0 буфера, повний об'єм."""
    series = serial_dilution(500.0, "1:5", steps=3, volume_per_tube=100.0)
    assert series[0].concentration == 500.0
    assert series[0].buffer_volume == 0.0
    assert series[0].transfer_volume == 100.0


def test_serial_geometric_progression():
    """Інваріант: c[i+1].concentration / c[i].concentration == factor."""
    factor = 1.0 / 3.0
    series = serial_dilution(start_conc=900.0, ratio="1:3", steps=5)
    for prev, curr in zip(series, series[1:], strict=False):
        assert curr.concentration / prev.concentration == pytest.approx(factor)


def test_serial_volumes_sum_to_total():
    """Інваріант: transfer + buffer == volume_per_tube у кожній пробірці."""
    series = serial_dilution(100.0, "1:4", steps=6, volume_per_tube=120.0)
    for tube in series[1:]:
        assert tube.transfer_volume + tube.buffer_volume == pytest.approx(120.0)


def test_tube_result_is_frozen():
    """Іммутабельність: перезапис поля готового результату падає одразу.

    Це захист від тихої псевдофізики: поміняти концентрацію в розрахованій
    пробірці і забути про це — класичний спосіб зіпсувати протокол.
    """
    tube = serial_dilution(100.0, "1:2", steps=2)[0]
    with pytest.raises(dataclasses.FrozenInstanceError):
        tube.concentration = 999.0


@pytest.mark.parametrize(
    "ratio",
    [
        "banana",  # взагалі не ratio
        "1:2:3",  # три частини
        "1:0",  # нульовий знаменник
        "0:5",  # нульовий чисельник
        "2:1",  # концентрування, а не розведення
        "1:1",  # factor = 1: не розведення
        "",  # порожній рядок
    ],
)
def test_serial_invalid_ratios(ratio):
    with pytest.raises(InvalidRatioError):
        serial_dilution(100.0, ratio, steps=5)


def test_serial_invalid_conc_steps_volume():
    with pytest.raises(InvalidParameterError):
        serial_dilution(0.0, "1:2", steps=3)  # нульова конц.
    with pytest.raises(InvalidParameterError):
        serial_dilution(-100.0, "1:2", steps=3)  # від'ємна конц.
    with pytest.raises(InvalidParameterError):
        serial_dilution(100.0, "1:2", steps=1)  # одна пробірка
    with pytest.raises(InvalidParameterError):
        serial_dilution(100.0, "1:2", steps=3, volume_per_tube=0.0)  # нульовий об'єм


# ---------- henderson_hasselbalch ----------


def test_buffer_pka_equals_ph():
    """При pH = pKa — рівновага 50/50."""
    v_base, v_acid = henderson_hasselbalch(7.0, 7.0, 0.1, 1.0)
    assert v_base == pytest.approx(v_acid)
    assert v_base == pytest.approx(0.5)


def test_buffer_one_unit_above_pka():
    """pH = pKa + 1: ratio = 10, частка основи = 10/11."""
    v_base, v_acid = henderson_hasselbalch(8.0, 7.0, 0.1, 1.0)
    assert v_base > v_acid
    assert v_base == pytest.approx(10.0 / 11.0, rel=1e-5)


def test_buffer_one_unit_below_pka():
    """pH = pKa - 1: ratio = 0.1, частка основи = 1/11."""
    v_base, v_acid = henderson_hasselbalch(6.0, 7.0, 0.1, 1.0)
    assert v_base < v_acid
    assert v_base == pytest.approx(1.0 / 11.0, rel=1e-5)


def test_buffer_volumes_sum_to_total():
    """Інваріант: v_base + v_acid == v_total."""
    v_base, v_acid = henderson_hasselbalch(7.4, 8.06, 0.05, 2.0)
    assert v_base + v_acid == pytest.approx(2.0)


def test_buffer_invalid_concentration():
    with pytest.raises(InvalidParameterError):
        henderson_hasselbalch(7.0, 7.0, 0.0, 1.0)


# ---------- buffer_recipe ----------


def test_buffer_recipe_tris_masses():
    """Tris pH 8.0 (pKa 8.06), 0.1 M, 1 л: 8.42 г Tris-HCl + 5.64 г Tris base.

    Очікувані значення пораховані незалежно (частки ГХ × моль × MW)
    і зашиті константами, щоб тест не був циркулярним.
    """
    recipe = buffer_recipe(8.0, 8.06, 0.1, 1.0, mw_acid=157.6, mw_base=121.14)
    assert recipe.mass_acid_g == pytest.approx(8.4235, rel=1e-3)
    assert recipe.mass_base_g == pytest.approx(5.6393, rel=1e-3)
    assert recipe.fraction_acid == pytest.approx(0.53448, rel=1e-3)
    assert recipe.fraction_base == pytest.approx(0.46552, rel=1e-3)


def test_buffer_recipe_fractions_sum_to_one():
    """Інваріант: молярні частки форм завжди дають 1."""
    recipe = buffer_recipe(7.4, 8.06, 0.05, 2.0, mw_acid=157.6, mw_base=121.14)
    assert recipe.fraction_acid + recipe.fraction_base == pytest.approx(1.0)


def test_buffer_recipe_returns_frozen_dataclass():
    recipe = buffer_recipe(8.0, 8.06, 0.1, 1.0, 157.6, 121.14)
    assert isinstance(recipe, BufferRecipe)
    with pytest.raises(dataclasses.FrozenInstanceError):
        recipe.mass_base_g = 999.0


@pytest.mark.parametrize("mw_acid, mw_base", [(0.0, 121.14), (157.6, -1.0)])
def test_buffer_recipe_rejects_bad_mw(mw_acid, mw_base):
    with pytest.raises(InvalidParameterError):
        buffer_recipe(8.0, 8.06, 0.1, 1.0, mw_acid, mw_base)


def test_buffer_recipe_propagates_hh_validation():
    """Некоректні параметри ловляться через henderson_hasselbalch."""
    with pytest.raises(InvalidParameterError):
        buffer_recipe(8.0, 8.06, 0.0, 1.0, 157.6, 121.14)


# ============================================================================
# v0.9 — бібліотека pKa, ємність, іонна сила, осмолярність, normality, %
# ============================================================================


# ---------- buffer_pka ----------


@pytest.mark.parametrize(
    "name, expected",
    [
        ("tris", 8.06),
        ("TRIS", 8.06),  # case-insensitive
        ("hepes", 7.55),
        ("acetate", 4.76),
        ("phosphate", 7.21),
        ("mops", 7.20),
        ("pipes", 6.76),
        ("mes", 6.10),
        ("glycine", 9.78),
        ("borate", 9.24),
        ("carbonate", 10.33),
        ("bicarbonate", 6.35),
        ("citrate", 3.13),
    ],
)
def test_buffer_pka_values(name, expected):
    assert buffer_pka(name) == pytest.approx(expected)


def test_buffer_pka_unknown():
    with pytest.raises(InvalidParameterError, match="Невідомий буфер"):
        buffer_pka("tev_buffer")


def test_buffer_pka_error_lists_available():
    """Повідомлення про помилку перераховує доступні ключі."""
    with pytest.raises(InvalidParameterError, match="tris"):
        buffer_pka("xxx")


# ---------- buffer_capacity ----------


def test_capacity_max_at_pka():
    """β_max = 0.576 · C_total (виведення Van Slyke 1922)."""
    beta = buffer_capacity(8.06, 8.06, 0.025)
    assert beta.beta == pytest.approx(0.576 * 0.025, rel=1e-3)


def test_capacity_drops_at_pka_plus_one():
    """При pH = pKa ± 1 β падає до ~33% від β_max (межа ефективного діапазону).

    Аналітично: при pH = pKa+1 [H+] = Ka/10, β = 2.303·C·Ka²/10 / (1.1·Ka)² =
    2.303·C/12.1 = 0.190·C; β_max = 0.576·C → ratio = 0.330. Це фізична
    межа "ефективного діапазону" pKa ± 1: поза ним β < 1/3 β_max і падає
    стрімко. Поширене правило «±1 pH» саме звідси — не «10%», а «третина».
    """
    beta_max = buffer_capacity(8.06, 8.06, 0.025).beta
    beta_off = buffer_capacity(9.06, 8.06, 0.025).beta
    ratio = beta_off / beta_max
    assert 0.32 < ratio < 0.34  # ~33% (точне 0.3306)


def test_capacity_scales_linearly_with_concentration():
    """β ∝ C_total при тому самому pH."""
    b1 = buffer_capacity(8.0, 8.06, 0.025).beta
    b2 = buffer_capacity(8.0, 8.06, 0.05).beta
    assert b2 / b1 == pytest.approx(2.0)


def test_capacity_symmetric_around_pka():
    """β(pKa + δ) == β(pKa - δ) — крива ємності симетрична."""
    b_plus = buffer_capacity(8.56, 8.06, 0.025).beta
    b_minus = buffer_capacity(7.56, 8.06, 0.025).beta
    assert b_plus == pytest.approx(b_minus)


def test_capacity_rating_low_moderate_high():
    """Рейтинг: <0.005 low, <0.02 moderate, інакше high."""
    low = buffer_capacity(8.06, 8.06, 0.005)  # 0.576*0.005 = 0.00288
    assert low.rating == "low"
    mod = buffer_capacity(8.06, 8.06, 0.025)  # 0.0144
    assert mod.rating == "moderate"
    high = buffer_capacity(8.06, 8.06, 0.05)  # 0.0288
    assert high.rating == "high"


def test_capacity_rejects_zero_concentration():
    with pytest.raises(InvalidParameterError, match="Концентрація буфера"):
        buffer_capacity(8.0, 8.06, 0.0)


def test_capacity_returns_dataclass():
    b = buffer_capacity(7.5, 7.2, 0.05)
    assert isinstance(b, BufferCapacity)
    assert hasattr(b, "beta")
    assert hasattr(b, "rating")


# ---------- ionic_strength ----------


def test_ionic_strength_nacl_154mm():
    """154 мМ NaCl → I = 0.5·(0.154·1² + 0.154·1²) = 0.154 M (фізіологічний)."""
    assert ionic_strength({"Na+": 0.154, "Cl-": 0.154}) == pytest.approx(0.154)


def test_ionic_strength_cacl2():
    """10 мМ CaCl2 → 3 іони, Ca2+ має z²=4: I = 0.5·(0.01·4 + 0.02·1) = 0.03."""
    assert ionic_strength({"Ca2+": 0.01, "Cl-": 0.02}) == pytest.approx(0.03)


def test_ionic_strength_pbs():
    """PBS: ~137 NaCl + 2.7 KCl + 10 phosphate — I ≈ 0.16 M."""
    ionic = ionic_strength(
        {"Na+": 0.137, "Cl-": 0.137, "K+": 0.0027, "H2PO4-": 0.0018, "HPO4^2-": 0.01}
    )
    assert 0.14 < ionic < 0.18


def test_ionic_strength_custom_charges():
    """Можна передати свій словник зарядів (напр. для органічних іонів)."""
    custom = {"M+": 1, "X2-": -2}
    # 0.1 M M2X: 0.2 M M+ + 0.1 M X2- → I = 0.5·(0.2·1 + 0.1·4) = 0.3
    assert ionic_strength({"M+": 0.2, "X2-": 0.1}, charges=custom) == pytest.approx(0.3)


def test_ionic_strength_rejects_unknown_ion():
    with pytest.raises(InvalidParameterError, match="Невідомий заряд"):
        ionic_strength({"UnknownIon": 0.1})


def test_ionic_strength_rejects_negative_concentration():
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        ionic_strength({"Na+": -0.1, "Cl-": 0.1})


# ---------- osmolarity ----------


def test_osmolarity_nacl_154mm_isotonic():
    """0.9% NaCl = 154 мМ, 2 частинки → 308 мОсм/л (ізотонічний)."""
    assert osmolarity({"NaCl": (0.154, 2)}) == pytest.approx(308.0, rel=1e-3)


def test_osmolarity_glucose_non_electrolyte():
    """5% глюкози = 278 мМ, 1 частинка → 278 мОсм/л (ізотонічний)."""
    assert osmolarity({"glucose": (0.278, 1)}) == pytest.approx(278.0, rel=1e-3)


def test_osmolarity_cacl2_three_particles():
    """10 мМ CaCl2 → 3 частинки × 0.01 = 30 мОсм/л."""
    assert osmolarity({"CaCl2": (0.01, 3)}) == pytest.approx(30.0)


def test_osmolarity_mixture():
    """Ringer-лактат: 130 Na+ (1) + 109 Cl- (1) + 4 K+ + 1.5 Ca2+ (3) → ~254."""
    osm = osmolarity(
        {
            "NaCl": (0.130, 2),
            "KCl": (0.004, 2),
            "CaCl2": (0.0015, 3),
            "glucose": (0.0556, 1),
        }
    )
    # 260 + 8 + 4.5 + 55.6 = 328 мОсм/л
    assert osm == pytest.approx(328.1, rel=1e-2)


def test_osmolarity_rejects_empty():
    with pytest.raises(InvalidParameterError, match="порожній"):
        osmolarity({})


def test_osmolarity_rejects_negative():
    with pytest.raises(InvalidParameterError, match="від'ємною"):
        osmolarity({"NaCl": (-0.1, 2)})


def test_osmolarity_rejects_zero_particles():
    with pytest.raises(InvalidParameterError, match="частинок"):
        osmolarity({"NaCl": (0.1, 0)})


# ---------- normality ----------


@pytest.mark.parametrize(
    "molarity, eq, expected",
    [
        (0.1, 2, 0.2),  # H2SO4
        (0.1, 1, 0.1),  # HCl
        (0.5, 5, 2.5),  # KMnO4 (кислий)
        (1.0, 3, 3.0),  # AlCl3 за катіоном
        (0.0, 2, 0.0),  # нульова концентрація — ОК
    ],
)
def test_normality_values(molarity, eq, expected):
    assert normality(molarity, eq) == pytest.approx(expected)


def test_normality_rejects_negative_molarity():
    with pytest.raises(InvalidParameterError, match="Молярність"):
        normality(-0.1, 2)


def test_normality_rejects_zero_equivalents():
    with pytest.raises(InvalidParameterError, match="еквівалентів"):
        normality(0.1, 0)


# ---------- percent_wv / vv / ww ----------


@pytest.mark.parametrize(
    "mass_g, vol_ml, expected",
    [
        (5.0, 100.0, 5.0),  # 5% глюкоза
        (0.9, 100.0, 0.9),  # 0.9% NaCl (фізіологічний)
        (10.0, 1000.0, 1.0),  # 1% SDS
        (0.0, 100.0, 0.0),  # бланк
    ],
)
def test_percent_wv(mass_g, vol_ml, expected):
    assert percent_wv(mass_g, vol_ml) == pytest.approx(expected)


def test_percent_wv_rejects_zero_volume():
    with pytest.raises(InvalidParameterError, match="Об'єм"):
        percent_wv(5.0, 0.0)


def test_percent_wv_rejects_negative_mass():
    with pytest.raises(InvalidParameterError, match="Маса"):
        percent_wv(-1.0, 100.0)


@pytest.mark.parametrize(
    "v_solute, v_total, expected",
    [
        (70.0, 100.0, 70.0),  # 70% етанол
        (10.0, 100.0, 10.0),
        (1.0, 1000.0, 0.1),  # 0.1% Tween
        (0.0, 100.0, 0.0),
    ],
)
def test_percent_vv(v_solute, v_total, expected):
    assert percent_vv(v_solute, v_total) == pytest.approx(expected)


def test_percent_vv_rejects_solute_exceeds_total():
    with pytest.raises(InvalidParameterError, match="перевищувати"):
        percent_vv(150.0, 100.0)


def test_percent_vv_rejects_zero_total():
    with pytest.raises(InvalidParameterError, match="Загальний об'єм"):
        percent_vv(10.0, 0.0)


@pytest.mark.parametrize(
    "m_solute, m_total, expected",
    [
        (98.0, 100.0, 98.0),  # концентрована H2SO4
        (30.0, 100.0, 30.0),  # 30% H2O2
        (5.0, 1000.0, 0.5),  # 0.5% розчин
        (0.0, 100.0, 0.0),
    ],
)
def test_percent_ww(m_solute, m_total, expected):
    assert percent_ww(m_solute, m_total) == pytest.approx(expected)


def test_percent_ww_rejects_solute_exceeds_total():
    with pytest.raises(InvalidParameterError, match="перевищувати"):
        percent_ww(150.0, 100.0)


def test_percent_ww_rejects_zero_total():
    with pytest.raises(InvalidParameterError, match="Загальна маса"):
        percent_ww(10.0, 0.0)


# ---------- get_standard_buffer ----------


@pytest.mark.parametrize("name", ["PBS", "TAE", "TBE", "TE", "LB", "SSC"])
def test_standard_buffer_returns_recipe(name):
    r = get_standard_buffer(name)
    assert isinstance(r, StandardRecipe)
    assert r.name == name
    assert r.scale_factor == 1.0
    assert len(r.components) >= 2
    # scaled_masses == components при scale=1.0
    for k, v in r.components.items():
        assert r.scaled_masses[k] == pytest.approx(v)


@pytest.mark.parametrize("name", ["pbs", "Tae", "tbe", "LB"])
def test_standard_buffer_case_insensitive(name):
    r = get_standard_buffer(name)
    assert r.name == name.upper()


def test_standard_buffer_pbs_components():
    """PBS на 1 Л: 8 г NaCl + 0.2 г KCl + 1.44 г Na2HPO4 + 0.24 г KH2PO4."""
    r = get_standard_buffer("PBS")
    assert r.target_pH == pytest.approx(7.4)
    assert r.components["nacl"] == pytest.approx(8.0)
    assert r.components["kcl"] == pytest.approx(0.2)
    assert r.components["na2hpo4"] == pytest.approx(1.44)
    assert r.components["kh2po4"] == pytest.approx(0.24)


def test_standard_buffer_tae_components():
    """TAE 1×: 4.84 г Tris + 1.14 г glacial acetic + 0.372 г EDTA."""
    r = get_standard_buffer("TAE")
    assert r.target_pH == pytest.approx(8.3)
    assert r.components["tris_base"] == pytest.approx(4.84)
    assert r.components["glacial_acetic"] == pytest.approx(1.14)
    assert r.components["edta_2na"] == pytest.approx(0.372)


def test_standard_buffer_scales_to_volume():
    """500 мл PBS = половина мас від 1 Л."""
    r = get_standard_buffer("PBS", 0.5)
    assert r.scale_factor == 0.5
    assert r.scaled_masses["nacl"] == pytest.approx(4.0)  # 8.0 / 2
    assert r.scaled_masses["kcl"] == pytest.approx(0.1)


def test_standard_buffer_lb_components():
    """LB на 1 Л: 10 г триптон + 5 г дріжджовий екстракт + 10 г NaCl."""
    r = get_standard_buffer("LB")
    assert r.target_pH == pytest.approx(7.0)
    assert r.components["tryptone"] == pytest.approx(10.0)
    assert r.components["yeast_extract"] == pytest.approx(5.0)
    assert r.components["nacl"] == pytest.approx(10.0)


def test_standard_buffer_ssc_components():
    """20× SSC на 1 Л: 175.3 г NaCl + 88.2 г цитрат дигідрат."""
    r = get_standard_buffer("SSC")
    assert r.target_pH == pytest.approx(7.0)
    assert r.components["nacl"] == pytest.approx(175.3)
    assert r.components["sodium_citrate_dihydrate"] == pytest.approx(88.2)


def test_standard_buffer_rejects_unknown():
    with pytest.raises(InvalidParameterError, match="Невідомий буфер"):
        get_standard_buffer("HEPES")


def test_standard_buffer_rejects_zero_volume():
    with pytest.raises(InvalidParameterError, match="Об'єм"):
        get_standard_buffer("PBS", 0.0)


def test_standard_buffer_rejects_negative_volume():
    with pytest.raises(InvalidParameterError, match="Об'єм"):
        get_standard_buffer("PBS", -1.0)


# ---------- v0.13: перерахунок концентрацій ----------


def test_ppm_to_molarity_basic():
    """100 ppm NaCl (MW 58.44) → 1.71 mM."""
    m = ppm_to_molarity(100, 58.44)
    assert m == pytest.approx(0.001711, rel=1e-3)
    assert m * 1000 == pytest.approx(1.711, rel=1e-3)


def test_ppm_to_molarity_density_correction():
    """Для не-водних розчинів густина ≠ 1."""
    m_water = ppm_to_molarity(100, 58.44, density_g_ml=1.0)
    m_dense = ppm_to_molarity(100, 58.44, density_g_ml=1.2)
    assert m_dense == pytest.approx(1.2 * m_water)


def test_ppm_to_molarity_zero_ppm():
    assert ppm_to_molarity(0, 58.44) == pytest.approx(0.0)


def test_ppm_to_molarity_rejects_negative():
    with pytest.raises(InvalidParameterError, match="ppm"):
        ppm_to_molarity(-1, 58.44)


def test_ppm_to_molarity_rejects_zero_mw():
    with pytest.raises(InvalidParameterError, match="mw_g_mol"):
        ppm_to_molarity(100, 0)


def test_pct_wv_to_molarity_basic():
    """0.9% NaCl → 154 mM (фізіологічний розчин)."""
    m = pct_wv_to_molarity(0.9, 58.44)
    assert m == pytest.approx(0.154, rel=1e-3)


def test_pct_wv_to_molarity_zero():
    assert pct_wv_to_molarity(0, 58.44) == pytest.approx(0.0)


def test_pct_wv_to_molarity_rejects_negative():
    with pytest.raises(InvalidParameterError, match="pct_wv"):
        pct_wv_to_molarity(-0.1, 58.44)


def test_pct_wv_to_molarity_rejects_zero_mw():
    with pytest.raises(InvalidParameterError, match="mw_g_mol"):
        pct_wv_to_molarity(1.0, 0)


def test_molarity_to_pct_wv_basic():
    """0.154 M NaCl → 0.9%."""
    pct = molarity_to_pct_wv(0.154, 58.44)
    assert pct == pytest.approx(0.9, abs=1e-3)


def test_molarity_pct_wv_round_trip():
    """%wv → M → %wv повертає початкове."""
    for pct in [0.1, 0.9, 5.0, 10.0]:
        for mw in [58.44, 180.16, 1000.0]:
            m = pct_wv_to_molarity(pct, mw)
            pct_back = molarity_to_pct_wv(m, mw)
            assert pct_back == pytest.approx(pct, rel=1e-6)


def test_molarity_to_pct_wv_rejects_negative():
    with pytest.raises(InvalidParameterError, match="molarity_m"):
        molarity_to_pct_wv(-0.1, 58.44)


def test_specific_activity_basic():
    """5 µmol/min у 0.2 мг → 25 U/мг."""
    sa = specific_activity(5.0, 0.2)
    assert sa == pytest.approx(25.0)


def test_specific_activity_zero_activity():
    assert specific_activity(0.0, 1.0) == pytest.approx(0.0)


def test_specific_activity_rejects_negative_activity():
    with pytest.raises(InvalidParameterError, match="activity"):
        specific_activity(-1.0, 0.2)


def test_specific_activity_rejects_zero_mass():
    with pytest.raises(InvalidParameterError, match="mass_mg"):
        specific_activity(5.0, 0.0)
