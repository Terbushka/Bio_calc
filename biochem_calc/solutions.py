"""Розрахунки розчинів: розведення, серійні розведення, буфери.

v0.3: серійне розведення повертає об'єкти TubeResult (frozen dataclass)
замість "сліпих" словників: IDE підказує поля, опечатка в імені поля
стає помилкою ще на етапі розробки, а не тихим KeyError у місці виклику.

v0.9: бібліотека pKa/MW стандартних буферів, готові рецепти
PBS/TAE/TBE/TE/LB/SSC (на 1 Л), буферна ємність, іонна сила, осмолярність,
normality та % розчини (w/v, v/v, w/w).
"""

from dataclasses import dataclass, field

from biochem_calc.core import (
    BUFFER_PKA,
    ION_CHARGES,
    STANDARD_BUFFER_RECIPES,
)
from biochem_calc.exceptions import InvalidParameterError, InvalidRatioError


@dataclass(frozen=True)
class TubeResult:
    """Одна пробірка серійного розведення.

    frozen=True робить об'єкт іммутабельним: концентрацію готового
    розрахунку не можна випадково перезаписати — та сама дисципліна,
    що й константи в core.py, тільки на рівні об'єктів.
    """

    tube: int  # номер пробірки, починаючи з 1
    concentration: float  # концентрація (в одиницях start_conc)
    transfer_volume: float  # об'єм переносу з попередньої пробірки (мкл)
    buffer_volume: float  # об'єм буфера для доливання (мкл)


@dataclass(frozen=True)
class BufferRecipe:
    """Рецепт приготування буфера: наважки сухих компонентів у грамах.

    henderson_hasselbalch() відповідає на питання "які об'єми готових
    розчинів змішати", а цей рецепт — "скільки грамів кожного компонента
    зважити, якщо готуєш з сухих реагентів" (напр., Tris base + Tris-HCl,
    довести до v_total водою і скоригувати pH).
    """

    fraction_acid: float  # молярна частка кислотної форми
    fraction_base: float  # молярна частка основної форми
    mass_acid_g: float  # наважка кислотної форми, г (напр. Tris-HCl)
    mass_base_g: float  # наважка основної форми, г (напр. Tris base)


def dilution_c1v1(c1: float, c2: float, v2: float) -> float:
    """Розрахунок об'єму стартового розчину для розведення: C1*V1 = C2*V2.

    Args:
        c1: Початкова концентрація (сток).
        c2: Бажана кінцева концентрація.
        v2: Бажаний кінцевий об'єм.

    Returns:
        V1 — об'єм стоку, який треба взяти (в тих самих одиницях, що й v2).

    Raises:
        InvalidParameterError: Якщо c1 <= 0, v2 <= 0, або c2 > c1
            (неможливо отримати концентрованіший розчин розведенням).
    """
    if c1 <= 0 or v2 <= 0:
        raise InvalidParameterError(
            "Концентрація та об'єм мають бути більшими за нуль."
        )
    if c2 > c1:
        raise InvalidParameterError(
            f"Неможливо отримати C2 ({c2}) більшу за C1 ({c1}) шляхом розведення."
        )
    return (c2 * v2) / c1


def serial_dilution(
    start_conc: float,
    ratio: str,
    steps: int,
    volume_per_tube: float = 100.0,
) -> list[TubeResult]:
    """Розраховує серію серійних розведень для N пробірок.

    Концентрації спадають за геометричною прогресією:
        C_n = C_0 * factor^(n-1)
    де factor = n/d для ratio "n:d" (напр. "1:5" -> 0.2).

    Args:
        start_conc: Концентрація стоку. Одиниці довільні: що підеш
            на вхід (мкМ, мкг/мл), те й отримаєш на виході.
        ratio: Крок у лабораторному форматі "1:X",
            наприклад "1:2" (двукратне) або "1:10" (десятикратне).
        steps: Загальна кількість пробірок, включно з першою.
        volume_per_tube: Кінцевий об'єм у кожній пробірці (мкл).

    Returns:
        Список TubeResult — по одному на пробірку: номер, концентрація,
        об'єм переносу з попередньої пробірки, об'єм буфера.

    Raises:
        InvalidRatioError: Якщо ratio у неправильному форматі,
            з нульовими частинами або factor поза (0, 1).
        InvalidParameterError: Якщо steps < 2, start_conc <= 0
            або volume_per_tube <= 0.
    """
    # Крок 1. Парсимо лабораторну нотацію "1:5" -> factor = 0.2
    try:
        n_str, d_str = ratio.split(":")
        n, d = float(n_str), float(d_str)
    except (ValueError, AttributeError) as e:
        raise InvalidRatioError(
            f"Ratio має бути у форматі '1:2', '1:5', '1:10'. Отримано: {ratio!r}"
        ) from e
    if n <= 0 or d <= 0:
        raise InvalidRatioError("Обидві частини ratio мають бути > 0")

    factor = n / d  # "1:2" -> 0.5; "1:10" -> 0.1

    # Крок 2. Валідація бізнес-логіки
    if not 0 < factor < 1:
        raise InvalidRatioError(
            f"Factor = {factor:.2f}. Серійне розведення вимагає 0 < factor < 1 "
            "(ти розбавляєш, а не концентруєш)"
        )
    if steps < 2:
        raise InvalidParameterError("Для серії потрібно щонайменше 2 пробірки")
    if start_conc <= 0 or volume_per_tube <= 0:
        raise InvalidParameterError("Концентрація та об'єм мають бути > 0")

    # Крок 3. Математика (геометрична прогресія)
    transfer = volume_per_tube * factor
    buffer = volume_per_tube - transfer

    series: list[TubeResult] = [
        TubeResult(
            tube=1,
            concentration=start_conc,
            transfer_volume=volume_per_tube,  # перша пробірка = чистий сток
            buffer_volume=0.0,
        )
    ]

    conc = start_conc
    for tube in range(2, steps + 1):
        conc *= factor
        series.append(
            TubeResult(
                tube=tube,
                concentration=conc,
                transfer_volume=transfer,
                buffer_volume=buffer,
            )
        )
    return series


def henderson_hasselbalch(
    p_h: float, p_ka: float, c_total: float, v_total: float
) -> tuple[float, float]:
    """Розрахунок об'ємів кислоти та основи для приготування буфера.

    pH = pKa + log([Base]/[Acid])  =>  ratio = 10^(pH - pKa)

    Args:
        p_h: Цільовий pH.
        p_ka: pKa слабкої кислоти.
        c_total: Загальна концентрація буфера (M), однакова для обох компонент.
        v_total: Загальний об'єм буфера (L).

    Returns:
        Кортеж (v_base, v_acid) у літрах.

    Note:
        Рівняння Гендерсона-Хассельбаха ігнорує іонну силу розчину.
        При 1 M замість 0.1 M реальний pH зсунеться на 0.1-0.3 одиниці
        через "ефект солі". Завжди перевіряй готовий буфер pH-метром.

    Raises:
        InvalidParameterError: Якщо c_total <= 0 або v_total <= 0.
    """
    if c_total <= 0 or v_total <= 0:
        raise InvalidParameterError("Концентрація та об'єм мають бути > 0")

    ratio = 10 ** (p_h - p_ka)
    fraction_base = ratio / (1 + ratio)
    fraction_acid = 1 - fraction_base
    moles_total = c_total * v_total
    # Оскільки c_base = c_acid = c_total, об'єми дорівнюють частці від v_total.
    v_base = moles_total * fraction_base / c_total
    v_acid = moles_total * fraction_acid / c_total
    return v_base, v_acid


def buffer_recipe(
    p_h: float,
    p_ka: float,
    c_total: float,
    v_total: float,
    mw_acid: float,
    mw_base: float,
) -> BufferRecipe:
    """Рецепт буфера у грамах сухих компонентів.

    Повторно використовує henderson_hasselbalch() для часток форм:
    моль = об'єм × концентрація, маса = моль × MW. Одиниці входу:
    c_total у моль/л, v_total у літрах, MW у г/моль — на виході грами.

    Args:
        p_h: Цільовий pH.
        p_ka: pKa слабкої кислоти.
        c_total: Загальна концентрація буфера (M).
        v_total: Загальний об'єм (L).
        mw_acid: Молекулярна вага кислотної форми, г/моль (напр. Tris-HCl: 157.6).
        mw_base: Молекулярна вага основної форми, г/моль (напр. Tris base: 121.14).

    Returns:
        BufferRecipe з молярними частками та наважками в грамах.

    Raises:
        InvalidParameterError: Якщо mw_acid <= 0 або mw_base <= 0
            (решту параметрів валідує henderson_hasselbalch).
    """
    if mw_acid <= 0 or mw_base <= 0:
        raise InvalidParameterError("Молекулярні ваги компонентів мають бути > 0")
    v_base, v_acid = henderson_hasselbalch(p_h, p_ka, c_total, v_total)
    moles_total = c_total * v_total
    moles_base = v_base * c_total
    moles_acid = v_acid * c_total
    return BufferRecipe(
        fraction_acid=moles_acid / moles_total,
        fraction_base=moles_base / moles_total,
        mass_acid_g=moles_acid * mw_acid,
        mass_base_g=moles_base * mw_base,
    )


# =============================================================================
# v0.9 — бібліотека буферів, рецепти, ємність, іонна сила, осмолярність, %
# =============================================================================


@dataclass(frozen=True)
class BufferCapacity:
    """Буферна ємність розчину за Van Slyke (1922, J. Biol. Chem. 52:525).

    β = db/d(pH) — кількість сильної кислоти чи основи (моль/л), яку треба
    додати, щоб зсунути pH на 1 одиницю. Чим вища β, тим стабільніший pH.
    Для біології вважають "прийнятним" β >= 0.01 М/(од. pH) при робочій
    концентрації; для 25 мМ Tris при pH 8.0 β ≈ 0.006 — вже на межі.

    Поля:
        beta: ємність, моль/(л·од.pH).
        rating: 'low' | 'moderate' | 'high' — поріг за Sambrook & Russell.
    """

    beta: float
    rating: str

    def __post_init__(self) -> None:
        # frozen dataclass — присвоєння через object.__setattr__.
        b = float(self.beta)
        if b < 0.005:
            rating = "low"
        elif b < 0.02:
            rating = "moderate"
        else:
            rating = "high"
        object.__setattr__(self, "rating", rating)


def buffer_pka(name: str) -> float:
    """pKa буфера за назвою з бібліотеки ``BUFFER_PKA`` (core.py).

    Args:
        name: Назва буфера у нижньому регістрі ('tris', 'hepes', 'acetate'...).

    Returns:
        pKa за 25 °C, I = 0.1 M.

    Raises:
        InvalidParameterError: Невідома назва (зі списком доступних).
    """
    key = name.lower()
    if key not in BUFFER_PKA:
        raise InvalidParameterError(
            f"Невідомий буфер: {name!r}. Доступні: {sorted(BUFFER_PKA.keys())}"
        )
    return BUFFER_PKA[key]


def buffer_capacity(p_h: float, p_ka: float, c_total: float) -> BufferCapacity:
    """Буферна ємність розчину за Van Slyke.

    Для буфера з однією кислотною парою (HA/A-):

        β = 2.303 · C_total · Ka · [H+] / (Ka + [H+])^2

    де Ka = 10^(-pKa), [H+] = 10^(-pH). Максимальна ємність досягається при
    pH = pKa (β_max = 0.576·C_total), а при pH = pKa ± 1 падає до ~10% β_max.

    Args:
        p_h: Поточний pH розчину.
        p_ka: pKa слабкої кислоти.
        c_total: Загальна концентрація буфера, М (> 0).

    Returns:
        BufferCapacity з β (моль/(л·од.pH)) та рейтингом low/moderate/high.

    Raises:
        InvalidParameterError: c_total <= 0.
    """
    if c_total <= 0:
        raise InvalidParameterError("Концентрація буфера має бути > 0")
    h = 10 ** (-p_h)
    ka = 10 ** (-p_ka)
    beta = 2.303 * c_total * ka * h / (ka + h) ** 2
    return BufferCapacity(beta=beta, rating="")


def ionic_strength(
    concentrations_m: dict[str, float],
    charges: dict[str, int] | None = None,
) -> float:
    """Іонна сила розчину: I = 0.5 · Σ c_i · z_i^2.

    За Льюїсом-Рендаллом (1921): міра впливу розчинених іонів на активність
    решти. Біологічний контекст: при I > 0.15 M білки починають
    "засолюватись" (salting-in → salting-out), а ферменти втрачають
    активність. Фізіологічний діапазон — 0.10-0.20 M.

    Args:
        concentrations_m: Словник {"формула": концентрація, М}, напр.
            {"Na+": 0.137, "Cl-": 0.137, "K+": 0.0027}.
        charges: Словник зарядів; якщо None — береться з ION_CHARGES у core.

    Returns:
        Іонна сила I, М.

    Raises:
        InvalidParameterError: Невідомий іон (при charges=None) або
            від'ємна концентрація.
    """
    if charges is None:
        charges = ION_CHARGES
    total = 0.0
    for ion, conc in concentrations_m.items():
        if conc < 0:
            raise InvalidParameterError(f"Концентрація {ion!r} не може бути від'ємною")
        if ion not in charges:
            raise InvalidParameterError(
                f"Невідомий заряд іона {ion!r}. Передайте charges явно або "
                f"додайте іон до ION_CHARGES."
            )
        z = charges[ion]
        total += conc * z * z
    return 0.5 * total


def osmolarity(
    solutes: dict[str, tuple[float, int]],
) -> float:
    """Осмолярність розчину: Osm/L = Σ c_i · n_i, де n_i — число частинок.

    Різниця від іонної сили: осмолярність лінійна по концентрації та числу
    частинок (NaCl → 2 частинки), тоді як іонна сила ще множить на z^2.
    Фізіологічний розчин (0.9% NaCl = 154 мМ) дає 308 мОсм/л — ізотонічний.
    Для клітинних культур 280-320 мОсм/л вважається нормою.

    Args:
        solutes: Словник {"речовина": (концентрація_М, число_частинок)}.
            Число частинок: NaCl → 2, CaCl2 → 3, глюкоза → 1, Tris → 1.

    Returns:
        Осмолярність, мОсм/л (osmol/L × 1000).

    Raises:
        InvalidParameterError: Від'ємна концентрація або n_i < 1.
    """
    if not solutes:
        raise InvalidParameterError("Список розчинених речовин порожній")
    osm = 0.0
    for name, (conc, n_particles) in solutes.items():
        if conc < 0:
            raise InvalidParameterError(f"Концентрація {name!r} не може бути від'ємною")
        if n_particles < 1:
            raise InvalidParameterError(f"Число частинок для {name!r} має бути >= 1")
        osm += conc * n_particles
    return osm * 1000.0  # перехід Osm/L -> mOsm/L


def normality(molarity: float, equivalents: int) -> float:
    """Нормальна концентрація: N = M · n_eq.

    В аналітичній хімії та клінічних розчинах кислот/відновників
    нормальність враховує "еквівалентну" активність: H2SO4 (2 eq/mol),
    KMnO4 (5 eq/mol у кислому середовищі), CaCl2 (2 eq/mol за катіоном).

    Args:
        molarity: Молярна концентрація, М (>= 0).
        equivalents: Число еквівалентів на моль (>= 1).

    Returns:
        Нормальність, N.

    Raises:
        InvalidParameterError: Від'ємна молярність або equivalents < 1.
    """
    if molarity < 0:
        raise InvalidParameterError("Молярність не може бути від'ємною")
    if equivalents < 1:
        raise InvalidParameterError("Число еквівалентів має бути >= 1")
    return molarity * equivalents


def percent_wv(mass_g: float, volume_ml: float) -> float:
    """Масова частка w/v: (маса_г / об'єм_мл) × 100 = %.

    Стереотип: "5% глюкози" = 5 г/100 мл = 50 г/л. Так записують
    концентрації в клініці (фізіологічний розчин 0.9% NaCl = 0.9 г/100 мл).

    Args:
        mass_g: Маса розчиненої речовини, г (>= 0).
        volume_ml: Об'єм розчину, мл (> 0).

    Returns:
        Відсоток w/v, %.

    Raises:
        InvalidParameterError: volume_ml <= 0.
    """
    if volume_ml <= 0:
        raise InvalidParameterError("Об'єм має бути > 0")
    if mass_g < 0:
        raise InvalidParameterError("Маса не може бути від'ємною")
    return (mass_g / volume_ml) * 100.0


def percent_vv(volume_solute_ml: float, volume_total_ml: float) -> float:
    """Об'ємна частка v/v: (V_розчиненої / V_загальний) × 100 = %.

    "70% етанол" = 70 мл етанолу + вода до 100 мл. Не 70+30: об'єми не
    адитивні (контракція), тому доводять до мітки, а не змішують 70+30.

    Args:
        volume_solute_ml: Об'єм розчиненої речовини, мл (>= 0).
        volume_total_ml: Загальний об'єм, мл (> 0).

    Returns:
        Відсоток v/v, %.

    Raises:
        InvalidParameterError: volume_total <= 0 або solute > total.
    """
    if volume_total_ml <= 0:
        raise InvalidParameterError("Загальний об'єм має бути > 0")
    if volume_solute_ml < 0:
        raise InvalidParameterError("Об'єм розчиненої речовини >= 0")
    if volume_solute_ml > volume_total_ml:
        raise InvalidParameterError(
            "Об'єм розчиненої речовини не може перевищувати загальний"
        )
    return (volume_solute_ml / volume_total_ml) * 100.0


def percent_ww(mass_solute_g: float, mass_total_g: float) -> float:
    """Масова частка w/w: (m_розчиненої / m_загальна) × 100 = %.

    Концентровані кислоти (H2SO4 98% w/w), перекис (30% w/w). Частка w/w
    не залежить від температури (на відміну від w/v через густину), тому
    її використовують для довгострокового зберігання.

    Args:
        mass_solute_g: Маса розчиненої речовини, г (>= 0).
        mass_total_g: Загальна маса розчину, г (> 0).

    Returns:
        Відсоток w/w, %.

    Raises:
        InvalidParameterError: mass_total <= 0 або solute > total.
    """
    if mass_total_g <= 0:
        raise InvalidParameterError("Загальна маса має бути > 0")
    if mass_solute_g < 0:
        raise InvalidParameterError("Маса розчиненої речовини >= 0")
    if mass_solute_g > mass_total_g:
        raise InvalidParameterError(
            "Маса розчиненої речовини не може перевищувати загальну"
        )
    return (mass_solute_g / mass_total_g) * 100.0


@dataclass(frozen=True)
class StandardRecipe:
    """Готовий рецепт стандартного лабораторного буфера.

    Маси компонентів (г) наведені на 1 Л (як у STANDARD_BUFFER_RECIPES
    core.py), але ``scale_factor`` дозволяє перерахувати на будь-який
    об'єм: маса = base_mass × scale.
    """

    name: str
    target_pH: float
    components: dict[str, float]  # {компонент: г на 1 Л}
    scale_factor: float = 1.0
    scaled_masses: dict[str, float] = field(default_factory=dict)


def get_standard_buffer(name: str, volume_l: float = 1.0) -> StandardRecipe:
    """Готовий рецепт стандартного буфера (PBS/TAE/TBE/TE/LB/SSC).

    Args:
        name: Назва у верхньому регістрі ('PBS', 'TAE', 'TBE', 'TE', 'LB',
            'SSC').
        volume_l: Бажаний об'єм, л (> 0). Маси масштабуються від 1 Л.

    Returns:
        StandardRecipe з базовими та масштабованими масами.

    Raises:
        InvalidParameterError: Невідома назва або volume_l <= 0.
    """
    key = name.upper()
    if key not in STANDARD_BUFFER_RECIPES:
        raise InvalidParameterError(
            f"Невідомий буфер: {name!r}. Доступні: "
            f"{sorted(STANDARD_BUFFER_RECIPES.keys())}"
        )
    if volume_l <= 0:
        raise InvalidParameterError("Об'єм має бути > 0")
    base = STANDARD_BUFFER_RECIPES[key]
    target_pH = base["target_pH"]
    components = {k: v for k, v in base.items() if k != "target_pH"}
    scaled = {k: v * volume_l for k, v in components.items()}
    return StandardRecipe(
        name=key,
        target_pH=target_pH,
        components=components,
        scale_factor=volume_l,
        scaled_masses=scaled,
    )


# ---------- перерахунок концентрацій (v0.13) ----------


def ppm_to_molarity(ppm: float, mw_g_mol: float, density_g_ml: float = 1.0) -> float:
    """Перерахувати ppm (parts per million) у молярність (mol/L).

    ppm = мг розчиненої речовини / кг розчину. Для розбавлених водних
    розчинів (density ≈ 1 g/mL) 1 ppm ≈ 1 мг/л. Формула:
        M = (ppm × ρ) / (MW × 1000)
    де ρ — густина розчину (г/мл), MW — г/моль.

    Args:
        ppm: Концентрація в ppm (мг/кг, ≥ 0).
        mw_g_mol: Молекулярна маса (г/моль, > 0).
        density_g_ml: Густина розчину (г/мл, default 1.0 для води).

    Returns:
        Молярність у mol/L.

    Raises:
        InvalidParameterError: ppm < 0, mw ≤ 0, density ≤ 0.
    """
    if ppm < 0:
        raise InvalidParameterError("ppm не може бути < 0")
    if mw_g_mol <= 0:
        raise InvalidParameterError("mw_g_mol має бути > 0")
    if density_g_ml <= 0:
        raise InvalidParameterError("density_g_ml має бути > 0")
    # ppm = мг/кг; для води 1 кг ≈ 1 л → мг/л; M = (мг/л) / (г/моль × 1000 мг/г)
    return (ppm * density_g_ml) / (mw_g_mol * 1000.0)


def pct_wv_to_molarity(pct_wv: float, mw_g_mol: float) -> float:
    """Перерахувати % w/v (г/100 мл) у молярність (mol/L).

    %w/v = г речовини / 100 мл розчину. Перерахунок:
        M = (pct × 10) / MW
    (бо 1% = 1 г/100 мл = 10 г/л; M = г/л / (г/моль) = моль/л).

    Args:
        pct_wv: Відсоток w/v (г/100 мл, ≥ 0).
        mw_g_mol: Молекулярна маса (г/моль, > 0).

    Returns:
        Молярність у mol/L.

    Raises:
        InvalidParameterError: pct < 0, mw ≤ 0.
    """
    if pct_wv < 0:
        raise InvalidParameterError("pct_wv не може бути < 0")
    if mw_g_mol <= 0:
        raise InvalidParameterError("mw_g_mol має бути > 0")
    return (pct_wv * 10.0) / mw_g_mol


def molarity_to_pct_wv(molarity_m: float, mw_g_mol: float) -> float:
    """Перерахувати молярність (mol/L) у % w/v (г/100 мл).

    Зворотна до ``pct_wv_to_molarity``:
        pct = M × MW / 10

    Args:
        molarity_m: Молярність (mol/L, ≥ 0).
        mw_g_mol: Молекулярна маса (г/моль, > 0).

    Returns:
        % w/v (г/100 мл).

    Raises:
        InvalidParameterError: molarity < 0, mw ≤ 0.
    """
    if molarity_m < 0:
        raise InvalidParameterError("molarity_m не може бути < 0")
    if mw_g_mol <= 0:
        raise InvalidParameterError("mw_g_mol має бути > 0")
    return molarity_m * mw_g_mol / 10.0


def specific_activity(activity_umol_per_min: float, mass_mg: float) -> float:
    """Питома активність ферменту = U / мг білка.

    1 U (unit) = 1 µmol продукту/хв (стандартна одиниця активності
    ферменту, IUBMB). Питома активність = загальна активність / маса
    білка, виражається в U/мг. Чим вища — тим чистіший препарат.

    Args:
        activity_umol_per_min: Загальна активність (µmol/хв = U, ≥ 0).
        mass_mg: Маса білка (мг, > 0).

    Returns:
        Питома активність у U/мг.

    Raises:
        InvalidParameterError: activity < 0, mass ≤ 0.
    """
    if activity_umol_per_min < 0:
        raise InvalidParameterError("activity не може бути < 0")
    if mass_mg <= 0:
        raise InvalidParameterError("mass_mg має бути > 0")
    return activity_umol_per_min / mass_mg
