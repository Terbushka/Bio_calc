"""Конфігурація веб-інтерфейсу.

Список команд і їхніх аргументів **не дублюється вручну**: він будується
з реального argparse-парсера biochem_calc (`build_parser()`). Тому веб
завжди синхронний із CLI. Тут вручну задано лише групування команд у
модулі, назви, кольори та іконки (MODULE_LAYOUT).

Команда CLI, якої немає в MODULE_LAYOUT, автоматично потрапляє в модуль
«Інше» — нова команда з репозиторію не «загубиться».
"""
import argparse
import os
import sys
from pathlib import Path

# Корінь репозиторію (там лежить пакет biochem_calc).
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# Як запускати CLI. sys.executable — той самий інтерпретатор (і venv), що
# запустив веб; "python" у PATH міг би бути іншим і не мати залежностей.
CLI_CMD = os.environ.get("BIOCHEM_CMD", sys.executable)
CLI_MODULE = os.environ.get("BIOCHEM_MODULE", "-m biochem_calc")
CLI_TIMEOUT = int(os.environ.get("BIOCHEM_TIMEOUT", "30"))

# (ключ, колір, назва, опис, svg-іконка, [команди CLI])
MODULE_LAYOUT = [
    ('solutions', '#f59e0b', 'Розчини та буфери', 'Концентрації, розведення, буфери, іонна сила, осмолярність.',
     '<path d="m16 16 3-8 3 8c-.87.65-1.92 1-3 1s-2.13-.35-3-1Z"/><path d="m2 16 3-8 3 8c-.87.65-1.92 1-3 1s-2.13-.35-3-1Z"/><path d="M7 21h10"/><path d="M12 3v18"/><path d="M3 7h2c2 0 5-1 7-2 2 1 5 2 7 2h2"/>',
     ['units', 'dilution', 'serial', 'buffer', 'buffer-recipe', 'capacity', 'ionic', 'osm', 'normality', 'percent', 'ppm-to-molarity', 'pct-to-molarity']),
    ('nucleic_acids', '#a855f7', 'Нуклеїнові кислоти', 'Концентрація ДНК/РНК, олігонуклеотиди, відпал.',
     '<path d="m10 16 1.5 1.5"/><path d="m14 8-1.5-1.5"/><path d="M15 2c-1.798 1.998-2.518 3.995-2.807 5.993"/><path d="m16.5 10.5 1 1"/><path d="m17 6-2.891-2.891"/><path d="M2 15c6.667-6 13.333 0 20-6"/><path d="m20 9 .891.891"/><path d="M3.109 14.109 4 15"/><path d="m6.5 12.5 1 1"/><path d="m7 18 2.891 2.891"/><path d="M9 22c1.798-1.998 2.518-3.995 2.807-5.993"/>',
     ['nucleic', 'oligo', 'anneal']),
    ('pcr', '#f97316', 'ПЛР', 'Мастермікс, розведення праймерів, qPCR.',
     '<path d="m17 2 4 4-4 4"/><path d="M3 11v-1a4 4 0 0 1 4-4h14"/><path d="m7 22-4-4 4-4"/><path d="M21 13v1a4 4 0 0 1-4 4H3"/>',
     ['pcr-mastermix', 'primer-dilution', 'qpcr-ct', 'fold-change']),
    ('proteins', '#f43f5e', 'Білки', 'Властивості білка за послідовністю.',
     '<path d="M14.5 2v17.5c0 1.4-1.1 2.5-2.5 2.5h0c-1.4 0-2.5-1.1-2.5-2.5V2"/><path d="M8.5 2h7"/><path d="M14.5 16h-5"/>',
     ['protein']),
    ('kinetics', '#10b981', 'Кінетика', 'Michaelis-Menten, лінеаризації, інгібування, Arrhenius, Hill.',
     '<path d="M22 12h-4l-3 9L9 3l-3 9H2"/>',
     ['kinetics', 'lb-plot', 'kcat', 'inhibition', 'arrhenius', 'ki-fit', 'cheng-prusoff', 'hill']),
    ('stats', '#3b82f6', 'Статистика', 'Описова статистика, 4PL, LOD/LOQ, викиди, похибки.',
     '<path d="M3 3v16a2 2 0 0 0 2 2h16"/><path d="M18 17V9"/><path d="M13 17V5"/><path d="M8 17v-3"/>',
     ['stats', '4pl', 'lod-loq', 'cv', 'grubbs', 'dixon', 'propagation', 'normality-test']),
    ('cell_culture', '#14b8a6', 'Клітинні культури', 'Підрахунок клітин, час подвоєння, посів, заморожування, MOI.',
     '<circle cx="12" cy="12" r="9"/><circle cx="9" cy="10" r="1.5"/><circle cx="15" cy="14" r="2"/><circle cx="14" cy="8" r="1"/>',
     ['cell-count', 'doubling-time', 'seeding', 'freeze', 'moi']),
    ('electrophoresis', '#64748b', 'Електрофорез', 'Відсоток гелю, SDS-буфери, навантаження зразків.',
     '<rect x="4" y="3" width="16" height="18" rx="2"/><path d="M8 7h3"/><path d="M13 7h3"/><path d="M8 12h3"/><path d="M13 14h3"/><path d="M8 17h3"/>',
     ['gel-percent', 'sds-recipe', 'sample-buffer', 'sample-load']),
    ('assays', '#d946ef', 'Аналізи', 'Бредфорд, BCA, питома активність, ELISA, блокатори.',
     '<path d="M3 3v16a2 2 0 0 0 2 2h16"/><path d="m19 9-5 5-4-4-3 3"/>',
     ['bradford', 'bca', 'specific-activity', 'elisa-coat', 'antibody-dilution', 'blocker']),
]

OTHER_MODULE = ("other", "#6b7280", "Інше", "Команди CLI без окремого модуля.",
                '<circle cx="12" cy="12" r="1"/><circle cx="19" cy="12" r="1"/><circle cx="5" cy="12" r="1"/>')


def _kind(action):
    """Тип поля форми для аргументу argparse."""
    if isinstance(action, argparse._StoreTrueAction):
        return "flag"
    if isinstance(action, argparse._AppendAction):
        return "multi"          # прапорець повторюється: по одному значенню в рядок
    if action.choices:
        return "select"
    if action.nargs in ("+", "*"):
        return "list"           # кілька значень: --x 1 2 3
    if action.type in (int, float):
        return "number"
    return "text"


def _clean_help(text):
    # у help argparse "%" екранується як "%%" — для людини повертаємо "%"
    return (text or "").replace("%%", "%")


def build_modules():
    """Збирає MODULES із реального CLI-парсера."""
    from biochem_calc.main import build_parser

    parser = build_parser()
    sub = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))
    descriptions = {ca.dest: _clean_help(ca.help) for ca in sub._choices_actions}

    def command_cfg(name):
        sp = sub.choices[name]
        args = []
        for a in sp._actions:
            if not a.option_strings or a.dest in ("help", "json"):
                continue
            kind = _kind(a)
            entry = {
                "n": a.option_strings[0].lstrip("-").replace("-", "_"),
                "k": kind,
                "flag": a.option_strings[0],
                "h": _clean_help(a.help),
                "req": bool(a.required),
            }
            if kind == "select":
                entry["choices"] = [str(c) for c in a.choices]
            if kind == "number":
                entry["int"] = a.type is int
            if a.default not in (None, False, argparse.SUPPRESS):
                entry["default"] = a.default
            args.append(entry)
        # обов'язкові поля — першими
        args.sort(key=lambda e: not e["req"])
        return {"name": name, "desc": descriptions.get(name, ""), "args": args}

    modules, placed = {}, set()
    for key, accent, title, desc, icon, cmds in MODULE_LAYOUT:
        present = [c for c in cmds if c in sub.choices]
        placed.update(present)
        if present:
            modules[key] = {"accent": accent, "title": title, "description": desc,
                            "icon": icon, "commands": [command_cfg(c) for c in present]}
    rest = [c for c in sub.choices if c not in placed]
    if rest:
        key, accent, title, desc, icon = OTHER_MODULE
        modules[key] = {"accent": accent, "title": title, "description": desc,
                        "icon": icon, "commands": [command_cfg(c) for c in rest]}
    return modules


MODULES = build_modules()
