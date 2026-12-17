"""Запуск CLI biochem_calc та перетворення форми → аргументи командного рядка."""
import json
import math
import os
import re
import shlex
import subprocess
from typing import Any, List, Optional, Tuple

from config import CLI_CMD, CLI_MODULE, CLI_TIMEOUT, MODULES, REPO_ROOT

_FALSE = {"", "0", "false", "off", "no", "ні"}


class ArgError(ValueError):
    """Помилка у введених користувачем даних (до запуску CLI)."""


def find_command(module: str, command: str) -> Optional[dict]:
    mod = MODULES.get(module)
    if not mod:
        return None
    return next((c for c in mod["commands"] if c["name"] == command), None)


def _is_number(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def build_cli_args(module: str, command: str, args_dict: dict) -> List[str]:
    """Перетворює {'mass': '10'} → ['--mass=10', ...] за описом з config.py.

    Значення передаються у формі `--прапорець=значення`, тож текст, що
    починається з «-», не може бути сприйнятий CLI як окремий прапорець.
    """
    cmd_cfg = find_command(module, command)
    if cmd_cfg is None:
        raise ArgError("Невідома команда.")

    cli_args: List[str] = []
    for a in cmd_cfg["args"]:
        raw = args_dict.get(a["n"])
        text = "" if raw is None else str(raw).strip()
        kind, flag = a["k"], a["flag"]

        if kind == "flag":
            if text.lower() not in _FALSE:
                cli_args.append(flag)
            continue

        if text == "":
            if a["req"]:
                raise ArgError(f"Поле «{a['n']}» обов'язкове.")
            continue

        if kind == "list":
            items = [x for x in re.split(r"[,\s;]+", text) if x]
            bad = [x for x in items if x.startswith("-") and not _is_number(x)]
            if bad:
                raise ArgError(f"Недопустиме значення у «{a['n']}»: {bad[0]}")
            cli_args.extend([flag, *items])
        elif kind == "multi":
            for line in [x.strip() for x in text.splitlines()]:
                if line:
                    cli_args.append(f"{flag}={line}")
        elif kind == "select":
            if text not in a["choices"]:
                raise ArgError(
                    f"«{a['n']}»: допустимі значення — {', '.join(a['choices'])}."
                )
            cli_args.append(f"{flag}={text}")
        elif kind == "number":
            if not _is_number(text):
                raise ArgError(f"«{a['n']}»: очікується число, отримано «{text}».")
            cli_args.append(f"{flag}={text}")
        else:  # text
            cli_args.append(f"{flag}={text}")
    return cli_args


def _sanitize(obj: Any) -> Any:
    """NaN/Infinity не є валідним JSON для браузера → замінюємо на null."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, dict):
        return {k: _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize(v) for v in obj]
    return obj


def _error_text(proc: subprocess.CompletedProcess) -> str:
    """Дістає людське повідомлення з stderr (JSON {"error":…} або argparse)."""
    err = (proc.stderr or "").strip() or (proc.stdout or "").strip()
    if not err:
        return f"CLI завершився з кодом {proc.returncode}."
    try:
        parsed = json.loads(err)
        if isinstance(parsed, dict) and "error" in parsed:
            return str(parsed["error"])
    except json.JSONDecodeError:
        pass
    lines = [ln for ln in err.splitlines() if ln.strip()]
    for ln in reversed(lines):          # argparse: "prog: error: ..."
        if ": error:" in ln:
            return ln.split(": error:", 1)[1].strip()
    return lines[-1]


def run_cli(command: str, cli_args: List[str]) -> Tuple[bool, Any]:
    """Виконує `python -m biochem_calc <command> ... --json`.

    Повертає (успіх, розпарсений_JSON | текст_помилки).
    """
    cmd = [CLI_CMD, *shlex.split(CLI_MODULE), command, *cli_args, "--json"]
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(
        p for p in (str(REPO_ROOT), env.get("PYTHONPATH")) if p
    )
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, encoding="utf-8",
            timeout=CLI_TIMEOUT, cwd=str(REPO_ROOT), env=env,
        )
    except subprocess.TimeoutExpired:
        return False, f"Перевищено час очікування ({CLI_TIMEOUT} с)."
    except FileNotFoundError:
        return False, "Не знайдено інтерпретатор Python. Перевірте BIOCHEM_CMD/BIOCHEM_MODULE."
    except Exception as e:  # noqa: BLE001
        return False, f"Помилка запуску CLI: {e}"

    if proc.returncode != 0:
        return False, _error_text(proc)

    out = proc.stdout.strip()
    try:
        return True, _sanitize(json.loads(out))
    except json.JSONDecodeError:
        return False, f"CLI повернув не-JSON:\n{out[:800]}"
