"""Виводить --help усіх CLI-команд (для звірки з веб-формами)."""
import os
import shlex
import subprocess

from config import CLI_CMD, CLI_MODULE, MODULES, REPO_ROOT

ENV = {**os.environ, "PYTHONPATH": str(REPO_ROOT), "PYTHONUTF8": "1"}


def run(args):
    cmd = [CLI_CMD, *shlex.split(CLI_MODULE), *args]
    print(f"$ {' '.join(cmd)}")
    print("-" * 70)
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                           timeout=20, cwd=str(REPO_ROOT), env=ENV)
        print((r.stdout or "") + (r.stderr or ""))
    except Exception as e:  # noqa: BLE001
        print(f"ERROR: {e}")
    print()


if __name__ == "__main__":
    print("=" * 70)
    print("TOP-LEVEL HELP")
    print("=" * 70)
    run(["--help"])
    for mod, cfg in MODULES.items():
        print("\n" + "=" * 70)
        print(f"MODULE: {mod}")
        print("=" * 70)
        for c in cfg["commands"]:
            print(f"\n--- {c['name']} ---")
            run([c["name"], "--help"])
