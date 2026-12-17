"""Лаунчер: перевіряє залежності, відкриває браузер, запускає Flask.

Запуск (з кореня репозиторію або з цієї папки):
    python biochem_calc_web/run.py
"""
import os
import subprocess
import sys
import webbrowser
from pathlib import Path
from threading import Timer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                      # корінь репозиторію (пакет biochem_calc)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))


def ensure_deps():
    """Flask + залежності CLI (pint, scipy, numpy, rich)."""
    try:
        import flask, numpy, pint, rich, scipy  # noqa: F401
    except ImportError:
        print("📦 Встановлюю залежності...")
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", "-r", str(ROOT / "requirements.txt")]
        )


def main():
    ensure_deps()
    from app import app
    port = int(os.environ.get("PORT", "8000"))
    url = f"http://127.0.0.1:{port}/"
    print(f"\n🚀  Відкриваю {url}\n")
    Timer(1.2, lambda: webbrowser.open(url)).start()
    app.run(host="127.0.0.1", port=port, debug=False)


if __name__ == "__main__":
    main()
