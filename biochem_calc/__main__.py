"""Точка входу для `python -m biochem_calc`.

Дозволяє запускати CLI без встановленого entry point:
    python -m biochem_calc units --molarity "10 mM" --mw 500
"""

from biochem_calc.main import main

if __name__ == "__main__":
    main()
