"""Тести веб-інтерфейсу (Flask) і його узгодженості з CLI."""
import argparse
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("flask")

WEB = Path(__file__).resolve().parent.parent / "biochem_calc_web"
sys.path.insert(0, str(WEB))

import config  # noqa: E402
from app import app  # noqa: E402
from biochem_calc.main import build_parser  # noqa: E402
from cli_runner import ArgError, build_cli_args  # noqa: E402


def _cli_commands():
    sub = next(a for a in build_parser()._actions if isinstance(a, argparse._SubParsersAction))
    return sub.choices


@pytest.fixture()
def client():
    app.config["TESTING"] = True
    with app.test_client() as c:
        yield c


def _calc(client, module, command, args):
    r = client.post("/api/calculate", json={"module": module, "command": command, "args": args})
    return r.status_code, r.get_json()


# ---------- конфіг ↔ CLI ----------

def test_every_cli_command_is_in_exactly_one_module():
    placed = [c["name"] for m in config.MODULES.values() for c in m["commands"]]
    assert sorted(placed) == sorted(_cli_commands())
    assert len(placed) == len(set(placed))


def test_config_flags_exist_in_cli_parser():
    cmds = _cli_commands()
    for m in config.MODULES.values():
        for c in m["commands"]:
            real = {o for a in cmds[c["name"]]._actions for o in a.option_strings}
            for a in c["args"]:
                assert a["flag"] in real, (c["name"], a["flag"])


@pytest.mark.parametrize("name", sorted(_cli_commands()))
def test_cli_help_works_for_every_command(name):
    """Регресія: неекранований '%' у help ламав --help."""
    r = subprocess.run([sys.executable, "-m", "biochem_calc", name, "--help"],
                       capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-300:]


def test_top_level_help_works():
    r = subprocess.run([sys.executable, "-m", "biochem_calc", "--help"],
                       capture_output=True, text=True, encoding="utf-8")
    assert r.returncode == 0, r.stderr[-300:]


# ---------- сторінки ----------

def test_pages_render(client):
    assert client.get("/").status_code == 200
    for key, m in config.MODULES.items():
        r = client.get(f"/module/{key}?command={m['commands'][0]['name']}")
        assert r.status_code == 200, key
    assert client.get("/module/nope").status_code == 404


# ---------- побудова аргументів ----------

def test_build_args_kinds():
    assert build_cli_args("solutions", "dilution", {"c1": "10 mM", "c2": "1 mM", "v2": "100 ml"}) == [
        "--c1=10 mM", "--c2=1 mM", "--v2=100 ml"]
    assert build_cli_args("kinetics", "lb-plot", {"substrate": "1, 2 5", "rate": "1 2 3"})[:4] == [
        "--substrate", "1", "2", "5"]
    assert build_cli_args("solutions", "ionic", {"ion": "Na+:0.137\nCl-:0.137"}) == [
        "--ion=Na+:0.137", "--ion=Cl-:0.137"]


def test_build_args_validation():
    with pytest.raises(ArgError):
        build_cli_args("solutions", "dilution", {"c1": "10 mM"})            # немає обов'язкових
    with pytest.raises(ArgError):
        build_cli_args("kinetics", "lb-plot", {"substrate": "1 2", "rate": "1 --help"})
    with pytest.raises(ArgError):
        build_cli_args("kinetics", "lb-plot", {"substrate": "1 2", "rate": "1 2", "method": "x"})
    with pytest.raises(ArgError):
        build_cli_args("proteins", "nope", {})


# ---------- end-to-end через Flask → subprocess → CLI ----------

def test_e2e_dilution(client):
    code, data = _calc(client, "solutions", "dilution", {"c1": "10 mM", "c2": "1 mM", "v2": "100 ml"})
    assert code == 200 and data["success"]
    assert data["data"]["v1"] == pytest.approx(10.0)


def test_e2e_list_and_select(client):
    code, data = _calc(client, "kinetics", "lb-plot",
                       {"substrate": "1 2 5 10", "rate": "0.9 1.6 2.8 4", "method": "lineweaver-burk"})
    assert code == 200, data
    assert len(data["data"]["x"]) == 4 and "slope" in data["data"]


def test_e2e_kinetics_fit_and_predict(client):
    code, fit = _calc(client, "kinetics", "kinetics", {"substrate": "1 2 5 10 20", "rate": "0.9 1.6 2.8 4 5"})
    assert code == 200 and fit["data"]["mode"] == "fit"
    code, pred = _calc(client, "kinetics", "kinetics", {"substrate": "1 5 10", "vmax": "7", "km": "5"})
    assert code == 200 and pred["data"]["mode"] == "predict"


def test_e2e_multi_values(client):
    code, data = _calc(client, "solutions", "ionic", {"ion": "Na+:0.137\nCl-:0.137"})
    assert code == 200, data


def test_e2e_4pl_and_stats(client):
    code, data = _calc(client, "stats", "4pl", {"x": "1 10 100 1000", "y": "0.1 0.5 1.2 1.9"})
    assert code == 200, data
    code, data = _calc(client, "stats", "stats", {"data": "1 2 3 4 5"})
    assert code == 200 and data["data"]["mean"] == 3.0


def test_e2e_cli_error_is_human_readable(client):
    code, data = _calc(client, "solutions", "dilution", {"c1": "abc", "c2": "1", "v2": "1"})
    assert code == 400 and not data["success"]
    assert "Traceback" not in data["error"] and "usage:" not in data["error"]


def test_bad_requests(client):
    assert _calc(client, "nope", "x", {})[0] == 400
    assert _calc(client, "solutions", "dilution", {})[0] == 400        # немає полів
    r = client.post("/api/calculate", data="not json", content_type="text/plain")
    assert r.status_code == 400


def test_history_and_csv(client):
    _calc(client, "stats", "stats", {"data": "1 2 3"})
    assert len(client.get("/api/history").get_json()) == 1
    assert client.delete("/api/history").get_json() == {"ok": True}
    r = client.post("/api/export-csv", json={"data": {"a": 1, "b": [1, 2]}})
    assert r.status_code == 200 and b"key,value" in r.data
