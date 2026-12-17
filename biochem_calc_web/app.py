import csv
import io
import json
import os
import secrets
from datetime import datetime
from flask import Flask, render_template, request, jsonify, session, Response

from config import MODULES
from cli_runner import ArgError, build_cli_args, find_command, run_cli
from i18n import I18N_UI, I18N_DATA

app = Flask(__name__)
# Ключ сесії: з середовища (SECRET_KEY) або випадковий на час роботи процесу.
# Хардкод у коді небезпечний: будь-хто міг би підробити cookie з історією.
app.secret_key = os.environ.get("SECRET_KEY") or secrets.token_hex(32)


def _common_context(**kw):
    return dict(
        modules_json=json.dumps(MODULES, ensure_ascii=False),
        i18n_ui_json=json.dumps(I18N_UI, ensure_ascii=False),
        i18n_data_json=json.dumps(I18N_DATA, ensure_ascii=False),
        **kw,
    )


@app.route("/")
def index():
    return render_template("index.html", page="index", **_common_context())


@app.route("/module/<module_name>")
def module_page(module_name):
    if module_name not in MODULES:
        return "Модуль не знайдено", 404
    mod = MODULES[module_name]
    commands = [c["name"] for c in mod["commands"]]
    selected = request.args.get("command") or (commands[0] if commands else None)
    if selected not in commands:
        selected = commands[0] if commands else None
    return render_template(
        "module.html",
        page="module",
        module_name=module_name,
        selected_command=selected,
        **_common_context(),
    )


@app.route("/api/calculate", methods=["POST"])
def calculate():
    data = request.get_json(silent=True) or {}
    module = data.get("module")
    command = data.get("command")
    args = data.get("args", {})

    if not isinstance(args, dict) or find_command(module, command) is None:
        return jsonify({"success": False, "error": "Невірний модуль або команда."}), 400

    try:
        cli_args = build_cli_args(module, command, args)
    except ArgError as e:
        return jsonify({"success": False, "error": str(e)}), 400
    success, result = run_cli(command, cli_args)

    # Компактна історія в сесії (без повного результату, щоб cookie не роздувся)
    if success:
        history = session.get("history", [])
        history.insert(0, {
            "module": module,
            "command": command,
            "args": " ".join(f"{k}={v}" for k, v in args.items() if str(v).strip())[:200],
            "ok": True,
            "time": datetime.now().strftime("%Y-%m-%d %H:%M"),
        })
        session["history"] = history[:20]
        session.modified = True
        return jsonify({"success": True, "data": result})

    return jsonify({"success": False, "error": str(result)}), 400


@app.route("/api/history", methods=["GET"])
def get_history():
    return jsonify(session.get("history", []))


@app.route("/api/history", methods=["DELETE"])
def clear_history():
    session.pop("history", None)
    return jsonify({"ok": True})


@app.route("/api/export-csv", methods=["POST"])
def export_csv():
    data = request.get_json(silent=True) or {}
    result = data.get("data")
    if not result:
        return jsonify({"error": "Немає даних."}), 400

    output = io.StringIO()
    if isinstance(result, list) and result and isinstance(result[0], dict):
        writer = csv.DictWriter(output, fieldnames=result[0].keys())
        writer.writeheader()
        writer.writerows(result)
    elif isinstance(result, dict):
        writer = csv.writer(output)
        writer.writerow(["key", "value"])
        for k, v in result.items():
            writer.writerow([k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v])
    else:
        writer = csv.writer(output)
        writer.writerow(["value"])
        writer.writerow([result])

    return Response(
        output.getvalue(),
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=result.csv"},
    )


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=8000, debug=os.environ.get("FLASK_DEBUG") == "1")