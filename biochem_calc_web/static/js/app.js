/* ============================================================
   Стан
   ============================================================ */
let currentLang = localStorage.getItem("lang") || "en";
let currentModule = null;
let currentCommand = null;
let chart = null;
let lastResult = null;

/* ============================================================
   Ініціалізація (спільна для обох сторінок)
   ============================================================ */
(function initCommon() {
  const html = document.documentElement;

  // Тема
  const setTheme = (dark) => {
    html.classList.toggle("dark", dark);
    document.getElementById("icon-sun").classList.toggle("hidden", !dark);
    document.getElementById("icon-moon").classList.toggle("hidden", dark);
    localStorage.setItem("theme", dark ? "dark" : "light");
  };
  const saved = localStorage.getItem("theme");
  setTheme(saved === "dark" || (!saved && matchMedia("(prefers-color-scheme: dark)").matches));
  document.getElementById("theme-toggle").onclick = () =>
    setTheme(!html.classList.contains("dark"));

  // Мова
  const sel = document.getElementById("lang-select");
  sel.value = currentLang;
  sel.onchange = (e) => {
    currentLang = e.target.value;
    localStorage.setItem("lang", currentLang);
    applyTranslations();
    if (window.PAGE === "index") renderModules();
    if (window.PAGE === "module") refreshModuleView();
  };
  applyTranslations();
})();

/* ============================================================
   i18n хелпери
   ============================================================ */
function escHtml(s) {
  return String(s ?? "").replace(/[&<>"']/g, (c) => (
    { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
}
function t(key) {
  return (I18N_UI[currentLang] || I18N_UI.en)[key] ?? I18N_UI.en[key] ?? key;
}
function tData(ukStr) {
  if (currentLang === "uk") return ukStr;
  const map = I18N_DATA[currentLang];
  return (map && map[ukStr]) || ukStr;
}
function applyTranslations() {
  document.querySelectorAll("[data-i18n]").forEach((el) => {
    el.textContent = t(el.dataset.i18n);
  });
}

/* ============================================================
   Сторінка: головна
   ============================================================ */
function renderIndexPage() {
  renderModules();
  loadHistory();
}

function renderModules() {
  const grid = document.getElementById("modules-grid");
  if (!grid) return;
  grid.innerHTML = Object.entries(MODULES).map(([key, m]) => `
    <a href="/module/${key}" class="module-card group relative bg-white dark:bg-gray-800 rounded-xl shadow-sm border p-6 cursor-pointer"
       style="--accent: ${m.accent};">
      <div class="flex items-start gap-4">
        <div class="module-icon flex-shrink-0 w-10 h-10 rounded-lg flex items-center justify-center">
          <svg class="w-6 h-6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" viewBox="0 0 24 24">
            ${m.icon}
          </svg>
        </div>
        <div>
          <h2 class="font-semibold text-lg transition-colors">${tData(m.title)}</h2>
          <p class="text-sm text-gray-500 dark:text-gray-400 mt-1">${tData(m.description)}</p>
        </div>
      </div>
    </a>
  `).join("");
}

async function loadHistory() {
  const el = document.getElementById("history-list");
  if (!el) return;
  try {
    const history = await (await fetch("/api/history")).json();
    if (!history.length) {
      el.innerHTML = `<p class="text-gray-500 dark:text-gray-400 text-sm">${t("historyEmpty")}</p>`;
      return;
    }
    el.innerHTML = history.map((h) => `
      <div class="history-card bg-white dark:bg-gray-800 rounded-lg border border-gray-200 dark:border-gray-700 p-4 text-sm">
        <div class="flex justify-between items-start gap-4">
          <div class="min-w-0">
            <span class="font-mono text-xs bg-gray-100 dark:bg-gray-700 px-1.5 py-0.5 rounded">${escHtml(h.module)} ${escHtml(h.command)}</span>
            <span class="text-gray-500 dark:text-gray-400 ml-2 break-all">${escHtml(h.args || "")}</span>
            <div class="text-xs text-gray-400 dark:text-gray-500 mt-1">${escHtml(h.time)}</div>
          </div>
          <span class="flex-shrink-0 ${h.ok ? "text-green-500" : "text-red-500"}">${h.ok ? "✓" : "✗"}</span>
        </div>
      </div>
    `).join("");
  } catch (e) {
    el.innerHTML = `<p class="text-red-500 text-sm">${escHtml(e.message)}</p>`;
  }
}

async function clearHistory() {
  await fetch("/api/history", { method: "DELETE" });
  loadHistory();
}

/* ============================================================
   Сторінка: модуль
   ============================================================ */
let lastArgs = {};

function currentCmdCfg() {
  const mod = MODULES[currentModule];
  return mod.commands.find((c) => c.name === currentCommand);
}

function initModulePage() {
  currentModule = window.MODULE_NAME;
  currentCommand = window.SELECTED_COMMAND;

  const mod = MODULES[currentModule];
  document.getElementById("m-title").textContent = tData(mod.title);
  document.getElementById("m-desc").textContent = tData(mod.description);

  // Заповнюємо select команд
  const sel = document.getElementById("command-select");
  sel.innerHTML = mod.commands.map((c) =>
    `<option value="${escHtml(c.name)}" ${c.name === currentCommand ? "selected" : ""}>${escHtml(c.name)}</option>`
  ).join("");

  renderForm();
  document.getElementById("calc-form").addEventListener("submit", onSubmit);
}

function refreshModuleView() {
  const mod = MODULES[currentModule];
  document.getElementById("m-title").textContent = tData(mod.title);
  document.getElementById("m-desc").textContent = tData(mod.description);
  renderForm();
  if (lastResult) {
    document.getElementById("explanation").textContent = explanationFor(currentCommand);
    renderChart(lastResult);
  }
}

const INPUT_CLS =
  "w-full rounded-lg border border-gray-300 dark:border-gray-600 bg-white dark:bg-gray-700 p-2 text-sm " +
  "focus:ring-2 focus:ring-primary/50 focus:border-primary outline-none";

function fieldHtml(a) {
  const hint = escHtml(tData(a.h));
  const name = escHtml(a.n);
  const dflt = a.default !== undefined ? escHtml(a.default) : "";
  const star = a.req ? ' <span class="text-red-500" title="*">*</span>' : "";
  let extra = "";
  let control;

  if (a.k === "flag") {
    return `
      <div>
        <label class="flex items-center gap-2 text-sm font-medium">
          <input type="checkbox" name="${name}" class="rounded border-gray-300"> ${name}
        </label>
        <p class="text-xs text-gray-500 dark:text-gray-400 mt-1">${hint}</p>
      </div>`;
  }
  if (a.k === "select") {
    const blank = a.req ? "" : `<option value="">${dflt ? "(" + dflt + ")" : "—"}</option>`;
    const opts = a.choices.map((c) => `<option value="${escHtml(c)}">${escHtml(c)}</option>`).join("");
    control = `<select name="${name}" class="${INPUT_CLS}">${blank}${opts}</select>`;
  } else if (a.k === "multi") {
    control = `<textarea name="${name}" rows="3" class="${INPUT_CLS}" placeholder="${hint}"></textarea>`;
    extra = `<p class="text-xs text-gray-400 mt-1">${escHtml(t("hintMulti"))}</p>`;
  } else if (a.k === "list") {
    control = `<input type="text" name="${name}" class="${INPUT_CLS}" placeholder="1 2 3 …">`;
    extra = `<p class="text-xs text-gray-400 mt-1">${escHtml(t("hintList"))}</p>`;
  } else if (a.k === "number") {
    control = `<input type="number" step="${a.int ? 1 : "any"}" name="${name}" class="${INPUT_CLS}" placeholder="${dflt || hint}">`;
  } else {
    control = `<input type="text" name="${name}" class="${INPUT_CLS}" placeholder="${dflt || hint}">`;
  }
  return `
    <div>
      <label class="block text-sm font-medium mb-1">${name}${star}</label>
      ${control}
      <p class="text-xs text-gray-500 dark:text-gray-400 mt-1">${hint}</p>${extra}
    </div>`;
}

function renderForm() {
  const cmd = currentCmdCfg();
  const form = document.getElementById("form-fields");
  const desc = document.getElementById("cmd-desc");
  if (desc) desc.textContent = cmd ? tData(cmd.desc) : "";
  if (!cmd) { form.innerHTML = ""; return; }
  form.innerHTML = cmd.args.map(fieldHtml).join("");
}

async function onSubmit(e) {
  e.preventDefault();
  const form = e.target;
  const loader = document.getElementById("loader");
  const err = document.getElementById("error-box");
  const res = document.getElementById("result-box");
  const chartBox = document.getElementById("chart-container");
  loader.classList.remove("hidden");
  err.classList.add("hidden");
  res.classList.add("hidden");
  chartBox.classList.add("hidden");

  const args = {};
  for (const [k, v] of new FormData(form).entries()) {
    if (String(v).trim() !== "") args[k] = v;
  }

  try {
    const r = await fetch("/api/calculate", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ module: currentModule, command: currentCommand, args }),
    });
    const data = await r.json();
    if (!data.success) {
      err.textContent = data.error || "Помилка";
      err.classList.remove("hidden");
      return;
    }
    lastResult = data.data;
    lastArgs = args;
    document.getElementById("result-json").textContent = JSON.stringify(data.data, null, 2);
    document.getElementById("explanation").textContent = explanationFor(currentCommand);
    res.classList.remove("hidden");
    renderChart(data.data);
  } catch (e) {
    err.textContent = e.message;
    err.classList.remove("hidden");
  } finally {
    loader.classList.add("hidden");
  }
}

function explanationFor(cmd) {
  const map = {
    "kinetics": "explanationKinetics",
    "buffer": "explanationBuffers",
    "buffer-recipe": "explanationBuffers",
    "dilution": "explanationDilutions",
    "nucleic": "explanationNucleic",
  };
  return map[cmd] ? t(map[cmd]) : "";
}

/* ============================================================
   Графік
   ============================================================ */
const parseList = (s) => String(s || "").split(/[,\s;]+/).filter(Boolean).map(Number);
const zip = (xs, ys) => xs.map((x, i) => [x, ys[i]]);
const linspace = (a, b, n) => Array.from({ length: n }, (_, i) => a + ((b - a) * i) / (n - 1));

/* Повертає {xName, yName, points, curve, logX} або null, якщо графіка немає. */
function chartSpec(cmd, d, args) {
  const finite = (arr) => arr.every((v) => Number.isFinite(v));

  if (cmd === "lb-plot" && Array.isArray(d.x) && Array.isArray(d.y)) {
    const xmin = Math.min(...d.x), xmax = Math.max(...d.x);
    const curve = Number.isFinite(d.slope) && Number.isFinite(d.intercept)
      ? [[xmin, d.intercept + d.slope * xmin], [xmax, d.intercept + d.slope * xmax]] : null;
    return { xName: d.x_label, yName: d.y_label, points: zip(d.x, d.y), curve };
  }
  if (cmd === "kinetics") {
    if (d.mode === "predict" && Array.isArray(d.substrate) && Array.isArray(d.rate)) {
      const S = d.substrate, v = d.rate;
      const xs = linspace(0, Math.max(...S) * 1.1, 60);
      return { xName: t("xKinetics"), yName: t("yKinetics"), points: zip(S, v),
               curve: xs.map((x) => [x, (d.vmax * x) / (d.km + x)]) };
    }
    const S = parseList(args.substrate), v = parseList(args.rate);
    if (d.mode === "fit" && S.length && S.length === v.length && finite(S) && finite(v)) {
      const xs = linspace(0, Math.max(...S) * 1.1, 60);
      return { xName: t("xKinetics"), yName: t("yKinetics"), points: zip(S, v),
               curve: xs.map((x) => [x, (d.vmax * x) / (d.km + x)]) };
    }
  }
  if (cmd === "hill") {
    const S = parseList(args.substrates), v = parseList(args.velocities);
    if (S.length && S.length === v.length && finite(S) && finite(v) && d.k05 && d.n) {
      const xs = linspace(0, Math.max(...S) * 1.1, 60);
      return { xName: t("xKinetics"), yName: t("yKinetics"), points: zip(S, v),
               curve: xs.map((x) => [x, (d.vmax * x ** d.n) / (d.k05 ** d.n + x ** d.n)]) };
    }
  }
  if (cmd === "4pl") {
    const X = parseList(args.x), Y = parseList(args.y);
    if (X.length && X.length === Y.length && finite(X) && finite(Y) && d.C_ec50 > 0) {
      const lo = Math.log10(Math.min(...X)) - 0.2, hi = Math.log10(Math.max(...X)) + 0.2;
      const xs = linspace(lo, hi, 80).map((e) => 10 ** e);
      const f = (x) => d.D_max + (d.A_min - d.D_max) / (1 + (x / d.C_ec50) ** d.B_slope);
      return { xName: t("xCalibration"), yName: t("yCalibration"), points: zip(X, Y),
               curve: xs.map((x) => [x, f(x)]), logX: true };
    }
  }
  return null;
}

function renderChart(data) {
  const cont = document.getElementById("chart-container");
  const spec = chartSpec(currentCommand, data, lastArgs);
  if (!spec) { cont.classList.add("hidden"); return; }

  cont.classList.remove("hidden");
  const div = document.getElementById("chart");
  if (chart) chart.dispose();
  chart = echarts.init(div);
  const dark = document.documentElement.classList.contains("dark");
  const axis = dark ? "#9ca3af" : "#6b7280";
  const grid = { lineStyle: { color: dark ? "#374151" : "#e5e7eb" } };
  const axisCfg = (name, type) => ({
    type, name, nameLocation: "middle", nameGap: 28,
    axisLine: { lineStyle: { color: axis } }, axisLabel: { color: axis }, splitLine: grid,
  });
  const series = [{
    type: "scatter", data: spec.points, symbolSize: 9, itemStyle: { color: "#0ea5e9" },
  }];
  if (spec.curve) {
    series.push({
      type: "line", data: spec.curve, smooth: true, showSymbol: false,
      lineStyle: { width: 3, color: "#f97316" }, itemStyle: { color: "#f97316" },
    });
  }
  chart.setOption({
    backgroundColor: "transparent",
    tooltip: { trigger: "item" },
    grid: { left: 60, right: 20, top: 30, bottom: 50 },
    xAxis: axisCfg(spec.xName, spec.logX ? "log" : "value"),
    yAxis: axisCfg(spec.yName, "value"),
    series,
  });
  chart.resize();
}
window.addEventListener("resize", () => { if (chart) chart.resize(); });

/* ============================================================
   Copy / Export
   ============================================================ */
async function copyJson() {
  if (!lastResult) return;
  await navigator.clipboard.writeText(JSON.stringify(lastResult, null, 2));
  const b = document.getElementById("copy-json");
  const orig = b.textContent;
  b.textContent = t("btnCopied");
  setTimeout(() => { b.textContent = orig; }, 1500);
}

async function exportCsv() {
  if (!lastResult) return;
  const r = await fetch("/api/export-csv", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ data: lastResult }),
  });
  if (!r.ok) { alert("Export failed"); return; }
  const blob = await r.blob();
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = "result.csv"; a.click();
  URL.revokeObjectURL(url);
}