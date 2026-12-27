// Small DOM helpers and reusable UI components (tables, pickers, job panel).
import { api, watchJob } from "./api.js";

export function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === undefined || v === null || v === false) continue;
    if (k === "class") node.className = v;
    else if (k === "style" && typeof v === "object") Object.assign(node.style, v);
    else if (k.startsWith("on") && typeof v === "function") node.addEventListener(k.slice(2), v);
    else if (k === "html") node.innerHTML = v;
    else if (v === true) node.setAttribute(k, "");
    else node.setAttribute(k, v);
  }
  for (const c of children.flat(Infinity)) {
    if (c === null || c === undefined || c === false) continue;
    node.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return node;
}

export function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); return node; }

export function toast(msg, bad = false) {
  const t = el("div", { class: "toast" + (bad ? " bad" : "") }, msg);
  document.getElementById("toasts").append(t);
  setTimeout(() => t.remove(), bad ? 7000 : 3500);
}

const nf4 = new Intl.NumberFormat("tr-TR", { minimumFractionDigits: 4, maximumFractionDigits: 4 });
const nf2 = new Intl.NumberFormat("tr-TR", { minimumFractionDigits: 2, maximumFractionDigits: 2 });
const nf0 = new Intl.NumberFormat("tr-TR");
export const fmt = {
  f4: (v) => (v === null || v === undefined || Number.isNaN(v) ? "–" : nf4.format(v)),
  f2: (v) => (v === null || v === undefined ? "–" : nf2.format(v)),
  int: (v) => (v === null || v === undefined ? "–" : nf0.format(v)),
  pct: (v) => (v === null || v === undefined ? "–" : `%${nf0.format(Math.round(v * 100))}`),
  date: (ts) => new Date(ts * 1000).toLocaleString("tr-TR", { dateStyle: "short", timeStyle: "short" }),
};

export function cssVar(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

// Sequential (one-hue blue) colour for heatmap cells; t in [0,1].
export function seqColor(t) {
  const steps = 8;
  const i = Math.max(0, Math.min(steps - 1, Math.round(t * (steps - 1))));
  const bg = cssVar(`--seq-${i}`);
  // Text ink follows the cell's luminance (the dark theme's ramp runs dark → light).
  return { bg, fg: luminance(bg) > 0.45 ? "#111418" : "#ffffff" };
}

function luminance(hex) {
  const m = /^#?([0-9a-f]{6})$/i.exec(hex.trim());
  if (!m) return 1;
  const n = parseInt(m[1], 16);
  const ch = [(n >> 16) & 255, (n >> 8) & 255, n & 255].map((c) => {
    const s = c / 255;
    return s <= 0.03928 ? s / 12.92 : ((s + 0.055) / 1.055) ** 2.4;
  });
  return 0.2126 * ch[0] + 0.7152 * ch[1] + 0.0722 * ch[2];
}

export const KIND_LABEL = {
  baseline: "Taban yöntem",
  harmony: "Batch düzeltme",
  foundation: "Foundation model",
  user: "Kullanıcı temsili",
};
// Colour follows the method kind (fixed slots), never the rank.
export const KIND_SLOT = { baseline: 1, foundation: 2, user: 3, harmony: 7 };
export function kindColor(kind) { return cssVar(`--series-${KIND_SLOT[kind] || 8}`); }

export function kindBadge(kind) {
  return el("span", { class: "badge" }, el("span", { class: "kind-dot", style: { background: kindColor(kind) } }), KIND_LABEL[kind] || kind);
}

export function notice(type, ...content) { return el("div", { class: `notice ${type}` }, ...content); }

export function card(title, sub, ...body) {
  return el("section", { class: "card" },
    (title || sub) ? el("div", { class: "card-head" }, el("div", {}, title ? el("h3", {}, title) : null, sub ? el("div", { class: "sub" }, sub) : null)) : null,
    ...body);
}

export function seg(options, value, onChange) {
  const wrap = el("div", { class: "seg" });
  for (const o of options) {
    const b = el("button", { class: o.value === value ? "on" : "", type: "button" }, o.label);
    b.addEventListener("click", () => {
      wrap.querySelectorAll("button").forEach((x) => x.classList.remove("on"));
      b.classList.add("on");
      onChange(o.value);
    });
    wrap.append(b);
  }
  return wrap;
}

// ---------------------------------------------------------------- data table
// columns: [{key, label, num, fmt, heat: {min,max} | "col", title}]
export function dataTable(columns, rows, opts = {}) {
  let sortKey = opts.sortKey || null;
  let sortDir = opts.sortDir || -1;
  const wrap = el("div");
  const tools = el("div", { class: "table-tools" },
    el("button", { class: "btn small", type: "button", onclick: () => downloadCSV(opts.filename || "tablo.csv", columns, rows) }, "⬇ CSV indir"));
  const tableWrap = el("div", { class: "table-wrap" });
  if (opts.maxHeight) tableWrap.style.maxHeight = opts.maxHeight;
  wrap.append(tools, tableWrap);

  // Column ranges for heat colouring
  const ranges = {};
  for (const c of columns) {
    if (!c.heat) continue;
    if (typeof c.heat === "object") { ranges[c.key] = c.heat; continue; }
    const vals = rows.map((r) => r[c.key]).filter((v) => typeof v === "number");
    ranges[c.key] = { min: Math.min(...vals), max: Math.max(...vals) };
  }
  const bestByCol = {};
  for (const c of columns) {
    if (!c.best) continue;
    const vals = rows.map((r) => r[c.key]).filter((v) => typeof v === "number");
    if (vals.length) bestByCol[c.key] = c.best === "min" ? Math.min(...vals) : Math.max(...vals);
  }

  function render() {
    const sorted = [...rows];
    if (sortKey) {
      sorted.sort((a, b) => {
        const x = a[sortKey], y = b[sortKey];
        if (typeof x === "number" && typeof y === "number") return (x - y) * sortDir;
        return String(x ?? "").localeCompare(String(y ?? ""), "tr") * sortDir;
      });
    }
    const thead = el("thead", {}, el("tr", {}, columns.map((c) => {
      const th = el("th", { class: c.num ? "num" : "", title: c.title || "" }, c.label,
        sortKey === c.key ? el("span", { class: "sort-ind" }, sortDir > 0 ? "▲" : "▼") : null);
      th.addEventListener("click", () => { if (sortKey === c.key) sortDir *= -1; else { sortKey = c.key; sortDir = c.num ? -1 : 1; } render(); });
      return th;
    })));
    const tbody = el("tbody", {}, sorted.map((r) => el("tr", {}, columns.map((c) => {
      const v = r[c.key];
      const content = c.render ? c.render(v, r) : (c.fmt ? c.fmt(v) : (v ?? "–"));
      const td = el("td", { class: [c.num ? "num" : "", c.heat ? "heat" : ""].join(" ") }, content);
      if (c.heat && typeof v === "number") {
        const { min, max } = ranges[c.key];
        const t = max > min ? (v - min) / (max - min) : 1;
        const col = seqColor(t);
        td.style.background = col.bg; td.style.color = col.fg;
      }
      if (c.best && typeof v === "number" && v === bestByCol[c.key]) td.classList.add("best");
      return td;
    }))));
    clear(tableWrap).append(el("table", { class: "data" }, thead, tbody));
  }
  render();
  return wrap;
}

export function downloadCSV(filename, columns, rows) {
  const esc = (v) => {
    const s = v === null || v === undefined ? "" : String(v);
    return /[",\n;]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const lines = [columns.map((c) => esc(c.label)).join(",")];
  for (const r of rows) lines.push(columns.map((c) => esc(r[c.key])).join(","));
  const blob = new Blob(["﻿" + lines.join("\n")], { type: "text/csv;charset=utf-8" });
  const a = el("a", { href: URL.createObjectURL(blob), download: filename });
  document.body.append(a); a.click(); a.remove();
}

// Matrix heat table (confusion matrices, batch × class, per-class F1 …)
export function matrixTable(rowLabels, colLabels, values, opts = {}) {
  const max = opts.max ?? Math.max(...values.flat().filter((v) => typeof v === "number"));
  const min = opts.min ?? 0;
  const thead = el("thead", {}, el("tr", {}, el("th", {}, opts.corner || ""), colLabels.map((c) => el("th", { class: "num", title: c }, c))));
  const tbody = el("tbody", {}, rowLabels.map((rl, i) => el("tr", {}, el("th", { style: { textAlign: "left" } }, rl), colLabels.map((_, j) => {
    const v = values[i][j];
    const shown = opts.display ? opts.display(i, j) : v;
    const td = el("td", { class: "heat", title: opts.title ? opts.title(i, j) : "" }, opts.fmt ? opts.fmt(shown) : shown);
    if (typeof v === "number") {
      const t = max > min ? (v - min) / (max - min) : 0;
      const col = seqColor(t);
      td.style.background = col.bg; td.style.color = col.fg;
    }
    if (opts.diagonal && i === j) td.style.boxShadow = `inset 0 0 0 2px ${cssVar("--text-primary")}`;
    return td;
  }))));
  return el("div", { class: "table-wrap" }, el("table", { class: "data matrix" }, thead, tbody));
}

// ---------------------------------------------------------------- method picker
// reps: meta.representations; options.supervised disables Harmony.
export function methodPicker(reps, opts = {}) {
  const selected = new Set(opts.initial || []);
  const groups = { baseline: [], harmony: [], foundation: [], user: [] };
  for (const [name, info] of Object.entries(reps || {})) (groups[info.kind] || groups.user).push([name, info]);
  const root = el("div", { class: "picker" });
  const multi = opts.multi !== false;
  const inputs = [];
  const fire = () => opts.onChange && opts.onChange([...selected]);

  if (multi) {
    root.append(el("div", { class: "picker-tools" },
      el("button", { class: "btn small", type: "button", onclick: () => { inputs.forEach(([n, i]) => { if (!i.disabled) { i.checked = true; selected.add(n); } }); fire(); } }, "Tümünü seç"),
      el("button", { class: "btn small", type: "button", onclick: () => { inputs.forEach(([n, i]) => { i.checked = false; selected.delete(n); }); fire(); } }, "Temizle")));
  }
  const groupName = "pick_" + Math.random().toString(36).slice(2);
  const order = ["baseline", "harmony", "foundation", "user"];
  for (const kind of order) {
    const items = groups[kind].filter(([name, info]) => {
      if (opts.supervised && info.supervised_ok === false) return false;
      if (opts.exclude && opts.exclude.includes(name)) return false;
      return true;
    });
    if (!items.length) continue;
    const list = el("div", { class: "picker-list" });
    for (const [name, info] of items) {
      const input = el("input", { type: multi ? "checkbox" : "radio", name: groupName });
      input.checked = selected.has(name);
      input.addEventListener("change", () => {
        if (!multi) selected.clear();
        if (input.checked) selected.add(name); else selected.delete(name);
        fire();
      });
      inputs.push([name, input]);
      list.append(el("label", {
        class: "picker-item",
        title: info.source || "",
      }, input, el("span", { class: "kind-dot", style: { background: kindColor(info.kind) } }), name, el("span", { class: "dim" }, `${info.dim}D`)));
    }
    root.append(el("div", { class: "picker-group" }, el("h5", {}, KIND_LABEL[kind]), list));
  }
  // Remove any initially-selected names that were hidden by supervised/exclude filters
  const visible = new Set(inputs.map(([n]) => n));
  for (const n of [...selected]) if (!visible.has(n)) selected.delete(n);
  root.getSelected = () => [...selected];
  root.setSelected = (names) => {
    const want = new Set(names || []);
    selected.clear();
    inputs.forEach(([n, i]) => {
      const ok = want.has(n) && !i.disabled;
      i.checked = ok;
      if (ok) selected.add(n);
    });
    fire();
  };
  return root;
}

export function checkboxGroup(options, initial, onChange) {
  const selected = new Set(initial);
  const wrap = el("div", { class: "row" });
  for (const o of options) {
    const input = el("input", { type: "checkbox" });
    input.checked = selected.has(o.value);
    input.addEventListener("change", () => { if (input.checked) selected.add(o.value); else selected.delete(o.value); onChange && onChange([...selected]); });
    wrap.append(el("label", { class: "check", title: o.title || "" }, input, o.label));
  }
  wrap.getSelected = () => [...selected];
  return wrap;
}

export function select(options, value, onChange, attrs = {}) {
  const s = el("select", attrs, options.map((o) => {
    const opt = el("option", { value: o.value }, o.label);
    if (o.value === value) opt.selected = true;
    return opt;
  }));
  s.addEventListener("change", () => onChange && onChange(s.value));
  return s;
}

// ---------------------------------------------------------------- job panel
const STATUS_TR = { queued: "Sırada", running: "Çalışıyor", done: "Tamamlandı", error: "Hata", cancelled: "İptal edildi" };

export function jobPanel(job, { onDone, onError } = {}) {
  const bar = el("div");
  const msg = el("div", { class: "msg" });
  const status = el("span", { class: "badge" });
  const logs = el("div", { class: "logs" });
  const cancelBtn = el("button", { class: "btn small", type: "button", onclick: () => api.cancelJob(job.id) }, "İptal");
  const details = el("details", {}, el("summary", {}, "İşlem günlüğü"), logs);
  const root = el("div", { class: "job" },
    el("div", { class: "job-head" }, el("span", { class: "spin" }, "⟳"), msg, status, cancelBtn),
    el("div", { class: "progress" }, bar), details);
  const update = (j) => {
    bar.style.width = `${Math.round(j.progress * 100)}%`;
    msg.textContent = `${j.title} — ${j.message}`;
    status.textContent = `${STATUS_TR[j.status] || j.status} · %${Math.round(j.progress * 100)}`;
    status.className = "badge " + (j.status === "done" ? "good" : j.status === "error" ? "bad" : "info");
    const atBottom = logs.scrollTop + logs.clientHeight >= logs.scrollHeight - 10;
    logs.textContent = j.logs.join("\n");
    if (atBottom) logs.scrollTop = logs.scrollHeight;
    root.className = "job " + j.status;
    const spin = root.querySelector(".spin");
    if (["done", "error", "cancelled"].includes(j.status)) { spin.textContent = j.status === "done" ? "✔" : "✖"; spin.classList.remove("spin"); cancelBtn.remove(); }
    if (j.status === "error") { details.open = true; msg.textContent = `${j.title} — ${j.error}`; }
  };
  update(job.logs ? job : { ...job, logs: [] });
  const w = watchJob(job.id, update);
  w.then((j) => onDone && onDone(j)).catch((e) => onError && onError(e));
  root.stop = () => w.stop();
  return root;
}
