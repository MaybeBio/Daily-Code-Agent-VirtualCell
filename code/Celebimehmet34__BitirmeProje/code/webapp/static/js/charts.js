// Chart.js helpers that follow the app theme and the shared palette rules:
// categorical slots in fixed order, sequential blue for magnitude, thin marks,
// recessive grid, legend for ≥2 series, tooltips on every chart.
import { cssVar, el } from "./ui.js";

const live = new Set();

export function destroyAllCharts() {
  for (const c of live) c.destroy();
  live.clear();
}

export function seriesColor(i) { return cssVar(`--series-${(i % 8) + 1}`); }
const POINT_STYLES = ["circle", "rect", "triangle", "rectRot", "crossRot", "star"];
export function pointStyle(i) { return POINT_STYLES[Math.floor(i / 8) % POINT_STYLES.length]; }

function baseOptions() {
  const text = cssVar("--text-secondary");
  const grid = cssVar("--grid");
  Chart.defaults.font.family = getComputedStyle(document.body).fontFamily;
  Chart.defaults.font.size = 12;
  Chart.defaults.color = text;
  return {
    responsive: true,
    maintainAspectRatio: false,
    animation: { duration: 250 },
    plugins: {
      legend: { position: "top", align: "start", labels: { boxWidth: 11, boxHeight: 11, useBorderRadius: true, borderRadius: 3, color: text } },
      tooltip: {
        backgroundColor: cssVar("--surface-1"), titleColor: cssVar("--text-primary"), bodyColor: cssVar("--text-primary"),
        borderColor: cssVar("--border"), borderWidth: 1, padding: 10, boxPadding: 4, usePointStyle: true,
      },
    },
    scales: {},
    _grid: grid,
  };
}

function axis(grid, extra = {}) {
  return { grid: { color: grid, drawTicks: false }, border: { display: false }, ticks: { padding: 6 }, ...extra };
}

export function mount(container, config, heightClass = "") {
  const box = el("div", { class: "chart-box " + heightClass });
  const canvas = el("canvas");
  box.append(canvas);
  container.append(box);
  const chart = new Chart(canvas, config);
  live.add(chart);
  return chart;
}

const trNum = (digits) => (v) => (typeof v === "number" ? v.toLocaleString("tr-TR", { minimumFractionDigits: digits, maximumFractionDigits: digits }) : v);
// Axis ticks: no padded zeros, so "5" never reads as "5,000".
const tick = (v) => (typeof v === "number" ? v.toLocaleString("tr-TR", { maximumFractionDigits: 3 }) : v);

/**
 * Bar chart. series: [{label, data, colors?(per-bar), color}]
 */
export function barChart(container, { labels, series, horizontal = false, title, min, max, digits = 4, height = "", stacked = false, legend }) {
  const o = baseOptions();
  const valueAxis = axis(o._grid, { min, max, title: title ? { display: true, text: title } : undefined, stacked, ticks: { callback: tick } });
  const catAxis = axis(o._grid, { grid: { display: false }, stacked, ticks: { autoSkip: false } });
  o.indexAxis = horizontal ? "y" : "x";
  o.scales = horizontal ? { x: valueAxis, y: catAxis } : { x: catAxis, y: valueAxis };
  o.plugins.legend.display = legend ?? series.length > 1;
  o.plugins.tooltip.callbacks = { label: (ctx) => ` ${ctx.dataset.label}: ${trNum(digits)(ctx.parsed[horizontal ? "x" : "y"])}` };
  const datasets = series.map((s, i) => ({
    label: s.label,
    data: s.data,
    backgroundColor: s.colors || s.color || seriesColor(i),
    borderRadius: 4,
    borderSkipped: "start",
    maxBarThickness: 26,
    categoryPercentage: 0.8,
    barPercentage: 0.9,
  }));
  return mount(container, { type: "bar", data: { labels, datasets }, options: o }, height);
}

export function lineChart(container, { labels, series, title, xTitle, min, max, digits = 4, height = "" }) {
  const o = baseOptions();
  o.interaction = { mode: "index", intersect: false };
  o.scales = {
    x: axis(o._grid, { grid: { display: false }, title: xTitle ? { display: true, text: xTitle } : undefined }),
    y: axis(o._grid, { min, max, title: title ? { display: true, text: title } : undefined, ticks: { callback: tick } }),
  };
  o.plugins.tooltip.callbacks = {
    label: (ctx) => {
      const s = series[ctx.datasetIndex];
      const sd = s.std ? s.std[ctx.dataIndex] : null;
      return ` ${ctx.dataset.label}: ${trNum(digits)(ctx.parsed.y)}${sd != null ? ` ± ${trNum(digits)(sd)}` : ""}`;
    },
  };
  const datasets = series.map((s, i) => ({
    label: s.label,
    data: s.data,
    borderColor: s.color || seriesColor(i),
    backgroundColor: s.color || seriesColor(i),
    borderWidth: 2,
    pointRadius: 4,
    pointHoverRadius: 6,
    pointStyle: s.pointStyle || "circle",
    borderDash: s.dash || [],
    tension: 0,
  }));
  return mount(container, { type: "line", data: { labels, datasets }, options: o }, height);
}

// Labelled point plugin for small scatter plots (direct labels).
const pointLabels = {
  id: "pointLabels",
  afterDatasetsDraw(chart, _args, opts) {
    if (!opts || !opts.enabled) return;
    const { ctx } = chart;
    ctx.save();
    ctx.font = `12px ${Chart.defaults.font.family}`;
    ctx.fillStyle = cssVar("--text-primary");
    chart.data.datasets.forEach((ds, di) => {
      const meta = chart.getDatasetMeta(di);
      meta.data.forEach((pt, i) => {
        const label = ds.data[i].label;
        if (label) ctx.fillText(label, pt.x + 8, pt.y - 6);
      });
    });
    ctx.restore();
  },
};

export function labelledScatter(container, { points, xTitle, yTitle, height = "" }) {
  const o = baseOptions();
  o.plugins.legend.display = false;
  o.plugins.pointLabels = { enabled: true };
  o.layout = { padding: { right: 120, top: 10 } };
  o.scales = {
    x: axis(o._grid, { title: { display: true, text: xTitle }, ticks: { callback: tick } }),
    y: axis(o._grid, { title: { display: true, text: yTitle }, ticks: { callback: tick } }),
  };
  o.plugins.tooltip.callbacks = { label: (ctx) => ` ${ctx.raw.label}: (${trNum(4)(ctx.raw.x)}, ${trNum(4)(ctx.raw.y)})` };
  const datasets = [{
    data: points,
    backgroundColor: points.map((p) => p.color),
    borderColor: cssVar("--surface-1"),
    borderWidth: 2,
    pointRadius: 7,
    pointHoverRadius: 9,
  }];
  return mount(container, { type: "scatter", data: { datasets }, options: o, plugins: [pointLabels] }, height);
}

// Embedding scatter coloured by a categorical variable.
export function categoryScatter(container, { x, y, categories, height = "tall", xTitle = "Boyut 1", yTitle = "Boyut 2" }) {
  const o = baseOptions();
  const cats = [...new Set(categories)].sort((a, b) => a.localeCompare(b, "tr"));
  o.plugins.legend.labels.usePointStyle = true;
  o.plugins.legend.labels.boxWidth = 8;
  o.scales = {
    x: axis(o._grid, { title: { display: true, text: xTitle }, ticks: { display: false } }),
    y: axis(o._grid, { title: { display: true, text: yTitle }, ticks: { display: false } }),
  };
  o.plugins.tooltip.callbacks = { label: (ctx) => ` ${ctx.dataset.label}` };
  o.animation = false;
  const datasets = cats.map((c, ci) => {
    const data = [];
    for (let i = 0; i < x.length; i++) if (categories[i] === c) data.push({ x: x[i], y: y[i] });
    return {
      label: `${c} (${data.length})`,
      data,
      backgroundColor: seriesColor(ci),
      borderColor: cssVar("--surface-1"),
      borderWidth: 0.6,
      pointRadius: 3.2,
      pointHoverRadius: 5,
      pointStyle: pointStyle(ci),
    };
  });
  return mount(container, { type: "scatter", data: { datasets }, options: o }, height);
}

export function histogram(container, { edges, counts, xTitle, logLabel = false, height = "short" }) {
  const labels = counts.map((_, i) => {
    const a = edges[i];
    return logLabel ? Math.round(10 ** a).toLocaleString("tr-TR") : Math.round(a).toLocaleString("tr-TR");
  });
  const o = baseOptions();
  o.plugins.legend.display = false;
  o.scales = {
    x: axis(o._grid, { grid: { display: false }, title: { display: true, text: xTitle }, ticks: { maxRotation: 0, autoSkip: true, maxTicksLimit: 8 } }),
    y: axis(o._grid, { title: { display: true, text: "Hücre sayısı" } }),
  };
  o.plugins.tooltip.callbacks = {
    title: (items) => {
      const i = items[0].dataIndex;
      const f = (v) => (logLabel ? Math.round(10 ** v) : Math.round(v)).toLocaleString("tr-TR");
      return `${f(edges[i])} – ${f(edges[i + 1])}`;
    },
    label: (ctx) => ` ${ctx.parsed.y} hücre`,
  };
  const datasets = [{ data: counts, backgroundColor: seriesColor(0), borderRadius: 2, borderSkipped: "start", categoryPercentage: 1, barPercentage: 0.92 }];
  return mount(container, { type: "bar", data: { labels, datasets }, options: o }, height);
}
