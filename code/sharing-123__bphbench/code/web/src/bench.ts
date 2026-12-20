import { LINEAGE_COLORS, STUDY_COLORS } from './cloud';
import { published, type Results } from './data';
import { runGenome } from './genome';
import './bench.css';
import { coverage, histogram, lineages } from './insights';
import { createViewer, type Look } from './viewer';
import './viewer.css';

export interface Report {
  cells: number; dimensions: number; donors: number;
  internal: { macro_f1: number; macro_f1_sd: number };
  external: { macro_f1: number; per_label: Record<string, number> } | null;
  study_mixing: number | null; label_silhouette: number;
  confusion?: { labels: string[]; counts: number[][] };
  reference?: { cells: number; internal: number; external: number | null; mixing: number | null; silhouette: number; map?: { x: number[]; y: number[]; correct: number[] } } | null;
  donor_scores?: { donor: string; cells: number; accuracy: number }[];
  map?: { labels: string[]; studies: string[]; donors?: string[]; donor?: number[]; confidence?: number[];
    x: number[]; y: number[]; label: number[]; study: number[]; correct: number[] };
  coverage?: { share: number[]; accuracy: number[] };
  histogram?: { right: number[]; wrong: number[] };
}
interface Run { id: string; name: string; created: number; report: Report }
type T = (key: string, v?: Record<string, string>) => string;

const MAX = 60 * 1024 * 1024;
/** Example files and the atlas layout that previews each of them. */
const EXAMPLES = [
  { key: 'harmony', title: 'Harmony', dims: 50, layout: 1 },
  { key: 'pca', title: 'PCA', dims: 50, layout: 0 },
  { key: 'geneformer', title: 'Geneformer', dims: 256, layout: 3 },
];
const STAGES = ['reading', 'donor cross-validation', 'held-out study', 'study mixing and silhouette', 'cell map', 'baseline'];

const $ = <E extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as E;

function workspace(): string {
  let id = localStorage.getItem('workspace');
  if (!id) {
    const b = crypto.getRandomValues(new Uint8Array(16));
    const h = Array.from(b, (x) => x.toString(16).padStart(2, '0')).join('');
    id = `${h.slice(0, 8)}-${h.slice(8, 12)}-${h.slice(12, 16)}-${h.slice(16, 20)}-${h.slice(20)}`;
    localStorage.setItem('workspace', id);
  }
  return id;
}

const el = <K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', text = '') => {
  const node = document.createElement(tag);
  node.className = cls;
  node.textContent = text;
  return node;
};
const panel = (title: string, note = '', cls = '') => {
  const box = el('section', `panel ${cls}`);
  box.append(el('h3', '', title));
  if (note) box.append(el('p', 'note', note));
  return box;
};
const save = (name: string, href: string) => {
  const a = el('a');
  a.href = href;
  a.download = name;
  a.click();
};
const still = matchMedia('(prefers-reduced-motion: reduce)').matches;

export function createBench(results: Results, t: T, layouts: Int16Array, codes: Uint8Array) {
  const base = published(results);
  const n = codes.length / 2;
  const colorOf = (label: string) => LINEAGE_COLORS[results.lineages.indexOf(label)] ?? '#8d7f92';
  const num = (v: number) => v.toLocaleString(document.documentElement.lang);
  /** PCA on the uploaded cells when the server could match them, else the published full run. */
  const bar = (r: Report) => ({
    internal: r.reference?.internal ?? base[0].internal, external: r.reference?.external ?? base[0].external,
    mixing: r.reference?.mixing ?? base[0].mixing, silhouette: r.reference?.silhouette ?? base[0].silhouette,
  });
  const nice = (label: string) => {
    if (label === 'ambiguous') return t('mixed');
    const key = `cell_${label}`;
    const name = t(key);
    return name === key ? label.replaceAll('_', ' ') : name;
  };
  let current: Run | null = null;
  let runs: Run[] = [];
  let busy = false;
  let reading = '';
  let status: [string, Record<string, string>?, string?] | null = null;

  const say = (key: string, v?: Record<string, string>, extra = '') => {
    status = [key, v, extra];
    $('status').textContent = t(key, v) + extra;
  };

  /** Points of one published layout, in unit coordinates. */
  const cloud = (layout: number, stride: number) => {
    const out: { x: number; y: number; c: string }[] = [];
    let reach = 1;
    for (let i = 0; i < n; i += stride) {
      const at = (layout * n + i) * 3;
      reach = Math.max(reach, Math.abs(layouts[at]), Math.abs(layouts[at + 1]));
    }
    for (let i = 0; i < n; i += stride) {
      const at = (layout * n + i) * 3;
      out.push({ x: layouts[at] / reach, y: layouts[at + 1] / reach, c: LINEAGE_COLORS[codes[i]] });
    }
    return out;
  };

  function thumbnail(canvas: HTMLCanvasElement, layout: number) {
    const g = canvas.getContext('2d')!;
    canvas.width = canvas.height = 240;
    for (const p of cloud(layout, 12)) {
      g.fillStyle = p.c;
      g.fillRect(120 + p.x * 112, 120 - p.y * 112, 1.8, 1.8);
    }
  }

  function tiles() {
    $('tiles').replaceChildren(...EXAMPLES.map((ex, i) => {
      const b = el('button', 'tile');
      b.type = 'button';
      if (!i) b.id = 'example';
      b.disabled = busy;
      if (reading === ex.key) b.classList.add('reading');
      const canvas = el('canvas');
      thumbnail(canvas, ex.layout);
      b.append(canvas, el('b', '', ex.title), el('span', '', t('tileMeta', { d: String(ex.dims) })));
      b.onclick = () => void example(ex);
      return b;
    }));
  }

  /* ---------- the scanning screen ---------- */

  function scanner(name: string) {
    const box = $('scan');
    const head = el('div', 'scanHead');
    const percent = el('b', 'percent', '0%');
    const title = el('div');
    const stageText = el('p', 'scanStage');
    title.append(el('p', 'scanTitle', t('scanning')), el('p', 'note', name), stageText);
    head.append(percent, title);
    const canvas = el('canvas');
    canvas.setAttribute('aria-hidden', 'true');
    const meter = el('div', 'meter');
    meter.setAttribute('role', 'progressbar');
    meter.append(el('i'));
    const list = el('ol');
    const clock = el('p', 'note');
    box.replaceChildren(head, canvas, meter, list, clock, el('p', 'note fine', t('illustration')));
    box.hidden = false;
    $('results').hidden = true;
    const stop = runGenome(canvas, still);
    box.scrollIntoView({ block: 'nearest', behavior: still ? 'instant' : 'smooth' });

    const start = performance.now();
    let at = 0;
    let shown = 0;
    let done = false;
    const stages = (k: number) => list.replaceChildren(...STAGES.map((s, i) =>
      el('li', i < k ? 'done' : i === k ? 'now' : '', t(`stage${i}`) || s)));
    stages(0);
    // the server reports which stage it is in; the bar creeps inside that stage and never claims to be finished
    const tick = setInterval(() => {
      const share = 100 / STAGES.length;
      const goal = done ? 100 : Math.min(97, (at + 0.9) * share);
      shown += (goal - shown) * (done ? 0.3 : 0.05);
      const whole = done && shown > 99 ? 100 : Math.floor(shown);
      percent.textContent = `${whole}%`;
      meter.style.setProperty('--p', `${shown}%`);
      meter.setAttribute('aria-valuenow', String(whole));
      const k = Math.min(at, STAGES.length - 1);
      stageText.textContent = done ? t('complete') : `${t('stageOf', { n: String(k + 1), m: String(STAGES.length) })} · ${t(`stage${k}`)}`;
      clock.textContent = t('elapsed', { s: ((performance.now() - start) / 1000).toFixed(1) });
    }, 60);
    const poll = setInterval(async () => {
      const r = await fetch('api/progress', { headers: { 'X-Workspace': workspace() } }).catch(() => null);
      const stage: string | null = r?.ok ? (await r.json()).stage : null;
      if (done) return;
      at = Math.max(at, STAGES.indexOf(stage ?? ''));
      stages(at);
    }, 500);
    const sleep = (ms: number) => new Promise((ok) => setTimeout(ok, ms));
    return async (ok: boolean) => {
      clearInterval(poll);
      if (ok && !still) {
        // a cached answer arrives at once: still walk through the stages so the scan can be followed
        while (performance.now() - start < 4200) {
          at = Math.max(at, Math.min(STAGES.length - 1, Math.floor((performance.now() - start) / 700)));
          stages(at);
          await sleep(120);
        }
        done = true;
        stages(STAGES.length);
        await sleep(900);
      }
      clearInterval(tick);
      stop();
      box.hidden = true;
      $('results').hidden = false;
      if (ok) $('results').scrollIntoView({ block: 'start', behavior: still ? 'instant' : 'smooth' });
    };
  }

  /* ---------- the report ---------- */

  function findings(r: Report) {
    const pca = bar(r);
    const out: string[] = [];
    const f = (v: number) => v.toFixed(3);
    if (r.external) {
      const d = r.external.macro_f1 - pca.external;
      out.push(t(Math.abs(d) < 0.01 ? 'findSame' : d > 0 ? 'findAbove' : 'findBelow',
        { v: f(r.external.macro_f1), d: f(Math.abs(d)), b: f(pca.external) }));
      const gap = r.internal.macro_f1 - r.external.macro_f1;
      out.push(t(gap > 0.1 ? 'findGapBig' : 'findGapSmall', { d: f(gap) }));
      const weak = Object.entries(r.external.per_label).sort((a, b) => a[1] - b[1])[0];
      if (weak) out.push(t('findWeak', { l: nice(weak[0]), v: f(weak[1]) }));
    }
    if (r.study_mixing !== null) out.push(t(r.study_mixing > pca.mixing + 0.02 ? 'findMixHigh' : 'findMixLow', { v: f(r.study_mixing), b: f(pca.mixing) }));
    const donor = [...(r.donor_scores ?? [])].sort((a, b) => a.accuracy - b.accuracy)[0];
    if (donor) out.push(t('findDonor', { d: donor.donor, v: `${Math.round(donor.accuracy * 100)}%` }));
    return out;
  }

  function gauge(title: string, value: number | null, baseline: number, same: boolean) {
    const box = el('figure', 'gauge');
    const v = Math.max(0, Math.min(1, value ?? 0));
    const tick = baseline * Math.PI * 2;
    box.innerHTML = `<svg viewBox="0 0 120 120" aria-hidden="true"><circle cx="60" cy="60" r="50" class="track"/>
      <circle cx="60" cy="60" r="50" class="value" pathLength="100" style="--v:${v * 100}"/>
      <path class="tick" d="M${60 + 43 * Math.sin(tick)} ${60 - 43 * Math.cos(tick)}L${60 + 57 * Math.sin(tick)} ${60 - 57 * Math.cos(tick)}"/></svg>`;
    box.append(el('b', '', value === null ? 'n/a' : value.toFixed(3)), el('figcaption', '', title),
      el('span', '', t(same ? 'baselineSame' : 'baseline', { v: baseline.toFixed(3) })));
    return box;
  }

  function matrix(c: NonNullable<Report['confusion']>) {
    const box = panel(t('confTitle'), t('confNote'), 'confPanel');
    const scroll = el('div', 'scroll');
    const table = el('table');
    const head = table.insertRow();
    head.append(el('th'), ...c.labels.map((l) => {
      const th = el('th', 'col');
      th.append(el('span', '', nice(l)));
      return th;
    }));
    c.counts.forEach((row, i) => {
      const total = row.reduce((s, v) => s + v, 0);
      const tr = table.insertRow();
      tr.append(el('th', '', nice(c.labels[i])), ...row.map((v, j) => {
        const share = total ? v / total : 0;
        const td = el('td', i === j ? 'diag' : '', total ? String(Math.round(share * 100)) : '');
        td.style.setProperty('--s', String(share));
        td.title = `${nice(c.labels[i])} → ${nice(c.labels[j])}: ${v}`;
        return td;
      }));
    });
    scroll.append(table);
    box.append(scroll);
    return box;
  }

  const bars = (title: string, rows: { name: string; value: number | null; mine?: boolean; same?: boolean; color?: string }[], cls = '') => {
    const box = panel(title, '', cls);
    for (const r of rows) {
      const row = el('div', r.mine ? 'bar mine' : r.same ? 'bar same' : 'bar');
      const track = el('i');
      track.style.setProperty('--v', String(Math.max(0, Math.min(1, r.value ?? 0))));
      if (r.color) track.style.setProperty('--c', r.color);
      row.append(el('span', '', r.name), track, el('b', '', r.value === null ? 'n/a' : r.value.toFixed(3)));
      box.append(row);
    }
    return box;
  };

  function comparison(r?: Report) {
    const rows = (pick: (m: (typeof base)[number]) => number, value?: number | null) => [
      ...(r ? [{ name: t('yours'), value: value ?? null, mine: true }] : []),
      ...(r?.reference ? [{ name: t('sameCells'), value: pick(r.reference as unknown as (typeof base)[number]), same: true }] : []),
      ...base.map((m) => ({ name: m.name, value: pick(m) })),
    ];
    const grid = el('div', 'quad');
    grid.append(
      bars(t('internal'), rows((m) => m.internal, r?.internal.macro_f1)),
      bars(t('external'), rows((m) => m.external, r?.external?.macro_f1)),
      bars(t('mixing'), rows((m) => m.mixing, r?.study_mixing)),
      bars(t('silhouette'), rows((m) => m.silhouette, r?.label_silhouette)),
    );
    return grid;
  }

  function draw() {
    tiles();
    const out = $('results');
    out.replaceChildren();
    const r = current?.report;
    if (!r || !current) {
      out.append(el('p', 'note center', t('empty')), comparison());
    } else {
      const head = el('header', 'reportHead');
      head.append(el('h3', '', current.name.replace(/\.csv(\.gz)?$/i, '').replace(/^example_/, `${t('exampleWord')} `).replaceAll('_', ' ')),
        el('p', 'note', t('summary', { c: num(r.cells), d: String(r.dimensions), n: String(r.donors) })));
      if (current.name.startsWith('example')) head.append(el('p', 'note', t('example')));
      const gauges = el('div', 'gauges');
      const ref = bar(r);
      const same = !!r.reference;
      gauges.append(
        gauge(t('external'), r.external?.macro_f1 ?? null, ref.external, same),
        gauge(t('internal'), r.internal.macro_f1, ref.internal, same),
        gauge(t('mixing'), r.study_mixing, ref.mixing, same),
        gauge(t('silhouette'), r.label_silhouette, ref.silhouette, same),
      );
      if (!same) head.append(el('p', 'note', t('unmatched')));
      const reading = panel(t('findTitle'), '', 'findings');
      const list = el('ul');
      list.append(...findings(r).map((s) => el('li', '', s)));
      reading.append(list);
      out.append(head, gauges, reading);

      const look: Look = {
        t, num, nice, color: colorOf,
        studyColor: (study) => STUDY_COLORS[results.studies.indexOf(study)] ?? '#8d7f92',
      };
      const viewer = r.map ? createViewer(r.map, r.reference?.map ?? null, look) : null;
      if (viewer) out.append(viewer.node);

      if (r.coverage && r.histogram) {
        const curves = el('div', 'pair');
        curves.append(coverage(r.coverage, look), histogram(r.histogram, look));
        out.append(curves);
      }

      const pair = el('div', 'pair');
      if (r.confusion) pair.append(matrix(r.confusion), lineages(r.confusion, look, (label) => {
        viewer?.isolate(label);
        viewer?.node.scrollIntoView({ block: 'start', behavior: still ? 'instant' : 'smooth' });
      }));
      out.append(pair);

      if (r.donor_scores?.length) {
        const box = panel(t('donorTitle'), t('donorNote'));
        const chart = el('div', 'donors');
        const readout = el('p', 'readout');
        const show = (d: { donor: string; cells: number; accuracy: number }) =>
          (readout.textContent = t('donorOne', { d: d.donor, v: `${Math.round(d.accuracy * 100)}%`, n: num(d.cells) }));
        const sorted = [...r.donor_scores].sort((a, b) => b.accuracy - a.accuracy);
        chart.append(...sorted.map((d) => {
          const bar = el('button');
          bar.type = 'button';
          bar.style.setProperty('--v', String(d.accuracy));
          bar.append(el('b', '', String(Math.round(d.accuracy * 100))), el('i'));
          bar.setAttribute('aria-label', `${d.donor}: ${Math.round(d.accuracy * 100)}%`);
          bar.onpointerenter = bar.onfocus = () => show(d);
          bar.onclick = () => { show(d); viewer?.focusDonor(d.donor); };
          return bar;
        }));
        show(sorted[sorted.length - 1]);
        box.append(chart, readout);
        out.append(box);
      }

      const versus = el('header', 'reportHead versus');
      versus.append(el('h3', '', t('versusTitle')), el('p', 'note', t(r.reference ? 'versusSame' : 'versusNote')));
      out.append(versus, comparison(r));

      const actions = el('div', 'actions');
      const button = (key: string, run: () => void) => {
        const b = el('button', 'btn', t(key));
        b.type = 'button';
        b.onclick = run;
        actions.append(b);
      };
      button('csv', exportCsv);
      if (r.map) button('png', () => save('bphbench_cell_map.png', $<HTMLCanvasElement>('cellmap').toDataURL('image/png')));
      button('print', () => window.print());
      out.append(actions);
    }

    const list = $('history');
    list.replaceChildren();
    if (runs.length) list.append(el('li', 'note', t('history')));
    for (const run of runs.slice(0, 6)) {
      const li = el('li');
      const open = el('button', 'link', run.name);
      open.onclick = () => { current = run; draw(); $('results').scrollIntoView({ block: 'start' }); };
      const del = el('button', 'link', t('remove'));
      del.onclick = async () => {
        await fetch(`api/runs/${run.id}`, { method: 'DELETE', headers: { 'X-Workspace': workspace() } });
        runs = runs.filter((x) => x.id !== run.id);
        if (current?.id === run.id) current = null;
        draw();
      };
      li.append(open, del);
      list.append(li);
    }
    if (status) say(...status);
  }

  function exportCsv() {
    if (!current) return;
    const r = current.report;
    const lines = [['metric', 'value'], ['cross_validation_macro_f1', r.internal.macro_f1], ['held_out_macro_f1', r.external?.macro_f1 ?? ''],
      ['study_mixing', r.study_mixing ?? ''], ['label_silhouette', r.label_silhouette],
      ...Object.entries(r.external?.per_label ?? {}).map(([k, v]) => [`held_out_f1_${k}`, v]),
      ...(r.donor_scores ?? []).map((d) => [`held_out_accuracy_${d.donor}`, d.accuracy])];
    const url = URL.createObjectURL(new Blob([lines.map((l) => l.join(',')).join('\n')], { type: 'text/csv' }));
    save('bphbench_report.csv', url);
    URL.revokeObjectURL(url);
  }

  /* ---------- upload ---------- */

  async function send(file: Blob, name: string) {
    if (busy) return;
    if (!/\.csv(\.gz)?$/i.test(name)) return say('wrongType');
    if (file.size > MAX) return say('tooBig');
    busy = true;
    reading = name.match(/^example_([a-z]+)/)?.[1] ?? '';
    status = null;
    $('status').textContent = '';
    tiles();
    const finish = scanner(name);
    const start = performance.now();
    let answer: Run | null = null;
    let failure: [string, string] = ['offline', ''];
    try {
      const body = new FormData();
      body.append('file', file, name);
      const res = await fetch('api/evaluate', { method: 'POST', body, headers: { 'X-Workspace': workspace() } });
      const json = await res.json().catch(() => null);
      if (res.ok && json) answer = json as Run;
      else if (json?.detail) failure = ['failed', String(json.detail)];
    } catch { /* the server cannot be reached */ }
    await finish(!!answer);
    busy = false;
    reading = '';
    if (answer) {
      current = answer;
      runs.unshift(answer);
      status = ['done', { s: String(Math.round((performance.now() - start) / 1000)) }];
      draw();
    } else {
      tiles();
      say(failure[0], undefined, failure[1]);
    }
  }

  async function example(ex: (typeof EXAMPLES)[number]) {
    if (busy) return;
    const res = await fetch(`data/example_${ex.key}.csv.gz`).catch(() => null);
    if (!res?.ok) return say('offline');
    // some static servers unzip the file in transit, so name it after what actually arrived
    const bytes = new Uint8Array(await res.arrayBuffer());
    const gz = bytes[0] === 0x1f && bytes[1] === 0x8b;
    await send(new Blob([bytes]), `example_${ex.key}.csv${gz ? '.gz' : ''}`);
  }

  const input = $<HTMLInputElement>('file');
  input.onchange = () => { const f = input.files?.[0]; if (f) void send(f, f.name); input.value = ''; };
  const drop = $('drop');
  drop.ondragover = (e) => { e.preventDefault(); drop.classList.add('over'); };
  drop.ondragleave = () => drop.classList.remove('over');
  drop.ondrop = (e) => {
    e.preventDefault();
    drop.classList.remove('over');
    const f = e.dataTransfer?.files[0];
    if (f) void send(f, f.name);
  };

  const history = fetch('api/runs', { headers: { 'X-Workspace': workspace() } })
    .then((r) => (r.ok ? r.json() : null))
    .then((list: Run[] | null) => {
      if (!list) return false;
      runs = list;
      current ??= list.find((r) => r.report.map) ?? null;
      draw();
      return true;
    })
    .catch(() => false);

  // the first visitor sees a finished report without pressing anything
  const seen = new IntersectionObserver(async ([entry]) => {
    if (!entry.isIntersecting) return;
    seen.disconnect();
    if ((await history) && !current) void example(EXAMPLES[0]);
  }, { rootMargin: '0px 0px -30% 0px' });
  seen.observe($('workbench'));

  return { draw };
}
