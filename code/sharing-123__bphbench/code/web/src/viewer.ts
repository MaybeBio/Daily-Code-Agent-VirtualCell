/** The cell viewer: overlays, zoom, donor cine loop and a linked side-by-side with PCA. */
import type { Report } from './bench';

export type Map2D = NonNullable<Report['map']>;
export interface Look {
  t: (key: string, v?: Record<string, string>) => string;
  num: (v: number) => string;
  nice: (label: string) => string;
  color: (label: string) => string;
  studyColor: (study: string) => string;
}
type Paint = 'label' | 'study' | 'correct' | 'confidence';
type Show = 'mine' | 'pca' | 'both';

const SIZE = 900;
const GRID = 450;
const still = matchMedia('(prefers-reduced-motion: reduce)').matches;

const el = <K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', text = '') => {
  const node = document.createElement(tag);
  node.className = cls;
  node.textContent = text;
  return node;
};
/** Dim red for unsure, gold for certain. */
const heat = (v: number) => `hsl(${Math.round(350 + 55 * v) % 360} ${70 - 10 * v}% ${38 + 34 * v}%)`;

export function createViewer(map: Map2D, ref: { x: number[]; y: number[]; correct: number[] } | null, look: Look) {
  const { t, num, nice } = look;
  const n = map.x.length;
  const who = map.donors ?? [];
  const sure = map.confidence ?? [];
  let paint: Paint = 'label';
  let show: Show = 'mine';
  let regions = true;
  let links = true;
  let zoom = 1;
  let pan = { x: 0, y: 0 };
  let donor = -1;
  let only = -1; // lineage index
  let hover = -1;
  let reveal = still ? 1 : 0;
  let playing = 0;
  const masks = new Map<string, HTMLCanvasElement>();

  const root = el('section', 'viewer panel');
  const bar = el('div', 'tools');
  const stage = el('div', 'stageBox');
  const canvas = el('canvas');
  canvas.id = 'cellmap';
  const badge = el('p', 'badge');
  const side = el('aside', 'readPanel');
  const scrub = el('div', 'scrub');
  const legend = el('div', 'key');
  stage.append(canvas, badge);
  const body = el('div', 'viewerBody');
  body.append(stage, side);
  root.append(el('h3', '', t('viewerTitle')), bar, body, scrub, legend, el('p', 'note', t('mapNote', { n: num(n) })));
  const g = canvas.getContext('2d')!;

  const views = () => (show === 'both' && ref ? ['mine', 'pca'] : [show === 'pca' && ref ? 'pca' : 'mine']) as ('mine' | 'pca')[];
  const stacked = () => root.clientWidth > 0 && root.clientWidth < 760;
  const corner = (panel: number) => (stacked() ? [0, panel * SIZE] : [panel * SIZE, 0]);
  const coords = (view: 'mine' | 'pca') => (view === 'pca' && ref ? ref : map);
  const place = (view: 'mine' | 'pca', i: number, panel: number) => {
    const c = coords(view);
    const [ox, oy] = corner(panel);
    return [ox + SIZE / 2 + ((c.x[i] / 1000) * SIZE * 0.45 - pan.x) * zoom,
      oy + SIZE / 2 + (-(c.y[i] / 1000) * SIZE * 0.45 - pan.y) * zoom] as const;
  };

  /** A translucent mask with a bright rim per lineage, from a smoothed point density. */
  function mask(view: 'mine' | 'pca') {
    const key = `${view}:${only}`;
    const hit = masks.get(key);
    if (hit) return hit;
    const out = el('canvas');
    out.width = out.height = GRID;
    const ctx = out.getContext('2d')!;
    const img = ctx.createImageData(GRID, GRID);
    const c = coords(view);
    const field = new Float32Array(GRID * GRID);
    map.labels.forEach((label, l) => {
      if (only >= 0 && only !== l) return;
      field.fill(0);
      for (let i = 0; i < n; i++) {
        if (map.label[i] !== l) continue;
        const px = Math.round(GRID / 2 + (c.x[i] / 1000) * GRID * 0.45);
        const py = Math.round(GRID / 2 - (c.y[i] / 1000) * GRID * 0.45);
        for (let dy = -7; dy <= 7; dy++) {
          for (let dx = -7; dx <= 7; dx++) {
            const at = (py + dy) * GRID + px + dx;
            if (at >= 0 && at < field.length) field[at] += Math.exp(-(dx * dx + dy * dy) / 20);
          }
        }
      }
      const rgb = [1, 3, 5].map((k) => parseInt(look.color(label).slice(k, k + 2), 16));
      const level = 1.1;
      for (let at = GRID; at < field.length - GRID; at++) {
        if (field[at] < level) continue;
        const rim = field[at - 1] < level || field[at + 1] < level || field[at - GRID] < level || field[at + GRID] < level;
        img.data.set([rgb[0], rgb[1], rgb[2], rim ? 235 : 52], at * 4);
      }
    });
    ctx.putImageData(img, 0, 0);
    masks.set(key, out);
    return out;
  }

  const tint = (view: 'mine' | 'pca', i: number) => {
    if (paint === 'label') return look.color(map.labels[map.label[i]]);
    if (paint === 'study') return look.studyColor(map.studies[map.study[i]]);
    if (paint === 'confidence') return heat((sure[i] ?? 0) / 100);
    return coords(view).correct[i] === 0 ? '#ff5d6c' : '#8a7446';
  };
  const lit = (i: number) => (donor < 0 || map.donor?.[i] === donor) && (only < 0 || map.label[i] === only);

  function draw() {
    const list = views();
    canvas.width = SIZE * (stacked() ? 1 : list.length);
    canvas.height = SIZE * (stacked() ? list.length : 1);
    canvas.parentElement!.classList.toggle('two', list.length > 1);
    list.forEach((view, p) => {
      const [ox, oy] = corner(p);
      g.save();
      g.beginPath();
      g.rect(ox, oy, SIZE, SIZE);
      g.clip();
      g.fillStyle = '#08040a';
      g.fillRect(ox, oy, SIZE, SIZE);
      g.strokeStyle = 'rgba(205,168,106,.09)';
      g.lineWidth = 1;
      for (const r of [0.15, 0.3, 0.45, 0.6]) {
        g.beginPath();
        g.arc(ox + SIZE / 2, oy + SIZE / 2, r * SIZE, 0, Math.PI * 2);
        g.stroke();
      }
      if (regions && paint === 'label') {
        const side_ = SIZE * zoom;
        g.drawImage(mask(view), ox + SIZE / 2 - side_ / 2 - pan.x * zoom, oy + SIZE / 2 - side_ / 2 - pan.y * zoom, side_, side_);
      }
      const limit = ox + reveal * SIZE;
      for (let i = 0; i < n; i++) {
        const [x, y] = place(view, i, p);
        if (x > limit) continue;
        const on = lit(i);
        g.globalAlpha = on ? 0.95 : 0.07;
        g.fillStyle = tint(view, i);
        const big = on && (donor >= 0 || (paint === 'correct' && coords(view).correct[i] === 0));
        g.beginPath();
        g.arc(x, y, (big ? 5 : 3) * Math.sqrt(zoom), 0, Math.PI * 2);
        g.fill();
      }
      g.globalAlpha = 1;
      if (hover >= 0) {
        const [x, y] = place(view, hover, p);
        if (links) {
          const near = Array.from({ length: n }, (_, i) => i)
            .map((i) => ({ i, d: (map.x[i] - map.x[hover]) ** 2 + (map.y[i] - map.y[hover]) ** 2 }))
            .sort((a, b) => a.d - b.d).slice(1, 13); // neighbours in your map, traced in both panels
          g.strokeStyle = 'rgba(255,240,196,.55)';
          for (const { i } of near) {
            g.beginPath();
            g.moveTo(x, y);
            g.lineTo(...place(view, i, p));
            g.stroke();
          }
        }
        g.strokeStyle = 'rgba(243,220,166,.35)';
        g.beginPath();
        g.moveTo(ox, y);
        g.lineTo(ox + SIZE, y);
        g.moveTo(x, oy);
        g.lineTo(x, oy + SIZE);
        g.stroke();
        g.strokeStyle = '#fff0c4';
        g.lineWidth = 2;
        g.beginPath();
        g.arc(x, y, 13, 0, Math.PI * 2);
        g.stroke();
      }
      if (reveal < 1) {
        g.fillStyle = '#fff0c4';
        g.fillRect(limit, oy, 2, SIZE);
      }
      g.fillStyle = '#e8cb8e';
      g.font = 'italic 30px "Bodoni Moda Variable", serif';
      g.fillText(t(view === 'mine' ? 'yourMap' : 'pcaMap'), ox + 22, oy + 44);
      if (p) {
        g.fillStyle = 'rgba(205,168,106,.5)';
        g.fillRect(ox, oy, stacked() ? SIZE : 2, stacked() ? 2 : SIZE);
      }
      g.restore();
    });
    badge.textContent = donor < 0 ? t('allDonors', { n: String(who.length) }) : who[donor];
  }

  function read() {
    side.replaceChildren();
    const fact = (name: string, value: string) => {
      const row = el('div', 'fact2');
      row.append(el('span', '', name), el('b', '', value));
      side.append(row);
    };
    if (hover >= 0) {
      side.append(el('p', 'readTitle', t('thisCell')));
      fact(t('by_label'), nice(map.labels[map.label[hover]]));
      fact(t('by_study'), map.studies[map.study[hover]]);
      if (who.length) fact(t('donorWord'), who[map.donor![hover]]);
      fact(t('by_confidence'), `${sure[hover] ?? 0}%`);
      fact(t('yourMap'), t(map.correct[hover] ? 'right' : 'wrong'));
      if (ref) fact(t('pcaMap'), t(ref.correct[hover] ? 'right' : 'wrong'));
      return;
    }
    const ids = Array.from({ length: n }, (_, i) => i).filter(lit);
    const rate = (c: number[]) => {
      const scored = ids.filter((i) => c[i] >= 0);
      return scored.length ? `${((100 * scored.filter((i) => c[i] === 1).length) / scored.length).toFixed(1)}%` : 'n/a';
    };
    side.append(el('p', 'readTitle', donor < 0 ? t('wholeMap') : who[donor]));
    fact(t('cellsShown'), num(ids.length));
    fact(t('rightYours'), rate(map.correct));
    if (ref) fact(t('rightPca'), rate(ref.correct));
    fact(t('meanSure'), ids.length ? `${Math.round(ids.reduce((s, i) => s + (sure[i] ?? 0), 0) / ids.length)}%` : 'n/a');
    const mix = el('div', 'mix');
    const list = el('ul');
    map.labels.map((label, l) => ({ label, l, k: ids.filter((i) => map.label[i] === l).length }))
      .filter((x) => x.k).sort((a, b) => b.k - a.k).forEach(({ label, l, k }) => {
        const slice = el('i');
        slice.style.flexGrow = String(k);
        slice.style.background = look.color(label);
        mix.append(slice);
        const item = el('li');
        const pick = el('button', only === l ? 'on' : '', nice(label));
        pick.type = 'button';
        pick.style.setProperty('--c', look.color(label));
        pick.onclick = () => isolate(label);
        item.append(pick, el('b', '', `${Math.round((100 * k) / ids.length)}%`));
        list.append(item);
      });
    side.append(mix, list);
  }

  function keys() {
    const items: [string, string][] = paint === 'label' ? map.labels.map((l) => [nice(l), look.color(l)])
      : paint === 'study' ? map.studies.map((s) => [s, look.studyColor(s)])
        : paint === 'confidence' ? [[t('unsure'), heat(0.1)], [t('middle'), heat(0.55)], [t('certain'), heat(1)]]
          : [[t('right'), '#8a7446'], [t('wrong'), '#ff5d6c']];
    legend.replaceChildren(...items.map(([name, c]) => {
      const s = el('span', '', name);
      s.style.setProperty('--c', c);
      return s;
    }));
  }

  const update = () => { draw(); read(); keys(); sync(); };

  /* toolbar */
  const groups: (() => void)[] = [];
  const sync = () => groups.forEach((f) => f());
  const group = <V extends string>(options: [V, string][], get: () => V, set: (v: V) => void) => {
    const box = el('div', 'segment');
    const buttons = options.map(([value, text]) => {
      const b = el('button', '', text);
      b.type = 'button';
      b.dataset.mode = value;
      b.onclick = () => { set(value); update(); };
      box.append(b);
      return b;
    });
    groups.push(() => buttons.forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.mode === get()))));
    bar.append(box);
  };
  if (ref) group<Show>([['mine', t('yourMap')], ['pca', t('pcaMap')], ['both', t('sideBySide')]], () => show, (v) => (show = v));
  group<Paint>([['label', t('by_label')], ['study', t('by_study')], ['correct', t('by_correct')], ['confidence', t('by_confidence')]], () => paint, (v) => (paint = v));
  const tools = el('div', 'segment');
  const tool = (text: string, label: string, run: () => void, pressed?: () => boolean) => {
    const b = el('button', '', text);
    b.type = 'button';
    b.setAttribute('aria-label', label);
    b.title = label;
    b.onclick = () => { run(); update(); };
    if (pressed) groups.push(() => b.setAttribute('aria-pressed', String(pressed())));
    tools.append(b);
  };
  tool(t('regions'), t('regions'), () => (regions = !regions), () => regions);
  tool(t('neighbours'), t('neighbours'), () => (links = !links), () => links);
  tool('−', t('zoomOut'), () => (zoom = Math.max(1, zoom / 1.4)) === 1 && (pan = { x: 0, y: 0 }));
  tool('+', t('zoomIn'), () => (zoom = Math.min(8, zoom * 1.4)));
  tool('⟲', t('reset'), () => { zoom = 1; pan = { x: 0, y: 0 }; only = -1; setDonor(-1); });
  bar.append(tools);

  /* donor cine loop */
  const play = el('button', 'btn playBtn', '▶');
  play.type = 'button';
  play.setAttribute('aria-label', t('play'));
  const range = el('input');
  range.type = 'range';
  range.min = '-1';
  range.max = String(who.length - 1);
  range.value = '-1';
  range.setAttribute('aria-label', t('donorWord'));
  const counter = el('span', 'counter');
  const setDonor = (d: number) => {
    donor = d;
    range.value = String(d);
    counter.textContent = d < 0 ? t('allDonors', { n: String(who.length) }) : t('frame', { i: String(d + 1), n: String(who.length) });
  };
  const stop = () => { clearInterval(playing); playing = 0; play.textContent = '▶'; };
  play.onclick = () => {
    if (playing) return stop();
    play.textContent = '❚❚';
    playing = window.setInterval(() => {
      if (!root.isConnected) return stop();
      setDonor(donor + 1 >= who.length ? 0 : donor + 1);
      update();
    }, 900);
  };
  range.oninput = () => { stop(); setDonor(Number(range.value)); update(); };
  if (who.length) scrub.append(play, range, counter);
  setDonor(-1);

  /* pointer: hover reads a cell, drag pans when zoomed */
  let grab: { x: number; y: number } | null = null;
  const at = (e: PointerEvent) => {
    const r = canvas.getBoundingClientRect();
    return { x: ((e.clientX - r.left) / r.width) * canvas.width, y: ((e.clientY - r.top) / r.height) * canvas.height, k: canvas.width / r.width };
  };
  canvas.onpointerdown = (e) => { grab = { x: e.clientX, y: e.clientY }; };
  canvas.onpointerup = canvas.onpointercancel = () => (grab = null);
  canvas.onpointermove = (e) => {
    const p = at(e);
    if (grab && zoom > 1 && e.buttons) {
      pan = { x: pan.x - ((e.clientX - grab.x) * p.k) / zoom, y: pan.y - ((e.clientY - grab.y) * p.k) / zoom };
      grab = { x: e.clientX, y: e.clientY };
      return draw();
    }
    const panel = Math.min(views().length - 1, Math.floor((stacked() ? p.y : p.x) / SIZE));
    let best = -1;
    let near = 24 * 24;
    for (let i = 0; i < n; i++) {
      if (!lit(i)) continue;
      const [x, y] = place(views()[panel], i, panel);
      const d = (x - p.x) ** 2 + (y - p.y) ** 2;
      if (d < near) { near = d; best = i; }
    }
    if (best !== hover) { hover = best; draw(); read(); }
  };
  canvas.onpointerleave = () => { hover = -1; draw(); read(); };
  canvas.onwheel = (e) => {
    if (!e.ctrlKey) return; // plain scrolling stays with the page
    e.preventDefault();
    zoom = Math.min(8, Math.max(1, zoom * (e.deltaY < 0 ? 1.15 : 1 / 1.15)));
    draw();
  };

  function isolate(label: string) {
    const l = map.labels.indexOf(label);
    only = only === l ? -1 : l;
    stop();
    setDonor(-1);
    update();
  }

  update();
  // the first time it is seen, a beam sweeps across and uncovers the cells
  const seen = new IntersectionObserver(([entry]) => {
    if (!entry.isIntersecting) return;
    seen.disconnect();
    const start = performance.now();
    const step = (now: number) => {
      reveal = Math.min(1, (now - start) / 1600);
      draw();
      if (reveal < 1) requestAnimationFrame(step);
    };
    if (!still) requestAnimationFrame(step);
  }, { threshold: 0.2 });
  seen.observe(root);

  return {
    node: root,
    canvas,
    isolate,
    focusDonor: (name: string) => {
      const d = who.indexOf(name);
      if (d < 0) return;
      stop();
      only = -1;
      setDonor(d);
      update();
      root.scrollIntoView({ block: 'start', behavior: still ? 'instant' : 'smooth' });
    },
  };
}
