/** Confidence curves and the per-lineage table that drives the viewer. */
import type { Look } from './viewer';

const el = <K extends keyof HTMLElementTagNameMap>(tag: K, cls = '', text = '') => {
  const node = document.createElement(tag);
  node.className = cls;
  node.textContent = text;
  return node;
};
const card = (title: string, note: string) => {
  const box = el('section', 'panel');
  box.append(el('h3', '', title), el('p', 'note', note));
  return box;
};

const W = 520;
const H = 240;
const PAD = 40;

export function coverage(data: { share: number[]; accuracy: number[] }, look: Look) {
  const { t } = look;
  const box = card(t('covTitle'), t('covNote'));
  const low = Math.floor(Math.min(...data.accuracy) * 20) / 20 - 0.02;
  const x = (v: number) => PAD + v * (W - PAD - 12);
  const y = (v: number) => H - 26 - ((v - low) / (1 - low)) * (H - 44);
  const line = data.share.map((s, i) => `${x(s)},${y(data.accuracy[i])}`).join(' ');
  const grid = [0, 0.5, 1].map((f) => {
    const v = low + f * (1 - low);
    return `<path d="M${PAD} ${y(v)}H${W - 12}" class="gridline"/><text x="${PAD - 6}" y="${y(v) + 4}" text-anchor="end">${Math.round(v * 100)}</text>`;
  }).join('');
  const chart = el('div', 'chart');
  chart.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${t('covTitle')}">${grid}
    <polygon class="area" points="${x(data.share[0])},${H - 26} ${line} ${x(1)},${H - 26}"/><polyline class="line" pathLength="100" points="${line}"/>
    <path class="cursorline" d="M0 14V${H - 26}"/><circle r="5" class="dot"/>
    <text x="${x(0.5)}" y="${H - 6}" text-anchor="middle">${t('covAxis')}</text></svg>`;
  const readout = el('p', 'readout');
  const svg = chart.querySelector('svg')!;
  const pick = (i: number) => {
    svg.querySelector('.cursorline')!.setAttribute('transform', `translate(${x(data.share[i])} 0)`);
    svg.querySelector('.dot')!.setAttribute('cx', String(x(data.share[i])));
    svg.querySelector('.dot')!.setAttribute('cy', String(y(data.accuracy[i])));
    readout.textContent = t('covOne', { s: String(Math.round(data.share[i] * 100)), a: (data.accuracy[i] * 100).toFixed(1) });
  };
  svg.onpointermove = (e) => {
    const r = svg.getBoundingClientRect();
    const share = (((e.clientX - r.left) / r.width) * W - PAD) / (W - PAD - 12);
    pick(Math.max(0, Math.min(data.share.length - 1, Math.round(share * data.share.length) - 1)));
  };
  pick(Math.floor(data.share.length / 2) - 1);
  box.append(chart, readout);
  return box;
}

export function histogram(data: { right: number[]; wrong: number[] }, look: Look) {
  const { t, num } = look;
  const box = card(t('histTitle'), t('histNote'));
  const chart = el('div', 'hist');
  const tallest = Math.max(1, ...data.right, ...data.wrong);
  const readout = el('p', 'readout');
  const show = (i: number) => (readout.textContent = t('histOne',
    { a: String(i * 5), b: String(i * 5 + 5), r: num(data.right[i]), w: num(data.wrong[i]) }));
  chart.append(...data.right.map((r, i) => {
    const bin = el('button');
    bin.type = 'button';
    bin.setAttribute('aria-label', `${i * 5}-${i * 5 + 5}%`);
    for (const [cls, v] of [['ok', r], ['no', data.wrong[i]]] as const) {
      const col = el('i', cls);
      // square-root height, so the rare wrong calls stay visible
      col.style.height = `${Math.sqrt(v / tallest) * 100}%`;
      bin.append(col);
    }
    bin.onpointerenter = bin.onfocus = bin.onclick = () => show(i);
    return bin;
  }));
  show(19);
  const axis = el('div', 'axis');
  axis.append(el('span', '', '0%'), el('span', '', t('by_confidence')), el('span', '', '100%'));
  box.append(chart, axis, readout);
  return box;
}

export function lineages(confusion: { labels: string[]; counts: number[][] }, look: Look, pick: (label: string) => void) {
  const { t, num, nice, color } = look;
  const box = card(t('segTitle'), t('segNote'));
  const scroll = el('div', 'scroll');
  const table = el('table', 'seg');
  const head = table.insertRow();
  head.append(...['by_label', 'cellsWord', 'precision', 'recall', 'f1Word'].map((k) => el('th', '', t(k))));
  confusion.labels.forEach((label, i) => {
    const truth = confusion.counts[i].reduce((s, v) => s + v, 0);
    const called = confusion.counts.reduce((s, row) => s + row[i], 0);
    if (!truth) return;
    const hit = confusion.counts[i][i];
    const tr = table.insertRow();
    const name = el('button', 'segName', nice(label));
    name.type = 'button';
    name.style.setProperty('--c', color(label));
    name.onclick = () => pick(label);
    tr.insertCell().append(name);
    tr.insertCell().textContent = num(truth);
    for (const v of [called ? hit / called : 0, hit / truth, (2 * hit) / (truth + called)]) {
      const td = tr.insertCell();
      const meter = el('i');
      meter.style.setProperty('--v', String(v));
      meter.style.setProperty('--c', color(label));
      td.append(meter, el('span', '', v.toFixed(3)));
    }
  });
  scroll.append(table);
  box.append(scroll);
  return box;
}
