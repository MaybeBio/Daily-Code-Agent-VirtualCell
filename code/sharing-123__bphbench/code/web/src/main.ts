import '@fontsource-variable/bodoni-moda';
import '@fontsource-variable/bodoni-moda/wght-italic.css';
import '@fontsource-variable/instrument-sans';
import './style.css';
import './atlas.css';
import './lux.css';
import gsap from 'gsap';
import { ScrollTrigger } from 'gsap/ScrollTrigger';
import Lenis from 'lenis';
import { COLORS, type Group } from './anatomy';
import { createBench } from './bench';
import { ACTS, CHAPTERS, FACTS, NAMES } from './chapters';
import { LINEAGE_COLORS, STUDY_COLORS } from './cloud';
import { load, published } from './data';
import { detect, fill, TEXT, type Lang } from './i18n';
import { createWorld, type View } from './world';

gsap.registerPlugin(ScrollTrigger);
const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;
const fine = matchMedia('(pointer: fine)').matches;
const $ = <T extends HTMLElement = HTMLElement>(id: string) => document.getElementById(id) as T;
const roman = (n: number) => [[10, 'X'], [9, 'IX'], [5, 'V'], [4, 'IV'], [1, 'I']].reduce<[number, string]>(([left, out], [v, s]) => {
  while (left >= (v as number)) { left -= v as number; out += s; }
  return [left, out];
}, [n, ''])[1];

let lang: Lang = detect();
let values: Record<string, string> = {};
const t = (key: string, extra?: Record<string, string>) => fill(TEXT[lang][key] ?? key, { ...values, ...extra });

const view: View = { a: 0, b: 1, f: 0, side: -1, drag: 0, tilt: 0, explode: 1, cut: 0, only: null, hidden: new Set() };
let chapter = 0;
let spinning = false;
let lineages: string[] = [];
let studies: string[] = [];
let world: Awaited<ReturnType<typeof createWorld>> | null = null;

const host = $('chapters');
host.innerHTML = CHAPTERS.map((c, i) => `<section class="chapter${i % 2 ? ' alt' : ''}${i ? '' : ' hero'}" id="c${i}">
  <div class="stick"><b class="ghost" aria-hidden="true">${roman(i + 1)}</b>
  <article class="card">
    <div class="meta"><span class="act"></span><span>${roman(i + 1)} / ${roman(CHAPTERS.length)}</span></div>
    <${i ? 'h2' : 'h1'}></${i ? 'h2' : 'h1'}><p class="lead"></p>
    ${i === 0 ? '<div class="cta"><a class="btn solid magnet" href="#c1" data-i18n="enter"></a><a class="btn magnet" href="#workbench" data-i18n="toBench"></a></div><p class="small" data-i18n="research"></p>' : ''}
    ${c.pins ? '<div class="chips"></div><p class="fact" aria-live="polite"></p><p class="small" data-i18n="hint"></p>' : ''}
    ${c.explode === 1 ? '<label class="slide"><span data-i18n="explode"></span><input type="range" data-slide="explode" min="0" max="1.6" step="0.01" value="1" /></label>' : ''}
    ${c.cut ? '<label class="slide"><span data-i18n="cut"></span><input type="range" data-slide="cut" min="-2" max="2" step="0.01" value="0" /></label>' : ''}
  </article></div></section>`).join('');
const sections = [...host.querySelectorAll<HTMLElement>('.chapter')];
$('rail').innerHTML = CHAPTERS.map((_, i) => `<li><a href="#c${i}">${roman(i + 1)}</a></li>`).join('');
const rail = [...$('rail').querySelectorAll('li')];

function pick(group: Group) {
  view.only = view.only === group ? null : group;
  document.querySelectorAll<HTMLElement>('[data-part]').forEach((n) => n.setAttribute('aria-pressed', String(n.dataset.part === view.only)));
  facts();
}

function facts() {
  document.querySelectorAll<HTMLElement>('.fact').forEach((n) => (n.textContent = (view.only && FACTS[view.only]?.[lang]) || ''));
}

function write(section: HTMLElement, i: number) {
  const c = CHAPTERS[i];
  const [title, lead] = c[lang];
  const head = section.querySelector('h1, h2')!;
  head.innerHTML = fill(title, values);
  // split into words so each one can rise on its own
  const walk = (node: Node) => [...node.childNodes].forEach((child) => {
    if (child.nodeType !== Node.TEXT_NODE) return walk(child);
    const frag = document.createDocumentFragment();
    child.textContent!.split(/(\s+)/).filter(Boolean).forEach((word) => {
      if (!word.trim()) return frag.append(word);
      const span = document.createElement('span');
      span.className = 'w';
      span.innerHTML = `<span>${word}</span>`;
      frag.append(span);
    });
    child.replaceWith(frag);
  });
  walk(head);
  head.querySelectorAll<HTMLElement>('.w > span').forEach((w, n) => w.style.setProperty('--n', String(n)));
  section.querySelector('.lead')!.textContent = fill(lead, values);
  section.querySelector('.act')!.textContent = ACTS[lang][c.act];
  const chips = section.querySelector('.chips');
  chips?.replaceChildren(...c.pins!.map((g) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.dataset.part = g;
    b.style.setProperty('--c', COLORS[g]);
    b.textContent = NAMES[lang][g];
    b.setAttribute('aria-pressed', String(view.only === g));
    b.onclick = () => pick(g);
    return b;
  }));
}

const pins = $('pins');
let pinned = -1;
function setPins(i: number) {
  pinned = i;
  const key = CHAPTERS[i].micro;
  const detail = key && world?.anchors(key);
  if (detail) {
    pins.replaceChildren(...detail.map((a, n) => {
      const b = document.createElement('span');
      b.className = 'pin';
      b.dataset.part = `m:${n}`;
      b.style.setProperty('--c', a.color);
      b.innerHTML = `<i></i><span>${a[lang]}</span>`;
      return b;
    }));
    return;
  }
  pins.replaceChildren(...(CHAPTERS[i].pins ?? []).map((g) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = 'pin';
    b.dataset.part = g;
    b.style.setProperty('--c', COLORS[g]);
    b.innerHTML = `<i></i><span>${NAMES[lang][g]}</span>`;
    b.onclick = () => pick(g);
    return b;
  }));
}

function drawLegend() {
  const cloud = CHAPTERS[chapter].cloud;
  const names = !cloud ? [] : cloud.byStudy ? studies : lineages.map((l) => (l === 'ambiguous' ? t('mixed') : l.replace('_', ' ')));
  const colors = cloud?.byStudy ? STUDY_COLORS : LINEAGE_COLORS;
  $('legend').replaceChildren(...names.map((name, i) => {
    const item = document.createElement('span');
    item.style.setProperty('--c', colors[i]);
    item.textContent = name;
    return item;
  }));
}

function apply() {
  document.documentElement.lang = lang;
  sections.forEach(write);
  document.querySelectorAll<HTMLElement>('[data-i18n]').forEach((n) => (n.textContent = t(n.dataset.i18n!)));
  document.querySelectorAll<HTMLElement>('[data-i18n-html]').forEach((n) => (n.innerHTML = t(n.dataset.i18nHtml!)));
  document.querySelectorAll<HTMLElement>('[data-i18n-label]').forEach((n) => n.setAttribute('aria-label', t(n.dataset.i18nLabel!)));
  document.querySelectorAll<HTMLElement>('[data-lang]').forEach((n) => n.setAttribute('aria-pressed', String(n.dataset.lang === lang)));
  $('sources').textContent = t('sources');
  setPins(chapter);
  drawLegend();
  facts();
}

/** Pure function of the scroll position: a plateau on each chapter and a smooth handover between them. */
function evaluate() {
  const centre = scrollY + innerHeight / 2;
  const mids = sections.map((s) => s.offsetTop + s.offsetHeight / 2);
  let i = 0;
  while (i < mids.length - 2 && centre > mids[i + 1]) i++;
  const u = gsap.utils.clamp(0, 1, (centre - mids[i]) / (mids[i + 1] - mids[i]));
  view.a = i;
  view.b = i + 1;
  view.f = gsap.parseEase('power2.inOut')(gsap.utils.clamp(0, 1, (u - 0.18) / 0.64));
  const next = view.f < 0.5 ? i : i + 1;
  view.side = next % 2 ? 1 : -1;
  if (next !== chapter) {
    chapter = next;
    if (view.only) pick(view.only);
    view.hidden.clear();
    view.drag %= Math.PI * 2;
    drawLegend();
  }
  if (pinned !== chapter) setPins(chapter);
  const max = document.documentElement.scrollHeight - innerHeight;
  $('progress').style.scale = `${max ? scrollY / max : 0} 1`;
  const past = $('workbench').getBoundingClientRect().top < innerHeight * 0.7;
  document.body.classList.toggle('past', past);
  document.body.classList.toggle('started', scrollY > innerHeight * 0.4);
  sections.forEach((s, n) => s.classList.toggle('on', n === chapter));
  rail.forEach((li, n) => li.classList.toggle('on', n === chapter));
}

function controls(go: (i: number) => void) {
  $('prev').onclick = () => go(Math.max(chapter - 1, 0));
  $('next').onclick = () => go(Math.min(chapter + 1, CHAPTERS.length - 1));
  $('spin').onclick = () => {
    spinning = !spinning;
    $('spin').setAttribute('aria-pressed', String(spinning));
  };
  $('reset').onclick = () => {
    spinning = false;
    $('spin').setAttribute('aria-pressed', 'false');
    Object.assign(view, { drag: 0, tilt: 0, explode: 1, cut: 0, only: null });
    document.querySelectorAll<HTMLInputElement>('[data-slide]').forEach((s) => (s.value = s.dataset.slide === 'cut' ? '0' : '1'));
    pick(null as unknown as Group);
  };
  document.querySelectorAll<HTMLInputElement>('[data-slide]').forEach((s) => {
    s.oninput = () => (view[s.dataset.slide as 'explode' | 'cut'] = Number(s.value));
  });

  // horizontal drag turns the specimen; vertical movement stays a scroll
  let from: { x: number; y: number } | null = null;
  addEventListener('pointerdown', (e) => {
    const el = e.target as HTMLElement;
    if (e.button === 0 && !el.closest('a, button, input, label, .card, .bench, footer, header')) from = { x: e.clientX, y: e.clientY };
  });
  addEventListener('pointermove', (e) => {
    if (!from) return;
    view.drag -= (e.clientX - from.x) * 0.008;
    if (e.pointerType === 'mouse') view.tilt = gsap.utils.clamp(-0.6, 0.9, view.tilt + (e.clientY - from.y) * 0.004);
    from = { x: e.clientX, y: e.clientY };
  });
  for (const end of ['pointerup', 'pointercancel']) addEventListener(end, () => (from = null));

  if (!fine || reduced) return;
  const cursor = $('cursor');
  const x = gsap.quickTo(cursor, 'x', { duration: 0.35, ease: 'power3' });
  const y = gsap.quickTo(cursor, 'y', { duration: 0.35, ease: 'power3' });
  addEventListener('pointermove', (e) => {
    cursor.classList.add('live');
    x(e.clientX);
    y(e.clientY);
    cursor.classList.toggle('hot', !!(e.target as HTMLElement).closest('a, button, input, label'));
    const card = (e.target as HTMLElement).closest<HTMLElement>('.card');
    if (card) {
      const r = card.getBoundingClientRect();
      card.style.setProperty('--mx', `${e.clientX - r.left}px`);
      card.style.setProperty('--my', `${e.clientY - r.top}px`);
    }
  });
  document.querySelectorAll<HTMLElement>('.magnet').forEach((b) => {
    b.onpointermove = (e) => {
      const r = b.getBoundingClientRect();
      gsap.to(b, { x: (e.clientX - r.left - r.width / 2) * 0.22, y: (e.clientY - r.top - r.height / 2) * 0.35, duration: 0.3 });
    };
    b.onpointerleave = () => gsap.to(b, { x: 0, y: 0, duration: 0.6, ease: 'elastic.out(1, 0.4)' });
  });
}

apply();

async function boot() {
  const curtain = $('curtain');
  const progress = (p: number) => {
    $('percent').textContent = String(Math.round(p * 100));
    $('arc').style.strokeDashoffset = String(100 - p * 100);
  };
  const open = () => {
    curtain.classList.add('open');
    document.body.classList.add('ready');
  };
  curtain.onclick = open;
  const { results, layouts, codes } = await load();
  const fmt = (v: number) => new Intl.NumberFormat(lang, { minimumFractionDigits: 3, maximumFractionDigits: 3 }).format(v);
  const format = () => {
    const nf = new Intl.NumberFormat(lang);
    values = {
      cells: nf.format(results.cells), donors: String(results.donors), series: String(results.series.length),
      s5: nf.format(results.study_cells.S5), list: results.series.join(', '),
    };
    for (const m of published(results)) {
      values[`${m.key}I`] = fmt(m.internal);
      values[`${m.key}E`] = fmt(m.external);
      values[`${m.key}M`] = fmt(m.mixing);
    }
  };
  format();
  lineages = results.lineages;
  studies = results.studies;
  const bench = createBench(results, t, layouts, codes);
  apply();
  bench.draw();
  document.querySelectorAll<HTMLButtonElement>('[data-lang]').forEach((button) => {
    button.onclick = () => {
      lang = button.dataset.lang as Lang;
      localStorage.setItem('lang', lang);
      format();
      apply();
      bench.draw();
      ScrollTrigger.refresh();
    };
  });

  const lenis = reduced ? null : new Lenis({ anchors: true, lerp: 0.085 });
  lenis?.on('scroll', ScrollTrigger.update);
  const top = (i: number) => sections[i].offsetTop + sections[i].offsetHeight / 2 - innerHeight / 2;
  const go = (i: number) => (lenis ? lenis.scrollTo(top(i), { duration: 1.6 }) : scrollTo(0, top(i)));
  controls(go);

  try {
    world = await createWorld($('world') as HTMLCanvasElement, layouts, codes, reduced, progress);
    setPins(chapter);
  } catch (error) {
    console.error(error);
    document.body.classList.add('nogl');
    $('legend').textContent = t('noWebgl');
  }

  let manual = false;
  let last = performance.now();
  const frame = (snap = false, now = performance.now()) => {
    if (spinning) view.drag += Math.min(now - last, 50) * 0.0004;
    last = now;
    evaluate();
    if (!world || document.body.classList.contains('past')) return;
    world.render(view, now, snap);
    const taken: number[] = [];
    // labels never cover the text of the open chapter or slip under the header
    const card = sections[chapter].querySelector('.card')!.getBoundingClientRect();
    pins.querySelectorAll<HTMLElement>('.pin').forEach((pin) => {
      const at = world!.locate(pin.dataset.part as Group);
      pin.classList.toggle('show', !!at);
      if (!at) return;
      // push a label down when it would sit on top of an earlier one
      let y = at.y;
      while (innerWidth > 860 && taken.some((used) => Math.abs(used - y) < 34)) y += 34;
      taken.push(y);
      pin.style.translate = `${at.x}px ${y}px`;
      const left = at.x > innerWidth * 0.6;
      pin.classList.toggle('left', left);
      const from = left ? at.x - pin.offsetWidth : at.x;
      const covered = from < card.right + 12 && from + pin.offsetWidth > card.left - 12 && y < card.bottom + 24 && y > card.top - 24;
      if (covered || y < 100) pin.classList.remove('show');
    });
  };
  gsap.ticker.add((time) => {
    if (manual) return;
    lenis?.raf(time * 1000);
    frame();
  });
  gsap.ticker.lagSmoothing(0);
  progress(1);
  setTimeout(open, reduced ? 0 : 450);

  Object.assign(window, {
    // deterministic frames for recording: the caller owns both the scroll position and the clock
    __step: (y: number, ms: number) => {
      manual = true;
      scrollTo(0, y);
      ScrollTrigger.update();
      frame(false, ms);
    },
    __go: (i: number) => {
      open();
      const y = i < CHAPTERS.length ? top(i) : $('workbench').offsetTop;
      lenis?.scrollTo(y, { immediate: true, force: true });
      scrollTo(0, y);
      frame(true);
      frame(true);
    },
  });
}

boot().catch((error) => {
  console.error(error);
  document.body.classList.add('nogl', 'ready');
  $('curtain').classList.add('open');
});
