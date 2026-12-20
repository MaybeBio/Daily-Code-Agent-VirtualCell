/** A sequencer at work: turning helix, travelling reading head, called bases and their trace. Illustration only. */
const BASES = ['A', 'C', 'G', 'T'] as const;
const PAIR: Record<string, string> = { A: 'T', T: 'A', C: 'G', G: 'C' };
const COLOR: Record<string, string> = { A: '#e06b86', C: '#6fb3b8', G: '#e8cb8e', T: '#9a7ad6' };
const base = (i: number) => {
  let h = Math.imul(i ^ 0x5bd1e995, 0x9e3779b1);
  h = Math.imul(h ^ (h >>> 15), 0x85ebca6b);
  return BASES[(h ^ (h >>> 13)) >>> 30];
};
const PASS = 3200; // milliseconds for the reading head to cross once

export function runGenome(canvas: HTMLCanvasElement, still: boolean): () => void {
  const g = canvas.getContext('2d')!;
  let width = 0;
  let height = 0;
  const fit = () => {
    const ratio = Math.min(devicePixelRatio, 2);
    width = canvas.clientWidth;
    height = canvas.clientHeight;
    canvas.width = width * ratio;
    canvas.height = height * ratio;
    g.setTransform(ratio, 0, 0, ratio, 0, 0);
  };
  fit();
  addEventListener('resize', fit);
  const start = performance.now();
  let frame = 0;

  const draw = (now: number) => {
    const t = still ? PASS * 0.6 : now - start;
    const head = ((t % PASS) / PASS) * (width + 120) - 60;
    const near = (x: number) => Math.max(0, 1 - Math.abs(x - head) / 90);
    g.clearRect(0, 0, width, height);
    g.lineWidth = 1;
    g.strokeStyle = 'rgba(205,168,106,.08)';
    for (let x = (t / 40) % 32 - 32; x < width; x += 32) {
      g.beginPath();
      g.moveTo(x, 0);
      g.lineTo(x, height);
      g.stroke();
    }

    // the double helix
    const mid = height * 0.3;
    const amp = height * 0.2;
    const step = 17;
    const turn = t / 620;
    const offset = (t / 26) % step;
    const first = Math.floor(t / 26 / step);
    const strand = (x: number, side: number) => mid + side * amp * Math.sin(x / 58 + turn);
    for (let k = -1, x = -step - offset; x < width + step; k++, x += step) {
      const i = first + k + 1;
      const b = base(i);
      const lit = near(x);
      const top = strand(x, 1);
      const bottom = strand(x, -1);
      const half = (top + bottom) / 2;
      g.globalAlpha = 0.3 + 0.7 * Math.max(lit, x < head ? 0.45 : 0);
      g.lineWidth = 2 + lit * 2;
      for (const [from, letter] of [[top, b], [bottom, PAIR[b]]] as const) {
        g.strokeStyle = g.fillStyle = COLOR[letter];
        g.beginPath();
        g.moveTo(x, from);
        g.lineTo(x, half);
        g.stroke();
        g.beginPath();
        g.arc(x, from, 2.6 + lit * 2.4, 0, Math.PI * 2);
        g.fill();
      }
    }
    g.globalAlpha = 1;
    for (const side of [1, -1]) {
      g.strokeStyle = 'rgba(243,220,166,.55)';
      g.lineWidth = 1.4;
      g.beginPath();
      for (let x = 0; x <= width; x += 4) g.lineTo(x, strand(x, side));
      g.stroke();
    }

    // base calls under the helix
    const track = height * 0.62;
    g.textAlign = 'center';
    g.textBaseline = 'middle';
    for (let x = -step - offset, k = -1; x < width + step; k++, x += step) {
      const b = base(first + k + 1);
      const lit = near(x);
      g.font = `${lit > 0.5 ? 700 : 500} ${12 + lit * 8}px ui-monospace, Consolas, monospace`;
      g.fillStyle = COLOR[b];
      g.globalAlpha = x < head ? 0.55 + 0.45 * lit : 0.16 + 0.8 * lit;
      g.fillText(b, x, track);
    }
    g.globalAlpha = 1;

    // chromatogram: one peak per base, drawn as far as the head has read
    const floor = height - 12;
    const tall = height * 0.22;
    for (const letter of BASES) {
      g.strokeStyle = COLOR[letter];
      g.lineWidth = 1.5;
      g.beginPath();
      for (let x = 0; x <= Math.min(width, head); x += 3) {
        const at = (x + offset + step) / step - 1;
        let y = 0;
        for (let j = Math.floor(at) - 1; j <= Math.floor(at) + 2; j++) {
          const i = first + j;
          if (base(i) === letter) y += Math.exp(-(((at - j) * 2.6) ** 2)) * (0.6 + 0.4 * Math.abs(Math.sin(i * 1.7)));
        }
        g.lineTo(x, floor - Math.min(1, y) * tall);
      }
      g.stroke();
    }

    // reading head
    const glow = g.createLinearGradient(head - 70, 0, head + 4, 0);
    glow.addColorStop(0, 'rgba(243,220,166,0)');
    glow.addColorStop(1, 'rgba(243,220,166,.2)');
    g.fillStyle = glow;
    g.fillRect(head - 70, 0, 72, height);
    g.shadowColor = '#ffe9b4';
    g.shadowBlur = 18;
    g.fillStyle = '#fff0c4';
    g.fillRect(head, 0, 2, height);
    g.shadowBlur = 0;
    if (!still) frame = requestAnimationFrame(draw);
  };
  frame = requestAnimationFrame(draw);
  return () => {
    cancelAnimationFrame(frame);
    removeEventListener('resize', fit);
  };
}
