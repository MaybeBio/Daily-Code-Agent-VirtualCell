// Layout and hit testing in canvas CSS coordinates, independent of device pixel ratio.
// Rows are {gene, value, unit}. Call once per receipt or resize, outside the draw loop.
export function layout(rows, {cx, cy, radius, span, maximum}) {
  if (!rows.length) return [];
  if (new Set(rows.map(row => row.unit)).size !== 1) throw Error('Separate different units');
  if (!rows.every(r => Number.isFinite(r.value))) throw Error('Non-finite gene value');
  const max = maximum ?? Math.max(...rows.map(row => Math.abs(row.value)));
  if (!Number.isFinite(max) || max < 0 || rows.some(r => Math.abs(r.value) > max))
    throw Error('Scale must include all displayed values');
  return rows.map((row, i) => {
    const angle = i * 2 * Math.PI / rows.length - Math.PI / 2;
    const dx = Math.cos(angle), dy = Math.sin(angle);
    const length = max ? span * Math.abs(row.value) / max : 0;
    return {row, x1:cx+radius*dx, y1:cy+radius*dy,
      x2:cx+(radius+length)*dx, y2:cy+(radius+length)*dy, length};
  });
}
export function closestSpoke(bars, x, y, tolerance = 6) {
  let best = null, distance = Infinity;
  for (const bar of bars) {
    const dx = bar.x2-bar.x1, dy = bar.y2-bar.y1;
    const t = Math.max(0,Math.min(1,((x-bar.x1)*dx+(y-bar.y1)*dy)/(dx*dx+dy*dy || 1)));
    const d = Math.hypot(x-bar.x1-t*dx, y-bar.y1-t*dy);
    if (d <= tolerance && d < distance) { best = bar; distance = d; }
  }
  return best?.row ?? null;
}
