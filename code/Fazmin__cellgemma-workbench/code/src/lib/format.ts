export function fmtLfc(v: number | null | undefined, digits = 2): string {
  if (v == null || !Number.isFinite(v)) return "–";
  const s = Math.abs(v).toFixed(digits);
  return v > 0 ? `+${s}` : v < 0 ? `−${s}` : s;
}

export function fmtInt(v: number | null | undefined): string {
  if (v == null) return "–";
  return v.toLocaleString("en-US");
}

export function fmtCompact(v: number): string {
  if (Math.abs(v) >= 1e6) return `${(v / 1e6).toFixed(1)}M`;
  if (Math.abs(v) >= 1e4) return `${Math.round(v / 1e3)}K`;
  return v.toLocaleString("en-US");
}

export function fmtDuration(ms: number | null | undefined): string {
  if (ms == null || !Number.isFinite(ms)) return "–";
  const s = Math.round(ms / 1000);
  if (s < 60) return `${s}s`;
  const m = Math.floor(s / 60);
  if (m < 60) return `${m}m ${String(s % 60).padStart(2, "0")}s`;
  const h = Math.floor(m / 60);
  return `${h}h ${String(m % 60).padStart(2, "0")}m`;
}

export function fmtBytes(b: number | null | undefined): string {
  if (b == null) return "–";
  if (b >= 1e9) return `${(b / 1e9).toFixed(1)} GB`;
  if (b >= 1e6) return `${(b / 1e6).toFixed(0)} MB`;
  return `${Math.max(1, Math.round(b / 1e3))} KB`;
}

export function fmtWhen(iso: string | null | undefined): string {
  if (!iso) return "–";
  const d = new Date(iso);
  const diff = (Date.now() - d.getTime()) / 1000;
  if (diff < 60) return "just now";
  if (diff < 3600) return `${Math.floor(diff / 60)} min ago`;
  if (diff < 86400 && d.getDate() === new Date().getDate())
    return d.toLocaleTimeString([], { hour: "2-digit", minute: "2-digit" });
  return d.toLocaleDateString([], { day: "numeric", month: "short", year: diff > 300 * 86400 ? "numeric" : undefined });
}

export const KIND_LABEL: Record<string, string> = {
  drug: "Drug",
  knockdown: "Knockdown",
  cytokine: "Cytokine",
  clinical: "Clinical",
  combo: "Combination",
  custom: "Custom",
};

export const CATEGORY_LABEL: Record<string, string> = {
  small_molecule: "Small molecules",
  genetic: "Genetic perturbations",
  cytokine: "Cytokines",
  clinical: "Clinical",
};

/** Parse streamed model text into ordered up/down gene lists (first occurrence wins). */
export function parseStream(text: string): { up: string[]; down: string[] } {
  const up: string[] = [];
  const down: string[] = [];
  const seenU = new Set<string>();
  const seenD = new Set<string>();
  const toks = text.split(/\s+/);
  // The last token may be incomplete while streaming.
  const complete = /\s$/.test(text) ? toks : toks.slice(0, -1);
  for (const t of complete) {
    if (t.length < 2) continue;
    const g = t.slice(1).toUpperCase();
    if (t[0] === "+" && !seenU.has(g)) {
      seenU.add(g);
      up.push(g);
    } else if (t[0] === "-" && !seenD.has(g)) {
      seenD.add(g);
      down.push(g);
    }
  }
  return { up, down };
}
