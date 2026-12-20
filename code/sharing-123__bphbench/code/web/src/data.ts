export interface Score { method: string; fold?: number; macro_f1: number }
export interface Results {
  cells: number; donors: number; libraries: number; series: string[];
  lineages: string[]; studies: string[]; layouts: string[]; study_cells: Record<string, number>;
  summary: { method: string; study_mixing: number; label_silhouette: number }[];
  internal: Score[]; external: Score[];
}

export const METHODS = [
  { key: 'pca', name: 'PCA', cv: 'PCA (HVG)', ext: 'PCA (HVG, fit on D only)', sum: 'PCA (HVG)' },
  { key: 'harmony', name: 'Harmony', cv: 'Harmony (PCA)', ext: 'Harmony (PCA)', sum: 'Harmony (PCA)' },
  { key: 'scvi', name: 'scVI', cv: 'scVI (batch=library)', ext: 'scVI (batch=library)', sum: 'scVI (batch=library)' },
  { key: 'gf', name: 'Geneformer', cv: 'Geneformer-10M zero-shot (L512)', ext: 'Geneformer-10M zero-shot (L512)', sum: 'Geneformer-10M zero-shot (L512)' },
] as const;

export function published(r: Results) {
  return METHODS.map((m) => {
    const folds = r.internal.filter((x) => x.method === m.cv);
    const sum = r.summary.find((x) => x.method === m.sum)!;
    return {
      key: m.key,
      name: m.name,
      internal: folds.reduce((s, x) => s + x.macro_f1, 0) / folds.length,
      external: r.external.find((x) => x.method === m.ext)!.macro_f1,
      mixing: sum.study_mixing,
      silhouette: sum.label_silhouette,
    };
  });
}

export async function load() {
  const get = async (p: string) => {
    const res = await fetch(`data/${p}`);
    if (!res.ok) throw new Error(`${p}: ${res.status}`);
    return res;
  };
  const results: Results = await (await get('results.json')).json();
  const [layouts, codes] = await Promise.all(
    ['layouts.bin', 'codes.bin'].map(async (p) => (await get(p)).arrayBuffer()),
  );
  return { results, layouts: new Int16Array(layouts), codes: new Uint8Array(codes) };
}
