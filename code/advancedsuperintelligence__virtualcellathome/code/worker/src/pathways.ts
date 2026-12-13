/**
 * VirtualCellAtHome — 12-Gauge Canonical Biological Pathway Fingerprint & Drug-Twin Engine
 * Curated MSigDB Hallmark / Reactome marker programs.
 * License: 0BSD (@advancedsuperintelligence)
 */

export interface PathwayDefinition {
  id: string;
  name: string;
  shortName: string;
  description: string;
  upLabel: string;
  downLabel: string;
  genes: string[];
}

export interface PathwayDriverGene {
  gene: string;
  predicted_lfc: number;
  direction: "up" | "down";
}

export interface PathwayGaugeScore {
  id: string;
  name: string;
  shortName: string;
  description: string;
  upLabel: string;
  downLabel: string;
  /** Normalized pathway score in [-100, +100] */
  score: number;
  matched_genes: number;
  total_genes: number;
  mean_lfc: number;
  top_drivers: PathwayDriverGene[];
}

export interface PathwayFingerprint {
  gauges: PathwayGaugeScore[];
  /** 12-element score vector ordered by CANONICAL_PATHWAYS */
  vector: number[];
  /** 1-sentence plain-English biological summary */
  summary: string;
}

export interface DrugTwinCandidate {
  id: string;
  label: string;
  dataset: string;
  cell_context: string;
  perturbation_type?: string;
  vector: number[];
  summary?: string;
}

export interface DrugTwinMatch {
  id: string;
  label: string;
  dataset: string;
  cell_context: string;
  perturbation_type?: string;
  similarity: number;
  summary?: string;
}

export interface PathwayGeneInput {
  gene: string;
  direction: "up" | "down";
  predicted_lfc: number;
  rank?: number;
}

export const CANONICAL_PATHWAYS: PathwayDefinition[] = [
  {
    id: "growth_engine",
    name: "Growth Engine / Proliferation",
    shortName: "Growth Engine",
    description: "Core cell-division, DNA replication, and MYC/E2F proliferative drive.",
    upLabel: "Growth Acceleration",
    downLabel: "Growth Engine Shutdown",
    genes: [
      "MYC", "MKI67", "TOP2A", "CCND1", "CDK4", "CDK2", "PCNA", "BIRC5",
      "CENPF", "UBE2C", "AURKA", "AURKB", "CCNB1", "CCNA2", "MCM2", "MCM6",
      "E2F1", "TYMS", "RRM2", "CDC20",
    ],
  },
  {
    id: "cell_cycle_brakes",
    name: "Cell-Cycle Brakes",
    shortName: "Cell-Cycle Brakes",
    description: "p53/p21 checkpoint arrest and anti-proliferative tumor-suppressor brakes.",
    upLabel: "Cell-Cycle Arrest",
    downLabel: "Brake Release",
    genes: [
      "CDKN1A", "CDKN1B", "CDKN2A", "GADD45A", "GADD45B", "BTG2", "TP53",
      "RB1", "SESN1", "SESN2", "FOXO3", "CCNG1", "MDM2", "SFN", "TP53INP1",
    ],
  },
  {
    id: "apoptosis",
    name: "Self-Destruct / Apoptosis",
    shortName: "Apoptosis",
    description: "Programmed cell-death triggers, BH3-only effectors, and caspase execution.",
    upLabel: "Apoptosis Triggered",
    downLabel: "Survival / Anti-Apoptotic",
    genes: [
      "BCL2L11", "BAX", "BBC3", "PMAIP1", "FAS", "TNFRSF10B", "CASP3",
      "CASP8", "APAF1", "BID", "BAK1", "BAD", "NOXA", "DDIT4", "TXNIP",
    ],
  },
  {
    id: "er_stress",
    name: "ER / Protein Stress (UPR)",
    shortName: "ER Stress (UPR)",
    description: "Unfolded protein response, chaperone overload, and ER folding stress.",
    upLabel: "High ER / Protein Stress",
    downLabel: "ER Stress Relief",
    genes: [
      "HSPA5", "HSP90B1", "DDIT3", "CALR", "PDIA4", "PDIA3", "XBP1", "ATF4",
      "ATF6", "ERN1", "HERPUD1", "HYOU1", "HSP90AA1", "DNAJB9", "SDF2L1", "CANX",
    ],
  },
  {
    id: "immune_visibility",
    name: "Immune Visibility / MHC & CAR-T",
    shortName: "Immune Visibility",
    description: "MHC-I antigen presentation, T-cell adhesion ligands, and NK recognition.",
    upLabel: "Higher Immune Visibility",
    downLabel: "Immune Evasion",
    genes: [
      "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9",
      "CD274", "NLRC5", "CD58", "ICAM1", "ULBP1", "MICA", "MICB",
    ],
  },
  {
    id: "interferon",
    name: "Interferon & Inflammation",
    shortName: "Interferon",
    description: "Type I/II interferon-stimulated genes, STAT1/IRF1, and NF-kB signaling.",
    upLabel: "Interferon Surge",
    downLabel: "Inflammation Dampened",
    genes: [
      "STAT1", "IRF1", "ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1",
      "CXCL10", "GBP1", "GBP2", "IFI6", "IFI27", "IL6", "TNF", "NFKBIA", "NFKB1",
    ],
  },
  {
    id: "dna_damage",
    name: "DNA Damage Response",
    shortName: "DNA Damage",
    description: "Double-strand break repair, BRCA/RAD51 homologous recombination, and checkpoints.",
    upLabel: "DNA Repair Active",
    downLabel: "DNA Repair Suppressed",
    genes: [
      "BRCA1", "BRCA2", "RAD51", "CHEK1", "CHEK2", "ATM", "ATR", "XRCC5",
      "XRCC6", "PARP1", "H2AX", "DDB2", "XPC", "RRM2B",
    ],
  },
  {
    id: "mapk_signaling",
    name: "MAPK / RAS Signaling",
    shortName: "MAPK / RAS",
    description: "ERK/MEK transcriptional output, DUSP feedback phosphatases, and ETS/AP-1 targets.",
    upLabel: "MAPK Activation",
    downLabel: "MAPK / MEK Shutdown",
    genes: [
      "DUSP4", "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "FOSL1",
      "JUN", "EGR1", "IER3", "PHLDA1", "CCND1", "MYC", "AREG",
    ],
  },
  {
    id: "chromatin",
    name: "Chromatin & Histone Remodeling",
    shortName: "Chromatin",
    description: "Histone locus regulation, HDAC/PRC2 epigenetic modifiers, and SWI/SNF complexes.",
    upLabel: "Chromatin Opening",
    downLabel: "Chromatin Compaction",
    genes: [
      "H1-0", "H3-3B", "HIST1H2BD", "H2AC6", "H2BC5", "HDAC1", "HDAC2",
      "EZH2", "KDM6A", "SMARCA4", "EP300", "CREBBP", "DHRS2", "SAT1",
    ],
  },
  {
    id: "metabolism",
    name: "Metabolism & Glycolysis",
    shortName: "Metabolism",
    description: "Warburg glycolysis, glucose transport, and de novo lipid/cholesterol synthesis.",
    upLabel: "Metabolic Surge",
    downLabel: "Metabolic Shutdown",
    genes: [
      "HK2", "LDHA", "PKM", "ENO1", "GAPDH", "PGK1", "SLC2A1", "PFKP",
      "ALDOA", "TPI1", "FASN", "ACLY", "SCD", "HMGCR", "GBE1",
    ],
  },
  {
    id: "hypoxia_angiogenesis",
    name: "Hypoxia & Blood Vessels",
    shortName: "Hypoxia",
    description: "HIF-1a oxygen-starvation response, VEGF angiogenesis, and pH buffering.",
    upLabel: "Hypoxia Response",
    downLabel: "Hypoxia Suppressed",
    genes: [
      "VEGFA", "HIF1A", "CA9", "CA12", "NDRG1", "BNIP3", "ADM", "SERPINE1",
      "LOX", "EGLN3", "PGF", "PDK1",
    ],
  },
  {
    id: "autophagy",
    name: "Autophagy & Cleanup",
    shortName: "Autophagy",
    description: "Lysosomal recycling, autophagosome assembly, and cellular waste clearance.",
    upLabel: "Autophagy Activated",
    downLabel: "Autophagy Reduced",
    genes: [
      "SQSTM1", "MAP1LC3B", "BECN1", "ATG5", "ATG7", "ULK1", "LAMP1",
      "LAMP2", "CTSD", "PSAP", "GABARAPL1", "TFEB", "WIPI1",
    ],
  },
];

// Precompute uppercase gene lookup sets per pathway for < 0.2 ms scoring
const PATHWAY_GENE_SETS: Set<string>[] = CANONICAL_PATHWAYS.map(
  (p) => new Set(p.genes.map((g) => g.toUpperCase()))
);

export type GeneMissingnessState = "measured" | "zero" | "unreported" | "unavailable";

/**
 * Reference-compatible duplicate-gene resolution matching Google DeepMind's
 * CellGemma ExpressionDecoder (`residual_vec[idxs] = deltas`): last-write-wins.
 */
export function resolveDuplicateGenesLastWriteWins(
  rows: PathwayGeneInput[]
): Map<string, PathwayGeneInput> {
  const byGene = new Map<string, PathwayGeneInput>();
  for (const r of rows) {
    const sym = r.gene.toUpperCase();
    byGene.set(sym, r);
  }
  return byGene;
}

/**
 * Explicit 3-way missingness classifier (+ "measured" for non-zero observed/decoded values):
 * - "unavailable": gene is outside the assay / dataset baseline universe
 * - "unreported": gene is in the assay universe but was not emitted in the Stage-1 top-K stream
 * - "zero": gene was explicitly emitted/measured with value 0
 * - "measured": gene was emitted/measured with a non-zero value
 */
export function classifyGeneMissingness(
  gene: string,
  byGene: ReadonlyMap<string, PathwayGeneInput>,
  assayUniverse?: ReadonlySet<string> | null
): GeneMissingnessState {
  const sym = gene.toUpperCase();
  if (assayUniverse && !assayUniverse.has(sym)) {
    return "unavailable";
  }
  const hit = byGene.get(sym);
  if (!hit) {
    return "unreported";
  }
  const val = Number.isFinite(hit.predicted_lfc) ? hit.predicted_lfc : 0;
  return Math.abs(val) < 1e-12 ? "zero" : "measured";
}

/**
 * Score a decoded gene list against all 12 canonical biological pathways.
 * Uses reference-compatible last-write-wins duplicate resolution (`residual_vec[idxs] = deltas`).
 * Works seamlessly for both full 4,096-gene CellGemma outputs and compact top-N lists.
 */
export function scorePathwayFingerprint(rows: PathwayGeneInput[]): PathwayFingerprint {
  const byGene = resolveDuplicateGenesLastWriteWins(rows);

  const gauges: PathwayGaugeScore[] = CANONICAL_PATHWAYS.map((pw, idx) => {
    const geneSet = PATHWAY_GENE_SETS[idx];
    const matched: PathwayDriverGene[] = [];
    let lfcSum = 0;

    for (const g of geneSet) {
      const hit = byGene.get(g);
      if (hit) {
        const lfc = Number.isFinite(hit.predicted_lfc) ? hit.predicted_lfc : 0;
        matched.push({
          gene: hit.gene.toUpperCase(),
          predicted_lfc: Number(lfc.toFixed(3)),
          direction: lfc >= 0 ? "up" : "down",
        });
        lfcSum += lfc;
      }
    }

    matched.sort((a, b) => Math.abs(b.predicted_lfc) - Math.abs(a.predicted_lfc));
    const count = matched.length;
    const meanLfc = count > 0 ? lfcSum / count : 0;

    // Coverage weighting: 1 gene gives moderate confidence (~0.58), 3+ genes reach full 1.0 weight
    const coverage = count > 0 ? Math.min(1.0, Math.sqrt(count / 3.0)) : 0;
    const rawScore = count > 0 ? Math.tanh(meanLfc / 1.8) * coverage * 100 : 0;
    const score = Number(Math.max(-100, Math.min(100, rawScore)).toFixed(1));

    return {
      id: pw.id,
      name: pw.name,
      shortName: pw.shortName,
      description: pw.description,
      upLabel: pw.upLabel,
      downLabel: pw.downLabel,
      score,
      matched_genes: count,
      total_genes: pw.genes.length,
      mean_lfc: Number(meanLfc.toFixed(3)),
      top_drivers: matched.slice(0, 5),
    };
  });

  const vector = gauges.map((g) => g.score);
  const summary = buildPlainEnglishSummary(gauges);

  return { gauges, vector, summary };
}

function buildPlainEnglishSummary(gauges: PathwayGaugeScore[]): string {
  const active = gauges.filter((g) => Math.abs(g.score) >= 8 && g.matched_genes > 0);
  if (active.length === 0) {
    return "Subtle or pathway-neutral transcriptional shift across the 12 canonical biological programs.";
  }
  const topUp = [...active].filter((g) => g.score > 0).sort((a, b) => b.score - a.score);
  const topDown = [...active].filter((g) => g.score < 0).sort((a, b) => a.score - b.score);

  const parts: string[] = [];
  if (topDown.length > 0) {
    const d1 = topDown[0];
    const d2 = topDown[1];
    parts.push(
      d2 && Math.abs(d2.score) >= 20
        ? `Suppresses ${d1.shortName} (${d1.score}) and ${d2.shortName} (${d2.score})`
        : `Suppresses ${d1.shortName} (${d1.score})`
    );
  }
  if (topUp.length > 0) {
    const u1 = topUp[0];
    const u2 = topUp[1];
    parts.push(
      u2 && u2.score >= 20
        ? `activates ${u1.shortName} (+${u1.score}) and ${u2.shortName} (+${u2.score})`
        : `activates ${u1.shortName} (+${u1.score})`
    );
  }
  if (parts.length === 0) {
    return "Mild transcriptional response across canonical pathways.";
  }
  const sentence = parts.join(" while ");
  return sentence.charAt(0).toUpperCase() + sentence.slice(1) + ".";
}

/**
 * Cosine similarity between two equal-length pathway score vectors in [-1, +1].
 */
export function cosineSimilarity(vecA: number[], vecB: number[]): number {
  const n = Math.min(vecA.length, vecB.length);
  let dot = 0;
  let normA = 0;
  let normB = 0;
  for (let i = 0; i < n; i++) {
    const a = vecA[i];
    const b = vecB[i];
    dot += a * b;
    normA += a * a;
    normB += b * b;
  }
  if (normA <= 1e-12 || normB <= 1e-12) return 0;
  return Number((dot / (Math.sqrt(normA) * Math.sqrt(normB))).toFixed(4));
}

/**
 * Find the closest biological "drug twins" in the atlas by 12-gauge cosine similarity.
 */
export function findClosestDrugTwins(
  targetId: string,
  targetVector: number[],
  candidates: DrugTwinCandidate[],
  topK = 4
): DrugTwinMatch[] {
  const scored: DrugTwinMatch[] = [];
  for (const c of candidates) {
    if (c.id === targetId) continue;
    const sim = cosineSimilarity(targetVector, c.vector);
    scored.push({
      id: c.id,
      label: c.label,
      dataset: c.dataset,
      cell_context: c.cell_context,
      perturbation_type: c.perturbation_type,
      similarity: sim,
      summary: c.summary,
    });
  }
  scored.sort((a, b) => b.similarity - a.similarity);
  return scored.slice(0, topK);
}
