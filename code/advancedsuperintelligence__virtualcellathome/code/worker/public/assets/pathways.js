/**
 * VirtualCellAtHome — Browser 12-Gauge Biological Pathway Fingerprint & Drug-Twin Engine
 * Curated MSigDB Hallmark / Reactome marker programs.
 * License: 0BSD (@advancedsuperintelligence)
 */
(function (globalScope) {
  "use strict";

  const CANONICAL_PATHWAYS = [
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

  const PATHWAY_GENE_SETS = CANONICAL_PATHWAYS.map(
    (p) => new Set(p.genes.map((g) => g.toUpperCase()))
  );

  const RANKING_PRESETS = [
    { key: "", label: "Default (Latest 3/3 Consensus)", pathwayId: "", dir: "desc" },
    { key: "growth_engine:asc", label: "Strongest Growth Engine Shutdown (Proliferation ↓)", pathwayId: "growth_engine", dir: "asc" },
    { key: "cell_cycle_brakes:desc", label: "Highest Cell-Cycle Brakes (p21/p53 Arrest ↑)", pathwayId: "cell_cycle_brakes", dir: "desc" },
    { key: "apoptosis:desc", label: "Strongest Self-Destruct / Apoptosis Trigger (↑)", pathwayId: "apoptosis", dir: "desc" },
    { key: "immune_visibility:desc", label: "Highest Immune Visibility / MHC & CAR-T (↑)", pathwayId: "immune_visibility", dir: "desc" },
    { key: "interferon:desc", label: "Strongest Interferon & Inflammation Surge (↑)", pathwayId: "interferon", dir: "desc" },
    { key: "mapk_signaling:asc", label: "Strongest MAPK / RAS Shutdown (↓)", pathwayId: "mapk_signaling", dir: "asc" },
    { key: "er_stress:asc", label: "Lowest ER / Protein Stress (UPR ↓)", pathwayId: "er_stress", dir: "asc" },
    { key: "er_stress:desc", label: "Highest ER / Protein Stress (UPR ↑)", pathwayId: "er_stress", dir: "desc" },
    { key: "chromatin:desc", label: "Strongest Chromatin & Histone Remodeling (↑)", pathwayId: "chromatin", dir: "desc" },
    { key: "dna_damage:desc", label: "Highest DNA Damage Response (↑)", pathwayId: "dna_damage", dir: "desc" },
    { key: "metabolism:asc", label: "Strongest Metabolism & Glycolysis Shutdown (↓)", pathwayId: "metabolism", dir: "asc" },
    { key: "hypoxia_angiogenesis:asc", label: "Strongest Hypoxia & Blood Vessel Suppression (↓)", pathwayId: "hypoxia_angiogenesis", dir: "asc" },
    { key: "autophagy:desc", label: "Highest Autophagy & Cleanup Activation (↑)", pathwayId: "autophagy", dir: "desc" },
  ];

  function buildSummary(gauges) {
    const active = gauges.filter((g) => Math.abs(g.score) >= 8 && g.matched_genes > 0);
    if (!active.length) {
      return "Subtle or pathway-neutral transcriptional shift across the 12 canonical biological programs.";
    }
    const topUp = active.filter((g) => g.score > 0).sort((a, b) => b.score - a.score);
    const topDown = active.filter((g) => g.score < 0).sort((a, b) => a.score - b.score);
    const parts = [];
    if (topDown.length) {
      const d1 = topDown[0];
      const d2 = topDown[1];
      parts.push(
        d2 && Math.abs(d2.score) >= 20
          ? "Suppresses " + d1.shortName + " (" + d1.score + ") and " + d2.shortName + " (" + d2.score + ")"
          : "Suppresses " + d1.shortName + " (" + d1.score + ")"
      );
    }
    if (topUp.length) {
      const u1 = topUp[0];
      const u2 = topUp[1];
      parts.push(
        u2 && u2.score >= 20
          ? "activates " + u1.shortName + " (+" + u1.score + ") and " + u2.shortName + " (+" + u2.score + ")"
          : "activates " + u1.shortName + " (+" + u1.score + ")"
      );
    }
    if (!parts.length) return "Mild transcriptional response across canonical pathways.";
    const s = parts.join(" while ");
    return s.charAt(0).toUpperCase() + s.slice(1) + ".";
  }

  function scorePathwayFingerprint(rows) {
    // Reference-compatible last-write-wins duplicate resolution (matching CellGemma residual_vec[idxs] = deltas)
    const byGene = new Map();
    for (let i = 0; i < rows.length; i++) {
      const r = rows[i];
      const sym = String(r.gene || "").toUpperCase();
      if (!sym) continue;
      byGene.set(sym, r);
    }

    const gauges = CANONICAL_PATHWAYS.map((pw, idx) => {
      const geneSet = PATHWAY_GENE_SETS[idx];
      const matched = [];
      let lfcSum = 0;
      geneSet.forEach((g) => {
        const hit = byGene.get(g);
        if (hit) {
          const lfc = Number.isFinite(hit.predicted_lfc) ? hit.predicted_lfc : 0;
          matched.push({
            gene: symUpper(hit.gene),
            predicted_lfc: Number(lfc.toFixed(3)),
            direction: lfc >= 0 ? "up" : "down",
          });
          lfcSum += lfc;
        }
      });
      matched.sort((a, b) => Math.abs(b.predicted_lfc) - Math.abs(a.predicted_lfc));
      const count = matched.length;
      const meanLfc = count > 0 ? lfcSum / count : 0;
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
    return { gauges, vector, summary: buildSummary(gauges) };
  }

  function symUpper(s) {
    return String(s || "").toUpperCase();
  }

  function cosineSimilarity(vecA, vecB) {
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

  function findClosestDrugTwins(targetId, targetVector, candidates, topK) {
    const k = topK || 4;
    const scored = [];
    for (let i = 0; i < candidates.length; i++) {
      const c = candidates[i];
      if (c.id === targetId) continue;
      scored.push({
        id: c.id,
        label: c.label,
        dataset: c.dataset,
        cell_context: c.cell_context,
        perturbation_type: c.perturbation_type,
        similarity: cosineSimilarity(targetVector, c.vector),
        summary: c.summary,
      });
    }
    scored.sort((a, b) => b.similarity - a.similarity);
    return scored.slice(0, k);
  }

  globalScope.VCAHPathways = {
    CANONICAL_PATHWAYS,
    RANKING_PRESETS,
    scorePathwayFingerprint,
    cosineSimilarity,
    findClosestDrugTwins,
  };
})(typeof window !== "undefined" ? window : globalThis);
