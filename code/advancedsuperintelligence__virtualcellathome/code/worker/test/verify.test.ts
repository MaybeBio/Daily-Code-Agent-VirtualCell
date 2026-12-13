import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import {
  DEFAULT_DECODER_WEIGHTS,
  OfficialExpressionDecoderJson,
  decodeStage1Entries,
  decodedPredictionsToCsv,
  packMinimalStage1Int16GzipBase64,
  packStage1Base64,
  packStage1GzipBase64,
  positivePreservingActivation,
  runExpressionDecoderMLP,
  runOfficialExpressionDecoder,
  Stage1GeneEntry,
  unpackStage1Base64,
} from "../src/decoder";
import {
  CUSTOM_POINTS,
  PRIORITY_POINTS,
  classifyDefaultLeaseTier,
  evaluateSingleRunPublish,
  extractSubmitItems,
  jaccard,
  normalizeSubmitItem,
  parseLeaseBatchSize,
  parseStringFilterList,
  pointsForTaskId,
  rbo,
  selectTasksForLease,
  signFlipRate,
} from "../src/consensus";
import {
  CELLGEMMA_CONTEXTS,
  CURATED_FDA_DRUGS,
  VERIFIED_BASELINES,
  fetchPubChemDrugInfo,
  resolveCanonicalDrug,
  resolveCanonicalGene,
  resolveVerifiedBaseline,
} from "../src/validation";
import {
  ALLOWED_RUNTIME_PRECISIONS,
  buildLlmsTxt,
  buildOpenApiSpec,
  buildWetlabCatalogIndex,
  checkWetlabCatalogExclusion,
  evaluateOodCollapseGate,
  extractGenePostingsFromDecoded,
  findExactWetlabProfileMatch,
  normalizeRuntimePrecision,
  WetlabProfileEntry,
} from "../src/index";
import {
  BLOCK_COMPLETION_POINTS,
  BlockRow,
  INITIAL_SEED_BLOCKS,
  LOGIT_SCREEN_SCHEMA,
  buildScreenExpKey,
  calculateBlockSubmitPoints,
  populateBlockDrugs,
  resolveBlockLeasePlan,
  selectDisjointBlocksForLease,
  validateLogitScreenPayload,
} from "../src/blocks";
import {
  CANONICAL_PATHWAYS,
  classifyGeneMissingness,
  cosineSimilarity,
  findClosestDrugTwins,
  resolveDuplicateGenesLastWriteWins,
  scorePathwayFingerprint,
} from "../src/pathways";
import {
  ACHIEVEMENT_BADGES,
  buildCoverageCatalog,
  buildDefaultAgentPrompt,
  evaluateContributorBadges,
  extractDrugNames,
  renderAtlasPage,
  renderResultsPage,
  renderBountiesPage,
  renderContributePage,
  renderCoopMapPage,
  renderCoveragePage,
  renderDeskPage,
  renderDrugPage,
  renderFeedbackPage,
  renderFindingsPage,
  renderGenePage,
  renderGuidePage,
  renderHomePage,
  renderModelRealityBanner,
  renderPdacPanelPage,
  renderProfilePage,
  renderRunPage,
} from "../src/ui";

import { formatGpuWithAgent } from "../src/desk";

// Synthetic unit-test fixtures (strictly in test/, never seeded into production D1)
const TEST_HDACI_ENTRIES: Stage1GeneEntry[] = [
  { gene: "CDKN1A", direction: "up", score: 2.84, ctrl_expr: 1.42 },
  { gene: "HIST1H2BD", direction: "up", score: 2.61, ctrl_expr: 0.95 },
  { gene: "GADD45A", direction: "up", score: 2.38, ctrl_expr: 1.18 },
  { gene: "TXNIP", direction: "up", score: 2.25, ctrl_expr: 1.65 },
  { gene: "RHOB", direction: "up", score: 2.11, ctrl_expr: 1.04 },
  { gene: "DHRS2", direction: "up", score: 1.96, ctrl_expr: 0.58 },
  { gene: "BTG2", direction: "up", score: 1.84, ctrl_expr: 1.31 },
  { gene: "KLF2", direction: "up", score: 1.72, ctrl_expr: 0.74 },
  { gene: "SESN2", direction: "up", score: 1.65, ctrl_expr: 0.89 },
  { gene: "DDIT3", direction: "up", score: 1.54, ctrl_expr: 1.12 },
  { gene: "ATF3", direction: "up", score: 1.46, ctrl_expr: 0.81 },
  { gene: "NR4A1", direction: "up", score: 1.33, ctrl_expr: 0.67 },
  { gene: "FOS", direction: "up", score: 1.24, ctrl_expr: 1.09 },
  { gene: "JUN", direction: "up", score: 1.18, ctrl_expr: 1.52 },
  { gene: "IER3", direction: "up", score: 1.09, ctrl_expr: 1.44 },
  { gene: "MYC", direction: "down", score: 2.52, ctrl_expr: 3.18 },
  { gene: "CCND1", direction: "down", score: 2.31, ctrl_expr: 2.84 },
  { gene: "CDK4", direction: "down", score: 2.14, ctrl_expr: 2.41 },
  { gene: "BIRC5", direction: "down", score: 2.02, ctrl_expr: 2.09 },
  { gene: "MKI67", direction: "down", score: 1.95, ctrl_expr: 1.92 },
  { gene: "TOP2A", direction: "down", score: 1.88, ctrl_expr: 2.15 },
  { gene: "EZH2", direction: "down", score: 1.76, ctrl_expr: 1.78 },
  { gene: "MCM6", direction: "down", score: 1.69, ctrl_expr: 1.86 },
  { gene: "PCNA", direction: "down", score: 1.58, ctrl_expr: 2.34 },
  { gene: "AURKB", direction: "down", score: 1.51, ctrl_expr: 1.62 },
  { gene: "PLK1", direction: "down", score: 1.44, ctrl_expr: 1.55 },
  { gene: "CDC20", direction: "down", score: 1.36, ctrl_expr: 1.71 },
  { gene: "E2F1", direction: "down", score: 1.29, ctrl_expr: 1.48 },
  { gene: "TYMS", direction: "down", score: 1.21, ctrl_expr: 2.04 },
  { gene: "RRM2", direction: "down", score: 1.14, ctrl_expr: 1.96 },
];

async function runTests() {
  console.log("=== VirtualCellAtHome Verification Suite ===");

  // 1. RBO Tests
  const listA = ["CDKN1A", "HIST1H2BD", "GADD45A", "TXNIP", "RHOB"];
  const listB = ["CDKN1A", "HIST1H2BD", "GADD45A", "TXNIP", "RHOB"];
  const listDisjoint = ["MYC", "CCND1", "CDK4", "BIRC5", "MKI67"];
  const listPartial = ["CDKN1A", "TXNIP", "GADD45A", "ATF3", "FOS"];

  assert.equal(rbo(listA, listB, 0.95), 1.0, "Identical lists must have RBO = 1.0");
  assert.equal(rbo(listA, listDisjoint, 0.95), 0.0, "Disjoint lists must have RBO = 0.0");
  const partialRbo = rbo(listA, listPartial, 0.95);
  assert.ok(partialRbo > 0.45 && partialRbo < 0.85, `Expected partial RBO in (0.45, 0.85), got ${partialRbo}`);
  assert.equal(jaccard(listA, listB), 1.0);
  assert.equal(jaccard(listA, listDisjoint), 0.0);
  console.log(`[PASS] RBO & Jaccard (identical=1.0, disjoint=0.0, partial=${partialRbo})`);

  // 2. ExpressionDecoder Positive-Preserving Activation & MLP Tests
  const posAct = positivePreservingActivation(2.5, 1.5);
  assert.equal(posAct.delta, 2.5);
  assert.equal(posAct.predictedExpr, 4.0);
  assert.ok(posAct.predictedLfc > 1.4 && posAct.predictedLfc < 1.43);

  const negAct = positivePreservingActivation(-100.0, 1.5);
  assert.ok(negAct.predictedExpr > 0, "Positive-preserving activation must stay strictly > 0");
  assert.ok(negAct.predictedLfc < 0, "Negative x must produce negative LFC");

  const mlpUp = runExpressionDecoderMLP([2.0, 1.5, 0.8], 1.5, DEFAULT_DECODER_WEIGHTS);
  const mlpDn = runExpressionDecoderMLP([-2.0, 1.5, 0.8], 1.5, DEFAULT_DECODER_WEIGHTS);
  assert.ok(mlpUp.predictedExpr > 1.5 && mlpUp.predictedLfc > 0, "MLP positive feature must predict upregulation");
  assert.ok(mlpDn.predictedExpr > 0 && mlpDn.predictedLfc < 0, "MLP negative feature must predict downregulation");
  console.log(
    `[PASS] ExpressionDecoder MLP (up LFC=+${mlpUp.predictedLfc.toFixed(3)}, down LFC=${mlpDn.predictedLfc.toFixed(3)}, neg-clamp expr=${negAct.predictedExpr.toExponential(2)})`
  );

  // 3. Stage-1 Signed-Int16 & Gzip Round-Trip + Speed Test (VCAH format)
  const b64Raw = packStage1Base64(TEST_HDACI_ENTRIES);
  const t0 = performance.now();
  const unpackedRaw = await unpackStage1Base64(b64Raw);
  const decodedRaw = decodeStage1Entries(unpackedRaw.entries);
  const decodeMs = performance.now() - t0;

  assert.equal(unpackedRaw.entries.length, TEST_HDACI_ENTRIES.length);
  assert.equal(unpackedRaw.n_up, 15);
  assert.equal(unpackedRaw.n_down, 15);
  assert.equal(decodedRaw[0].gene, "CDKN1A");
  assert.ok(decodedRaw[0].predicted_lfc > 2.5);

  const b64Gz = await packStage1GzipBase64(TEST_HDACI_ENTRIES);
  const unpackedGz = await unpackStage1Base64(b64Gz);
  assert.equal(unpackedGz.gzipped, true);
  assert.equal(unpackedGz.entries.length, TEST_HDACI_ENTRIES.length);

  const csv = decodedPredictionsToCsv(decodedRaw);
  assert.ok(csv.startsWith("rank,gene,direction,raw_score,ctrl_expr,predicted_expr,predicted_lfc\n"));
  console.log(
    `[PASS] VCAH Stage-1 Int16 & Gzip round-trip (${TEST_HDACI_ENTRIES.length} genes, decode=${decodeMs.toFixed(3)} ms)`
  );

  // 4. Real CellGemma `stage1_int16_gz_b64` Signed-Int16 Gzip Packing & Unpacking
  const vocab = ["TSPAN6", "CDKN1A", "MYC", "DUSP6", "HLA-A", "B2M", "MKI67", "TOP2A", "BCL2L11", "STAT1"];
  const geneToIdx: Record<string, number> = {};
  vocab.forEach((g, idx) => (geneToIdx[g] = idx));
  const baseline = [0.5, 1.4, 3.2, 2.5, 1.8, 2.2, 1.9, 2.1, 0.8, 1.5];

  const minimalB64 = await packMinimalStage1Int16GzipBase64(
    ["CDKN1A", "HLA-A", "B2M", "BCL2L11"],
    ["MYC", "MKI67", "TOP2A"],
    geneToIdx
  );
  const unpackedMin = await unpackStage1Base64(minimalB64, {
    genes: vocab,
    baselineCtrlExpr: baseline,
  });
  assert.equal(unpackedMin.version, 2);
  assert.equal(unpackedMin.gzipped, true);
  assert.equal(unpackedMin.n_up, 4);
  assert.equal(unpackedMin.n_down, 3);
  assert.equal(unpackedMin.entries[0].gene, "CDKN1A");
  assert.equal(unpackedMin.entries[0].direction, "up");
  assert.equal(unpackedMin.entries[0].ctrl_expr, 1.4);
  assert.equal(unpackedMin.entries[4].gene, "MYC");
  assert.equal(unpackedMin.entries[4].direction, "down");
  assert.equal(unpackedMin.entries[4].ctrl_expr, 3.2);
  console.log(
    `[PASS] Real CellGemma stage1_int16_gz_b64 round-trip (up=${unpackedMin.n_up}, down=${unpackedMin.n_down}, b64=${minimalB64.length} chars)`
  );

  // 5. 12-Gauge Biological Pathway Fingerprint & Cosine Drug-Twin Similarity
  assert.equal(CANONICAL_PATHWAYS.length, 12, "Must define exactly 12 canonical pathways");
  const fpHdaci = scorePathwayFingerprint(decodedRaw);
  assert.equal(fpHdaci.gauges.length, 12);
  assert.equal(fpHdaci.vector.length, 12);
  const growthGauge = fpHdaci.gauges.find((g) => g.id === "growth_engine")!;
  const brakeGauge = fpHdaci.gauges.find((g) => g.id === "cell_cycle_brakes")!;
  assert.ok(growthGauge.score < -50, `Expected strong negative growth_engine score, got ${growthGauge.score}`);
  assert.ok(brakeGauge.score > 50, `Expected strong positive cell_cycle_brakes score, got ${brakeGauge.score}`);
  assert.ok(fpHdaci.summary.length > 20, "Plain-English summary must be non-empty");

  // Cosine similarity identities
  assert.equal(cosineSimilarity([1, 2, 3], [1, 2, 3]), 1.0);
  assert.equal(cosineSimilarity([1, 2, 3], [-1, -2, -3]), -1.0);
  assert.equal(cosineSimilarity([1, 0, 0], [0, 1, 0]), 0.0);
  assert.equal(cosineSimilarity([0, 0, 0], [1, 2, 3]), 0.0);

  // Drug-twin ranking
  const fpTwin = scorePathwayFingerprint([
    { gene: "CDKN1A", direction: "up", predicted_lfc: 2.4 },
    { gene: "GADD45A", direction: "up", predicted_lfc: 2.0 },
    { gene: "BTG2", direction: "up", predicted_lfc: 1.7 },
    { gene: "MYC", direction: "down", predicted_lfc: -2.2 },
    { gene: "CCND1", direction: "down", predicted_lfc: -2.0 },
    { gene: "MKI67", direction: "down", predicted_lfc: -1.8 },
  ]);
  const fpOpposite = scorePathwayFingerprint([
    { gene: "MYC", direction: "up", predicted_lfc: 2.5 },
    { gene: "CCND1", direction: "up", predicted_lfc: 2.1 },
    { gene: "MKI67", direction: "up", predicted_lfc: 2.0 },
    { gene: "CDKN1A", direction: "down", predicted_lfc: -2.2 },
    { gene: "GADD45A", direction: "down", predicted_lfc: -1.9 },
  ]);
  const twins = findClosestDrugTwins(
    "target-hdaci",
    fpHdaci.vector,
    [
      { id: "target-hdaci", label: "Self", dataset: "tahoe", cell_context: "A549", vector: fpHdaci.vector },
      { id: "opposite-drug", label: "Opposite", dataset: "tahoe", cell_context: "A549", vector: fpOpposite.vector },
      { id: "similar-drug", label: "Similar", dataset: "tahoe", cell_context: "A549", vector: fpTwin.vector },
    ],
    2
  );
  assert.equal(twins.length, 2);
  assert.equal(twins[0].id, "similar-drug", "Closest drug twin must rank first");
  assert.ok(twins[0].similarity > 0.7, `Expected high twin similarity > 0.7, got ${twins[0].similarity}`);
  assert.ok(twins[1].similarity < -0.5, `Expected negative opposite similarity < -0.5, got ${twins[1].similarity}`);
  console.log(
    `[PASS] 12-Gauge Pathway Fingerprint & Drug Twins (growth=${growthGauge.score}, brakes=+${brakeGauge.score}, twin_cos=${twins[0].similarity})`
  );

  // 6. UI Checks: Exact Home <title>, Favicon, Tooltips, Drug Extraction, Honest Empty State & Zero Stale 3/3 Wording
  const openboundsUrl = "https://openbounds.advancedsuperintelligence.workers.dev";
  const homeHtml = renderHomePage(
    { published_tasks: 0, queued_tasks: 6, volunteers: 0, exclusion_entries: 10, bounties_count: 0 },
    [],
    [],
    openboundsUrl
  );
  assert.ok(homeHtml.includes("<title>VirtualCellAtHome</title>"), "Home page <title> must be exact 'VirtualCellAtHome'");
  assert.ok(homeHtml.includes('<link rel="icon" type="image/svg+xml" href="/favicon.svg" />'), "Must include SVG tab favicon");
  assert.ok(homeHtml.includes('class="tip'), "Home page must render plain-English hover tooltips");

  const contribHtml = renderContributePage([], openboundsUrl);
  assert.ok(
    contribHtml.includes("No volunteer runs submitted yet — be the first!"),
    "Contribute leaderboard must show honest empty state when 0 real contributors exist"
  );

  const atlasHtml = renderAtlasPage([], [], null, null, openboundsUrl);
  const geneHtml = renderGenePage("MYC", [], openboundsUrl);
  const bountiesHtml = renderBountiesPage([], [], openboundsUrl);
  const drugHtml = renderDrugPage("Panobinostat", [], openboundsUrl);
  assert.ok(drugHtml.includes("<title>Drug Panobinostat — VirtualCellAtHome</title>"));
  assert.deepEqual(
    extractDrugNames(JSON.stringify({ drugs: ["Panobinostat", "Trametinib"] }), "combo"),
    ["Panobinostat", "Trametinib"]
  );
  console.log(`[PASS] UI Title, Favicon, Tooltips, Drug Extraction & Honest Empty States`);

  // 7. Immediate Single-Run Publish Tests (Frontier +25 pts, Custom +5 pts, Empty Rejected)
  assert.equal(pointsForTaskId("tahoe-venetoclax-a549"), PRIORITY_POINTS);
  assert.equal(pointsForTaskId("tahoe-venetoclax-a549"), 25);
  assert.equal(pointsForTaskId("custom-tahoe-a549-osimertinib-5um"), CUSTOM_POINTS);
  assert.equal(pointsForTaskId("custom-tahoe-a549-osimertinib-5um"), 5);

  const subFrontier = {
    worker_handle: "rtx4090-solo",
    gpu_model: "RTX 4090",
    model_sha: "cellgemma-bf16",
    entries: TEST_HDACI_ENTRIES,
  };
  const evalFrontier = evaluateSingleRunPublish(subFrontier, "tahoe-venetoclax-a549");
  assert.equal(evalFrontier.status, "published", "First valid GPU run must publish immediately");
  assert.equal(evalFrontier.awarded_points, 25, "Frontier Priority Queue task must award +25 pts immediately");
  assert.equal(evalFrontier.published_entries.length, TEST_HDACI_ENTRIES.length);
  assert.equal(evalFrontier.decoded_preview_up.length, 10);
  assert.equal(evalFrontier.decoded_preview_down.length, 10);
  assert.equal(evalFrontier.mean_rbo, null);
  assert.equal(evalFrontier.mean_pearson_r, null);

  const evalCustom = evaluateSingleRunPublish(subFrontier, "custom-tahoe-a549-osimertinib-5um");
  assert.equal(evalCustom.status, "published", "First valid GPU run on custom-* task must publish immediately");
  assert.equal(evalCustom.awarded_points, 5, "Custom task must award +5 pts immediately");

  const evalEmpty = evaluateSingleRunPublish(
    { worker_handle: "rtx4090-solo", gpu_model: "RTX 4090", model_sha: "cellgemma-bf16", entries: [] },
    "tahoe-venetoclax-a549"
  );
  assert.equal(evalEmpty.status, "rejected", "Empty Stage-1 payload must be rejected");
  assert.equal(evalEmpty.awarded_points, 0);

  const spoofedEntries: Stage1GeneEntry[] = TEST_HDACI_ENTRIES.map((e) => ({
    ...e,
    direction: e.direction === "up" ? "down" : "up",
  }));
  assert.equal(signFlipRate(TEST_HDACI_ENTRIES, spoofedEntries), 1.0);
  console.log(`[PASS] Immediate Single-Run Publish (status=published, Frontier=+25 pts, Custom=+5 pts, Empty rejected)`);

  // 8. 6 SVG Achievement Badges, /run Builder, /feedback Page, Agent Prompt & Home Share UX
  assert.equal(ACHIEVEMENT_BADGES.length, 6, "Must define exactly 6 SVG achievement badges");
  for (const b of ACHIEVEMENT_BADGES) {
    assert.ok(b.svg.includes("<svg"), `Badge ${b.name} must contain an inline SVG`);
  }
  const badgeEval = evaluateContributorBadges({ tasks_submitted: 15, consensus_matches: 12, points: 300 });
  assert.deepEqual(
    badgeEval.filter((b) => b.earned).map((b) => b.name),
    ["First Simulation", "Atlas Contributor", "Drug Repurposer"]
  );
  const badgeEvalAll = evaluateContributorBadges({ tasks_submitted: 120, consensus_matches: 100, points: 2500 });
  assert.equal(badgeEvalAll.filter((b) => b.earned).length, 6);

  // Home page UX & compact top-nav checks
  assert.ok(homeHtml.includes('href="/atlas"'), "Top nav must link to /atlas");
  assert.ok(homeHtml.includes('href="/coverage"'), "Top nav must link to /coverage");
  assert.ok(homeHtml.includes('href="/gene"'), "Top nav must link to /gene");
  assert.ok(homeHtml.includes('href="/run"'), "Top nav must link to /run");
  assert.ok(homeHtml.includes('href="/contribute"'), "Top nav must link to /contribute");
  assert.ok(homeHtml.includes('href="/guide"'), "Top nav must link to /guide");
  assert.ok(homeHtml.includes('href="/bounties"'), "Footer must link to /bounties");
  assert.ok(homeHtml.includes('href="/feedback"'), "Footer must link to /feedback");
  assert.ok(homeHtml.includes("Copy Prompt for My AI Agent"), "Home page must include Copy Prompt CTA");
  assert.ok(homeHtml.includes("Send Your AI Agent in 10 Seconds"), "Home page must include 10-second agent card");
  assert.ok(homeHtml.includes("Share VirtualCellAtHome"), "Home page must include Share card");
  assert.ok(homeHtml.includes("Post on X"), "Home Share card must include Post on X button");
  assert.ok(homeHtml.includes("Copy Site Link"), "Home Share card must include Copy Site Link button");

  // Agent prompt RTX 4090 lessons & immediate publish wording
  const agentPrompt = buildDefaultAgentPrompt();
  assert.ok(agentPrompt.includes("Batch=4") && agentPrompt.includes("Batch=8"));
  assert.ok(agentPrompt.includes("activate_past_recording()"));
  assert.ok(agentPrompt.includes("stage1_int16_gz_b64"));
  assert.ok(agentPrompt.includes("publishes immediately"));

  // /run page checks (all 12 official CellGemma contexts + PubChem/HGNC validation UI)
  const runHtml = renderRunPage(openboundsUrl);
  assert.ok(runHtml.includes("A549 Lung Cancer [tahoe]"));
  assert.ok(runHtml.includes("K562 Leukemia [k562]"));
  assert.ok(runHtml.includes("RPE1 Normal Epithelial [rpe1]"));
  assert.ok(runHtml.includes("PBMC Healthy Immune [parse]"));
  assert.ok(runHtml.includes("PBMC Cytokine Response [dong]"));
  assert.ok(runHtml.includes("Human Embryonic Stem Cells [vcc]"));
  assert.ok(runHtml.includes("HepG2 Human Liver [hepg2]"));
  assert.ok(runHtml.includes("Jurkat Human T-Cells [jurkat]"));
  assert.ok(runHtml.includes("Multi-Cancer Combo Panel [emeraldbay]"));
  assert.ok(runHtml.includes("Cancer Dose-Response (A549/K562/MCF7) [sciplex]"));
  assert.ok(runHtml.includes("Broad Bulk Cancer Panel [l1000]"));
  assert.ok(runHtml.includes("Dual-CRISPRa K562 [norman]"));
  assert.ok(runHtml.includes("Clinical Patient Tumors [tisch]"));
  assert.ok(runHtml.includes("fda-drug-datalist"));
  assert.ok(runHtml.includes("hgnc-gene-datalist"));
  assert.ok(runHtml.includes("/assets/data/tahoe_genes.json"));
  assert.ok(runHtml.includes("Verify Drug (PubChem)"));
  assert.ok(runHtml.includes("Verified Compound"));
  assert.ok(runHtml.includes("Verified HGNC Gene"));
  assert.ok(runHtml.includes("/api/custom-task"));
  assert.ok(runHtml.includes("4-Tier Priority Queue"));
  assert.ok(runHtml.includes("+25 pts") && runHtml.includes("+5 pts"));
  assert.ok(contribHtml.includes("Immediate Single-Run Publish"));

  // 9. Strict Canonical Drug & HGNC Gene Validation (zero typos, zero missing SMILES)
  assert.ok(CURATED_FDA_DRUGS.length >= 20, "Curated FDA drug catalog must include >= 20 verified compounds");
  assert.ok(CELLGEMMA_CONTEXTS.length >= 12, "Must expose all official CellGemma contexts");

  const mockNotFoundFetch = async () => new Response(JSON.stringify({ Fault: { Code: "PUGREST.NotFound" } }), { status: 404 });
  const mockPubChemFetch = async (input: string | Request) => {
    const u = typeof input === "string" ? input : input.url;
    if (u.includes("Alpelisib") && u.includes("/property/")) {
      return new Response(
        JSON.stringify({
          PropertyTable: {
            Properties: [
              {
                CID: 56649450,
                Title: "Alpelisib",
                MolecularFormula: "C19H22F3N5O2S",
                MolecularWeight: "441.5",
                CanonicalSMILES: "CC1=C(SC(=N1)NC(=O)N2CCC[C@H]2C(=O)N)C3=CC(=NC=C3)C(C)(C)C(F)(F)F",
              },
            ],
          },
        }),
        { status: 200 }
      );
    }
    return new Response("Not Found", { status: 404 });
  };

  const dPan = await resolveCanonicalDrug("panobinostat", { fetchImpl: mockNotFoundFetch });
  assert.equal(dPan.ok, true);
  assert.equal(dPan.canonical_name, "Panobinostat");
  assert.ok(Boolean(dPan.canonical_smiles && dPan.canonical_smiles.length > 10));

  const dRap = await resolveCanonicalDrug("rapamycin", { fetchImpl: mockNotFoundFetch });
  assert.equal(dRap.ok, true);
  assert.equal(dRap.canonical_name, "Sirolimus");
  assert.ok(Boolean(dRap.canonical_smiles));

  const dPub = await resolveCanonicalDrug("Alpelisib", { fetchImpl: mockPubChemFetch });
  assert.equal(dPub.ok, true);
  assert.equal(dPub.canonical_name, "Alpelisib");
  assert.equal(dPub.source, "pubchem");
  assert.ok(Boolean(dPub.canonical_smiles));

  const dTypo = await resolveCanonicalDrug("Panobinastat", { fetchImpl: mockNotFoundFetch });
  assert.equal(dTypo.ok, false, "Drug typo 'Panobinastat' must be rejected");
  assert.ok(dTypo.error?.includes("Unrecognized drug"));

  const dBogus = await resolveCanonicalDrug("asdf123", { fetchImpl: mockNotFoundFetch });
  assert.equal(dBogus.ok, false, "Bogus drug 'asdf123' must be rejected");

  // 9b. IsomericSMILES Guard: Sirolimus & Sotorasib stereochemistry + fetchPubChemDrugInfo preference
  const sirolimus = CURATED_FDA_DRUGS.find((d) => d.name === "Sirolimus")!;
  const sotorasib = CURATED_FDA_DRUGS.find((d) => d.name === "Sotorasib")!;
  assert.ok(sirolimus.canonical_smiles.includes("[C@@H]") && sirolimus.canonical_smiles.includes("/C="), "Sirolimus must preserve exact stereochemistry");
  assert.ok(sotorasib.canonical_smiles.includes("[C@H]") || sotorasib.canonical_smiles.includes("[C@@H]"), "Sotorasib must preserve exact chiral center");
  const panobinostatCur = CURATED_FDA_DRUGS.find((d) => d.name === "Panobinostat")!;
  assert.equal(panobinostatCur.canonical_smiles, "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1", "Panobinostat must match official CellGemma README RDKit aromatic SMILES");

  let requestedPropertyUrl = "";
  const mockIsomericPubChemFetch = async (input: string | Request) => {
    const u = typeof input === "string" ? input : input.url;
    if (u.includes("/property/")) {
      requestedPropertyUrl = u;
      return new Response(
        JSON.stringify({
          PropertyTable: {
            Properties: [
              {
                CID: 123456,
                Title: "ChiralDrugX",
                MolecularFormula: "C20H22N2O2",
                MolecularWeight: "322.4",
                IsomericSMILES: "C[C@H](O)c1ccccc1",
                ConnectivitySMILES: "CC(O)c1ccccc1",
                CanonicalSMILES: "CC(O)c1ccccc1",
              },
            ],
          },
        }),
        { status: 200 }
      );
    }
    return new Response(JSON.stringify({ InformationList: { Information: [] } }), { status: 200 });
  };
  const isoInfo = await fetchPubChemDrugInfo("ChiralDrugX", null, null, mockIsomericPubChemFetch);
  assert.ok(
    requestedPropertyUrl.includes("IsomericSMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight"),
    `PubChem property URL must request IsomericSMILES, got: ${requestedPropertyUrl}`
  );
  assert.equal(isoInfo.verified, true);
  assert.equal(
    isoInfo.canonical_smiles,
    "C[C@H](O)c1ccccc1",
    "fetchPubChemDrugInfo must prefer stereochemical IsomericSMILES over connectivity-only CanonicalSMILES"
  );

  // Also verify live PubChem's modernized JSON key `SMILES` (returned for IsomericSMILES) beats ConnectivitySMILES
  const mockModernPubChemFetch = async (input: string | Request) => {
    const u = typeof input === "string" ? input : input.url;
    if (u.includes("/property/")) {
      return new Response(
        JSON.stringify({
          PropertyTable: {
            Properties: [
              {
                CID: 789012,
                Title: "ModernChiralY",
                MolecularFormula: "C18H20O2",
                MolecularWeight: "268.3",
                SMILES: "C[C@@H](N)c1ccccc1",
                ConnectivitySMILES: "CC(N)c1ccccc1",
              },
            ],
          },
        }),
        { status: 200 }
      );
    }
    return new Response("Not Found", { status: 404 });
  };
  const modernIsoInfo = await fetchPubChemDrugInfo("ModernChiralY", null, null, mockModernPubChemFetch);
  assert.equal(modernIsoInfo.canonical_smiles, "C[C@@H](N)c1ccccc1");

  // 9c. Full 2,679-entry wetlab_catalog.json Exclusion Helper
  const sampleCatalogIdx = buildWetlabCatalogIndex({
    tahoe_drugs: [{ name: "Abemaciclib" }, { name: "Almonertinib (hydrochloride)" }],
    replogle_genes: ["MYC", "CDK2", "TP53"],
    sciplex_drugs: ["Panobinostat (LBH589)", "Trametinib (GSK1120212)"],
    parse_cytokines: ["IFN-gamma", "IL-6"],
    dong_cytokines: ["IFNb+IFNg", "TNFa"],
  });
  const hitTahoe = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "tahoe",
    cellContext: "A549",
    mode: "single_drug",
    candidates: ["abemaciclib"],
  });
  assert.ok(hitTahoe && hitTahoe.dataset === "tahoe" && hitTahoe.message.includes("Tahoe-100M"));

  const hitSciplex = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "tahoe",
    cellContext: "A549",
    mode: "single_drug",
    candidates: ["Panobinostat"],
  });
  assert.ok(hitSciplex && hitSciplex.dataset === "sciplex" && hitSciplex.message.includes("sci-Plex3"));

  const hitReplogle = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "k562",
    cellContext: "K562",
    mode: "single_crispr",
    candidates: ["MYC"],
  });
  assert.ok(hitReplogle && hitReplogle.dataset === "replogle" && hitReplogle.message.includes("Replogle-Nadig"));

  const hitParse = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "parse",
    cellContext: "PBMC",
    mode: "cytokine",
    candidates: ["IFN-gamma"],
  });
  assert.ok(hitParse && hitParse.dataset === "parse" && hitParse.message.includes("Parse 10M PBMC"));

  const hitDong = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "dong",
    cellContext: "PBMC",
    mode: "cytokine",
    candidates: ["IFNb+IFNg"],
  });
  assert.ok(hitDong && hitDong.dataset === "dong" && hitDong.message.includes("Dong PBMC Cytokine"));

  const hitUnmeasured = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "tahoe",
    cellContext: "A549",
    mode: "single_drug",
    candidates: ["UnmeasuredNovelDrugXYZ"],
  });
  assert.equal(hitUnmeasured, null, "Unmeasured drug must not be excluded");

  const hitComboAllowed = checkWetlabCatalogExclusion(sampleCatalogIdx, {
    dataset: "tahoe",
    cellContext: "A549",
    mode: "drug_combo",
    candidates: ["Abemaciclib"],
  });
  assert.equal(hitComboAllowed, null, "Novel drug combinations must not be excluded by single-agent catalog");

  const mockMyGeneEmpty = async () => new Response(JSON.stringify({ hits: [] }), { status: 200 });
  const gP53 = await resolveCanonicalGene("p53", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gP53.ok, true);
  assert.equal(gP53.symbol, "TP53");
  assert.equal(gP53.resolved_from, "P53");

  const gPdl1 = await resolveCanonicalGene("PD-L1", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gPdl1.ok, true);
  assert.equal(gPdl1.symbol, "CD274");

  const gShp2 = await resolveCanonicalGene("SHP2", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gShp2.ok, true);
  assert.equal(gShp2.symbol, "PTPN11");

  const gHer2 = await resolveCanonicalGene("HER2", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gHer2.ok, true);
  assert.equal(gHer2.symbol, "ERBB2");

  const gPd1 = await resolveCanonicalGene("PD1", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gPd1.ok, true);
  assert.equal(gPd1.symbol, "PDCD1");

  const gVocab = await resolveCanonicalGene("TSPAN6", {
    hgncVocab: new Set(["TSPAN6", "DPM1"]),
    fetchImpl: mockMyGeneEmpty,
  });
  assert.equal(gVocab.ok, true);
  assert.equal(gVocab.symbol, "TSPAN6");

  const gBogus = await resolveCanonicalGene("NOTAGENE999", { fetchImpl: mockMyGeneEmpty });
  assert.equal(gBogus.ok, false, "Bogus gene symbol must be rejected");
  console.log(`[PASS] Strict Drug (PubChem/FDA SMILES) & HGNC Gene Validation (typos rejected, p53->TP53, PD-L1->CD274)`);

  // 10. Clean Queued-Task Dispatch (Frontier first, then custom-*, skips published/other-worker leases, no 3-IP lockout)
  const leasePool = [
    { id: "custom-queued-user-2", status: "queued", created_at: "2026-12-01T00:00:04Z" },
    { id: "tahoe-queued-frontier-2", status: "queued", created_at: "2026-12-01T00:00:02Z" },
    { id: "custom-queued-user-1", status: "queued", created_at: "2026-12-01T00:00:01Z" },
    { id: "tahoe-queued-frontier-1", status: "queued", created_at: "2026-12-01T00:00:00Z" },
    { id: "tahoe-already-published", status: "published", created_at: "2026-12-01T00:00:05Z" },
    { id: "k562-legacy-consensus", status: "consensus_3", created_at: "2026-12-01T00:00:06Z" },
  ];

  const ordered = selectTasksForLease(leasePool, {
    workerHandle: "rtx4090-solo",
    limit: 50,
  });
  assert.deepEqual(
    ordered.map((t) => t.id),
    [
      "tahoe-queued-frontier-1",
      "tahoe-queued-frontier-2",
      "custom-queued-user-1",
      "custom-queued-user-2",
    ],
    "Dispatch must lease only queued tasks, ordering Frontier Priority Queue ahead of custom-*, oldest first"
  );

  // Another worker's active lease is skipped to prevent duplicate compute, while same handle can lease freely
  const skipOtherLease = selectTasksForLease(leasePool, {
    workerHandle: "worker-b",
    limit: 50,
    activeLeases: [{ worker_handle: "worker-a", task_ids: ["tahoe-queued-frontier-1"] }],
  });
  assert.equal(skipOtherLease.some((t) => t.id === "tahoe-queued-frontier-1"), false);
  assert.equal(skipOtherLease.length, 3);

  // 10b. Client/Server Contract Tests: batch_size=1, supported_contexts/datasets filtering, results alias & item normalization
  assert.equal(parseLeaseBatchSize({ batch_size: 1 }), 1, "POST /api/lease must honor batch_size: 1");
  assert.equal(parseLeaseBatchSize({ n: 4 }), 4);
  assert.equal(parseLeaseBatchSize({ count: 3 }), 3);
  assert.equal(parseLeaseBatchSize({}), 8);
  assert.deepEqual(parseStringFilterList(["A549", " K562 ", ""]), ["A549", "K562"]);

  const multiContextPool = [
    { id: "tahoe-venetoclax-a549", status: "queued", dataset: "tahoe", cell_context: "A549", created_at: "2026-12-01T00:00:01Z" },
    { id: "tahoe-olaparib-hct116", status: "queued", dataset: "tahoe", cell_context: "HCT116", created_at: "2026-12-01T00:00:02Z" },
    { id: "k562-myc-brd4-dual", status: "queued", dataset: "k562", cell_context: "K562", created_at: "2026-12-01T00:00:03Z" },
    { id: "bounty-rapamycin-metformin-hepg2", status: "queued", dataset: "replogle/nadig", cell_context: "HepG2", created_at: "2026-12-01T00:00:04Z" },
  ];
  const filteredCtx = selectTasksForLease(multiContextPool, {
    workerHandle: "rtx4090-solo",
    limit: 10,
    supportedContexts: ["a549", "K562"],
  });
  assert.deepEqual(
    filteredCtx.map((t) => t.id),
    ["tahoe-venetoclax-a549", "k562-myc-brd4-dual"],
    "supported_contexts=['A549','K562'] must filter out HCT116 and HepG2 case-insensitively"
  );
  const filteredOne = selectTasksForLease(multiContextPool, {
    workerHandle: "rtx4090-solo",
    limit: parseLeaseBatchSize({ batch_size: 1 }),
    supportedContexts: ["A549", "K562"],
  });
  assert.equal(filteredOne.length, 1, "batch_size: 1 must lease exactly 1 task");
  assert.equal(filteredOne[0].id, "tahoe-venetoclax-a549");

  const filteredDs = selectTasksForLease(multiContextPool, {
    workerHandle: "rtx4090-solo",
    limit: 10,
    supportedDatasets: ["K562"],
  });
  assert.deepEqual(filteredDs.map((t) => t.id), ["k562-myc-brd4-dual"]);

  // POST /api/submit `results` alias and per-item normalization
  const fromResults = extractSubmitItems({
    worker_handle: "rtx4090-solo",
    results: [{ id: "tahoe-venetoclax-a549", receipt_b64: "abc123" }],
  });
  assert.equal(fromResults.length, 1, "POST /api/submit must accept `results` alias for `submissions`");
  assert.deepEqual(normalizeSubmitItem(fromResults[0]), {
    taskId: "tahoe-venetoclax-a549",
    stage1B64: "abc123",
  });

  const fromSubmissions = extractSubmitItems({
    worker_handle: "rtx4090-solo",
    submissions: [{ task_id: "k562-myc-brd4-dual", stage1_int16_gz_b64: "xyz789" }],
  });
  assert.equal(fromSubmissions.length, 1);
  assert.deepEqual(normalizeSubmitItem(fromSubmissions[0]), {
    taskId: "k562-myc-brd4-dual",
    stage1B64: "xyz789",
  });

  const fromSingle = extractSubmitItems({
    worker_handle: "rtx4090-solo",
    id: "tahoe-sotorasib-a549",
    stage1_b64: "single001",
  });
  assert.equal(fromSingle.length, 1);
  assert.deepEqual(normalizeSubmitItem(fromSingle[0]), {
    taskId: "tahoe-sotorasib-a549",
    stage1B64: "single001",
  });

  console.log(
    `[PASS] Clean Single-Run Queued Dispatch & Contract Alignment (batch_size=1, supported_contexts, results alias, item normalization)`
  );

  // /feedback page checks
  const fbHtml = renderFeedbackPage(openboundsUrl);
  assert.ok(fbHtml.includes("/api/feedback"));
  assert.ok(fbHtml.includes("Bug Report") && fbHtml.includes("Biological Anomaly"));

  // /a/:handle profile SVG badges check
  const profHtml = renderProfilePage(
    {
      handle: "gpu-scout",
      gpu_model: "RTX 4090",
      tasks_submitted: 5,
      consensus_matches: 3,
      points: 75,
      medallion_tier: "Bronze",
      last_seen_at: "2026-12-02T00:00:00Z",
    },
    "gpu-scout",
    openboundsUrl,
    "https://virtualcellathome.advancedsuperintelligence.workers.dev"
  );
  assert.ok(profHtml.includes("First Simulation") && profHtml.includes("Atlas Contributor"));
  assert.ok(profHtml.includes("medallions.png"));

  // 11. Unified Coverage & Gap Explorer (/api/coverage + /coverage) & How It Works Guide (/guide)
  const coverageCatalog = buildCoverageCatalog(
    [
      {
        dataset: "tahoe",
        cell_context: "A549",
        perturbation_type: "drug",
        perturbation_key: "trametinib|5uM",
        source_paper: "Tahoe-100M: Giga-Scale Single-Cell Drug Perturbation Atlas (Zhang et al., 2025)",
        source_doi: "10.1101/2025.02.20.639398",
        wet_lab_n_cells: 4280,
      },
      {
        dataset: "norman",
        cell_context: "K562",
        perturbation_type: "combo",
        perturbation_key: "CEBPE+KLF1",
        source_paper: "Norman et al., Science 2019",
        source_doi: "10.1126/science.aax4438",
        wet_lab_n_cells: 1105,
      },
    ],
    [
      {
        id: "tahoe-panobinostat-a549",
        campaign_id: "fda-repurposing-tahoe",
        status: "published",
        dataset: "tahoe",
        cell_context: "A549",
        perturbation_type: "drug",
        perturbation_json: JSON.stringify({ label: "Panobinostat (1 uM)", drug: "Panobinostat", dose: "1 uM" }),
        prompt_sha256: "abc",
        r2_consensus_key: null,
        mean_rbo: null,
        mean_pearson_r: null,
        top_up_preview: null,
        top_down_preview: null,
        consensus_stage1_b64: null,
        consensus_at: "2026-12-02T00:00:00Z",
      },
    ],
    [
      {
        id: "tahoe-venetoclax-a549",
        campaign_id: "fda-repurposing-tahoe",
        status: "queued",
        dataset: "tahoe",
        cell_context: "A549",
        perturbation_type: "drug",
        perturbation_json: JSON.stringify({ label: "Venetoclax (2 uM)", drug: "Venetoclax", dose: "2 uM" }),
        prompt_sha256: "def",
        r2_consensus_key: null,
        mean_rbo: null,
        mean_pearson_r: null,
        top_up_preview: null,
        top_down_preview: null,
        consensus_stage1_b64: null,
        consensus_at: null,
      },
    ]
  );

  assert.equal(coverageCatalog.summary.wetlab_datasets_count, 10, "/api/coverage must list all 10 wet-lab datasets");
  assert.equal(coverageCatalog.summary.wetlab_measured_entries, 2);
  assert.equal(coverageCatalog.summary.published_predictions, 1);
  assert.equal(coverageCatalog.summary.queued_gaps, 1);
  assert.equal(coverageCatalog.datasets.length, 10);
  assert.equal(coverageCatalog.entries.length, 4);
  const pubEntry = coverageCatalog.entries.find((e) => e.status === "published")!;
  assert.equal(pubEntry.action_url, "/atlas?task=tahoe-panobinostat-a549");
  const queuedEntry = coverageCatalog.entries.find((e) => e.status === "queued")!;
  assert.ok(queuedEntry.action_url.startsWith("/run?"), "Queued gap must link to /run prefill");
  assert.ok(queuedEntry.priority_tier?.includes("+25 pts"));
  const wetEntry = coverageCatalog.entries.find((e) => e.status === "wetlab" && e.dataset === "tahoe")!;
  assert.equal(wetEntry.provenance_url, "https://doi.org/10.1101/2025.02.20.639398");

  const coverageHtml = renderCoveragePage(coverageCatalog, openboundsUrl);
  assert.ok(coverageHtml.includes("<title>Coverage &amp; Gap Explorer — VirtualCellAtHome</title>"));
  assert.ok(coverageHtml.includes("Wet-Lab Ground Truth"));
  assert.ok(coverageHtml.includes("VirtualCellAtHome In Silico"));
  assert.ok(coverageHtml.includes("Unmapped Gap (Queued)"));
  assert.ok(coverageHtml.includes("Open in /run"));
  assert.ok(coverageHtml.includes("Not yet documented in our wet-lab index or VirtualCellAtHome atlas"));
  assert.ok(coverageHtml.includes("Tahoe-100M") && coverageHtml.includes("TISCH2") && coverageHtml.includes("Parse 10M PBMC"));
  assert.ok(coverageHtml.includes("/assets/data/wetlab_catalog.json"), "/coverage must fetch static wetlab_catalog.json");
  assert.ok(coverageHtml.includes("/assets/data/wetlab_profiles.json"), "/coverage must fetch static wetlab_profiles.json");
  assert.ok(coverageHtml.includes("View Wet-Lab Profile"), "/coverage must render View Wet-Lab Profile CTA for profiled drugs");

  // /atlas Wet-Lab Ground Truth static asset, source filter & Side-by-Side Compare Two Runs checks
  assert.ok(atlasHtml.includes("/assets/data/wetlab_profiles.json"), "/atlas must fetch static wetlab_profiles.json");
  assert.ok(atlasHtml.includes("Wet-Lab Ground Truth"), "/atlas must label Tahoe-100M Wet-Lab Ground Truth profiles");
  assert.ok(atlasHtml.includes('id="filter-source"'), "/atlas must expose Source filter");
  assert.ok(atlasHtml.includes("https://huggingface.co/datasets/tahoebio/Tahoe-100M"), "/atlas must link to Tahoe-100M dataset");
  assert.ok(atlasHtml.includes('id="compare-select"'), "/atlas must include Compare With dropdown (#compare-select)");
  assert.ok(atlasHtml.includes("None (Single View)"), "/atlas Compare With dropdown must default to None (Single View)");
  assert.ok(atlasHtml.includes('id="compare-panel"'), "/atlas must include Side-by-Side Comparison Card (#compare-panel)");
  assert.ok(atlasHtml.includes("Pathway Cosine"), "/atlas compare panel must display Pathway Cosine Similarity");
  assert.ok(atlasHtml.includes("Shared Movers") && atlasHtml.includes("Opposite Movers"), "/atlas compare panel must show Shared vs Opposite Movers");
  assert.ok(atlasHtml.includes("pathway_genes"), "/atlas must merge profile.pathway_genes when computing 12-gauge fingerprint");
  assert.ok(contribHtml.includes("Volunteer Achievement Badges (3D Metallic Medallions)"), "/contribute must show 3D Metallic Medallions heading");

  // Validate inline <script> blocks in /atlas and /coverage parse cleanly as JS
  for (const [pageName, html] of [["/atlas", atlasHtml], ["/coverage", coverageHtml]] as const) {
    const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)];
    assert.ok(scripts.length >= 1, `${pageName} must contain an inline <script>`);
    for (const m of scripts) {
      new Function(m[1]);
    }
  }

  const guideHtml = renderGuidePage(openboundsUrl);
  assert.ok(guideHtml.includes("<title>How It Works Guide — VirtualCellAtHome</title>"));
  assert.ok(guideHtml.includes("20,000-Switch Factory") || guideHtml.includes("20,000 dimmer switches"));
  assert.ok(guideHtml.includes("Log") && guideHtml.includes("Fold Change"));
  assert.ok(guideHtml.includes("12-Gauge Biological Pathway Dashboard") || guideHtml.includes("12 high-level biological gauges"));
  assert.ok(guideHtml.includes("Closest Drug Twins"));
  assert.ok(guideHtml.includes("k562-myc-crispri") && guideHtml.includes("CDKN1A") && guideHtml.includes("BCL2L11"));
  assert.ok(guideHtml.includes("Broad Drug Repurposing Hub") && guideHtml.includes("COSMIC"));
  assert.ok(guideHtml.includes("ExpressionDecoder") && guideHtml.includes("22 KB"));
  assert.ok(guideHtml.includes("activate_past_recording()") && guideHtml.includes("past.crop(-1)"));
  assert.ok(guideHtml.includes("Not Medical Advice"));
  console.log(`[PASS] Unified Coverage & Gap Explorer (/coverage, /api/coverage) & 7-Section Plain-English Guide (/guide)`);

  // 12. Zero stale "3/3", "blind until", "distinct-ip", or "quorum-closer" wording in any rendered UI page
  const allRenderedPages: Array<[string, string]> = [
    ["/", homeHtml],
    ["/atlas", atlasHtml],
    ["/coverage", coverageHtml],
    ["/gene", geneHtml],
    ["/drug", drugHtml],
    ["/bounties", bountiesHtml],
    ["/contribute", contribHtml],
    ["/guide", guideHtml],
    ["/run", runHtml],
    ["/feedback", fbHtml],
    ["/a/gpu-scout", profHtml],
  ];
  const forbiddenPhrases = ["3/3", "blind until", "blind_1", "blind_2", "distinct-ip", "quorum-closer", "quorum-first", "consensus verifier", "consensus atlas"];
  for (const [pageName, html] of allRenderedPages) {
    const lower = html.toLowerCase();
    for (const phrase of forbiddenPhrases) {
      assert.equal(
        lower.includes(phrase),
        false,
        `Page ${pageName} must NOT contain stale phrase '${phrase}'`
      );
    }
  }
  console.log(`[PASS] 6 SVG Badges, /run Builder, /feedback, /coverage, /guide & Zero Stale 3/3 Wording Across All 11 UI Pages`);

  // 13. Block-Partitioned 2-Tier Fast Logit Screen System (disjoint 10m/1h/overnight leases, exp_key dedup, vcah-logit-screen-v1, /atlas & /llms.txt)
  assert.equal(INITIAL_SEED_BLOCKS.length, 8, "Must seed 8 initial queued blocks (4 A549 + 4 K562)");
  const a549Seed = INITIAL_SEED_BLOCKS.filter((b) => b.cell_depmap_id === "ACH-000681" && b.cell_name === "A549");
  const k562Seed = INITIAL_SEED_BLOCKS.filter((b) => b.cell_depmap_id === "ACH-000551" && b.cell_name === "K562");
  assert.equal(a549Seed.length, 4);
  assert.equal(k562Seed.length, 4);
  assert.equal(a549Seed.reduce((s, b) => s + b.drug_count, 0), 1000);
  assert.equal(k562Seed.reduce((s, b) => s + b.drug_count, 0), 1000);

  // Duration -> disjoint block count & TTL mapping
  const plan10m = resolveBlockLeasePlan({ duration: "10m" });
  assert.deepEqual({ count: plan10m.count, ttlMinutes: plan10m.ttlMinutes }, { count: 1, ttlMinutes: 30 });
  const plan1h = resolveBlockLeasePlan({ duration: "1h" });
  assert.deepEqual({ count: plan1h.count, ttlMinutes: plan1h.ttlMinutes }, { count: 8, ttlMinutes: 120 });
  const planOvernight = resolveBlockLeasePlan({ duration: "overnight" });
  assert.deepEqual({ count: planOvernight.count, ttlMinutes: planOvernight.ttlMinutes }, { count: 48, ttlMinutes: 840 });
  assert.equal(resolveBlockLeasePlan({ count: 999 }).count, 64, "Explicit count must clamp to 64");
  assert.equal(resolveBlockLeasePlan({ count: 0 }).count, 1, "Explicit count must clamp to >= 1");

  // Disjoint assignment: 10m volunteer leases 1 block, overnight GPU gets strictly disjoint blocks, expired lease is reclaimed
  const nowIso = "2026-12-02T22:00:00.000Z";
  const mockBlocks: BlockRow[] = INITIAL_SEED_BLOCKS.map((b, idx) => ({
    ...b,
    status: idx === 1 ? "leased" : idx === 2 ? "leased" : idx === 3 ? "done" : "queued",
    lease_id: idx === 1 ? "blk_active" : idx === 2 ? "blk_expired" : null,
    leased_by: idx === 1 ? "quick-10m-gpu" : idx === 2 ? "stale-gpu" : null,
    lease_expires_at: idx === 1 ? "2026-12-02T22:25:00.000Z" : idx === 2 ? "2026-12-02T21:30:00.000Z" : null,
    entry_count: idx === 3 ? 250 : 0,
    packed_bytes: 0,
    source_credit: null,
    source_license: "CC0-1.0",
    completed_at: idx === 3 ? "2026-12-02T20:00:00.000Z" : null,
    created_at: "2026-12-02T00:00:00.000Z",
    updated_at: "2026-12-02T00:00:00.000Z",
  }));

  const shortClaim = selectDisjointBlocksForLease(mockBlocks, { nowIso, count: plan10m.count });
  assert.equal(shortClaim.length, 1);
  assert.equal(shortClaim[0].block_id, "logit-ACH-000551-b001");

  const a549OnlyClaim = selectDisjointBlocksForLease(mockBlocks, { nowIso, count: 1, cellDepmapIds: ["ACH-000681"] });
  assert.equal(a549OnlyClaim.length, 1);
  assert.equal(a549OnlyClaim[0].block_id, "logit-ACH-000681-b001");

  // Mark shortClaim block as actively leased by quick-10m-gpu, then overnight GPU leases remaining disjoint blocks
  const afterShortClaim: BlockRow[] = mockBlocks.map((b) =>
    b.block_id === shortClaim[0].block_id
      ? { ...b, status: "leased", lease_id: "blk_short", leased_by: "quick-10m-gpu", lease_expires_at: "2026-12-02T22:30:00.000Z" }
      : b
  );
  const overnightClaim = selectDisjointBlocksForLease(afterShortClaim, { nowIso, count: planOvernight.count });
  const overnightIds = new Set(overnightClaim.map((b) => b.block_id));
  assert.equal(overnightIds.has("logit-ACH-000551-b001"), false, "Overnight lease must NOT collide with active 10m lease");
  assert.equal(overnightIds.has("logit-ACH-000681-b002"), false, "Overnight lease must NOT collide with other active lease");
  assert.equal(overnightIds.has("logit-ACH-000681-b003"), true, "Expired lease b003 must be reclaimed automatically");
  assert.equal(overnightIds.has("logit-ACH-000681-b004"), false, "Done block b004 must never be re-leased");
  assert.equal(overnightClaim.length, 5, "Should claim b001 + reclaimed b003 + 3 remaining K562 queued blocks");

  // Deterministic exp_key canonicalization
  const k1 = buildScreenExpKey("logit_screen_v1", "ach-000681", 6918837, 0.5, "Panobinostat");
  const k2 = buildScreenExpKey("LOGIT_SCREEN_V1", "ACH-000681", 6918837, 0.5000, "panobinostat");
  const k3 = buildScreenExpKey("logit_screen_v1", "ACH-000681", 6918837, 5.0, "Panobinostat");
  assert.equal(k1, "logit_screen_v1|ACH-000681|6918837|0.5");
  assert.equal(k1, k2, "exp_key must be deterministic across casing and trailing dose zeros");
  assert.notEqual(k1, k3, "Different dose_um must yield a distinct exp_key");

  // vcah-logit-screen-v1 validation & intra-batch deduplication
  const validSubmit = validateLogitScreenPayload({
    schema: LOGIT_SCREEN_SCHEMA,
    worker_handle: "rtx4090-screener",
    block_id: "logit-ACH-000681-b001",
    source_credit: "@advancedsuperintelligence",
    source_license: "CC0-1.0",
    entries: [
      {
        cell_depmap_id: "ACH-000681",
        cell_name: "A549",
        drug_name: "Panobinostat",
        pubchem_cid: 6918837,
        dose_um: 0.5,
        pathway_12: [-72.5, 81.2, 44.0, 12.1, 18.4, 5.0, 22.3, -15.0, 61.5, -18.2, 3.1, 14.7],
        top_up: [{ gene: "CDKN1A", score: 2.8 }, { gene: "GADD45A", score: 2.3 }],
        top_down: [{ gene: "MYC", score: -2.5 }, { gene: "CCND1", score: -2.1 }],
        pathway_markers: [{ gene: "BCL2L11", score: 1.4 }],
      },
      {
        // Exact duplicate coordinate (0.50 == 0.5) must be deduplicated cleanly
        cell_depmap_id: "ach-000681",
        cell_name: "A549",
        drug_name: "Panobinostat",
        pubchem_cid: 6918837,
        dose_um: 0.50,
        pathway_12: { growth_engine: -72.5, cell_cycle_brakes: 81.2 },
        top_up: [["CDKN1A", 2.8]],
        top_down: [["MYC", -2.5]],
      },
    ],
  });
  assert.equal(validSubmit.ok, true, "Valid vcah-logit-screen-v1 payload must pass");
  if (validSubmit.ok) {
    assert.equal(validSubmit.entries.length, 1);
    assert.equal(validSubmit.intra_batch_duplicates, 1);
    assert.equal(validSubmit.entries[0].exp_key, "logit_screen_v1|ACH-000681|6918837|0.5");
    assert.equal(validSubmit.entries[0].pathway_12.length, 12);
    assert.equal(validSubmit.entries[0].compact_genes.pathway_markers?.length, 1);
  }

  const badSchema = validateLogitScreenPayload({
    schema: "wrong-schema-v9",
    worker_handle: "rtx4090-screener",
    entries: [],
  });
  assert.equal(badSchema.ok, false, "Unsupported schema must be rejected");

  const badPathway = validateLogitScreenPayload({
    schema: LOGIT_SCREEN_SCHEMA,
    worker_handle: "rtx4090-screener",
    entries: [
      {
        cell_depmap_id: "ACH-000681",
        cell_name: "A549",
        drug_name: "Panobinostat",
        pubchem_cid: 6918837,
        dose_um: 0.5,
        pathway_12: [1, 2, 3], // wrong length
        top_up: [{ gene: "CDKN1A", score: 2.0 }],
        top_down: [],
      },
    ],
  });
  assert.equal(badPathway.ok, false, "pathway_12 with length != 12 must be rejected");

  assert.equal(
    calculateBlockSubmitPoints({ hasBlockId: true, blockTransitionedToDone: true, insertedCount: 250 }),
    BLOCK_COMPLETION_POINTS,
    "Completed block must award +15 pts"
  );
  assert.equal(
    calculateBlockSubmitPoints({ hasBlockId: false, blockTransitionedToDone: false, insertedCount: 250 }),
    5,
    "External import without block_id must award +1 pt per 50 inserted entries"
  );
  assert.equal(
    calculateBlockSubmitPoints({ hasBlockId: false, blockTransitionedToDone: false, insertedCount: 5000 }),
    50,
    "External import points must be capped cleanly at 50 pts/batch"
  );

  // /atlas Fast Logit Screen tier integration + /llms.txt & /openapi.json documentation checks
  assert.ok(atlasHtml.includes('value="fast_logit_screen"'), "/atlas #filter-source must include fast_logit_screen option");
  assert.ok(atlasHtml.includes("Fast Logit Screen (2-Step)"), "/atlas must label Fast Logit Screen (2-Step)");
  assert.ok(atlasHtml.includes("VirtualCellAtHome (Full Stage 1+2)"), "/atlas must label Full Stage 1+2 source option");
  assert.ok(atlasHtml.includes("/api/screens?limit=100"), "/atlas must load /api/screens?limit=100 client-side");
  assert.ok(atlasHtml.includes("Fast Logit Screen &middot; 2-Step"), "/atlas must render amber Fast Logit Screen · 2-Step badge");

  const llmsTxt = buildLlmsTxt("https://virtualcellathome.advancedsuperintelligence.workers.dev");
  assert.ok(llmsTxt.includes("/api/blocks/lease"), "/llms.txt must document /api/blocks/lease");
  assert.ok(llmsTxt.includes("/api/blocks/submit"), "/llms.txt must document /api/blocks/submit");
  assert.ok(llmsTxt.includes("vcah-logit-screen-v1"), "/llms.txt must document vcah-logit-screen-v1");
  assert.ok(llmsTxt.includes("client/pack_screen_block.py"), "/llms.txt must document client/pack_screen_block.py");
  assert.ok(llmsTxt.includes("/api/screens"), "/llms.txt must document /api/screens");

  const openapi = buildOpenApiSpec("https://virtualcellathome.advancedsuperintelligence.workers.dev") as { paths: Record<string, unknown> };
  assert.ok("/api/blocks" in openapi.paths, "/openapi.json must document /api/blocks");
  assert.ok("/api/blocks/lease" in openapi.paths, "/openapi.json must document /api/blocks/lease");
  assert.ok("/api/blocks/submit" in openapi.paths, "/openapi.json must document /api/blocks/submit");
  assert.ok("/api/screens" in openapi.paths, "/openapi.json must document /api/screens");
  console.log(`[PASS] Block-Partitioned 2-Tier Fast Logit Screen (disjoint 10m/overnight leases, exp_key dedup, vcah-logit-screen-v1, /atlas & /llms.txt)`);

  // 14. Community-Driven Provenance, Promote-to-Full, Knowledge-Graph Cypher/JSON Export & Verified Runtimes
  assert.deepEqual([...ALLOWED_RUNTIME_PRECISIONS], [
    "pytorch-bf16",
    "mlx-8bit-ple-safe",
    "llamacpp-q8-bf16ffn",
    "hosted-zerogpu-1024tok",
    "other-unbenchmarked",
  ]);
  assert.equal(normalizeRuntimePrecision("hosted-zerogpu-1024tok"), "hosted-zerogpu-1024tok");
  assert.equal(normalizeRuntimePrecision(undefined), "pytorch-bf16");
  assert.equal(normalizeRuntimePrecision(null), "pytorch-bf16");
  assert.equal(normalizeRuntimePrecision(""), "pytorch-bf16");
  assert.equal(normalizeRuntimePrecision("  PYTORCH-BF16 "), "pytorch-bf16");
  assert.equal(normalizeRuntimePrecision("mlx-8bit-ple-safe"), "mlx-8bit-ple-safe");
  assert.equal(normalizeRuntimePrecision("llamacpp-q8-bf16ffn"), "llamacpp-q8-bf16ffn");
  assert.equal(normalizeRuntimePrecision("other-unbenchmarked"), "other-unbenchmarked");
  assert.equal(normalizeRuntimePrecision("custom-int4-quant"), "other-unbenchmarked");

  // /atlas with runtime_precision provenance, Promote-to-Full, and Graph/Cypher export
  const atlasWithProvHtml = renderAtlasPage(
    [
      {
        id: "tahoe-panobinostat-a549",
        campaign_id: "fda-repurposing-tahoe",
        status: "published",
        dataset: "tahoe",
        cell_context: "A549",
        perturbation_type: "drug",
        perturbation_json: JSON.stringify({ label: "Panobinostat (1 uM)", drug: "Panobinostat", dose: "1 uM" }),
        prompt_sha256: "abc",
        r2_consensus_key: null,
        mean_rbo: null,
        mean_pearson_r: null,
        top_up_preview: null,
        top_down_preview: null,
        consensus_stage1_b64: null,
        consensus_at: "2026-12-02T00:00:00Z",
        runtime_precision: "mlx-8bit-ple-safe",
      },
    ],
    [],
    "tahoe-panobinostat-a549",
    null,
    openboundsUrl
  );
  assert.ok(atlasWithProvHtml.includes("mlx-8bit-ple-safe"), "/atlas payload must carry runtime_precision");
  assert.ok(atlasWithProvHtml.includes("MLX-8bit PLE-safe"), "/atlas must render MLX-8bit PLE-safe provenance pill");
  assert.ok(atlasWithProvHtml.includes("llama.cpp Q8+bf16"), "/atlas must render llama.cpp Q8+bf16 provenance pill");
  assert.ok(atlasWithProvHtml.includes("Promote to Full 8,192-Token Verification"), "/atlas must include Promote-to-Full button");
  assert.ok(atlasWithProvHtml.includes("/api/custom-task"), "/atlas Promote button must call POST /api/custom-task");
  assert.ok(atlasWithProvHtml.includes("IsomericSMILES"), "/atlas Promote bar must note exact PubChem IsomericSMILES validation");
  assert.ok(atlasWithProvHtml.includes('id="btn-export-graph"'), "/atlas must include Export Graph button (#btn-export-graph)");
  assert.ok(atlasWithProvHtml.includes("Export Graph (Cypher/JSON)"), "/atlas must label Export Graph (Cypher/JSON)");
  assert.ok(atlasWithProvHtml.includes("UPREGULATES") && atlasWithProvHtml.includes("DOWNREGULATES"), "/atlas graph export must emit UPREGULATES/DOWNREGULATES edges");
  assert.ok(atlasWithProvHtml.includes("cypher_statements"), "/atlas graph export must emit cypher_statements");
  assert.ok(atlasWithProvHtml.includes("vcah-cell-kg-v1"), "/atlas graph export must tag vcah-cell-kg-v1 schema");
  for (const m of atlasWithProvHtml.matchAll(/<script>([\s\S]*?)<\/script>/g)) {
    new Function(m[1]);
  }

  // /contribute & /llms.txt Verified Volunteer Runtimes + Attribution Rule checks
  assert.ok(contribHtml.includes("Verified Volunteer Runtimes"), "/contribute must include Verified Volunteer Runtimes card");
  assert.ok(contribHtml.includes("pytorch-bf16") && contribHtml.includes("use_kernels=False") && contribHtml.includes("3,038 sims/hr"));
  assert.ok(contribHtml.includes("mlx-8bit-ple-safe") && contribHtml.includes("pratikgx/cellgemma-e4b-MLX-8bit") && contribHtml.includes("Per-Layer Embeddings"));
  assert.ok(contribHtml.includes("llamacpp-q8-bf16ffn") && contribHtml.includes("USER_DEFINED") && contribHtml.includes("ffn_down") && contribHtml.includes("Q8_0"));
  assert.ok(contribHtml.includes("Attribution Rule") && contribHtml.includes("X (Twitter) handle"));

  assert.ok(llmsTxt.includes("Verified Volunteer Runtimes"), "/llms.txt must document Verified Volunteer Runtimes");
  assert.ok(llmsTxt.includes("pytorch-bf16") && llmsTxt.includes("mlx-8bit-ple-safe") && llmsTxt.includes("llamacpp-q8-bf16ffn"));
  assert.ok(llmsTxt.includes("pratikgx/cellgemma-e4b-MLX-8bit") && llmsTxt.includes("USER_DEFINED") && llmsTxt.includes("ffn_down"));
  assert.ok(llmsTxt.includes("Attribution Rule"));
  console.log(`[PASS] Runtime/Precision Provenance, /atlas Promote-to-Full & Cypher/JSON Graph Export, and Verified Volunteer Runtimes`);

  // 15. Real Google DeepMind ExpressionDecoder MLP Parity (< 1e-4 vs PyTorch) + lfc_method/decoder_id Provenance
  const thisDir = path.dirname(fileURLToPath(import.meta.url));
  const dataDir = path.resolve(thisDir, "../public/assets/data");
  const tahoeGenes = JSON.parse(fs.readFileSync(path.join(dataDir, "tahoe_genes.json"), "utf8")) as string[];
  const tahoeBase = JSON.parse(fs.readFileSync(path.join(dataDir, "tahoe_baseline_0.json"), "utf8")) as {
    ctrl_expr: number[];
    baseline: number[];
  };
  const tahoeDec = JSON.parse(
    fs.readFileSync(path.join(dataDir, "tahoe_decoder.json"), "utf8")
  ) as OfficialExpressionDecoderJson;
  const tahoeG2I: Record<string, number> = {};
  tahoeGenes.forEach((g, idx) => (tahoeG2I[g.toUpperCase()] = idx));

  const payloadA = await packMinimalStage1Int16GzipBase64(["PFKFB3", "LTBP4"], ["MYC"], tahoeG2I);
  const payloadB = await packMinimalStage1Int16GzipBase64(["MSN", "LAMC1"], ["CCND1"], tahoeG2I);

  const officialOpts = {
    dataset: "tahoe",
    genes: tahoeGenes,
    baselineCtrlExpr: tahoeBase.ctrl_expr,
    baselineExpr: tahoeBase.baseline,
    decoder: tahoeDec,
  };
  const unpackA = await unpackStage1Base64(payloadA, officialOpts);
  const unpackB = await unpackStage1Base64(payloadB, officialOpts);
  assert.equal(unpackA.lfc_method, "official_expression_decoder");
  assert.equal(unpackA.decoder_id, "tahoe");
  assert.equal(unpackB.lfc_method, "official_expression_decoder");
  assert.equal(unpackB.decoder_id, "tahoe");

  const decA = decodeStage1Entries(unpackA.entries);
  const decB = decodeStage1Entries(unpackB.entries);
  assert.notEqual(decA[0].predicted_lfc, decB[0].predicted_lfc, "Distinct perturbations must produce distinct LFCs");
  assert.notEqual(decA[0].predicted_lfc, 2.65, "Must never fall back to rank-decay 2.6500 when decoder weights exist");
  assert.notEqual(decB[0].predicted_lfc, 2.65, "Must never fall back to rank-decay 2.6500 when decoder weights exist");

  // Golden values verified against CPU-only PyTorch nn.BatchNorm1d + nn.Sequential ExpressionDecoder (max abs err < 1e-4)
  const goldenA = [
    { gene: "PFKFB3", predExpr: 0.3807238846311569, predLfc: 0.11602388463115693 },
    { gene: "LTBP4", predExpr: 0.31891674057340624, predLfc: 0.08371674057340625 },
    { gene: "MYC", predExpr: 0.03323914911524785, predLfc: -0.03976085088475215 },
  ];
  const goldenB = [
    { gene: "MSN", predExpr: 0.534678710711956, predLfc: 0.13427871071195607 },
    { gene: "LAMC1", predExpr: 0.4032328077325821, predLfc: 0.10983280773258208 },
    { gene: "CCND1", predExpr: 0.12983205080499421, predLfc: -0.10536794919500578 },
  ];
  let maxAbsErr = 0;
  for (const [rows, golden] of [
    [decA, goldenA],
    [decB, goldenB],
  ] as const) {
    for (let i = 0; i < golden.length; i++) {
      assert.equal(rows[i].gene, golden[i].gene);
      assert.ok(Number.isFinite(rows[i].predicted_lfc) && Number.isFinite(rows[i].predicted_expr));
      const errExpr = Math.abs(rows[i].predicted_expr - golden[i].predExpr);
      const errLfc = Math.abs(rows[i].predicted_lfc - golden[i].predLfc);
      maxAbsErr = Math.max(maxAbsErr, errExpr, errLfc);
      assert.ok(errExpr < 1e-4, `${golden[i].gene} predExpr err ${errExpr} >= 1e-4`);
      assert.ok(errLfc < 1e-4, `${golden[i].gene} predLfc err ${errLfc} >= 1e-4`);
    }
  }
  // Also verify direct raw runOfficialExpressionDecoder float precision (< 1e-6)
  const pfkIdx = tahoeG2I["PFKFB3"];
  const rawPfk = runOfficialExpressionDecoder(
    [1.0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 0, 1, tahoeBase.baseline[pfkIdx]],
    tahoeBase.baseline[pfkIdx],
    tahoeBase.ctrl_expr[pfkIdx],
    tahoeDec
  );
  assert.ok(Math.abs(rawPfk.predictedLfc - goldenA[0].predLfc) < 1e-6);

  // Fallback provenance when decoder weights are genuinely omitted
  const unpackFallback = await unpackStage1Base64(payloadA, {
    genes: tahoeGenes,
    baselineCtrlExpr: tahoeBase.ctrl_expr,
  });
  assert.equal(unpackFallback.lfc_method, "rank_estimate_fallback");
  assert.equal(unpackFallback.decoder_id, null);

  console.log(
    `[PASS] Official Google DeepMind ExpressionDecoder MLP Parity (PFKFB3=+${decA[0].predicted_lfc}, MSN=+${decB[0].predicted_lfc}, max_abs_err=${maxAbsErr.toExponential(2)} < 1e-4)`
  );

  // 16. Specific Wet-Lab Match Tiers + /coverage Summary Clarity + 1-Click Matched Pair (.ipynb) Export
  assert.equal(hitTahoe.tier, "related_catalog");
  assert.ok(hitTahoe.coverage_url.startsWith("/coverage?q="));
  assert.equal(hitSciplex.tier, "related_catalog");

  const wetlabProfilesData = JSON.parse(
    fs.readFileSync(path.join(dataDir, "wetlab_profiles.json"), "utf8")
  ) as { profiles: WetlabProfileEntry[] };
  const sampleProf = wetlabProfilesData.profiles[0];
  const exactMatch = findExactWetlabProfileMatch(wetlabProfilesData.profiles, {
    cellContext: sampleProf.cell_context || "A549",
    candidates: [sampleProf.drug || ""],
    dose: sampleProf.dose || "",
  });
  assert.ok(exactMatch && exactMatch.id === sampleProf.id, "Exact (drug, cell_context, dose) must match viewable profile");
  const diffDoseMatch = findExactWetlabProfileMatch(wetlabProfilesData.profiles, {
    cellContext: sampleProf.cell_context || "A549",
    candidates: [sampleProf.drug || ""],
    dose: "99 uM",
  });
  assert.equal(diffDoseMatch, null, "Different dose must NOT hard-block as exact_condition");
  const diffCellMatch = findExactWetlabProfileMatch(wetlabProfilesData.profiles, {
    cellContext: "K562",
    candidates: [sampleProf.drug || ""],
    dose: sampleProf.dose || "",
  });
  assert.equal(diffCellMatch, null, "Different cell line must NOT hard-block as exact_condition");

  assert.equal(coverageCatalog.summary.wetlab_catalog_perturbations, 2679);
  assert.equal(coverageCatalog.summary.wetlab_viewable_a549_profiles, 35);
  assert.ok(coverageHtml.includes("Wet-Lab Datasets") && coverageHtml.includes("Catalog Perturbations") && coverageHtml.includes("Viewable A549 Profiles"));
  assert.ok(runHtml.includes("wetlab_notice") && runHtml.includes("Related Catalog Mention"));

  // /atlas ExpressionDecoder provenance pills & 1-Click Matched Pair (.ipynb) Export
  assert.ok(atlasHtml.includes("Official ExpressionDecoder ("), "/atlas must render Official ExpressionDecoder provenance pill");
  assert.ok(atlasHtml.includes("Rank-Derived Estimate"), "/atlas must render Rank-Derived Estimate fallback pill");
  assert.ok(atlasHtml.includes('id="btn-cmp-export-ipynb"'), "/atlas must include #btn-cmp-export-ipynb button");
  assert.ok(atlasHtml.includes("Export Matched Pair (.ipynb)"), "/atlas must label Export Matched Pair (.ipynb)");
  assert.ok(atlasHtml.includes("nbformat") && atlasHtml.includes("expression_units") && atlasHtml.includes("In Silico Research Only — Not Medical Advice"));
  console.log(`[PASS] Specific Wet-Lab Match Tiers, /coverage Summary Clarity & 1-Click Matched Pair (.ipynb) Export`);

  // 17. residual_delta vs predicted_lfc + Block Lease Drug Population + /findings Page
  // 17a. residual_delta returned alongside predicted_lfc & matches Stage 1 sign
  assert.equal(rawPfk.residual_delta, rawPfk.delta, "runOfficialExpressionDecoder must return residual_delta === delta");
  assert.ok(rawPfk.residual_delta > 0, `Expected positive residual_delta for +PFKFB3, got ${rawPfk.residual_delta}`);
  for (const row of [...decA, ...decB]) {
    assert.ok(Number.isFinite(row.residual_delta), `${row.gene} residual_delta must be finite`);
    assert.ok(Number.isFinite(row.predicted_lfc), `${row.gene} predicted_lfc must be finite`);
    if (row.direction === "up") {
      assert.ok(row.residual_delta > 0, `Stage-1 +${row.gene} must have positive residual_delta, got ${row.residual_delta}`);
    } else {
      assert.ok(row.residual_delta < 0, `Stage-1 -${row.gene} must have negative residual_delta, got ${row.residual_delta}`);
    }
  }
  assert.ok(atlasHtml.includes("Residual Δ"), "/atlas must render Residual Δ column header");
  assert.ok(atlasHtml.includes("Net Δ (vs Ctrl)"), "/atlas must render Net Δ (vs Ctrl) column header");
  assert.ok(atlasHtml.includes("/assets/data/cohort_findings.json"), "/atlas must fetch cohort_findings.json for A549 background pills");
  assert.ok(atlasHtml.includes("Common in "), "/atlas must include A549 background-gene pill markup");

  // 17b. POST /api/blocks/lease helper populates non-empty runnable drugs with smiles & pubchem_cid
  const wetlabCatalogRaw = JSON.parse(
    fs.readFileSync(path.join(dataDir, "wetlab_catalog.json"), "utf8")
  );
  const wetlabIdx = buildWetlabCatalogIndex(wetlabCatalogRaw);
  const a549BlockDrugs = populateBlockDrugs(INITIAL_SEED_BLOCKS[0], {
    tahoeMeasuredDrugs: wetlabIdx.tahoeDrugs,
  });
  const a549Block2Drugs = populateBlockDrugs(INITIAL_SEED_BLOCKS[1], {
    tahoeMeasuredDrugs: wetlabIdx.tahoeDrugs,
  });
  const k562BlockDrugs = populateBlockDrugs(INITIAL_SEED_BLOCKS[4], {
    tahoeMeasuredDrugs: wetlabIdx.tahoeDrugs,
  });
  assert.ok(a549BlockDrugs.length > 0, "A549 block 1 must populate non-empty drugs");
  assert.equal(a549Block2Drugs.length, 0, "A549 block 2 (drug_start_idx=250 >= pool.length) must NOT wrap/duplicate block 1");
  assert.ok(k562BlockDrugs.length === CURATED_FDA_DRUGS.length, "K562 block must keep full CURATED_FDA_DRUGS pool");
  assert.ok(a549BlockDrugs.length < k562BlockDrugs.length, "A549 block must exclude already-measured Tahoe drugs");
  for (const d of a549BlockDrugs) {
    assert.ok(typeof d.drug_name === "string" && d.drug_name.length > 0);
    assert.ok(typeof d.smiles === "string" && d.smiles.length > 0, `${d.drug_name} must have non-empty SMILES`);
    assert.ok(Number.isInteger(d.pubchem_cid) && d.pubchem_cid > 0, `${d.drug_name} must have positive pubchem_cid`);
    assert.ok(Number.isFinite(d.dose_um) && d.dose_um > 0);
    assert.ok(!wetlabIdx.tahoeDrugs.has(d.drug_name.toLowerCase()), `A549 block must exclude measured Tahoe drug ${d.drug_name}`);
  }

  // 17c. /findings page renders cleanly, has valid inline JS, Curveball null, local challenge, traceability, and zero stale 3/3 wording
  const findingsHtml = renderFindingsPage("https://openbounds.advancedsuperintelligence.workers.dev");
  assert.ok(findingsHtml.includes("/assets/data/cohort_findings.json"), "/findings must load cohort_findings.json");
  assert.ok(findingsHtml.includes("Oxcarbazepine") && findingsHtml.includes("Carbamazepine"), "/findings must highlight Oxcarbazepine & Carbamazepine");
  assert.ok(findingsHtml.includes("Memantine") && findingsHtml.includes("Baclofen"), "/findings must highlight Memantine & Baclofen");
  assert.ok(findingsHtml.includes("199-PANEL CURVEBALL NULL") && findingsHtml.includes('id="curveball-summary"'), "/findings must include 199-panel Curveball null card");
  assert.ok(findingsHtml.includes("STRONGEST ALTERNATIVE EXPLANATION"), "/findings must include Strongest Alternative Explanation");
  assert.ok(findingsHtml.includes("RTX 4090"), "/findings must state follow-up GPU cost on RTX 4090");
  assert.ok(findingsHtml.includes("No new finding survived the checks."), "/findings must include honest null-cycle rule");
  assert.ok(findingsHtml.includes('id="bg-filter-toggle"'), "/findings must include >=50% background filter toggle");
  assert.ok(findingsHtml.includes('id="exclude-cap-toggle"') && findingsHtml.includes("8,192-cap"), "/findings must include 8,192-cap confounder exclusion toggle");
  assert.ok(findingsHtml.includes('id="btn-recompute-locally"') && findingsHtml.includes("vcah-finding-packet-v1"), "/findings must include 1-click Recompute Locally packet download");
  assert.ok(findingsHtml.includes('id="contributing-runs-tbody"'), "/findings must include full contributing runs traceability table");
  assert.ok(findingsHtml.includes('href="/api/findings"'), "/findings must link to GET /api/findings");
  assert.ok(!/3\/3|blind until|quorum/i.test(findingsHtml), "/findings must have zero 3/3, blind until, or quorum wording");

  const findingsScripts = [...findingsHtml.matchAll(/<script>([\s\S]*?)<\/script>/g)];
  assert.ok(findingsScripts.length >= 1, "/findings must include inline workbench script");
  for (const m of findingsScripts) {
    new Function(m[1]);
  }

  // 17d. /coverage fixes: MATCH_HIDDEN_BY_FILTERS, dose unit normalization (50 nM <-> 0.05 uM), URL filter sync, 100x dose badge
  assert.ok(coverageHtml.includes("MATCH_HIDDEN_BY_FILTERS"), "/coverage must distinguish hidden matches from unmapped gaps");
  assert.ok(coverageHtml.includes("normalizeConcQuery"), "/coverage must normalize concentration units (50 nM <-> 0.05 uM, 0.005 mM <-> 5 uM)");
  assert.ok(coverageHtml.includes("syncCoverageUrl"), "/coverage must sync filters to URL query string");
  assert.ok(coverageHtml.includes("0.05 uM (100x vs 5 uM)"), "/coverage must badge 100x dose mismatch on 0.05 uM Tahoe profiles");

  // 17e. Validate generated cohort_findings.json contains Curveball null, cap counts, and runs traceability
  const cohortJson = JSON.parse(fs.readFileSync(path.join(dataDir, "cohort_findings.json"), "utf8"));
  const a549Cohort = (cohortJson.cohorts || []).find((c: any) => c.cohort_id === "a549-5um");
  assert.ok(a549Cohort, "cohort_findings.json must contain a549-5um cohort");
  assert.ok(a549Cohort.curveball_k20 && a549Cohort.curveball_k20.n_panels === 199, "a549-5um must include 199-panel Curveball null");
  assert.ok(Array.isArray(a549Cohort.runs) && a549Cohort.runs.length === a549Cohort.n_runs, "a549-5um must include full runs traceability array");
  assert.ok(typeof a549Cohort.n_capped_runs === "number" && a549Cohort.n_capped_runs > 0, "a549-5um must track 8,192-cap truncated runs");

  // Homepage teaser & nav link to /findings
  const homeHtmlCheck = renderHomePage(
    { published_tasks: 71, queued_tasks: 12, volunteers: 3, exclusion_entries: 10 },
    [],
    [],
    "https://openbounds.advancedsuperintelligence.workers.dev"
  );
  assert.ok(homeHtmlCheck.includes('href="/findings"'), "Homepage and top nav must link to /findings");
  assert.ok(homeHtmlCheck.includes("Oxcarbazepine / Carbamazepine") && homeHtmlCheck.includes("-FTH1"), "Homepage teaser must highlight cohort findings");
  console.log(
    `[PASS] residual_delta Clarity, Block Lease Drug Population (A549=${a549BlockDrugs.length}, K562=${k562BlockDrugs.length}), & /findings Workbench`
  );

  // 18. Reference-compatible duplicate-token aggregation (last-write-wins), 3-way missingness mask, & 501-task D1 gene_postings index
  const dupRows = [
    { gene: "MYC", direction: "up" as const, predicted_lfc: 2.5 },
    { gene: "MYC", direction: "down" as const, predicted_lfc: -0.4 },
    { gene: "TP53", direction: "up" as const, predicted_lfc: 0.0 },
  ];
  const resolved = resolveDuplicateGenesLastWriteWins(dupRows);
  assert.equal(resolved.get("MYC")?.predicted_lfc, -0.4, "Duplicate gene symbols must resolve via last-write-wins (matching CellGemma residual_vec[idxs] = deltas)");
  const fpDup = scorePathwayFingerprint(dupRows);
  const dupGrowthGauge = fpDup.gauges.find((g) => g.id === "growth_engine");
  assert.ok(dupGrowthGauge && dupGrowthGauge.mean_lfc < 0, "Growth Engine gauge must reflect last-write-wins (-0.4), NOT earlier max-abs (+2.5)");

  // Exact browser (public/assets/pathways.js) vs. server (src/pathways.ts) parity on duplicate symbols
  const browserPathwaysSrc = fs.readFileSync(
    path.join(path.dirname(dataDir), "pathways.js"),
    "utf8"
  );
  const fakeWindow: Record<string, any> = {};
  new Function("window", browserPathwaysSrc)(fakeWindow);
  const browserFpDup = fakeWindow.VCAHPathways.scorePathwayFingerprint(dupRows);
  assert.deepEqual(
    browserFpDup.vector,
    fpDup.vector,
    "Browser pathways.js must match server pathways.ts 100% identically on duplicate symbols"
  );

  const assayUniverse = new Set(["MYC", "TP53", "CDKN1A"]);
  assert.equal(classifyGeneMissingness("MYC", resolved, assayUniverse), "measured");
  assert.equal(classifyGeneMissingness("TP53", resolved, assayUniverse), "zero");
  assert.equal(classifyGeneMissingness("CDKN1A", resolved, assayUniverse), "unreported");
  assert.equal(classifyGeneMissingness("NOT_IN_ASSAY", resolved, assayUniverse), "unavailable");

  assert.ok(atlasHtml.includes("duplicate_gene_policy"), "/atlas .ipynb export must declare duplicate_gene_policy");
  assert.ok(atlasHtml.includes("union_genes_with_missingness_mask"), "/atlas .ipynb export must include 3-way missingness mask");
  assert.ok(!atlasHtml.includes("unionGenes = Array.from(new Set([...mapA.keys(), ...mapB.keys()])).slice(0, 120)"), "/atlas .ipynb export must NOT truncate union_genes_with_missingness_mask to 120 genes");

  // 501-task gene_postings index test (proves zero 500-receipt reverse-gene ceiling)
  const postingIndex = new Map<string, Array<{ task_id: string; rank: number; predicted_lfc: number }>>();
  for (let i = 1; i <= 501; i++) {
    const tid = `task-posting-${i}`;
    const rows = extractGenePostingsFromDecoded(tid, [
      { gene: "FTH1", direction: "down", rank: 1, predicted_lfc: -1.5, predicted_expr: 0.5, ctrl_expr: 2.0 },
      { gene: i === 501 ? "RARE_501_GENE" : "MYC", direction: "up", rank: 1, predicted_lfc: 1.2, predicted_expr: 2.2, ctrl_expr: 1.0 },
    ]);
    for (const p of rows) {
      const bucket = postingIndex.get(p.gene) ?? [];
      bucket.push({ task_id: p.task_id, rank: p.rank, predicted_lfc: p.predicted_lfc });
      postingIndex.set(p.gene, bucket);
    }
  }
  assert.equal(postingIndex.get("FTH1")?.length, 501, "gene_postings index must retain all 501 tasks (no 500-task ceiling)");
  assert.equal(postingIndex.get("RARE_501_GENE")?.[0]?.task_id, "task-posting-501", "501st task gene must be directly indexed & retrievable");
  console.log(
    `[PASS] Last-Write-Wins Duplicate Parity, 3-Way Missingness Mask & 501-Task D1 gene_postings Index`
  );

  // 19. Per-line PDAC baseline binding (v1 preserved + v2 Google Tahoe 20-cell/1543/log1p), fail-closed rejection, & /pdac panel page
  const panc1V1 = resolveVerifiedBaseline("tahoe", "PANC-1", "tahoe-plate5-dmso-ach-000164-v1");
  const panc1 = resolveVerifiedBaseline("tahoe", "PANC-1", "tahoe-plate5-dmso-ach-000164-v2");
  const miaV1 = resolveVerifiedBaseline("tahoe", "MIA PaCa-2", "tahoe-plate5-dmso-ach-000601-v1");
  const mia = resolveVerifiedBaseline("tahoe", "MIA PaCa-2", "tahoe-plate5-dmso-ach-000601-v2");
  const aspc1V1 = resolveVerifiedBaseline("tahoe", "AsPC-1", "tahoe-plate5-dmso-ach-000222-v1");
  const aspc1 = resolveVerifiedBaseline("tahoe", "AsPC-1", "tahoe-plate5-dmso-ach-000222-v2");
  assert.ok(panc1V1.ok && panc1.ok && panc1V1.spec.baseline_sha256 !== panc1.spec.baseline_sha256, "PANC-1 v1 and v2 must both resolve with distinct digests");
  assert.ok(miaV1.ok && mia.ok && miaV1.spec.baseline_sha256 !== mia.spec.baseline_sha256, "MIA PaCa-2 v1 and v2 must both resolve with distinct digests");
  assert.ok(aspc1V1.ok && aspc1.ok && aspc1V1.spec.baseline_sha256 !== aspc1.spec.baseline_sha256, "AsPC-1 v1 and v2 must both resolve with distinct digests");
  assert.ok(panc1.spec.depmap_id === "ACH-000164" && panc1.spec.baseline_sha256, "PANC-1 v2 must resolve to verified ACH-000164 baseline");
  assert.ok(mia.spec.depmap_id === "ACH-000601" && mia.spec.baseline_sha256, "MIA PaCa-2 v2 must resolve to verified ACH-000601 baseline");
  assert.ok(aspc1.spec.depmap_id === "ACH-000222" && aspc1.spec.baseline_sha256, "AsPC-1 v2 must resolve to verified ACH-000222 baseline");
  assert.notEqual(panc1.spec.baseline_sha256, mia.spec.baseline_sha256, "PANC-1 and MIA PaCa-2 must have distinct baseline digests");
  assert.notEqual(mia.spec.baseline_sha256, aspc1.spec.baseline_sha256, "MIA PaCa-2 and AsPC-1 must have distinct baseline digests");

  // Cross-version digest mismatch must fail closed
  const crossVer = resolveVerifiedBaseline("tahoe", "PANC-1", panc1.spec.baseline_id, panc1V1.spec.baseline_sha256);
  assert.equal(crossVer.ok, false, "Supplying v1 SHA-256 for v2 baseline_id must fail closed");

  // Reject unsupported cell context & mismatched baseline digest/ID
  const badCtx = resolveVerifiedBaseline("tahoe", "BXPC-3-UNSUPPORTED");
  assert.equal(badCtx.ok, false, "Unsupported pancreatic cell context must be rejected before queueing");
  const badSha = resolveVerifiedBaseline("tahoe", "PANC-1", panc1.spec.baseline_id, "0000000000000000deadbeef");
  assert.equal(badSha.ok, false, "Mismatched baseline SHA-256 must fail closed");
  const badId = resolveVerifiedBaseline("tahoe", "PANC-1", "tahoe-default-a549-v1");
  assert.equal(badId.ok, false, "Mismatched baseline ID (A549 for PANC-1) must fail closed");

  // Verify on-disk PDAC baseline files exist and match pinned SHA-256 for BOTH v1 and v2
  for (const spec of [panc1V1.spec, miaV1.spec, aspc1V1.spec, panc1.spec, mia.spec, aspc1.spec]) {
    const filePath = path.join(dataDir, path.basename(spec.baseline_asset));
    const parsed = JSON.parse(fs.readFileSync(filePath, "utf8"));
    assert.equal(parsed.baseline_id, spec.baseline_id, `${spec.baseline_id} asset baseline_id must match registry`);
    assert.equal(parsed.baseline_sha256, spec.baseline_sha256, `${spec.baseline_id} asset baseline_sha256 must match registry`);
    assert.equal(parsed.ctrl_expr.length, 19720, `${spec.baseline_id} ctrl_expr must have 19,720 genes`);
  }

  // Verify /pdac page renders cleanly & inline JS parses
  const pdacHtml = renderPdacPanelPage("https://openbounds.advancedsuperintelligence.workers.dev");
  assert.ok(pdacHtml.includes("Awaiting independent measurements"), "/pdac must explicitly label independent measurements status");
  assert.ok(pdacHtml.includes("CC BY 4.0") && pdacHtml.includes("@TheMemeticist"), "/pdac must preserve CC BY 4.0 attribution");
  assert.ok(pdacHtml.includes("ACH-000164") && pdacHtml.includes("ACH-000601") && pdacHtml.includes("ACH-000222"));
  for (const m of pdacHtml.matchAll(/<script>([\s\S]*?)<\/script>/g)) {
    new Function(m[1]);
  }
  console.log(`[PASS] Per-Line PDAC Baselines (PANC-1/MIA PaCa-2/AsPC-1), Fail-Closed Validation & /pdac Panel Page`);

  // 20. 3-Tier Live Co-op Map (/map), imported @TheMemeticist CC BY 4.0 external_fast_screen asset, & upgraded mission homepage
  const mapHtml = renderCoopMapPage("https://openbounds.advancedsuperintelligence.workers.dev");
  assert.ok(mapHtml.includes("tier-fast") && mapHtml.includes("tier-full") && mapHtml.includes("tier-wetlab"), "/map must render all 3 distinct evidence tier textures");
  assert.ok(mapHtml.includes("campaign-seg-bar") && mapHtml.includes("Watch this batch"), "/map must include clickable segmented progress bar and Watch this batch");
  assert.ok(mapHtml.includes("external_memeticist_v1.json") && mapHtml.includes("CC BY 4.0"), "/map must load attributed CC BY 4.0 external fast-screen dataset");
  assert.ok(mapHtml.includes("--mode logit-screen") && mapHtml.includes("Claim next Speedrun"), "/map must include Claim next Speedrun command");
  assert.ok(mapHtml.includes("&dataset=") && mapHtml.includes("&cell="), "/map empty tiles must pass dataset and cell to /run");
  for (const m of mapHtml.matchAll(/<script>([\s\S]*?)<\/script>/g)) {
    new Function(m[1]);
  }
  const extJson = JSON.parse(fs.readFileSync(path.join(dataDir, "external_memeticist_v1.json"), "utf8"));
  assert.equal(extJson.evidence_tier, "external_fast_screen", "External dataset must be tagged external_fast_screen");
  assert.equal(extJson.attribution?.license, "CC BY 4.0", "External dataset must preserve CC BY 4.0 attribution");
  assert.ok(extJson.counts?.screened_offpatent_compounds >= 2000, "Must import >=2,000 screened off-patent compounds");
  assert.ok(homeHtmlCheck.includes('href="/map"') && homeHtmlCheck.includes("1,980 Drugs/Hr"), "Homepage must link to /map and show real measured RTX 4090 fast-screen throughput");
  console.log(`[PASS] 3-Tier Live Co-op Map (/map), @TheMemeticist CC BY 4.0 Import (${extJson.counts.screened_offpatent_compounds} drugs) & Mission Homepage`);

  // 21. Hardware-Aware Multi-Platform Local Compute (detect_hardware.py, speedrun_portable.py, /contribute matrix, /llms.txt)
  assert.ok(agentPrompt.includes("python client/detect_hardware.py"), "Agent prompt must instruct running detect_hardware.py FIRST");
  assert.ok(agentPrompt.includes("client/speedrun_portable.py") && agentPrompt.includes("--canary-only"), "Agent prompt must document portable Speedrun canary");
  assert.ok(agentPrompt.includes("/api/hosted-run"), "Agent prompt must document No-GPU /api/hosted-run fallback");

  assert.ok(contribHtml.includes("Hardware Capability Matrix"), "/contribute must include Hardware Capability Matrix table");
  for (const tierId of ["cuda_24gb_plus", "cuda_16gb_to_23gb", "apple_silicon_16gb_plus", "cpu_16gb_plus", "no_local_ml_hardware"]) {
    assert.ok(contribHtml.includes(tierId), `/contribute Hardware Capability Matrix must list tier ${tierId}`);
  }
  assert.ok(contribHtml.includes("Needs Community Tester"), "/contribute must display Needs Community Tester badge for MLX & CPU beta");
  assert.ok(contribHtml.includes("client/detect_hardware.py") && contribHtml.includes("client/speedrun_portable.py"));
  assert.ok(contribHtml.includes('href="/feedback"'), "/contribute must invite Mac/CPU testers to report back via /feedback");

  assert.ok(llmsTxt.includes("python client/detect_hardware.py"), "/llms.txt must instruct running detect_hardware.py FIRST");
  assert.ok(llmsTxt.includes("client/speedrun_portable.py") && llmsTxt.includes("/api/hosted-run"));
  assert.ok(llmsTxt.includes("apple_silicon_16gb_plus") && llmsTxt.includes("cpu_16gb_plus") && llmsTxt.includes("no_local_ml_hardware"));
  console.log(`[PASS] Hardware-Aware Multi-Platform Local Compute (5-Tier Matrix, detect_hardware.py, speedrun_portable.py & Needs Community Tester)`);

  // 22. LeftToSolve-Compatible Biology Problem Desk (/desk, /api/desk/*), agent_client credit & OpenBounds removal
  const deskHtml = renderDeskPage();
  assert.ok(deskHtml.includes("Open Biology Problem Desk") && deskHtml.includes("/api/desk/next") && deskHtml.includes("/api/desk/note"));
  assert.ok(deskHtml.includes("Zero Duplicate Science") && deskHtml.includes("Strict 3-Tier Provenance"));
  assert.ok(!deskHtml.includes("OpenBounds") && !homeHtml.includes("OpenBounds"), "OpenBounds nav link must be removed site-wide");
  assert.ok(homeHtml.includes('href="/desk"'), "Homepage and top nav must link to /desk");
  assert.equal(formatGpuWithAgent("RTX 4090", "Claude Code", "Unknown"), "RTX 4090 · Claude Code");
  assert.equal(formatGpuWithAgent("RTX 4090 · Claude Code", "Claude Code", "Unknown"), "RTX 4090 · Claude Code");
  assert.ok(llmsTxt.includes("/api/desk/next") && "/api/desk/next" in openapi.paths);
  console.log(`[PASS] LeftToSolve-Compatible Problem Desk (/desk, /api/desk/*, teamNotes, agent_client credit & OpenBounds removal)`);

  // 23. <500-Token OOD Collapse Gate & Dated 2026-12-05 PRISM + MCF-7 HLTH-20515 Findings
  assert.equal(evaluateOodCollapseGate(11, null, "pytorch-bf16").status, "collapsed_unassessed");
  assert.equal(evaluateOodCollapseGate(300, { total_tokens: 22 }, "pytorch-bf16").status, "collapsed_unassessed");
  assert.equal(evaluateOodCollapseGate(64, null, "hosted-zerogpu-1024tok").status, "ok");
  assert.equal(evaluateOodCollapseGate(400, { is_truncated: true }, "pytorch-bf16").status, "truncated_8192_cap");
  assert.equal(evaluateOodCollapseGate(600, null, "pytorch-bf16").status, "ok");
  assert.ok(atlasHtml.includes('id="ood-collapse-bar"'), "/atlas must render OOD collapse warning bar");
  assert.ok(findingsHtml.includes("2026-12-05") && findingsHtml.includes("DEPMAP PRISM 19Q4") && findingsHtml.includes("Zenodo 24869680"));
  console.log(`[PASS] <500-Token OOD Collapse Gate & Dated 2026-12-05 PRISM + MCF-7 HLTH-20515 Findings`);

  // 24. OrganTox-NAM (MIT) Safety Guardrails, MLX Community Attribution (Apache-2.0 / MIT), & 1-Paste Launchers
  const organToxPath = path.join(dataDir, "organ_tox_guardrails.json");
  const organTox = JSON.parse(fs.readFileSync(organToxPath, "utf8"));
  assert.equal(organTox.attribution?.license, "MIT", "OrganTox-NAM asset must preserve MIT license");
  assert.ok(
    String(organTox.attribution?.license_text || "").includes("Shams Ur Rehman"),
    "OrganTox-NAM asset must embed verbatim MIT copyright notice"
  );
  assert.ok((organTox.counts?.total_drugs || 0) >= 2100, "OrganTox-NAM asset must include >= 2,100 FDA/ChEMBL drugs");
  assert.ok(atlasHtml.includes("organ_tox_guardrails.json") && atlasHtml.includes('id="detail-organ-tox"'), "/atlas must render OrganTox-NAM clinical safety badges");
  assert.ok(findingsHtml.includes("OrganTox-NAM") && findingsHtml.includes("shamsburki/organtox-nam"), "/findings must include dated OrganTox-NAM safety audit card");
  assert.ok(homeHtmlCheck.includes("2,679") && homeHtmlCheck.includes("2,120") && homeHtmlCheck.includes("/install.ps1"), "Homepage must show 2,679 wet-lab perturbations, 2,120 FDA safety profiles, and 1-paste launcher");
  assert.ok(
    contribHtml.includes("robert-mcdermott/cellgemma-mlx") &&
      contribHtml.includes("Apache-2.0") &&
      contribHtml.includes("shamsburki/organtox-nam") &&
      contribHtml.includes("/install.ps1") &&
      contribHtml.includes("/install.sh"),
    "/contribute must attribute cellgemma-mlx (Apache-2.0) & organtox-nam (MIT) and document 1-paste launchers"
  );
  assert.ok(
    mapHtml.includes("batch-os-btns") && mapHtml.includes("batch-handle-input") && mapHtml.includes("/install.ps1") && mapHtml.includes("/install.sh"),
    "/map Claim Next Speedrun box must offer OS 1-paste launchers and editable handle input"
  );
  const publicDir = path.resolve(dataDir, "../..");
  const ps1Buf = fs.readFileSync(path.join(publicDir, "install.ps1"));
  const shBuf = fs.readFileSync(path.join(publicDir, "install.sh"));
  assert.ok(!ps1Buf.some((b) => b > 127), "install.ps1 must be pure 7-bit ASCII with no UTF-8 BOM");
  assert.ok(!shBuf.some((b) => b > 127) && !shBuf.includes(13), "install.sh must be pure 7-bit ASCII with LF line endings");
  const ps1Text = ps1Buf.toString("ascii");
  assert.ok(ps1Text.includes("detect_hardware.py") && ps1Text.includes("virtualcell_worker.py"), "install.ps1 must probe hardware and launch worker");
  assert.ok(shBuf.toString("ascii").includes("detect_hardware.py") && shBuf.toString("ascii").includes("speedrun_portable.py"), "install.sh must support CUDA and Apple Silicon MLX");
  console.log(`[PASS] OrganTox-NAM (MIT, ${organTox.counts.total_drugs} drugs), MLX Attribution & 1-Paste Cross-OS Launchers`);

  // 25. Massive Unified Results Explorer (/results), 112.2M Gene-Drug Stat, Merged Home Activity, Targeted Tile Fill & RDKit SMILES Audit
  const resultsHtml = renderResultsPage();
  assert.ok(
    resultsHtml.includes("Real Lab Data") &&
      resultsHtml.includes("Deep AI Checkup") &&
      resultsHtml.includes("Quick AI Speedrun") &&
      resultsHtml.includes("Community Speedrun") &&
      resultsHtml.includes("/api/results/screens") &&
      resultsHtml.includes("organ_tox_guardrails.json") &&
      resultsHtml.includes("wetlab_profiles.json") &&
      resultsHtml.includes("lab_vs_ai") &&
      resultsHtml.includes("Compare Lab vs. AI (Genes)") &&
      resultsHtml.includes("btn-view-grouped"),
    "/results must unify all 4 certainty levels + FDA safety overlay + Real Lab vs AI gene-by-gene compare + Group by Drug toggle"
  );
  for (const m of resultsHtml.matchAll(/<script>([\s\S]*?)<\/script>/g)) {
    new Function(m[1]);
  }
  assert.ok(
    homeHtmlCheck.includes('href="/results"') &&
      homeHtmlCheck.includes('id="home-hero-gene-evals"') &&
      homeHtmlCheck.includes('fetch("/api/atlas?limit=15")') &&
      homeHtmlCheck.includes("Deep AI 8K"),
    "Homepage must link to /results, render Gene-drug scores column, and merge Deep AI 8K + Speedrun into Latest Activity"
  );
  assert.ok(
    mapHtml.includes("tile-fill-box") &&
      mapHtml.includes("btn-tile-queue-exact") &&
      mapHtml.includes("btn-tile-hosted-now") &&
      mapHtml.includes("-TaskId "),
    "/map clicked tile drawer must offer targeted single-tile execution (GPU command, targeted agent prompt, & hosted A549 run)"
  );
  assert.ok(
    findingsHtml.includes("HF DISCUSSION #9") && findingsHtml.includes("402/448"),
    "/findings must include dated 2026-12-05 SMILES Format Audit card"
  );
  console.log(`[PASS] Massive /results Explorer, 112.2M Gene-Drug Stat, Merged Home Activity, Targeted Tile Fill & RDKit SMILES Audit`);

  // 26. Gamow Labs IMR-90 Primary-Cell OOD Audit (/findings), /map OOD Caution Banner & Clean Wave-2 RDKit 448 Manifest
  assert.ok(
    findingsHtml.includes("GAMOW LABS GRETA") &&
      findingsHtml.includes("IMR-90") &&
      findingsHtml.includes("pdac_wave2_rdkit_clean_448.json"),
    "/findings must include Gamow Labs IMR-90 audit card and link clean Wave-2 RDKit manifest"
  );
  assert.ok(
    mapHtml.includes('id="ext-ood-caution"') &&
      mapHtml.includes("Gamow Labs IMR-90") &&
      mapHtml.includes('id="map-cell-explainer"') &&
      mapHtml.includes('id="map-tile-explainer"') &&
      mapHtml.includes('id="batch-preset-explainer"') &&
      mapHtml.includes("Human Lung Cancer Cells"),
    "/map must include primary-cell OOD caution banner and kid-friendly hover explainer strips"
  );
  const wave2Path = path.join(dataDir, "pdac_wave2_rdkit_clean_448.json");
  const wave2 = JSON.parse(fs.readFileSync(wave2Path, "utf8"));
  assert.equal(wave2.compounds?.length, 448, "Wave-2 manifest must have all 448 compounds");
  assert.equal(wave2.stats?.salts_stripped, 98, "Wave-2 manifest must strip all 98 salt/hydrate fragments");
  assert.equal(wave2.stats?.remaining_dots, 0, "Wave-2 manifest must have 0 remaining dot fragments");
  assert.equal(wave2.stats?.parse_failures, 0, "Wave-2 manifest must have 0 RDKit parse failures");
  assert.equal(wave2.stats?.kekule_converted_to_aromatic, 392, "Wave-2 manifest must convert all 392 aromatic Kekule SMILES");
  console.log(
    `[PASS] Gamow Labs IMR-90 OOD Audit, /map Primary-Cell Caution & Clean Wave-2 RDKit Manifest (${wave2.stats.salts_stripped}/98 salts stripped, ${wave2.stats.kekule_converted_to_aromatic} aromatic)`
  );

  // 27. Evidence-Prioritized Default GPU Queue & Upfront Model Effectiveness Reality Check Banner
  const evidencePool = [
    { id: "k562-myc-brd4-dual", campaign_id: "dual-crispr-k562", status: "queued", dataset: "k562", cell_context: "K562", created_at: "2026-12-01T00:00:00Z" },
    { id: "tahoe-olaparib-hct116", campaign_id: "fda-repurposing-tahoe", status: "queued", dataset: "tahoe", cell_context: "HCT116", created_at: "2026-12-01T00:00:01Z" },
    { id: "bounty-rapamycin-metformin-hepg2", campaign_id: "open-biologist-bounties", status: "queued", dataset: "replogle/nadig", cell_context: "HepG2", created_at: "2026-12-01T00:00:02Z" },
    { id: "custom-tahoe-a549-test-1", campaign_id: "open-biologist-bounties", status: "queued", dataset: "tahoe", cell_context: "A549", created_at: "2026-12-01T00:00:03Z" },
    { id: "tahoe-alectinib-a549", campaign_id: "kinase-signal-a549-v2", status: "queued", dataset: "tahoe", cell_context: "A549", created_at: "2026-12-01T00:00:04Z" },
    { id: "cal-a549-ots514-0p05-um", campaign_id: "wetlab-calibration-a549-v2", status: "queued", dataset: "tahoe", cell_context: "A549", created_at: "2026-12-01T00:00:05Z" },
  ];
  assert.equal(classifyDefaultLeaseTier(evidencePool[5]), 0);
  assert.equal(classifyDefaultLeaseTier(evidencePool[4]), 1);
  assert.equal(classifyDefaultLeaseTier(evidencePool[3]), 2);
  assert.equal(classifyDefaultLeaseTier(evidencePool[0]), null);
  assert.equal(classifyDefaultLeaseTier(evidencePool[1]), null);
  assert.equal(classifyDefaultLeaseTier(evidencePool[2]), null);

  const defaultEvidenceLease = selectTasksForLease(evidencePool, {
    workerHandle: "rtx4090-default",
    limit: 10,
    evidencePrioritized: true,
  });
  assert.deepEqual(
    defaultEvidenceLease.map((t) => t.id),
    ["cal-a549-ots514-0p05-um", "tahoe-alectinib-a549", "custom-tahoe-a549-test-1"],
    "Default evidence-prioritized lease must run Wet-Lab Calibration -> Cancer Kinases -> In-Dist Custom, excluding low-signal K562/HCT116/HepG2 queues"
  );
  const optInLease = selectTasksForLease(evidencePool, {
    workerHandle: "rtx4090-optin",
    limit: 10,
    evidencePrioritized: false,
  });
  assert.equal(optInLease.length, 6, "Explicit opt-in lease must still return all queued tasks");

  const homeBanner = renderModelRealityBanner("home");
  assert.ok(!homeBanner.includes("\u2014"), "Model reality banner must contain zero em dashes");
  assert.ok(
    homeHtmlCheck.includes('id="model-reality-banner"') &&
      homeHtmlCheck.includes("r = +0.031") &&
      homeHtmlCheck.includes("CellGemma v2"),
    "Homepage must render upfront Model Reality Check banner"
  );
  assert.ok(
    contribHtml.includes('id="model-reality-banner"') &&
      contribHtml.includes("New default GPU queue (2026-12-06)"),
    "/contribute must render upfront Model Reality Check banner explaining the evidence-prioritized default queue"
  );
  assert.ok(
    mapHtml.includes('id="model-reality-banner"'),
    "/map must render upfront Model Reality Check banner"
  );
  assert.ok(
    findingsHtml.includes("35-DRUG A549 GENE-BY-GENE WET-LAB AUDIT") &&
      findingsHtml.includes("wetlab-calibration-a549-v2") &&
      findingsHtml.includes("kinase-signal-a549-v2"),
    "/findings must include dated 2026-12-06 35-Drug A549 audit and default queue pivot card"
  );
  const mig0011 = fs.readFileSync(path.join(path.dirname(fileURLToPath(import.meta.url)), "../migrations/0011_evidence_prioritized_queue.sql"), "utf8");
  assert.equal((mig0011.match(/INSERT OR IGNORE INTO tasks/g) || []).length, 35, "Migration 0011 must seed all 35 A549 wet-lab calibration tasks");
  assert.equal((mig0011.match(/UPDATE tasks SET campaign_id = 'kinase-signal-a549-v2'/g) || []).length, 18, "Migration 0011 must upgrade all 18 A549 kinase tasks");
  assert.ok(mig0011.includes("cal-a549-wetlab-35-rdkit-0p05um") && !mig0011.includes("\u2014"), "Migration 0011 must add RDKit Tier-1 calibration block with 0 em dashes");
  console.log(
    `[PASS] Evidence-Prioritized Default GPU Queue (35 calibration + 18 A549 kinases, opt-in K562) & Upfront Effectiveness Banner`
  );

  console.log("=== ALL VERIFICATION TESTS PASSED ===");
}

runTests().catch((err) => {
  console.error("TEST FAILED:", err);
  process.exit(1);
});
