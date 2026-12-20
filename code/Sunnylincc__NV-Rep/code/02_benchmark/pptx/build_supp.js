// Supplementary benchmark deck: five methods only (scVI, scGPT, scFoundation, GenePT, NV-Rep).
const pptxgen = require("pptxgenjs");
const path = require("path");
const FIG = path.join(__dirname, "..", "slidefigs");
const OUT = process.env.NVREP_OUT || path.join(__dirname, "..", "out");
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
pres.title = "NV-Rep supplementary benchmark";
pres.author = "Qiong Li";
pres.theme = { headFontFace: "Arial", bodyFontFace: "Arial" };
const F = "Arial", K = "000000", NAVY = "4C6C9A", GREY = "555555";
const num = (s, n) => s.addText(String(n), { x: 12.4, y: 7.0, w: 0.5, h: 0.3, fontFace: F, fontSize: 10, color: GREY, align: "right", margin: 0 });
const title = (s, t) => s.addText(t, { x: 0.6, y: 0.25, w: 12.1, h: 0.8, fontFace: F, fontSize: 26, bold: true, color: K, margin: 0, valign: "middle" });

function figSlide(n, t, img, iw, ih, text, note, maxW = 12.1, maxH = 4.6) {
  const s = pres.addSlide(); s.background = { color: "FFFFFF" }; title(s, t);
  let w = maxW, h = w * ih / iw; if (h > maxH) { h = maxH; w = h * iw / ih; }
  s.addImage({ path: path.join(FIG, img), x: (13.333 - w) / 2, y: 1.15, w, h });
  s.addText(text, { x: 0.6, y: 1.15 + h + 0.15, w: 12.1, h: 6.85 - (1.15 + h + 0.15), fontFace: F, fontSize: 13.5, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.05 });
  if (note) s.addText(note, { x: 0.6, y: 6.95, w: 11.6, h: 0.35, fontFace: F, fontSize: 9.5, color: K, margin: 0, valign: "middle" });
  num(s, n);
}

// 1. Title
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  s.addShape(pres.shapes.RECTANGLE, { x: 0.8, y: 2.0, w: 0.12, h: 2.3, fill: { color: NAVY }, line: { color: NAVY } });
  s.addText("Supplementary benchmark data for NV-Rep", { x: 1.15, y: 1.95, w: 11.4, h: 1.0, fontFace: F, fontSize: 34, bold: true, color: K, margin: 0, valign: "top" });
  s.addText("Full metrics, per-class and per-subtype results, and compute cost for scVI, scGPT, scFoundation, GenePT and NV-Rep",
    { x: 1.15, y: 3.05, w: 11.0, h: 0.9, fontFace: F, fontSize: 18, color: K, margin: 0, valign: "top" });
  s.addText("Qiong Li   |   October 2026", { x: 1.15, y: 5.0, w: 11.0, h: 0.4, fontFace: F, fontSize: 14, color: GREY, margin: 0 });
}

// 2. At a glance
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" }; title(s, "NV-Rep at a glance");
  const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: NAVY } } });
  const rows = [
    [H("Aspect"), H("NV-Rep result"), H("Figure")],
    ["Subtype classification against foundation models", "Higher than scGPT, scFoundation and GenePT on all 21 task and metric pairs", "S1"],
    ["Subtype classification against scVI", "Close second to scVI (accuracy 0.960 against 0.977 on α MN vs. γ MN, 0.927 against 0.946 on RGC 6 subtypes)", "S1"],
    ["Per-class performance", "Above the three foundation models in 9 of 10 classes, including γ MN (F1 0.95) and the rare RGC subtype C43_AlphaONS (0.90); lower on α SF MN", "S2"],
    ["Vulnerability of held-out subtypes", "Highest of all five methods on every metric (accuracy 0.682 against 0.667 for scVI, AUROC 0.748 against 0.712), with a sixth of scVI's seed-to-seed spread (SD 0.011 against 0.062); most accurate on susceptible subtypes C28_FmidiOFF and C36_Novel", "S1, S3"],
    ["Resilient subtypes C22_M5 and C33_M1", "scVI is more accurate on C33_M1; the two are level on C22_M5", "S3"],
    ["Speed", "1.6 s (RGC) and 5.2 s (MN) on a two-thread CPU once K is chosen, 38 s and 1.7 min including the choice of K; 300 to 700 times faster than scGPT on the same CPU or scFoundation on a T4 GPU", "S4"],
    ["Model size", "0.85 million trainable parameters, against 1.3 million (scVI), 51 million (scGPT) and about 100 million (scFoundation)", "S4"],
  ];
  const body = rows.map((r, i) => i === 0 ? r : r.map((c, j) => ({ text: c, options: { bold: j === 0, color: K, fill: { color: i % 2 ? "FFFFFF" : "F5F5F5" }, align: j === 2 ? "center" : "left" } })));
  s.addTable(body, { x: 0.6, y: 1.2, w: 12.1, colW: [3.3, 7.8, 1.0], fontFace: F, fontSize: 13, valign: "middle",
    border: { type: "solid", pt: 0.75, color: "BBBBBB" }, margin: [0.05, 0.1, 0.05, 0.1], rowH: [0.42, 0.8, 0.5, 0.75, 0.8, 0.45, 0.75, 0.6] });
  num(s, 2);
}

figSlide(3, "S1. All seven metrics for the five methods", "supp_full_metrics.png", 3068, 2057,
  "The order in the main figure holds on every metric. On the three subtype tasks scVI is highest and NV-Rep is a close second, ahead of scGPT, scFoundation and GenePT, with the widest margin on RGC 6 subtypes (kappa 0.909 against 0.599 for scFoundation). " +
  "On held-out RGC subtypes NV-Rep is highest on all seven metrics, and NV-Rep and scVI sit well above the random-embedding line while the three foundation models stay close to it; NV-Rep's accuracy varies less across seeds (SD 0.011 against 0.062 for scVI). Values are in Table S1.",
  "Leak-free. a to c, stratified 80/20 split; d, each subtype held out in turn and pooled. Five seeds, KNN (k = 10, cosine), mean ± SD. NV-Rep's K chosen by nested cross-validation on training cells. Dashed line, 100 random embeddings.", 12.1, 4.35);

figSlide(4, "S2. Per-class F1 on the subtype tasks", "supp_per_class_f1.png", 3571, 1257,
  "NV-Rep has a higher F1 than all three foundation models in 9 of the 10 classes, including γ MN (0.95) and all six RGC subtypes (0.88 to 0.97). It matches scVI on C28_FmidiOFF and C35_Novel and is above it on the rare subtype C43_AlphaONS, which has five test cells per split (0.90 against 0.86). " +
  "The one class where a foundation model does better is α SF MN (NV-Rep 0.31, GenePT 0.38).",
  "Per-class F1 on the test cells of each split, mean of five seeds. n, test cells per class in each split.");

figSlide(5, "S3. Vulnerability of each held-out RGC subtype", "supp_loso_per_subtype.png", 2386, 1158,
  "When a subtype is never seen in training, NV-Rep is the most accurate method on susceptible subtypes C28_FmidiOFF (0.76) and C36_Novel (0.78) and level with scVI on resilient C22_M5 (0.76). " +
  "scVI is more accurate on resilient C33_M1 and C43_AlphaONS and on susceptible C35_Novel. scGPT, scFoundation and GenePT fall below 0.5 on at least four of the six subtypes.",
  "Fraction of the held-out subtype's cells whose vulnerability is called correctly; mean of five seeds.", 10.0, 4.6);

// 6. Compute table
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" }; title(s, "S4. Compute cost and model size");
  const T = require(path.join(__dirname, "..", "table_s2.json"));
  const cols = ["Model", "Parameters", "Pretraining data", "Hardware", "Time, RGC (575 cells)", "Time, MN (3,308 cells)"];
  const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: NAVY }, align: "center" } });
  const body = [cols.map(H)].concat(T.map((r, i) => cols.map((c, j) => ({ text: r[c], options: {
    bold: j === 0 || i === 0, color: K, align: j >= 4 ? "center" : "left", fill: { color: i <= 1 ? "E4EAF3" : (i % 2 ? "FFFFFF" : "F5F5F5") } } }))));
  s.addTable(body, { x: 0.6, y: 1.25, w: 12.1, colW: [1.55, 2.15, 3.0, 1.6, 1.9, 1.9], fontFace: F, fontSize: 12.5, valign: "middle",
    border: { type: "solid", pt: 0.75, color: "BBBBBB" }, margin: [0.06, 0.1, 0.06, 0.1], rowH: [0.6, 0.55, 0.55, 0.55, 0.55, 0.55, 0.55] });
  s.addText("With K already chosen, NV-Rep builds its representation in 1.6 s for 575 RGC cells and 5.2 s for 3,308 MN cells on a two-thread CPU, 20 to 30 times faster than training scVI and 300 to 700 times faster than running scGPT on the same CPU or scFoundation on a T4 GPU. " +
    "Choosing K by nested cross-validation adds 30 extra trainings and brings the total to 38 s and 1.7 min, about the cost of one scVI run. Its trainable head has 0.85 million parameters, the smallest of the trained models here.",
    { x: 0.6, y: 5.55, w: 12.1, h: 1.2, fontFace: F, fontSize: 14, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.05 });
  s.addText("Numbers in parentheses, time relative to NV-Rep with K chosen. NV-Rep stage 1 and GenePT use the public GenePT ada-002 gene vectors, computed once; that step is not timed. NV-Rep and scVI times include training on one split (seed 42; K = 50 for RGC, 100 for MN). scFoundation times are from the Colab run.",
    { x: 0.6, y: 6.75, w: 11.6, h: 0.5, fontFace: F, fontSize: 9.5, color: K, margin: 0, valign: "middle" });
  num(s, 6);
}

pres.writeFile({ fileName: path.join(OUT, "NV-Rep_supplementary.pptx") }).then(f => console.log(f));
