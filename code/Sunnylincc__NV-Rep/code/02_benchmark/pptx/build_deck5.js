// Five-slide update of NV-Rep_benchmark_slides.pptx: one title and one conclusion paragraph per slide, current figures.
const pptxgen = require("pptxgenjs");
const path = require("path");
const FIG = process.env.NVREP_FIGS || path.join(__dirname, "..", "slidefigs");
const OUT = process.env.NVREP_OUT || path.join(__dirname, "..", "out");
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.title = "Benchmark performance of NV-Rep"; pres.author = "Feng Tian";
pres.theme = { headFontFace: "Arial", bodyFontFace: "Arial" };
const F = "Arial", K = "000000", GREY = "555555", PURPLE = "7E68B8", NAVY = "4C6C9A";
const title = (s, t) => s.addText(t, { x: 0.6, y: 0.3, w: 12.1, h: 0.75, fontFace: F, fontSize: 24, bold: true, color: K, margin: 0, valign: "middle", isTextBox: true });
const num = (s, n) => s.addText(String(n), { x: 12.4, y: 7.05, w: 0.5, h: 0.3, fontFace: F, fontSize: 10, color: GREY, align: "right", margin: 0, isTextBox: true });
const para = (s, t, o) => s.addText(t, Object.assign({ fontFace: F, fontSize: 15, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.1, isTextBox: true }, o));
const foot = (s, t, o) => s.addText(t, Object.assign({ fontFace: F, fontSize: 10, color: GREY, margin: 0, valign: "top", isTextBox: true }, o));

// 1. Title
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  s.addText("Benchmark performance of NV-Rep for neuronal subtype resolution and vulnerability analysis",
    { x: 0.9, y: 2.0, w: 11.5, h: 1.6, fontFace: F, fontSize: 34, bold: true, color: K, margin: 0, valign: "top", isTextBox: true });
  s.addText("Leak-free comparison with scVI, scGPT, scFoundation and GenePT on mouse motor neurons and retinal ganglion cells",
    { x: 0.9, y: 3.75, w: 11.5, h: 0.8, fontFace: F, fontSize: 18, color: K, margin: 0, valign: "top", isTextBox: true });
  s.addText("Feng Tian", { x: 0.9, y: 4.85, w: 11.5, h: 0.4, fontFace: F, fontSize: 16, bold: true, color: K, margin: 0, isTextBox: true });
  s.addText("Department of Neurology, Beth Israel Deaconess Medical Center, Harvard Medical School, Boston, MA", { x: 0.9, y: 5.25, w: 11.5, h: 0.4, fontFace: F, fontSize: 14, color: GREY, margin: 0, isTextBox: true });
  s.addText("October 2026", { x: 0.9, y: 5.65, w: 11.5, h: 0.4, fontFace: F, fontSize: 14, color: GREY, margin: 0, isTextBox: true });
}

// 2. Benchmark, panel c only
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "NV-Rep ranks second on subtypes and first on held-out vulnerability");
  const IW = 2120, IH = 867, fw = 10.4, fh = fw * IH / IW;
  s.addImage({ path: `${FIG}/panel_fig1c_methods.png`, x: (13.333 - fw) / 2, y: 1.15, w: fw, h: fh });
  para(s, "On the three subtype tasks NV-Rep is a close second to scVI and ahead of scFoundation, scGPT and GenePT, with the largest margin over the foundation models on RGC 6 subtypes (0.93 against 0.69 or less). " +
    "When a whole RGC subtype is held out, NV-Rep predicts its vulnerability best (accuracy 0.68, AUROC 0.75), level with scVI in accuracy and more stable across seeds, while the three foundation models stay near the random-embedding line.",
    { x: 0.6, y: 1.15 + fh + 0.25, w: 12.1, h: 1.3 });
  foot(s, "Accuracy, mean ± SD over five seeds; KNN (k = 10, cosine). Subtype tasks, stratified 80/20 split; vulnerability, each RGC subtype held out in turn. Dashed line, 100 random embeddings.",
    { x: 0.6, y: 6.85, w: 11.6, h: 0.35 });
  num(s, 2);
}

// 2b. Radar and summary table (Fig. panel d)
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "NV-Rep stays close to scVI and leads on vulnerability");
  const IW = 981, IH = 871, fh = 5.4, fw = fh * IW / IH;
  s.addImage({ path: `${FIG}/panel_fig1d_radar.png`, x: 0.5, y: 1.3, w: fw, h: fh });
  const MC = { GenePT: "DCE8EF", scGPT: "B4CFDB", scFoundation: "86B1C4", scVI: "5B8FAD", "NV-Rep": "A895D3" };
  const x0 = 0.5 + fw + 0.45, w0 = 13.333 - x0 - 0.55;
  const LW = { GenePT: 0.74, scGPT: 0.64, scFoundation: 1.14, scVI: 0.48, "NV-Rep": 0.72 }; let xx = x0;
  Object.keys(MC).forEach((m) => {
    s.addShape(pres.shapes.RECTANGLE, { x: xx, y: 1.32, w: 0.28, h: 0.2, fill: { color: MC[m] }, line: { color: "7F8FA0", width: 0.5 } });
    s.addText(m, { x: xx + 0.34, y: 1.25, w: LW[m], h: 0.34, fontFace: F, fontSize: 12, color: K, margin: 0, valign: "middle", isTextBox: true });
    xx += 0.34 + LW[m] + 0.06;
  });
  const T = [["NV-Rep", 0.960, 0.715, 0.927, 0.682], ["scVI", 0.977, 0.755, 0.946, 0.667], ["scFoundation", 0.917, 0.668, 0.687, 0.278],
             ["scGPT", 0.781, 0.531, 0.523, 0.356], ["GenePT", 0.731, 0.467, 0.584, 0.247]];
  const best = [1, 2, 3, 4].map(j => Math.max(...T.map(r => r[j])));
  const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: NAVY }, align: "center" } });
  const body = [["Method", "α/γ MN", "MN 4-class", "RGC subtypes", "RGC vulnerability"].map(H)].concat(T.map((r, i) => r.map((c, j) => ({
    text: j ? c.toFixed(3) : c, options: { bold: j === 0 || (j > 0 && c === best[j - 1]), color: K, align: j ? "center" : "left",
      fill: { color: i === 0 ? "EEE9F7" : (i % 2 ? "F5F5F5" : "FFFFFF") } } }))));
  s.addTable(body, { x: x0, y: 1.8, w: w0, colW: [1.75, 1.0, 1.15, 1.2, 1.35].map(v => v * w0 / 6.45), fontFace: F, fontSize: 12.5, color: K, valign: "middle",
    border: { type: "solid", pt: 0.75, color: "BBBBBB" }, margin: [0.04, 0.08, 0.04, 0.08], rowH: [0.5, 0.38, 0.38, 0.38, 0.38, 0.38] });
  para(s, "The radar covers accuracy, macro F1 and AUROC on all four tasks. NV-Rep's outline nearly overlaps scVI on the subtype axes and reaches past it on the vulnerability axes, while scFoundation, scGPT and GenePT fall inward, most on RGC. " +
    "In accuracy, NV-Rep is within 0.02 to 0.04 of scVI on the three subtype tasks and the highest of the five methods on held-out vulnerability.",
    { x: x0, y: 4.5, w: w0, h: 2.2, fontSize: 14.5 });
  foot(s, "Table, accuracy, mean of five seeds; bold, highest in each column.", { x: x0, y: 6.75, w: w0, h: 0.35 });
  num(s, 3);
}

// 3. Module on other representations, heatmap and three callouts
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "The NV-Rep module improves existing cell representations");
  const stats = [["+31", "accuracy points for GenePT on RGC 6 subtypes"], ["+50", "AUROC points for GenePT on held-out vulnerability"], ["±1", "change for scVI on the two MN tasks"]];
  stats.forEach(([v, l], i) => {
    const x = 0.6 + i * 4.1;
    s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y: 1.2, w: 3.8, h: 1.45, rectRadius: 0.08, fill: { color: "F3F0FA" }, line: { color: "F3F0FA" } });
    s.addText(v, { x: x + 0.2, y: 1.28, w: 3.4, h: 0.75, fontFace: F, fontSize: 40, bold: true, color: PURPLE, margin: 0, valign: "middle", isTextBox: true });
    s.addText(l, { x: x + 0.2, y: 2.03, w: 3.4, h: 0.5, fontFace: F, fontSize: 13, color: K, margin: 0, valign: "top", isTextBox: true });
  });
  const IW = 3156, IH = 519, fw = 12.1, fh = fw * IH / IW;
  s.addImage({ path: `${FIG}/panel_ed1b_heatmap.png`, x: 0.6, y: 2.95, w: fw, h: fh });
  para(s, "Training the same module on top of each representation raised scGPT, scFoundation and GenePT on every task and metric, most on the RGC tasks. " +
    "scVI barely changed on MN and gained 3 to 9 points on RGC, reaching the highest RGC subtype accuracy of all (0.98), so the module works as a plug-in for other representations rather than only inside NV-Rep.",
    { x: 0.6, y: 2.95 + fh + 0.3, w: 12.1, h: 1.4 });
  foot(s, "Change after adding the module, percentage points, mean of five seeds. Module trained on training-cell labels only.", { x: 0.6, y: 6.85, w: 11.6, h: 0.35 });
  num(s, 4);
}

// 4. Compute cost (Extended Data Fig. 1d)
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "NV-Rep builds its representation in seconds");
  const IW = 2985, IH = 643, fw = 12.1, fh = fw * IH / IW;
  s.addImage({ path: `${FIG}/panel_ed1d_compute.png`, x: 0.6, y: 1.3, w: fw, h: fh });
  para(s, "NV-Rep builds its representation in 1.6 s for 575 RGC cells and 5.2 s for 3,308 MN cells on two CPU threads. " +
    "That is 20 to 30 times faster than training scVI and 300 to 700 times faster than running scGPT on the same CPU or scFoundation on a T4 GPU, so the method can be rerun on new datasets or many settings at little cost.",
    { x: 0.6, y: 1.3 + fh + 0.6, w: 12.1, h: 2.0, fontSize: 17 });
  foot(s, "Times on one split (seed 42); scFoundation on an NVIDIA T4 GPU, all others on two CPU threads. NV-Rep at the number of genes per cell chosen for this split. Pretraining of scGPT and scFoundation and the ada-002 gene vectors of NV-Rep and GenePT are one-time steps and are not timed.",
    { x: 0.6, y: 6.75, w: 11.6, h: 0.45 });
  num(s, 5);
}

// 5. Summary
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "Summary");
  const cards = [["0.75", "AUROC for vulnerability of held-out RGC subtypes, best of five methods (slides 2 and 3)"],
                 ["+31", "accuracy points added by the NV-Rep module to GenePT on RGC 6 subtypes (slide 4)"],
                 ["1.6 s", "to build NV-Rep for 575 RGC cells on two CPU threads (slide 5)"]];
  cards.forEach(([v, l], i) => {
    const x = 0.6 + i * 4.1;
    s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y: 1.3, w: 3.8, h: 2.0, rectRadius: 0.08, fill: { color: "F3F0FA" }, line: { color: "F3F0FA" } });
    s.addText(v, { x: x + 0.25, y: 1.42, w: 3.3, h: 0.9, fontFace: F, fontSize: 44, bold: true, color: PURPLE, margin: 0, valign: "middle", isTextBox: true });
    s.addText(l, { x: x + 0.25, y: 2.35, w: 3.3, h: 0.85, fontFace: F, fontSize: 14, color: K, margin: 0, valign: "top", isTextBox: true });
  });
  para(s, "On mouse motor neurons and retinal ganglion cells, NV-Rep resolves neuronal subtypes nearly as well as scVI and better than scGPT, scFoundation and GenePT on every task, and when a whole RGC subtype is held out it predicts that subtype's vulnerability best of the five methods. " +
    "Its contrastive module also improves the other representations, most on the RGC tasks, and NV-Rep builds its representation in seconds on a CPU, hundreds of times faster than the single-cell foundation models.",
    { x: 0.6, y: 3.75, w: 12.1, h: 2.6, fontSize: 16 });
  num(s, 6);
}
pres.writeFile({ fileName: path.join(OUT, "NV-Rep_benchmark_slides.pptx") }).then(f => console.log(f));
