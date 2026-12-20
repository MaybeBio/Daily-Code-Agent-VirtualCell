const pptxgen = require("pptxgenjs");
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.title = "NV-Rep benchmark";
pres.author = "Qiong Li";
pres.theme = { headFontFace: "Arial", bodyFontFace: "Arial" };
const F = "Arial", K = "000000", NAVY = "4C6C9A", GREY = "555555";
const title = (s, t) => s.addText(t, { x: 0.6, y: 0.3, w: 12.1, h: 0.75, fontFace: F, fontSize: 28, bold: true, color: K, margin: 0, valign: "middle" });
const num = (s, n) => s.addText(String(n), { x: 12.4, y: 7.0, w: 0.5, h: 0.3, fontFace: F, fontSize: 10, color: GREY, align: "right", margin: 0 });

// 1. Title
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  s.addShape(pres.shapes.RECTANGLE, { x: 0.8, y: 1.95, w: 0.12, h: 2.6, fill: { color: NAVY }, line: { color: NAVY } });
  s.addText("Benchmark performance of NV-Rep for neuronal subtype resolution and vulnerability analysis",
    { x: 1.15, y: 1.9, w: 11.4, h: 1.75, fontFace: F, fontSize: 32, bold: true, color: K, margin: 0, valign: "top" });
  s.addText("Leak-free comparison with scVI, scGPT, scFoundation and GenePT on mouse motor neurons and retinal ganglion cells",
    { x: 1.15, y: 3.85, w: 11.0, h: 0.7, fontFace: F, fontSize: 18, color: K, margin: 0, valign: "top" });
  s.addText("Qiong Li   |   October 2026", { x: 1.15, y: 5.2, w: 11.0, h: 0.4, fontFace: F, fontSize: 14, color: GREY, margin: 0 });
}

// 2. Methods
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "How NV-Rep works and how it was benchmarked");
  // pipeline on the left
  const steps = [
    ["Count matrix", "scRNA-seq / snRNA-seq, one row per cell"],
    ["Stage 1, label-free input", "Top K expressed genes per cell, each mapped to its GenePT vector (ada-002 embedding of the NCBI gene description), expression-weighted mean. K is chosen by nested cross-validation on the training cells"],
    ["Stage 2, NV-Rep module", "Projection head (linear, batch norm, ReLU, linear) trained with a supervised contrastive loss on cell-type labels; second view drops housekeeping genes"],
    ["Cell embedding", "128 dimensions, used for KNN classification"],
  ];
  const x0 = 0.6, w = 5.6, h = 1.08, gap = 0.36; let y = 1.35;
  steps.forEach(([hd, tx], i) => {
    const stage2 = i === 2;
    s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x: x0, y, w, h, rectRadius: 0.08, fill: { color: stage2 ? "E4EAF3" : "F3F3F3" }, line: { color: stage2 ? NAVY : "BBBBBB", width: 1 } });
    s.addText([{ text: hd, options: { bold: true, fontSize: 14, breakLine: true } }, { text: tx, options: { fontSize: 12.5 } }],
      { x: x0 + 0.15, y: y + 0.05, w: w - 0.3, h: h - 0.1, fontFace: F, color: K, margin: 0, valign: "middle" });
    if (i < steps.length - 1) s.addShape(pres.shapes.DOWN_ARROW, { x: x0 + w / 2 - 0.15, y: y + h + 0.04, w: 0.3, h: gap - 0.08, fill: { color: "888888" }, line: { color: "888888" } });
    y += h + gap;
  });
  // design on the right
  const blocks = [
    ["Data", "Mouse motor neurons (MN, 3,308 cells), scored as α MN vs. γ MN and as four classes (α FF MN, α FR MN, α SF MN, γ MN). Mouse retinal ganglion cells (RGC, 575 cells), six subtypes, three resilient (C22_M5, C33_M1, C43_AlphaONS) and three susceptible (C28_FmidiOFF, C35_Novel, C36_Novel) after optic nerve crush."],
    ["Comparators", "scVI, retrained for each seed. scGPT and scFoundation, pretrained foundation models used without fine-tuning. GenePT, the same ada-002 gene vectors as NV-Rep but averaged over all genes."],
    ["Evaluation", "Stratified 80/20 split, five seeds, KNN (k = 10, cosine) on every embedding. The NV-Rep module and the choice of K see training cells only. For vulnerability, each RGC subtype is held out in turn and compared with 100 random embeddings. Metrics are accuracy, macro F1 and AUROC."],
  ];
  let yy = 1.35;
  blocks.forEach(([hd, tx]) => {
    s.addText([{ text: hd, options: { bold: true, fontSize: 16, color: NAVY, breakLine: true } }, { text: tx, options: { fontSize: 13.5, color: K } }],
      { x: 6.75, y: yy, w: 6.0, h: 1.75, fontFace: F, margin: 0, valign: "top", paraSpaceAfter: 4, lineSpacingMultiple: 1.05 });
    yy += 1.85;
  });
  num(s, 2);
}

// 3. Learning type of each model
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "Which models use labels");
  const H = (t) => ({ text: t, options: { bold: true, color: "FFFFFF", fill: { color: NAVY } } });
  const rows = [
    [H("Model"), H("Learning type"), H("Labels used here"), H("Evidence")],
    ["scVI", "Unsupervised", "No",
     "Variational autoencoder trained to reconstruct counts (Lopez et al., Nat Methods 2018). Set up here without a label key; the label-aware variant is scANVI."],
    ["scGPT", "Self-supervised pretraining", "No",
     "Pretrained by masked expression prediction; the brain checkpoint used here was trained on 13.2 million brain cells (Cui et al., Nat Methods 2024). Used zero-shot; its supervised fine-tuning step was not run."],
    ["scFoundation", "Self-supervised pretraining", "No",
     "Read-depth-aware masked autoencoder pretrained on about 50 million human cells (Hao et al., Nat Methods 2024). Used zero-shot here (01B-resolution checkpoint)."],
    ["GenePT", "No training on cells", "No",
     "Gene vectors are ada-002 embeddings of NCBI gene descriptions; a cell is their expression-weighted mean (Chen and Zou, bioRxiv 2023)."],
    ["NV-Rep", "Supervised (stage 2)", "Yes",
     "Stage 2 minimises the supervised contrastive loss of Khosla et al. (NeurIPS 2020); the NV-Rep code calls criterion(feats, labels=by), and the README describes supervised contrastive refinement. Stage 1 is label-free."],
  ];
  const body = rows.map((r, i) => i === 0 ? r : r.map((c, j) => ({ text: c, options: {
    bold: j === 0, color: K, fill: { color: i === 5 ? "E4EAF3" : (i % 2 ? "FFFFFF" : "F5F5F5") } } })));
  s.addTable(body, { x: 0.6, y: 1.3, w: 12.1, colW: [1.7, 2.4, 1.6, 6.4], fontFace: F, fontSize: 13, valign: "middle",
    border: { type: "solid", pt: 0.75, color: "BBBBBB" }, margin: [0.06, 0.1, 0.06, 0.1], rowH: [0.45, 0.85, 0.85, 0.85, 0.75, 1.05] });
  s.addText("scVI, scGPT, scFoundation and GenePT never see cell-type labels in this benchmark. NV-Rep uses them in stage 2, which is the supervised contrastive head trained on training cells.",
    { x: 0.6, y: 6.35, w: 12.1, h: 0.6, fontFace: F, fontSize: 14, color: K, margin: 0, valign: "top" });
  num(s, 3);
}

// 4. Results
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  s.addText("Benchmark performance of NV-Rep for neuronal subtype resolution and vulnerability analysis",
    { x: 0.6, y: 0.2, w: 12.1, h: 0.85, fontFace: F, fontSize: 24, bold: true, color: K, margin: 0, valign: "middle" });
  const IW = 3494, IH = 1256, fw = 11.6, fh = fw * IH / IW;
  s.addImage({ path: require("path").join(__dirname, "..", "slidefigs") + "/abc_1_methods_alone_four.png", x: (13.333 - fw) / 2, y: 1.2, w: fw, h: fh });
  s.addText(
    "On the three subtype tasks (a to c), scVI scores highest and NV-Rep a close second, ahead of scFoundation, scGPT and GenePT. " +
    "On RGC 6 subtypes NV-Rep reaches an accuracy of 0.927 against 0.946 for scVI and 0.687 for scFoundation. " +
    "When a whole RGC subtype is held out (d), NV-Rep predicts its vulnerability best (accuracy 0.682, AUROC 0.748), followed by scVI (0.667, 0.712), both well above a random embedding (0.21, 0.13), " +
    "while scGPT, scFoundation and GenePT stay close to random.",
    { x: 0.6, y: 1.2 + fh + 0.1, w: 12.1, h: 1.05, fontFace: F, fontSize: 13, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.05 });
  s.addText("Leak-free. a to c, stratified 80/20 split. d, each subtype held out in turn, pooled. Five seeds, KNN (k = 10, cosine), mean ± SD. NV-Rep's K chosen by nested cross-validation on training cells. Random line, 100 random embeddings.",
    { x: 0.6, y: 7.0, w: 11.6, h: 0.3, fontFace: F, fontSize: 10, color: K, margin: 0, valign: "middle" });
  num(s, 4);
}

// 4b. Each model + NV-Rep module
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "The NV-Rep module improves existing cell embeddings");
  const IW = 3117, IH = 2558, fh = 5.75, fw = fh * IW / IH;
  s.addImage({ path: require("path").join(__dirname, "..", "slidefigs") + "/abc_4ref_models_with_nvrep_four.png", x: 0.5, y: 1.15, w: fw, h: fh });
  s.addText(
    "Adding the NV-Rep module raised accuracy, macro F1 and AUROC for scGPT, scFoundation and GenePT on every task, by up to 31 percentage points on RGC 6 subtypes and up to 50 on vulnerability of held-out subtypes.\n\n" +
    "scVI changed by 1 point or less on MN and gained 3 to 9 points on RGC.\n\n" +
    "NV-Rep itself is shown in each panel as a fixed reference.",
    { x: 0.5 + fw + 0.35, y: 1.3, w: 13.333 - (0.5 + fw + 0.35) - 0.5, h: 4.6, fontFace: F, fontSize: 15, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.05 });
  s.addText("Light bars, model alone; middle bars, model + NV-Rep module; dark blue bars, NV-Rep. Numbers above bars, change after adding the NV-Rep module, in percentage points. Rows 1 to 3, stratified 80/20 split; row 4, each RGC subtype held out in turn and pooled. Five seeds, KNN (k = 10, cosine), mean ± SD. The NV-Rep module is trained on training cells only.",
    { x: 0.5, y: 6.95, w: 12.3, h: 0.45, fontFace: F, fontSize: 9.5, color: K, margin: 0, valign: "middle" });
  num(s, 5);
}

// 5. Next steps
{
  const s = pres.addSlide(); s.background = { color: "FFFFFF" };
  title(s, "Next steps");
  s.addText("The NV-Rep module improves scGPT, scFoundation and GenePT on every task. The next steps report how K is chosen, settle the gene encoder and scale up the vulnerability test.",
    { x: 0.6, y: 1.2, w: 12.1, h: 0.7, fontFace: F, fontSize: 16, color: K, margin: 0, valign: "top" });
  const items = [
    ["1", "Report the choice of K", "K is now chosen by nested cross-validation inside the training cells. Subtype tasks select 50 to 200 genes per cell, while vulnerability of a held-out subtype selects 5 in 25 of 30 splits. Describe this trade-off in the methods and show it in the ablation figure."],
    ["2", "Compare text encoders for the gene vectors", "Rebuild the encoder comparison (Extended Data Table 1) under one pipeline. The same NCBI gene descriptions are embedded with text-embedding-ada-002, text-embedding-3-small, text-embedding-3-large, BioBERT and SciBERT, and only the encoder changes."],
    ["3", "Vulnerability at full scale", "Repeat the held-out subtype test on the full RGC atlas (about 46 subtypes, Tran et al. 2019), with survival after optic nerve crush as a continuous target."],
  ];
  let y = 2.15;
  items.forEach(([n, hd, tx]) => {
    s.addShape(pres.shapes.OVAL, { x: 0.6, y: y + 0.05, w: 0.55, h: 0.55, fill: { color: NAVY }, line: { color: NAVY } });
    s.addText(n, { x: 0.6, y: y + 0.05, w: 0.55, h: 0.55, fontFace: F, fontSize: 18, bold: true, color: "FFFFFF", align: "center", valign: "middle", margin: 0 });
    s.addText([{ text: hd, options: { bold: true, fontSize: 17, breakLine: true } }, { text: tx, options: { fontSize: 15 } }],
      { x: 1.45, y, w: 11.2, h: 1.3, fontFace: F, color: K, margin: 0, valign: "top", lineSpacingMultiple: 1.05 });
    y += 1.5;
  });
  num(s, 6);
}
pres.writeFile({ fileName: (process.env.NVREP_OUT || require("path").join(__dirname, "..", "out")) + "/NV-Rep_benchmark_slides.pptx" }).then(f => console.log(f));
