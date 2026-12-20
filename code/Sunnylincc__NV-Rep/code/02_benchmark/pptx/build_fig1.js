const pptxgen = require("pptxgenjs");
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.title = "Overview and benchmark performance of NV-Rep";
pres.author = "Qiong Li";
pres.theme = { headFontFace: "Arial", bodyFontFace: "Arial" };
const s = pres.addSlide();
s.background = { color: "FFFFFF" };
s.addText("Benchmark performance of NV-Rep for neuronal subtype resolution and vulnerability analysis", {
  x: 0.6, y: 0.2, w: 12.1, h: 0.85, fontFace: "Arial", fontSize: 24, bold: true, color: "000000", margin: 0, valign: "middle",
});
const IW = 3494, IH = 1256; const fw = 11.6, fh = fw * IH / IW;
s.addImage({ path: require("path").join(__dirname, "..", "slidefigs") + "/abc_1_methods_alone_four.png", x: (13.333 - fw) / 2, y: 1.2, w: fw, h: fh });
s.addText(
  "On the three subtype tasks (a to c), scVI scores highest and NV-Rep a close second, ahead of scFoundation, scGPT and GenePT. " +
  "On RGC 6 subtypes NV-Rep reaches an accuracy of 0.927 against 0.946 for scVI and 0.687 for scFoundation. " +
  "When a whole RGC subtype is held out (d), NV-Rep predicts its vulnerability best (accuracy 0.682, AUROC 0.748), followed by scVI (0.667, 0.712), both well above a random embedding (0.21, 0.13), " +
  "while scGPT, scFoundation and GenePT stay close to random.",
  { x: 0.6, y: 1.2 + fh + 0.1, w: 12.1, h: 1.05, fontFace: "Arial", fontSize: 13, color: "000000", margin: 0, valign: "top", lineSpacingMultiple: 1.05 }
);
s.addText(
  "Leak-free. a to c, stratified 80/20 split. d, each subtype held out in turn, pooled. Five seeds, KNN (k = 10, cosine), mean ± SD. NV-Rep's K chosen by nested cross-validation on training cells. Random line, 100 random embeddings.",
  { x: 0.6, y: 7.0, w: 12.1, h: 0.3, fontFace: "Arial", fontSize: 10, color: "000000", margin: 0, valign: "middle" }
);
pres.writeFile({ fileName: (process.env.NVREP_OUT || require("path").join(__dirname, "..", "out")) + "/NV-Rep_five_methods.pptx" }).then(f => console.log(f));
