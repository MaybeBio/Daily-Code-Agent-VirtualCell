# Voiceover script: Imperial BioHack video (3 minutes)

Goes with `video/BioHack_video_deck.pptx`. About 330 words: roughly 2:30 at a steady pace, leaving ~30 seconds of buffer under the 3:00 limit. Times are cumulative.

---

## Slide 1: Title (0:00–0:12)
Crohn's patients often cycle through drugs that stop working. From 300,000 gut cells across 343 donors, we ranked the hundred genes in fibroblasts and macrophages most worth drugging.

## Slide 2: Pipeline (0:12–0:25)
We pseudobulk by cell type and donor, so we compare people, not cells. Then we filter, score seven evidence channels, weight them, adjust for drugability, and keep the top hundred.

## Slide 3: Seven lines of evidence (0:25–0:37)
Five of those channels are our own analysis: specificity, inflammation, trend, knockout and cell signalling. Crohn's genetics and drug precedence tie every target to patients.

## Slide 4: Geneformer (0:37–0:48)
We fine-tuned Helical's Geneformer to tell healthy from inflamed cells, scoring up to 0.92 on unseen donors. It even places uninflamed Crohn's tissue in between.

## Slide 5: Knockout and overexpression (0:48–1:01)
Then we perturb genes: knockout, overexpression, and overexpression in every cell to reach rare cytokines. If losing a gene makes a cell look healthier, it likely drives disease.

## Slide 6: Cell signalling (1:01–1:11)
Our circuit channel scores how cells talk. The strongest of 108 inflammation-linked pairs is monocyte oncostatin M acting on OSMR in fibroblasts.

## Slide 7: Expression filter (1:11–1:21)
Since Submission 1, we've tightened the expression filter, rescued rare fibrosis genes like FAP, and removed trial co-medications and stress artefacts.

## Slide 8: Tiers (1:21–1:34)
Targets rise when independent evidence agrees: drug-validated targets like ITGA4 first, then Crohn's risk genes like NOD2, then new nominations. That lifted average precision from 0.36 to 0.57.

## Slide 9: Biology coverage (1:34–1:42)
The list covers all seven core IBD themes, from immune-cell trafficking to fibrosis and the epithelial barrier.

## Slide 10: Example target, OSMR (1:42–1:57)
Our example is OSMR. Monocyte oncostatin M drives inflamed fibroblasts through it, and high oncostatin M predicts anti-TNF failure. OSMR is fibroblast-specific with genetic support, though its colitis antibody trial was stopped.

## Slide 11: Safeguards (1:57–2:09)
We build in safeguards: benchmarking sets the model's weight, and direction calls are checked against known drugs. Seven of our targets are in because of the model.

## Slide 12: Results (2:09–2:21)
Submission 1 scored 53.63, third of fourteen, and led the board on hits. Submission 2 keeps that strength and adds the circuit, full perturbation and broader biology.

## Slide 13: Close (2:21–2:30)
A hundred Crohn's targets: forty-five backed by published research, fifty-five new, each with a reason. Thank you.

---

## Recording notes
- **Two voices (optional):** Zaki reads slides 1–3, 7–9 and 12–13; Finn reads slides 4–6 and 10–11 (the model parts).
- **Pronunciation:** OSMR = "O-S-M-R". TYK2 = "tick two". Geneformer = "gene-former".
- **Pace:** the buffer is for slow reading and pauses between slides. If a timed read-through finishes well under 2:30, slow down rather than adding lines.
- **Sub 2 score:** if it's back before recording, add one short sentence to slide 12. There's room in the buffer.
- **To record:** PowerPoint → Slide Show → Record, read straight through, then File → Export → Create a Video.
