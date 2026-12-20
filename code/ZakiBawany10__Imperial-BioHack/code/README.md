We started from the IBDverse single-cell atlas of the terminal ileum: hundreds of thousands of cells from 343 donors, some healthy and some with Crohn's disease. We focused on two cell types that drive the disease: fibroblasts and macrophages.
For each gene, we scored several independent lines of evidence:


🔬 Atlas signals. How specific the gene is to fibroblasts or macrophages, how much it rises in inflamed tissue, and whether it climbs steadily from healthy to uninflamed to inflamed donors.


🔗 Cell-cell circuits. We searched about 2,500 ligand-receptor pairs for signals that macrophages and monocytes send to fibroblasts (and back) which get stronger in disease. The top hit was OSM → OSMR/IL6ST, a pathway linked to anti-TNF treatment failure.


🤖 AI perturbation, in both directions. We fine-tuned Geneformer, a single-cell foundation model, to tell healthy cells from inflamed ones (AUROC 0.87–0.92 on held-out donors). Then we ran virtual experiments on 427 candidate genes in fibroblasts and macrophages. First we switched each gene off (in-silico knockout) to see whether that moved inflamed cells back towards healthy. Then we switched it on (in-silico overexpression) to see whether that made them more diseased. Comparing the two told us which way to drug a gene. If switching it off helps and switching it on hurts, you block it. If the reverse is true, you activate it. Overexpression also let us test rare genes that too few cells express to knock out. The result made biological sense: switching off OSM in macrophages pushed cells strongly towards healthy, while NFKBIA, a natural brake on NF-κB inflammation, came out as one to activate.


🧬 Human evidence. Crohn's genetics and clinical-trial history from Open Targets.
We rank-normalised each channel to a 0–1 scale, combined them in a weighted sum, and multiplied the result by drugability. Before ranking, we removed technical noise: ribosomal, mitochondrial and non-coding genes, essential genes, and drugs that only showed up as trial co-medications. The final list is ordered by confidence tier: established targets first, then our new nominations. We also checked that the 100 cover the key biology of IBD, including fibrosis, barrier function and bacterial sensing.



