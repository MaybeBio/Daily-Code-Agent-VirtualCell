17:46 | local setup + modal installed; GPU work moved to Modal | modal login, GPU hello-world, atlas to volume | none
17:55 | modal login OK | GPU hello-world | Modal needs payment method before GPU (Finn adding)
17:53 | Modal billing confirmed (credits + $50 limit) | GPU hello-world, atlas to volume | none
18:07 | GPU test passed (A10); helical image built; modal_app.py data funcs | atlas to volume, subset, fine-tune script | none
18:30 | atlas on Modal, subset 46k cells, tokenised; fine-tune launched 18:28 (A10G) | epoch metrics, then knockout script | none
18:44 | epoch 1 held-out AUROC fibro 0.79 / macro 0.81 (donor 0.83/0.87) = GO; KO script smoke-tested | epochs 2-4, then knockout | none
19:04 | epoch 2 AUROC fibro 0.81 / macro 0.83 (donor 0.87/0.89) | epochs 3-4, then KO top 500 | none
19:25 | fine-tune done: final AUROC fibro 0.82/0.87, macro 0.81/0.92 (cell/donor); uninflamed in between | knockout top 500 running | none
19:27 | D1: drugability pushed to branch `drugability` (not main) | D3-D7 for Sub 2; KO running | none
19:33 | F1+F2 done: KO 2,500 genes, scores_perturbation.csv + model_report.md pushed; D1-D6 on branch | Zaki decides perturbation weight + drugability adoption | none
19:35 | KO done all 2,500 x 2; scores_perturbation.csv (contract OK) + model_report.md pushed | model layer done; ready for Sub 2 merge | none
19:50 | drugability v2 on branch (11d3fb1): essential rule, Avani flags (artefact mode), proxy eval | Zaki decides Sub 2 adoption | none
23:42 | S1 scores_circuit.csv (CellPhoneDB v5, 106 genes, contract OK) + contracts for circuit/direction | S3 direction file next | none
23:58 | S3 scores_direction.csv (427 x 2) + extended scores_perturbation.csv (5,204), both contract OK; KO/OE concordance at chance | Zaki re-merges | none
00:10 | OSM->OSMR diagnosis: in DB + mapped; zero because macrophage OSM 1.6% < 10% filter; monocytes 15.8% | Zaki picks option a/b/c | none
00:45 | circuit experiments a/b/control: b adds 26 (0 OSM, = loosening, no inflammation enrichment); a adds 26 (2 OSM, 77% inflammatory) | Zaki/Finn pick a/b/c; scores_circuit.csv untouched | none
01:00 | scores_circuit.csv REBUILT with monocyte senders (a): 135 rows/115 genes, OSMR #1, contract OK | Zaki re-merges | none
01:35 | theme lists ref/ibd_themes.csv + src/73_theme_coverage.py; claim: autophagy 1->3, IL-23 4->5 confirmed, trafficking/complement list-dependent; domain check of final 100 (PTGS1/2, GUCY2C/NTSR1/CNR1, ELANE, symbols) | Zaki decides flags | none
01:50 | domain check of genetics-swap proposal: 'not expressed' true only for IL23R/IL10/FUT2; NFKBIA/SMAD3 weak targets; suggest IL23R, IL10, RIPK2, IL7R, GPR35 replacing artefact anchors | Zaki decides | none
11:20 | video deck + voiceover script in video/ | Zaki: Sub 2 score for slide 12; OK video/ folder | none
11:35 | voiceover script trimmed to ~2:30 (330 words) in video/ | none | none
