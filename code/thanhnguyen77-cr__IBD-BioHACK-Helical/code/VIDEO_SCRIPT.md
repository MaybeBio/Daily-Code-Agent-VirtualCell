# 3-minute demo video — script

Written for a general audience. ~450 words, about 3 minutes at a normal pace.
Timings are cumulative. *Italics* = what's on screen. Say the rest.

---

**0:00–0:25 — The problem**

*Open on `SUBMISSION_top100.csv`, first 15 rows.*

"Inflammatory bowel disease affects millions of people, and most drugs for it work for only some patients. A drug
works by grabbing onto one specific protein in the body. So the question a drug company asks is: which protein
should we aim the next drug at? We were given a list of every gene active in diseased gut tissue and asked to
rank the best hundred candidates."

**0:25–0:55 — The trap in the data**

*Slide: 300,000 cells → 343 patients.*

"The dataset looks huge — three hundred thousand individual cells. But those cells came from only three hundred
and forty-three patients, and each patient gave one sample. If you treat every cell as its own data point, you
get results that look incredibly certain and are simply wrong. So we counted patients, not cells. That one
decision throws away most of the apparent statistical power, and it's the difference between a real answer and a
confident-sounding wrong one."

**0:55–1:30 — Using the AI models**

*Slide: gene switched OFF in diseased cells / switched UP in healthy cells.*

"We used AI models trained on millions of cells, which can predict what happens if you change one gene. We ran
every gene twice: switched it off in diseased cells, and switched it up in healthy ones. A gene only scored if
both directions agreed — switching it off made cells look healthier, *and* switching it up made healthy cells
look sick. We checked that this was necessary by planting decoys: genes that rise in disease but are known to be
passengers, not causes. On a one-direction test, the decoys beat our real candidates. Testing both directions is
what separates a cause from a symptom."

**1:30–2:05 — The bug that mattered most**

*Slide or terminal: the top of the list — TNF, IL23A, IL12B.*

"Our biggest error wasn't in the biology, it was in a definition. We gave top billing to proteins already
targeted by approved drugs — but our check only asked whether a drug was approved *somewhere, for anything*. One
drug approved for hair loss happens to also hit several proteins, and it pushed those above TNF, the single most
successful target in this disease. We rewrote the test to require the drug's official licence to actually mention
inflammatory bowel disease. TNF went straight to number one."

**2:05–2:35 — One target, end to end**

*Slide: one cell type signalling to another.*

"Our showcase is OSMR, at twenty-three. It's switched on in the connective tissue of inflamed gut, it replicates
in two independent patient groups, and its partner protein is produced by immune cells nearby — and predicts
which patients won't respond to today's leading drug. So it catches both halves of a conversation between two
cell types that current medicines miss. A drug against it has already reached mid-stage trials."

**2:35–3:00 — What we'd want checked**

*Back to the repo README.*

"Two things we'll say out loud. The top twenty-five is our own work end to end. Below that we deferred to Open
Targets, a public database of gene–disease links, rather than pretending our data could rank genes it never
measured. And when we tested our own AI step honestly, it was a weak positive, not the slam dunk we'd hoped for.
It's all in the repo, including the numbers that didn't flatter us."

---

## Screens to have open

1. `SUBMISSION_top100.csv` — first 15 rows
2. One slide: **300,000 cells → 343 patients**
3. One slide: gene OFF in diseased / UP in healthy, with the decoy result
4. The top of the list showing TNF, IL23A, IL12B at 1–3
5. `README.md`

## Plain-language swaps used

| don't say | say |
|---|---|
| target | the protein a drug grabs onto |
| knockout / overexpression | switched off / switched up |
| foundation model | AI trained on millions of cells |
| pseudobulk by donor | counted patients, not cells |
| differential expression | genes that change in disease |
| tier 0 / approved-drug target | proteins already hit by approved drugs |

## If you run short

Cut 0:55–1:30 to two sentences — "we used AI to switch each gene off in sick cells and up in healthy ones, and
only counted genes where both directions agreed; our planted decoys proved one direction isn't enough" — and give
the time to the bug story at 1:30, which is the most memorable thing in the submission.
