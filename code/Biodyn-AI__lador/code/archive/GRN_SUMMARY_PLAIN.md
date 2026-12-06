# Can our AI models work out which genes control which? — a plain-language summary

> **Archived.** This is an earlier internal summary, kept for reference. The paper supersedes it. Its numbers were measured under other settings (ground truth, factor panel, negative set) and differ from the paper's. Where the two disagree, use the paper.

## The background, in ordinary words

Every cell in your body has the same genes, but only some of them are switched on at any moment.
That is what makes a liver cell different from a brain cell.

Some genes exist mainly to switch other genes on or off. These are called **transcription factors**,
or **TFs**. A TF is a gene whose job is to control other genes. The genes it controls are called its
**targets**.

The full map of "which TF controls which genes" is called a **gene regulatory network**. Biologists
would very much like to have this map. It would tell them which gene to change to fix a disease.
Nobody has it. Working it out from data is the problem we have been attacking.

We built AI models — the same kind of technology as ChatGPT, but trained on measurements of gene
activity in millions of individual cells instead of on text. These are called **foundation models**.
Ours are named by their size: **314M** and **1.13B** (314 million and 1.13 billion adjustable
numbers inside). The question of this work: can these models tell us which TF controls which genes?

## How we tested them

We asked each method a simple question and scored the answer.

**Question 1 — forward:** "Here is a transcription factor. Which genes does it control?"

**Question 2 — reverse:** "Here is a gene. Which transcription factor controls it?"

We compared our models against:

- **scGPT, Geneformer, MaxToki** — other AI models of the same type, built by other labs. The
  competition.
- **Co-expression** — a very simple, decades-old method. It just checks whether two genes go up and
  down together across cells. No AI at all. This is the honest baseline: if a simple correlation does
  as well as an AI model, the AI model has not earned its keep.
- **Random** — picking genes at random. The floor. Anything must beat this to mean anything.

We scored against two different kinds of "right answer":

- **A curated database** (called **DoRothEA**) — a catalogue of TF-target pairs that scientists have
  written down over decades, mostly from experiments showing a TF physically sticks to a gene.
- **Real experiments** (called **CRISPR knockouts**) — scientists switched off one gene at a time in
  living cells and measured what happened to every other gene. This is the closest thing to ground
  truth, because it is a direct observation rather than a record of what people have published.

## The scores we use, explained

**AUROC** — take one real target and one non-target, and ask whether the method ranks the real one
higher. AUROC is how often it gets that right. **0.5 means coin-flip, useless. 1.0 means perfect.**
Real biology numbers live in the 0.5–0.7 range, so 0.62 is respectable and 0.52 is close to nothing.

**P@20** — ask the method for its top 20 guesses. What fraction are actually correct? P@20 of 0.20
means 4 of your 20 guesses are right. This is what a scientist would actually experience.

**Fold enrichment** — how many times better than random guessing. 3.0× means three times as many
correct answers as you would get by chance.

**Confidence interval** (the numbers in brackets) — the range the true value probably sits in. If two
methods' brackets overlap, we cannot honestly say one is better than the other.

---

## Result 1 — Against the other AI models, ours win clearly

Scores on the curated database (AUROC; higher is better):

| model | score |
|---|---|
| **ours 1.13B** | **0.627** |
| **ours 314M** | **0.613** |
| Geneformer | 0.555 |
| MaxToki | 0.548 |
| scGPT | 0.539 |
| co-expression (simple baseline) | 0.501 |
| random | 0.501 |

Our models beat every competing AI model, and the gap between us and them is bigger than the gap
between all of them put together.

**Why?** Our models have a different internal design. AI models of this type have two kinds of
internal machinery, usually called **attention** and the **feed-forward layer**. Ours has an unusual
feed-forward layer (a "bilinear" one), and that is where the advantage comes from. We know this
because when we read our model's *attention* instead, it scores 0.543 — the same as everyone else.
**So the win comes from the architecture, not from better data or more training.**

## Result 2 — On real CRISPR experiments, ours also win

This is the harder and more meaningful test, because it uses direct measurements rather than a
catalogue of published findings.

| method | RPE1 cells | K562 cells |
|---|---|---|
| "which genes react to anything" (see note) | 0.781 | 0.563 |
| **ours 314M** | **0.574** | 0.517 |
| **ours 1.13B** | 0.563 | **0.519** |
| co-expression | 0.554 | 0.508 |
| scGPT | 0.542 | 0.507 |
| the curated database itself | 0.502 | 0.501 |
| MaxToki | 0.486 | 0.501 |
| random | 0.500 | 0.500 |

Our models come top among all real methods, in both cell types.

Two things in that table deserve attention:

**The curated database scores 0.50 — no better than a coin flip.** The catalogue that scientists have
built over decades barely predicts what actually happens when you switch a gene off. This is a
genuine and somewhat uncomfortable finding about the field, not about our model.

**Note on the top row:** "which genes react to anything" is not a real method. Some genes wobble
whenever anything is disturbed, and others never move. If you simply rank genes by how twitchy they
are, you score well — but you give the same answer for every transcription factor, so it tells you
nothing about *which* TF does what.

## Result 3 — But there is a catch, and it is important

Our models are largely picking up **how popular a gene is**, not which TF specifically controls it.

Some genes appear in the catalogue as targets of very many TFs. Those are the "famous" genes. Our
model tends to nominate famous genes, and famous genes are often correct — so it scores well.

We tested this directly. If you compare each real target against a fake target that is *equally
famous*, so popularity cannot help, every method — ours and everyone else's — drops to about 0.51.
Nearly nothing.

So the honest description is: **the models are good at guessing "which genes are commonly controlled",
and much weaker at "which genes does *this particular* TF control".**

## Result 4 — We checked whether the new predictions are real, and they are not

Our models predict some TF-gene links that are not in any catalogue. If those were real, that would
be a genuine discovery.

We checked them against **ChIP data** — a large public collection of experiments measuring where each
TF physically attaches to DNA. If our new predictions were real, the TF should be found sitting on
those genes.

We compared each new prediction against a carefully matched control gene: same popularity, same
general activity level, just not predicted by the model.

**Result: the model's new predictions were bound 53% of the time. The matched controls were bound 61%
of the time.** The model's novel predictions are, if anything, slightly *worse* than matched controls.

**This means we should not spend money on laboratory validation.** One afternoon using free public
data answered a question that would have cost thousands of dollars and several months at the bench.

---

## What it all adds up to

**The good:**
- Our models beat every competing AI model at reading the curated catalogue, and the advantage comes
  from a specific architectural choice we made.
- Our models are also the best real method at predicting the outcome of actual CRISPR experiments.
- One thing only ours can do: predict the *direction* of a link — which gene is the controller and
  which is controlled. No other model shows this, and we found no prior published work doing it.

**The honest limits:**
- Much of the skill is gene popularity, not true gene-specific control.
- Our lead over scGPT shrinks or disappears if we only use the highest-quality entries in the
  catalogue.
- The accuracy is low in absolute terms — roughly 1 to 4 correct out of 20 guesses.
- The genuinely new predictions did not survive checking against physical binding data.

**In one sentence:** our models are the best available at this task, the advantage traces to a
specific design choice we made, and the task itself is much harder and much less solved than the
field's published numbers suggest.

## What we would do next

1. **Tighten the negative result** — one day, no cost. Re-check the binding comparison with a stricter
   cut-off and cell-type-matched data.
2. **Re-run the remaining competitor models** on the high-quality subset of the catalogue.
3. **Test the direction result** — the one finding unique to us that has not yet been challenged.
4. **Laboratory work — not recommended for now.** If it were ever justified, the right experiment
   measures where TFs physically bind (a method called CUT&RUN) on about five TFs, with matched
   control genes. The intuitive experiment — switching a gene off and seeing what changes — is the
   wrong one here, because we have direct evidence our models do not predict that well.
