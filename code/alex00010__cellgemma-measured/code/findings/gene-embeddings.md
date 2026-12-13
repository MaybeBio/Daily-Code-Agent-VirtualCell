# Is there biology in each gene's embedding? Yes, and it follows the training data

Measured on 6 Dec 2026, CPU, without loading the model to generate. `probe_embeddings.py`.
Data: `results/probe_embeddings.json`.

## The object nobody has looked at

CellGemma has a **native gene vocabulary**: `TP53`, `SNAP25`, `MAPT` or `APOE` are **a single token**
of the tokeniser's 282,240. Checked. So each gene has its own row of 2,560 numbers in
`model.embed_tokens.weight` (282,240 × 2,560, bf16, on disk).

That is what the model knows about a gene **before reading any prompt**. And it is the only piece
where knowledge of a tissue could live, because stage 2 cannot see the gene
(`findings/decoder-blind-to-the-gene.md`). Of the 90 repos about CellGemma, none has opened this
table: they all run inference.

## The measurement

Mean cosine **within** groups of genes with a known relation, with the embeddings centred (the mean
of the 19,720-gene universe subtracted; uncentred, the shared direction makes everything look like
everything). Null: 2,000 random groups of the same size.

## Result

| group | n | cosine within | percentile | p |
|---|---|---|---|---|
| **interferon** | 10 | **0.1363** | 100 % | 0.0005 |
| **small ribosomal** | 10 | **0.1109** | 100 % | 0.0005 |
| **large ribosomal** | 10 | **0.1055** | 100 % | 0.0005 |
| **globins** | 8 | **0.0633** | 100 % | 0.0005 |
| **collagens** | 8 | **0.0574** | 100 % | 0.0005 |
| HOX | 8 | 0.0400 | 100 % | 0.0010 |
| glutamate receptor | 8 | 0.0395 | 99.9 % | 0.0015 |
| GABA-A subunit | 7 | 0.0381 | 99.9 % | 0.0020 |
| histones | 8 | 0.0364 | 99.9 % | 0.0020 |
| sodium channel | 6 | 0.0239 | 99.5 % | 0.0060 |
| synaptic vesicle | 8 | 0.0209 | 99.8 % | 0.0025 |
| neurofilament | 6 | 0.0198 | 98.4 % | 0.0165 |
| **myelin** | 8 | **0.0139** | 98.5 % | 0.0155 |
| neural (mixed) | 16 | 0.0122 | 99.9 % | 0.0020 |
| neurodegeneration | 16 | 0.0104 | 99.7 % | 0.0040 |

**1. Gene embeddings carry biology.** The positive controls all come out, and the ordering makes
sense: ribosomal genes and globins are families with near-identical sequence and function.

**2. The nervous system is there, but it is the weakest part.** The narrow neural families all pass
the null (p ≤ 0.017). The receptor ones reach the level of HOX and the histones. But they all sit
**2.5 to 3.5 times below** the tight controls.

**3. The gradient follows the training data, not biology.** The strongest group is interferon
(0.136), the response that shows up in every perturbation screen; then the ribosomal ones, which move
in any experiment; then the globins, which are K562. And the weakest of the fifteen is **myelin
(0.0139)**, the most exclusively brain family on the list. The model knows about genes what its
screens taught it.

## What this measurement does NOT say, and how it would be fixed

The cosine mixes what the model learned from the screens with what Gemma already knew from reading
text. **This cannot separate them.** Two ways to separate them, both without a GPU:

1. **Look at whether the gene tokens are new.** If CellGemma added them to Gemma 4 E4B's vocabulary,
   their embedding was learned only in cell training, and then what is measured above is entirely
   attributable to the screens. It needs the base model's `tokenizer.json` (a few MB).
2. **Subtract.** If the tokens were already there, download the base model's embedding table and
   measure the gene-by-gene DIFFERENCE: that isolates exactly what cell training added. It is the
   measurement that would really answer "what did CellGemma learn about each gene", and nobody has
   it.

> Both were settled on 6 Dec: the tokens are new, so there is nothing to subtract
> (`findings/the-embeddings-were-new.md`).

Reproduce: `python -I scripts/probe_embeddings.py`

---

## Appendix, 6 Dec: the orthographic control, and what it changes

The table above was being misread for want of a control: nearly all those families share a prefix
(RPL*, RPS*, HOX*, COL*, HB*, GABR*), so the structure could come from the **name** and not from the
biology. Two new groups separate it:

| group | cosine within |
|---|---|
| cholesterol synthesis (real pathway, **no shared prefix**) | **0.1135** |
| glycolysis (real pathway, no prefix) | **0.0760** |
| proteasome (real pathway, no prefix) | 0.0671 |
| TMEM (same prefix, unrelated function) | 0.0224 |
| ZNF (same prefix, unrelated function) | 0.0113 |

**It is biology, not spelling.** And it survives removing from the embedding all linear information
about how much the gene moves (`findings/the-prior-is-in-the-token.md`, section 6).

That sharpens the conclusion about the nervous system without changing it: the model **can**
represent pathways (cholesterol like the ribosomal genes), so the weakness of myelin (0.0146) and of
the neural group (0.0129) is not a limit of the representation. **It is that it did not learn that
biology**, because it was not in its screens.
