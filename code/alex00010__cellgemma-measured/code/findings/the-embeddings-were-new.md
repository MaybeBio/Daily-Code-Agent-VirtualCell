# The gene tokens are new, and were not initialised from their name

**Measured on 6 Dec 2026** with `embeddings_were_new.py` (no GPU and **no torch**: it
reads the `embed_tokens` rows out of the safetensors by hand, because BF16 is the top 16 bits of a
float32). Raw output: `findings/the-embeddings-were-new.txt`.

## What this measurement was for

`findings/gene-embeddings.md` noted a limitation: the cosine within gene families mixes what
CellGemma learned from the screens with **what Gemma already knew from reading papers**. The plan to
separate them was to subtract, gene by gene, the base model's embedding table (step 5 of
`RESEARCH-LINE.md`), described at the time as "the most valuable measurement identified so far".
This checks whether that plan can be carried out. **It cannot, and it is not needed either.**

## 1. There is nothing to subtract

The **18,238** genes that are a token of their own **all 18,238 (100 %) appear in `added_tokens`**:
they are not base-model tokens. Their ids run from 1,425 to 281,864, spread out — not in a block at
the end — because CellGemma put them into the `<unusedNN>` slots Gemma reserves. In the base model
those rows do not contain the gene: they contain an unused hole.

So step 5 of `RESEARCH-LINE.md`, as it was written, **is impossible**. Not for lack of means: for
how the vocabulary is built.

## 2. And the text knowledge never got in through the back door

One route was left: it is common practice to initialise a new token with the mean of the embeddings
of the **pieces** of its name (`SN` + `AP` + `25`), which are base tokens. If that were the case,
part of the "biology" would be the name inherited from Gemma. Measured directly over 216 genes that
split into two or more base pieces:

| | cosine |
|---|---|
| gene against the pieces of **its** name | **+0.0044** (median −0.0033) |
| gene against the pieces of **another** gene's name (null) | +0.0052 (median −0.0033) |
| difference | **−0.0008** · its own name wins in **108 of 216** · p = 1 |

**An exact coin flip.** A gene's embedding keeps no trace of how its name is spelled.

**Positive control (it covers the statistic's axis, which is the cosine):** the ribosomal family
gives **+0.1186** with this pipeline, against the 0.105–0.111 published in `probe_embeddings.py`.
The measurement can see similarity when there is some; it is that between a gene and its name there
is none.

## 3. What this does to the earlier conclusion

It strengthens it, considerably. If each gene's 2,560 numbers started from cold and do not copy the
name, then **all** the biology they carry was learned from the perturbation screens: cholesterol
synthesis 0.1135 (a real pathway, with no shared prefix) against ZNF 0.0113 (same prefix, unrelated
function). It is no longer "it might be Gemma, which has read a lot of papers".

And it hardens the neurological reading. That myelin comes out at 0.0139, the weakest of the fifteen
families, is **not** that the texts say little about myelin: it is that **that biology was not in its
screens**.

## The sentence that stands

> **CellGemma's 18,238 gene tokens are new, they occupy slots that are empty in Gemma, and they were
> not initialised from their name (cosine with their own pieces +0.0044 against +0.0052 with another
> gene's: 108 of 216, a coin flip). There is no base table to subtract, and none is needed: the
> biology in those vectors was learned entirely from the perturbation data.**
