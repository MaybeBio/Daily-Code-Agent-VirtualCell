"""Short figure labels for each method reading."""
STATIC, CTX, ATTN = "_S", "_C", "_A"
READINGS = (("_ctx", CTX), ("_attn", ATTN))
# The models with more than one reading; only these take the _S tag.
MULTI_READING = {"scGPT", "scFoundation", "Geneformer", "GeneCompass", "RegFormer",
                 "scPRINT"}
LEGEND = {STATIC: "pre-trained (static) embedding",
          CTX: "contextual embedding",
          ATTN: "attention matrix"}


def reading(name):
    """'scGPT_ctx+cos' -> 'scGPT_C+cos', 'scGPT+cos' -> 'scGPT_S+cos'."""
    for suf, tag in READINGS:
        if suf in name:
            return name.replace(suf, tag, 1)
    base, sep, arm = name.partition("+")
    return base + STATIC + sep + arm if base in MULTI_READING else name
