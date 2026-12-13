#!/usr/bin/env python
"""Can the base model be subtracted from the gene embeddings? NO, and this is the measurement that closes it.

THE QUESTION
-----------
`findings/gene-embeddings.md` says that the gene embeddings carry biology. The limit that
was left noted was: the cosine mixes what CellGemma learned from the screens with what Gemma
already knew from READING PAPERS, and the plan was to subtract the base model's table gene by gene (step 5 of
RESEARCH-LINE.md). This measurement checks whether that plan makes sense.

FACT 1 (06/12, 12:30): THE GENE TOKENS ARE NEW
----------------------------------------------------
The vocabulary has 282,240 tokens and 20,279 declared as `added_tokens`. All the genes
fall above the limit of the base vocabulary: BCL11A 262,408, PLP1 266,575, SNAP25 267,746,
GATA1 271,631, HBG1 277,065, ATXN2 277,357, APOE 278,038, TP53 278,352. In the base model THOSE
ROWS DO NOT EXIST. There is nothing to subtract: step 5 of RESEARCH-LINE.md, as it was written, is
impossible. (And not for lack of data: because of how the vocabulary is built.)

FACT 2: WHAT IF THEY WERE INITIALIZED WITH THE NAME?
----------------------------------------------
One route remains by which text knowledge could have come in: it is common practice to
initialize a new token with the mean of the embeddings of the PIECES of its name, which are
base tokens ("SN"+"AP"+"25"). If so, part of the "biology" would be the name inherited from
Gemma. This measures it directly:

    cosine(gene embedding, mean of the base pieces of ITS name)
  against
    cosine(gene embedding, mean of the base pieces of ANOTHER gene's name)   <- null

POSITIVE CONTROL (covers the axis of the statistic, which is the cosine): reproduce the 0.105 of the
ribosomal family measured in probe_embeddings.py. If the pipeline does not bring it out, the rest is not valid.

Usage:  python -I scripts/embeddings_were_new.py
"""
import json, os, random, struct, sys
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
MODELO = "model"
SEMILLA = 20261206

RIBOSOMAL = ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPL9", "RPL10", "RPL11", "RPL13"]

tk = json.load(open(os.path.join(MODELO, "tokenizer.json"), encoding="utf-8"))
VOC = tk["model"]["vocab"]
ANADIDOS = {a["id"] for a in tk.get("added_tokens", [])}
# CAUTION (corrected at 12:40): the gene tokens are NOT in a block at the end of the vocabulary.
# They are spread from 203,355 (TPR) to 282,239, because CellGemma put them in the
# <unusedNN> slots that Gemma reserves. So "base token" is not "id below X" but
# "not listed in added_tokens". My first attempt used min(added)=0 (that is where <pad>, <eos>... are) and
# gave 100 % new genes by construction: it measured nothing.
print(f"vocab {len(VOC)} · {len(ANADIDOS)} added tokens (from {min(ANADIDOS)} to {max(ANADIDOS)})")

md = json.load(open(os.path.join(MODELO, "decoders/k562/mean_delta_global.json"), encoding="utf-8"))
GEN = {g.upper(): VOC[g.upper()] for g in md if g.upper() in VOC}
nuevos = sum(1 for i in GEN.values() if i in ANADIDOS)
print(f"{len(GEN)} genes are a token of their own · {nuevos} ({100*nuevos/len(GEN):.1f} %) appear in "
      f"added_tokens, that is, they are NOT tokens of the base model")
print(f"   gene ids: from {min(GEN.values())} to {max(GEN.values())}")
print()

# --- base pieces of the name, longest first (approximation to BPE, enough here)
BASEVOC = {k: v for k, v in VOC.items() if v not in ANADIDOS}


def piezas(nombre):
    out, resto, primero = [], nombre, True
    while resto:
        for L in range(len(resto), 0, -1):
            cand = ("\u2581" if primero else "") + resto[:L]
            if cand in BASEVOC:
                out.append(BASEVOC[cand]); resto = resto[L:]; primero = False; break
            cand = resto[:L]
            if not primero and cand in BASEVOC:
                out.append(BASEVOC[cand]); resto = resto[L:]; break
        else:
            return None            # some letter is not a base token: we drop the gene
    return out


PESOS = os.path.join(MODELO, "model-00001-of-00003.safetensors")


def filas(ids):
    """Reads individual rows of embed_tokens WITHOUT torch or safetensors.

    This machine no longer has torch (06/12), and safetensors-numpy cannot read BF16. The safetensors
    format is simple: 8 bytes with the header size, the JSON header, and the data.
    And BF16 is THE HIGH 16 BITS of a float32, so converting is shifting 16 bits. With that
    the measurement is reproduced with plain numpy.
    """
    with open(PESOS, "rb") as f:
        n = struct.unpack("<Q", f.read(8))[0]
        cab = json.loads(f.read(n))
        t = cab["model.embed_tokens.weight"]
        assert t["dtype"] == "BF16" and t["shape"][1] == 2560, t
        base = 8 + n + t["data_offsets"][0]
        ancho = t["shape"][1] * 2
        out = {}
        for i in sorted(ids):
            f.seek(base + i * ancho)
            u = np.frombuffer(f.read(ancho), dtype="<u2").astype(np.uint32) << 16
            out[i] = u.view(np.float32).copy()
    return out


rnd = random.Random(SEMILLA)
muestra = rnd.sample(sorted(GEN), 220)
trozos = {g: piezas(g) for g in muestra}
trozos = {g: p for g, p in trozos.items() if p and len(p) >= 2}
fondo = rnd.sample(sorted(GEN), 400)
print(f"{len(trozos)} of the 220 sample genes split into >= 2 base pieces")

ids = set(GEN[g] for g in trozos) | {i for p in trozos.values() for i in p} \
      | {GEN[g] for g in fondo} | {GEN[g] for g in RIBOSOMAL if g in GEN}
print(f"leyendo {len(ids)} filas de embed_tokens (282.240 x 2.560, bf16 en disco)...")
E = filas(sorted(ids))
centro = np.mean([E[GEN[g]] for g in fondo], axis=0)


def uni(v):
    v = v - centro
    n = np.linalg.norm(v)
    return v / n if n else v


# --- POSITIVE CONTROL: the ribosomal family has to give ~0.105
rib = [uni(E[GEN[g]]) for g in RIBOSOMAL if g in GEN]
cr = [float(rib[i] @ rib[j]) for i in range(len(rib)) for j in range(i + 1, len(rib))]
fon = [uni(E[GEN[g]]) for g in fondo[:200]]
cf = [float(fon[i] @ fon[j]) for i in range(0, 120, 2) for j in range(i + 1, 121, 7)]
print(f"\nPOSITIVE CONTROL | mean cosine within the ribosomal family: {np.mean(cr):.4f}"
      f"   (random background {np.mean(cf):+.4f})")
print("   probe_embeddings.py gave 0.105-0.111. If this matches, the pipeline measures right.")

# --- LA MEDIDA
gs = sorted(trozos)
nom = {g: uni(np.mean([E[i] for i in trozos[g]], axis=0)) for g in gs}
pro = {g: uni(E[GEN[g]]) for g in gs}
propio = [float(pro[g] @ nom[g]) for g in gs]
otros = gs[1:] + gs[:1]
ajeno = [float(pro[g] @ nom[o]) for g, o in zip(gs, otros)]

d = np.array(propio) - np.array(ajeno)
mas = int((d > 0).sum()); n = len(d)
import math
p = min(1.0, 2 * sum(math.exp(math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                              - n * math.log(2)) for k in range(0, min(mas, n - mas) + 1)))
print(f"\nLA MEDIDA · {n} genes")
print(f"   cosine with the pieces of ITS OWN name {np.mean(propio):+.4f}  "
      f"(median {np.median(propio):+.4f})")
print(f"   cosine with the pieces of ANOTHER name {np.mean(ajeno):+.4f}  "
      f"(median {np.median(ajeno):+.4f})   <- null")
print(f"   difference {np.mean(d):+.4f} | its own name wins in {mas} of {n} | p = {p:.3g}")
print(f"\nFor comparison: within the ribosomal family the cosine is {np.mean(cr):+.4f}.")
