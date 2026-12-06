"""Cross-model COSINE comparison on ONE common gene pool: ours / GPL / scGPT / Geneformer / MaxToki.

Cosine needs NO tokenization — it reads the static gene-embedding table directly — so this is the one
probe that can be compared across architectures with zero input-encoding risk. (Attention needs a
forward pass and therefore each model's NATIVE tokenizer; that is a separate, riskier job. Feeding our
tokenization to Geneformer/MaxToki would measure the tokenizer, not the model — the documented C2S
trap where an apparent win was a 0.104 tokenizer artifact.)

Common pool = our 2,193 ENETS2 targets x 44 TFs, restricted to genes whose symbol maps to an Ensembl ID
present in BOTH Geneformer's and MaxToki's 20,275-token vocab (they share it). That keeps 2,182/2,193
targets (99%), 44/44 TFs, 3,160/3,218 positive edges (98%) — the intersection costs almost nothing.

Co-expression and abundance come from the SAME 600 eval cells as everywhere else: they are properties
of the DATA, not of any model, so all models are matched against identical negatives.
Scored under both nulls; 2-D (co-expression + abundance) is the headline.
"""
import os, sys, json, pickle, glob, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc, score, build_sets  # noqa: E402

GF_DIR = "/Volumes/Crucial X6/MacBook/Code/neuro-mechinterp/models/Geneformer"
MT_DIR = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/maxtoki/setup"


def emb_from_safetensors(path, key):
    from safetensors import safe_open
    with safe_open(path, "pt") as f:
        return f.get_tensor(key).float().numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--setup", required=True); ap.add_argument("--npz-glob", required=True)
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--cells", type=int, default=600); ap.add_argument("--out", default="cross_cosine.json")
    args = ap.parse_args()

    setup = json.load(open(args.setup))["setup"]
    pool, tfs, tf2t = setup["pool_syms"], setup["tf_syms"], setup["tf2t_cols"]
    vocab = json.load(open(args.vocab))

    name2id = pickle.load(open(f"{GF_DIR}/geneformer/gene_name_id_dict_gc104M.pkl", "rb"))
    gftok = pickle.load(open(f"{GF_DIR}/geneformer/token_dictionary_gc104M.pkl", "rb"))
    mttok = json.load(open(f"{MT_DIR}/token_dictionary.json"))

    keep = [j for j, s in enumerate(pool)
            if name2id.get(s) in gftok and name2id.get(s) in mttok]
    pool2 = [pool[j] for j in keep]
    tf_keep = [t for t in tfs if name2id.get(t) in gftok and name2id.get(t) in mttok]
    remap = {old: new for new, old in enumerate(keep)}
    tf2t2 = {i: [remap[j] for j in tf2t.get(t, []) if j in remap] for i, t in enumerate(tf_keep)}
    T, P = len(tf_keep), len(pool2)
    print(f"[xm] common pool {P} targets x {T} TFs "
          f"(from {len(pool)}x{len(tfs)}; Geneformer & MaxToki share a 20,275 Ensembl vocab)", flush=True)

    # COEX on the reduced pool, from any existing npz (model-independent), then abundance from the cache
    any_npz = sorted(glob.glob(args.npz_glob))[0]
    COEXfull = np.load(any_npz)["coex"]
    tf_idx = [tfs.index(t) for t in tf_keep]
    COEX = COEXfull[np.ix_(tf_idx, keep)]
    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    idx = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(SEED))[:Nc]
    gidA = data["gid"][idx].numpy(); nA = data["n"][idx].numpy()
    occ = defaultdict(int)
    for i in range(Nc):
        for t in range(int(nA[i])):
            occ[int(gidA[i, t])] += 1
    ABUND = np.log1p(np.array([occ.get(vocab[g], 0) for g in pool2], float))
    valid = np.ones((T, P), bool)
    S1 = build_sets(COEX, valid, tf2t2, T, P, None)
    S2 = build_sets(COEX, valid, tf2t2, T, P, ABUND)
    rng = np.random.default_rng(SEED)
    g1 = score(COEX, S1, rng); g2 = score(COEX, S2, rng)
    a1 = score(np.tile(ABUND, (T, 1)), S1, rng); a2 = score(np.tile(ABUND, (T, 1)), S2, rng)
    print(f"[xm] GATES  coexpr 1-D {g1['auroc']:.4f} -> 2-D {g2['auroc']:.4f} | "
          f"abundance 1-D {a1['auroc']:.4f} (z={a1['z']:+.2f}) -> 2-D {a2['auroc']:.4f} (z={a2['z']:+.2f})",
          flush=True)

    mats = {}
    # --- external models: read the embedding table straight out of safetensors ---
    ext = [("Geneformer-30M(18L)", f"{GF_DIR}/model.safetensors", "bert.embeddings.word_embeddings.weight"),
           ("Geneformer-V2-104M", f"{GF_DIR}/Geneformer-V2-104M/model.safetensors", "bert.embeddings.word_embeddings.weight"),
           ("MaxToki-217M", f"{MT_DIR}/MaxToki-217M-HF/model.safetensors", "model.embed_tokens.weight"),
           ("MaxToki-1B", f"{MT_DIR}/MaxToki-1B-HF/model.safetensors", "model.embed_tokens.weight")]
    for label, path, key in ext:
        if not os.path.exists(path):
            print(f"[xm] SKIP {label}: {path} absent", flush=True); continue
        try:
            E = emb_from_safetensors(path, key)
        except Exception as e:
            print(f"[xm] SKIP {label}: {type(e).__name__} {str(e)[:70]}", flush=True); continue
        tokmap = gftok if "Geneformer" in label else mttok
        En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
        tcols = [tokmap[name2id[s]] for s in pool2]
        mats[label] = np.stack([En[tcols] @ En[tokmap[name2id[t]]] for t in tf_keep])
        print(f"[xm] {label}: emb {E.shape}", flush=True)

    # --- our models / GPL / scGPT: subset the cosine matrices already computed on the full pool ---
    for f in sorted(glob.glob(args.npz_glob)):
        lbl = os.path.basename(f).split("__")[1].replace(".npz", "")
        d = np.load(f)
        if "cosine" not in d:
            continue
        mats[lbl] = d["cosine"][np.ix_(tf_idx, keep)]

    out = {"pool": P, "tfs": T,
           "gates": {"coexpression": {"1d": g1, "2d": g2}, "abundance": {"1d": a1, "2d": a2}}}
    rows = []
    for lbl, S in mats.items():
        r1 = score(S, S1, rng); r2 = score(S, S2, rng)
        out[lbl] = {"1d": r1, "2d": r2}
        rows.append((lbl, r1["auroc"], r1["z"], r2["auroc"], r2["z"]))
    rows.sort(key=lambda r: -r[3])
    print(f"\n{'model':<22}{'cosine 1-D':>20}{'cosine 2-D (strict)':>24}")
    for lbl, a1_, z1_, a2_, z2_ in rows:
        star = " *" if z2_ > 2 else "  "
        print(f"{lbl:<22}{a1_:>10.4f} (z={z1_:+5.2f}){a2_:>12.4f} (z={z2_:+5.2f}){star}", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\n[xm] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
