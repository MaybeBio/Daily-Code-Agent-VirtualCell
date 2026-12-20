import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Extended Data Table 1: NV-Rep with five text encoders for the gene vectors. Only the encoder changes.
Gene text = NCBI gene summaries (GenePT); gene list and order = genept_ada_subset_genes.txt.
For each encoder, NV-Rep stage 1 (top-K expressed genes, expression-weighted mean of gene vectors) and stage 2
(supervised contrastive module, training cells only), KNN (k = 10, cosine), five seeds, same splits as the main benchmark.
K in each split is the one chosen by nested cross-validation in the main results (nested_metrics_{ds}.csv / nested_metrics_LOSO.csv),
so every encoder uses the same K per split and the encoder is the only change.
Usage: python embed_compare.py <MN|RGC|LOSO>   writes embcmp_{mode}.csv (LOSO: per-split rows and pooled rows)"""
import sys, os
mode = sys.argv[1]; ds = "RGC" if mode == "LOSO" else mode
sys.argv = ["x", ds, "42"]
W = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(W, "fm_plus_nvrep.py")).read().split("\nseed = (")[0]
exec(src)  # loads data, genept_lib helpers, NV-Rep module, KNN and metrics
import genept_lib
GDIR = f"{UPLOADS}/NV-Rep-baseline/GenePT" if "UPLOADS" in dir() else "/mnt/user-data/uploads/NV-Rep-baseline/GenePT"
ENC = [("text-embedding-ada-002", f"{GDIR}/genept_ada_subset.npy"),
       ("BGE-large-en-v1.5", f"{GDIR}/genevec/genevec_bge-large.npy"),
       ("BioBERT", f"{GDIR}/genevec/genevec_biobert.npy"),
       ("SciBERT", f"{GDIR}/genevec/genevec_scibert.npy"),
       ("PubMedBERT", f"{GDIR}/genevec/genevec_pubmedbert.npy")]
ONLY = os.environ.get("ENCODERS")           # optional comma-separated subset, e.g. ENCODERS=text-embedding-ada-002
if ONLY: ENC = [e for e in ENC if e[0] in ONLY.split(",")]
SEEDS = [42, 123, 456, 789, 1024]
NK = pd.read_csv(os.path.join(W, f"nested_metrics_{mode}.csv")); NK = NK[NK.variant == "+ NV-Rep"]
if mode == "LOSO": KSPLIT = {(int(r.seed), r.split): int(r.K_selected) for r in NK[NK.task == "susceptibility_LOSO_split"].itertuples()}
else: KSPLIT = {(r.task, int(r.seed)): int(r.K_selected) for r in NK.itertuples()}
rows = []
for name, f in ENC:
    if not os.path.exists(f): print("missing", f); continue
    V = np.load(f).astype(np.float32); assert V.shape[0] == genept_lib.GV.shape[0], (name, V.shape)
    genept_lib.GV = V                                   # swap the encoder; gene order is identical
    EMB = {K: (topk_embed(L, genes, k=K), topk_embed(L, genes, k=K, exclude=HK)) for K in sorted(set(KSPLIT.values()))}
    if mode != "LOSO":
        for task, y in lab.items():
            if task == "susceptibility": continue
            for s in SEEDS:
                K = KSPLIT[(task, s)]; E1, E2 = EMB[K]
                tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=s)
                for variant, Z in [("stage 1 only", E1), ("NV-Rep", nvrep_module(E1, E2, y, tr, s))]:
                    p, P, cls = knn(Z, y, tr, te)
                    rows.append(dict(dataset=ds, task=task, encoder=name, variant=variant, seed=s, K=K, dim=V.shape[1], **met(y[te], p), **auc_metrics(y[te], P, cls)))
            print(name, task, flush=True)
    else:
        y = lab["susceptibility"]
        for s in SEEDS:
            pool = {"stage 1 only": [], "NV-Rep": []}
            for held in sorted(np.unique(sub)):
                K = KSPLIT[(s, held)]; E1, E2 = EMB[K]
                te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
                for variant, Z in [("stage 1 only", E1), ("NV-Rep", nvrep_module(E1, E2, y, tr, s))]:
                    p, P, cls = knn(Z, y, tr, te); pool[variant].append((y[te], p, P[:, list(cls).index("Susceptible")]))
                    rows.append(dict(dataset=ds, task="susceptibility_LOSO_split", encoder=name, variant=variant, seed=s, split=held, K=K,
                                     dim=V.shape[1], Accuracy=accuracy_score(y[te], p), n_test=len(te)))
            for v, Lp in pool.items():
                yt = np.concatenate([a for a, _, _ in Lp]); p = np.concatenate([b for _, b, _ in Lp]); ps = np.concatenate([c for _, _, c in Lp])
                pos = (yt == "Susceptible").astype(int)
                rows.append(dict(dataset=ds, task="susceptibility_LOSO", encoder=name, variant=v, seed=s, dim=V.shape[1], **met(yt, p),
                                 AUROC=roc_auc_score(pos, ps), AUPRC=average_precision_score(pos, ps)))
            print(name, "LOSO seed", s, flush=True)
D = pd.DataFrame(rows); D.to_csv(f"embcmp_{mode}.csv", index=False)
D = D[D.task != "susceptibility_LOSO_split"]
print(D.groupby(["task", "encoder", "variant"])[["Accuracy", "Macro_F1", "Kappa", "AUROC"]].mean().round(3))
