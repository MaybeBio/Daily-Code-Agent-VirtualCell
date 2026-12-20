import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Figure inputs for the train-only scVI baseline (scvi_trainonly.py).
For the three subtype tasks and five seeds, writes the test-cell predictions of scVI alone (Fig. 1c, per-cell-type
accuracy). For the seed 42 split (RGC 6 subtypes, MN 4 classes), writes UMAP coordinates of the test cells for scVI
alone (Fig. 1e) and scVI + NV-Rep module (Extended Data Fig. 1c). Accuracies are checked against scvi_trainonly/.
Usage: python scvi_trainonly_figinputs.py <MN|RGC>
Writes scvi_trainonly_fig/{ds}_pred.csv, umap_{ds}_scvi.csv, umap_plus_{ds}_scvi.csv"""
import sys, os
ds = sys.argv[1]
_src = open(os.path.join(WORK, "scvi_trainonly.py")).read().split("\nseed = int(")[0]
sys.argv = ["x", ds, "42"]; exec(_src)
import umap
OD = os.path.join(WORK, "scvi_trainonly_fig"); os.makedirs(OD, exist_ok=True)
tasks = ["subtype"] if ds == "RGC" else ["binary", "4class"]; utask = "subtype" if ds == "RGC" else "4class"
pred, um, ump = [], [], []
for task in tasks:
    y = lab[task]
    for seed in [42, 123, 456, 789, 1024]:
        tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
        A, B = scvi_pair(tr, seed)
        p, _, _ = knn(A, y, tr, te)
        ref = pd.read_csv(os.path.join(WORK, "scvi_trainonly", f"{ds}_{seed}.csv"))
        r = ref[(ref.task == task) & (ref.variant == "alone")].Accuracy.iloc[0]; acc = float((p == y[te]).mean())
        print(task, seed, "acc", round(acc, 4), "saved", round(r, 4), flush=True); assert abs(acc - r) < 1e-9, "scVI not reproduced"
        pred += [dict(dataset=ds, task=task, seed=seed, cell=int(i), method="scVI", y_true=t, y_pred=q) for i, t, q in zip(te, y[te], p)]
        if seed == 42 and task == utask:
            Z = nvrep_module(A, B, y, tr, seed); pz, _, _ = knn(Z, y, tr, te)
            for variant, M, pp in [("alone", A, p), ("+ NV-Rep module", Z, pz)]:
                u = umap.UMAP(n_neighbors=15, min_dist=.3, metric="cosine", random_state=0).fit_transform(M[te])
                d = [dict(method="scVI", variant=variant, cell=int(i), x=a, y=b, true=t, pred=q) for i, (a, b), t, q in zip(te, u, y[te], pp)]
                ump += d
                if variant == "alone": um += [{k: v for k, v in r_.items() if k != "variant"} for r_ in d]
            print("module seed 42", round(float((pz == y[te]).mean()), 4), flush=True)
pd.DataFrame(pred).to_csv(f"{OD}/{ds}_pred.csv", index=False)
pd.DataFrame(um).to_csv(f"{OD}/umap_{ds}_scvi.csv", index=False); pd.DataFrame(ump).to_csv(f"{OD}/umap_plus_{ds}_scvi.csv", index=False)
print("done", flush=True)
