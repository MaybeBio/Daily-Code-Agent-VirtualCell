import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Expression and foundation models, each alone and with the NV-Rep refinement module added.
'+ NV-Rep' = NV-Rep's supervised contrastive projection head (same architecture, loss, optimiser, early stopping),
trained on training cells only, with two views per cell: the full representation and the same representation
recomputed without housekeeping-like genes (detected in >=90% of cells). For scGPT and scFoundation the second view
is feature dropout (p=0.1), because recomputing them per view is too slow on CPU. KNN (k=10, cosine) on every representation.
Usage: python fm_plus_nvrep.py <MN|RGC> <seed|LOSO>"""
import sys, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, torch, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, WORK); from genept_lib import *
import torch.nn as nn, torch.nn.functional as F
from torch.utils.data import TensorDataset, DataLoader, random_split
from sklearn.model_selection import train_test_split
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import accuracy_score, f1_score, cohen_kappa_score, balanced_accuracy_score, roc_auc_score, average_precision_score
from sklearn.preprocessing import label_binarize
import scvi; scvi.settings.verbosity = 30
torch.set_num_threads(2)
ds, arg = sys.argv[1], sys.argv[2]
X, genes, lab, sub = load_counts(ds); L = lognorm(X); n = X.shape[0]
det = np.asarray((X > 0).mean(0)).ravel(); HK = det >= 0.9
var_all = np.asarray(L.power(2).mean(0) - np.square(L.mean(0))).ravel()
HVG = np.argsort(-var_all)[:2000]; HVG_noHK = np.array([g for g in HVG if not HK[g]])

class Head(nn.Module):
    def __init__(s, d): super().__init__(); s.fc1 = nn.Linear(d, 512, bias=False); s.bn1 = nn.BatchNorm1d(512); s.fc2 = nn.Linear(512, 128)
    def forward(s, x): return F.normalize(s.fc2(F.relu(s.bn1(s.fc1(x)))), dim=1)
def supcon(f, lab, t=0.07):
    nv = f.shape[1]; lab = lab.view(-1, 1); m = torch.eq(lab, lab.T).float(); cf = torch.cat(torch.unbind(f, 1), 0)
    lg = cf @ cf.T / t; lg = lg - lg.max(1, keepdim=True)[0].detach(); m = m.repeat(nv, nv)
    lm = torch.ones_like(m) - torch.eye(m.shape[0]); m = m * lm
    lp = lg - torch.log((torch.exp(lg) * lm).sum(1, keepdim=True) + 1e-12)
    return -((m * lp).sum(1) / (m.sum(1) + 1e-12)).mean()
def nvrep_module(A, V, y, tr, seed, dropout_view=False):
    """Train the NV-Rep head on training cells only; return refined embeddings of all cells (view 1)."""
    A = StandardScaler().fit(A[tr]).transform(A).astype(np.float32)
    V = A.copy() if dropout_view else StandardScaler().fit(V[tr]).transform(V).astype(np.float32)
    torch.manual_seed(seed); cls = {c: i for i, c in enumerate(np.unique(y[tr]))}; yi = torch.tensor([cls[c] for c in y[tr]])
    d = TensorDataset(torch.tensor(A[tr]), torch.tensor(V[tr]), yi); nv = int(len(d) * .1)
    a_, b_ = random_split(d, [len(d) - nv, nv], generator=torch.Generator().manual_seed(seed))
    tl = DataLoader(a_, batch_size=256, shuffle=True, drop_last=len(a_) > 256); vl = DataLoader(b_, batch_size=256)
    m = Head(A.shape[1]); opt = torch.optim.Adam(m.parameters(), lr=1e-3, weight_decay=1e-6); best, bad, st = 1e9, 0, None
    aug = (lambda x: F.dropout(x, .1, training=True)) if dropout_view else (lambda x: x)
    for ep in range(50):
        m.train()
        for a, v, b in tl:
            if len(b) < 2: continue
            loss = supcon(torch.stack([m(aug(a)), m(aug(v))], 1), b); opt.zero_grad(); loss.backward(); opt.step()
        m.eval()
        with torch.no_grad(): vls = np.mean([supcon(torch.stack([m(aug(a)), m(aug(v))], 1), b).item() for a, v, b in vl])
        if best - vls > 1e-4: best, bad, st = vls, 0, {k: x.clone() for k, x in m.state_dict().items()}
        else:
            bad += 1
            if bad >= 7: break
    m.load_state_dict(st); m.eval()
    with torch.no_grad(): return m(torch.tensor(A)).numpy()
def scvi_latent(gidx, seed):
    c = X[:, gidx].copy(); c.data = np.round(np.clip(c.data, 0, None))
    scvi.settings.seed = seed; b = ad.AnnData(sp.csr_matrix(c)); scvi.model.SCVI.setup_anndata(b)
    vi = scvi.model.SCVI(b, n_hidden=128, n_latent=128, n_layers=1, dropout_rate=0.1, gene_likelihood="zinb")
    vi.train(max_epochs=400, early_stopping=True, early_stopping_patience=20, accelerator="cpu", enable_progress_bar=False)
    return vi.get_latent_representation()
def knn(Z, y, tr, te):
    k = KNeighborsClassifier(10, metric="cosine").fit(Z[tr], y[tr]); return k.predict(Z[te]), k.predict_proba(Z[te]), k.classes_
def auc_metrics(yt, P, cls):
    """AUROC / AUPRC from KNN vote fractions; macro one-vs-rest for more than two classes."""
    if len(cls) == 2:
        pos = (yt == cls[1]).astype(int); return dict(AUROC=roc_auc_score(pos, P[:, 1]), AUPRC=average_precision_score(pos, P[:, 1]))
    Y = label_binarize(yt, classes=cls)
    return dict(AUROC=roc_auc_score(Y, P, average="macro", multi_class="ovr"), AUPRC=average_precision_score(Y, P, average="macro"))
def met(yt, p): return dict(Accuracy=accuracy_score(yt, p), Weighted_F1=f1_score(yt, p, average="weighted"), Kappa=cohen_kappa_score(yt, p),
                            Macro_F1=f1_score(yt, p, average="macro"), Balanced_acc=balanced_accuracy_score(yt, p))

seed = (int(arg.split("_")[1]) if "_" in arg else 42) if arg.startswith("LOSO") else int(arg)
BASES = []   # (name, kind, view1, view2, dropout_view)
ONLY = os.environ.get("ONLY")
if not ONLY:
    V1, V2 = scvi_latent(HVG, seed), scvi_latent(HVG_noHK, seed)
    BASES.append(("scVI", "Expression model", V1, V2, False))
BASES.append(("scGPT", "Foundation model", np.load(f"{WORK}/scgpt_{ds}_seed{seed}.npy"), None, True))
sf = f"{WORK}/scfoundation_{ds}.npy"
if os.path.exists(sf): BASES.append(("scFoundation", "Foundation model", np.load(sf), None, True))
BASES.append(("GenePT", "Foundation model", genept_w(L, genes), genept_w(L, genes, panel=~HK), False))
BASES.append(("NV-Rep input", "NV-Rep", topk_embed(L, genes), topk_embed(L, genes, exclude=HK), False))
rows = []
def refined(task, y, tr, seed_):
    out = []
    for base, kind, A, B, dv in [b for b in BASES if not ONLY or b[0] == ONLY]:
        out.append((base, kind, "alone", A)); out.append((base, kind, "+ NV-Rep", nvrep_module(A, A if B is None else B, y, tr, seed_, dropout_view=dv)))
    return out
if arg.startswith("LOSO"):
    y = lab["susceptibility"]; pool = {}
    for held in sorted(np.unique(sub)):
        te = np.where(sub == held)[0]; tr = np.where(sub != held)[0]
        for base, kind, variant, Z in refined("susceptibility_LOSO", y, tr, seed):
            p, P, cls = knn(Z, y, tr, te)
            rows.append(dict(dataset=ds, task="susceptibility_LOSO", base=base, kind=kind, variant=variant, split=held, true_label=y[te][0], seed=seed,
                             Accuracy=accuracy_score(y[te], p), n_test=len(te)))
            pool.setdefault((base, kind, variant), []).append((y[te], p, P[:, list(cls).index("Susceptible")]))
    for (base, kind, variant), L_ in pool.items():
        yt = np.concatenate([a for a, _, _ in L_]); p = np.concatenate([b for _, b, _ in L_]); ps = np.concatenate([c for _, _, c in L_])
        pos = (yt == "Susceptible").astype(int)
        rows.append(dict(dataset=ds, task="susceptibility_LOSO_pooled", base=base, kind=kind, variant=variant, seed=seed,
                         Accuracy=accuracy_score(yt, p), Macro_F1=f1_score(yt, p, average="macro"), Balanced_acc=balanced_accuracy_score(yt, p),
                         Weighted_F1=f1_score(yt, p, average="weighted"), Kappa=cohen_kappa_score(yt, p),
                         AUROC=roc_auc_score(pos, ps), AUPRC=average_precision_score(pos, ps)))
else:
    for task, y in lab.items():
        if task == "susceptibility": continue
        tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=seed)
        for base, kind, variant, Z in refined(task, y, tr, seed):
            p, P, cls = knn(Z, y, tr, te)
            rows.append(dict(dataset=ds, task=task, base=base, kind=kind, variant=variant, seed=seed, **met(y[te], p), **auc_metrics(y[te], P, cls)))
OD = WORK + "/fmplus2" + ("_" + ONLY if ONLY else ""); os.makedirs(OD, exist_ok=True)
pd.DataFrame(rows).to_csv(f"{OD}/{ds}_{arg}.csv", index=False)
print(pd.DataFrame(rows).groupby(["task", "base", "variant"])[["Accuracy", "AUROC"]].mean().round(3), flush=True)
