"""Nicheformer embeddings for MERFISH Zhuang-ABCA-4 (expression only, never coordinates).

Run on a GPU (Google Colab T4 is enough). Steps, following the authors' own
MERFISH tokenization notebook and get_embeddings notebook (github.com/theislab/nicheformer):

  1. Map mouse genes to human orthologs (Nicheformer's vocabulary is mostly
     human Ensembl IDs; unmapped mouse genes keep their mouse ID, as the authors do).
  2. Align genes to the model's 20,310-gene order (concat with model.h5ad).
  3. Tokenize: counts -> /cell total * 10,000 -> / MERFISH technology mean ->
     genes ranked by that value -> token sequence. Prepend species, assay and
     modality tokens.
  4. Transformer forward pass; mean of gene-token outputs (last layer) = 512-d embedding.
  5. Save <Model>_Zhuang-ABCA-4.npy + _obs.npy for spatialbench.

Usage:
  python nicheformer_embed.py --h5ad merfish_Zhuang-ABCA-4.h5ad \
      --ckpt nicheformer.ckpt --repo nicheformer --out embeddings/ [--orthologs orthologs.csv]
  --test-random-model runs a tiny random model on 300 cells (pipeline check only).
"""
import argparse, io, time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--ckpt")
ap.add_argument("--repo", default="nicheformer", help="path to the cloned nicheformer repo")
ap.add_argument("--out", default="emb")
ap.add_argument("--orthologs", help="CSV mouse_id,human_id; fetched from Ensembl BioMart if absent")
ap.add_argument("--dataset", default="Zhuang-ABCA-4")
ap.add_argument("--modality", type=int, default=4, help="4 = spatial, 3 = dissociated (metadata token only)")
ap.add_argument("--species", default="mouse", choices=["mouse", "human"])
ap.add_argument("--assay", default="merfish", choices=["merfish", "xenium", "cosmx"])
ap.add_argument("--gene-id-col", default=None, help="human data: var column holding Ensembl IDs (default: auto)")
ap.add_argument("--batch-size", type=int, default=64)
ap.add_argument("--max-seq-len", type=int, default=1500)
ap.add_argument("--layer", type=int, default=-1)
ap.add_argument("--test-random-model", action="store_true")
args = ap.parse_args()

REPO = Path(args.repo)
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
SPECIES_MOUSE, ASSAY_MERFISH = 6, 7       # token ids from the authors' dictionaries
SPECIES_TOK = {"mouse": 6, "human": 5}[args.species]
ASSAY_TOK = {"merfish": 7, "cosmx": 8, "xenium": 9}[args.assay]


def fetch_human_symbols() -> pd.Series:
    """Human gene symbol -> Ensembl ID from Ensembl BioMart (needs internet; works on Colab)."""
    import requests
    q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
         'formatter="CSV" header="1" uniqueRows="1"><Dataset name="hsapiens_gene_ensembl" interface="default">'
         '<Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/></Dataset></Query>')
    r = requests.get("https://www.ensembl.org/biomart/martservice", params={"query": q}, timeout=600)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text)).dropna(); df.columns = ["ens", "sym"]
    df = df[df.ens.str.match(r"^ENSG\d+$")]
    return df.drop_duplicates("sym").set_index("sym")["ens"]


def fetch_orthologs() -> pd.DataFrame:
    """Mouse -> human one-to-one orthologs from Ensembl BioMart (needs internet)."""
    import requests
    q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
         'formatter="CSV" header="1" uniqueRows="1"><Dataset name="mmusculus_gene_ensembl" interface="default">'
         '<Attribute name="ensembl_gene_id"/><Attribute name="hsapiens_homolog_ensembl_gene"/>'
         '<Attribute name="hsapiens_homolog_orthology_type"/></Dataset></Query>')
    r = requests.get("https://www.ensembl.org/biomart/martservice", params={"query": q}, timeout=600)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    df.columns = ["mouse_id", "human_id", "type"]
    return df


# ---------- 1. load expression (raw counts) ----------
a = ad.read_h5ad(args.h5ad)
if args.test_random_model:
    a = a[np.random.default_rng(0).choice(a.n_obs, 300, replace=False)].copy()
if args.species == "human":
    # human panel (Xenium / CosMx): genes are already in Nicheformer's language, no orthologs needed
    cols = [args.gene_id_col] if args.gene_id_col else [c for c in a.var.columns] + ["__index__"]
    ens = None
    for c in cols:
        v = (a.var_names if c == "__index__" else a.var[c]).astype(str).to_numpy()
        if np.mean([x.startswith("ENSG") for x in v]) > 0.5:
            ens = v; print(f"Ensembl IDs taken from var[{c!r}]"); break
    if ens is None:                                    # only symbols: look them up
        sym2ens = fetch_human_symbols()
        ens = np.array([sym2ens.get(g, g) for g in a.var_names.astype(str)])
        print(f"symbols mapped to Ensembl: {np.mean([x.startswith('ENSG') for x in ens]):.1%}")
    new_ids = ens
else:
    # var index of the prepared file is the gene symbol; mouse Ensembl IDs are in var['gene_identifier']
    if "gene_identifier" in a.var:
        ens = a.var["gene_identifier"].astype(str).to_numpy()
    else:
        raise SystemExit("var['gene_identifier'] missing: re-run prep_merfish.py (v0.2.1+)")

    # ---------- 2. orthologs + align to the model's gene order ----------
    if args.orthologs and Path(args.orthologs).exists():
        orth = pd.read_csv(args.orthologs)
    else:
        orth = fetch_orthologs()
        if args.orthologs:
            orth.to_csv(args.orthologs, index=False)
    orth = orth.dropna(subset=["human_id"])
    print(f"ortholog table: {len(orth):,} rows")
    if "type" in orth:
        orth = orth[orth["type"] == "ortholog_one2one"]
    m2h = orth.drop_duplicates("mouse_id").set_index("mouse_id")["human_id"]
    new_ids = np.array([m2h.get(g, g) for g in ens])     # unmapped: keep the mouse ID

model_ref = ad.read_h5ad(REPO / "data/model_means/model.h5ad")
vocab = pd.Index(model_ref.var_names)
keep = ~pd.Series(new_ids).duplicated().to_numpy() & np.isin(new_ids, vocab)
n_human = int(np.sum([i.startswith("ENSG") for i in new_ids[keep]]))
print(f"genes: {len(ens)} in panel, {keep.sum()} in Nicheformer vocabulary "
      f"({n_human} via human orthologs, {keep.sum()-n_human} as mouse IDs); "
      f"{len(ens)-keep.sum()} dropped")

# sparse re-indexing of columns into the 20,310-gene order (no dense 162k x 20k matrix)
X = sp.csr_matrix(a.layers["counts"] if "counts" in a.layers else a.X)[:, np.flatnonzero(keep)].tocoo()
col = vocab.get_indexer(new_ids[keep])[X.col]
Xv = sp.csr_matrix((X.data, (X.row, col)), shape=(a.n_obs, len(vocab)), dtype=np.float32)

# ---------- 3. technology mean, as in the authors' MERFISH notebook ----------
tm = np.nan_to_num(np.load(REPO / f"data/model_means/{args.assay}_mean_script.npy"))
tm = np.where((tm % 1) >= 0.5, np.ceil(tm), np.floor(tm))
tm = np.where(tm == 0, 1, tm).astype(np.float64)

obs = pd.DataFrame({"modality": args.modality, "specie": SPECIES_TOK, "assay": ASSAY_TOK,
                    "nicheformer_split": "train"}, index=a.obs_names.astype(str))
adv = ad.AnnData(Xv, obs=obs, var=pd.DataFrame(index=vocab))

from nicheformer.data import NicheformerDataset
from nicheformer.models import Nicheformer
import torch
from torch.utils.data import DataLoader

ds = NicheformerDataset(adv, tm, split="train", max_seq_len=args.max_seq_len, aux_tokens=30,
                        chunk_size=2000, metadata_fields={"obs": ["modality", "specie", "assay"]})
n_tok = (ds.tokens > 0).sum(1)
print(f"tokens per cell: median {np.median(n_tok):.0f}, min {n_tok.min()}, max {n_tok.max()}")
dl = DataLoader(ds, batch_size=args.batch_size, shuffle=False, num_workers=2)

# ---------- 4. model ----------
if args.test_random_model:
    model = Nicheformer(dim_model=64, nheads=4, dim_feedforward=128, nlayers=2, dropout=0.0,
                        batch_first=True, masking_p=0.15, n_tokens=len(vocab) + 30, context_length=args.max_seq_len,
                        lr=1e-4, warmup=1, batch_size=8, max_epochs=1, specie=True, assay=True, modality=True)
else:
    try:
        model = Nicheformer.load_from_checkpoint(checkpoint_path=args.ckpt, strict=False, map_location="cpu")
    except Exception as e:  # torch >= 2.6 refuses pickled hparams unless weights_only=False
        print("retrying checkpoint load with weights_only=False:", type(e).__name__)
        model = Nicheformer.load_from_checkpoint(checkpoint_path=args.ckpt, strict=False,
                                                 map_location="cpu", weights_only=False)
dev = "cuda" if torch.cuda.is_available() else "cpu"
model = model.to(dev).eval()
print("model hparams:", {k: model.hparams.get(k) for k in
      ["dim_model", "nlayers", "context_length", "specie", "assay", "modality"]})

t = time.time(); embs = []
with torch.no_grad(), torch.autocast(device_type=dev, dtype=torch.float16, enabled=(dev == "cuda")):
    for i, batch in enumerate(dl):
        batch = {k: v.to(dev) for k, v in batch.items()}
        embs.append(model.get_embeddings(batch=batch, layer=args.layer).float().cpu().numpy())
        if i % 200 == 0:
            print(f"{(i+1)*args.batch_size:,} cells, {time.time()-t:.0f}s", flush=True)
Z = np.concatenate(embs).astype(np.float32)
assert Z.shape[0] == a.n_obs and np.isfinite(Z).all()

# ---------- 5. save ----------
name = "Nicheformer-random-TEST" if args.test_random_model else "Nicheformer"
np.save(OUT / f"{name}_{args.dataset}.npy", Z)
np.save(OUT / f"{name}_{args.dataset}_obs.npy", a.obs_names.to_numpy().astype(str))
print(f"saved {Z.shape} to {OUT}/{name}_{args.dataset}.npy in {time.time()-t:.0f}s")
