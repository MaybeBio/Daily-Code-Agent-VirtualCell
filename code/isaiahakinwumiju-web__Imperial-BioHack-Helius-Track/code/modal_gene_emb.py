
"""
Experiment v6.4: gene embeddings from Geneformer, in the context of the focus cells.

For each gene we take (a) the model's static input-token embedding and (b) its CONTEXTUAL embedding
(second-to-last layer), averaged over the CD_inflamed and over the Healthy focus cells in which the gene is
in the model's input. These are used locally to propagate genetic evidence to functionally similar genes
("guilt by association in the model's representation") - no list of known drug targets is involved.

  modal run modal_gene_emb.py [--n-cells 3000]   -> out/v6/gene_emb_gf.npz
"""
import modal

app = modal.App("ibd-gene-emb")
vol = modal.Volume.from_name("ibd-isp", create_if_missing=True)
cache = modal.Volume.from_name("ibd-isp-helical-cache", create_if_missing=True)
image = (modal.Image.debian_slim(python_version="3.11").apt_install("git")
         .pip_install("helical", "anndata", "scipy", "pandas", "numpy", "h5py"))
VOLS = {"/vol": vol, "/root/.cache/helical": cache}
MODEL = "gf-12L-104M-i4096"


@app.function(image=image, gpu=["L40S", "A100-40GB", "A100-80GB", "H100"], volumes=VOLS, timeout=3600 * 2)
def run(n_cells: int = 3000):
    import io

    import anndata as ad
    import numpy as np
    import scipy.sparse as sp
    import torch
    from helical.models.geneformer import Geneformer, GeneformerConfig

    base = ad.read_h5ad("/vol/base.h5ad")
    print("obs columns:", list(base.obs.columns), flush=True)
    cond_col = next(c for c in base.obs.columns if base.obs[c].astype(str).isin(["CD_inflamed"]).any())
    cond = base.obs[cond_col].astype(str).values
    print("condition column:", cond_col, dict(zip(*np.unique(cond, return_counts=True))), flush=True)

    m = Geneformer(GeneformerConfig(model_name=MODEL, batch_size=16, device="cuda", nproc=4))
    mp, td = m.tk.gene_mapping_dict, m.tk.gene_token_dict
    ids = base.var["ensembl_id"].astype(str).str.upper()
    mapped = ids.map(lambda x: mp.get(x, x))
    ok = (mapped.isin(set(td.keys())) & ~mapped.duplicated()).values
    symbols = np.asarray(base.var_names[ok]).astype(str)
    tok = np.array([td[e] for e in mapped[ok].values])
    model = m.model
    model.eval()
    dev = next(model.parameters()).device
    static = model.get_input_embeddings().weight.detach().float().cpu().numpy()
    dim = static.shape[1]
    pad = td.get("<pad>", 0)
    print("model", type(model).__name__, "vocab", static.shape, "genes mapped", int(ok.sum()), flush=True)

    rng = np.random.default_rng(0)
    out = {"symbols": symbols, "static": static[tok]}
    for name in ("CD_inflamed", "Healthy"):
        idx = np.where(cond == name)[0]
        idx = np.sort(rng.choice(idx, min(n_cells, len(idx)), replace=False))
        a = ad.AnnData(X=sp.csr_matrix(base.X[idx][:, ok], dtype=np.float32), obs=base.obs.iloc[idx].copy(),
                       var=base.var[ok].copy())
        a.var["ensembl_id"] = mapped[ok].values
        a.obs["n_counts"] = np.asarray(a.X.sum(axis=1)).ravel().astype(np.float32)
        a.obs["total_counts"] = a.obs["n_counts"]
        a.obs_names = [f"c{i}" for i in range(a.n_obs)]
        ds = m.process_data(a, gene_names="ensembl_id")
        sums = torch.zeros(static.shape[0], dim, device=dev)
        cnt = torch.zeros(static.shape[0], device=dev)
        bs = 24
        i = 0
        while i < len(ds):
            rows = ds[i:i + bs]["input_ids"]
            L = max(len(r) for r in rows)
            x = torch.full((len(rows), L), pad, dtype=torch.long)
            for j, r in enumerate(rows):
                x[j, :len(r)] = torch.as_tensor(r)
            x = x.to(dev)
            mask = (x != pad)
            try:
                with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16):
                    h = model(input_ids=x, attention_mask=mask.long(), output_hidden_states=True).hidden_states[-2]
            except torch.OutOfMemoryError:
                torch.cuda.empty_cache()
                bs = max(2, bs // 2)
                print("OOM -> batch", bs, flush=True)
                continue
            flat, hm = x[mask], h[mask].float()
            sums.index_add_(0, flat, hm)
            cnt.index_add_(0, flat, torch.ones_like(flat, dtype=torch.float32))
            i += bs
            if (i // bs) % 20 == 0:
                print(name, i, "/", len(ds), flush=True)
        mean = (sums / cnt.clamp(min=1).unsqueeze(1)).cpu().numpy()
        out[f"ctx_{name}"] = mean[tok].astype(np.float32)
        out[f"n_{name}"] = cnt.cpu().numpy()[tok].astype(np.int32)
    buf = io.BytesIO()
    np.savez_compressed(buf, **out)
    with open("/vol/gene_emb_gf.npz", "wb") as f:
        f.write(buf.getvalue())
    vol.commit()
    cache.commit()
    return buf.getvalue()


@app.local_entrypoint()
def main(n_cells: int = 3000):
    b = run.remote(n_cells)
    open("out/v6/gene_emb_gf.npz", "wb").write(b)
    print("wrote out/v6/gene_emb_gf.npz", len(b) // 1_000_000, "MB")
