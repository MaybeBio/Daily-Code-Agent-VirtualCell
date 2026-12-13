import glob
import os

import numpy as np
import pandas as pd
import scanpy as sc
import streamlit as st
import torch

from ml.utils import get_gene_embeddings
from ml.VirtualCell import VirtualCell


@st.cache_resource
def load_all():
    # Latest checkpoint
    checkpoint = torch.load(max(glob.glob("models/model_*.pth"), key=os.path.getmtime))
    model_config = checkpoint["model_config"]
    model_state_dict = checkpoint["model_state_dict"]
    highly_variable_genes = checkpoint["highly_variable_genes"]
    model = VirtualCell(**model_config)
    model.load_state_dict(model_state_dict)
    model.eval()

    # Data
    data = sc.read_h5ad("data/vcc/adata_Training.h5ad")
    sc.pp.normalize_total(data, target_sum=1e4)
    sc.pp.log1p(data)
    data = data[:, highly_variable_genes]
    X_ctrl = data[data.obs.target_gene == "non-targeting"].X.toarray()
    gene_names = data.var_names.tolist()

    gene_to_emb = get_gene_embeddings("data/embeddings")

    return model, X_ctrl, gene_names, gene_to_emb


st.title("Virtual Cell")

model, X_ctrl, gene_names, gene_to_emb = load_all()

gene = st.selectbox("Perturbation gene", sorted(gene_to_emb.keys()))

# Predict over the average control profile
ctrl = torch.tensor(X_ctrl.mean(0), dtype=torch.float32).unsqueeze(0)
emb = torch.tensor(gene_to_emb[gene], dtype=torch.float32)
emb = emb.unsqueeze(0).expand(ctrl.size(0), -1)

with torch.no_grad():
    pred = model(ctrl, emb).numpy()

ctrl_mean = ctrl.numpy().mean(0)
pred_mean = pred.mean(0)
delta = pred_mean - ctrl_mean

# Top 100 by absolute change
top = np.argsort(np.abs(delta))[::-1][:100]
df = pd.DataFrame({
    "gene": [gene_names[i] for i in top],
    "control": ctrl_mean[top],
    "predicted": pred_mean[top],
    "delta": delta[top],
})

st.dataframe(df, use_container_width=True, hide_index=True)
