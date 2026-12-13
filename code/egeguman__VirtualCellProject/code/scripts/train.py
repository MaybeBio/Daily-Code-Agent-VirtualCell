from datetime import date, datetime
from torch.utils.data import DataLoader, Dataset
import scanpy as sc
import numpy as np
import pandas as pd
import torch
import torch.nn as nn


class PerturbationDataset(Dataset):
    def __init__(self, ctrl_expr, perturbation, target_expr, gene_to_embedding):
        self.ctrl_expr = torch.tensor(ctrl_expr, dtype=torch.float32)
        self.perturbation = perturbation
        self.gene_to_embedding = gene_to_embedding
        self.target_expr = torch.tensor(target_expr, dtype=torch.float32)

    def __len__(self):
        return len(self.ctrl_expr)

    def __getitem__(self, idx):

        perturbation = self.perturbation[idx]
        pert_gene = self.perturbation[idx]
        target_exp = self.target_expr[idx]

        pert_emb = torch.tensor(self.gene_to_embedding[perturbation], dtype=torch.float32)
        return ctrl_expr, pert_emb, target_exp

class VirtualCellModel(nn.Module):
    def __init__(self, expr_dim, emb_dim, hidden_dim):
        super(VirtualCellModel, self).__init__()
        self.fc1 = nn.Linear(emb_dim + expr_dim, hidden_dim)
        self.fc2 = nn.Linear(hidden_dim, expr_dim)

    def forward(self, ctrl_expr, pert_emb):
        x = torch.cat((ctrl_expr, pert_emb), dim=1)
        x = torch.relu(self.fc1(x))
        output = self.fc2(x)
        return output

run = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
randomseed = 23
trainvalsplit = 0.8
batch_size = 256


data = sc.read_h5ad("data/adata_Training.h5ad")
sc.pp.normalize_total(data, target_sum=1e4)
sc.pp.log1p(data)

genes = set(data.obs.target_gene) - {"non-targeting"}

train_genes = np.random.choice(list(genes), size=int(len(genes) * trainvalsplit), replace=False)
val_genes = list(genes - set(train_genes))

ctrl_index = data.obs.target_gene == "non-targeting"
train_index = data.obs.target_gene.isin(train_genes)
val_index = data.obs.target_gene.isin(val_genes)


x_ctrl = data[ctrl_index].X.toarray()
y_train = data[train_index].X.toarray()

perturbation_train = data[train_index].obs.target_gene.values

y_val = data[val_index].X.toarray()

perturbation_val = data[val_index].obs.target_gene.values   

del data



train_dataset = PerturbationDataset(x_ctrl, perturbation_train, y_train, gene_to_embedding)
val_dataset = PerturbationDataset(x_ctrl, perturbation_val, y_val, gene_to_embedding)

train_loader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
val_loader = DataLoader(val_dataset, batch_size=batch_size, shuffle=False)

 


expr_dim = x_ctrl.shape[1]
embedding_dim = ...
hidden_dim = 512


model_config = {
    "expr_dim": x_ctrl.shape[1],
    "emb_dim": embedding_dim,
    "hidden_dim": hidden_dim,
}

model = VirtualCellModel(**model_config)

optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)

criterion = torch.nn.L1Loss()

num_epochs = 10

for epoch in range(num_epochs):
    model.train()

    train_loss = 0.0

    for batch_ctrl_expr, batch_perturbation, batch_target_expr in train_loader:
        optimizer.zero_grad()

        predicted_expr = model(batch_ctrl_expr, batch_perturbation)
        loss = criterion(predicted_expr, batch_target_expr)

        train_loss += loss.item() * batch_ctrl_expr.size(0)

        loss.backward()
        optimizer.step()

    train_loss /= len(train_loader.dataset)

    val_loss = 0.0
    model.eval()

    with torch.no_grad():
        for batch_ctrl_expr, batch_perturbation, batch_target_expr in val_loader:
            predicted_expr = model(batch_ctrl_expr, batch_perturbation)
            loss = criterion(predicted_expr, batch_target_expr)

            val_loss += loss.item() * batch_ctrl_expr.size(0)
    val_loss /= len(val_loader.dataset)

    print(f"Epoch [{epoch + 1}/{num_epochs}], Train Loss: {train_loss:.4f}, Val Loss: {val_loss:.4f}")

    #save model checkpoint (both config and weights)

    torch.save({"model_state_dict": model.state_dict(), "model_config": model_config}, f"model_epoch_{run}.pth")


