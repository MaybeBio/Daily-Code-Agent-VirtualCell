# Vendored from https://github.com/snap-stanford/UCE (model.py; get_ESM2_embeddings from evaluate.py),
# reduced to what inference needs. Module / parameter names are unchanged so the published checkpoints load
# with strict=True. The only change to the network definition: the transformer is built with
# batch_first=True and without the nested-tensor fast path (same parameters, [B, L, D] layout), and the
# forward pass lives in uce_wrapper.py (blocks are iterated there so activations can be captured / steered).
#
# MIT License
#
# Copyright (c) 2023 Yanay Rosen, Yusuf Roohani, Jure Leskovec
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
from __future__ import annotations

import math

import torch
from torch import Tensor, nn
from torch.nn import TransformerEncoder, TransformerEncoderLayer

# upstream constants (eval_single_anndata.py argument defaults / evaluate.py)
N_PROTEIN_TOKENS = 143574  # rows of all_tokens.torch: 4 special tokens + protein embeddings of 8 species
N_CHROM_TOKENS = 1895  # species-chromosome tokens appended after the protein rows
N_TOKENS = N_PROTEIN_TOKENS + N_CHROM_TOKENS  # 145469 rows of pe_embedding
PAD_TOKEN_IDX = 0
CHROM_TOKEN_LEFT_IDX = 1  # unused by upstream's sentence builder (the chromosome-specific token opens a block)
CHROM_TOKEN_RIGHT_IDX = 2  # closes every chromosome block
CLS_TOKEN_IDX = 3
CHROM_TOKEN_OFFSET = 143574
PAD_LENGTH = 1536
SAMPLE_SIZE = 1024
N_HEAD = 20


def full_block(in_features, out_features, p_drop=0.1):
    return nn.Sequential(
        nn.Linear(in_features, out_features, bias=True),
        nn.LayerNorm(out_features),
        nn.GELU(),
        nn.Dropout(p=p_drop),
    )


class PositionalEncoding(nn.Module):
    def __init__(self, d_model: int, dropout: float = 0.1, max_len: int = 1536):
        super().__init__()
        self.dropout = nn.Dropout(p=dropout)
        position = torch.arange(max_len).unsqueeze(1)
        div_term = torch.exp(torch.arange(0, d_model, 2) * (-math.log(10000.0) / d_model))
        pe = torch.zeros(max_len, 1, d_model)
        pe[:, 0, 0::2] = torch.sin(position * div_term)
        pe[:, 0, 1::2] = torch.cos(position * div_term)
        self.register_buffer("pe", pe)  # [max_len, 1, d_model], as upstream (it is part of the state dict)


class TransformerModel(nn.Module):
    def __init__(self, token_dim: int, d_model: int, nhead: int, d_hid: int, nlayers: int, output_dim: int,
                 dropout: float = 0.05, n_tokens: int = N_TOKENS):
        super().__init__()
        self.model_type = "Transformer"
        self.pos_encoder = PositionalEncoding(d_model, dropout)
        self.d_model = d_model
        self.encoder = nn.Sequential(nn.Linear(token_dim, d_model), nn.GELU(), nn.LayerNorm(d_model))
        encoder_layers = TransformerEncoderLayer(d_model, nhead, d_hid, dropout, batch_first=True)
        self.transformer_encoder = TransformerEncoder(encoder_layers, nlayers, enable_nested_tensor=False)
        self.dropout = dropout
        self.decoder = nn.Sequential(full_block(d_model, 1024, self.dropout),
                                     full_block(1024, output_dim, self.dropout),
                                     full_block(output_dim, output_dim, self.dropout),
                                     nn.Linear(output_dim, output_dim))
        self.binary_decoder = nn.Sequential(full_block(output_dim + 1280, 2048, self.dropout),
                                            full_block(2048, 512, self.dropout),
                                            full_block(512, 128, self.dropout),
                                            nn.Linear(128, 1))
        self.gene_embedding_layer = nn.Sequential(nn.Linear(token_dim, d_model), nn.GELU(), nn.LayerNorm(d_model))
        # frozen token table (special tokens, ESM-2 protein embeddings, chromosome tokens); the published
        # checkpoints contain it, so it is created empty here and filled by load_state_dict
        self.pe_embedding = nn.Embedding(n_tokens, token_dim)

    def embed_tokens(self, ids: Tensor) -> Tensor:
        """token ids [B, L] -> transformer input [B, L, d_model] (upstream run_eval + TransformerModel.forward:
        table lookup, L2-normalise, Linear-GELU-LayerNorm, * sqrt(d_model), + sinusoidal position)."""
        x = nn.functional.normalize(self.pe_embedding(ids), dim=2)
        x = self.encoder(x) * math.sqrt(self.d_model)
        return x + self.pos_encoder.pe[: ids.shape[1], 0].to(x.dtype)

    def predict(self, cell_embedding, gene_embeddings):  # upstream's binary "is this gene expressed" head
        gene_embeddings = self.gene_embedding_layer(gene_embeddings)
        return self.binary_decoder(torch.hstack((cell_embedding, gene_embeddings)))
