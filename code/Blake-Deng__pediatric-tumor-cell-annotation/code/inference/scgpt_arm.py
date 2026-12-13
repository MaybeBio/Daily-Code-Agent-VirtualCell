from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import torch
from torch import nn
from pipeline_lib import cuda_amp_policy

class Encoder:
    def __init__(self, root, source, data, max_length=1200, device="cuda"):
        sys.path.insert(0, str(source))
        from scgpt.data_collator import DataCollator
        from scgpt.model import TransformerModel
        from scgpt.tokenizer import GeneVocab
        from scgpt.utils import load_pretrained
        from extract_embeddings import align, symbols

        root = Path(root) / "checkpoints/whole-human"
        self.checkpoint = root / "best_model.pt"
        self.device = torch.device(device)
        self.vocab = GeneVocab.from_file(root / "vocab.json")
        for token in ["<pad>", "<cls>", "<eoc>"]:
            if token not in self.vocab:
                self.vocab.append_token(token)
        self.vocab.set_default_index(self.vocab["<pad>"])
        cfg = json.loads((root / "args.json").read_text())
        self.width = cfg["embsize"]
        self.pad_id = self.vocab[cfg["pad_token"]]
        self.pad_value = cfg["pad_value"]
        self.model = TransformerModel(
            ntoken=len(self.vocab), d_model=cfg["embsize"], nhead=cfg["nheads"],
            d_hid=cfg["d_hid"], nlayers=cfg["nlayers"], nlayers_cls=cfg["n_layers_cls"],
            n_cls=1, vocab=self.vocab, dropout=cfg["dropout"], pad_token=cfg["pad_token"],
            pad_value=cfg["pad_value"], do_mvc=True, do_dab=False, use_batch_labels=False,
            domain_spec_batchnorm=False, explicit_zero_prob=False, use_fast_transformer=False,
            fast_transformer_backend="flash", pre_norm=False)
        load_pretrained(self.model, torch.load(self.checkpoint, map_location="cpu", weights_only=True), verbose=False)
        self.model.to(self.device).eval()
        genes = sorted(set(symbols(data)) & set(self.vocab.get_stoi()))
        self.matrix, self.audit = align(data, genes)
        if np.any(np.asarray(self.matrix.sum(1)).ravel() <= 0):
            raise ValueError("scGPT vocabulary alignment produced empty cells")
        self.gene_ids = np.asarray(self.vocab(genes), dtype=np.int64)
        self.cell_ids = data.obs_names.astype(str).to_numpy()
        self.collator = DataCollator(do_padding=True, pad_token_id=self.pad_id,
            pad_value=self.pad_value, do_mlm=False, do_binning=True, max_length=max_length,
            sampling=True, keep_first_n_tokens=1)
        self.audit.update({"max_length": max_length, "value_encoding": "official 51-bin DataCollator",
                           "sampling_seed": "SHA256(cell_id) modulo 2**32; fixed across all arms/seeds"})

    def batch(self, rows):
        # Official binning and sampling are stochastic. Isolate per-cell RNG state
        # so validation is identical across epochs, batches, shards and seeds.
        state_numpy, state_torch = np.random.get_state(), torch.random.get_rng_state()
        genes, expressions = [], []
        try:
            for i in rows:
                seed = int.from_bytes(hashlib.sha256(self.cell_ids[i].encode()).digest()[:4], "little")
                np.random.seed(seed)
                torch.random.default_generator.manual_seed(seed)
                row = self.matrix.getrow(int(i))
                packed = self.collator([{
                    "id": int(i),
                    "genes": torch.from_numpy(np.r_[self.vocab["<cls>"], self.gene_ids[row.indices]]).long(),
                    "expressions": torch.from_numpy(np.r_[self.pad_value, row.data].astype(np.float32)),
                }])
                genes.append(packed["gene"][0]); expressions.append(packed["expr"][0])
        finally:
            np.random.set_state(state_numpy); torch.random.set_rng_state(state_torch)
        ids = nn.utils.rnn.pad_sequence(genes, batch_first=True, padding_value=self.pad_id).to(self.device)
        values = nn.utils.rnn.pad_sequence(expressions, batch_first=True, padding_value=self.pad_value).to(self.device)
        return ids, values

    def encode(self, rows):
        ids, values = self.batch(rows)
        return self.model._encode(ids, values, src_key_padding_mask=ids.eq(self.pad_id))[:, 0, :]

    def unfreeze(self):
        for parameter in self.model.parameters():
            parameter.requires_grad = False
        blocks = list(self.model.transformer_encoder.layers)
        if len(blocks) < 2:
            raise ValueError("scGPT checkpoint has fewer than two transformer blocks")
        self.trainable_blocks = blocks[-2:]
        prefixes = [f"transformer_encoder.layers.{i}." for i in range(len(blocks) - 2, len(blocks))]
        for block in self.trainable_blocks:
            for parameter in block.parameters():
                parameter.requires_grad = True
        return prefixes


def predict(encoder, head, rows, batch_size):
    encoder.model.eval(); head.eval()
    amp_dtype, _, amp_enabled = cuda_amp_policy(encoder.device)
    output = []
    with torch.inference_mode():
        for start in range(0, len(rows), batch_size):
            with torch.autocast(device_type=encoder.device.type, dtype=amp_dtype,
                                enabled=amp_enabled):
                values = encoder.encode(rows[start:start + batch_size])
                output.append(head(values.float()).float().cpu().numpy())
    return np.concatenate(output)
