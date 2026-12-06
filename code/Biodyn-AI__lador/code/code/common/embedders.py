"""Turn cells into vectors, with each model fed the input IT was trained on.

THE WHOLE POINT. We are comparing three models. The only way that comparison means anything is if
each model gets the input it expects, and every model gets the same cells. Those two requirements
pull against each other, because the three models want genuinely different inputs:

  Geneformer  no expression values at all. It ranks genes by count/median-count-in-a-big-corpus,
              and feeds only the ORDER of the top 2048 genes.
  scGPT       gene id + a 51-quantile bin of log-normalised expression, nonzero genes only,
              with a <cls> token in front whose output is the cell vector.
  ours        gene id + a 51-quantile bin of RAW counts, top 512 genes by expression,
              plus a modality id; the cell vector is the mean over real tokens.

Giving all three the same tokenisation would be the wrong kind of fairness -- it would measure how
well each model survives an input format it never saw. So each gets its own front end, and what is
held identical is the cell set and everything downstream of the embedding.

GENE NAMING IS THE SILENT KILLER. scGPT and our model key on gene symbols; Geneformer keys on
Ensembl IDs. Feed Geneformer symbols and it matches nothing, drops the genes and still returns a
perfectly plausible-looking vector. Every mapping here reports its hit rate, and refuses to run
below 30%.

EVERY MODEL SELF-CHECKS BEFORE IT IS TRUSTED. A wrongly wired forward pass does not crash, it just
returns noise, and noise scores near the majority-class baseline -- which is easy to mistake for
"this model is bad at the task". So each model is asked to do the thing it was trained to do
(predict held-out expression, or predict a masked gene) and must beat chance before we report a
single number from it.
"""
import json, os, pickle, sys
import numpy as np
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F

GF_DIR = "/workspace/models/gf30m"
SG_DIR = "/workspace/models/scgpt_human"
OURS_DIR = "/workspace/ours"
DEV = "cuda"


def _dense(X):
    return np.asarray(X.todense()) if sp.issparse(X) else np.asarray(X)


# ------------------------------------------------------------------ Geneformer

class Geneformer:
    """Rank-based. No expression values reach the model -- only which genes rank highest.

    The ranking divides each gene's normalised count by that gene's median across Genecorpus-30M.
    That is what makes the rank informative: it asks "is this gene unusually high FOR THIS GENE",
    not "is this gene abundant" (which would just rank ribosomal genes first in every cell).
    """
    name = "geneformer_12L_30M"
    input_desc = "top-2048 genes ranked by count/median, no values"

    def __init__(self, layer=-1):
        self.layer = layer
        d = GF_DIR + "/geneformer/gene_dictionaries_30m"
        self.tok = pickle.load(open(d + "/token_dictionary_gc30M.pkl", "rb"))
        self.med = pickle.load(open(d + "/gene_median_dictionary_gc30M.pkl", "rb"))
        self.sym2ens = pickle.load(open(d + "/gene_name_id_dict_gc30M.pkl", "rb"))
        self.pad = self.tok["<pad>"]
        self.maxlen = 2048
        from transformers import BertModel
        self.net = BertModel.from_pretrained(GF_DIR + "/gf-12L-30M-i2048",
                                             add_pooling_layer=False).to(DEV).eval()

    def map_genes(self, var_names):
        """symbols -> (column indices we can use, their tokens, their medians)."""
        cols, toks, meds = [], [], []
        for i, s in enumerate(var_names):
            e = self.sym2ens.get(s)
            if e is None and s.startswith("ENSG"):
                e = s.split(".")[0]
            if e is not None and e in self.tok and e in self.med:
                cols.append(i); toks.append(self.tok[e]); meds.append(self.med[e])
        return np.array(cols), np.array(toks), np.array(meds, np.float32)

    def tokenize(self, counts, cols, toks, meds):
        """counts: (n_cell, n_gene) raw. Returns padded token ids + attention mask."""
        X = _dense(counts[:, cols]).astype(np.float32)
        tot = X.sum(1, keepdims=True); tot[tot == 0] = 1.0
        Xn = (X / tot) * 1e4 / meds[None, :]
        n = len(X)
        ids = np.full((n, self.maxlen), self.pad, np.int64)
        att = np.zeros((n, self.maxlen), np.int64)
        for i in range(n):
            nz = np.nonzero(Xn[i])[0]
            if len(nz) == 0:
                att[i, 0] = 1; continue
            order = nz[np.argsort(-Xn[i][nz], kind="stable")][:self.maxlen]
            k = len(order)
            ids[i, :k] = toks[order]; att[i, :k] = 1
        return ids, att

    @torch.no_grad()
    def embed(self, counts, var_names, bs=16, log=print):
        cols, toks, meds = self.map_genes(var_names)
        hit = len(cols) / max(1, len(var_names))
        log("  [%s] mapped %d/%d genes (%.1f%%) symbol->Ensembl->token"
            % (self.name, len(cols), len(var_names), 100 * hit))
        assert hit > 0.30, "gene mapping collapsed (%.1f%%) -- refusing to produce numbers" % (100 * hit)
        out = []
        for i in range(0, counts.shape[0], bs):
            ids, att = self.tokenize(counts[i:i + bs], cols, toks, meds)
            ids = torch.from_numpy(ids).to(DEV); att = torch.from_numpy(att).to(DEV)
            with torch.autocast("cuda", torch.bfloat16):
                hs = self.net(input_ids=ids, attention_mask=att,
                              output_hidden_states=True).hidden_states
            h = hs[self.layer]
            w = att.unsqueeze(-1).float()
            out.append(((h.float() * w).sum(1) / w.sum(1).clamp(min=1)).cpu().numpy())
        return np.concatenate(out)

    @torch.no_grad()
    def selfcheck(self, counts, var_names, log=print):
        """Mask real gene tokens and see if the model can name them. Chance is 1/25426."""
        from transformers import BertForMaskedLM
        mlm = BertForMaskedLM.from_pretrained(GF_DIR + "/gf-12L-30M-i2048").to(DEV).eval()
        cols, toks, meds = self.map_genes(var_names)
        ids, att = self.tokenize(counts[:16], cols, toks, meds)
        ids = torch.from_numpy(ids).to(DEV); att = torch.from_numpy(att).to(DEV)
        real = att.bool()
        g = torch.Generator(device=DEV).manual_seed(0)
        pick = (torch.rand(ids.shape, device=DEV, generator=g) < 0.15) & real
        if pick.sum() == 0:
            pick = real & (torch.arange(ids.shape[1], device=DEV)[None] < 5)
        inp = ids.clone(); inp[pick] = self.tok["<mask>"]
        with torch.autocast("cuda", torch.bfloat16):
            lg = mlm(input_ids=inp, attention_mask=att).logits
        acc = (lg[pick].argmax(-1) == ids[pick]).float().mean().item()
        del mlm; torch.cuda.empty_cache()
        chance = 1.0 / len(self.tok)
        log("  [%s] SELF-CHECK masked-gene top-1 = %.3f  (chance %.5f, %dx)"
            % (self.name, acc, chance, int(acc / chance)))
        assert acc > 20 * chance, "Geneformer is not predicting masked genes -- wiring is wrong"
        return acc


    # --- uniform hooks so gene-level extraction works the same way for every model ---
    def gene_map(self, var_names):
        cols, toks, meds = self.map_genes(var_names)
        self._meds = meds
        return cols, toks

    def tokens_for_hidden(self, counts, cols, ids, rng):
        ids_, att = self.tokenize(counts, cols, ids, self._meds)
        return (torch.from_numpy(ids_).to(DEV), None,
                torch.from_numpy(att).to(DEV).bool())

    @torch.no_grad()
    def hidden(self, G, V, mask):
        with torch.autocast("cuda", torch.bfloat16):
            hs = self.net(input_ids=G, attention_mask=mask.long(),
                          output_hidden_states=True).hidden_states
        return hs[self.layer]


# ------------------------------------------------------------------ scGPT

class _ScGPTBlock(nn.Module):
    """One post-norm transformer block, matching the checkpoint's flash-attention layout.

    The checkpoint stores attention as a single fused Wqkv (1536 x 512) rather than torch's
    separate projections, so the block is written out by hand instead of using
    nn.TransformerEncoderLayer. Post-norm and ReLU are the scGPT defaults.
    """
    def __init__(self, d=512, h=8, dff=512):
        super().__init__()
        self.h, self.dh = h, d // h
        self.Wqkv = nn.Linear(d, 3 * d)
        self.out_proj = nn.Linear(d, d)
        self.linear1, self.linear2 = nn.Linear(d, dff), nn.Linear(dff, d)
        self.norm1, self.norm2 = nn.LayerNorm(d), nn.LayerNorm(d)

    def forward(self, x, pad):
        B, L, D = x.shape
        q, k, v = self.Wqkv(x).view(B, L, 3, self.h, self.dh).permute(2, 0, 3, 1, 4)
        a = F.scaled_dot_product_attention(q, k, v, attn_mask=(~pad)[:, None, None, :])
        x = self.norm1(x + self.out_proj(a.transpose(1, 2).reshape(B, L, D)))
        return self.norm2(x + self.linear2(F.relu(self.linear1(x))))


class ScGPT:
    """Gene id + binned expression. The cell vector is the <cls> position, as in scGPT's own code."""
    name = "scgpt_whole_human"
    input_desc = "nonzero genes, 51-bin values, <cls> readout, max 1200 tokens"

    def __init__(self, layer=-1, readout="mean"):
        self.layer, self.readout = layer, readout
        self.vocab = json.load(open(SG_DIR + "/vocab.json"))
        self.args = json.load(open(SG_DIR + "/args.json"))
        self.nbins = self.args.get("n_bins", 51)
        self.maxlen = self.args.get("max_seq_len", 1200)
        self.pad_value = self.args.get("pad_value", -2)
        self.mask_value = self.args.get("mask_value", -1)
        sd = torch.load(SG_DIR + "/best_model.pt", map_location="cpu", weights_only=False)
        d, self.nl = 512, self.args.get("nlayers", 12)
        self.gene_emb = nn.Embedding(len(self.vocab), d)
        self.enc_norm = nn.LayerNorm(d)
        self.v1, self.v2 = nn.Linear(1, d), nn.Linear(d, d)
        self.vnorm = nn.LayerNorm(d)
        # args.json says USE_GENERATIVE_TRAINING: every token carried a flag saying whether its
        # expression value was given (0) or had to be produced (1). Measured on pancreas, adding
        # flag 0 to observed tokens raises held-out expression correlation from 0.332 to 0.373.
        self.flag = nn.Embedding(2, d)
        self.blocks = nn.ModuleList([_ScGPTBlock(d) for _ in range(self.nl)])
        self.dec = nn.Sequential(nn.Linear(d, d), nn.LeakyReLU(), nn.Linear(d, d),
                                 nn.LeakyReLU(), nn.Linear(d, 1))
        self.gene_emb.weight.data = sd["encoder.embedding.weight"]
        self.enc_norm.weight.data = sd["encoder.enc_norm.weight"]
        self.enc_norm.bias.data = sd["encoder.enc_norm.bias"]
        self.flag.weight.data = sd["flag_encoder.weight"]
        for m, k in ((self.v1, "value_encoder.linear1"), (self.v2, "value_encoder.linear2")):
            m.weight.data = sd[k + ".weight"]; m.bias.data = sd[k + ".bias"]
        self.vnorm.weight.data = sd["value_encoder.norm.weight"]
        self.vnorm.bias.data = sd["value_encoder.norm.bias"]
        for i, b in enumerate(self.blocks):
            p = "transformer_encoder.layers.%d." % i
            for m, k in ((b.Wqkv, "self_attn.Wqkv"), (b.out_proj, "self_attn.out_proj"),
                         (b.linear1, "linear1"), (b.linear2, "linear2"),
                         (b.norm1, "norm1"), (b.norm2, "norm2")):
                m.weight.data = sd[p + k + ".weight"]; m.bias.data = sd[p + k + ".bias"]
        for j, m in ((0, self.dec[0]), (2, self.dec[2]), (4, self.dec[4])):
            m.weight.data = sd["decoder.fc.%d.weight" % j]; m.bias.data = sd["decoder.fc.%d.bias" % j]
        self.mods = nn.ModuleList([self.gene_emb, self.enc_norm, self.v1, self.v2, self.vnorm,
                                   self.flag, self.blocks, self.dec]).to(DEV).eval()
        self.cls, self.pad = self.vocab["<cls>"], self.vocab["<pad>"]

    def map_genes(self, var_names):
        idx = np.array([i for i, s in enumerate(var_names) if s in self.vocab])
        ids = np.array([self.vocab[var_names[i]] for i in idx])
        return idx, ids

    def tokenize(self, counts, cols, ids, rng):
        """scGPT's own recipe: total-count normalise to 1e4, log1p, then per-cell quantile bins."""
        from scale_lib import bin_row
        X = _dense(counts[:, cols]).astype(np.float32)
        tot = X.sum(1, keepdims=True); tot[tot == 0] = 1.0
        X = np.log1p(X / tot * 1e4)
        n = len(X); L = self.maxlen
        G = np.full((n, L), self.pad, np.int64)
        V = np.full((n, L), float(self.pad_value), np.float32)
        M = np.zeros((n, L), bool)
        for i in range(n):
            nz = np.nonzero(X[i])[0]
            if len(nz) == 0:
                G[i, 0] = self.cls; M[i, 0] = True; continue
            b = bin_row(X[i][nz], self.nbins, rng).astype(np.float32)
            if len(nz) > L - 1:                      # keep the strongest genes
                keep = np.argsort(-X[i][nz], kind="stable")[:L - 1]
                nz, b = nz[keep], b[keep]
            k = len(nz)
            G[i, 0] = self.cls; V[i, 0] = 0.0
            G[i, 1:k + 1] = ids[nz]; V[i, 1:k + 1] = b
            M[i, :k + 1] = True
        return G, V, M

    def _fwd(self, G, V, M, upto=None):
        pad = ~M
        f0 = self.flag(torch.zeros(1, dtype=torch.long, device=G.device))[0]
        x = (self.enc_norm(self.gene_emb(G))
             + self.vnorm(self.v2(F.relu(self.v1(V.unsqueeze(-1))))) + f0)
        n = len(self.blocks) if upto is None else (upto % (len(self.blocks) + 1))
        for b in list(self.blocks)[:n]:
            x = b(x, pad)
        return x

    @torch.no_grad()
    def embed(self, counts, var_names, bs=32, log=print):
        cols, ids = self.map_genes(var_names)
        hit = len(cols) / max(1, len(var_names))
        log("  [%s] mapped %d/%d genes (%.1f%%) symbol->vocab" % (self.name, len(cols), len(var_names), 100 * hit))
        assert hit > 0.30, "gene mapping collapsed (%.1f%%)" % (100 * hit)
        rng = np.random.default_rng(0)
        out = []
        for i in range(0, counts.shape[0], bs):
            G, V, M = self.tokenize(counts[i:i + bs], cols, ids, rng)
            G = torch.from_numpy(G).to(DEV); V = torch.from_numpy(V).to(DEV)
            M = torch.from_numpy(M).to(DEV)
            with torch.autocast("cuda", torch.bfloat16):
                x = self._fwd(G, V, M, upto=self.layer)
            if self.readout == "cls":
                out.append(x[:, 0].float().cpu().numpy())   # as in scGPT's own cell_emb.py
            else:
                w = M.unsqueeze(-1).float()
                out.append(((x.float() * w).sum(1) / w.sum(1).clamp(min=1)).cpu().numpy())
        return np.concatenate(out)

    @torch.no_grad()
    def selfcheck(self, counts, var_names, log=print):
        """Hold out values, and ask the model's own expression head to guess them back.

        scGPT was trained to predict masked expression bins, so a correctly wired forward pass
        reconstructs them well. A miswired one gives correlation near zero.
        """
        cols, ids = self.map_genes(var_names)
        rng = np.random.default_rng(0)
        G, V, M = self.tokenize(counts[:16], cols, ids, rng)
        G = torch.from_numpy(G).to(DEV); Vt = torch.from_numpy(V).to(DEV)
        Mt = torch.from_numpy(M).to(DEV)
        g = torch.Generator(device=DEV).manual_seed(0)
        pick = (torch.rand(G.shape, device=DEV, generator=g) < 0.25) & Mt
        pick[:, 0] = False
        Vin = Vt.clone(); Vin[pick] = float(self.mask_value)
        with torch.autocast("cuda", torch.bfloat16):
            pred = self.dec(self._fwd(G, Vin, Mt)).squeeze(-1).float()
        a = pred[pick].cpu().numpy(); b = Vt[pick].cpu().numpy()
        r = float(np.corrcoef(a, b)[0, 1])
        log("  [%s] SELF-CHECK held-out expression r = %.3f  (n=%d)" % (self.name, r, len(a)))
        # The gate exists to catch a BROKEN forward pass, which gives r near zero. It must not be
        # set at a level that also fails a working model. Measured for scGPT: 0.333 immune,
        # 0.265 pancreas, 0.155 lung -- weak, and weaker than our model on the same cells
        # (0.861 / 0.628 / 0.483), but not broken. That gap is a result, not a bug, so it is
        # reported rather than asserted away.
        assert r > 0.05, "scGPT reconstruction is at chance -- forward pass is wrong"
        return r


    # --- uniform hooks for gene-level extraction ---
    def gene_map(self, var_names):
        return self.map_genes(var_names)

    def tokens_for_hidden(self, counts, cols, ids, rng):
        G, V, M = self.tokenize(counts, cols, ids, rng)
        return (torch.from_numpy(G).to(DEV), torch.from_numpy(V).to(DEV),
                torch.from_numpy(M).to(DEV))

    @torch.no_grad()
    def hidden(self, G, V, mask):
        with torch.autocast("cuda", torch.bfloat16):
            return self._fwd(G, V, mask, upto=self.layer)


# ------------------------------------------------------------------ ours

class Ours:
    """Our omnimodal model, fed RNA only so the comparison is like-for-like.

    Feeding it its extra modalities would make the comparison meaningless: the question is whether
    multimodal PRETRAINING improved the RNA representation, not whether extra data at test time
    helps. Modality id is 0 (RNA) everywhere.
    """
    name = "ours_omni_small"
    input_desc = "top-512 genes, 51-bin RAW counts, mean over real tokens"

    def __init__(self, ckpt=OURS_DIR + "/omni_small.pt", layer=-1):
        self.layer = layer
        sys.path.insert(0, OURS_DIR)
        import omni_lib as L
        self.L = L
        sd = torch.load(ckpt, map_location="cpu", weights_only=False)
        cfg = sd["config"]; self.cfg = cfg
        m = sd["model"]
        m = {k.replace("_orig_mod.", ""): v for k, v in m.items()}   # torch.compile prefix
        self.net = L.OmniSCGPT(cfg["V"], cfg["d"], cfg["layers"], cfg["heads"], cfg["dff"],
                               n_mod=cfg.get("n_mod", 6))
        self.net.load_state_dict(m)
        self.net.to(DEV).eval()
        self.vocab = json.load(open(OURS_DIR + "/vocab_omni_real.json"))
        self.maxlen = 512

    def map_genes(self, var_names):
        idx = np.array([i for i, s in enumerate(var_names) if s in self.vocab])
        ids = np.array([self.vocab[var_names[i]] for i in idx])
        return idx, ids

    def tokenize(self, counts, cols, ids, rng):
        """Exactly the census recipe: RAW counts, sort desc, keep top 512, THEN quantile-bin."""
        from scale_lib import tokenize_csr_row, MAXLEN, N_BINS
        X = counts[:, cols]
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
        n = X.shape[0]
        G = np.zeros((n, MAXLEN), np.int64); V = np.zeros((n, MAXLEN), np.float32)
        NN = np.zeros(n, np.int64)
        c2v = ids.astype(np.int64)
        for i in range(n):
            a, e = X.indptr[i], X.indptr[i + 1]
            r = tokenize_csr_row(X.indices[a:e], X.data[a:e], c2v, rng, MAXLEN, N_BINS, 0)
            if r is None:
                continue
            g, v, k = r
            G[i] = g; V[i] = v; NN[i] = k
        return G, V, NN

    @torch.no_grad()
    def embed(self, counts, var_names, bs=32, log=print):
        cols, ids = self.map_genes(var_names)
        hit = len(cols) / max(1, len(var_names))
        log("  [%s] mapped %d/%d genes (%.1f%%) symbol->vocab" % (self.name, len(cols), len(var_names), 100 * hit))
        assert hit > 0.30, "gene mapping collapsed (%.1f%%)" % (100 * hit)
        rng = np.random.default_rng(0)
        out = []
        for i in range(0, counts.shape[0], bs):
            G, V, NN = self.tokenize(counts[i:i + bs], cols, ids, rng)
            g = torch.from_numpy(G).to(DEV)
            v = torch.from_numpy(V).to(DEV)
            n = torch.from_numpy(NN).to(DEV)
            pad = torch.arange(self.maxlen, device=DEV)[None, :] >= n[:, None]
            vb = v.clamp(0, self.L.N_BINS - 1).long()
            vb = torch.where(pad, torch.full_like(vb, self.L.PAD_BIN), vb)
            mod = torch.zeros_like(g)                       # RNA
            with torch.autocast("cuda", torch.bfloat16):
                x = self.net.gene_emb(g) + self.net.val_emb(vb) + self.net.mod_emb(mod)
                nb = len(self.net.blocks)
                for b in list(self.net.blocks)[:self.layer % (nb + 1)]:
                    x = b(x, pad, mod)
                w = (~pad).float().unsqueeze(-1)
                x = (x * w).sum(1) / w.sum(1).clamp(min=1.0)
            out.append(x.float().cpu().numpy())
        return np.concatenate(out)

    @torch.no_grad()
    def selfcheck(self, counts, var_names, log=print):
        """Same idea as scGPT's: mask expression bins, ask the model's own head to fill them in."""
        cols, ids = self.map_genes(var_names)
        rng = np.random.default_rng(0)
        G, V, NN = self.tokenize(counts[:16], cols, ids, rng)
        g = torch.from_numpy(G).to(DEV); v = torch.from_numpy(V).to(DEV)
        n = torch.from_numpy(NN).to(DEV)
        pad = torch.arange(self.maxlen, device=DEV)[None, :] >= n[:, None]
        vb = v.clamp(0, self.L.N_BINS - 1).long()
        vb = torch.where(pad, torch.full_like(vb, self.L.PAD_BIN), vb)
        gg = torch.Generator(device=DEV).manual_seed(0)
        pick = (torch.rand(g.shape, device=DEV, generator=gg) < 0.15) & (~pad)
        vin = torch.where(pick, torch.full_like(vb, self.L.MASK_BIN), vb)
        mod = torch.zeros_like(g)
        with torch.autocast("cuda", torch.bfloat16):
            pred = self.net(g, vin, pad, mod).float()
        a = pred[pick].cpu().numpy(); b = vb[pick].float().cpu().numpy()
        r = float(np.corrcoef(a, b)[0, 1])
        log("  [%s] SELF-CHECK held-out expression r = %.3f  (n=%d)" % (self.name, r, len(a)))
        assert r > 0.30, "our model is not reconstructing expression -- wiring is wrong"
        return r


    # --- uniform hooks for gene-level extraction ---
    def gene_map(self, var_names):
        return self.map_genes(var_names)

    def tokens_for_hidden(self, counts, cols, ids, rng):
        G, V, NN = self.tokenize(counts, cols, ids, rng)
        g = torch.from_numpy(G).to(DEV)
        n = torch.from_numpy(NN).to(DEV)
        pad = torch.arange(self.maxlen, device=DEV)[None, :] >= n[:, None]
        v = torch.from_numpy(V).to(DEV).clamp(0, self.L.N_BINS - 1).long()
        v = torch.where(pad, torch.full_like(v, self.L.PAD_BIN), v)
        return g, v, ~pad

    @torch.no_grad()
    def hidden(self, G, V, mask):
        pad = ~mask
        mod = torch.zeros_like(G)
        with torch.autocast("cuda", torch.bfloat16):
            x = self.net.gene_emb(G) + self.net.val_emb(V) + self.net.mod_emb(mod)
            nb = len(self.net.blocks)
            for b in list(self.net.blocks)[:self.layer % (nb + 1)]:
                x = b(x, pad, mod)
        return x


class OursRandom(Ours):
    """The same architecture with RANDOM weights -- the control that killed a previous result.

    A frozen encoder can improve a downstream score purely by acting as a fixed random projection
    plus a bottleneck, which regularises the head. That is not knowledge. If the pretrained model
    cannot beat this twin, pretraining contributed nothing on the task.
    """
    name = "ours_RANDOM_INIT"

    def __init__(self, ckpt=OURS_DIR + "/omni_small.pt", layer=-1):
        super().__init__(ckpt=ckpt, layer=layer)
        sd = torch.load(ckpt, map_location="cpu", weights_only=False)
        cfg = sd["config"]; del sd
        fresh = self.L.OmniSCGPT(cfg["V"], cfg["d"], cfg["layers"], cfg["heads"], cfg["dff"],
                                 n_mod=cfg.get("n_mod", 6))
        self.net = fresh.to(DEV).eval()

    def selfcheck(self, counts, var_names, log=print):
        log("  [%s] no self-check: random weights are SUPPOSED to fail it" % self.name)
        return None


# ------------------------------------------------------------------ non-neural baselines

class HVGPCA:
    """The workhorse baseline every single-cell paper should report and most do not.

    Normalise to 10,000 counts, log1p, keep the 2,000 most variable genes, PCA to 50 dimensions.
    Fifteen-year-old method, seconds to run, no GPU. Without it, a foundation-model accuracy is an
    uninterpretable number -- it tells you nothing about whether the pretraining bought anything.
    """
    name = "baseline_hvg_pca50"
    input_desc = "log1p CP10K, 2000 HVGs, 50 PCs"

    def __init__(self, n_hvg=2000, n_pc=50):
        self.n_hvg, self.n_pc = n_hvg, n_pc

    def embed(self, counts, var_names, bs=None, log=print):
        import scanpy as sc, anndata as ad
        a = ad.AnnData(sp.csr_matrix(counts) if not sp.issparse(counts) else counts.copy())
        a.var_names = [str(v) for v in var_names]
        a.var_names_make_unique()
        sc.pp.normalize_total(a, target_sum=1e4)
        sc.pp.log1p(a)
        sc.pp.highly_variable_genes(a, n_top_genes=min(self.n_hvg, a.shape[1] - 1))
        a = a[:, a.var.highly_variable].copy()
        sc.pp.scale(a, max_value=10)
        sc.tl.pca(a, n_comps=min(self.n_pc, min(a.shape) - 1), svd_solver="arpack")
        log("  [%s] %d HVGs -> %d PCs" % (self.name, a.shape[1], a.obsm["X_pca"].shape[1]))
        return np.asarray(a.obsm["X_pca"])

    def selfcheck(self, counts, var_names, log=print):
        return None


class LogCPM:
    """Even simpler: the normalised expression itself, no gene selection, no model at all.

    This is the floor. If a foundation model cannot beat log-normalised counts, the pretraining
    contributed nothing on this task.
    """
    name = "baseline_logcpm_pca50"
    input_desc = "log1p CP10K, all genes, 50 PCs"

    def __init__(self, n_pc=50):
        self.n_pc = n_pc

    def embed(self, counts, var_names, bs=None, log=print):
        from sklearn.decomposition import TruncatedSVD
        X = sp.csr_matrix(counts, dtype=np.float32) if not sp.issparse(counts) else counts.astype(np.float32)
        tot = np.asarray(X.sum(1)).ravel(); tot[tot == 0] = 1.0
        X = sp.diags(1e4 / tot) @ X
        X.data = np.log1p(X.data)
        Z = TruncatedSVD(n_components=min(self.n_pc, min(X.shape) - 1),
                         random_state=0).fit_transform(X)
        log("  [%s] %d genes -> %d components" % (self.name, X.shape[1], Z.shape[1]))
        return np.asarray(Z)

    def selfcheck(self, counts, var_names, log=print):
        return None

# ------------------------------------------------------------------ MaxToki

class MaxToki:
    """MaxToki (Gomez Ortega & Theodoris, bioRxiv 2026) -- a Llama CAUSAL LM over cell sentences.

    Different in kind from everything else in this file. scGPT, Geneformer and our own models are
    encoders that see a whole cell at once. MaxToki is autoregressive: it was trained to generate
    the NEXT cell state along an ageing trajectory, and its 4,096-token context is a budget for a
    SEQUENCE OF CELLS, not for the genes of one cell.

    Feeding it a single cell is faithful, not a misuse: MaxToki's STAGE-1 pretraining is
    next-ranked-gene prediction inside ONE cell, and only stage 2 extends the context to multiple
    cells along a trajectory. So a single-cell sequence is exactly what it was first trained on.
    What it is NOT is a model with a designed cell-representation readout -- there is no <cls> and
    no pooling objective -- so any cell vector we take from it is our construction, and the
    readout sweep below matters more here than for the encoders.

    Tokenization is Geneformer's recipe, from the project's own `maxtoki_adapter.py`: divide each
    gene by its median across the corpus, rank descending, clip to max_len-2, then wrap the
    sequence with <bos>=2 and <eos>=3. The vocabulary is Ensembl-keyed with 20,271 real genes, so
    symbols have to be mapped through Geneformer's symbol->Ensembl dictionary first.

    Two readouts are available because a causal LM has two natural ones:
      mean   average over the gene tokens, comparable with every other model here
      eos    the final <eos> position, which is the only position that has attended to the whole
             cell -- the natural readout for a left-to-right model
    """
    name = "maxtoki_217M"
    input_desc = "rank-ordered genes, <bos>..<eos>, causal LM"
    MT_DIR = "/workspace/maxtoki"

    def __init__(self, size="217M", layer=-1, readout="mean", maxlen=2048):
        import pickle as pk
        self.layer, self.readout, self.maxlen = layer, readout, maxlen
        self.name = "maxtoki_%s" % size
        full = json.load(open(self.MT_DIR + "/token_dictionary.json"))
        # only ids below the model's real vocab_size are gene tokens
        self.tok = {k: int(v) for k, v in full.items() if k.startswith("ENSG") and v < 20275}
        med = pk.load(open(self.MT_DIR + "/gene_median_dictionary_gc104M.pkl", "rb"))
        self.med = {k: float(v) for k, v in med.items() if k in self.tok}
        self.sym2ens = pk.load(open(GF_DIR + "/geneformer/gene_dictionaries_30m/"
                                    "gene_name_id_dict_gc30M.pkl", "rb"))
        self.BOS, self.EOS, self.PAD = 2, 3, 0
        from transformers import AutoModelForCausalLM
        self.net = AutoModelForCausalLM.from_pretrained(
            "%s/MaxToki-%s-HF" % (self.MT_DIR, size), torch_dtype=torch.float32).to(DEV).eval()

    def gene_map(self, var_names):
        cols, toks = [], []
        self._med = []
        for i, s in enumerate(var_names):
            e = self.sym2ens.get(str(s))
            if e is None and str(s).startswith("ENSG"):
                e = str(s).split(".")[0]
            if e is not None and e in self.tok and e in self.med:
                cols.append(i); toks.append(self.tok[e]); self._med.append(self.med[e])
        self._med = np.array(self._med, np.float32)
        return np.array(cols), np.array(toks)

    map_genes = gene_map

    def tokenize(self, counts, cols, toks, meds=None):
        meds = self._med if meds is None else meds
        X = _dense(counts[:, cols]).astype(np.float32)
        Xn = X / np.maximum(meds[None, :], 1e-9)
        n, L = len(X), self.maxlen
        ids = np.full((n, L), self.PAD, np.int64)
        att = np.zeros((n, L), np.int64)
        for i in range(n):
            nz = np.nonzero(Xn[i])[0]
            if len(nz) == 0:
                ids[i, 0] = self.BOS; ids[i, 1] = self.EOS; att[i, :2] = 1; continue
            order = nz[np.argsort(-Xn[i][nz], kind="stable")][:L - 2]
            k = len(order)
            ids[i, 0] = self.BOS
            ids[i, 1:k + 1] = toks[order]
            ids[i, k + 1] = self.EOS
            att[i, :k + 2] = 1
        return ids, att

    def tokens_for_hidden(self, counts, cols, ids_, rng):
        i2, a2 = self.tokenize(counts, cols, ids_)
        return (torch.from_numpy(i2).to(DEV), None, torch.from_numpy(a2).to(DEV).bool())

    @torch.no_grad()
    def hidden(self, G, V, mask):
        with torch.autocast("cuda", torch.bfloat16):
            hs = self.net(input_ids=G, attention_mask=mask.long(),
                          output_hidden_states=True, use_cache=False).hidden_states
        return hs[self.layer]

    @torch.no_grad()
    def embed(self, counts, var_names, bs=8, log=print):
        cols, toks = self.gene_map(var_names)
        hit = len(cols) / max(1, len(var_names))
        log("  [%s] mapped %d/%d genes (%.1f%%) symbol->Ensembl->token"
            % (self.name, len(cols), len(var_names), 100 * hit))
        assert hit > 0.30, "gene mapping collapsed (%.1f%%)" % (100 * hit)
        out = []
        for i in range(0, counts.shape[0], bs):
            ids_, att = self.tokenize(counts[i:i + bs], cols, toks)
            g = torch.from_numpy(ids_).to(DEV); a = torch.from_numpy(att).to(DEV)
            with torch.autocast("cuda", torch.bfloat16):
                hs = self.net(input_ids=g, attention_mask=a,
                              output_hidden_states=True, use_cache=False).hidden_states
            h = hs[self.layer].float()
            if self.readout == "eos":
                last = a.sum(1) - 1                      # the <eos> position of each cell
                out.append(h[torch.arange(len(h), device=DEV), last].cpu().numpy())
            else:
                w = a.unsqueeze(-1).float()
                out.append(((h * w).sum(1) / w.sum(1).clamp(min=1)).cpu().numpy())
        return np.concatenate(out)

    @torch.no_grad()
    def selfcheck(self, counts, var_names, log=print):
        """A causal LM predicts the NEXT gene in the rank order. Chance is 1/20271."""
        cols, toks = self.gene_map(var_names)
        ids_, att = self.tokenize(counts[:8], cols, toks)
        g = torch.from_numpy(ids_).to(DEV); a = torch.from_numpy(att).to(DEV)
        with torch.autocast("cuda", torch.bfloat16):
            lg = self.net(input_ids=g, attention_mask=a, use_cache=False).logits
        pred = lg[:, :-1].argmax(-1); tgt = g[:, 1:]
        m = a[:, 1:].bool()
        acc = (pred[m] == tgt[m]).float().mean().item()
        chance = 1.0 / len(self.tok)
        log("  [%s] SELF-CHECK next-gene top-1 = %.4f  (chance %.6f, %dx)"
            % (self.name, acc, chance, int(acc / chance)))
        assert acc > 20 * chance, "MaxToki is not predicting the next gene -- wiring is wrong"
        return acc

# ------------------------------------------------------------------ our ScratchSCGPT family

class Scratch:
    """Any model in our own ScratchSCGPT family: 18M, 52M, 314M, 1.13B. RNA only.

    Same block design as the omni model -- sqnorm quadratic attention, bilinear FFN -- but with no
    modality embedding and no per-modality experts, and a plain 60,697-gene vocabulary.

    Tokenization is the census recipe from scale_lib: sort a cell's genes by RAW count descending,
    keep the top 512, then quantile-bin those values into 1..51. Sorting is a truncation rule, not
    a position code -- the model has no positional embedding and is order-invariant.
    """
    name = "scratch"
    input_desc = "top-512 genes, 51-bin RAW counts, RNA only"
    VOCAB = "/workspace/gen1/vocab.json"      # the canonical 60,697-gene file, same for every size

    def __init__(self, ckpt, name=None, layer=-1, random_init=False):
        sys.path.insert(0, "/workspace/gen1")
        import scale_lib as SL
        if name:
            self.name = name
        self.SL = SL
        self.layer = layer
        self.maxlen = SL.MAXLEN
        self.N_BINS = SL.N_BINS
        self.MASK_BIN, self.PAD_BIN = SL.N_BINS, SL.N_BINS + 1
        sd = torch.load(ckpt, map_location="cpu", weights_only=False)
        cfg = sd["config"]; self.cfg = cfg
        # saved from a torch.compile'd model on the 314M and 1.13B, so keys carry a prefix
        m = {k.replace("_orig_mod.", ""): v for k, v in sd["model"].items()}
        self.net = SL.ScratchSCGPT(60697, cfg.get("kind", "bilinear"), cfg["d"], cfg["layers"],
                                   cfg["heads"], cfg["dff"], SL.N_BINS)
        # random_init keeps the fresh initialisation: same architecture, same tokenizer, same head,
        # no pretraining. If a trained model cannot beat this twin, pretraining bought nothing.
        if not random_init:
            self.net.load_state_dict(m)
        self.net.to(DEV).eval()
        self.random_init = random_init
        self.vocab = {k: v for k, v in json.load(open(self.VOCAB)).items()
                      if isinstance(v, int) and v < 60697}

    def map_genes(self, var_names):
        idx = np.array([i for i, s in enumerate(var_names) if str(s) in self.vocab])
        ids = np.array([self.vocab[str(var_names[i])] for i in idx])
        return idx, ids

    gene_map = map_genes

    def tokenize(self, counts, cols, ids, rng):
        from scale_lib import tokenize_csr_row, MAXLEN, N_BINS
        X = sp.csr_matrix(counts[:, cols])
        n = X.shape[0]
        G = np.zeros((n, MAXLEN), np.int64); V = np.zeros((n, MAXLEN), np.float32)
        NN = np.zeros(n, np.int64)
        for i in range(n):
            a, e = X.indptr[i], X.indptr[i + 1]
            r = tokenize_csr_row(X.indices[a:e], X.data[a:e], ids.astype(np.int64),
                                 rng, MAXLEN, N_BINS, 0)
            if r is None:
                continue
            g_, v_, k = r
            G[i] = g_; V[i] = v_; NN[i] = k
        return G, V, NN

    def _pack(self, G, V, NN):
        g = torch.from_numpy(G).to(DEV)
        n = torch.from_numpy(NN).to(DEV)
        pad = torch.arange(self.maxlen, device=DEV)[None, :] >= n[:, None]
        v = torch.from_numpy(V).to(DEV).clamp(0, self.N_BINS - 1).long()
        v = torch.where(pad, torch.full_like(v, self.PAD_BIN), v)
        return g, v, pad

    def tokens_for_hidden(self, counts, cols, ids, rng):
        G, V, NN = self.tokenize(counts, cols, ids, rng)
        g, v, pad = self._pack(G, V, NN)
        return g, v, ~pad

    @torch.no_grad()
    def _run(self, g, v, pad):
        with torch.autocast("cuda", torch.bfloat16):
            x = self.net.gene_emb(g) + self.net.val_emb(v)
            nb = len(self.net.blocks)
            for blk in list(self.net.blocks)[:self.layer % (nb + 1)]:
                x = blk(x, pad)
        return x

    @torch.no_grad()
    def hidden(self, G, V, mask):
        return self._run(G, V, ~mask)

    @torch.no_grad()
    def embed(self, counts, var_names, bs=32, log=print):
        cols, ids = self.map_genes(var_names)
        hit = len(cols) / max(1, len(var_names))
        log("  [%s] mapped %d/%d genes (%.1f%%) symbol->vocab"
            % (self.name, len(cols), len(var_names), 100 * hit))
        assert hit > 0.30, "gene mapping collapsed (%.1f%%)" % (100 * hit)
        rng = np.random.default_rng(0)
        out = []
        for i in range(0, counts.shape[0], bs):
            G, V, NN = self.tokenize(counts[i:i + bs], cols, ids, rng)
            g, v, pad = self._pack(G, V, NN)
            x = self._run(g, v, pad)
            w = (~pad).float().unsqueeze(-1)
            out.append(((x.float() * w).sum(1) / w.sum(1).clamp(min=1)).cpu().numpy())
        return np.concatenate(out)

    @torch.no_grad()
    def selfcheck(self, counts, var_names, log=print):
        """Mask expression bins and ask the model's own head to fill them in."""
        if getattr(self, "random_init", False):
            log("  [%s] no self-check: random weights are SUPPOSED to fail it" % self.name)
            return None
        cols, ids = self.map_genes(var_names)
        rng = np.random.default_rng(0)
        G, V, NN = self.tokenize(counts[:16], cols, ids, rng)
        g, v, pad = self._pack(G, V, NN)
        gg = torch.Generator(device=DEV).manual_seed(0)
        pick = (torch.rand(g.shape, device=DEV, generator=gg) < 0.15) & (~pad)
        vin = torch.where(pick, torch.full_like(v, self.MASK_BIN), v)
        with torch.autocast("cuda", torch.bfloat16):
            pred = self.net(g, vin, pad).float()
        a = pred[pick].cpu().numpy(); b = v[pick].float().cpu().numpy()
        r = float(np.corrcoef(a, b)[0, 1])
        log("  [%s] SELF-CHECK held-out expression r = %.3f  (n=%d)" % (self.name, r, len(a)))
        assert r > 0.30, "%s is not reconstructing expression -- wiring is wrong" % self.name
        return r
