"""Check that 01_extract.py --random_init really re-initialised the TranscriptFormer network: compare every tensor of
results/acts/tcell_transcriptformer_rand/random_init_state.pt with the pretrained checkpoint."""
import json
import torch
a = torch.load("results/acts/tcell_transcriptformer_rand/random_init_state.pt", map_location="cpu", weights_only=True)
b = torch.load("models/transcriptformer/tf_sapiens/model_weights.pt", map_location="cpu", weights_only=True)
rows, same, miss = [], [], []
for k, v in a.items():
    if k not in b:
        miss.append(k); continue
    w = b[k].float(); v = v.float()
    eq = bool(torch.equal(v, w))
    if eq:
        same.append(k)
    c = torch.nn.functional.cosine_similarity(v.flatten(), w.flatten(), dim=0).item() if v.numel() > 1 else float("nan")
    rows.append((k, tuple(v.shape), eq, round(c, 4), round(v.std().item(), 4) if v.numel() > 1 else 0, round(w.std().item(), 4) if w.numel() > 1 else 0))
n_par = sum(v.numel() for v in a.values()); n_same = sum(a[k].numel() for k in same)
print(f"{len(a)} tensors, {n_par} parameters; identical to pretrained: {len(same)} tensors / {n_same} parameters; not in checkpoint: {miss}")
print("identical tensors:", same)
for r in rows:
    if r[1] and len(r[1]) >= 2:
        print(r)
json.dump(dict(n_tensors=len(a), n_identical=len(same), identical=same, n_params=n_par, n_params_identical=n_same,
               max_abs_cos_matrices=max(abs(r[3]) for r in rows if len(r[1]) >= 2)), open("results/report/transcriptformer_extra_random_init_check.json", "w"), indent=1)
