"""Generate the GGUF conversion recipe for google/cellgemma-e4b from a verified Q8_0 GGUF.

The recipe lets CellGemma Workbench convert the Hugging Face safetensors to GGUF natively
(no Python at install time). It records, from the reference file produced by
convert_cellgemma.py + llama-quantize --tensor-type ffn_down=bf16:
  - every metadata key in order (literal values, except the four tokenizer arrays that
    are rebuilt from tokenizer.json),
  - every tensor in file order with its GGUF type, dims and Hugging Face source tensor,
  - the SHA-256 of the reference file, so the app can prove its output is identical.

Usage: python make_recipe.py <llama.cpp dir> <hf dir> <reference Q8_0 gguf> <out.json> <hf revision>
"""
import hashlib, json, sys
from pathlib import Path

llama, hf, ref, out, revision = sys.argv[1:6]
sys.path.insert(0, str(Path(llama) / "gguf-py"))
import gguf  # noqa: E402

hf = Path(hf)
wm = json.loads((hf / "model.safetensors.index.json").read_text())["weight_map"]
nm = gguf.get_tensor_name_map(gguf.MODEL_ARCH.GEMMA4, 42)
rev = {}
for h in wm:
    c = h + ".weight" if h.endswith(("per_dim_scale", "layer_scalar")) else h
    g = nm.get_name(c, try_suffixes=(".weight", ".bias"))
    assert g, h
    rev[g] = h

r = gguf.GGUFReader(ref)
DERIVED = {"tokenizer.ggml.tokens", "tokenizer.ggml.scores", "tokenizer.ggml.token_type", "tokenizer.ggml.merges"}
kv = []
for k, f in r.fields.items():
    if k.startswith("GGUF."):
        continue
    t = [gguf.GGUFValueType(x).name for x in f.types]
    if k in DERIVED:
        kv.append({"key": k, "type": "ARRAY", "elem": t[1], "derive": k.split(".")[-1]})
    elif t[0] == "ARRAY":
        vals = [f.parts[i].tobytes().decode() if t[1] == "STRING" else f.parts[i].tolist()[0] for i in f.data]
        kv.append({"key": k, "type": "ARRAY", "elem": t[1], "value": vals})
    else:
        v = f.parts[f.data[0]]
        kv.append({"key": k, "type": t[0], "value": v.tobytes().decode() if t[0] == "STRING" else v.tolist()[0]})

tensors = []
for t in r.tensors:
    tensors.append({
        "name": t.name,
        "type": t.tensor_type.name,
        "ne": [int(x) for x in t.shape],
        "source": "rope_freqs" if t.name == "rope_freqs.weight" else rev[t.name],
    })

h = hashlib.sha256()
with open(ref, "rb") as fh:
    for chunk in iter(lambda: fh.read(1 << 24), b""):
        h.update(chunk)

recipe = {
    "model": "google/cellgemma-e4b",
    "revision": revision,
    "alignment": r.alignment,
    "rope_freqs": {"n_ones": 64, "n_total": 256, "fill": 1e30},
    "user_defined_extra": ["<|channel>", "<channel|>", "<|tool_call>", "<tool_call|>", "<|tool_response>", "<tool_response|>", '<|"|>'],
    "kv": kv,
    "tensors": tensors,
    "output": {"file": "cellgemma-e4b-Q8_0.gguf", "bytes": Path(ref).stat().st_size, "sha256": h.hexdigest()},
}
Path(out).write_text(json.dumps(recipe, indent=1, ensure_ascii=False), encoding="utf-8")
print("kv", len(kv), "tensors", len(tensors), "sha256", recipe["output"]["sha256"], "bytes", recipe["output"]["bytes"])
