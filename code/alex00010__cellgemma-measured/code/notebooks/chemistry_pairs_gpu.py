# ============================================================================================
# CHEMISTRY OF PAIRS  ·  preregistrations/chemistry-pairs.md  ·  06/12/2026, 06:00
# Does CellGemma read the chemistry STRUCTURE of the SMILES, or does it just remember the CID of Tahoe-100M?
# 6 chemically close pairs (Tanimoto within 0,556-0,968; between pairs, maximum 0,197)
# x 6 replicates = 72 runs. Same setup as the identity study (tahoe, baseline cell
# cells[0], turn wrapper, 1,024 tokens, temperature 0.7, bf16).
# The first attempt (preregistrations/chemistry-for-real.md) came out within the null but WITHOUT POWER:
# its 10 compounds were all dissimilar. Here the chemical axis has range, checked beforehand.
# RESUMABLE: saves each run as soon as it finishes.
# ============================================================================================
import os, glob, json, time, re, hashlib
import numpy as np, torch
from huggingface_hub import hf_hub_download
from transformers import AutoModelForCausalLM, AutoTokenizer

# On which machine it runs, first of all: a session with no GPU allocated starts
# just the same but on CPU, and there this never finishes. If it says 0 GPU, stop and do not spend the session.
print("GPU:", torch.cuda.device_count(),
      [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())],
      "| torch", torch.__version__, flush=True)
assert torch.cuda.device_count() >= 1, "without a GPU: not worth spending the session"

MODEL_ID, REVISION = "google/cellgemma-e4b", "6212145e0131d3744171739ea5232afc6aaa7c76"
TOKENS   = 1024        # amendment 8 of the preregistration. NOTE: the repo had 4096 and only on
                       # had changed in the notebook cell; when re-pasting the file the
                       # 06/12 at 00:10 it went back to 4096 by accident. See amendment 10.
LOTE     = 2
REPLICAS = 6          # 6 replicates per compound; there is no second phase
SALIDA   = "/kaggle/working/chemistry"
os.makedirs(SALIDA, exist_ok=True)

# --- the 12 compounds (6 pairs), frozen before generating --------------------------
LISTA = json.loads(r'''{"ensayo": "chemistry-parejas", "fecha": "2026-12-06", "n": 12, "compuestos": [{"cid": 16192614, "smiles": "CCCCCCCCN1C2=C(CCCC2)C(=N)C3=C1CCC3.Br", "activo": true, "pareja": "A1"}, {"cid": 9549110, "smiles": "CCCCCCCCCN1C2=C(CCC2)C(=N)C3=C1CCC3.Br", "activo": true, "pareja": "A1"}, {"cid": 46902717, "smiles": "C1[C@@H]([C@H](CN([C@H]1C2=CC=C(C=C2)Cl)CC3=CC=CS3)N4C=C(N=N4)C5=CC=C(C=C5)F)O", "activo": true, "pareja": "A2"}, {"cid": 46902726, "smiles": "COC1=CC=C(C=C1)[C@H]2C[C@@H]([C@H](CN2CC3=CC=CS3)N4C=C(N=N4)C5=CC=C(C=C5)F)O", "activo": true, "pareja": "A2"}, {"cid": 5462338, "smiles": "CN1CCN(CC1)CCCN2C3=CC=CC=C3SC4=C2C=C(C=C4)Cl.C(=CC(=O)O)C(=O)O.C(=CC(=O)O)C(=O)O", "activo": true, "pareja": "A3"}, {"cid": 4917, "smiles": "CN1CCN(CC1)CCCN2C3=CC=CC=C3SC4=C2C=C(C=C4)Cl", "activo": true, "pareja": "A3"}, {"cid": 46904112, "smiles": "C[C@H]1CN(C(=O)C2=C(N=CC(=C2)Br)O[C@H]1CN(C)C(=O)NC3=CC=CC=C3OC)[C@H](C)CO", "activo": false, "pareja": "I1"}, {"cid": 46903441, "smiles": "C[C@H]1CN(C(=O)C2=C(N=CC(=C2)C3=CC=CC(=C3)C#N)O[C@H]1CN(C)C(=O)NC(C)C)[C@H](C)CO", "activo": false, "pareja": "I1"}, {"cid": 2825992, "smiles": "COC1=CC=C(C=C1)N2C(=O)CC(C2=O)C3=CC=CC=C3", "activo": false, "pareja": "I2"}, {"cid": 2946011, "smiles": "C1C(C(=O)N(C1=O)C2=CC(=CC=C2)O)C3=CC=CC=C3", "activo": false, "pareja": "I2"}, {"cid": 2472289, "smiles": "CC1=CC(=CC=C1)OCCCC(=O)NC2=NC3=CC=CC=C3N2", "activo": true, "pareja": "M1"}, {"cid": 2081692, "smiles": "COC1=CC=CC(=C1)CC(=O)NC2=NC3=CC=CC=C3N2", "activo": false, "pareja": "M1"}], "sha256": "47598cefdfa3ef4e7be3eb80db73b9af2494c19a81af2501916b0eae4f2fabdb"}''')
# ^ JSON literal loaded with json.loads, not a Python dict: it carried true/false and in
# Python that is a NameError. Caught on 06/12 at 11:26 BEFORE launching; the script would have
# died on this line. Checked field by field against results/chemistry_pair_list.json.
sello = hashlib.sha256(",".join(str(c["cid"]) for c in LISTA["compuestos"]).encode()).hexdigest()
assert sello == LISTA["sha256"], "the compound list is not the preregistered one"
print(f"{len(LISTA['compuestos'])} compounds in {len(LISTA['compuestos'])//2} pairs · sha256 {sello[:16]}")
DOSIS = 10.0   # uM, the same as the frozen sample

# --- model ---------------------------------------------------------------------------------
tokenizer = AutoTokenizer.from_pretrained(MODEL_ID, revision=REVISION)
tokenizer.padding_side = "left"
if tokenizer.pad_token is None: tokenizer.pad_token = tokenizer.eos_token
t0 = time.time()
model = AutoModelForCausalLM.from_pretrained(MODEL_ID, revision=REVISION,
            torch_dtype=torch.bfloat16, device_map="auto")
model.eval()
EOT = tokenizer.convert_tokens_to_ids("<turn|>")
PARADA = {tokenizer.eos_token_id, EOT}
print(f"modelo cargado en {time.time()-t0:.0f} s")

# --- prompt, same as the model card ---------------------------------------------------------
PREAMBLE = ("Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental conditions. You are "
    "given the dataset-wide average prediction in 'Mean Global prediction:' and you need to "
    "predict the residual from that mean to the true final expression.")

def hf_json(n): return json.load(open(hf_hub_download(MODEL_ID, n, revision=REVISION), encoding="utf-8"))

def contexto(dataset):
    """Returns (SRC, MGP) for a dataset. 'tahoe' = the normal cell; 'k562' = the swapped one."""
    ca  = hf_json("controls_sample.json")[dataset]
    mdg = hf_json(f"decoders/{dataset}/mean_delta_global.json")
    mdg = {k.upper(): float(v) for k, v in mdg.get("mean_delta_global", mdg).items()}
    genes = [g.upper() for g in ca["genes"]]
    ctrl  = np.array(ca["cells"][0]["expression"], dtype=np.float32)
    base  = np.maximum(0.0, ctrl + np.array([mdg.get(g, 0.0) for g in genes], dtype=np.float32))
    top = lambda v: " ".join([genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:1000])
    return top(ctrl), top(base)

CTX = {"tahoe": contexto("tahoe"), "k562": contexto("k562")}
print("contextos listos:", {k: len(v[0].split()) for k, v in CTX.items()}, "genes in Source")

def prompt_de(c, ds):
    src, mgp = CTX[ds]
    pert = (f"Drug name: PubChem CID {c['cid']}\nDrug SMILES: {c['smiles']}\n"
            f"Concentration: {DOSIS} uM")
    return (f"<bos><|turn>user\n{PREAMBLE}\n\n{pert}\n\nSource: {src}\n\n"
            f"Mean Global prediction: {mgp}\nTarget: <turn|>\n<|turn>model\n")

# --- generation -------------------------------------------------------------------------------
@torch.no_grad()
def _tanda(tareas):
    ent = tokenizer([prompt_de(t["c"], t["ds"]) for t in tareas], return_tensors="pt",
                    add_special_tokens=False, padding=True).to(model.device)
    sal = model.generate(**ent, max_new_tokens=TOKENS, do_sample=True, temperature=0.7,
                         pad_token_id=tokenizer.pad_token_id,
                         eos_token_id=[tokenizer.eos_token_id, EOT])
    nuevos = sal[:, ent.input_ids.shape[1]:]
    out = []
    for fila in nuevos:
        ids = fila.tolist()
        # termino/tokens RIGHT: real position of the stop token, not counting padding
        corte = next((i for i, t in enumerate(ids) if t in PARADA), None)
        termino = corte is not None
        n = (corte + 1) if termino else len(ids)
        out.append((tokenizer.decode(ids[:n], skip_special_tokens=True), n, termino))
    return out

def generar(tareas):
    """Splits the batch if it does not fit in memory, same as the screen notebook."""
    try:
        return _tanda(tareas)
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
        if len(tareas) == 1:
            print("      OOM even with a batch of 1: skipping it", flush=True)
            return [(None, 0, False)]
        m = len(tareas) // 2
        print(f"      OOM with a batch of {len(tareas)}: splitting it into {m} + {len(tareas)-m}", flush=True)
        return generar(tareas[:m]) + generar(tareas[m:])

ALT = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
def alternancia(txt):
    s = [sg for sg, _g in ALT.findall(txt or "")]
    if len(s) <= 10: return 0.0
    return sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)

def distintos(txt):
    """Fraction of DISTINCT genes. THIS is the degeneracy criterion of the repo, not
    alternation: on 06/12 it was found that filtering by alternation >= 0,95 threw out exactly the
    WELL-formed runs (with the turn wrapper the output is an ordered list with the
    two signs intermixed, alternation ~1,0). The degenerate loop REPEATS genes. It is kept
    here so that nobody goes back to filtering by alternation when analyzing this."""
    g = [x.upper() for _s, x in ALT.findall(txt or "")]
    return len(set(g)) / len(g) if g else 0.0

# --- the queue, interleaved by replicate -------------------------------------------------------
# r0 of the 12, then r1... If the session cuts off, the 12 columns end up equally full and the
# preregistration allows analyzing with >= 4 replicates (consensus >= 3 of 4).
cola = []
for rep in range(REPLICAS):
    for c in LISTA["compuestos"]:
        cola.append({"c": c, "ds": "tahoe", "rep": rep, "cond": "normal"})

nombre = lambda t: f"r_{t['c']['cid']}_{t['cond']}_{t['rep']}.json"
# Cap homogeneity: a run saved with another max_new_tokens is not valid for comparison
# (the length is an input of the decoder and changes the degenerate filter). It is deleted and
# repeated. That way resuming never mixes two caps, whatever happens with the cell's file.
hechos = set()
for p in glob.glob(f"{SALIDA}/r_*.json"):
    try:
        with open(p, encoding="utf-8") as fh:
            mnt = json.load(fh).get("max_new_tokens")
    except Exception:
        mnt = None
    if mnt != TOKENS:
        os.remove(p)
        print(f"   out of spec (cap {mnt}, expected {TOKENS}): repeating {os.path.basename(p)}", flush=True)
    else:
        hechos.add(os.path.basename(p))
pend = [t for t in cola if nombre(t) not in hechos]
print(f"{len(pend)} runs left to do of {len(cola)}  (~{len(pend)*6.4/60:.1f} h)", flush=True)

for k in range(0, len(pend), LOTE):
    t0 = time.time(); trozo = pend[k:k + LOTE]
    for t, (txt, n, termino) in zip(trozo, generar(trozo)):
        if txt is None: continue
        reg = {"compuesto": str(t["c"]["cid"]), "cid": t["c"]["cid"], "activo": t["c"]["activo"], "pareja": t["c"]["pareja"],
               "replica": t["rep"], "condicion": t["cond"], "dataset": t["ds"],
               "tokens": n, "termino": termino, "max_new_tokens": TOKENS,
               "temperatura": 0.7, "cuantizacion": "bf16", "revision": REVISION,
               "alternancia": round(alternancia(txt), 4),
               "distintos": round(distintos(txt), 4),   # <- the right criterion
               "salida": txt}
        tmp = f"{SALIDA}/.{nombre(t)}.tmp"
        json.dump(reg, open(tmp, "w", encoding="utf-8"), ensure_ascii=False)
        os.replace(tmp, f"{SALIDA}/{nombre(t)}")      # atomico: nunca deja medio fichero
        print(f"  {t['c']['cid']:>9} {t['cond']:<16} rep{t['rep']} {n:>5} tok "
              f"{'end' if termino else 'CUT':<8} alt={reg['alternancia']:.2f}", flush=True)
    print(f"  --- {k+len(trozo)}/{len(pend)} · {(time.time()-t0)/60:.1f} min per batch", flush=True)

print("TERMINADO", flush=True)
