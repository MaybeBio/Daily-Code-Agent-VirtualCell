# ============================================================================================
# COMPOUND IDENTITY STUDY  -  preregistrations/compound-identity.md  -  05/12/2026
# Does the signature CellGemma predicts identify the compound that caused it?
# Retrieval framing of Chem2Gen-Bench. 10 compounds x 6 replicates + 10 x 2 with cell
# swapped. RESUMABLE: saves each run as soon as it finishes (the 05/12 gate was
# lost entirely by saving at the end).
# ============================================================================================
import os, glob, json, time, re, hashlib
import numpy as np, torch
from huggingface_hub import hf_hub_download
from transformers import AutoModelForCausalLM, AutoTokenizer

MODEL_ID, REVISION = "google/cellgemma-e4b", "6212145e0131d3744171739ea5232afc6aaa7c76"
TOKENS   = 1024        # amendment 8 of the preregistration. NOTE: the repo had 4096 and only on
                       # had changed in the notebook cell; when re-pasting the file the
                       # 06/12 at 00:10 it went back to 4096 by accident. See amendment 10.
LOTE     = 2
REPLICAS = 6          # fase A
REP_ABL  = 4          # phase B, cell swapped
SALIDA   = "/kaggle/working/identity"
os.makedirs(SALIDA, exist_ok=True)

# --- the 10 compounds, frozen before generating -----------------------------------------
LISTA = {'semilla': 20261205, 'n': 10, 'compuestos': [{'cid': 16745861, 'smiles': 'CCCNC(=O)C1=CC2=C(C=C1)C(=O)C(=C(N2)C3=CC(=CC=C3)Br)O', 'activo': True}, {'cid': 46903135, 'smiles': 'CC1C(=O)N(CCS(=O)(=O)N1CC2=CC=C(C=C2)C3=CC(=C(C=C3)Cl)Cl)CC4=CN(N=N4)CCOCOC', 'activo': True}, {'cid': 10692407, 'smiles': 'CCCCCCCCCOCN1C=[N+](C2=CC=CC=C21)CC3=CC=CC=C3.[Cl-]', 'activo': True}, {'cid': 23723852, 'smiles': 'C1CC(CN(C1)CC2=CC=CC=C2F)NC(=O)CCC3=CC(=CC=C3)Cl', 'activo': False}, {'cid': 4435623, 'smiles': 'CC1=CC2=C(C=C1C)NC(=O)C(=C2)CCNC(=O)C3=CC=C(C=C3)S(=O)(=O)N4CCCC4', 'activo': False}, {'cid': 940768, 'smiles': 'CCOC1=CC=CC=C1N/C=C(\\C#N)/C2=NC3=CC=CC=C3N2C', 'activo': False}, {'cid': 298474, 'smiles': 'CCOCC1=C(C(=O)NC(=C1)C)C#N', 'activo': False}, {'cid': 16012574, 'smiles': 'CC1=CC(=NC2=NN3C(=C(C(=NC3=C12)C)CCC(=O)NC4=CC(=C(C=C4OC)OC)Cl)C)C', 'activo': False}, {'cid': 2231873, 'smiles': 'CC1=C(SC(=C1C(=O)OC)N)C(=O)NCCC2=CC=CC=C2', 'activo': True}, {'cid': 904031, 'smiles': 'CCOC1=CC=C(C=C1)NC(=O)C2=CC=CC=N2', 'activo': True}], 'sha256': '1103b171349acb63ccead58c0ddcdace95b23d549c6d9e9bd483876f2e5c91b9'}
sello = hashlib.sha256(",".join(str(c["cid"]) for c in LISTA["compuestos"]).encode()).hexdigest()
assert sello == LISTA["sha256"], "the compound list is not the preregistered one"
print(f"{len(LISTA['compuestos'])} compounds · sha256 {sello[:16]} · seed {LISTA['semilla']}")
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
print("contextos listos:", {k: len(v[0].split()) for k, v in CTX.items()}, "genes en Source")

def prompt_de(c, ds):
    src, mgp = CTX[ds]
    pert = (f"Drug name: PubChem CID {c['cid']}\nDrug SMILES: {c['smiles']}\n"
            f"Concentration: {DOSIS} uM")
    return (f"<bos><|turn>user\n{PREAMBLE}\n\n{pert}\n\nSource: {src}\n\n"
            f"Mean Global prediction: {mgp}\nTarget: <turn|>\n<|turn>model\n")

# --- generacion -------------------------------------------------------------------------------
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

# --- the queue: the TWO phases interleaved replicate by replicate ---------------------------------------
# Amendment of 05/12 23:30 (order only; the set of the 100 runs and the analysis do not change).
# Before, the 60 of phase A went first and AFTER them the 40 of phase B, so a crash before
# run 60 left only phase A, which is exactly the question three others have already answered
# (dsugurtuna, irshad0819, auditcell). Interleaved, any stop leaves both arms
# balanced and B3 -- the only question with no owner -- can be read from replicate 0.
cola = []
for rep in range(max(REPLICAS, REP_ABL)):
    if rep < REPLICAS:                                        # fase A
        for c in LISTA["compuestos"]:
            cola.append({"c": c, "ds": "tahoe", "rep": rep, "cond": "normal"})
    if rep < REP_ABL:                                         # phase B, cell swapped
        for c in LISTA["compuestos"]:
            cola.append({"c": c, "ds": "k562", "rep": rep, "cond": "cell_swapped"})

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
        reg = {"compuesto": str(t["c"]["cid"]), "cid": t["c"]["cid"], "activo": t["c"]["activo"],
               "replica": t["rep"], "condicion": t["cond"], "dataset": t["ds"],
               "tokens": n, "termino": termino, "max_new_tokens": TOKENS,
               "temperatura": 0.7, "cuantizacion": "bf16", "revision": REVISION,
               "alternancia": round(alternancia(txt), 4), "salida": txt}
        tmp = f"{SALIDA}/.{nombre(t)}.tmp"
        json.dump(reg, open(tmp, "w", encoding="utf-8"), ensure_ascii=False)
        os.replace(tmp, f"{SALIDA}/{nombre(t)}")      # atomico: nunca deja medio fichero
        print(f"  {t['c']['cid']:>9} {t['cond']:<16} rep{t['rep']} {n:>5} tok "
              f"{'end' if termino else 'CUT':<8} alt={reg['alternancia']:.2f}", flush=True)
    print(f"  --- {k+len(trozo)}/{len(pend)} · {(time.time()-t0)/60:.1f} min per batch", flush=True)

print("TERMINADO", flush=True)
