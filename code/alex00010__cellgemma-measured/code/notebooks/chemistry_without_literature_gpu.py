# ============================================================================================
# CHEMISTRY WITHOUT LITERATURE  -  preregistrations/chemistry-without-literature.md  -  06/12/2026, 19:30
# REPLICATE of the pairs study (rho = +0,382, p = 0,019) in 24 INDEPENDENT compounds, with
# three conditions checked before freezing the list: none is in Tahoe-100M, none
# has a proper name in PubChem (only registry codes) and none was used before.
# 12 pairs, Tanimoto within 0,413-0,817, between pairs up to 0,403: the chemical axis ends up
# CONTINUOUS from 0,04 to 0,82, without the gap of the previous study. That is 276 pairs, not 66.
# All ACTIVE in ATXN2-luc on purpose: in this sampling the high-Tanimoto pairs are
# always active-active, so mixing classes would put the class stuck to the main axis.
# 24 x 6 replicates = 144 runs, ~7,4 h. Same setup as the previous one (tahoe, cells[0],
# turn wrapper, 1.024 tokens, temperature 0,7, bf16) so that the replicate is a replicate.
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
SALIDA   = "/kaggle/working/sinlit"
os.makedirs(SALIDA, exist_ok=True)

# --- the 12 compounds (6 pairs), frozen before generating --------------------------
LISTA = json.loads(r'''{"ensayo": "chemistry-sin-literatura", "fecha": "2026-12-06", "n": 24, "compuestos": [{"cid": 53299516, "smiles": "CCCCNC1=C(N=C2N1C=C(C=C2)C)C3=CC(=C(C=C3)OC)SC4CCCCC4.C(=O)(C(F)(F)F)O", "activo": true, "pareja": "P01"}, {"cid": 56603524, "smiles": "COC1=CC=C(C=C1)C2=C(C=CC(=C2)C3=C(N4C=CC=CC4=N3)NCC5=CC=CC=C5)OC.C(=O)(C(F)(F)F)O", "activo": true, "pareja": "P01"}, {"cid": 135498005, "smiles": "CC1=CC(=NC(=N1)SC)OCC(=O)N/N=C/C2=CC=CC=C2O", "activo": true, "pareja": "P02"}, {"cid": 6897174, "smiles": "C1=CC=C(C=C1)OCC(=O)N/N=C/C2=CC=CC3=C2N=CC=C3", "activo": true, "pareja": "P02"}, {"cid": 135401349, "smiles": "COC1=CC=CC=C1N(CC(=O)N/N=C/C2=C(C=CC3=CC=CC=C32)O)S(=O)(=O)C", "activo": true, "pareja": "P03"}, {"cid": 135505315, "smiles": "C1=CC=C2C(=C1)C=CC(=C2/C=N/NC(=O)CCSC3=NC4=CC=CC=C4S3)O", "activo": true, "pareja": "P03"}, {"cid": 135468566, "smiles": "CC1=CC(=NC2=CC=CC=C12)SCC(=O)N/N=C/C3=C(C=C(C=C3)O)O", "activo": true, "pareja": "P04"}, {"cid": 135512438, "smiles": "CC1=CC(=C(C=C1Br)C)SCC(=O)N/N=C/C2=C(C=C(C=C2)O)O", "activo": true, "pareja": "P04"}, {"cid": 7314608, "smiles": "CC1=CC(=C(C=C1)C)/C=C/C(=O)C2=C(C(=O)C=CC=C2)O", "activo": true, "pareja": "P05"}, {"cid": 8219205, "smiles": "C1=CC=C(C(=C1)/C=C/C(=O)C2=C(C(=O)C=CC=C2)O)Cl", "activo": true, "pareja": "P05"}, {"cid": 1335223, "smiles": "CCC1=CC=C(C=C1)/C=C\\2/C(=O)N(C(=S)S2)CCCC(=O)NC3=CC=CC=N3", "activo": true, "pareja": "P06"}, {"cid": 1346792, "smiles": "CC1=CC=C(C=C1)/C=C\\2/C(=O)N(C(=S)S2)CCCC(=O)NC3=CN=CC=C3", "activo": true, "pareja": "P06"}, {"cid": 53300859, "smiles": "CC1=C(C=CC(=C1)OCCCN2CCC(CC2)C(C3=CC=CC=C3)(C4=CC=CC=C4)O)Br.C(=O)(C(F)(F)F)O", "activo": true, "pareja": "P07"}, {"cid": 53300860, "smiles": "C1CCC2=C(C1)C=CC(=C2)OCCCN3CCC(CC3)C(C4=CC=CC=C4)(C5=CC=CC=C5)O.C(=O)(C(F)(F)F)O", "activo": true, "pareja": "P07"}, {"cid": 16031865, "smiles": "CC(=O)N1CCCC2=C1C=CC(=C2)S(=O)(=O)N3CCCC(C3)C(=O)N4CCN(CC4)C5=CC=CC=C5OC", "activo": true, "pareja": "P08"}, {"cid": 16031868, "smiles": "CC(=O)N1CCCC2=C1C=CC(=C2)S(=O)(=O)N3CCCC(C3)C(=O)N4CCN(CC4)C5=CC(=CC=C5)Cl", "activo": true, "pareja": "P08"}, {"cid": 135871457, "smiles": "CC1=C([C@@H](NC(=NCC2=CC(=CC=C2)C(F)(F)F)N1CC3=CC=CC=C3)C4=CC(=CC=C4)C(F)(F)F)C(=O)OC", "activo": true, "pareja": "P09"}, {"cid": 135871474, "smiles": "CC1=C([C@@H](NC(=NCCC2=CC=CC=N2)N1CC3=CC=CC=C3)C4=CC(=CC=C4)C(F)(F)F)C(=O)OC", "activo": true, "pareja": "P09"}, {"cid": 135401294, "smiles": "CC1=CC(=C(C=C1)C(C)C)OCC2=CC=C(C=C2)C(=O)N/N=C/C3=C(C(=CC=C3)O)O", "activo": true, "pareja": "P10"}, {"cid": 135521587, "smiles": "CC1=CC(=C(C=C1)C(C)C)OCC2=CC=C(C=C2)C(=O)N/N=C/C3=C(C=C(C=C3)O)O", "activo": true, "pareja": "P10"}, {"cid": 46902324, "smiles": "C[C@@H]([C@@H]1CN2CCC3=C([C@@H]2C[C@@H]1N(C)C(=O)NC4=CC(=CC(=C4)Cl)Cl)NC5=C3C=C(C=C5)C6=CC7=C(C=C6)OCO7)O", "activo": true, "pareja": "P11"}, {"cid": 46902325, "smiles": "C[C@@H]([C@@H]1CN2CCC3=C([C@@H]2C[C@@H]1N(C)C(=O)NC4=CC=C(C=C4)OC)NC5=C3C=C(C=C5)C6=CC7=C(C=C6)OCO7)O", "activo": true, "pareja": "P11"}, {"cid": 44142441, "smiles": "CN1C=NC=C1C2=C(C3=C(N2C)C=CC(=C3)C4=CN=C(C=C4)OC)C#CC5=CC(=CC(=C5)OC)OC", "activo": true, "pareja": "P12"}, {"cid": 44142442, "smiles": "CN1C=NC=C1C2=C(C3=C(N2C)C=CC(=C3)C4=CN=C(N=C4)OC)C#CC5=CC(=CC(=C5)OC)OC", "activo": true, "pareja": "P12"}], "sha256": "3468e4faf8aace69f76e95369a926537f244ac562e017967bf5564da3cb4e99a"}''')
# ^ JSON literal loaded with json.loads, not a Python dict: it carried true/false and in
# Python that is a NameError. Caught on 06/12 at 11:26 BEFORE launching; the script would have
# died on this line. Checked field by field against results/chemistry_pair_list.json.
sello = hashlib.sha256(",".join(str(c["cid"]) for c in LISTA["compuestos"]).encode()).hexdigest()
assert sello == LISTA["sha256"], "the compound list is not the preregistered one"
print(f"{len(LISTA['compuestos'])} compounds in {len(LISTA['compuestos'])//2} pairs · sha256 {sello[:16]}")
assert len(LISTA["compuestos"]) == 24, "the list is not 24 compounds"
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

def distintos(txt):
    """Fraction of DISTINCT genes. THIS is the degeneracy criterion of the repo, not
    alternation: on 06/12 it was found that filtering by alternation >= 0,95 threw out exactly the
    WELL-formed runs (with the turn wrapper the output is an ordered list with the
    two signs intermixed, alternation ~1,0). The degenerate loop REPEATS genes. It is kept
    here so that nobody goes back to filtering by alternation when analyzing this."""
    g = [x.upper() for _s, x in ALT.findall(txt or "")]
    return len(set(g)) / len(g) if g else 0.0

# --- the queue, interleaved by replicate -------------------------------------------------------
# r0 of the 24, then r1... If the session cuts off, the 24 columns stay equally full and the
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
# The 6.4 was minutes per BATCH, not per run: with LOTE=2 this line doubled the estimate
# (it said 15.4 h for 144 runs when the pace measured on 06/12 gives 7.4). Fixed.
print(f"{len(pend)} runs left to do of {len(cola)}  "
      f"(~{len(pend)/LOTE*6.2/60:.1f} h at the rate measured on 06/12: 6.2 min per batch of {LOTE})",
      flush=True)

for k in range(0, len(pend), LOTE):
    t0 = time.time(); trozo = pend[k:k + LOTE]
    for t, (txt, n, termino) in zip(trozo, generar(trozo)):
        if txt is None: continue
        reg = {"compuesto": str(t["c"]["cid"]), "cid": t["c"]["cid"], "activo": t["c"]["activo"], "pareja": t["c"]["pareja"],
               "replica": t["rep"], "condicion": t["cond"], "dataset": t["ds"],
               "tokens": n, "termino": termino, "max_new_tokens": TOKENS,
               "temperatura": 0.7, "cuantizacion": "bf16", "revision": REVISION,
               "alternancia": round(alternancia(txt), 4),
               "distintos": round(distintos(txt), 4),   # <- the good criterion
               "salida": txt}
        tmp = f"{SALIDA}/.{nombre(t)}.tmp"
        json.dump(reg, open(tmp, "w", encoding="utf-8"), ensure_ascii=False)
        os.replace(tmp, f"{SALIDA}/{nombre(t)}")      # atomico: nunca deja medio fichero
        print(f"  {t['c']['cid']:>9} {t['cond']:<16} rep{t['rep']} {n:>5} tok "
              f"{'end' if termino else 'CUT':<8} alt={reg['alternancia']:.2f}", flush=True)
    print(f"  --- {k+len(trozo)}/{len(pend)} · {(time.time()-t0)/60:.1f} min per batch", flush=True)

print("TERMINADO", flush=True)
