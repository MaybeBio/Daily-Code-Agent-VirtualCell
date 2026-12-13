"""HPA rna_single_cell_type.tsv -> one JSON per cell type in the format of preflight.py.
Usage: python -I hpa_a_perfil.py <tsv> <output_folder>
Repeated gene names (several ENSG) keep the maximum value.
"""
import sys, json, os, csv
tsv, out = sys.argv[1], sys.argv[2]
QUIERO = {"brain excitatory neurons": "neurona_excitatoria",
          "brain inhibitory neurons": "neurona_inhibitoria",
          "astrocytes": "astrocito",
          "microglia": "microglia",
          "oligodendrocytes": "oligodendrocito"}
acc = {v: {} for v in QUIERO.values()}
with open(tsv, encoding="utf-8", newline="") as fh:
    r = csv.reader(fh, delimiter="\t"); next(r)
    for fila in r:
        if len(fila) < 4: continue
        ct = QUIERO.get(fila[2])
        if not ct: continue
        g = fila[1].strip().upper()
        try: x = float(fila[3])
        except ValueError: continue
        if g: acc[ct][g] = max(acc[ct].get(g, 0.0), x)
for ct, d in acc.items():
    gs = sorted(d)
    p = os.path.join(out, f"hpa_{ct}.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"genes": gs, "expression": [d[g] for g in gs],
                   "fuente": "Human Protein Atlas rna_single_cell_type.tsv (nCPM)",
                   "tipo_celular": ct}, fh)
    pos = sum(1 for g in gs if d[g] > 0)
    print(f"{ct:24s} {len(gs)} genes · {pos} with value > 0 · max {max(d.values()):.1f}")
