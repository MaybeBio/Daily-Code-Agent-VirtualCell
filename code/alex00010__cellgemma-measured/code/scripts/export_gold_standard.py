"""Converts OUR runs (results/.../r_*.json) into the table that `score_gold_standard.py`
eats:  question,gene,up,down,n

Gold standard rule (Chai & Karniadakis): only the answers that **the model finished on its
own** (`termino: true`) count. An answer cut by the token cap decodes badly and its tail has
the sign inverted, so it is discarded, not fixed.

  .venv/Scripts/python.exe -I scripts/export_gold_standard.py <runs_folder> <output.csv> \
      --question "KLF1 knockdown=KLF1" --question "GATA1 knockdown=GATA1" --genes HBG1,HBG2

`--question "<gold label>=<value of `compuesto` in our JSON>"` matches each gold standard
question with the runs that answer it.

AUTOMATIC MODE (06/12/2026), for the runs that already carry the gold label, such as those
of the globin notebook:

  .venv/Scripts/python.exe -I scripts/export_gold_standard.py <folder> <output.csv>       --gold third_party_data/zhaojie-bench

Without --question, the questions come from the `pregunta` field (Spanish key, as stored) of the `gold_*.json` in the folder;
without --genes, the genes are decided by the GOLD STANDARD (`ground_truth.json`) for those questions,
which is who has to decide them, not me.
"""
import csv, glob, json, os, re, sys

# --all: the preregistration asks for TWO figures, "with all" and "only with those that closed on their own", and that
# if they differ both be given and none chosen. Without the flag the second rules, which is the rule of the
# patron oro ("respuestas completas").
TODAS = "--all" in sys.argv

TOKEN = re.compile(r"([+-])([A-Z0-9][A-Z0-9._-]*)")


def firmas(carpeta, cual):
    """-> list of (names_up, names_down) per COMPLETE run of that perturber.

    CAREFUL with `termino`: when generating BY BATCHES that flag is BROKEN (short sequences
    are padded with <pad> and end up marked as cut). Here it is used as is, so the
    runs passed in have to come from a BATCH 1 generation -- like those of the
    notebook `notebooks/cellgemma_globin_gold.ipynb` -- or carry the flag already rebuilt from
    the text, as `control_discordant_v2.py` does.
    """
    out, cortadas = [], 0
    ficheros = (sorted(glob.glob(os.path.join(carpeta, "r_*.json")))
                + sorted(glob.glob(os.path.join(carpeta, "gold_*.json"))))
    for f in ficheros:
        d = json.load(open(f, encoding="utf-8"))
        # `gold_*.json` carries the gold standard label already set; the old `r_*.json` do not
        quien = d.get("pregunta", d.get("compuesto"))
        if str(quien) != str(cual) and str(d.get("compuesto")) != str(cual):
            continue
        # The `termino` flag in the JSON is BROKEN in the 12 runs with a cap of 8,192 (the normal eos
        # is not EOT and was counted as a cut): 4 of them closed on their own and say False. The
        # preregistration `preregistrations/globin-gold-standard.md` orders it rebuilt from the records,
        # a rule written before having results: `tokens_generados < max_new_tokens` = closed
        # on its own. In the 52 with a cap of 3,072 the two flags agree on all 52.
        cerro = (d.get("tokens_generados", 0) < d.get("max_new_tokens", 10**9)) if d.get("max_new_tokens") else bool(d.get("termino"))
        if not (cerro or TODAS):
            cortadas += 1
            continue
        arriba, abajo = set(), set()
        for s, g in TOKEN.findall(d.get("salida") or ""):
            (arriba if s == "+" else abajo).add(g)
        out.append((arriba, abajo))
    return out, cortadas


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    carpeta, salida = argv[1], argv[2]
    pares = [a.split("=", 1) for a in argv[3:] if "=" in a and not a.startswith("--genes")]
    genes = next((a.split("=", 1)[1] if "=" in a else argv[argv.index(a) + 1]
                  for a in argv if a.startswith("--genes")), "")
    genes = [g for g in re.split(r"[,\s]+", genes) if g]
    pares = [(p.replace("--question", "").strip().strip('"'), c) for p, c in pares]
    oro = next((argv[i + 1] for i, a in enumerate(argv) if a == "--gold" and i + 1 < len(argv)),
               None)

    if not pares:                      # automatic: the questions, from the file itself
        vistas = []
        for f in sorted(glob.glob(os.path.join(carpeta, "gold_*.json"))):
            q = json.load(open(f, encoding="utf-8")).get("pregunta")
            if q and q not in vistas:
                vistas.append(q)
        pares = [(q, q) for q in vistas]
        if pares:
            print("automatic: %d questions in the folder -> %s"
                  % (len(pares), ", ".join(q for q, _ in pares)))
    if not genes and oro:              # automatic: the genes are decided by the GOLD STANDARD
        gt = json.load(open(os.path.join(oro, "ground_truth.json"), encoding="utf-8"))
        quiero = {q for q, _ in pares}
        for pr in gt["pairs"]:
            if pr["question"] in quiero:
                for g in pr["genes"]:
                    if g not in genes:
                        genes.append(g)
        if genes:
            print("automatic: the genes are decided by the gold standard -> %s" % ", ".join(genes))
    if not pares or not genes:
        print("--question or --genes missing (or --gold, to take them from the gold standard)." + chr(10)
              + __doc__)
        return 2

    filas, aviso = [], []
    for pregunta, cual in pares:
        fs, cortadas = firmas(carpeta, cual)
        aviso.append(f"  {pregunta:<24} {len(fs)} complete, {cortadas} cut off (discarded)")
        for g in genes:
            up = sum(g in a for a, _ in fs)
            down = sum(g in b for _, b in fs)
            filas.append({"question": pregunta, "gene": g, "up": up, "down": down, "n": len(fs)})

    with open(salida, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, ["question", "gene", "up", "down", "n"])
        w.writeheader()
        w.writerows(filas)
    print("\n".join(aviso))
    print(f"\n{len(filas)} filas -> {salida}")
    if all(r["n"] == 0 for r in filas):
        print("\nALL the runs are cut: with this token cap the gold standard cannot\n"
              "be scored. It has to be repeated with a high cap (them: 42 of 192 finished with\n"
              "16,384 of context; di-omics: 10 of 20 with 8,192).")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
