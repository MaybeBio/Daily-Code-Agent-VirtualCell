"""Detail of specific GSEs: supplementary files and sample titles."""
import json, re, sys, time, urllib.parse, urllib.request

UA = "geo-inventory-script/1.0"
GSES = sys.argv[1].split(",")


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for i in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            if i == 3:
                return ""
            time.sleep(2 + 3 * i)


out = {}
for g in GSES:
    txt = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=brief")
    supp = re.findall(r"!Series_supplementary_file = (\S+)", txt)
    title = re.findall(r"!Series_title = (.+)", txt)
    summ = re.findall(r"!Series_summary = (.+)", txt)
    design = re.findall(r"!Series_overall_design = (.+)", txt)
    typ = re.findall(r"!Series_type = (.+)", txt)
    # titulos de muestras
    txt2 = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=gsm&form=text&view=brief")
    stitles = re.findall(r"!Sample_title = (.+)", txt2)
    chars = sorted(set(re.findall(r"!Sample_characteristics_ch1 = (.+)", txt2)))
    out[g] = {
        "titulo": title[0] if title else "",
        "tipo": typ,
        "resumen": " ".join(summ)[:1200],
        "diseno": " ".join(design)[:1200],
        "supp": [s.rsplit("/", 1)[-1] for s in supp],
        "n_muestras": len(stitles),
        "muestras": stitles[:60],
        "caracteristicas": chars[:60],
    }
    print(g, "ok", len(supp), "supp,", len(stitles), "muestras", file=sys.stderr)
    time.sleep(0.5)

json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), ensure_ascii=False, indent=1)
