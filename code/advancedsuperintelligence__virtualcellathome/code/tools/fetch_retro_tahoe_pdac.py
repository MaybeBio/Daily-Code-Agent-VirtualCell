"""Update frozen pdac_panel.json with retrospective Tahoe-100M plate5 Furosemide 0.5 uM measured DE."""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

SIG_UP = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TACSTD2", "CD276"]
SIG_DN = ["MYC", "ODC1", "LDHA", "PKM", "CAD", "IMPDH2", "MCL1"]
SIG_STRESS = ["HSPA1A", "HSPA1B", "HSPA5", "HSPA6", "HSP90AA1", "HSPH1", "DNAJB1", "BAG3", "DDIT3", "ATF3", "ATF4", "GDF15", "SQSTM1", "HMOX1"]
SIG_ESCAPE = ["CD274"]
SIG_ALL = SIG_UP + SIG_DN + SIG_STRESS + SIG_ESCAPE


def score_lfc(lfc_map: dict[str, float]) -> tuple[float, int]:
    rep = sum(1 for g in SIG_ALL if g in lfc_map)
    u_up = sum(lfc_map.get(g, 0.0) for g in SIG_UP) / len(SIG_UP)
    u_dn = sum(lfc_map.get(g, 0.0) for g in SIG_DN) / len(SIG_DN)
    u_st = sum(lfc_map.get(g, 0.0) for g in SIG_STRESS) / len(SIG_STRESS)
    u_es = sum(lfc_map.get(g, 0.0) for g in SIG_ESCAPE) / len(SIG_ESCAPE)
    return round(u_up - u_dn - 0.35 * max(0.0, u_st) - 0.35 * max(0.0, u_es), 4), rep


def main() -> None:
    p = Path(__file__).resolve().parent.parent / "worker/public/assets/data/pdac_panel.json"
    data = json.loads(p.read_text(encoding="utf-8"))
    by_line = {}
    for line in data["baselines"]:
        depmap = line["depmap_id"]
        name = line["cell_context"]
        lfc_map: dict[str, float] = {}
        n_trt = None
        n_ctrl = None
        for chunk in (SIG_ALL[:15], SIG_ALL[15:]):
            clause = " OR ".join(f'"gene_name"=\'{g}\'' for g in chunk)
            where = f'"drug"=\'Furosemide\' AND "Cell_ID_DepMap"=\'{depmap}\' AND "plate"=\'5\' AND ({clause})'
            q = urllib.parse.urlencode({
                "dataset": "tahoebio/Tahoe-100M",
                "config": "pseudobulk_differential_expression",
                "split": "train",
                "where": where,
                "offset": 0,
                "length": 100,
            })
            url = f"https://datasets-server.huggingface.co/filter?{q}"
            for attempt in range(4):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-RetroFetch/1.0"})
                    res = json.loads(urllib.request.urlopen(req, timeout=45).read().decode("utf-8"))
                    for item in res.get("rows") or []:
                        row = item.get("row") or item
                        g = str(row.get("gene_name") or "").upper()
                        val = row.get("log2FoldChange")
                        if g and val is not None:
                            lfc_map[g] = round(float(val), 4)
                        if n_trt is None and row.get("n_cells_trt") is not None:
                            n_trt = int(row["n_cells_trt"])
                        if n_ctrl is None and row.get("n_cells_ctrl") is not None:
                            n_ctrl = int(row["n_cells_ctrl"])
                    break
                except Exception as exc:
                    if attempt == 3:
                        print(f"[warn] {name} failed: {exc}")
                    else:
                        time.sleep(1.5 * (attempt + 1))
        sc, rep = score_lfc(lfc_map)
        by_line[name] = {
            "depmap_id": depmap,
            "plate": "plate5",
            "dose_uM": 0.5,
            "n_cells_trt": n_trt,
            "n_cells_ctrl": n_ctrl,
            "score": sc,
            "reported_genes": rep,
            "lfc_map": lfc_map,
        }
        print(f"Retrospective Tahoe plate5 Furosemide 0.5 uM | {name} ({depmap}): score={sc:+.4f} ({rep}/29 genes, trt={n_trt}, ctrl={n_ctrl})")

    valid = [v["score"] for v in by_line.values() if v["reported_genes"] > 0]
    retro_obj = {
        "available": len(valid) > 0,
        "three_line_mean_score": round(sum(valid) / len(valid), 4) if valid else None,
        "by_line": by_line,
        "note": "Tahoe-100M plate5 pseudobulk DE at 0.5 uM (in-training retrospective ref, NOT independent validation)",
    }
    for d in data["drug_summary"]:
        if d["compound"] == "Furosemide":
            d["retrospective_tahoe_plate5"] = retro_obj

    p.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print("Updated pdac_panel.json! 3-line retrospective mean:", retro_obj["three_line_mean_score"])


if __name__ == "__main__":
    main()
