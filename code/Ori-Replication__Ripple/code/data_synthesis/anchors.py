"""Unified authoritative public biological anchor loader and GPT-6.2-Astra client for MechCell v5.

Loads 100% public, test-leakage-free biological anchors:
  1. HGNC protein-coding gene table (symbols, names, gene families, locations)
  2. Human GOA + go-basic.obo (high-specificity BP/MF/CC terms)
  3. CollecTRI human signed TF -> target regulons (ranked by curation_effort)
  4. CORUM (Enrichr GMT) + EBI ComplexPortal human protein complexes
  5. MSigDB Hallmark (49 canonical pathways) + Reactome (1,817 pathways) + TRRUST
  6. Tahoe small-molecule drug metadata (SMILES, curated targets, MoA)
  7. Strict No-KD evaluation control holdouts (63 genes, 10 drugs) preserved from v4
"""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import re
import socket
import time
import urllib.error
import urllib.request
from typing import Any

# Force IPv4 to avoid intermittent IPv6 route errors in container
_orig_getaddrinfo = socket.getaddrinfo
def _ipv4_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        res = _orig_getaddrinfo(host, port, socket.AF_INET, type, proto, flags)
        if res:
            return res
    except OSError:
        pass
    return _orig_getaddrinfo(host, port, family, type, proto, flags)
socket.getaddrinfo = _ipv4_getaddrinfo

ROOT = Path(__file__).resolve().parents[1]
ANCHOR_DIR = ROOT / "data/bio_anchors_v5"
HGNC_PATH = ROOT / "data/metadata/gene_with_protein_product.txt"
OBO_PATH = ROOT / "evaluation/go_data/go-basic.obo"
GAF_PATH = ROOT / "evaluation/go_data/goa_human.gaf.gz"
V4_GENE_META = ROOT / "data/bio_knowledge_v4/genes_broad_2500.pool_meta.json"
V4_DRUG_META = ROOT / "data/bio_knowledge_v4/drugs_tahoe_369.pool_meta.json"
TAHOE_DRUG_META = Path(os.environ.get("TAHOE_DRUG_META", str(ROOT / "data/metadata/drug_metadata.parquet")))

# Forbidden benchmark / dataset names for general (cell-line-independent) knowledge modules
FORBIDDEN_DATASET_RE = re.compile(
    r"\b(Perturb-seq|Tahoe-100M|X-Atlas|Replogle|Arc PIE|full_census)\b",
    re.IGNORECASE,
)
FORBIDDEN_CL_RE = re.compile(
    r"\b(HCT116|HEK293T|K562|RPE1|HEPG2|JURKAT|A549|HT-29|SW480|HCT15|BT-474|PANC-1|LOX-IMVI|A-172|A498|PERTURB-SEQ|TAHOE)\b",
    re.IGNORECASE,
)


def load_envrc_vars() -> dict[str, str]:
    """Read API credentials from environment variables (or optional local .env file)."""
    env_vars = dict(os.environ)
    dotenv = ROOT / ".env"
    if dotenv.exists():
        for ln in dotenv.read_text(encoding="utf-8", errors="ignore").splitlines():
            ln = ln.strip()
            if ln.startswith("export "):
                ln = ln[7:].strip()
            if "=" in ln and not ln.startswith("#"):
                k, _, v = ln.partition("=")
                k = k.strip()
                v = v.strip().strip("'\"")
                if k and k not in env_vars:
                    env_vars[k] = v
    return env_vars


def load_no_kd_holdouts() -> tuple[set[str], set[str]]:
    gmeta = json.loads(V4_GENE_META.read_text(encoding="utf-8"))
    dmeta = json.loads(V4_DRUG_META.read_text(encoding="utf-8"))
    no_kd_genes = {g.strip().upper() for g in gmeta["heldout_no_kd_genes"]}
    no_kd_drugs = {d.strip().lower() for d in dmeta["heldout_no_kd_drugs"]}
    return no_kd_genes, no_kd_drugs


def load_hgnc_metadata(path: Path = HGNC_PATH) -> dict[str, dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sym = str(row.get("symbol", "")).strip().upper()
            if not sym:
                continue
            meta[sym] = {
                "symbol": str(row.get("symbol", "")).strip(),
                "name": str(row.get("name", "")).strip(),
                "gene_group": str(row.get("gene_group", "")).strip().replace('"', ""),
                "location": str(row.get("location", "")).strip(),
                "aliases": str(row.get("alias_symbol", "") or "").strip().replace('"', ""),
                "prev_symbols": str(row.get("prev_symbol", "") or "").strip().replace('"', ""),
            }
    return meta


def load_gmt(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    if not path.exists():
        return sets
    with path.open(encoding="utf-8", errors="replace") as f:
        for raw in f:
            parts = [p.strip() for p in raw.rstrip("\n").split("\t")]
            if len(parts) < 3 or not parts[0]:
                continue
            name = parts[0]
            genes = [g.upper() for g in parts[2:] if g]
            if genes:
                sets[name] = genes
    return sets


def load_collectri(
    hgnc_upper: set[str],
    path: Path = ANCHOR_DIR / "collectri_human.tsv",
) -> dict[str, dict[str, list[tuple[int, str]]]]:
    """Return {TF: {'up': [(effort, target), ...], 'down': [(effort, target), ...]}} sorted desc by curation_effort."""
    by_tf: dict[str, dict[str, dict[str, int]]] = defaultdict(lambda: {"up": {}, "down": {}})
    if not path.exists():
        return {}
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            src = str(row.get("source_genesymbol", "")).strip().upper()
            tgt = str(row.get("target_genesymbol", "")).strip().upper()
            if not src or tgt not in hgnc_upper:
                continue
            try:
                eff = int(float(row.get("curation_effort", 1) or 1))
            except ValueError:
                eff = 1
            is_stim = str(row.get("is_stimulation", "")).lower() == "true"
            is_inh = str(row.get("is_inhibition", "")).lower() == "true"
            if is_stim and not is_inh:
                by_tf[src]["up"][tgt] = max(by_tf[src]["up"].get(tgt, 0), eff)
            elif is_inh and not is_stim:
                by_tf[src]["down"][tgt] = max(by_tf[src]["down"].get(tgt, 0), eff)
            elif is_stim:
                by_tf[src]["up"][tgt] = max(by_tf[src]["up"].get(tgt, 0), eff)

    out: dict[str, dict[str, list[tuple[int, str]]]] = {}
    for tf, d in by_tf.items():
        out[tf] = {
            "up": sorted(((e, g) for g, e in d["up"].items()), key=lambda x: (-x[0], x[1])),
            "down": sorted(((e, g) for g, e in d["down"].items()), key=lambda x: (-x[0], x[1])),
        }
    return out


def load_corum_gene_index(
    hgnc_upper: set[str],
    path: Path = ANCHOR_DIR / "corum_enrichr.gmt",
) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    """Return (complex_to_genes, gene_to_complex_names)."""
    c2g = load_gmt(path)
    clean_c2g: dict[str, list[str]] = {}
    g2c: dict[str, list[str]] = defaultdict(list)
    for cname, genes in c2g.items():
        valid = [g for g in genes if g in hgnc_upper]
        if len(valid) >= 2:
            clean_c2g[cname] = valid
            for g in valid:
                g2c[g].append(cname)
    # sort complexes per gene by specificity (smaller complex first)
    for g in g2c:
        g2c[g].sort(key=lambda c: (len(clean_c2g[c]), c))
    return clean_c2g, dict(g2c)


def load_pathway_indexes(
    hgnc_upper: set[str],
) -> tuple[dict[str, list[str]], dict[str, list[str]], dict[str, list[str]]]:
    """Return (hallmarks, reactome, gene_to_hallmarks)."""
    hallmarks = {
        k: [g for g in v if g in hgnc_upper]
        for k, v in load_gmt(ANCHOR_DIR / "msigdb_hallmark_2020.gmt").items()
    }
    reactome = {
        k: [g for g in v if g in hgnc_upper]
        for k, v in load_gmt(ANCHOR_DIR / "reactome_2022.gmt").items()
    }
    g2h: dict[str, list[str]] = defaultdict(list)
    for hname, gs in hallmarks.items():
        for g in gs:
            g2h[g].append(hname)
    return hallmarks, reactome, dict(g2h)


def load_gene_go_anchors(
    target_genes: set[str],
    gaf_path: Path = GAF_PATH,
    obo_path: Path = OBO_PATH,
    max_per_ns: int = 4,
) -> dict[str, dict[str, Any]]:
    ns_map = {"biological_process": "BP", "molecular_function": "MF", "cellular_component": "CC"}
    term_info: dict[str, tuple[str, str]] = {}
    cur_id = cur_name = cur_ns = ""
    obsolete = False

    def flush() -> None:
        if cur_id and cur_name and cur_ns and not obsolete:
            term_info[cur_id] = (cur_name, cur_ns)

    with obo_path.open(encoding="utf-8") as f:
        for raw in f:
            ln = raw.strip()
            if ln == "[Term]":
                flush()
                cur_id = cur_name = cur_ns = ""
                obsolete = False
            elif ln.startswith("id: GO:"):
                cur_id = ln[4:].strip()
            elif ln.startswith("name: "):
                cur_name = ln[6:].strip()
            elif ln.startswith("namespace: "):
                cur_ns = ns_map.get(ln[11:].strip(), "")
            elif ln == "is_obsolete: true":
                obsolete = True
    flush()

    term_gene_cnt: Counter[str] = Counter()
    gene_terms: dict[str, set[str]] = defaultdict(set)
    gene_uniprot_desc: dict[str, str] = {}
    opener = gzip.open if gaf_path.suffix == ".gz" else open
    with opener(gaf_path, "rt", encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or row[0].startswith("!") or len(row) < 11:
                continue
            if "NOT" in row[3].split("|"):
                continue
            sym = row[2].strip().upper()
            gid = row[4].strip()
            if not sym or gid not in term_info:
                continue
            term_gene_cnt[gid] += 1
            if sym in target_genes:
                gene_terms[sym].add(gid)
                if sym not in gene_uniprot_desc and row[9].strip():
                    gene_uniprot_desc[sym] = row[9].strip()

    anchors: dict[str, dict[str, Any]] = {}
    for sym in target_genes:
        by_ns: dict[str, list[tuple[int, str]]] = {"BP": [], "MF": [], "CC": []}
        for gid in gene_terms.get(sym, ()):
            cnt = term_gene_cnt[gid]
            if cnt > 1500:
                continue
            tname, ns = term_info[gid]
            by_ns[ns].append((cnt, tname))
        for ns in ("BP", "MF", "CC"):
            if not by_ns[ns]:
                for gid in gene_terms.get(sym, ()):
                    tname, gns = term_info[gid]
                    if gns == ns and term_gene_cnt[gid] <= 5000:
                        by_ns[ns].append((term_gene_cnt[gid], tname))
            by_ns[ns].sort(key=lambda x: (x[0], x[1]))
        anchors[sym] = {
            "uniprot_name": gene_uniprot_desc.get(sym, ""),
            "BP": [name for _, name in by_ns["BP"][:max_per_ns]],
            "MF": [name for _, name in by_ns["MF"][:max_per_ns]],
            "CC": [name for _, name in by_ns["CC"][:max_per_ns]],
        }
    return anchors


def call_astra(
    system_prompt: str,
    user_prompt: str,
    model: str = "gpt-6.2-astra",
    reasoning_effort: str = "medium",
    max_tokens: int = 8192,
    temperature: float | None = None,
    timeout: int = 300,
    retries: int = 4,
) -> tuple[str, dict[str, Any]]:
    env = load_envrc_vars()
    base_url = env.get("OPENAI_BASE_URL", "").strip()
    api_key = env.get("OPENAI_API_KEY", "").strip()
    if not base_url or not api_key:
        raise RuntimeError("Set OPENAI_BASE_URL and OPENAI_API_KEY in your environment (or .env) to run teacher synthesis.")

    url = base_url.rstrip("/")
    if not url.endswith("/chat/completions"):
        url = f"{url}/chat/completions" if url.endswith("/v1") else f"{url}/v1/chat/completions"

    payload: dict[str, Any] = {
        "model": model,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ],
        "max_tokens": max_tokens,
    }
    if reasoning_effort:
        payload["reasoning_effort"] = reasoning_effort
    if temperature is not None:
        payload["temperature"] = temperature

    data = json.dumps(payload).encode("utf-8")
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    last_err: Exception | None = None
    for attempt in range(retries):
        req = urllib.request.Request(
            url,
            data=data,
            headers={
                "Authorization": f"Bearer {api_key}",
                "Content-Type": "application/json",
                "User-Agent": "MechCellSynth/5.0",
            },
            method="POST",
        )
        try:
            with opener.open(req, timeout=timeout) as resp:
                body = json.loads(resp.read().decode("utf-8"))
            content = body["choices"][0]["message"]["content"]
            usage = body.get("usage", {})
            return content, usage
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code in (401, 403):
                body = exc.read().decode(errors="replace")[:300]
                raise RuntimeError(f"Fatal HTTP {exc.code} (no retry): {body}") from exc
            wait = min(30.0, 2.5 * (2 ** attempt))
            time.sleep(wait)
        except (urllib.error.URLError, TimeoutError, KeyError, json.JSONDecodeError, OSError) as exc:
            last_err = exc
            wait = min(30.0, 2.5 * (2 ** attempt))
            time.sleep(wait)
    raise RuntimeError(f"call_astra failed after {retries} attempts: {last_err}")


def parse_json_array(raw: str) -> list[dict[str, Any]]:
    txt = raw.strip()
    if txt.startswith("```"):
        txt = re.sub(r"^```(?:json)?\s*", "", txt)
        txt = re.sub(r"\s*```$", "", txt)
    start = txt.find("[")
    end = txt.rfind("]")
    if start < 0 or end <= start:
        raise ValueError("No JSON array found in response")
    arr = json.loads(txt[start : end + 1])
    if not isinstance(arr, list):
        raise ValueError("Parsed JSON is not a list")
    return arr


def sanitize_hgnc_list(genes: Any, hgnc_upper: set[str], max_n: int = 20) -> list[str]:
    if not isinstance(genes, list):
        return []
    out: list[str] = []
    for g in genes:
        s = str(g).strip().upper()
        if s in hgnc_upper and s not in out:
            out.append(s)
            if len(out) >= max_n:
                break
    return out
