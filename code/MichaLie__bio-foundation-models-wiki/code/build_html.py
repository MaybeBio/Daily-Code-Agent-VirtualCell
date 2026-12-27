#!/usr/bin/env python3
"""Build a self-contained reader over the Biological Foundation Models catalogue.

Usage: python3 build_html.py [models_final.json] [docs/index.html]
The page, search and direct links work both offline and on GitHub Pages.
"""
from collections import Counter
from datetime import date
import html
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit

from fair_metadata import build_jsonld, fair_head, load_resource_metadata, publish_fair_artifacts

ROOT = Path(__file__).resolve().parent
MODALITIES = {
    "dna": "DNA / Genome",
    "rna": "RNA",
    "protein": "Protein",
    "complex": "Structure / Complex",
    "molecule": "Small molecule",
    "singlecell": "Single-cell / Omics",
    "spatial": "Spatial / Pathology",
    "multimodal": "Multimodal / Bio-LLM",
    "platform": "Platform / Hub",
    "benchmark": "Benchmark / Dataset",
}
ACCESS = {
    "both": "Code + weights",
    "gated": "Gated / by request",
    "hub": "Model hub",
    "web": "Web / API",
    "paper": "Paper / project",
    "terms": "Detailed terms",
}
AUDITS = {"verified": "Verified", "verified_with_limits": "With limits"}
REASONS = {
    "scope": "Catalogue scope",
    "artifact": "Availability of files",
    "family_identity": "Model family or version",
    "terms": "Terms of use",
    "duplication": "Possible duplicate",
    "multiple": "Several open questions",
}
RESTRICTION = "; non-commercial terms apply to at least one artifact or access route"


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def script_json(value):
    """Keep record text inside its non-executable JSON element."""
    return json.dumps(value, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")


def is_model(row):
    return row["modality"] not in ("platform", "benchmark")


def access_group(row):
    """Index the wording at review. Never infer availability from a link or the word 'weights'."""
    text = " ".join(row["status"].casefold().split())
    brief = text.removesuffix(RESTRICTION)
    if is_model(row) and brief in ("open code + weights", "public code + weights"):
        return "both"
    if re.match(r"^(?:paper(?:/preprint|/project)? only|paper \+ official project page)\b", text):
        return "paper"
    if re.match(r"^(?:web/api(?:/commercial)?|api only|(?:commercial |registration-gated )?"
                r"(?:web server|web/api|hosted service)|hosted (?:server|enterprise access))\b", text):
        return "web"
    if re.match(r"^(?:open code[,;]\s*|(?:open|public) code \+ )?"
                r"(?:gated\b|weights (?:by request|on request|gated)\b)", text):
        return "gated"
    if re.match(r"^model hub\b", text):
        return "hub"
    return "terms"


def record_urls(row):
    urls = set(row["sources"])
    urls.update(link["url"] for group in ("code_links", "paper_links") for link in row[group])
    return urls


def check_route(row, route):
    """Only allow collection destinations, keeping comparisons distinct from name collisions."""
    url = urlsplit(route["url"])
    kind = route["kind"]
    if (not route["label"].strip() or url.scheme != "https" or url.netloc != "michalie.github.io"
            or url.query or any(c.isspace() for c in route["url"])):
        raise ValueError(f"Check collection URL for {row['id']}")
    if kind in {"benchmark", "agent"} and route.get("source") not in record_urls(row):
        raise ValueError(f"Missing comparison source for {row['id']}")
    if kind == "benchmark":
        valid = (row["modality"] == "benchmark" and url.path == "/life-science-benchmarks/index.html"
                 and re.fullmatch("item-[a-z0-9-]+", url.fragment))
    elif kind in {"agent", "different"}:
        valid = (url.path == "/autonomous-stem-agents-wiki/"
                 and re.fullmatch("asa-[a-z0-9]+(?:-[a-z0-9]+)*", url.fragment))
    elif kind == "example":
        valid = url.path == "/life-science-benchmarks/walkthrough.html" and not url.fragment
    elif kind == "risk":
        valid = url.path == "/agent-risk-atlas/" and re.fullmatch("[A-Z][0-9]+", url.fragment)
    else:
        valid = False
    if not valid:
        raise ValueError(f"Review companion address for {row['id']}")


def review_lookup(register):
    """Keep only lookup keys and a short disposition, never the held model or its links."""
    if (register["policy"]["displayed_in_index"] is not False
            or register["record_count"] != len(register["entries"])):
        raise ValueError("Check review register policy or size")
    result = []
    for item in register["entries"]:
        r, review = item["record"], item["review"]
        if (r["audit_state"] != "hold" or review["status"] != "under_review"
                or review["reason_code"] not in REASONS):
            raise ValueError(f"Check held status for {r['id']}")
        result.append({
            "id": r["id"], "name": r["name"], "aliases": r.get("aliases", []),
            "since": date.fromisoformat(review["hold_since"]).isoformat(),
            "reason": REASONS[review["reason_code"]],
        })
    return result


def reader_data(rows, register, links):
    """Check all ID-based reader choices before generating either HTML copy."""
    if set(links) != {"tasks", "routes", "source_notes", "review_pairs"}:
        raise ValueError("Check reader configuration keys")
    held = review_lookup(register)
    records = {row["id"]: row for row in rows}
    pending = {item["id"] for item in held}
    if len(records) != len(rows) or len(pending) != len(held) or pending & records.keys():
        raise ValueError("Check repeated or conflicting record IDs")
    for key in records.keys() | pending:
        if not re.fullmatch(r"bfm-[a-z0-9]+(?:-[a-z0-9]+)*", key):
            raise ValueError(f"Invalid record ID {key}")

    for row in rows:
        key = row["id"]
        if row["modality"] not in MODALITIES or row["audit_state"] not in AUDITS:
            raise ValueError(f"Review catalogue labels for {key}")
        for address in record_urls(row):
            url = urlsplit(address)
            if (url.scheme not in ("https", "http") or not url.netloc or url.username is not None
                    or any(ord(c) < 32 for c in address)):
                raise ValueError(f"Expected an HTTP or HTTPS address for {key}")
    labels = set()
    for task in links["tasks"]:
        ids, label = task["ids"], task["label"].strip()
        if (not label or label in labels or not ids or len(ids) != len(set(ids))
                or not set(ids) <= records.keys()):
            raise ValueError(f"Check the example set for {label!r}")
        labels.add(label)
    unknown = (links["routes"].keys() | links["source_notes"].keys()) - records.keys()
    if unknown:
        raise ValueError(f"Review stale reader entries {sorted(unknown)}")
    for key, routes in links["routes"].items():
        if not routes or len({route["url"] for route in routes}) != len(routes):
            raise ValueError(f"Check repeated collection destinations for {key}")
        for route in routes:
            check_route(records[key], route)

    for key, notes in links["source_notes"].items():
        row = records[key]
        reviewed = date.fromisoformat(max(row["verified"], row.get("date_modified", "")))
        if not notes or len({n["source"] for n in notes}) != len(notes):
            raise ValueError(f"Check repeated source notes for {key}")
        for note in notes:
            if (note["source"] not in record_urls(row) or not note["text"].strip()
                    or not isinstance(note["unavailable"], bool)
                    or date.fromisoformat(note["checked"]) < reviewed):
                raise ValueError(f"Review the source note for {key}")
    # A user may look for an edition under a short title. An edition hint must
    # never shadow a different published name, alias, ID or earlier hint.
    def name_key(text):
        return re.sub(r"[\s‐‑‒–—-]+", "", text.casefold())

    identities = {name_key(value): r["id"] for r in [*rows, *held]
                  for value in (r["id"], r["name"], *r.get("aliases", []))}
    seen = set()
    for pair in links["review_pairs"]:
        if (pair["current"] not in records or pair["pending"] not in pending or not pair["text"].strip()
                or {pair["current"], pair["pending"]} & seen):
            raise ValueError("Check the two sides of the review notice")
        seen.update((pair["current"], pair["pending"]))
        for side in ("current", "pending"):
            for name in pair[side + "_terms"]:
                key = name_key(name)
                if not key or identities.setdefault(key, pair[side]) != pair[side]:
                    raise ValueError(f"Check edition search term {name}")

    return {
        "rows": rows, "held": held, **links,
        "modalities": MODALITIES, "access": ACCESS, "audits": AUDITS,
        "groups": {r["id"]: access_group(r) for r in rows},
    }


def counts(rows, content):
    modes = Counter(r["modality"] for r in rows)
    both = [r for r in rows if content["groups"][r["id"]] == "both"]
    return {
        "TOTAL": len(rows), "MODELS": sum(is_model(r) for r in rows),
        "PLATFORMS": modes["platform"], "BENCHMARKS": modes["benchmark"],
        "HELD": len(content["held"]), "BOTH": len(both),
        "LIMITED": sum(r["audit_state"] == "verified_with_limits" for r in rows),
        "RESTRICTED": sum(r["noncommercial"] for r in both),
    }


def build(source, target):
    rows = read_json(source)
    resource = load_resource_metadata()
    catalogue = build_jsonld(resource, str(source), len(rows))
    content = reader_data(rows, read_json(ROOT / "records_under_review.json"),
                          read_json(ROOT / "reader_links.json"))
    logo = (ROOT / "assets/elixir-cz-logo.svg").read_text(encoding="utf-8")
    totals = counts(rows, content)
    fields = {
        **{k: str(v) for k, v in totals.items()},
        "FAIR_HEAD": fair_head(resource, catalogue),
        "ELIXIRSVG": logo.split("?>", 1)[-1],
        "VERSION": html.escape(resource["resource_version"]),
        "MODIFIED": html.escape(resource["modified"]),
        "REVIEWED": html.escape(resource["evidence_review_date"]),
        "READER_STYLE": (ROOT / "index_reader.css").read_text(encoding="utf-8"),
        "READER_DATA": script_json(content),
        "READER_SCRIPT": (ROOT / "index_reader.js").read_text(encoding="utf-8"),
    }
    template = (ROOT / "index_reader.html").read_text(encoding="utf-8")
    body = re.sub(r"__([A-Z0-9_]+)__", lambda m: fields[m[1]], template)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(body, encoding="utf-8")
    publish_fair_artifacts(resource, catalogue, data_path=str(source), output_path=str(target))
    print(f"Wrote {target} ({len(rows)} records, {len(content['held'])} under review)")
    print("Access wording:", dict(Counter(content["groups"].values())))


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("models_final.json"),
          Path(sys.argv[2]) if len(sys.argv) > 2 else Path("biological_foundation_models_wiki.html"))
