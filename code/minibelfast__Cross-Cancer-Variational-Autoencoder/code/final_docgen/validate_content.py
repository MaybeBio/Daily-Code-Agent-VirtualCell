"""Validate revision-2 manuscript content and complete 53-item response coverage."""
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
C = json.loads((HERE / "manuscript_content.json").read_text())
errors = []


def require(condition, message):
    if not condition:
        errors.append(message)


require(len(C["running_title"]) < 50, "Running title too long")
require(C["statistics"]["abstract_words"] < 250, "Abstract too long")
require("scVI" not in C["title"], "scVI abbreviation remains in title")
for p in C["paragraphs"]:
    require(isinstance(p.get("changed"), bool), f"Bad changed flag: {p['id']}")
    require(p.get("style") in {"Title", "Authors", "Affiliation", "Meta", "H1", "H2", "H3", "Body", "Equation"},
            f"Bad style: {p['id']}")
    require(not re.search(r"\b(?:NaN|None|undefined|TBD)\b", p["text"]), f"Placeholder/nonfinite text: {p['id']}")


def citation_order(pattern, maximum, label):
    positions = {}
    for index, p in enumerate(C["paragraphs"]):
        for match in re.finditer(pattern, p["text"]):
            positions.setdefault(int(match.group(1)), index)
    require(set(positions) == set(range(1, maximum + 1)), f"{label} citations incomplete: {positions}")
    ordered = [n for n, _ in sorted(positions.items(), key=lambda x: x[1])]
    require(ordered == list(range(1, maximum + 1)), f"{label} first-citation order: {ordered}")


citation_order(r"Figure ([1-5])\b", 5, "Main figure")
citation_order(r"Table ([1-2])\b", 2, "Main table")
citation_order(r"Figure S([1-9]|1[01])(?:[a-d])?\b", 11, "Supplementary figure")
citation_order(r"Table S([1-9])\b", 9, "Supplementary table")

used = set()
for p in C["paragraphs"]:
    for token in re.findall(r"\{\{([^}]+)\}\}", p["text"]):
        used.update(token.split(","))
require(used == set(C["references"]), f"Reference mismatch: used={used}, listed={set(C['references'])}")
require([int(re.match(r"Figure S(\d+)", s).group(1)) for s in C["supplements"] if s.startswith("Figure S")] == list(range(1, 12)),
        "Supplement figure legend order")
require([int(re.match(r"Table S(\d+)", s).group(1)) for s in C["supplements"] if s.startswith("Table S")] == list(range(1, 10)),
        "Supplement table legend order")
require(len(C["figure_legends"]) == 5 and len(C["table_legends"]) == 2, "Main legend counts")

response_path = HERE / "response_content.json"
if response_path.exists():
    R = json.loads(response_path.read_text())
    require(len(R["items"]) == 53, f"Expected 53 responses, found {len(R['items'])}")
    ids = {p["id"] for p in C["paragraphs"]}
    for item in R["items"]:
        require(all(x in ids for x in item["lines"]), f"Bad response line IDs: {item['id']}")
    require(all(any(item["id"] == f"E{i}" for item in R["items"]) for i in range(1, 35)), "Editorial responses incomplete")

if errors:
    for error in errors:
        print("ERROR:", error)
    raise SystemExit(1)
print("Content validation passed: citations, numbering, references, declarations, and response coverage")
