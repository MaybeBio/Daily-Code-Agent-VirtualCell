"""Extract paragraph line ranges from the Word-rendered marked manuscript PDF."""
from pathlib import Path
import json
import re
import fitz

ROOT = Path(r"C:\Users\Red\ZCodeProject\GPB\二返")
D = ROOT / "final_docgen"
PDF = ROOT / "Manuscript_R2_marked.pdf"
EST = json.loads((D / "manuscript_line_estimates.json").read_text())


def norm(text):
    return re.sub(r"\s+", " ", text.replace("−", "-").replace("–", "-")).strip()


doc = fitz.open(PDF)
numbered = []
body = []
for pno, page in enumerate(doc):
    words = page.get_text("words")
    for w in words:
        x0, y0, x1, y1, text = w[:5]
        if re.fullmatch(r"\d+", text) and x1 < 78 and y0 > 40:
            numbered.append({"page": pno, "y": y0, "number": int(text)})
        elif x0 >= 75 and 45 < y0 < page.rect.height - 35:
            body.append({"page": pno, "x": x0, "y": y0, "text": text})
# Group body words into physical lines.
groups = {}
for w in body:
    key = (w["page"], round(w["y"] / 2.5))
    groups.setdefault(key, []).append(w)
lines = []
for (pno, _), words in sorted(groups.items()):
    words = sorted(words, key=lambda x: x["x"])
    y = sum(w["y"] for w in words) / len(words)
    text = norm(" ".join(w["text"] for w in words))
    candidates = [n for n in numbered if n["page"] == pno and abs(n["y"] - y) < 4.0]
    number = min(candidates, key=lambda n: abs(n["y"] - y))["number"] if candidates else None
    lines.append({"page": pno, "y": y, "text": text, "number": number})
lines = [x for x in lines if x["number"] is not None and x["text"]]
if not lines:
    raise RuntimeError("No numbered body lines detected")

ids = list(EST)
actual = {}
cursor = 0
for idx, id_ in enumerate(ids):
    snippet = EST[id_]["text"]
    target = norm(" ".join(snippet.split()[:6]))
    found = None
    if re.fullmatch(r"EQ[1-5]", snippet):
        tag = "(" + snippet[-1] + ")"
        for j in range(cursor, len(lines)):
            if tag in lines[j]["text"]:
                found = j
                break
    else:
        for j in range(cursor, len(lines)):
            if target and target in lines[j]["text"]:
                found = j
                break
        if found is None:
            # Fallback to a shorter prefix for lines with citation/layout differences.
            target = norm(" ".join(snippet.split()[:3]))
            for j in range(cursor, len(lines)):
                if target and target in lines[j]["text"]:
                    found = j
                    break
    if found is None:
        nearby = lines[max(0, cursor - 3):cursor + 8]
        raise RuntimeError(f"Could not locate {id_}: {snippet[:80]}\n"
                           f"Target prefix: {target}\nCursor: {cursor}\nNearby: {nearby}")
    start = lines[found]["number"]
    actual[id_] = {"start": start, "end": start, "text": snippet, "_line_index": found}
    cursor = found + 1

ordered = list(actual)
for pos, id_ in enumerate(ordered):
    if pos + 1 < len(ordered):
        next_id = ordered[pos + 1]
        actual[id_]["end"] = max(actual[id_]["start"], actual[next_id]["start"] - 1)
    actual[id_].pop("_line_index", None)

(D / "manuscript_lines_actual.json").write_text(json.dumps(actual, indent=2, ensure_ascii=False), encoding="utf-8")
print("Wrote actual line map for", len(actual), "paragraphs")
print("First entries", list(actual.items())[:5])
print("Last entries", list(actual.items())[-5:])
