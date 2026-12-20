"""Build and validate all 20 bespoke SVG figures for learn-bio-ml."""
from __future__ import annotations
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = ROOT / "figures"

sys.path.insert(0, str(HERE))

import figs_ml_01_to_08
import figs_ml_09_to_16
import figs_ml_contrasts


def validate_svg(path: Path) -> list[str]:
    issues: list[str] = []
    raw = path.read_text(encoding="utf-8")
    try:
        root = ET.fromstring(raw)
    except ET.ParseError as e:
        return [f"XML parse error: {e}"]
    vb = root.attrib.get("viewBox", "")
    parts = [float(x) for x in vb.split()]
    if len(parts) != 4:
        return [f"Invalid viewBox: {vb!r}"]
    _, _, w, h = parts
    for el in root.iter():
        if el.tag.split("}")[-1] == "text":
            txt = el.text or ""
            if "\n" in txt:
                issues.append(f"Literal newline inside <text>: {txt!r}")
            for attr, limit in (("x", w), ("y", h)):
                val = el.attrib.get(attr)
                if val is not None:
                    fv = float(val)
                    if fv < -5 or fv > limit + 10:
                        issues.append(f"<text {attr}={fv}> out of bounds [0, {limit}]: {txt[:30]!r}")
    return issues


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    figs_ml_01_to_08.build_all(OUT)
    figs_ml_09_to_16.build_all(OUT)
    figs_ml_contrasts.build_all(OUT)
    svgs = sorted(OUT.glob("ml-*.svg"))
    bad = 0
    for p in svgs:
        iss = validate_svg(p)
        if iss:
            bad += 1
            print(f"ISSUE in {p.name}: {iss}")
    print(f"Generated {len(svgs)} SVGs in {OUT}")
    if bad:
        return 1
    print("ALL learn-bio-ml SVGs PASSED XML + bounds + multiline validation.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
