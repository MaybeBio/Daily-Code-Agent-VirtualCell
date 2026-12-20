"""Record the README GIFs from the running site (python scripts/record.py, server on :8009 or SITE_URL)."""
import io
import os
import re
from pathlib import Path

from PIL import Image
from playwright.sync_api import sync_playwright

OUT = Path(__file__).resolve().parents[1] / "docs" / "media"
URL = os.getenv("SITE_URL", "http://127.0.0.1:8009") + "/?capture"


CLOUD = (OUT.parents[1] / "web" / "src" / "cloud.ts").read_text(encoding="utf-8")
LINEAGES = re.findall(r"#[0-9a-fA-F]{6}", re.search(r"LINEAGE_COLORS[^\[]*\[([^\]]*)\]", CLOUD).group(1))


def shot(page, width):
    img = Image.open(io.BytesIO(page.screenshot())).convert("RGB")
    return img.resize((width, round(img.height * width / img.width)), Image.LANCZOS)


def save(frames, name, ms, keep=()):
    # one palette from frames spread over the clip, so no scene loses its colours
    picks = [frames[i * (len(frames) - 1) // 5] for i in range(6)]
    # `keep` colours get a large swatch, or small saturated dots would be merged away
    band = picks[0].height // 2
    sheet = Image.new("RGB", (picks[0].width, picks[0].height * len(picks) + band * bool(keep)))
    for i, colour in enumerate(keep):
        wide = sheet.width // len(keep)
        sheet.paste(colour, (i * wide, sheet.height - band, (i + 1) * wide, sheet.height))
    for i, frame in enumerate(picks):
        sheet.paste(frame, (0, i * picks[0].height))
    palette = sheet.quantize(colors=160, method=Image.MEDIANCUT)
    q = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    q[0].save(OUT / name, save_all=True, append_images=q[1:], duration=ms, loop=0, optimize=True)
    print(name, len(q), f"{(OUT / name).stat().st_size / 1e6:.1f} MB")


def journey(page, first, last, hold, move, width):
    frames, clock = [], 100000.0
    mids = page.evaluate("[...document.querySelectorAll('.chapter')].map(s=>s.offsetTop+s.offsetHeight/2-innerHeight/2)")
    for _ in range(20):  # let the cards of a far chapter settle before the first frame
        clock += 140
        page.evaluate("([y,t])=>window.__step(y,t)", [mids[first], clock])
        page.wait_for_timeout(90)
    for i in range(first, last + 1):
        steps = [mids[i]] * hold
        if i < last:
            steps += [mids[i] + (mids[i + 1] - mids[i]) * (k + 1) / move for k in range(move)]
        for y in steps:
            clock += 140
            page.evaluate("([y,t])=>window.__step(y,t)", [y, clock])
            page.wait_for_timeout(90)
            frames.append(shot(page, width))
    return frames


def main():
    with sync_playwright() as p:
        browser = p.chromium.launch(channel="msedge", args=["--use-angle=d3d11", "--enable-gpu"])

        def open_page(w, h, **kw):
            page = browser.new_page(viewport={"width": w, "height": h}, **kw)
            errors = []
            page.on("console", lambda m: m.type == "error" and errors.append(m.text))
            page.goto(URL)
            page.wait_for_selector("body.ready")
            page.wait_for_timeout(2500)
            return page, errors

        page, errors = open_page(1280, 800)
        page.screenshot(path=str(OUT / "hero.jpg"), quality=90, type="jpeg")
        save(journey(page, 0, 7, 4, 8, 800), "anatomy.gif", 110)
        save(journey(page, 12, 18, 4, 8, 800), "molecule.gif", 110)
        save(journey(page, 19, 25, 3, 8, 800), "methods.gif", 110)
        for i, name in ((6, "zones"), (8, "transition"), (14, "cell"), (16, "helix")):
            page.evaluate("i=>window.__go(i)", i)
            page.wait_for_timeout(1500)
            page.screenshot(path=str(OUT / f"{name}.jpg"), quality=88, type="jpeg")

        # a fresh visitor: the first example runs by itself when the workbench comes into view
        page, more = open_page(1200, 750)
        page.evaluate("document.querySelector('#workbench').scrollIntoView({behavior:'instant'})")
        page.wait_for_selector("#scan:not([hidden])", timeout=20000)
        page.evaluate("document.querySelector('#scan').scrollIntoView({block:'center',behavior:'instant'})")
        frames = []
        for _ in range(36):
            page.wait_for_timeout(100)
            frames.append(shot(page, 760))
        page.wait_for_selector("#cellmap", timeout=240000)
        page.wait_for_timeout(1800)
        top = page.evaluate("document.querySelector('#results').getBoundingClientRect().top + scrollY - 90")
        for k in range(60):
            page.evaluate("y=>scrollTo({top:y,behavior:'instant'})", top + k * 34)
            page.wait_for_timeout(90)
            frames.append(shot(page, 760))
        save(frames + [frames[-1]] * 12, "workbench.gif", 120)

        # the cell viewer: both maps side by side, then donor by donor
        page.set_viewport_size({"width": 1200, "height": 980})
        page.evaluate("document.querySelector('.viewer').scrollIntoView({block:'start',behavior:'instant'})")
        page.wait_for_timeout(2500)
        loop = [shot(page, 760)] * 6
        for label, held in (("Side by side", 10), ("Confidence", 8), ("Right or wrong", 8), ("Lineage", 4)):
            page.locator(".tools button", has_text=label).first.evaluate("b=>b.click()")
            page.wait_for_timeout(250)
            loop += [shot(page, 760)] * held
        page.locator(".playBtn").evaluate("b=>b.click()")
        for _ in range(16):
            page.wait_for_timeout(560)
            loop += [shot(page, 760)] * 4
        page.locator(".playBtn").evaluate("b=>b.click()")
        save(loop, "viewer.gif", 130, LINEAGES)
        page.locator(".tools button", has_text="⟲").evaluate("b=>b.click()")
        page.set_viewport_size({"width": 1200, "height": 750})
        page.evaluate("document.querySelector('.pair').scrollIntoView({block:'start',behavior:'instant'})")
        page.evaluate("scrollBy(0,-90)")
        page.wait_for_timeout(1200)
        page.screenshot(path=str(OUT / "report.jpg"), quality=88, type="jpeg")
        errors += more
        print("desktop errors", errors)

        page, errors = open_page(390, 844, is_mobile=True, has_touch=True, device_scale_factor=2)
        save(journey(page, 0, 7, 4, 6, 300), "mobile.gif", 120)
        print("mobile errors", errors, page.evaluate("[document.documentElement.scrollWidth, innerWidth]"))
        browser.close()


if __name__ == "__main__":
    main()
