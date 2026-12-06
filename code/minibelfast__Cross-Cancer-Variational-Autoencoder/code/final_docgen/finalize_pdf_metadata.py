"""Set clean metadata on every submission PDF without altering page content."""
from pathlib import Path
import fitz

ROOT = Path(r"C:\Users\Red\ZCodeProject\GPB\二返")
paths = sorted(ROOT.glob("*.pdf"))
paths += sorted((ROOT / "figures").glob("*.pdf"))
for path in paths:
    doc = fitz.open(path)
    metadata = doc.metadata or {}
    metadata.update({
        "title": path.stem.replace("_", " "),
        "author": "The Authors",
        "subject": "GPB-D-26-00334 revised manuscript figure or document",
        "keywords": "CC-VAE; single-cell integration; GPB revision",
        "creator": "CC-VAE analysis pipeline",
        "producer": "Microsoft Word / Matplotlib / PyMuPDF",
    })
    doc.set_metadata(metadata)
    temp = path.with_suffix(".tmp.pdf")
    doc.save(temp, garbage=4, deflate=True)
    doc.close()
    temp.replace(path)
    print("metadata", path.name)
