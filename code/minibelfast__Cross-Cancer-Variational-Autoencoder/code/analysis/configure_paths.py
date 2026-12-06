"""Configure analysis paths after cloning the repository to a new location."""
import argparse
from pathlib import Path

DEFAULT_ANALYSIS_ROOT = "/mnt/data3/STrnaseq/script/SCbatch"
DEFAULT_DOC_ROOT = r"C:\Users\Red\ZCodeProject\GPB\二返"


def replace_in_tree(root, old, new, suffixes):
    for path in root.rglob("*"):
        if not path.is_file() or path.suffix.lower() not in suffixes or "__pycache__" in path.parts:
            continue
        text = path.read_text(encoding="utf-8")
        if old in text:
            path.write_text(text.replace(old, new), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, help="Local analysis root containing revision1_final and revision2_disentangled")
    parser.add_argument("--doc-root", default="", help="Optional local root for manuscript DOCX/PDF generation")
    args = parser.parse_args()
    repo = Path(__file__).resolve().parent.parent
    analysis_root = str(Path(args.root).resolve())
    for folder in ["revision1_final", "revision2_disentangled"]:
        replace_in_tree(repo / folder, DEFAULT_ANALYSIS_ROOT, analysis_root, {".py", ".r", ".sh"})
    if args.doc_root:
        replace_in_tree(repo / "final_docgen", DEFAULT_DOC_ROOT, str(Path(args.doc_root).resolve()),
                        {".py", ".js", ".ps1", ".json"})
    print(f"Configured analysis root: {analysis_root}")
    if args.doc_root:
        print(f"Configured document root: {Path(args.doc_root).resolve()}")
    print("Review the updated paths before running the pipeline. No data were downloaded or modified.")


if __name__ == "__main__":
    main()
