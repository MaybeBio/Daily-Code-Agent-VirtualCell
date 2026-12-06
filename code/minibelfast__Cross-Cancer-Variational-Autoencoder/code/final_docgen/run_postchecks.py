"""Run the DOCX skill postcheck on every revision-2 Word deliverable."""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
POSTCHECK = Path(r"C:\Users\Red\.zcode\cli\plugins\cache\zcode-plugins-official\document-skills\0.1.0\skills\docx\scripts\postcheck.py")
outputs = []
errors = []
for path in sorted(ROOT.glob("*.docx")):
    result = subprocess.run([sys.executable, str(POSTCHECK), str(path)], text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    text = f"=== {path.name} ===\n\n{result.stdout}\n"
    outputs.append(text)
    error_match = re.search(r"❌\s*(\d+)\s+errors", result.stdout)
    if result.returncode != 0 or (error_match and int(error_match.group(1)) > 0):
        errors.append({"file": path.name, "returncode": result.returncode,
                       "reported_errors": int(error_match.group(1)) if error_match else None})
(ROOT / "final_docgen" / "docx_postchecks.txt").write_text("\n".join(outputs), encoding="utf-8")
print({"documents": len(outputs), "errors": errors})
raise SystemExit(1 if errors else 0)
