"""Runs ALL the commands that README.md promises, exactly as they are written there.

Rule 1 of the repo is "every claim, one script", and the README itself says that checking that it
runs from scratch is part of the work. This automates it: it pulls from the README the lines that start
with `python -I`, joins the line continuations, and runs them one by one with the interpreter of the
environment, noting OK / FAIL / TIMEOUT and the first line of error.

  python -I scripts/verify_the_readme.py [--seconds 900]

It itself writes nothing: it only runs and counts. The commands it runs do write their own
JSON into `results/`, which is what they do when run by hand.
"""
import io, os, re, subprocess, sys, time

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# The environment's interpreter: Scripts/python.exe on Windows, bin/python elsewhere. With no
# .venv in the repo, fall back to the interpreter running this script.
_VENV_PY = os.path.join(RAIZ, ".venv", "Scripts" if os.name == "nt" else "bin",
                        "python.exe" if os.name == "nt" else "python")
PY = _VENV_PY if os.path.exists(_VENV_PY) else sys.executable
TOPE = 900
for i, a in enumerate(sys.argv):
    if a == "--seconds" and i + 1 < len(sys.argv):
        TOPE = int(sys.argv[i + 1])
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


def comandos():
    txt = io.open(os.path.join(RAIZ, "README.md"), encoding="utf-8").read()
    fuera, actual = [], None
    for linea in txt.split("\n"):
        s = linea.strip()
        if actual is not None:                      # continuacion de la anterior
            actual = actual[:-1].strip() + " " + s
            if not actual.endswith("\\"):
                fuera.append(actual); actual = None
            continue
        if s.startswith("python -I ") or s.startswith("# "):
            if s.startswith("# "):
                continue
            (fuera.append(s) if not s.endswith("\\") else None)
            if s.endswith("\\"):
                actual = s
    return fuera


def main():
    cmds = comandos()
    print(f"{len(cmds)} commands promised in README.md | cap {TOPE} s each\n", flush=True)
    ok = fallo = lento = 0
    for c in cmds:
        args = [PY, "-I"] + c.split()[2:]
        t0 = time.time()
        try:
            r = subprocess.run(args, cwd=RAIZ, capture_output=True, text=True,
                               encoding="utf-8", errors="replace", timeout=TOPE)
            seg = time.time() - t0
            if r.returncode == 0:
                ok += 1; print(f"OK    {seg:6.1f}s  {c[:110]}", flush=True)
            else:
                fallo += 1
                err = [l for l in (r.stderr or "").strip().split("\n") if l.strip()]
                print(f"FAIL  {seg:6.1f}s  {c[:110]}\n        -> {err[-1][:160] if err else 'no stderr'}", flush=True)
        except subprocess.TimeoutExpired:
            lento += 1; print(f"TIMEOUT >{TOPE}s  {c[:110]}", flush=True)
    print(f"\nsummary: {ok} OK · {fallo} fail · {lento} time out (of {len(cmds)})")
    return 1 if (fallo or lento) else 0


if __name__ == "__main__":
    sys.exit(main())
