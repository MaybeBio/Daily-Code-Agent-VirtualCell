# Set up the workbench

All 16 lessons, all bundled public biological datasets (~1.1 MB total), all 6 PyTorch builders, and the offline/live workshop reader are included in this folder. Everything runs locally on Apple Silicon (MPS) or CPU with only `numpy` and `torch`.

## Start the interactive workshop reader

Double-click **Open ML Workshops.command** in this course folder, or launch from the terminal:

```sh
.venv/bin/python workshop.py --open
```

Keep the terminal window open while training. The server listens strictly on `127.0.0.1:8769`, proxies the sibling *Learn Genomics* HTML reader at `/biology/`, and saves every run recipe, metric log, and artifact under `runs/reader/`. In **Units 03 and 06** you can edit live tensor expressions (`bce_logits(z, y)` and `softmax(scores / sqrt(width)) @ v`) that compile safely via AST into real PyTorch training. **Unit 16** gates the final test split behind a separate "Score this frozen checkpoint" button.

Opening `index.html` directly works offline for reading and preparing builds; clicking **Open this workshop locally** transfers your draft choices directly into the live runner.

## First terminal session on this Mac

```sh
cd learn-bio-ml
source .venv/bin/activate
python course.py doctor
python course.py list
python course.py run 1
```

`doctor` checks the Python/PyTorch/MPS environment, mouse study partition (`40/12/10/10`), and lists all bundled biological datasets.

## Install on another Mac

A virtual environment contains absolute paths, so recreate `.venv` if you copy this folder to a new machine:

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt
source .venv/bin/activate
python course.py doctor
```

Only initial package installation requires internet access. (Optional: if you later want to run `tools/esm2_probe.py` against `facebook/esm2_t6_8M_UR50D`, install `transformers` separately with `uv pip install --python .venv/bin/python transformers`.)

## Device selection and CLI workflow

```sh
python course.py run 7 --device mps --out runs/07-metal
python course.py run 7 --device cpu --out runs/07-cpu
```

- `python practice/check.py N` verifies exercise `N` (`1..16`) in `practice/learner.py` against `practice/solutions.py`.
- `python practice/build.py <project>` verifies and trains your from-scratch PyTorch implementation in `practice/builders.py` (`trainer`, `transformer`, `dnacnn`, `countvae`, `egnn`, `lora`). Pass `--reference` to compare with the supplied reference on the exact same seed and data.
- `python fieldwork.py sequence|cells|structure|chloroplast` provides quick shortcuts to the real-data DNA, single-cell, 3D structure, and plant chloroplast labs.
- `python course.py final` and `python course.py predict <in.csv> <out.csv>` evaluate and replay the frozen Unit 16 capstone checkpoint (`runs/16/frozen.pt`).

## Full verification suite

To validate all dataset SHA-256 checksums, all 16 exercises, all 16 default labs, all 6 PyTorch builders, and frozen CSV replay in temporary storage:

```sh
python tools/verify.py --device mps
python tools/verify_workshops.py --device mps
```

Both also support `--device cpu`. Neither overwrites your `practice/learner.py`, `practice/builders.py`, or `runs/` directories.
