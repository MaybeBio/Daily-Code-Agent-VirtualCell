# The scripts

Every script of the repo lives here: one per claim, as rule 1 asks, plus a few helpers that hold up
no claim. They are all run **from the root of the repo**, so the paths they are given
(`results/...`, `third_party_data/...`) are the ones the front page writes:

    python -I scripts/<name>.py [arguments]

(`python` is the interpreter of your environment: `.venv/Scripts/python.exe` on Windows,
`.venv/bin/python` on Linux and macOS.)

The front page maps each claim to the script that measures it. The helpers are:

- `verify_the_readme.py` — pulls the 32 commands the front page promises out of `README.md`, runs
  them exactly as written, and counts **OK / FAIL / timed out**. The rule is that a script which
  only works the way it was launched that one night is not reproducible, so this checks it from
  scratch. That is how it was found, among other things, that the front page asked for
  `pathway_map.py` before extracting the embeddings it needs.

      python -I scripts/verify_the_readme.py [--seconds 900]

- `check_aid.py` and `hpa_ranks.py` — one-off downloads of third-party data, documented where the
  data they fetch is described.
