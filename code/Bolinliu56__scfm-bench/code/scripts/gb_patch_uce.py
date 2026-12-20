#!/usr/bin/env python3
"""Make the UCE repo tolerate a missing ./model_files/new_species_protein_embeddings.csv."""
import os
import re
import sys

ROOT = "/root/autodl-tmp/gb/models/UCE-main"
target = os.path.join(ROOT, "data_proc", "gene_embeddings.py")
src = open(target, encoding="utf-8").read()

if "# gb-patch: tolerant extra_species" in src:
    print("already patched")
else:
    pat = re.compile(
        r"extra_species\s*=\s*pd\.read_csv\(\"\./model_files/new_species_protein_embeddings\.csv\"\)"
        r"\.set_index\(\"species\"\)\.to_dict\(\)\[\"path\"\]"
    )
    repl = (
        "# gb-patch: tolerant extra_species\n"
        "try:\n"
        "    extra_species = pd.read_csv(\"./model_files/new_species_protein_embeddings.csv\")"
        ".set_index(\"species\").to_dict()[\"path\"]\n"
        "except Exception:\n"
        "    extra_species = {}\n"
    )
    new, n = pat.subn(repl, src)
    if n == 0:
        # fall back: show the offending lines
        for i, line in enumerate(src.splitlines(), 1):
            if "new_species_protein_embeddings" in line:
                print("line", i, ":", line.strip())
        sys.exit("pattern not found")
    open(target, "w", encoding="utf-8").write(new)
    print("patched", n, "site(s)")

# also create the directory + empty csv for other relative lookups
os.makedirs("/root/autodl-tmp/gb/model_files", exist_ok=True)
csv = "/root/autodl-tmp/gb/model_files/new_species_protein_embeddings.csv"
if not os.path.exists(csv):
    open(csv, "w").write("species,path\n")
print("ok")
