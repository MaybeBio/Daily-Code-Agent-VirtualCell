"""Atlas arm, stage 3a (login node, trivial): build the combined dictionary directory that 03 / 04 consume.

results/dicts/<combined>/L<l>_token/
   pca.pt ica.pt sae_s*.pt sae_w8192.pt   -> symlinks to the ATLAS-trained dictionaries (results/dicts/<atlas_run>)
   diffmeans.pt probe.pt random.pt random_cov.pt -> symlinks to the in-distribution references (results/dicts/<run>)
Nothing is written into either source directory.
"""
import argparse
import glob
import os

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--atlas_run", default="atlas_scgpt")
p.add_argument("--combined", default="tcell_scgpt_atlas")
p.add_argument("--layers", type=int, nargs="+", default=[5, 7, 9])
p.add_argument("--root", default="results")
a = p.parse_args()
for l in a.layers:
    dst = f"{a.root}/dicts/{a.combined}/L{l}_token"
    os.makedirs(dst, exist_ok=True)
    srcs = sorted(glob.glob(f"{a.root}/dicts/{a.atlas_run}/L{l}_token/*.pt"))
    srcs += [f"{a.root}/dicts/{a.run}/L{l}_token/{n}.pt" for n in ("diffmeans", "probe", "random", "random_cov")]
    for s in srcs:
        assert os.path.exists(s), s
        d = f"{dst}/{os.path.basename(s)}"
        if os.path.lexists(d):
            os.remove(d)
        os.symlink(os.path.abspath(s), d)
    print(dst, sorted(os.listdir(dst)))
