"""Frozen DINOv2 ViT-S/14 embeddings of the H&E patch around each Visium spot.
Uses the 'hires' H&E image stored in the AnnData (about 0.17 x full resolution; the full-resolution TIFF
download failed on this machine). Patch = 2 x spot diameter at that scale (~30 px), resized to 224 x 224.
Feature = [CLS, mean of patch tokens] (768-d)."""
from pathlib import Path
import numpy as np, anndata as ad, torch
from PIL import Image
from transformers import AutoImageProcessor, AutoModel

ROOT = Path(__file__).resolve().parents[1]
a = ad.read_h5ad(ROOT / "_raw" / "visium_hne_adata.h5ad", backed="r")
lib = list(a.uns["spatial"].keys())[0]
sf = a.uns["spatial"][lib]["scalefactors"]
scale = float(sf["tissue_hires_scalef"])
diam = float(sf["spot_diameter_fullres"]) * scale
xy = np.asarray(a.obsm["spatial"]) * scale  # (x, y) in hires pixels
img = np.asarray(a.uns["spatial"][lib]["images"]["hires"])
if img.dtype != np.uint8:
    img = (np.clip(img, 0, 1) * 255).astype(np.uint8)
print("image", img.shape, img.dtype, "spot diameter px", round(diam, 1), "spots", len(xy))
half = int(diam)
dev = "mps" if torch.backends.mps.is_available() else "cpu"
proc = AutoImageProcessor.from_pretrained("facebook/dinov2-small")
model = AutoModel.from_pretrained("facebook/dinov2-small").to(dev).eval()
feats = []
B = 32
for i in range(0, len(xy), B):
    ims = []
    for x, y in xy[i:i + B].astype(int):
        p = np.asarray(img[max(y - half, 0): y + half, max(x - half, 0): x + half, :3])
        ims.append(Image.fromarray(p).resize((224, 224)))
    inp = proc(images=ims, return_tensors="pt", do_resize=False, do_center_crop=False).to(dev)
    with torch.no_grad():
        h = model(**inp).last_hidden_state
    feats.append(torch.cat([h[:, 0], h[:, 1:].mean(1)], 1).cpu().numpy())
    if i % 640 == 0:
        print(i, flush=True)
(ROOT / "cache").mkdir(exist_ok=True)
np.save(ROOT / "cache" / "dinov2_emb.npy", np.concatenate(feats))
print("saved", np.concatenate(feats).shape)
