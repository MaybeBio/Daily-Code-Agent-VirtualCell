"""Extract five-residue alpha-carbon windows from eleven CC0 PDB entries."""
from pathlib import Path
import sys
import numpy as np

IDENTIFIERS = "1OVA 1LYZ 1MBN 1TIM 1UBQ 1CRN 1AKE 1GFL 1A3N 2CTS 1RBL".split()
xyz, labels, entries = [], [], []
for code in IDENTIFIERS:
    positions, annotation = {}, {}
    for line in (Path(sys.argv[1]) / (code+".pdb")).read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("HELIX") and line[19] == line[31] == "A":
            for pos in range(int(line[21:25]), int(line[33:37])+1):
                annotation[pos] = 1
        if line.startswith("SHEET") and line[21] == line[32] == "A":
            for pos in range(int(line[22:26]), int(line[33:37])+1):
                annotation[pos] = 0
        if (line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[21] == "A"
                and line[16] in " A" and line[26] == " "):
            pos = int(line[22:26])
            positions.setdefault(pos, [float(line[i:i+8]) for i in [30,38,46]])
    for center, target in sorted(annotation.items()):
        if all(i in positions for i in range(center-2,center+3)):
            patch = np.array([positions[i] for i in range(center-2,center+3)])
            if np.linalg.norm(np.diff(patch, axis=0), axis=1).max() <= 4.5:
                xyz.append(patch-patch[2])
                labels.append(target)
                entries.append(code)
np.savez_compressed(Path(__file__).resolve().parents[1]/"data"/"fold_windows.npz",
                    xyz=np.array(xyz, dtype="float32"), labels=np.array(labels), entry=np.array(entries))
