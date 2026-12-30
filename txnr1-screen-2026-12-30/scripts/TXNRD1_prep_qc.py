"""TXNRD1 target prep + QC from 2J3N chain A (human TXNRD1).
Extract chain A + FAD(HETATM) to PDB; find C-terminal residues & Sec-position;
active-site box = centroid near Cys59/Cys64 (SSU) + C-terminal region proxy:
residues spatially near C-terminal Gly499/Cys497 atoms. Receptor PDBQT via OpenBabel rigid flags."""
import subprocess, shutil
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "TXNRD_Screen" / "data_raw"
src = RAW / "2J3N.pdb"
lines = src.read_text(errors="replace").splitlines()

chainA, fadA = [], []
for l in lines:
    if l.startswith("ATOM") and l[21] == "A":
        chainA.append(l)
    if l.startswith("HETATM") and l[17:20].strip() == "FAD" and l[21] == "A":
        fadA.append(l)
resids = sorted(set(int(l[22:26]) for l in chainA))
print(f"chain A atoms={len(chainA)} residues {resids[0]}-{resids[-1]} n={len(resids)} FAD atoms={len(fadA)}")
# C-terminal residues + any SEC/other residue names near end
tail = [l for l in chainA if int(l[22:26]) >= 490]
for l in tail[:40]:
    print(l[:54])
print("...")
# residue names near C-term + active site candidates
def resname(rn):
    for l in chainA:
        if int(l[22:26]) == rn:
            return l[17:20].strip()
    return None
for rn in [59, 64, 497, 498, 499]:
    print(f"res {rn}: {resname(rn)}")

out = RAW / "TXNRD1_chainA_plusFAD.pdb"
with open(out, "w") as f:
    f.write("\n".join(chainA) + "\nTER\n")
    f.write("\n".join(fadA) + "\nEND\n")
print("wrote", out)

# Target box: centroid of Cys59/64 CA + C-terminal patch atoms (residues >=490 chain A)
def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
pts = [xyz(l) for l in chainA if int(l[22:26]) in (59, 64, 497, 498, 499)]
C = np.mean(pts, axis=0)
print("box centroid (Cys59/64 + C-term490+):", C.round(2), "points:", len(pts))

# Receptor PDBQT (rigid = -xr; keep het? FAD must become part of rigid molecule: use -xc)
rec = RAW / "TXNRD1_chainA_plusFAD.pdbqt"
if rec.exists(): rec.unlink()
ob = shutil.which("obabel")
print("obabel:", ob)
r = subprocess.run([ob, str(out), "-O", str(rec), "-h", "--partialcharge", "gasteiger", "-xr"],
                   capture_output=True, text=True, timeout=900)
print("obabel exit:", r.returncode, (r.stderr or "")[-400:])
if rec.exists():
    rl = rec.read_text(errors="replace").splitlines()
    print("receptor lines:", len(rl), "size:", rec.stat().st_size)
    print("head:", rl[:2])
    print("BRANCH/ROOT/TORSDOF lines:", sum(1 for l in rl if l.startswith(("ROOT", "BRANCH", "TORSDOF"))))
import json
(RAW / "txnd_box.json").write_text(json.dumps({"center": C.tolist(), "size": [24, 24, 24], "note": "centroid of Cys59,64 + residues 497-499 chain A atoms (2J3N)"}, indent=1))
print("DONE")
