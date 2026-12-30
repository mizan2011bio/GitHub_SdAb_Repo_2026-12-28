"""V1 prep: 2J3N chain C (+FAD if present on C) extraction, tail QC, box (497-499 centroid), rigid PDBQT."""
import json, subprocess, shutil
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "TXNRD_Screen" / "data_raw"
src = RAW / "candidates" / "2J3N.pdb"
lines = src.read_text(errors="replace").splitlines()

chainC, hetC = [], []
for l in lines:
    if l.startswith("ATOM") and l[21] == "C":
        chainC.append(l)
    if l.startswith("HETATM") and l[21] == "C":
        hetC.append(l)
resids = sorted(set(int(l[22:26]) for l in chainC))
print(f"chain C atoms={len(chainC)} residues {resids[0]}-{resids[-1]} n_res={len(resids)}")
for rn in [59, 64, 496, 497, 498, 499]:
    names = [l[12:16].strip() for l in chainC if int(l[22:26]) == rn]
    rn_name = next((l[17:20].strip() for l in chainC if int(l[22:26]) == rn), None)
    print(f" res {rn} {rn_name}: atoms {names}")
hets = sorted(set(l[17:20].strip() for l in hetC))
print("chain C HETATM resnames:", hets)
for h in hets:
    n = sum(1 for l in hetC if l[17:20].strip() == h)
    print(f"  {h}: {n} atoms")

keep_het = [l for l in hetC if l[17:20].strip() == "FAD"]
print("keeping FAD atoms:", len(keep_het), "(NAP/HOH excluded; recorded)")
out = RAW / "TXNRD1_V1_chainC_plusFAD.pdb"
with open(out, "w") as f:
    f.write("\n".join(chainC) + "\nTER\n")
    f.write("\n".join(keep_het) + ("\n" if keep_het else "") + "END\n")
print("wrote", out)

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
tail = [xyz(l) for l in chainC if int(l[22:26]) in (497, 498, 499)]
C = np.mean(tail, axis=0)
print("tail 497-499 atoms:", len(tail), "centroid:", C.round(2))
box = {"center": C.tolist(), "size": [22, 22, 22],
       "note": "centroid of 2J3N chain-C atoms residues 497-499 (Cys497, Cys498[Sec498 modelled as Cys], Gly499). Frozen V1 protocol 2026-12-30."}
(RAW / "txnd_box_v1.json").write_text(json.dumps(box, indent=1))
print("box written")

rec = RAW / "TXNRD1_V1_chainC_plusFAD.pdbqt"
if rec.exists(): rec.unlink()
ob = shutil.which("obabel")
r = subprocess.run([ob, str(out), "-O", str(rec), "-h", "--partialcharge", "gasteiger", "-xr"],
                   capture_output=True, text=True, timeout=900)
print("obabel exit:", r.returncode, (r.stderr or "")[-300:])
if rec.exists():
    rl = rec.read_text(errors="replace").splitlines()
    bad = sum(1 for l in rl if l.startswith(("ROOT", "BRANCH", "TORSDOF")))
    print("receptor lines:", len(rl), "size:", rec.stat().st_size, "flex-tags:", bad)
    print("head:", rl[:2])
print("V1 PREP DONE")
