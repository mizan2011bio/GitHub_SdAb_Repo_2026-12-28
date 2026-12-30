"""TRi-1 control test per Amendment 2026-12-30: prep (must be single molecule), dock into SSU box, Vinardo rescore, pose checks."""
import csv, json, re, subprocess, time
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

ROOT = Path(__file__).resolve().parents[1]
TX = ROOT / "TXNRD_Screen"
REC = TX / "data_raw" / "TXNRD1_chainA_plusFAD.pdbqt"
LIG = TX / "ligands"; LIG.mkdir(parents=True, exist_ok=True)
POSES = TX / "poses_top1"; POSES.mkdir(parents=True, exist_ok=True)
box = json.loads((TX / "data_raw" / "txnd_box.json").read_text()); cent = box["center"]
VINA = ROOT / "tools" / "vina_1.2.5_win.exe"

NAME = "TRi1_CID2801235"
SMI = "COC1=NC(=C(C=C1)[N+](=O)[O-])S(=O)(=O)C2=CC=C(C=C2)Cl"
mol = Chem.MolFromSmiles(SMI)
print("mol fragments:", len(Chem.GetMolFrags(mol)), flush=True)
mol = Chem.AddHs(mol)
ps = AllChem.ETKDGv3(); ps.randomSeed = 42
print("embed:", AllChem.EmbedMolecule(mol, ps), flush=True)
try: AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
except Exception as e: print("mmff skip:", str(e)[:100], flush=True)
setups = MoleculePreparation().prepare(mol)
pdbqt, okk, err = PDBQTWriterLegacy.write_string(setups[0])
print("meeko ok:", okk, "err:", err, flush=True)
ligp = LIG / f"{NAME}.pdbqt"; ligp.write_text(pdbqt)
print("wrote", ligp, len(pdbqt), flush=True)

outp = POSES / f"{NAME}_top1.pdbqt"
cmd = [str(VINA), "--receptor", str(REC), "--ligand", str(ligp),
       "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
       "--size_x", "24", "--size_y", "24", "--size_z", "24",
       "--exhaustiveness", "8", "--num_modes", "20", "--seed", "42", "--cpu", "4", "--out", str(outp)]
t0=time.time()
r = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
print("vina exit:", r.returncode, "secs:", round(time.time()-t0,1), flush=True)
affs=[]
for ln in (r.stdout or "").splitlines():
    parts = ln.strip().split()
    if parts and parts[0].isdigit():
        try: affs.append(float(parts[1]))
        except Exception: pass
print("vina affinities top5:", affs[:5], flush=True)
print(((r.stdout or "")[-1500:]), flush=True)

# top pose coords
coords=[]; inm=False
for ln in outp.read_text(errors="replace").splitlines():
    if ln.startswith("MODEL"): inm=True; continue
    if ln.startswith("ENDMDL"): break
    if inm and (ln.startswith("ATOM") or ln.startswith("HETATM")):
        try: coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])])
        except Exception: pass
C = np.array(coords); print("top pose atoms:", len(C), flush=True)

# vinardo rescore top pose (strip MODEL)
lines = outp.read_text(errors="replace").splitlines()
block, inm = [], False
for ln in lines:
    if ln.startswith("MODEL"): inm=True; continue
    if ln.startswith("ENDMDL"): break
    if inm: block.append(ln)
single = POSES / f"{NAME}_single.pdbqt"; single.write_text("\n".join(block or lines)+"\n")
cmd2 = [str(VINA), "--scoring", "vinardo", "--score_only", "--receptor", str(REC), "--ligand", str(single),
        "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
        "--size_x", "24", "--size_y", "24", "--size_z", "24", "--cpu", "4"]
r2 = subprocess.run(cmd2, capture_output=True, text=True, timeout=300)
vin=None
for ln in (r2.stdout or "").splitlines():
    if "Free Energy of Binding" in ln or "Affinity" in ln:
        mm = re.search(r"(-?\d+\.\d+)", ln.split(":")[-1] if ":" in ln else ln)
        if mm: vin=float(mm.group(1))
print("vinardo:", vin, flush=True)

# pose checks vs 2J3N chain A
lines2 = (TX/"data_raw"/"2J3N.pdb").read_text(errors="replace").splitlines()
def xyz(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
site = np.array([xyz(l) for l in lines2 if l.startswith("ATOM") and l[21]=="A" and int(l[22:26]) in (59,64)])
allp = np.array([xyz(l) for l in lines2 if l.startswith("ATOM") and l[21]=="A"])
if len(C):
    ds = np.sqrt(((C[:,None,:]-site[None,:,:])**2).sum(axis=2))
    da = np.sqrt(((C[:,None,:]-allp[None,:,:])**2).sum(axis=2))
    print(f"pose min-to-Cys59/64={ds.min():.2f}A min-to-target={da.min():.2f}A", flush=True)
    print(f"centroid={C.mean(axis=0).round(2)} box_center={cent}", flush=True)

row = {"Name": NAME, "SMILES": SMI, "vina_affinity": affs[0] if affs else "", "vinardo_affinity": vin if vin is not None else "", "status": "ok" if affs else "dockfail", "note": "TRi-1 control test per Amendment 2026-12-30; non-covalent dock only (Sec498 absent in 2J3N chain A)"}
with open(TX/"tri1_control_result.csv","w",newline="") as fh:
    w=csv.DictWriter(fh, fieldnames=list(row.keys())); w.writeheader(); w.writerow(row)
print("saved tri1_control_result.csv", flush=True)
print("TRI1 TEST DONE", flush=True)
