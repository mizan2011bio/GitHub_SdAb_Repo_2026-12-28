"""V1 control test only: dock TRi-1 into C-tail box (2J3N chain C), pose contact/clash vs residues 496-499."""
import csv, json, re, subprocess, time
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

ROOT = Path(__file__).resolve().parents[1]
TX = ROOT / "TXNRD_Screen"
REC = TX / "data_raw" / "TXNRD1_V1_chainC_plusFAD.pdbqt"
box = json.loads((TX / "data_raw" / "txnd_box_v1.json").read_text()); cent = box["center"]
VINA = ROOT / "tools" / "vina_1.2.5_win.exe"
LIG = TX / "ligands"; POSES = TX / "poses_top1"
NAME = "TRi1_CID2801235"
SMI = "COC1=NC(=C(C=C1)[N+](=O)[O-])S(=O)(=O)C2=CC=C(C=C2)Cl"

ligp = LIG / f"{NAME}.pdbqt"
if not ligp.exists():
    mol = Chem.MolFromSmiles(SMI); mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = 42
    AllChem.EmbedMolecule(mol, ps)
    try: AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
    except Exception: pass
    setups = MoleculePreparation().prepare(mol)
    pdbqt, okk, err = PDBQTWriterLegacy.write_string(setups[0])
    print("prep (new):", okk, err, len(pdbqt), flush=True)
    ligp.write_text(pdbqt)
else:
    print("reusing existing ligand pdbqt:", ligp, flush=True)

outp = POSES / f"V1_{NAME}_top20.pdbqt"
cmd = [str(VINA), "--receptor", str(REC), "--ligand", str(ligp),
       "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
       "--size_x", "22", "--size_y", "22", "--size_z", "22",
       "--exhaustiveness", "8", "--num_modes", "20", "--seed", "42", "--cpu", "4", "--out", str(outp)]
r = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
print("vina exit:", r.returncode, flush=True)
affs = []
for ln in (r.stdout or "").splitlines():
    parts = ln.strip().split()
    if parts and parts[0].isdigit():
        try: affs.append(float(parts[1]))
        except Exception: pass
print("vina top5:", affs[:5], flush=True)
print(((r.stdout or "")[-1200:]), flush=True)

coords=[]; inm=False
for ln in outp.read_text(errors="replace").splitlines():
    if ln.startswith("MODEL"): inm=True; continue
    if ln.startswith("ENDMDL"): break
    if inm and (ln.startswith("ATOM") or ln.startswith("HETATM")):
        try: coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])])
        except Exception: pass
C = np.array(coords); print("top pose atoms:", len(C), flush=True)

lines = outp.read_text(errors="replace").splitlines()
block, inm = [], False
for ln in lines:
    if ln.startswith("MODEL"): inm=True; continue
    if ln.startswith("ENDMDL"): break
    if inm: block.append(ln)
single = POSES / f"V1_{NAME}_single.pdbqt"; single.write_text("\n".join(block or lines)+"\n")
cmd2 = [str(VINA), "--scoring", "vinardo", "--score_only", "--receptor", str(REC), "--ligand", str(single),
        "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
        "--size_x", "22", "--size_y", "22", "--size_z", "22", "--cpu", "4"]
r2 = subprocess.run(cmd2, capture_output=True, text=True, timeout=300)
vin=None
for ln in (r2.stdout or "").splitlines():
    if "Free Energy of Binding" in ln or "Affinity" in ln:
        mm = re.search(r"(-?\d+\.\d+)", ln.split(":")[-1] if ":" in ln else ln)
        if mm: vin=float(mm.group(1))
print("vinardo:", vin, flush=True)

pdb_lines = (TX/"data_raw"/"TXNRD1_V1_chainC_plusFAD.pdb").read_text(errors="replace").splitlines()
def xyz(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
tail = np.array([xyz(l) for l in pdb_lines if l.startswith("ATOM") and int(l[22:26]) in (496,497,498,499)])
allp = np.array([xyz(l) for l in pdb_lines if l.startswith("ATOM")])
fad = np.array([xyz(l) for l in pdb_lines if l.startswith("HETATM")])
if len(C):
    dt = np.sqrt(((C[:,None,:]-tail[None,:,:])**2).sum(axis=2))
    da = np.sqrt(((C[:,None,:]-allp[None,:,:])**2).sum(axis=2))
    print(f"pose min-to-tail496-499={dt.min():.2f}A min-to-target={da.min():.2f}A FADatoms={len(fad)}", flush=True)
    print(f"centroid={C.mean(axis=0).round(2)} box_center={[round(x,2) for x in cent]}", flush=True)

row = {"Name": NAME, "SMILES": SMI, "vina_affinity": affs[0] if affs else "", "vinardo_affinity": vin if vin is not None else "", "status": "ok" if affs else "dockfail", "note": "V1 C-tail box (2J3N chain C 497-499 centroid); non-covalent dock only"}
with open(TX/"tri1_V1_control_result.csv","w",newline="") as fh:
    w=csv.DictWriter(fh, fieldnames=list(row.keys())); w.writeheader(); w.writerow(row)
print("saved tri1_V1_control_result.csv", flush=True)
print("V1 CONTROL TEST DONE", flush=True)
