"""V1 full screen (frozen protocol 2026-12-30): 101 library + auranofin proxy + TRi-1 control.
Target: 2J3N chain C + FAD rigid; box = 497-499 centroid (txnd_box_v1.json), size 22.
Vina exh8/nm1/seed42 + Vinardo rescore. Resumable CSV."""
import csv, json, re, subprocess, time
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

ROOT = Path(__file__).resolve().parents[1]
TX = ROOT / "TXNRD_Screen"
REC = TX / "data_raw" / "TXNRD1_V1_chainC_plusFAD.pdbqt"
box = json.loads((TX / "data_raw" / "txnd_box_v1.json").read_text()); cent = box["center"]
VINA = ROOT / "tools" / "vina_1.2.5_win.exe"
LIG = TX / "ligands"; LIG.mkdir(parents=True, exist_ok=True)
POSES = TX / "poses_V1"; POSES.mkdir(parents=True, exist_ok=True)

lib = pd.read_csv(ROOT / "data" / "screen_seed1_candidates.csv")
items = [(str(r["Name"]), str(r["Molecule"])) for _, r in lib.iterrows()]
items.append(("AURANOFIN_orgfrag_CID16667669", "CCP(CC)CC.CC(=O)OCC1C(C(C(C(O1)[S-])OC(=O)C)OC(=O)C)OC(=O)C.[Au+]"))
items.append(("TRi1_CID2801235", "COC1=NC(=C(C=C1)[N+](=O)[O-])S(=O)(=O)C2=CC=C(C=C2)Cl"))
print("total compounds:", len(items), flush=True)

OUTCSV = TX / "txnr1_V1_screen103_results.csv"
done = {}
if OUTCSV.exists():
    for row in csv.DictReader(open(OUTCSV)): done[row["Name"]] = row
mode = "a" if OUTCSV.exists() else "w"
prep = MoleculePreparation()
with open(OUTCSV, mode, newline="") as fh:
    w = csv.writer(fh)
    if not done and mode == "w":
        w.writerow(["Name", "SMILES", "vina_affinity", "vinardo_affinity", "status", "note"])
    for name, smi in items:
        if name in done: continue
        t0 = time.time(); note = ""
        try:
            mol = Chem.MolFromSmiles(smi)
            if mol is None: raise ValueError("parse fail")
            frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
            if len(frags) > 1:
                mol = max(frags, key=lambda f: f.GetNumHeavyAtoms())
                note = f"multi-fragment: largest organic fragment docked (nfrag={len(frags)})"
            mol = Chem.AddHs(mol)
            ps = AllChem.ETKDGv3(); ps.randomSeed = 42
            if AllChem.EmbedMolecule(mol, ps) != 0:
                ps.useRandomCoords = True
                if AllChem.EmbedMolecule(mol, ps) != 0: raise ValueError("embed fail")
            try: AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
            except Exception: pass
            setups = prep.prepare(mol)
            pdbqt, okk, err = PDBQTWriterLegacy.write_string(setups[0])
            if not okk: raise ValueError(str(err)[:80])
            ligp = LIG / f"{name}.pdbqt"; ligp.write_text(pdbqt)
            outp = POSES / f"{name}_top1.pdbqt"
            cmd = [str(VINA), "--receptor", str(REC), "--ligand", str(ligp),
                   "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
                   "--size_x", "22", "--size_y", "22", "--size_z", "22",
                   "--exhaustiveness", "8", "--num_modes", "1", "--seed", "42", "--cpu", "4", "--out", str(outp)]
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
            aff = None
            for ln in (r.stdout or "").splitlines():
                parts = ln.strip().split()
                if parts and parts[0] == "1":
                    try: aff = float(parts[1])
                    except Exception: pass
                    break
            vin = None
            if outp.exists():
                lines = outp.read_text(errors="replace").splitlines()
                block, inm = [], False
                for ln in lines:
                    if ln.startswith("MODEL"): inm = True; continue
                    if ln.startswith("ENDMDL"): break
                    if inm: block.append(ln)
                single = POSES / f"{name}_single.pdbqt"; single.write_text("\n".join(block or lines) + "\n")
                cmd2 = [str(VINA), "--scoring", "vinardo", "--score_only", "--receptor", str(REC), "--ligand", str(single),
                        "--center_x", f"{cent[0]:.2f}", "--center_y", f"{cent[1]:.2f}", "--center_z", f"{cent[2]:.2f}",
                        "--size_x", "22", "--size_y", "22", "--size_z", "22", "--cpu", "4"]
                r2 = subprocess.run(cmd2, capture_output=True, text=True, timeout=300)
                for ln in (r2.stdout or "").splitlines():
                    if "Free Energy of Binding" in ln or "Affinity" in ln:
                        mm = re.search(r"(-?\d+\.\d+)", ln.split(":")[-1] if ":" in ln else ln)
                        if mm: vin = float(mm.group(1))
            status = "ok" if aff is not None else "dockfail"
        except Exception as e:
            aff, vin, status = None, None, f"ERR:{str(e)[:60]}"
        w.writerow([name, smi, aff if aff is not None else "", vin if vin is not None else "", status, note]); fh.flush()
        print(f"{name} vina={aff} vinardo={vin} ({round(time.time()-t0,1)}s) {status} {note}", flush=True)
print("V1 SCREEN DONE", flush=True)
