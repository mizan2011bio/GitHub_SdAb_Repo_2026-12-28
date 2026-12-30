import numpy as np
from pathlib import Path

root = Path(r"C:\Users\DR MIZAN\OneDrive\Desktop\SdAb\Total_Findings_2026-12-21\TXNRD_Screen")
pdb_lines = (root / 'data_raw' / 'TXNRD1_V1_chainC_plusFAD.pdb').read_text(errors='replace').splitlines()

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

def info(l):
    return f"{l[17:20].strip()}{int(l[22:26])}.{l[12:16].strip()}({l[21]})"

atoms = [l for l in pdb_lines if l.startswith('ATOM') or l.startswith('HETATM')]
print('total atoms incl FAD:', len(atoms), 'ATOM:', sum(1 for l in atoms if l.startswith('ATOM')), 'HETATM:', sum(1 for l in atoms if l.startswith('HETATM')))
P = np.array([xyz(l) for l in atoms])
for nm in ['ML385_control_CID1383822', 'SM-KANHZHCS', 'TRi1_CID2801235']:
    pf = root / 'poses_V1' / f'{nm}_top1.pdbqt'
    coords = []
    inm = False
    for ln in pf.read_text(errors='replace').splitlines():
        if ln.startswith('MODEL'):
            inm = True
            continue
        if ln.startswith('ENDMDL'):
            break
        if inm and (ln.startswith('ATOM') or ln.startswith('HETATM')):
            try:
                coords.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            except Exception:
                pass
    C = np.array(coords)
    d = np.sqrt(((C[:, None, :] - P[None, :, :]) ** 2).sum(axis=2))
    i, k = np.unravel_index(np.argmin(d), d.shape)
    print(nm, 'closest:', round(float(d[i, k]), 3), 'ligand atom', int(i), 'target:', info(atoms[k]))
    mask = np.array([l.startswith('ATOM') for l in atoms])
    d2 = d[:, mask]
    i2, k2 = np.unravel_index(np.argmin(d2), d2.shape)
    idx = np.where(mask)[0][k2]
    print('  protein-only closest:', round(float(d2[i2, k2]), 3), info(atoms[idx]))
