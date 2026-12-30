"""Inspect candidate TXNRD1 PDBs for C-terminal residues 490-499, SEC residue, organism, FAD.
Downloads PDB files into TXNRD_Screen/data_raw/candidates if missing."""
import requests, re
from pathlib import Path
from collections import defaultdict

ROOT = Path(r"C:\Users\DR MIZAN\OneDrive\Desktop\SdAb\Total_Findings_2026-12-21")
OUT = ROOT / "TXNRD_Screen" / "data_raw" / "candidates"
OUT.mkdir(parents=True, exist_ok=True)
H = {"User-Agent": "TXNRD1-Sec498-check/1.0"}
CANDIDATES = ["1H6V", "2CFY", "2J3N", "1F6M", "6SDA", "3E1C", "5VJE", "2V1D", "1ZRX"]

def parse_pdb(path):
    text = path.read_text(errors="replace").splitlines()
    res = {}  # (chain, resseq) -> (resname, n_atoms)
    chains = defaultdict(list)
    het = defaultdict(set)
    for l in text:
        if l.startswith("ATOM"):
            ch = l[21]; rn = int(l[22:26]); name = l[17:20].strip()
            res[(ch, rn)] = name
            chains[ch].append(rn)
        elif l.startswith("HETATM"):
            het[l[21]].add(l[17:20].strip())
    return res, chains, het

for pid in CANDIDATES:
    pdb = OUT / f"{pid}.pdb"
    if not pdb.exists():
        r = requests.get(f"https://files.rcsb.org/download/{pid}.pdb", timeout=120, headers=H)
        print(pid, "download", r.status_code, len(r.content))
        if not r.ok: continue
        pdb.write_bytes(r.content)
    try:
        res, chains, het = parse_pdb(pdb)
    except Exception as e:
        print(pid, "ERR", str(e)[:120]); continue
    print(f"\n== {pid} ==")
    for ch in sorted(chains):
        rns = sorted(chains[ch])
        tail = {i: res.get((ch, i), "-") for i in range(490, 501)}
        sec_res = [rn for (c, rn), nm in res.items() if c == ch and nm in ("SEC", "MSE", "SEH")]
        print(f" chain {ch}: res {rns[0]}-{rns[-1]} n={len(rns)} tail490-500={tail} SEC/MSE={[ (i,res[(ch,i)]) for i in rns if (ch,i) in res and res[(ch,i)] in ('SEC','MSE','SEH') ]} het={sorted(het.get(ch,[]))[:8]}")
