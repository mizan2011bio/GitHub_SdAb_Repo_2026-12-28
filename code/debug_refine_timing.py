"""Diagnose refinement stages on ONE candidate (NB-FCVQN1SR batch1): CIF parse, PDBFixer, system build, minimize timing."""
import zipfile, shlex, time, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
ROOT = Path(__file__).resolve().parents[1]
zp = ROOT / "results" / "batch1_raw" / "selected21_structures.zip"
with zipfile.ZipFile(zp) as z:
    name = next(n for n in z.namelist() if n.startswith("NB-FCVQN1SR-"))
    text = z.read(name).decode(errors="replace")
print("cif chars:", len(text), flush=True)
# count atom_site rows + H atoms
n_atom = 0; n_h = 0
for ln in text.splitlines():
    if ln.startswith("ATOM") or ln.startswith("HETATM"):
        n_atom += 1
print("ATOM/HETATM lines in CIF text:", n_atom, flush=True)

from openmm.app import ForceField, Modeller, Simulation
from openmm import Platform
print("platforms:", [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())], flush=True)

# reuse conversion from refine script by importing functions via exec of file segment? simpler: replicate minimal parse
headers, rows, in_loop = [], [], False
for ln in text.splitlines():
    s = ln.strip()
    if s.startswith("_atom_site."):
        headers.append(s); in_loop = True; continue
    if in_loop:
        if s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s == "":
            if rows: break
            continue
        rows.append(shlex.split(s))
idx = {h: i for i, h in enumerate(headers)}
print("atom_site cols:", headers, flush=True)
print("rows parsed:", len(rows), flush=True)
