"""Diagnose huge initial energy for NB-FCVQN1SR system: energy by force group + duplicate/coincident atoms."""
import zipfile, shlex, io
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
zp = ROOT / "results" / "batch1_raw" / "selected21_structures.zip"
with zipfile.ZipFile(zp) as z:
    name = next(n for n in z.namelist() if n.startswith("NB-FCVQN1SR-"))
    text = z.read(name).decode(errors="replace")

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
def col(*ns):
    for n in ns:
        if n in idx: return idx[n]
ca, cs = col("_atom_site.auth_asym_id", "_atom_site.label_asym_id"), col("_atom_site.auth_seq_id", "_atom_site.label_seq_id")
cx, cy, cz = idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"], idx["_atom_site.Cartn_z"]
ct = col("_atom_site.type_symbol"); cr = col("_atom_site.label_comp_id", "_atom_site.auth_comp_id"); cat = col("_atom_site.label_atom_id", "_atom_site.auth_atom_id")
atoms = []
for r in rows:
    atoms.append({"chain": r[ca], "seqid": int(r[cs]), "res": r[cr].strip().upper(), "atom": r[cat].strip().strip('"'),
                  "elem": r[ct].strip().upper() if ct is not None else "", "xyz": [float(r[cx]), float(r[cy]), float(r[cz])]})
print("CIF atoms:", len(atoms))
# coincident pairs (heavy atoms <0.5A apart, nonbonded neighbours will explode)
xyz = np.array([a["xyz"] for a in atoms])
close = 0; worst = []
for i0 in range(0, len(xyz), 500):
    d = np.sqrt(((xyz[i0:i0+500, None, :] - xyz[None, :, :]) ** 2).sum(axis=2))
    for ii in range(d.shape[0]):
        js = np.where((d[ii] > 0) & (d[ii] < 0.5))[0]
        for j in js:
            if i0 + ii < j:
                close += 1; worst.append((float(d[ii, j]), atoms[i0+ii], atoms[j]))
print("atom pairs <0.5A:", close)
for w in worst[:8]:
    print(w)

def to_pdb(atoms, ter_between=True):
    out = []; prev = None
    for i, a in enumerate(atoms, 1):
        if ter_between and prev is not None and a["chain"] != prev:
            out.append("TER")
        prev = a["chain"]
        an = a["atom"][:4]; elem = a["elem"] or "".join(ch for ch in an if ch.isalpha())[:2].upper()
        out.append(f"ATOM  {i:5d} {an:^4s} {a['res']:>3s} {a['chain']}{a['seqid']:4d}    {a['xyz'][0]:8.3f}{a['xyz'][1]:8.3f}{a['xyz'][2]:8.3f}  1.00 50.00          {elem:>2s}")
    out.append("TER"); out.append("END")
    return "\n".join(out) + "\n"

from pdbfixer import PDBFixer
from openmm.app import ForceField, Modeller, Simulation
from openmm import unit, VerletIntegrator, Platform, CustomExternalForce

for label, ter in [("WITH-TER-BETWEEN", True), ("NO-TER", False)]:
    pdb_text = to_pdb(atoms, ter_between=ter)
    fixer = PDBFixer(pdbfile=io.StringIO(pdb_text))
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues(); fixer.findMissingResidues()
    fixer.findMissingAtoms()
    print(f"\n[{label}] missingResidues={fixer.missingResidues} missingAtoms={getattr(fixer,'missingAtoms',None)}")
    fixer.addMissingAtoms(); fixer.addMissingHydrogens(7.4)
    print(f"[{label}] atoms after fixer: {fixer.topology.getNumAtoms()} residues: {fixer.topology.getNumResidues()}")
    model = Modeller(fixer.topology, fixer.positions)
    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")
    system = ff.createSystem(model.topology, nonbondedMethod=__import__("openmm").app.NoCutoff, constraints=__import__("openmm").app.HBonds)
    integ = VerletIntegrator(0.001)
    sim = Simulation(model.topology, system, integ, Platform.getPlatformByName("CPU"))
    sim.context.setPositions(model.positions)
    st = sim.context.getState(getEnergy=True)
    print(f"[{label}] total E = {st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole):.1f}")
    for fi in range(system.getNumForces()):
        f = system.getForce(fi)
        e = sim.context.getState(getEnergy=True, groups={fi}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if abs(e) > 1:
            print(f"   force {fi} {f.getName()}: {e:.1f}")
PYEOF = True
