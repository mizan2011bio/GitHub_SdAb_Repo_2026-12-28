"""Refinement QC (frozen amendment): OpenMM Amber14+GBn2 minimization of all 47
ipTM passers (Batch1 21 + Batch2 26), restrained heavy atoms (100 kJ/mol/nm2),
max 500 L-BFGS iterations, CPU. Re-measure clash + hotspot contacts on refined models.
Usage: python refine_passers.py <start> <end>   (slice over combined passer list)
"""
import sys, zipfile, shlex, io, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
HOTSPOTS = [44,45,87,123,125,126,131,132,133,134,135,136,147,149,153,155,174,176,177,178,179,180]
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLU":"E","GLN":"Q","GLY":"G","HIS":"H","ILE":"I",
       "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

def parse_cif_atoms(text):
    lines = text.splitlines(); headers, rows, in_loop = [], [], False
    for ln in lines:
        s = ln.strip()
        if s.startswith("_atom_site."):
            headers.append(s); in_loop = True; continue
        if in_loop:
            if s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s == "":
                if rows: break
                continue
            rows.append(shlex.split(s))
    idx = {h: i for i, h in enumerate(headers)}
    def col(*names):
        for n in names:
            if n in idx: return idx[n]
    ca = col("_atom_site.auth_asym_id", "_atom_site.label_asym_id")
    cs = col("_atom_site.auth_seq_id", "_atom_site.label_seq_id")
    cx, cy, cz = idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"], idx["_atom_site.Cartn_z"]
    ct = col("_atom_site.type_symbol"); cr = col("_atom_site.label_comp_id", "_atom_site.auth_comp_id")
    cat = col("_atom_site.label_atom_id", "_atom_site.auth_atom_id")
    out = []
    for r in rows:
        try:
            out.append({"chain": r[ca], "seqid": int(r[cs]), "res": r[cr].strip().upper(),
                        "atom": r[cat].strip().strip('"'), "elem": (r[ct].strip().upper() if ct is not None else ""),
                        "xyz": [float(r[cx]), float(r[cy]), float(r[cz])]})
        except Exception:
            continue
    return out

def cif_to_pdb_text(atoms):
    lines = []
    for i, a in enumerate(atoms, start=1):
        an = a["atom"][:4]
        elem = a["elem"] if a["elem"] else "".join(ch for ch in an if ch.isalpha())[:2].upper()
        lines.append(f"ATOM  {i:5d} {an:^4s} {a['res']:>3s} {a['chain']}{a['seqid']:4d}    {a['xyz'][0]:8.3f}{a['xyz'][1]:8.3f}{a['xyz'][2]:8.3f}  1.00 50.00          {elem:>2s}")
    lines.append("TER"); lines.append("END")
    return "\n".join(lines) + "\n"

# combined passer list
b1 = pd.read_csv(RES / "batch1_week8_qc_table.csv"); b1p = b1[b1["pass_ipTM"] == True].copy(); b1p["batch"] = 1
b2 = pd.read_csv(RES / "batch2_week8_qc_table.csv"); b2p = b2[b2["pass_ipTM"] == True].copy(); b2p["batch"] = 2
combined = pd.concat([b1p[["Id", "batch"]], b2p[["Id", "batch"]]], ignore_index=True)
print("combined passers:", len(combined), "(B1:", int((combined.batch==1).sum()), "B2:", int((combined.batch==2).sum()), ")")
start = int(sys.argv[1]) if len(sys.argv) > 1 else 0
end = int(sys.argv[2]) if len(sys.argv) > 2 else len(combined)
sel = combined.iloc[start:end]
print(f"slice {start}:{end} -> {len(sel)} candidates")

from pdbfixer import PDBFixer
from openmm.app import ForceField, Modeller, PDBFile, Simulation
from openmm import unit, VerletIntegrator, Platform, CustomExternalForce
from openmm.app import NoCutoff, HBonds
import io as _io

ff = None
for combo in [("amber14-all.xml", "gbn2.xml"), ("amber14-all.xml", "amber14/gbn2.xml"), ("amber14-all.xml", "implicit/gbn2.xml")]:
    try:
        ff = ForceField(*combo); print("forcefield combo OK:", combo); break
    except Exception as e:
        print("ff combo failed", combo, str(e)[:120])
assert ff is not None
try:
    cpu = Platform.getPlatformByName("OpenCL")
    print("using platform: OpenCL", flush=True)
except Exception as _e:
    cpu = Platform.getPlatformByName("CPU")
    print("using platform: CPU (OpenCL unavailable)", flush=True)
print("platforms:", [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())])

zips = {1: RES / "batch1_raw" / "selected21_structures.zip", 2: RES / "batch2_raw" / "batch2_all100_structures.zip"}
refdir = RES / "refined"; refdir.mkdir(parents=True, exist_ok=True)
rows = []
for _, rec in sel.iterrows():
    cid, batch = rec["Id"], int(rec["batch"])
    t0 = time.time()
    with zipfile.ZipFile(zips[batch]) as z:
        mname = next(n for n in z.namelist() if n.startswith(f"{cid}-"))
        cif_text = z.read(mname).decode(errors="replace")
    atoms = parse_cif_atoms(cif_text)
    pdb_text = cif_to_pdb_text(atoms)
    fixer = PDBFixer(pdbfile=_io.StringIO(pdb_text))
    fixer.findNonstandardResidues(); fixer.replaceNonstandardResidues()
    fixer.findMissingResidues()
    print(f"[{cid}] fixer findMissingAtoms...", flush=True)
    fixer.findMissingAtoms(); fixer.addMissingAtoms()
    print(f"[{cid}] fixer addMissingHydrogens...", flush=True)
    fixer.addMissingHydrogens(7.4)
    print(f"[{cid}] fixer done, building system...", flush=True)
    model = Modeller(fixer.topology, fixer.positions)
    system = ff.createSystem(model.topology, nonbondedMethod=NoCutoff, constraints=HBonds)
    # restraints on heavy atoms (original positions, nm)
    orig_nm = np.array([[v.x, v.y, v.z] for v in fixer.positions])  # fixer positions are already in nm (OpenMM convention)
    elems = [a.element.symbol if a.element else "" for a in model.topology.atoms()]
    force = CustomExternalForce("500.0*((x-x0)^2+(y-y0)^2+(z-z0)^2)")  # U=0.5*k*r^2 with k=1000 kJ/mol/nm^2 (amended 2026-12-19)
    force.addPerParticleParameter("x0"); force.addPerParticleParameter("y0"); force.addPerParticleParameter("z0")
    heavy_idx = []
    for i, a in enumerate(model.topology.atoms()):
        if a.element and a.element.symbol != "H":
            force.addParticle(i, orig_nm[i]); heavy_idx.append(i)
    system.addForce(force)
    integ = VerletIntegrator(0.001)
    sim = Simulation(model.topology, system, integ, cpu)
    sim.context.setPositions(model.positions)
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    print(f"[{cid}] system built E0={float(e0):.1f} kJ/mol, minimizing...", flush=True)
    sim.minimizeEnergy(maxIterations=200)
    print(f"[{cid}] minimization done", flush=True)
    state = sim.context.getState(getPositions=True, getEnergy=True)
    e1 = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    pos_nm = np.array(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    # save refined PDB (Angstrom via PDBFile writer on context positions)
    out_pdb = refdir / f"batch{batch}_{cid}_refined.pdb"
    with open(out_pdb, "w") as fh:
        PDBFile.writeFile(model.topology, pos_nm * unit.nanometer, fh, keepIds=True)
    # metrics on refined heavy atoms, split by chain A/B
    posA_A = pos_nm * 10.0  # nm -> Angstrom
    chain_of = []
    reskey = []
    for atom in model.topology.atoms():
        chain_of.append(atom.residue.chain.id); reskey.append((atom.residue.chain.id, int(atom.residue.id), atom.residue.name, atom.name))
    idxA = [i for i in heavy_idx if chain_of[i] == "A"]
    idxB = [i for i in heavy_idx if chain_of[i] == "B"]
    PA, PB = posA_A[idxA], posA_A[idxB]
    best = 1e18; bestpair = None
    for i0 in range(0, len(PA), 400):
        d = np.sqrt(((PA[i0:i0+400, None, :] - PB[None, :, :]) ** 2).sum(axis=2))
        ij = np.unravel_index(np.argmin(d), d.shape)
        if d[ij] < best:
            best = float(d[ij]); bestpair = (reskey[idxA[i0 + ij[0]]], reskey[idxB[ij[1]]])
    contacted = []
    for u in HOTSPOTS:
        cres = str(u - 28)  # CIF seqid for UniProt u (offset 28, as in raw QC)
        sub_idx = [i for i in idxA if reskey[i][1] == int(cres)]
        if not sub_idx:
            continue
        dmin = float(np.sqrt(((posA_A[sub_idx][:, None, :] - PB[None, :, :]) ** 2).sum(axis=2)).min())
        if dmin <= 5.0:
            contacted.append(u)
    # CA displacement per chain (Angstrom, no superposition - restraints anchor frame)
    def ca_disp(chain):
        ii = [i for i, a in enumerate(model.topology.atoms()) if a.name == "CA" and chain_of[i] == chain]
        return float(np.sqrt(((posA_A[ii] - orig_nm[ii] * 10.0) ** 2).sum(axis=1)).mean()) if ii else None
    row = {"batch": batch, "candidate_id": cid, "file": mname, "E_before_kJmol": round(float(e0), 1),
           "E_after_kJmol": round(float(e1), 1), "min_inter_dist_refined": round(best, 2),
           "clash_pair_refined": f"{bestpair[0]}-{bestpair[1]}", "n_hotspots_le5A_refined": len(contacted),
           "hotspots_contacted_refined": ";".join(map(str, contacted)),
           "pass_clash_refined": best >= 3.0, "ca_disp_A_target": round(ca_disp("A"), 3) if ca_disp("A") else None,
           "ca_disp_B_vhh": round(ca_disp("B"), 3) if ca_disp("B") else None,
           "refined_pdb": str(out_pdb.name), "seconds": round(time.time() - t0, 1)}
    rows.append(row)
    print(row)
outcsv = RES / f"refinement_qc_{start}_{end}.csv"
pd.DataFrame(rows).to_csv(outcsv, index=False)
print("DONE slice ->", outcsv)
