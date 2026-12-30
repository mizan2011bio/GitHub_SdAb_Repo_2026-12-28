"""V1 analysis per frozen protocol: TRi-1 validation gate + hit gate with pose contact/clash checks."""
import numpy as np, pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TX = ROOT / "TXNRD_Screen"
d = pd.read_csv(TX / "txnr1_V1_screen103_results.csv")
print("rows:", len(d), "ok:", (d["status"]=="ok").sum(), "vina non-null:", d["vina_affinity"].notna().sum())
v = d.dropna(subset=["vina_affinity"]).sort_values("vina_affinity").reset_index(drop=True)
v["vina_rank"] = range(1, len(v)+1)
v["vinardo_rank"] = v["vinardo_affinity"].rank(method="min")
print("\nTop 15 by Vina:")
print(v[["vina_rank","Name","vina_affinity","vinardo_affinity","vinardo_rank"]].head(15).to_string(index=False))
for label in ["TRi1_CID2801235", "AURANOFIN_orgfrag_CID16667669", "ML385_control_CID1383822", "SM-KANHZHCS", "SM-H2XXKEXX"]:
    r = v[v["Name"]==label]
    if len(r): print(label, r[["vina_rank","vina_affinity","vinardo_affinity","vinardo_rank"]].to_string(index=False))
    else: print(label, "NOT FOUND")

# pose checks
pdb_lines = (TX/"data_raw"/"TXNRD1_V1_chainC_plusFAD.pdb").read_text(errors="replace").splitlines()
def xyz(l): return np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
def info(l): return f"{l[17:20].strip()}{int(l[22:26])}.{l[12:16].strip()}"
atoms = [l for l in pdb_lines if l.startswith("ATOM") or l.startswith("HETATM")]
P = np.array([xyz(l) for l in atoms])
tail_idx = [i for i,l in enumerate(atoms) if l.startswith("ATOM") and int(l[22:26]) in (496,497,498,499)]
tail = P[tail_idx]
print(f"\ntail atoms (496-499): {len(tail)}; target atoms: {len(P)}")

def topcoords(pf):
    coords=[]; inm=False
    for ln in pf.read_text(errors="replace").splitlines():
        if ln.startswith("MODEL"): inm=True; continue
        if ln.startswith("ENDMDL"): break
        if inm and (ln.startswith("ATOM") or ln.startswith("HETATM")):
            try: coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])])
            except Exception: pass
    return np.array(coords)

def check(name):
    pf = TX/"poses_V1"/f"{name}_top1.pdbqt"
    if not pf.exists(): return (name, None, None, "nopose")
    C = topcoords(pf)
    if len(C)==0: return (name, None, None, "nocoords")
    dt = np.sqrt(((C[:,None,:]-tail[None,:,:])**2).sum(axis=2))
    da = np.sqrt(((C[:,None,:]-P[None,:,:])**2).sum(axis=2))
    return (name, round(float(dt.min()),2), round(float(da.min()),2), "ok")

print("\nPose checks (top10 + controls):")
for nm in list(v.head(10)["Name"]) + ["TRi1_CID2801235", "AURANOFIN_orgfrag_CID16667669"]:
    print(" ", check(nm))

# Frozen gates
tri = v[v["Name"]=="TRi1_CID2801235"]
tri_aff = float(tri["vina_affinity"].iloc[0]) if len(tri) else None
tri_rank = int(tri["vina_rank"].iloc[0]) if len(tri) else None
_, tri_dt, tri_da, _ = check("TRi1_CID2801235")
validated = (tri_rank is not None and tri_rank <= 11 and tri_dt is not None and tri_dt <= 5.0 and tri_da is not None and tri_da >= 3.0)
print(f"\nTRi-1 Vina={tri_aff} rank={tri_rank}/103 tail={tri_dt} minTarget={tri_da}")
print("V1 VALIDATED:", validated)
q75 = float(v["vinardo_affinity"].quantile(0.25))
print("Vinardo Q1 (top quartile threshold, lower better):", round(q75,3))
print("\nHit gate (only if validated): Vina < TRi1 AND Vinardo <= Q1 AND tail<=5 AND minTarget>=3")
hits=[]
for _, r in v.iterrows():
    if not validated: break
    if float(r["vina_affinity"]) >= tri_aff: continue
    if pd.isna(r["vinardo_affinity"]) or float(r["vinardo_affinity"]) > q75: continue
    nm, dt, da, st = check(r["Name"])
    if dt is not None and dt <= 5.0 and da is not None and da >= 3.0:
        hits.append((r["Name"], float(r["vina_affinity"]), float(r["vinardo_affinity"]), dt, da, int(r["vina_rank"])))
print(hits if hits else "(none / not validated)")
v.to_csv(TX/"txnr1_V1_ranked.csv", index=False)
print("saved txnr1_V1_ranked.csv")
