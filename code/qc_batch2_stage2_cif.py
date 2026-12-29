"""Week 8 QC stage 2: clash + hotspot-contact coverage from downloaded CIFs (top-4 selected).
Hotspots (UniProt): 44,45,87,123,125,126,131,132,133,134,135,136,147,149,153,155,174,176,177,178,179,180
"""
import shutil, zipfile, shlex
from pathlib import Path
import numpy as np
import pandas as pd

SRC = Path(r"C:\Users\DRMIZA~1\AppData\Local\Temp\opencode-browser-OXxn6y\0\batch2_all100_structures.zip")
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "Week05-07_Design" / "results"
dest = RES / "batch2_raw" / "batch2_all100_structures.zip"
dest.parent.mkdir(parents=True, exist_ok=True)
shutil.copyfile(SRC, dest)
print("copied:", dest, dest.stat().st_size)

HOTSPOTS = [44,45,87,123,125,126,131,132,133,134,135,136,147,149,153,155,174,176,177,178,179,180]
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLU":"E","GLN":"Q","GLY":"G","HIS":"H","ILE":"I",
       "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
# ShhN crop sequence (UniProt 39-191) from project FASTA copy
seq_all = "".join(l.strip() for l in (ROOT / "Shh-sequence.fasta").read_text().splitlines() if not l.startswith(">"))
crop_seq = seq_all[38:191]
print("crop seq len:", len(crop_seq), crop_seq[:20], "...", crop_seq[-10:])

cand = pd.read_csv(RES / "batch2_merged_metrics_liabilities.csv")
seq2id = dict(zip(cand["Sequence"].astype(str), cand["Id"].astype(str)))

def parse_cif(text):
    lines = text.splitlines()
    headers, rows, in_loop = [], [], False
    for ln in lines:
        s = ln.strip()
        if s.startswith("_atom_site."):
            headers.append(s); in_loop = True; continue
        if in_loop:
            if s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s == "":
                if rows:
                    break
                continue
            rows.append(shlex.split(s))
    idx = {h: i for i, h in enumerate(headers)}
    def col(*names):
        for n in names:
            if n in idx:
                return idx[n]
        return None
    ca = col("_atom_site.auth_asym_id", "_atom_site.label_asym_id")
    cs = col("_atom_site.auth_seq_id", "_atom_site.label_seq_id")
    cx, cy, cz = idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"], idx["_atom_site.Cartn_z"]
    ct = col("_atom_site.type_symbol")
    cr = col("_atom_site.label_comp_id", "_atom_site.auth_comp_id")
    cat = col("_atom_site.label_atom_id", "_atom_site.auth_atom_id")
    data = []
    for r in rows:
        if len(r) <= max(cx, cy, cz):
            continue
        try:
            seqid = int(r[cs]); xyz = [float(r[cx]), float(r[cy]), float(r[cz])]
        except Exception:
            continue
        elem = (r[ct].strip().upper() if ct is not None else "")
        aname = r[cat].strip().strip('"') if cat is not None else ""
        if elem == "H" or aname.startswith("H"):
            continue
        data.append({"chain": r[ca], "seqid": seqid, "res": r[cr].strip().upper(), "atom": aname, "elem": elem, "xyz": xyz})
    return pd.DataFrame(data)

results = []
with zipfile.ZipFile(dest) as z:
    print("\nZIP members:")
    for n in z.namelist():
        print(" ", n)
    for name in z.namelist():
        if not (name.endswith(".cif") or name.endswith(".mmcif")):
            continue
        df = parse_cif(z.read(name).decode(errors="replace"))
        chains = {}
        for ch, sub in df.groupby("chain"):
            seq = "".join(AA3.get(sub.drop_duplicates("seqid").sort_values("seqid")["res"].iloc[0], "X")
                          for _, sub in [None]) if False else None
            residues = sub.drop_duplicates("seqid").sort_values("seqid")
            cseq = "".join(AA3.get(r, "X") for r in residues["res"])
            chains[ch] = {"nres": len(residues), "seqids": (int(residues["seqid"].min()), int(residues["seqid"].max())), "seq": cseq}
        # identify target (crop match) and VHH (other protein chain, sequence in candidates csv)
        tch = vch = None
        for ch, info in chains.items():
            if info["seq"] == crop_seq or crop_seq[:30] in info["seq"]:
                tch = ch
            if info["seq"] in seq2id:
                vch = ch
        print(f"\n{name}: chains={ {c: (v['nres'], v['seqids']) for c, v in chains.items()} } target={tch} vhh={vch}")
        if tch is None or vch is None:
            print("  !! chain identification failed, skipping QC"); continue
        tdf = df[df["chain"] == tch]; vdf = df[df["chain"] == vch]
        vseq = chains[vch]["seq"]
        cid = seq2id.get(vseq, "UNMATCHED")
        # offset: UniProt = cif_seqid + offset; find crop start in chain seq
        offset = 39 - chains[tch]["seqids"][0] if chains[tch]["seq"] == crop_seq else None
        if offset is None:
            j = chains[tch]["seq"].find(crop_seq[:30])
            offset = 39 - (chains[tch]["seqids"][0] + j) if j >= 0 else 0
        T = tdf["xyz"].tolist(); V = vdf["xyz"].tolist()
        Tarr = np.array(T); Varr = np.array(V)
        # intermolecular min distance (chunked)
        best = (1e9, None)
        for i0 in range(0, len(Tarr), 500):
            d = np.sqrt(((Tarr[i0:i0+500, None, :] - Varr[None, :, :]) ** 2).sum(axis=2))
            ij = np.unravel_index(np.argmin(d), d.shape)
            if d[ij] < best[0]:
                best = (float(d[ij]), (tdf.iloc[i0 + ij[0]], vdf.iloc[ij[1]]))
        (ta, va) = best[1]
        contacted = []
        for u in HOTSPOTS:
            cres = u - offset
            sub = tdf[tdf["seqid"] == cres]
            if not len(sub):
                contacted.append(f"{u}:ABSENT"); continue
            dmin = float(np.sqrt(((sub["xyz"].tolist()[:, None, :] if False else np.array(sub["xyz"].tolist())[:, None, :] - Varr[None, :, :]) ** 2).sum(axis=2)).min())
            if dmin <= 5.0:
                contacted.append(u)
        print(f"  candidate {cid} offset={offset} min_inter_dist={best[0]:.2f} pair={ta['res']}{ta['seqid']}.{ta['atom']} - {va['res']}{va['seqid']}.{va['atom']} hotspots_contacted={len([c for c in contacted if isinstance(c,int)])}/22 {contacted}")
        results.append({"file": name, "candidate_id": cid, "min_inter_heavy_dist": round(best[0], 2),
                        "clash_pair": f"{ta['res']}{ta['seqid']}.{ta['atom']}-{va['res']}{va['seqid']}.{va['atom']}",
                        "n_hotspots_le5A": len([c for c in contacted if isinstance(c, int)]),
                        "hotspots_contacted": ";".join(str(c) for c in contacted if isinstance(c, int))})
pd.DataFrame(results).to_csv(RES / "batch2_cif_qc_all100.csv", index=False)
print("\nDONE -> results/batch1_cif_qc_top4.csv")
print(pd.DataFrame(results).to_string(index=False))
