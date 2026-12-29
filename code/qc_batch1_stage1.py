"""Week 8 QC stage 1: copied Boltz candidates CSV -> metric filters + sequence liabilities.
Frozen filters: ipTM>=0.8 (if present). Clash/interface checks need CIFs (stage 2).
"""
import shutil, re
from pathlib import Path
import pandas as pd

SRC = Path(r"C:\Users\DRMIZA~1\AppData\Local\Temp\opencode-browser-kH9JRW\0\candidates-Anti-ShhN-SdAb-2026-12-19T10_13_34.339Z.csv")
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "batch1_raw"; RES.mkdir(parents=True, exist_ok=True)
dest = RES / "candidates_batch1.csv"
shutil.copyfile(SRC, dest)
print("copied:", dest, dest.stat().st_size)
raw_lines = dest.read_text(errors="replace").splitlines()
for ln in raw_lines[:3]:
    print("RAW:", ln[:300])
df = pd.read_csv(dest)
print("\nshape:", df.shape); print("cols:", list(df.columns))
print(df.head(3).to_string())
df.to_csv(ROOT / "results" / "batch1_candidates_parsed.csv", index=False)

def find_col(keys):
    for k in keys:
        for c in df.columns:
            if k.lower() in c.lower():
                return c
    return None

idc = find_col(["candidate id", "id", "name"])
seqc = find_col(["sequence", "seq"])
iptm_c = find_col(["iptm"])
bc_c = find_col(["binding confidence"])
sc_c = find_col(["structure confidence"])
pae_c = find_col(["interaction pae", "min interaction"])
print(f"\ncols id={idc} seq={seqc} ipTM={iptm_c} BC={bc_c} SC={sc_c} PAE={pae_c}")
for c in [iptm_c, bc_c, sc_c, pae_c]:
    if c:
        s = pd.to_numeric(df[c], errors="coerce")
        print(f"{c}: n={s.notna().sum()} median={s.median():.3f} max={s.max():.3f} frac>=0.8={(s>=0.8).mean():.2f} frac>=0.5={(s>=0.5).mean():.2f}")

if seqc:
    seqs = df[seqc].astype(str)
    print("\nseq len stats:", seqs.str.len().describe().to_dict())
    df["n_cys"] = seqs.str.count("C")
    df["n_NG_NS"] = seqs.apply(lambda s: len(re.findall(r"N[GS]", s)))
    df["n_sequon_NXS_T"] = seqs.apply(lambda s: len(re.findall(r"N(?=[^P][ST])", s)))
    print("Cys count distribution:\n", df["n_cys"].value_counts().sort_index().to_string())
    cols_out = [c for c in [idc, seqc, iptm_c, bc_c, sc_c, pae_c, "n_cys", "n_NG_NS", "n_sequon_NXS_T"] if c]
    sortc = iptm_c or bc_c
    if sortc:
        df[sortc] = pd.to_numeric(df[sortc], errors="coerce")
        print("\nTop 15 by", sortc, ":")
        print(df.sort_values(sortc, ascending=False)[cols_out].head(15).to_string(index=False))
    df.to_csv(ROOT / "results" / "batch1_qc_stage1.csv", index=False)
print("DONE")
