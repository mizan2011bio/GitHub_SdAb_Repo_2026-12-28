"""Batch 2 stage-1 QC: core8 metric columns + ipTM + sequence liabilities."""
import shutil, re
from pathlib import Path
import pandas as pd

SRC = Path(r"C:\Users\DRMIZA~1\AppData\Local\Temp\opencode-browser-ot95n6\0\candidates-Anti-ShhN-SdAb-2026-12-19T13_21_23.324Z.csv")
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"; (RES / "batch2_raw").mkdir(parents=True, exist_ok=True)
dest = RES / "batch2_raw" / "candidates_batch2_with_iptm.csv"
shutil.copyfile(SRC, dest)
df = pd.read_csv(dest)
print("shape:", df.shape); print("cols:", list(df.columns))
def core_col(kind):
    hits = [c for c in df.columns if kind.lower() in c.lower() and "core8" in c.lower()]
    return hits[0] if hits else None
bc, sc, pae = core_col("Binding Confidence"), core_col("Structure Confidence"), core_col("Min Interaction PAE")
iptm_hits = [c for c in df.columns if "iptm" in c.lower()]
iptm = [c for c in iptm_hits if "core8" in c.lower()]
iptm = iptm[0] if iptm else (iptm_hits[0] if iptm_hits else None)
print(f"core8 cols BC={bc} SC={sc} PAE={pae} ipTM={iptm} (all ipTM cols={iptm_hits})")
for name, c in [("BCcore", bc), ("SCcore", sc), ("ipTM", iptm), ("PAEcore", pae)]:
    if c:
        s = pd.to_numeric(df[c], errors="coerce")
        print(f"{name}: median={s.median():.3f} max={s.max():.3f} n>=0.8={int((s>=0.8).sum())}")
seqs = df["Sequence"].astype(str)
df["n_cys"] = seqs.str.count("C")
df["n_NG_NS"] = seqs.apply(lambda s: len(re.findall(r"N[GS]", s)))
df["n_sequon_NXS_T"] = seqs.apply(lambda s: len(re.findall(r"N(?=[^P][ST])", s)))
print("seq len unique:", sorted(seqs.str.len().unique()))
print("Cys dist:\n", df["n_cys"].value_counts().sort_index().to_string())
cols = [c for c in ["Id", bc, sc, iptm, pae, "n_cys", "n_NG_NS", "n_sequon_NXS_T"] if c]
if iptm:
    df[iptm] = pd.to_numeric(df[iptm], errors="coerce")
    passed = df[df[iptm] >= 0.8].sort_values(iptm, ascending=False)
    print(f"\nipTM>=0.8 passers: {len(passed)}")
    print(passed[cols].to_string(index=False))
    passed.to_csv(RES / "batch2_iptm_passers.csv", index=False)
if bc:
    df[bc] = pd.to_numeric(df[bc], errors="coerce")
    print("\nTop 10 by BCcore8:")
    print(df.sort_values(bc, ascending=False)[cols].head(10).to_string(index=False))
df.to_csv(RES / "batch2_merged_metrics_liabilities.csv", index=False)
print("\nDONE")
