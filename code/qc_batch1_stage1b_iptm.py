"""Stage 1b: ipTM-inclusive CSV -> frozen Week-8 metric filter (ipTM>=0.8) + merge liabilities."""
import shutil
from pathlib import Path
import pandas as pd

SRC = Path(r"C:\Users\DRMIZA~1\AppData\Local\Temp\opencode-browser-FInfK2\0\candidates-Anti-ShhN-SdAb-2026-12-19T10_14_32.515Z.csv")
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
dest = RES / "batch1_raw" / "candidates_batch1_with_iptm.csv"
shutil.copyfile(SRC, dest)
df = pd.read_csv(dest)
print("shape:", df.shape, "cols:", list(df.columns))
for c in df.columns:
    if c.lower() not in ("sequence", "id"):
        s = pd.to_numeric(df[c], errors="coerce")
        if s.notna().sum() > 50:
            print(f"{c}: median={s.median():.3f} max={s.max():.3f} frac>=0.8={(s>=0.8).mean():.2f} n>=0.8={int((s>=0.8).sum())}")

prev = pd.read_csv(RES / "batch1_qc_stage1.csv")
merged = df.merge(prev[["Id", "n_cys", "n_NG_NS", "n_sequon_NXS_T"]], on="Id", how="left", suffixes=("", "_prev"))
iptm_c = [c for c in merged.columns if c.strip().lower() == "iptm"][0]
merged[iptm_c] = pd.to_numeric(merged[iptm_c], errors="coerce")
passed = merged[merged[iptm_c] >= 0.8].sort_values(iptm_c, ascending=False)
print(f"\nipTM>=0.8 passers: {len(passed)}")
cols = [c for c in ["Id", "Binding Confidence", "Structure Confidence", iptm_c, "Min Interaction PAE", "n_cys", "n_NG_NS", "n_sequon_NXS_T"] if c in merged.columns]
print(passed[cols].to_string(index=False) if len(passed) else "(none)")
print("\nTop 10 by ipTM:")
print(merged.sort_values(iptm_c, ascending=False)[cols].head(10).to_string(index=False))
passed.to_csv(RES / "batch1_iptm_passers.csv", index=False)
merged.to_csv(RES / "batch1_merged_metrics_liabilities.csv", index=False)
print("\nDONE -> results/batch1_iptm_passers.csv")
