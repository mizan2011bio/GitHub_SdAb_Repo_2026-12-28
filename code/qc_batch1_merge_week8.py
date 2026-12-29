"""Merge Batch1 metrics + liabilities + CIF QC -> Week-8 gate table (frozen filters)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
m = pd.read_csv(RES / "batch1_merged_metrics_liabilities.csv")
c = pd.read_csv(RES / "batch1_cif_qc_all21.csv")
d = m.merge(c, left_on="Id", right_on="candidate_id", how="inner")
d["pass_ipTM"] = d["ipTM"] >= 0.8
d["pass_clash"] = d["min_inter_heavy_dist"] >= 3.0
d["pass_all_frozen"] = d["pass_ipTM"] & d["pass_clash"]
cols = ["Id", "Binding Confidence", "Structure Confidence", "ipTM", "Min Interaction PAE",
        "n_cys", "n_NG_NS", "n_sequon_NXS_T", "min_inter_heavy_dist", "clash_pair",
        "n_hotspots_le5A", "pass_ipTM", "pass_clash", "pass_all_frozen"]
d = d.sort_values("Binding Confidence", ascending=False)
d[cols].to_csv(RES / "batch1_week8_qc_table.csv", index=False)
print(f"merged rows: {len(d)} (ipTM passers with CIFs)")
print(f"pass ipTM>=0.8: {int(d['pass_ipTM'].sum())}")
print(f"pass clash>=3.0A: {int(d['pass_clash'].sum())} (min_dist range {d['min_inter_heavy_dist'].min()}-{d['min_inter_heavy_dist'].max()} A)")
print(f"pass ALL frozen: {int(d['pass_all_frozen'].sum())}")
print(f"hotspot contacts <=5A: median={d['n_hotspots_le5A'].median()} range={d['n_hotspots_le5A'].min()}-{d['n_hotspots_le5A'].max()} of 22")
print("\nTop 6 by Binding Confidence among ipTM passers:")
print(d[cols].head(6).to_string(index=False))
print("\nDONE -> results/batch1_week8_qc_table.csv")
