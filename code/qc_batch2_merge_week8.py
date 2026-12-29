"""Batch 2 Week-8 gate merge: metrics+liabilities (Batch2 CSV) x CIF QC (all 100)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
m = pd.read_csv(RES / "batch2_merged_metrics_liabilities.csv")
c = pd.read_csv(RES / "batch2_cif_qc_all100.csv")
iptm_c = [x for x in m.columns if "iptm" in x.lower() and "core8" in x.lower()][0]
bc_c = [x for x in m.columns if "binding confidence" in x.lower() and "core8" in x.lower()][0]
d = m.merge(c, left_on="Id", right_on="candidate_id", how="inner")
d["pass_ipTM"] = d[iptm_c] >= 0.8
d["pass_clash"] = d["min_inter_heavy_dist"] >= 3.0
d["pass_all_frozen"] = d["pass_ipTM"] & d["pass_clash"]
cols = ["Id", bc_c, iptm_c, "n_cys", "n_NG_NS", "n_sequon_NXS_T", "min_inter_heavy_dist", "clash_pair",
        "n_hotspots_le5A", "pass_ipTM", "pass_clash", "pass_all_frozen"]
d = d.sort_values(bc_c, ascending=False)
d[cols].to_csv(RES / "batch2_week8_qc_table.csv", index=False)
print(f"merged: {len(d)}")
print(f"pass ipTM>=0.8: {int(d['pass_ipTM'].sum())}")
sub = d[d["pass_ipTM"]]
print(f"among ipTM passers: clash>=3.0 pass={int(sub['pass_clash'].sum())}, min_dist range {sub['min_inter_heavy_dist'].min()}-{sub['min_inter_heavy_dist'].max()} A")
print(f"pass ALL frozen (ipTM+clash): {int(d['pass_all_frozen'].sum())}")
print(f"hotspot contacts (ipTM passers): median={sub['n_hotspots_le5A'].median()} range={sub['n_hotspots_le5A'].min()}-{sub['n_hotspots_le5A'].max()}/22")
print(f"all100 clash>=3.0 count: {int(d['pass_clash'].sum())} (max min_dist overall={d['min_inter_heavy_dist'].max()})")
if int(d["pass_all_frozen"].sum()):
    print("\nALL-PASS candidates:")
    print(d[d["pass_all_frozen"]][cols].to_string(index=False))
print("\nTop 6 by BC among ipTM passers:")
print(sub[cols].head(6).to_string(index=False))
print("\nDONE -> results/batch2_week8_qc_table.csv")
