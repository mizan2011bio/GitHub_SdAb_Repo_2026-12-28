"""Final refinement gate merge: all chunk CSVs + Batch1/2 week8 metrics -> gate verdict table."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
files = sorted(RES.glob("refinement_qc_*.csv"))
print("chunk files:", [f.name for f in files])
d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
d = d.drop_duplicates(subset=["batch", "candidate_id"], keep="last").sort_values(["batch", "candidate_id"])
d["valid_refinement"] = (d["ca_disp_A_target"] <= 5) & (d["ca_disp_B_vhh"] <= 5)
d["pass_refined_gate"] = d["pass_clash_refined"] & d["valid_refinement"]
print(f"merged refined rows: {len(d)} (batch1={int((d.batch==1).sum())}, batch2={int((d.batch==2).sum())})")
print(f"valid (disp<=5 both): {int(d['valid_refinement'].sum())}")
print(f"clash pass refined (>=3.0A): {int(d['pass_clash_refined'].sum())}")
print(f"PASS refined gate (clash+valid): {int(d['pass_refined_gate'].sum())}")
print(f"min_dist_refined range {d['min_inter_dist_refined'].min():.2f}-{d['min_inter_dist_refined'].max():.2f} median {d['min_inter_dist_refined'].median():.2f}")
print(f"hotspots refined: median {d['n_hotspots_le5A_refined'].median()} range {d['n_hotspots_le5A_refined'].min()}-{d['n_hotspots_le5A_refined'].max()}/22")

b1 = pd.read_csv(RES / "batch1_week8_qc_table.csv")[["Id", "Binding Confidence", "Structure Confidence", "ipTM", "Min Interaction PAE"]]
b2 = pd.read_csv(RES / "batch2_week8_qc_table.csv")
bc2 = [c for c in b2.columns if "Binding Confidence" in c and "core8" in c][0]
ip2 = [c for c in b2.columns if "ipTM" in c and "core8" in c][0]
b2s = b2[["Id", bc2, ip2]].rename(columns={bc2: "Binding Confidence", ip2: "ipTM"})
mets = pd.concat([b1, b2s], ignore_index=True)
final = d.merge(mets, left_on="candidate_id", right_on="Id", how="left")
final = final.sort_values("Binding Confidence", ascending=False)
final.to_csv(RES / "refinement_final_gate_table.csv", index=False)
passed = final[final["pass_refined_gate"]]
print("\nRefined passers (gate):")
print(passed[["batch", "candidate_id", "Binding Confidence", "ipTM", "min_inter_dist_refined", "n_hotspots_le5A_refined"]].to_string(index=False) if len(passed) else " (none)")
passed.head(10).to_csv(RES / "refinement_shortlist_top10.csv", index=False)
print("\nTop 8 refined candidates by Binding Confidence (all fail clash unless pass_refined_gate):")
print(final[["batch", "candidate_id", "Binding Confidence", "ipTM", "min_inter_dist_refined", "pass_refined_gate"]].head(8).to_string(index=False))
print("\nDONE -> results/refinement_final_gate_table.csv")
