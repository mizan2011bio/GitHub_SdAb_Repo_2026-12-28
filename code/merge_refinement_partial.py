"""Merge completed refinement chunk CSVs (excludes in-progress chunk) -> partial gate counts."""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
files = sorted(RES.glob("refinement_qc_*.csv"))
print("chunk files:", [f.name for f in files])
if not files:
    raise SystemExit("none")
d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
d = d.drop_duplicates(subset=["batch", "candidate_id"], keep="last")
d["valid_refinement"] = (d["ca_disp_A_target"] <= 5) & (d["ca_disp_B_vhh"] <= 5)
d["pass_refined_gate"] = (d["min_inter_dist_refined"] >= 3.0) & d["valid_refinement"]
print(f"rows merged: {len(d)} (batch1={int((d.batch==1).sum())}, batch2={int((d.batch==2).sum())})")
print(f"valid refinements (disp<=5A both chains): {int(d['valid_refinement'].sum())}")
print(f"clash pass (>=3.0A): {int(d['pass_clash_refined'].sum())} | all-filter refined pass: {int(d['pass_refined_gate'].sum())}")
print(f"min_inter_dist_refined range: {d['min_inter_dist_refined'].min():.2f}-{d['min_inter_dist_refined'].max():.2f} A, median {d['min_inter_dist_refined'].median():.2f}")
print(f"hotspots<=5A refined: median {d['n_hotspots_le5A_refined'].median()} range {d['n_hotspots_le5A_refined'].min()}-{d['n_hotspots_le5A_refined'].max()}/22")
d.to_csv(RES / "refinement_qc_partial_merged.csv", index=False)
print("saved partial merged (background chunk excluded until its CSV lands)")
