import zipfile
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
b1 = pd.read_csv(RES / "batch1_week8_qc_table.csv"); b1p = b1[b1["pass_ipTM"] == True].copy(); b1p["batch"] = 1
b2 = pd.read_csv(RES / "batch2_week8_qc_table.csv"); b2p = b2[b2["pass_ipTM"] == True].copy(); b2p["batch"] = 2
combined = pd.concat([b1p[["Id", "batch"]], b2p[["Id", "batch"]]], ignore_index=True)
print(combined.head(5).to_string())
print("dtypes:\n", combined.dtypes)
zips = {1: RES / "batch1_raw" / "selected21_structures.zip", 2: RES / "batch2_raw" / "batch2_all100_structures.zip"}
for _, rec in combined.head(3).iterrows():
    cid, batch = rec["Id"], int(rec["batch"])
    print(repr(cid), batch, type(cid))
    with zipfile.ZipFile(zips[batch]) as z:
        names = z.namelist()
        print(" matches:", [n for n in names if n.startswith(f"NB-{cid}-")])
