import zipfile
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
for batch, zp in [(1, ROOT / "results" / "batch1_raw" / "selected21_structures.zip"),
                  (2, ROOT / "results" / "batch2_raw" / "batch2_all100_structures.zip")]:
    print(batch, zp, zp.exists())
    if zp.exists():
        with zipfile.ZipFile(zp) as z:
            print(" members:", z.namelist())
b1 = pd.read_csv(ROOT / "results" / "batch1_week8_qc_table.csv")
print("b1 passers head:\n", b1[b1["pass_ipTM"] == True][["Id", "batch"]].head(3).to_string() if "batch" in b1.columns else b1[b1["pass_ipTM"] == True][["Id"]].head(3).to_string())
print("b1 columns:", list(b1.columns))
