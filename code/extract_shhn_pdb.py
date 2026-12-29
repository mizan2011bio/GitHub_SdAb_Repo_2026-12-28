"""Extract 3MXW chain A (ShhN 39-191) as a standalone PDB for design upload."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
src = ROOT / "Week01-04_Gate" / "data_raw" / "3MXW.pdb"
dst = ROOT / "Week05-07_Design" / "data_raw" / "ShhN_chainA.pdb"
dst.parent.mkdir(parents=True, exist_ok=True)
lines = [l for l in src.read_text(errors="replace").splitlines() if l.startswith("ATOM") and len(l) > 21 and l[21] == "A"]
dst.write_text("\n".join(lines) + "\nTER\nEND\n")
print("wrote", dst, "ATOM lines:", len(lines))
print(lines[0][:80]); print(lines[-1][:80])
