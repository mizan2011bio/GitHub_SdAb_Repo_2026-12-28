import zipfile, shlex
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
zp = ROOT / "results" / "batch1_raw" / "selected21_structures.zip"
with zipfile.ZipFile(zp) as z:
    name = next(n for n in z.namelist() if n.startswith("NB-FCVQN1SR-"))
    text = z.read(name).decode(errors="replace")
headers, rows, in_loop = [], [], False
for ln in text.splitlines():
    s = ln.strip()
    if s.startswith("_atom_site."):
        headers.append(s); in_loop = True; continue
    if in_loop:
        if s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s == "":
            if rows: break
            continue
        rows.append(shlex.split(s))
print("headers:", headers)
print("rows:", len(rows))
idx = {h: i for i, h in enumerate(headers)}
for col in ["_atom_site.id", "_atom_site.type_symbol", "_atom_site.label_alt_id", "_atom_site.auth_asym_id", "_atom_site.label_asym_id"]:
    if col in idx:
        print(col, Counter(r[idx[col]] for r in rows).most_common(8))
key_idx = [idx[h] for h in idx if any(k in h for k in ["asym_id", "seq_id", "atom_id", "alt_id"])]
keys = [tuple(r[i] for i in key_idx) for r in rows]
dup = [k for k, c in Counter(keys).items() if c > 1]
print("duplicate keys (asym+seq+atom+alt):", len(dup), dup[:5])
# exact duplicate coordinates count
coords = [(r[idx["_atom_site.Cartn_x"]], r[idx["_atom_site.Cartn_y"]], r[idx["_atom_site.Cartn_z"]]) for r in rows]
cdup = [k for k, c in Counter(coords).items() if c > 1]
print("duplicate XYZ:", len(cdup))
