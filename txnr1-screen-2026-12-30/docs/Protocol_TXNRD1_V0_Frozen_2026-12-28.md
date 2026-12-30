# Protocol Freeze — TXNRD1 Repurposing Screen V0 (frozen 28 December 2026, BEFORE any TXNRD1 docking)

## Rationale
DepMap 24Q4 (this programme, 27 Dec): TXNRD1 is the strongest NRF2-axis dependency in 77 HNSCC lines (median Chronos −0.725; 64% of lines < −0.5), stronger than in pan-cancer overall (−0.458). TXNRD1 is a druggable oxidoreductase with a known inhibitor, auranofin (approved gold drug; binds the C-terminal selenocysteine region). A free local docking screen tests whether compounds from our existing 101-library (plus analogues later) score at/above the known inhibitor on TXNRD1 — a repurposing triage, NOT an efficacy claim.

## Target (recorded after structure QC, before screening)
- Human TXNRD1 structure from RCSB PDB (entry ID recorded in results; prefer auranofin-bound if available, else highest-quality human entry).
- Receptor prep: OpenBabel rigid PDBQT (as F1), hydrogens added, Gasteiger charges.
- Selenocysteine caveat: PDB entries commonly mutate/replace Sec498; the exact residue present in the chosen entry is recorded in results, and box/contact definitions use what is actually in the file.
- Box: centroid of the reference ligand if a bound inhibitor exists in the entry (auranofin preferred); otherwise box centred on the C-terminal active-site region (Cys497/Sec498 neighbourhood), size ≥20 Å per side, clipped ≤28 Å.

## Compounds (102)
- The same 101-library SMILES as F1 (`screen_seed1_candidates.csv`, incl. ML385 row).
- **Positive control: auranofin** (PubChem SMILES fetched at prep time, recorded verbatim). Caveat pre-declared: auranofin contains gold (Au); RDKit/Meeko/Vina atom-type support for Au may fail prep or docking. If prep/dock fails, that failure is recorded and the control gate is judged on the fallback in the gate section below.

## Docking (identical settings to F1)
Vina 1.2.5, exhaustiveness 8, num_modes 1, seed 42, cpu 4; Vinardo `--score_only` rescore of each top pose (MODEL-stripped single pose). Resumable CSV.

## Frozen validation + hit gates
- **V0 validation (control gate):** auranofin must rank in top 10% of 102 by Vina (rank ≤11) AND its top pose must lie within the box region / contact active-site-proximal residues (defined from the reference-ligand neighbourhood in the chosen entry; recorded in results). If auranofin prep/dock fails on Au atom typing: V0 is recorded as **control-inapplicable**, and screening proceeds as *exploratory* with hits judged only by the hit gate + explicit "no validated control" labelling — no compound may be described as validated.
- **Hit gate:** Vina affinity strictly better (more negative) than auranofin's (or, if control inapplicable, top-5 by Vina) AND Vinardo in top quartile of the screen AND top pose contact (≤5 Å) to box/active-site residues AND min-to-target ≥3.0 Å (clash-free).
- Purchase/synthesis NOT authorised. Any hit needs separate approval + wet-lab TXNRD1 activity assay (e.g. DTNB reduction) before any claim.

## Stop rules
- No structure QC pass (wrong protein/chain ambiguity) -> stop, report.
- V0 fail with working control (auranofin prep OK but ranks poorly/pose wrong) -> screen is exploratory only; do not shortlist from it alone.
- All results (incl. failures/timeouts) reported.
