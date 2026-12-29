# Refinement-QC Gate Report — Option 2 (19 December 2026)

Amendment frozen before refinement: `Amendment_RefinementQC_2026-12-19.md` (incl. platform/restraint corrections recorded after the 1-candidate diagnostic, before batch runs). All 47 ipTM passers refined identically: Amber14 + GBn2 implicit solvent, hydrogens pH 7.4, heavy-atom restraints k=1,000 kJ/mol/nm², L-BFGS ≤200 iterations, OpenCL platform.

## Results (47/47 refined; `results/refinement_final_gate_table.csv`)

- Validity: all 47 refined models valid (mean Cα displacement ≤0.13 Å per chain — restraints preserved the models; no dissociation).
- **Clash (frozen ≥3.0 Å on refined models): 0/47 pass.** Refined minimum intermolecular distances range **2.50–2.81 Å (median 2.67 Å)** — systematically improved vs raw passers (1.63–2.55 Å) but uniformly still below the frozen threshold. Closest pairs remain polar interface contacts (e.g. salt-bridge/H-bond type N/O pairs at ~2.6–2.8 Å).
- Hotspot contacts after refinement (≤5 Å vs 22): median 19/22 (range 13–22) — footprints preserved.
- Best Binding-Confidence refined candidate (NB-EWMSL6WK, Batch 2): refined min-distance 2.70 Å — still fail.

## Verdict

**Refinement-QC gate FAILS (0 passers).** Per investigator instruction ("apatoto 2 no koro, eta zodi fail kore tahole 3 no"), Option 2 is exhausted and **Option 3 (ML385 fallback) is triggered**. No shortlist is issued from Batch 1, Batch 2, or refined models under any frozen filter. The refined PDBs are retained (`results/refined/`) as a record; they are not candidates.

Files: `results/refinement_qc_*.csv` (13 chunks), `results/refinement_final_gate_table.csv`, `results/refined/*.pdb`; scripts `scripts/refine_passers.py`, `scripts/refine_gate_final.py`.
