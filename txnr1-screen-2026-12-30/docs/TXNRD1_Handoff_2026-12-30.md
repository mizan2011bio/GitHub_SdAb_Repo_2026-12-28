# TXNRD1 Screen — Handoff Summary (30 December 2026)

Purpose: standalone context for a dedicated TXNRD1 chat/session. Everything below is verified from archived files. Do not re-run completed steps unless stated.

## Why TXNRD1 was chosen
- DepMap 24Q4 analysis in this programme (27 Dec 2026): in 77 HNSCC cell lines with CRISPR data, TXNRD1 median Chronos gene-effect = **-0.725** (63.6% of lines < -0.5), stronger than pan-cancer overall (-0.458). Controls behaved (CDK1 -2.467, RPA3 -2.082, TP53 +0.103). GCLC/GCLM/SLC7A11 showed ~no dependency (medians ~0), so GCLC backup idea was dropped.
- Stratified (small subset, descriptive only): only 6/77 HNSCC lines carry damaging-type NFE2L2/KEAP1/CUL3 mutations. NFE2L2 dependency was stronger in altered lines (median -0.783 vs -0.209 WT, p=0.002). TXNRD1 dependence was broad (altered and WT similar).

## Frozen protocol (do not change post hoc)
File: `TXNRD_Screen/Protocol_TXNRD1_V0_Frozen_2026-12-28.md` (frozen 28 Dec 2026, before any TXNRD1 docking).
- Target: human TXNRD1; box defined from reference ligand or C-terminal active-site region.
- Compounds: same 101-library SMILES as F1 + auranofin positive control.
- Docking: Vina 1.2.5 exh8/nm1/seed42 + Vinardo rescore, same as F1.
- Hit gate: Vina better than auranofin AND Vinardo top quartile AND pose contact ≤5 Å to box/active-site residues AND min-to-target ≥3.0 Å.
- Validation gate V0: auranofin top-10% (rank ≤11) AND pose contact. If auranofin prep/dock fails on Au typing, record as control-inapplicable, screen exploratory only.
- Purchase/synthesis NOT authorised. Any hit needs separate approval + wet-lab TXNRD1 activity assay.

## Target preparation actually used (important caveats)
- Chosen structure: **PDB 2J3N chain A** (human TXNRD1), with FAD HETATM. Files: `TXNRD_Screen/data_raw/2J3N.pdb`, `TXNRD1_chainA_plusFAD.pdb`, `TXNRD1_chainA_plusFAD.pdbqt` (OpenBabel rigid/combined, Gasteiger).
- **Caveat 1:** chain A in 2J3N ends at residue 496; C-terminal residues 497-499 (incl. Sec498 position) are absent. Box was therefore redefined to the SSU active site: centroid of chain-A Cys59+Cys64 atoms = [-70.19, 79.72, 48.99], size 24x24x24 (`data_raw/txnd_box.json`).
- **Caveat 2:** auranofin CID 16667669 SMILES (`. [Au+]` salt, 3 fragments). Full salt fails Meeko single-fragment rule; RDKit UFF also warns Au atom type. Pre-declared workaround used: largest organic fragment (Au-binding thiolate sugar) docked as control proxy. This is exploratory, not a validated gold-drug control.

## Screen completed (102/102 docked OK)
Files: `TXNRD_Screen/txnr1_screen102_results.csv`, `txnr1_ranked.csv`, `poses_top1/`, `ligands/`, script `scripts/TXNRD1_screen102.py`, prep script `scripts/TXNRD1_prep_qc.py`.

Ranking (Vina, lower better):
1. ML385_control_CID1383822 -9.265 (Vinardo -6.048) — pose: min-to-Cys59/64 3.66 A, min-to-target 3.20 A (clash-free). Note: ML385 is NOT a known TXNRD1 inhibitor; treat as docking artifact until wet-lab proof.
2. SM-H2XXKEXX -8.868 (Vinardo -5.887) — pose min-to-target **2.90 A = CLASH FAIL** (<3.0).
3. SM-KANHZHCS -8.803 (Vinardo -5.916) — pose contact 3.45 A, min-to-target 3.06 A (clash-free). Passes frozen hit-gate geometry/score criteria except control validation (see below).
4. SM-7RKQ53JX -8.636 — min-to-target 2.72 A = CLASH FAIL.
5. SM-5C7PJFW1 -8.230 — min-to-target 2.50 A = CLASH FAIL.
6. SM-XHPX5685 -7.965 — contact 4.71 A, min-to-target 2.57 A = CLASH FAIL.
91. AURANOFIN_orgfrag_CID16667669 -5.862 (Vinardo -3.832) — pose min-to-Cys59/64 5.69 A (contact FAIL >5 A), min-to-target 3.03 A.

## Honest interpretation (already reported to investigator)
- **V0 validation FAIL:** auranofin proxy rank 91/102, pose does not contact Cys59/64 within 5 A. Therefore the TXNRD1 screen is **exploratory only**; no compound may be described as validated.
- SM-KANHZHCS is the only top compound satisfying score + contact + clash-free geometry, but without a working positive control this is hypothesis-generating only.
- ML385 rank 1 must not be over-interpreted: ML385 is an NRF2-Neh1 probe, not established TXNRD1 inhibitor.

## What remains / next decisions (investigator)
1. Decide whether TXNRD1 route continues at all, given control failure on Au chemistry.
2. If continued: options are (a) test SM-KANHZHCS (+ ML385 as comparator, not control) in a wet-lab TXNRD1 activity assay only after separate purchase approval; (b) try a non-gold TXNRD1 inhibitor control (e.g. literature inhibitor with organic-only structure) under a NEW frozen amendment — do not retrofit V0; (c) stop TXNRD1 route and keep result as exploratory negative.
3. No purchase/synthesis authorised by the frozen protocol.

## Key paths
- Protocol: `Total_Findings_2026-12-21/TXNRD_Screen/Protocol_TXNRD1_V0_Frozen_2026-12-28.md`
- Results: `TXNRD_Screen/txnr1_screen102_results.csv`, `txnr1_ranked.csv`
- Target: `TXNRD_Screen/data_raw/2J3N.pdb`, `TXNRD1_chainA_plusFAD.pdbqt`, `txnd_box.json`
- Scripts: `Total_Findings_2026-12-21/scripts/TXNRD1_prep_qc.py`, `TXNRD1_screen102.py`
- DepMap inputs: `Total_Findings_2026-12-21/F3_DepMap/data_raw/` (CRISPRGeneEffect.csv, Model.csv, OmicsSomaticMutations.csv; MD5-verified 24Q4 figshare)
