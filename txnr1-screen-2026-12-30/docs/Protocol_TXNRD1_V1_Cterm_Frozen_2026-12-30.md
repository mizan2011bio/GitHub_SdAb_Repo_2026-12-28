# Protocol Freeze — TXNRD1 V1 C-Terminal-Tail Screen (frozen 30 December 2026, BEFORE any V1 docking)

## Why V1 (new protocol, not a V0 retrofit)
- V0 (28 Dec 2026) docked into 2J3N chain A SSU box (Cys59/64). Chain A lacks residues 497-499. Auranofin organic-fragment proxy ranked 91/102 with pose 5.69 Å from Cys59/64 → V0 validation FAIL, screen exploratory only. TRi-1 control test (30 Dec 2026, Amendment): Vina -6.291, pose 6.32 Å from Cys59/64 (contact miss) — intermediate score, no automatic rerun.
- Literature verified 30 Dec 2026: TRi-1 (CID 2801235) is the most specific cytosolic TXNRD1 inhibitor (Stafford et al. 2018; proteomics 2021) and acts by **covalent attack on Sec498** of the flexible C-terminal tail (residues ~490-499, motif Gly-Cys-Sec-Gly). Auranofin likewise binds Sec498 (EXAFS direct observation, Inorg Chem 2020). The SSU box therefore cannot represent the known mechanism.

## Target structure selection (verified 30 Dec 2026 by direct PDB residue audit)
Candidate PDBs audited for C-terminal completeness (script `scripts/TXNRD1_find_sec498.py`):
- **2J3N chain C chosen**: human TXNRD1, 2.8 Å, residues 10-499 present including **497 CYS, 498 CYS, 499 GLY** (Sec498 modelled as Cys — standard in TXNRD1 crystal structures; explicitly declared). Chain C also carries NAP HETATM; FAD status to be recorded at prep (chain C heterogens in file: FAD, NAP, HOH per audit — prep step must list exactly what is included).
- 1H6V chains A/E/F also complete (497 CYS, 498 CYS, 499 GLY; 3.0 Å, organism header generic "Mammalian") — held as backup only, not used unless 2J3N-C prep fails.
- 2CFY (ends 493), 2J3N chain A (ends 496), 2J3N B/D/E (partial/full but A/C preferred chain logic), 1F6M/6SDA/3E1C/5VJE/2V1D/1ZRX: rejected for this protocol (truncated, wrong protein, or wrong numbering) with reasons in audit output.

## Box definition (frozen)
- Box centre = centroid of chain-C atoms of residues **497, 498, 499** plus Cys59/Cys64 CA atoms? **NO — frozen choice: C-terminal tail only.** Centre = mean coordinates of chain-C atoms in residues 497-499 (all atoms). Size = 22x22x22 Å (tail is flexible; larger SSU-inclusive box would dilute the test). Exact centre coordinates computed at prep and recorded in `data_raw/txnd_box_v1.json` BEFORE docking.
- Contact definition for hit gate: any ligand heavy atom ≤5 Å to any chain-C atom of residues 496-499. Clash: min ligand-to-target (chain C + included heterogens) ≥3.0 Å.

## Compounds (103)
- Same 101-library + auranofin full salt (recorded verbatim; prep attempt expected to fail single-fragment rule — if so, organic-fragment proxy as in V0, labelled proxy).
- **Positive control: TRi-1 CID 2801235** (`COC1=NC(=C(C=C1)[N+](=O)[O-])S(=O)(=O)C2=CC=C(C=C2)Cl`, single molecule, prep OK in control test).
- Total 103 (101 + auranofin proxy + TRi-1). SMILES recorded verbatim in results CSV.

## Docking (identical settings, new target/box only)
Vina 1.2.5, exhaustiveness 8, num_modes 1 (screen) / 20 (control pose inspection), seed 42, cpu 4; Vinardo rescore of top pose. Resumable CSV. Scripts: new `scripts/TXNRD1_V1_screen.py` (do not modify V0 script/results).

## Frozen validation + hit gates (V1)
- **V1 validation:** TRi-1 must (a) rank top 10% of 103 by Vina (rank ≤11) AND (b) top pose contact residues 496-499 ≤5 Å AND (c) min-to-target ≥3.0 Å. If TRi-1 passes, V1 is validated; if it fails any, V1 is exploratory only and NO compound is shortlisted from V1 alone.
- **Hit gate (only if V1 validated):** compound Vina strictly better than TRi-1 AND Vinardo top quartile AND contact 496-499 ≤5 Å AND clash-free ≥3.0 Å.
- **Covalent caveat (must appear in any report):** Vina/Vinardo score non-covalent poses only. TRi-1 and auranofin act covalently at Sec498; a good non-covalent score near the tail does NOT prove covalent engagement, and a poor score does NOT disprove it. Wet-lab TXNRD1 activity assay (DTNB reduction) remains the only decisive test.
- Purchase/synthesis NOT authorised. No re-use of V0 rankings under V1 gates.

## Prep QC stop rule
If chain-C extraction or rigid PDBQT prep fails, or tail atoms 497-499 are absent/incomplete in the prep file, STOP and report; do not substitute ssU box.
