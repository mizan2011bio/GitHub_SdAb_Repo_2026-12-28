# TXNRD1 Backup-Target Docking Screens (V0 + V1) — Exploratory Negative Results

**Author:** Mizanur Rahman · **Date:** 31 December 2026 · **Type:** dry-lab (computational) study, no wet-lab data

> **Status: open research deposit — not peer-reviewed.** This work has not undergone peer review and is not a journal publication. Both screens failed their frozen positive-control validation gates; no compound is shortlisted, validated, or proposed as a TXNRD1 hit.

## Relation to the rest of this repository

This folder is the second, independent study in the same HNSCC dry-lab programme. The Anti-ShhN VHH study (root `manuscript/`, `data/`, `code/`) tested de novo nanobody design against Sonic Hedgehog; this TXNRD1 study tested free docking against thioredoxin reductase 1, an NRF2-axis backup target. Subjects, targets and results differ; the shared elements are the programme's frozen-gate discipline and the 101-compound screening library (plus controls). Neither study's results are duplicated in the other.

## Headline results (see `manuscript/Manuscript_TXNRD1_2026-12-31.md`)

- DepMap 24Q4: TXNRD1 was the strongest NRF2-axis dependency in 77 HNSCC lines (median Chronos −0.725), but GCLC/GCLM/SLC7A11 showed no dependency.
- Screen V0 (PDB 2J3N chain A, SSU box, 102 compounds): auranofin proxy ranked 91/102 and missed the contact gate — **validation FAIL**, screen exploratory only.
- TRi-1 control test (SSU box): scored −6.291 kcal/mol but missed contact (6.32 Å) — did not advance.
- Screen V1 (PDB 2J3N chain C, C-terminal tail box, 103 compounds): TRi-1 ranked 63/103 and narrowly missed contact (5.02 Å) and clash (2.95 Å) gates — **validation FAIL**.
- SM-KANHZHCS satisfied score/contact/clash geometry in V0 only; without a passed control it is exploratory only and is **not** a validated hit.

## Contents

- `manuscript/` — manuscript source (Markdown): "TXNRD1 as a Backup Target in HNSCC: Why Two Controlled Docking Screens Failed Validation" (31 Dec 2026).
- `docs/` — frozen protocols and handoff: V0 protocol (28 Dec 2026), TRi-1 control amendment (30 Dec 2026), V1 C-terminal protocol (30 Dec 2026), handoff summary (30 Dec 2026).
- `data/` — screen result tables (`txnr1_screen102_results.csv`, `txnr1_ranked.csv`, `txnr1_V1_screen103_results.csv`, `txnr1_V1_ranked.csv`, TRi-1 control result CSVs), docking-box definitions (`txnd_box.json`, `txnd_box_v1.json`), and prepared receptor PDBQT files under `data/target/` (2J3N chain A V0; 2J3N chain C V1, both + FAD).
- `scripts/` — preparation, docking, control-test and analysis scripts (`TXNRD1_prep_qc.py`, `TXNRD1_screen102.py`, `TXNRD1_V1_prep.py`, `TXNRD1_V1_screen.py`, `TXNRD1_V1_analyze.py`, clash diagnostics, Sec498 finder).
- `figures/` — manuscript figures (PNG): DepMap dependency, V0 top-15, V1 top-15, V0-vs-V1 correlation.
- `poses/V0/`, `poses/V1/`, `ligands/` — top docked poses and prepared ligand PDBQT files for every screened compound (failures recorded in the CSVs/logs, never interpolated).
- `logs/` — full screen logs (V0 `screen102.log`, V1 `V1_screen103.log`).

## Reproduction outline

1. Target prep: `scripts/TXNRD1_prep_qc.py` (V0, 2J3N chain A + FAD, SSU box from `data/txnd_box.json`) and `scripts/TXNRD1_V1_prep.py` (V1, 2J3N chain C + FAD, tail box from `data/txnd_box_v1.json`). Prepared receptors are also deposited under `data/target/`.
2. Ligands: RDKit ETKDG (seed 42) + Meeko PDBQT from SMILES (101-compound library plus auranofin organic-fragment proxy; V1 adds TRi-1, PubChem CID 2801235).
3. Docking: `scripts/TXNRD1_screen102.py` (V0) and `scripts/TXNRD1_V1_screen.py` (V1) — AutoDock Vina 1.2.5, exhaustiveness 8, seed 42, Vinardo rescoring; pose contact/clash computed locally.
4. Gates: frozen in `docs/` before docking. Validation required for any shortlist; both screens failed validation, so no hit gate was applied.

## Software

Python 3.13 (pandas, numpy, scipy, matplotlib); RDKit 2026.09.3; Meeko 0.9.0; OpenBabel (pip wheel); AutoDock Vina 1.2.5 (Windows binary). Full versions in the manuscript (Section 2.6).

## Public data records (not redistributed here)

DepMap Public 24Q4 (figshare, DOI 10.25452/figshare.plus.27993248.v1); RCSB PDB 2J3N (and audit entries 2CFY, 1H6V — raw PDB files not redistributed); PubChem CID 16667669 (auranofin), CID 2801235 (TRi-1), CID 1383822 (ML385, library control compound).

## Licences

Data tables and text: CC BY 4.0. Code: MIT. See root `LICENSE.txt`.

## Citation

Rahman M. TXNRD1 as a backup target in HNSCC: why two controlled docking screens failed validation (2026). Deposit package, in repository `GitHub_SdAb_Repo_2026-12-28`, folder `txnr1-screen-2026-12-30/` (commit history on GitHub). Zenodo DOI for the Anti-ShhN deposit package v1.0: https://doi.org/10.5281/zenodo.25717416
