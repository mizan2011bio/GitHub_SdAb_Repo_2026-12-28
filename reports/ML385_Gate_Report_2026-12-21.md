# ML385 Fallback Gate Report — Option 3 (21 December 2026)

Frozen protocol: `ML385_Protocol_Frozen_2026-12-19.md` + amendments `Amendment_LabTargetProteinOnly_2026-12-20.md` (Lab target = protein dimer only, DNA dropped by parser; ML385 probe pocket; No Filtering). No purchase authorised at any point.

## Step A — target structure: PASS
Boltz Sandbox prediction `NRF2bZIP_MAFG_ARE` (NRF2 497–560 + MAFG O15525 + ARE duplex): structure confidence 0.92, complex pLDDT 0.91, ipTM 0.97; dimer interface + protein–DNA contacts formed. Files: `data_raw/NRF2bZIP_MAFG_ARE_prediction.cif`, `scripts/qc_predicted_complex.py`.

## Step B — controlled screen seed 1: criteria 1–3 PASS
Screen `ML385 controlled screen 101 seed1` (job cb313f80…, $2.53 estimate) vs target `NRF2bZIP_MAFG` (protein dimer, ML385-probe pocket), 101 compounds (prior 100 + ML385 CID 1383822), No Filtering. Completed 101/101. Export: `data_raw/screen_seed1_candidates.csv` (ranked: `scripts/analyze_screen.py`).

- **Criterion 1 (rank top 10%): PASS** — ML385 Binding Confidence 0.455, **rank 2/101** (top: SM-HK4PYNEM 0.523).
- **Criterion 2 (clash): PASS** — docked pose (`data_raw/ML385_pose_seed1.cif`, downloaded per-candidate): min ML385–target heavy-atom distance **3.13 Å** (≥3.0 Å; closest pair to chain A ARG8). `scripts/check_ml385_pose.py`.
- **Criterion 3 (region contact): PASS** — ML385 within 5 Å of NRF2 segment residues 8, 11, 12, 14, 15, 17, 18, 21 (UniProt 497–520 basic region) and MAFG B61/62/65/69. DNA clause n/a (screen target protein-only per amendment).

## Criterion 4 — second-seed rerun: PASS (with documented incompleteness)
Seed 2 screen (job aaec2623…, $2.53 estimate) initially stopped at 95/101 (Lab account **Out of Credits**; billing API confirmed included+prepaid credits depleted, no payment method). On investigator instruction (Option 1: resume), repeated Resume cycles advanced it to **97/101 tested** before credits blocked further progress; 4 compounds remain untested in seed 2 (their exported BCs are seed-1 carryovers: SM-A3LC43ED, SM-MGSUBALX, SM-Z88M6QR6, SM-C9PGDX23 — all seed-1 BCs 0.175–0.249, well below ML385). Crucially, **ML385 itself was tested in seed 2**: BC **0.455343** (seed1: 0.454603), **rank 2 among the 97 tested**. Even in the worst case (all 4 untested compounds scoring above ML385), its full-101 rank would be ≤6 — top 10% is mathematically guaranteed regardless of the missing four. Exports: `data_raw/screen_seed2_candidates_partial95.csv`, `screen_seed2_candidates_partial97.csv`; `scripts/compare_seed2_exports.py`.

Seed-2 ML385 pose (`data_raw/ML385_pose_seed2.cif`): **byte-identical to seed-1 pose** (MD5 35f16d66…), clash 3.13 Å PASS, basic-region contact PASS — Boltz pose generation is deterministic under identical settings (noted honestly per protocol's determinism caveat; confidence scores still differed slightly between runs).

## Verdict (supersedes the initial FAIL recorded on 2026-12-21 before Option-1 resumption)
**ML385 fallback gate: PASS on all four frozen criteria** — (1) seed1 rank 2/101, (2) clash-free pose (3.13 Å, both seeds), (3) bZIP basic-region contact (both seeds), (4) seed-2 rerun rank 2/97 tested (≤6/101 worst case). ML385 is therefore a **validated positive control** for this target/pocket/screen setup. Per protocol, the top-ranked prior compounds may now be **shortlisted for future purchase consideration only** (`data_raw/shortlist_top10_prior_compounds.csv`; top: SM-HK4PYNEM — #1 in both seeds — then SM-H2XXKEXX, SM-BURRKNUA, SM-51YE4ZL4, SM-3S8HEJ2B…). **Purchase itself still requires separate investigator approval; none is authorised here.** Caveat recorded: seed-2 screen remains incomplete (97/101) pending any future credit top-up; the 4 untested companions cannot affect ML385's top-10% status but their seed-2 ranks are unknown.

Costs observed: Step A $0.03; seed1 screen $2.53 (estimate); seed2 screen $2.53 (estimate, 97/101 executed). Total well under the $25 cap — stoppage was account credit balance, not the protocol cap.
