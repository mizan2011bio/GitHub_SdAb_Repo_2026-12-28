# Week 8 Redesign Gate Report — Batch 2 (Core-8) (19 December 2026)

Amendment frozen before submission: `Amendment_RedesignRound_Core8_2026-12-19.md`. Investigator approval: "Redesign round" (2026-12-19). Identical Week-8 filters to Batch 1.

## Job summary

- New target `ShhN_core8` (imported 3MXW assembly 1; Fab chains B/C + ions D/E/F removed; crop UniProt 39–191 = 153 residues selected; **bind guidance = core 8 hotspots only** (Y44, K45, K87, R123, D131, R153, R155, K178 — 5E1 crystal min-distances ≤2.9 Å); flexible residues none (rigid); target ID `9959ddee-a74e-476b-a3bf-1a00604904a1`).
- Same experiment (`Anti-ShhN VHH Design Batch 1`), new screen `AntiShhN VHH Redesign Batch2 - core8`, same custom spec (`Boltz Nanobody - AntiShhN`, 7EOW caplacizumab template, Kabat CDR motifs 10/16/21 aa, Cys excluded), Tiny = 100 screened, **estimated cost $5.00**, job `f58f59f6-9fd5-4c06-8c8a-8598a4208d87`, created 2026-12-19 19:03:06, ended 19:17:19, **100 generated / 100 added**. Sequence filters: none set (as Batch 1).

## Stage 1 — metrics (100 candidates)

- Binding Confidence (core8): median 0.000, max 0.591 (NB-EWMSL6WK), 0% ≥0.8.
- Structure Confidence (core8): median 0.499, max 0.704, 0% ≥0.8.
- ipTM (core8): median 0.682, max 0.905, **26/100 ≥0.8** (Batch 1: 21/100).
- Min Interaction PAE (core8): median 5.10. Top ipTM-passer/NB-EWMSL6WK also has best BC (0.591), SC 0.704, ipTM 0.905, PAE 1.56.
- Sequences: all 128 aa; Cys count exactly 2 in all 100; NG/NS mostly 1; sequon 0 in 24/26 ipTM passers (2 carry 1).

## Stage 2 — CIF clash + hotspot coverage (all 100 downloaded; 26 passers detailed)

Structures for all 100 Batch-2 candidates were downloaded via the candidate-structures API (zip 5,218,981 bytes) and QC'd locally (`results/batch2_week8_qc_table.csv`):

- **Clash (frozen ≥3.0 Å): 0/100 pass at any level** (maximum min-distance across all 100 = 2.93 Å). Among the 26 ipTM passers: min distances **1.63–2.55 Å, 0 pass**.
- Hotspot contacts (≤5 Å, vs all 22 crystal hotspots): ipTM passers median 18/22 (range 13–20) — core-8 guidance still yields broad footprint engagement.
- Top BC passer NB-EWMSL6WK: min distance 2.18 Å (ARG95.NH2–GLU111.OE2), 17/22 hotspots contacted — fails clash despite best-in-batch metrics.

## Gate verdict

**FAIL again (0 all-filter passers). The single roadmap-allowed redesign round is exhausted: per the frozen rule, the Anti-ShhN track stops here.** No shortlist is issued; Week 9–10 handoff is not triggered. Thresholds were not moved after seeing either batch (locked lesson 5).

Interpretation, stated plainly: the clash failure is systematic across both guidance regimes (22-hotspot and core-8) and across ipTM-passing models (47 passer CIFs total across batches, all min-distances <3.0 Å, most closest pairs polar N/O at 1.6–2.5 Å). This pattern points to predicted-model interface packing tightness in unrefined diffusion outputs, rather than to guidance count alone. It does not prove the designed sequences cannot bind — only that **these returned models do not pass the frozen geometry filter**, and ipTM/Binding Confidence cannot override that.

## Options requiring a new investigator decision (none executed)

A. **Stop and close** the Anti-ShhN track as gated-negative; keep Batch 1+2 data as the record.
B. **Refinement-QC amendment (new freeze, compute-only):** energy-minimize passer CIFs locally (e.g. OpenMM implicit-solvent minimization) and re-measure clash/hotspots on refined models under a pre-written amended filter. Labelled honestly as *post-refinement* QC, distinct from the frozen raw-model gate. No new Boltz spend.
C. **ML385 fallback as a new project decision** (roadmap fallback branch was conditioned on Week-2 failure, which did not occur — conditional GO was accepted — so this requires a fresh investigator decision and its own frozen protocol with the ML385 top-10%/no-clash/second-seed gate).

Files: `results/batch2_raw/candidates_batch2_with_iptm.csv`, `batch2_all100_structures.zip`; `results/batch2_cif_qc_all100.csv`, `batch2_week8_qc_table.csv`, `batch2_iptm_passers.csv`; scripts `qc_batch2_stage1.py`, `qc_batch2_stage2_cif.py`, `qc_batch2_merge_week8.py`.
