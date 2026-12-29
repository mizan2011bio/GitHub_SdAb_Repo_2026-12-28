# Week 8 Gate Report — Batch 1 (19 December 2026)

Protocol frozen before generation: `Design_Protocol_Frozen_2026-12-19.md` + `Amendment_Batch1_Size_Tiny100.md`. Investigator acceptance of low-ligand risk recorded in `../PROJECT_LOG.md` (Option 1).

## Job summary (Boltz Lab, lab.boltz.com)

- Project `Anti-ShhN-SdAb` (binder_design), target `ShhN_3MXW_chainA` (imported 3MXW assembly 1; chains B/C Fab + ions D/E/F removed; crop = UniProt 39–191, 153 residues selected; bind guidance = 22 verified hotspots ≤5 Å; flexible = none/rigid).
- Binder specification `Boltz Nanobody - AntiShhN`: template vWF A1–Caplacizumab (PDB 7EOW, chain B, 137 aa incl. His-tag); designed motifs = Kabat CDRs by sequential range — H1 residues 26–35 (10 aa), H2 51–66 (16 aa), H3 98–118 (21 aa); Cys excluded from designed regions (tool default).
- Experiment `Anti-ShhN VHH Design Batch 1`; screen `AntiShhN VHH Batch1 - 20 designs` (name retained from initial plan; actual size Tiny).
- Screen: Tiny = 100 designs screened, **estimated cost $5.00**, job `5a179ea1-bcba-49a7-8917-e098a2a2c9c5`, created 2026-12-19 16:00:29, completed 16:12:44 (12 min 15 s), **100 generated / 100 added**. Sequence filters: none set (hydrophobic filter disabled; no excluded motifs beyond spec-level Cys exclusion).

## Stage 1 — metrics + liabilities (100 candidates, `results/batch1_merged_metrics_liabilities.csv`)

- Binding Confidence: median 0.001, max 0.371, 0% ≥0.5. Structure Confidence: median 0.490, max 0.700, 0% ≥0.8.
- ipTM (via Columns-enabled CSV): median 0.664, max 0.898, **21/100 ≥0.8**.
- Min Interaction PAE: median 5.22 (top passers 1.56–2.57).
- Sequences: all 128 aa; Cys count exactly 2 in all 100 (canonical pair, no unpaired extra Cys); NG/NS motifs mostly 1; NXS/T sequons mostly 0 (some passers carry 1).
- Only 4 ipTM-passers have Binding Confidence >0.15 (NB-FCVQN1SR 0.371, NB-HR1USBZA 0.338, NB-6ZW8KL4B 0.161, NB-5SUKCQH5 0.156); the other 17 ipTM passers have BC ≤0.01 — metric discordance recorded, not hidden.

## Stage 2 — CIF clash + hotspot coverage (21 ipTM passers, `results/batch1_week8_qc_table.csv`)

Structures downloaded via API (`candidate-structures/download`, 21 complexes, zip 1,095,100 bytes). Target chain in CIFs: 153 residues (seqids 11–163; UniProt = seqid+28). VHH chain: 128 residues, sequences match CSV.

- **Minimum intermolecular heavy-atom distance: 1.68–2.54 Å across all 21 — every candidate fails the frozen clash filter (<3.0 Å).** Closest pairs are mostly polar N/O contacts at 1.7–2.3 Å (too close even for salt bridges/H-bonds; e.g. ARG125.NH1–GLU113.OE2 1.74 Å, ASP119.OD2–GLY106.O 1.68 Å O–O) and some backbone-carbonyl-O to sidechain-C contacts (HIS105.O–TRP105.CB 1.78 Å) that are unambiguous clashes in predicted geometry.
- Hotspot contacts (≤5 Å to VHH): median 19/22, range 13–22 (NB-5JCQTFRG contacts all 22 but its min distance is 1.73 Å). Designs do engage the intended footprint broadly.
- **Frozen filters pass = ipTM ≥0.8 AND clash ≥3.0 Å: 0/21 pass. Week-8 gate: FAIL** (requirement was ≥5 pass all filters).

## Interpretation

The systematic clash failure (all 21 metric-passers, max min-distance 2.54 Å) most plausibly reflects over-constraining guidance — requiring all 22 hotspots within 5 Å simultaneously — combined with unrefined predicted packing at the interface. These models might relax on refinement or in experiment, but the frozen filter cannot be moved retrospectively to pass them: that would be threshold-shopping, explicitly banned by the roadmap's locked lessons.

## Roadmap-allowed next step: ONE redesign round (proposal, not yet submitted)

Per roadmap Week-8 rule (one redesign round with seed/constraint change, then stop if still <5):

- **Constraint change (defined from crystal data, before any redesign output):** reduce bind guidance from all 22 hotspots to the 8 core hotspots with 5E1 min-distance ≤2.9 Å in 3MXW — Y44 (2.47), K45 (2.64), K87 (2.68), R123 (2.79), D131 (2.78), R153 (2.70), R155 (2.85), K178 (2.83). New target copy with core-only bind guidance; same spec/template/motifs; new Tiny-100 screen (~$5, new seed/job); identical Week-8 filters and CIF QC.
- If redesign also yields <5 clash-passers → **stop the Anti-ShhN track** (roadmap rule) and pivot per fallback (ML385 gate) or close.
- Investigator approval of this amendment + $5 spend is required before submission (recorded in PROJECT_LOG).

Files: `results/batch1_raw/candidates_batch1.csv`, `candidates_batch1_with_iptm.csv`, `selected21_structures.zip`; `results/batch1_cif_qc_all21.csv`, `batch1_week8_qc_table.csv`; scripts `qc_batch1_stage1.py`, `qc_batch1_stage1b_iptm.py`, `qc_batch1_stage2_cif.py`, `qc_batch1_merge_week8.py`.
