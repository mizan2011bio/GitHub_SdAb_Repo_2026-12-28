# Deposit Package — De novo VHH Design Against the ShhN 5E1 Epitope (Negative-Results Study)

**Author:** Mizanur Rahman · **Date:** 28 December 2026 · **Type:** dry-lab (computational) study, no wet-lab data

> **Status: open research deposit — not peer-reviewed.** This repository (manuscript, data and code) has not undergone peer review and is not a journal publication. All results are computational and hypothesis-generating; no antibody or drug candidate is proposed.

## Contents

- `manuscript/` — manuscript source (Markdown) and Word file describing the full Anti-ShhN design programme: target gates, hotspot verification, two design batches (200 VHHs), frozen clash QC, and restrained refinement of all 47 ipTM passers. All gates failed; no candidate is proposed.
- `data/` — key result tables:
  - `batch1_week8_qc_table.csv`, `batch2_week8_qc_table.csv` — per-design ipTM, Binding Confidence, minimum intermolecular distance, clash pair, hotspot contacts, frozen pass flags.
  - `refinement_final_gate_table.csv` — all 47 refined passers (raw/refined distances, Cα displacements, validity, gate result).
  - `hotspots_3mxw_4p5A.csv` — recomputed 5E1 hotspot residues from PDB 3MXW.
  - `tcga_shh_gate_stats.csv`, `gse103322_target_gene_by_cancerclass.csv` — Week 1–4 target-gate summaries. Note: the GSE103322 file explicitly records that the filtered matrix (5,902 labelled cells) contains no Hedgehog gene rows (SHH/GLI1/GLI2/PTCH1/HHIP/SMO/IHH/DHH searched, 0 found) — an empty result here is a verified finding, not a missing file.
- `code/` — analysis scripts: batch QC stages/merges, CIF parsing and clash/contact computation, refinement runner (`refine_passers.py`, usage: `python refine_passers.py <start_index> <end_index>` under Python 3.12), refinement merge/gate scripts, and small diagnostic scripts.
- `reports/` — dated gate reports (Weeks 1–4, Batch 1, Batch 2 redesign, refinement-QC, and the related ML385 fallback context report).
- `figures/` — manuscript figures (PNG, 300 dpi).
- `txnr1-screen-2026-12-30/` — second independent study in this programme (added 31 Dec 2026): TXNRD1 backup-target docking screens V0+V1 (manuscript, frozen protocols, ranked CSVs, scripts, figures, poses). Both screens failed control validation; exploratory negative results only. See that folder's README. Subject differs from the Anti-ShhN VHH study above (different target/question/results); shared elements are the frozen-gate discipline and the 101-compound library.
- `MANIFEST.md5` — MD5 checksums for every file in this repository (verify after download).

## Reproduction outline

1. Target/hotspot checks: recompute 5E1 contacts from PDB 3MXW (chain A = ShhN 39–191; CIF seqid +28 = UniProt numbering for these targets) and summarise `data/hotspots_3mxw_4p5A.csv` against the frozen 22-residue list in the manuscript.
2. Design QC: run the stage scripts in `code/` on the Boltz Lab CIF outputs to regenerate the batch QC tables in `data/` (ipTM/Binding Confidence from generator tables; clash/footprint/liabilities computed locally). Frozen filters: ipTM ≥0.8 AND minimum intermolecular heavy-atom distance ≥3.0 Å; ≥5 passers required.
3. Refinement: `code/refine_passers.py` (Python 3.12, OpenMM 8.6.1 + PDBFixer; Amber14/GBn2; heavy-atom restraints k=1000 kJ/mol/nm²; L-BFGS ≤200 iterations; OpenCL preferred) per slice, then `code/refine_gate_final.py` to merge slices and apply the validity guard (mean Cα displacement ≤5 Å/chain) and identical 3.0 Å threshold. Expected outcome: 47 valid refinements, 0 passers.
4. Boltz Lab generation itself is cloud-hosted (job IDs/costs in `reports/`); exact regeneration depends on the vendor service version at run time.

## Software

Python 3.13.17 (pandas, numpy, scipy, matplotlib, RDKit, Meeko) for cohort/CIF QC; Python 3.12 (OpenMM 8.6.1, PDBFixer 1.12.0) for refinement; Boltz Lab cloud for generation. Full versions in the manuscript (Section 2.6 / reference list).

## Public data records (not redistributed here)

cBioPortal TCGA-HNSC `hnsc_tcga_pan_can_atlas_2018`; GEO GSE103322; GEO GSE195832; PDB 3MXW, 7EOW; UniProt P05019. Cite the manuscript and this deposit DOI (to be inserted on repository deposit) when reusing derived tables.

## Licences

Data tables and text: CC BY 4.0. Code: MIT. See `LICENSE.txt`.

## Citation

Rahman M. De novo VHH design against the Sonic Hedgehog 5E1 epitope fails pre-registered clash gates despite confident epitope footprints (2026). Deposit package v1.0, 28 December 2026. DOI: https://doi.org/10.5281/zenodo.25717416 (archived deposit package v1.0, Zenodo).
