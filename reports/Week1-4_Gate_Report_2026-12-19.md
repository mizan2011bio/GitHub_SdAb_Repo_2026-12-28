# Anti-ShhN SdAb — Week 1–4 Gate Report (19 December 2026)

Roadmap: `../START_AntiShhN_SdAb_Roadmap_2026-12-18.md`. Scripts/results in this folder (`scripts/`, `results/`, PDB files in `data_raw/`).

## Week 1–2: Target sanity gate — CONDITIONAL GO

**TCGA bulk (515 tumours, existing Phase 1 downloads, `scripts/tcga_shh_gate.py`):**

| Gene | Median | % >1 RSEM | % >10 | Spearman vs SHH |
|---|---|---|---|---|
| SHH (ligand) | 0.48 | 37.5% | 9.9% (max 910) | — |
| GLI1 | 33.0 | 99.4% | 86.0% | 0.395 (p=1.2×10⁻²⁰) |
| PTCH1 | 162.9 | 100% | 99.8% | 0.476 (p=2.1×10⁻³⁰) |

SHH mRNA is low (median 0.48, 60.4% of samples >0) but detectable in most tumours with a high tail, and ligand level tracks pathway readout (GLI1/PTCH1) closely at bulk level (bulk-mixing caveat: correlation alone cannot assign cellular source). GLI1 median is higher in HPV− (35.9) than HPV+ (11.8) tumours.

**Single-cell (GSE103322, Puram et al., 5,902 cells / 18 oral-cavity patients):** the GEO supplementary filtered matrix (90 MB, downloaded) contains embedded cell classifications (`classified as cancer cell`: 2,215 cells; non-cancer: 3,687) **but no rows at all for SHH, GLI1, GLI2, PTCH1, HHIP, SMO, IHH or DHH** (exact + substring scan, `scripts/geo_gse103322_stage2.py`, `geo_gse103322_stage3.py`). Interpretation, stated carefully: these transcripts were filtered out of the public matrix (consistent with rarity/dropout in scRNA-seq) — **absence from this file is not proof of zero expression**, and cellular source (malignant vs stromal) cannot be resolved from this file. 

**Gate call:** ligand is *plausibly present/relevant* at bulk level (detectable + ligand–target correlation), satisfying the roadmap's Week-2 wording, **conditional** on one source-check before design generation is interpreted biologically: either an unfiltered-counts source (e.g. Single Cell Portal SCP253 raw data) or an investigator-recorded acceptance of the paracrine rationale (tumour/stromal Shh → stromal GLI; anti-ShhN acts extracellularly regardless of which cells secrete it). Proceeding to structure work (Weeks 3–4) is low-cost and reversible either way.

## Week 3–4: Structure + hotspot verification — GO (exact reproduction)

PDB downloads: 3MXW (466,641 B) and 3M1N (290,385 B) from RCSB (`scripts/inspect_pdb_3mxw.py`). In 3MXW: chain A = ShhN residues 39–191 (153 residues modelled; numbering = UniProt precursor numbering, offset 0 vs supplied FASTA, length 462); chains L/H = 5E1 Fab light/heavy. Note the crystallised construct starts at 39, not 24 — residues 24–38 are absent from 3MXW (3M1N chain A starts at 25).

Recomputed hotspots (ShhN heavy atoms within 4.5 Å of 5E1 heavy atoms; `scripts/hotspots_3mxw.py`, `results/hotspots_3mxw_4p5A.csv`): **exactly 22 residues, identical set to the prior summary list, no extras, none missing** — Y44 (2.47 Å), K45 (2.64), K87 (2.68), R123 (2.79), T125 (3.65), E126 (3.92), D131 (2.78), G132 (3.64), H133 (3.19), H134 (3.53), S135 (3.62), E136 (3.86), D147 (2.62), T149 (3.83), R153 (2.70), R155 (2.85), Y174 (3.77), E176 (3.86), S177 (3.14), K178 (2.83), A179 (3.56), H180 (3.14). The surface clusters in three patches (44–45; 123–155 region; 174–180) plus K87 — a contiguous-in-3D antibody footprint consistent with the 5E1 epitope.

## Decision

**GO to Week 5–7 design generation, with the Week-2 condition carried forward explicitly.** Frozen design constraints for the next step (from roadmap, unchanged): hotspot-constrained VHH design (Boltz Lab nanobody mode or documented plan B), ~20–50 designs, no claims from scores alone; Week-8 kill filters pre-declared (ipTM ≥0.8, no interface clash <3.0 Å, liability scan). The single-cell source caveat must be closed (SCP/unfiltered check) or formally accepted before any design is presented as HNSCC-relevant.

Files: `results/tcga_shh_gate_stats.csv`, `results/gse103322_target_gene_by_cancerclass.csv` (empty-gene record), `results/gse103322_top_metadata_rows.csv`, `results/hotspots_3mxw_4p5A.csv`; PDBs in `data_raw/3MXW.pdb`, `3M1N.pdb`, `GSE103322_HNSCC_all_data.txt.gz`.

## Addendum (19 Dec, later): Week-2 source check completed via GSE195832

SCP253 was inaccessible (API routing 500s; web app CSP-blocked in this browser). Alternative dataset GSE195832 was executed instead (see `../Week02_SourceCheck/Week02_SourceCheck_Report_2026-12-19.md`): tumour scRNA SHH in 27/59,205 cells (0.05%), GLI1 0.27%, PTCH1 0.76%; sorted fibroblasts PTCH1/GLI1 TPM medians 3.43/2.46 with SHH 0.20. Interpretation: ligand transcripts rare everywhere; response genes detectable in fibroblasts (paracrine-consistent); cellular SHH source unresolved in public files. Gate remains CONDITIONAL GO for compute-only design generation, with low ligand abundance as the top recorded risk and investigator acceptance still required (PROJECT_LOG open decision 1).
