# De novo VHH Design Against the Sonic Hedgehog 5E1 Epitope Fails Pre-registered Clash Gates Despite Confident Epitope Footprints

**Author:** Mizanur Rahman [Affiliation to be completed] · **Date:** 28 December 2026

## Abstract

**Background:** The Sonic Hedgehog N-terminal domain (ShhN) is extracellular and antibody-accessible, and the 5E1 antibody complex (PDB 3MXW) defines a proven binding interface. Whether single-domain antibodies (VHHs) can be designed de novo against this interface under pre-registered quality gates was tested. **Methods:** Ligand plausibility was assessed in TCGA-HNSC and public single-cell data (GSE195832), and 5E1 hotspot residues were recomputed exactly from PDB 3MXW. Two hundred VHH designs were generated in Boltz Lab (22-hotspot guidance; core-8 redesign) and judged by frozen filters (ipTM ≥0.8 and minimum intermolecular heavy-atom distance ≥3.0 Å; ≥5 passers required). All 47 ipTM passers underwent identical restrained refinement (OpenMM/GBn2) under the same threshold. **Results:** Ligand transcripts were rare in tumour cells (SHH+ 0.05%) with detectable fibroblast GLI1/PTCH1, supporting a paracrine-consistent pattern and a conditional, compute-only gate. Hotspot geometry reproduced exactly (22/22 residues). Batch 1: ipTM pass 21, clash pass 0/21 (1.68–2.54 Å). Batch 2: ipTM pass 26, clash pass 0/100. Hotspot footprints were retained (medians 18–19 of 22). Refinement improved distances (2.50–2.81 Å, median 2.67 Å; valid 47/47) but 0/47 reached 3.0 Å. **Conclusions:** Generator confidence and epitope footprint did not certify physical interface geometry for this generator, template and epitope. Under pre-registered rules no design qualifies as a candidate. Clash-distance QC applied to all passers, with validity-guarded refinement, is essential before any designed VHH advances.

**Keywords:** nanobody; VHH; single-domain antibody; Sonic Hedgehog; ShhN; de novo design; Boltz; negative results

## 1. Introduction

Hedgehog signalling is active in head and neck squamous cell carcinoma (HNSCC) tumour and stroma [1,2]. The signalling protein Sonic Hedgehog acts through its N-terminal domain (ShhN, residues 39–191), which is extracellular and therefore antibody-accessible. The monoclonal antibody 5E1 binds ShhN at a structurally defined interface (PDB 3MXW) [3], providing both a target epitope and an exacting geometric reference. Single-domain antibodies (VHHs), first described as naturally occurring heavy-chain-only antibodies [4] and now widely engineered as small, stable binders [5], are attractive candidates against such epitopes, and co-folding generators based on AlphaFold-lineage models [23] can propose VHH designs at specified epitopes.

Earlier work in this programme showed why such proposals require physical quality control: a small-molecule screen against an isolated NRF2 peptide lacked a pocket, contained a 2.46 Å clash, and produced size-biased scores with no positive control. The present study applied the resulting discipline — pre-registered gates, complete-case processing, and explicit stop rules — to de novo VHH design against ShhN. The aim was to determine whether generated VHHs can satisfy simultaneous confidence and clash-free interface criteria at a useful rate. Ligand abundance was treated as a gating risk throughout: design proceeded for computational evaluation only, with any wet-lab work remaining contingent on direct evidence of ShhN protein in relevant samples.

## 2. Materials and Methods

### 2.1 Target and ligand plausibility

Bulk expression was assessed in TCGA-HNSC (PanCancer Atlas via cBioPortal) [6,7]: SHH distribution (median RSEM; fraction >0) and Spearman correlations of SHH with GLI1 and PTCH1. The filtered GSE103322 matrix (5,902 labelled cells) contained no Hedgehog gene rows and was recorded as uninformative for source attribution. The pre-declared alternative check used GSE195832 [8]: eight tumour single-cell samples pooled for SHH/GLI1/PTCH1-positive fractions, and sorted-fibroblast quantifications for the same genes. The resulting conditional gate (compute-only design; low ligand abundance carried as an explicit risk) was recorded on 19 December 2026 before design generation.

### 2.2 Hotspot definition

PDB 3MXW was downloaded and chain A verified as ShhN residues 39-191 with FASTA/UniProt-identical numbering (offset 0; human SHH, UniProt P05019 [9]). Hotspots were defined as residues with any atom within 4.5 Å of antibody 5E1. The recomputed set comprised exactly 22 residues: Y44, K45, K87, R123, T125, E126, D131, G132, H133, H134, S135, E136, D147, T149, R153, R155, Y174, E176, S177, K178, A179, H180.

### 2.3 VHH design generation

Designs were generated in Boltz Lab (project Anti-ShhN-SdAb) using a Nanobody specification templated on PDB 7EOW (caplacizumab chain B) [10,11], with fixed Kabat CDR motif lengths (H1, residues 26-35, 10 aa; H2, 51-66, 16 aa; H3, 98-118, 21 aa) [12] and cysteine excluded. The target crop was UniProt residues 39-191. Batch 1 used target ShhN_3MXW_chainA with bind guidance at all 22 hotspots (≤5 Å, rigid configuration; Tiny-100 library; USD 5 observed; job 5a179ea1-bcba-49a7-8917-e098a2a2c9c5; 100/100 generated). A single redesign amendment, frozen before submission, restricted guidance to eight core hotspots with crystal min-distances ≤2.9 Å to 5E1 (Y44, K45, K87, R123, D131, R153, R155, K178); Batch 2 used the resulting ShhN_core8 target under otherwise identical settings (Tiny-100; USD 5; job f58f59f6-9fd5-4c06-8c8a-8598a4208d87; 100/100 generated).

### 2.4 Quality control and frozen filters

All generated models were parsed locally from CIF files (heavy atoms only). For these targets, CIF chain-A sequence IDs map to UniProt numbering by a +28 offset, verified before contact computation. Per candidate, ipTM and Binding Confidence were taken from generator tables; the minimum intermolecular heavy-atom distance and closest-pair identity were computed over all chain-A × chain-B pairs; hotspot contacts were counted where any VHH heavy atom lay within 5 Å of a hotspot residue; sequence liabilities (cysteine count, NG/NS motifs, NXS/T sequons) were tallied. The frozen pass rule required ipTM ≥0.8 **and** minimum distance ≥3.0 Å, with ≥5 all-filter passers required for a GO decision. Hotspot-contact summaries were descriptive and could not rescue a clash failure.

### 2.5 Refinement

All 47 ipTM passers from the two batches (21 + 26; no selection) were refined under an amendment frozen before batch refinement, with implementation corrections from a one-candidate diagnostic recorded prospectively and the decision threshold unchanged. Refinement used PDBFixer hydrogens at pH 7.4 [16] and OpenMM 8.6.1 [13] with the Amber14 force field (ff14SB [14]) and GBn2 implicit solvent, heavy-atom restraints of 1000 kJ/mol/nm², L-BFGS minimization [15] limited to 200 iterations, and OpenCL platform preference. Validity required mean Cα displacement ≤5 Å per chain. The identical ≥3.0 Å threshold was applied to refined models; ≥5 refined passers would have formed a shortlist of at most 10 ranked by Binding Confidence.

### 2.6 Software and reproducibility

Analyses used Python 3.13.17 (pandas, numpy, scipy, matplotlib); refinement used Python 3.12 with OpenMM 8.6.1 and PDBFixer 1.12.0; generation used the Boltz Lab cloud service (job identifiers and observed costs in Section 2.3). Random seed 42 was used for resampling and embedding steps. Complete procedures, amendments, and per-slice logs are archived with the programme records (Section 7).

## 3. Results

### 3.1 Target checks and hotspot geometry

SHH was detectable but low in TCGA bulk tumours (median 0.48 RSEM; 60% >0), with GLI1/PTCH1 ubiquitously detected and SHH correlations of rho = 0.48 (PTCH1) and 0.40 (GLI1). Single-cell data showed rare ligand transcription (SHH+ 27/59,205 tumour cells, 0.05%; GLI1 0.27%; PTCH1 0.76%) alongside sorted-fibroblast GLI1/PTCH1 (median TPM 2.46/3.43; SHH 0.20), consistent with paracrine signalling. The Weeks 1-4 gate therefore passed conditionally for compute-only design, with ligand-protein abundance unresolved. Hotspot recomputation reproduced the 22-residue reference set exactly, with no additions or omissions.

### 3.2 Batch 1: confident footprints with universal clashes

Of 100 Batch 1 designs, 21 satisfied ipTM ≥0.8 (maximum Binding Confidence 0.371). All 21 passers violated the clash criterion (minimum distances 1.68-2.54 Å; clash pass 0/21), despite strong footprint recovery (median 19 of 22 hotspots contacted). The Week-8 gate therefore failed (0 all-filter passers; ≥5 required).

### 3.3 Batch 2 (core-8 redesign): identical failure mode

Restricting guidance to the eight closest-contact hotspots yielded 26 ipTM passers among 100 designs (top Binding Confidence 0.591; ipTM 0.905) but no clash-free design (0/100 overall; passers 1.63-2.55 Å; hotspot median 18/22). The gate failed again, exhausting the single permitted redesign round. No shortlist or handoff was issued.

![Figure 1. IpTM passers from both batches plotted by minimum intermolecular distance. The shaded region marks the frozen pass region (ipTM ≥0.8 and distance ≥3.0 Å); no design enters it (Batch 1, n=21; Batch 2, n=26).](figures/fig7_antishhn_qc.png)

![Figure 2. Hotspot contacts versus clash distance in ipTM passers. Footprints are retained (medians 19/22 and 18/22) across the full distance range, while no design reaches the 3.0 Å threshold.](figures/figS2_hotspot_clash.png)

### 3.4 Refinement: systematic improvement without threshold attainment

All 47 passers refined validly (mean Cα displacement ≤0.13 Å per chain). Refined minimum distances ranged from 2.50 to 2.81 Å (median 2.67 Å), with footprints preserved (median 19/22; range 13-22). Clash pass was therefore 0/47 under the identical frozen threshold. Per-batch medians improved from 2.18 to 2.67 Å (Batch 1) and 2.06 to 2.68 Å (Batch 2) (Figure 3, Table 2). Because the shortfall was systematic rather than attributable to isolated outliers, the programme stopped at this gate.

![Figure 3. Paired raw-to-refined minimum distances for all 47 passers. Refinement improves every distance (points above the identity line) but none reaches 3.0 Å.](figures/figS4_refinement_paired.png)

**Table 1. Gate summary.**

| Gate | Frozen rule | Outcome |
|---|---|---|
| Hotspot geometry | Exact 22-residue reproduction | Pass (22/22) |
| Batch 1 | ≥5 ipTM + clash passers | Fail (clash 0/21) |
| Batch 2 (core-8) | ≥5 passers | Fail (clash 0/100) |
| Refinement-QC | ≥5 refined passers | Fail (0/47) |

**Table 2. Batch quality-control counts and paired refinement summary.**

| Batch | Generated | ipTM ≥0.8 | Clash ≥3.0 Å among passers | Hotspot median | Raw median distance | Refined median distance |
|---|---|---|---|---|---|---|
| Batch 1 | 100 | 21 | 0/21 | 19/22 | 2.18 Å | 2.67 Å |
| Batch 2 | 100 | 26 | 0/26 (0/100 overall) | 18/22 | 2.06 Å | 2.68 Å |

## 4. Discussion

The central finding is a dissociation between generator confidence and interface geometry. Designs recovered the intended epitope footprint and attained high ipTM, yet every passer contained sub-threshold intermolecular contacts. Restrained refinement preserved the models while shifting closest distances upward by several tenths of an ångström, indicating that the shortfall is systematic for this generator, template and epitope combination rather than a small set of artefacts. Three implications follow. First, confidence metrics and footprint coverage, alone or together, did not certify physically plausible interfaces here; an explicit clash criterion applied to all passers was the discriminating test. Second, the quantitative refinement gap (~0.3-0.5 Å) is informative for future attempts: marginally relaxing guidance or polishing is unlikely, on this evidence, to convert this generator's output into clash-free designs, whereas a different generation strategy would require its own prospective evaluation. Third, target-side evidence remains incomplete: transcript data support pathway activity and a paracrine-consistent source pattern, but ShhN protein abundance in relevant samples is unproven, so even a geometrically valid design would face an unresolved target-engagement question before translational investment.

These results sit within a rapidly developing literature. Antibody-focused diffusion models have now produced experimentally confirmed VHH and scFv binders against several antigens, with atomic-level epitope targeting verified structurally [17]. Nevertheless, even state-of-the-art pipelines report low per-design experimental hit rates: a recent 16-target benchmark of open-source generative nanobody methods found binders for only 176 of 2,685 SPR-tested designs (best method 14.4%), with mean ipTM correlating with success rates across methods [18]. Iterative design frameworks that couple docking, CDR generation and side-chain packing similarly report improved but far from universal success [19]. Our programme differs from those efforts in two respects: it targeted the ShhN 5E1 epitope, for which no de novo VHH design report was identified, and it applied the clash filter prospectively to every generated design rather than selecting a subset for experimental testing. The uniformly clashing output therefore complements benchmark experience: generator confidence enriches for binders in aggregate [17,18], yet individual confident designs frequently remain physically implausible, and independent geometric QC is indispensable. Relatedly, co-folding scores in small-molecule screening show useful but imperfect correspondence with measured potency and strong dependence on target and scoring choice [20-22]; the present interface-distance results make the analogous point for protein-protein design, where a predicted complex can be simultaneously confident, correctly placed, and sterically invalid.

## 5. Limitations

No experimental binding or functional data (for example, SPR affinity or Gli-luciferase inhibition) were obtained, so “fail” denotes failure of the pre-registered computational gates rather than proof of non-binding in vitro. Ligand evidence is transcript-level only; ShhN protein abundance was not measured, and the primary single-cell source (SCP253) was inaccessible, with GSE195832 used as the documented alternative. A single generator and a single VHH template/specification were tested; other generators, frameworks, or library-based discovery were not evaluated and are not excluded by these results. The 3.0 Å clash threshold, 5 Å footprint rule, and ≥5-passer requirement are pre-registered programme conventions rather than experimentally calibrated cut-offs. Refinement comprised short, restrained, implicit-solvent minimisation with a validity guard; it was not a dynamics or free-energy study. Generation used a hosted cloud service whose model versioning and pricing are vendor-controlled; job identifiers, costs, and all locally computed QC outputs are archived to support audit, but exact regeneration in future cloud versions cannot be guaranteed.

## 6. Conclusions

Under pre-registered gates, de novo VHH design against the ShhN 5E1 epitope produced confident footprints without a single clash-free interface in 200 designs, and restrained refinement of all 47 confidence passers left every design below the frozen distance threshold. No candidate is therefore proposed. The reusable contribution is procedural and quantitative: explicit clash QC, complete-passer processing, and validity-guarded refinement distinguished confident-but-invalid designs from credible ones where confidence scores alone did not.

## Acknowledgements and disclosure of AI assistance

The author thanks the public data resource teams (TCGA/cBioPortal, GEO, and the PDB) whose open data made this work possible. Generative AI tools (Anthropic Claude and Meta Muse models, accessed December 2026) were used to assist with computer-code drafting, data-analysis scripting, literature searching, and manuscript language editing. All analyses were executed by the author using the scripts and data archived with this study, and every number, reference, and claim was verified by a human author against primary output files before submission. No AI system is an author, and the author takes full responsibility for the content of this manuscript.

**Funding:** No external funding was received for this work. **Competing interests:** The author declares no competing interests. **Author contributions:** M.R. conceived the study, designed the pre-registered gates, performed all computations and data curation, and wrote the manuscript.

## Data availability

Programme records are archived locally (`SdAb/Claude 131227/`, `SdAb/Anti-ShhN_SdAb_DryLab/Week01-04_Gate/`, `Week02_SourceCheck/`, and `Week05-07_Design/`, including frozen protocols and amendments, batch and refinement QC tables, per-slice logs, refined models, and analysis scripts). Boltz Lab job identifiers and observed costs are recorded in the gate reports cited in the Methods. Public data used were cBioPortal TCGA-HNSC (hnsc_tcga_pan_can_atlas_2018), GEO GSE103322 and GSE195832, and PDB entries 3MXW and 7EOW. A versioned deposit package (analysis scripts, key result tables, gate reports, manuscript source, and an MD5 manifest) was prepared on 28 December 2026 and is intended for public repository deposit with a persistent DOI at submission; the DOI will be inserted here on deposit.

## References

1. Jiang J, Hui CC. Hedgehog signaling in development and cancer. Dev Cell. 2008;15:801-812.
2. Rohatgi R, Milenkovic L, Scott MP. Patched1 regulates Hedgehog signaling at the primary cilium. Science. 2007;317:372-376.
3. Protein Data Bank entry 3MXW (Sonic Hedgehog N-terminal signalling domain in complex with antibody 5E1). Hotspot residues recomputed and verified in this study.
4. Hamers-Casterman C, Atarhouch T, Muyldermans S, et al. Naturally occurring antibodies devoid of light chains. Nature. 1993;363:446-448.
5. Muyldermans S. Nanobodies: natural single-domain antibodies. Annu Rev Biochem. 2013;82:775-797.
6. Cancer Genome Atlas Network. Comprehensive genomic characterization of head and neck squamous cell carcinomas. Nature. 2015;517:576-582.
7. Cerami E, et al. The cBio Cancer Genomics Portal. Cancer Discov. 2012;2:401-404. Gao J, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci Signal. 2013;6:pl1.
8. NCBI Gene Expression Omnibus GSE195832 (HNSCC single-cell / sorted-fibroblast RNA-seq). Accession record and quantification files used 2026-12-19.
9. UniProt P05019 (SHH_HUMAN, Sonic hedgehog protein). Sequence/numbering reference for the ShhN crop (residues 39-191).
10. Protein Data Bank entry 7EOW (caplacizumab; VHH template chain B). Boltz Lab Nanobody spec template (accessed 2026-12-19).
11. Peyvandi F, Scully M, Kremer Hovinga JA, et al. Caplacizumab for acquired thrombotic thrombocytopenic purpura (HERCULES). N Engl J Med. 2018;378:589-595.
12. Kabat EA, Wu TT, Perry HM, Gottesman KS, Foeller C. Sequences of Proteins of Immunological Interest (5th ed.). US Department of Health and Human Services, 1991.
13. Eastman P, Galvelis R, Peláez RP, et al. OpenMM 7: Rapid development and simulation of molecular dynamics kernels. PLoS Comput Biol. 2017;13(12):e1005659.
14. Maier JA, Martinez C, Kasavajhala K, et al. ff14SB: Improving the accuracy of protein side chain and backbone parameters from ff99SB. J Chem Theory Comput. 2015;11:3696-3713.
15. Liu DC, Nocedal J. On the limited memory BFGS method for large scale optimization. Math Program. 1989;45:503-528.
16. PDBFixer (OpenMM ecosystem tool). Software record; run under Python 3.12, 2026-12-19.
17. Atomically accurate de novo design of antibodies with RFdiffusion. Nature. 2025. DOI:10.1038/s41586-025-09721-5.
18. BenchBench NanobodyDesign benchmark (open-source generative VHH methods; 2,685 SPR-tested designs, best per-design success 14.4%). Preprint/repository record, 2026 (github.com/Benchling-Labs/benchbench-nanobodydesign).
19. NanoDesigner: resolving the complex-CDR interdependency with iterative refinement. J Cheminformatics. 2025. DOI:10.1186/s13321-025-01069-2.
20. Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction. bioRxiv. 2025. DOI:10.1101/2025.06.14.659707.
21. Large-scale prospective evaluation of co-folding across hundreds of Mac1-ligand complexes and three virtual screens. bioRxiv. 2025. DOI:10.64898/2025.12.25.696505.
22. Assessing Boltz-2 performance for binding classification of docking hits. J Chem Inf Model. 2026.
23. Wohlwend J, Corso G, Passaro S, et al. Boltz-1: Democratizing biomolecular interaction modeling. bioRxiv. 2024.
