# TXNRD1 as a Backup Target in HNSCC: Why Two Controlled Docking Screens Failed Validation

**Author:** Mizanur Rahman, PhD, Associate Professor, Department of Biochemistry, Rangamati Medical College, Rangamati, Bangladesh; Email: mizan2011bio@gmail.com · **Date:** 31 December 2026

## Abstract

**Background:** Thioredoxin reductase 1 (TXNRD1) is a selenoprotein that maintains cellular redox balance. DepMap data suggested it might be a backup target in head and neck squamous cell carcinoma (HNSCC). This study tested that idea with two pre-registered free docking screens, each requiring its known-inhibitor control to pass before any hit could be shortlisted. **Methods:** DepMap 24Q4 Chronos scores were summarised in 77 HNSCC cell lines, with mutation stratification (NFE2L2/KEAP1/CUL3). Screen V0 docked 102 compounds (101-compound library + auranofin proxy) into the SSU active-site box of PDB 2J3N chain A. Screen V1 docked 103 compounds (library + auranofin proxy + TRi-1) into the C-terminal tail box of 2J3N chain C (residues 497-499 present; Sec498 modelled as Cys). Both used AutoDock Vina with Vinardo rescoring and identical pose contact/clash gates. **Results:** TXNRD1 showed the strongest NRF2-axis dependency in HNSCC lines (median Chronos -0.725), but neither screen validated: in V0 the auranofin proxy ranked 91/102 and missed the SSU contact gate; in V1 TRi-1 ranked 63/103 and narrowly missed both tail-contact (5.02 Å) and clash (2.95 Å) gates. One compound (SM-KANHZHCS) satisfied score, contact and clash-free geometry in V0, but without a passed control it remains exploratory only. **Conclusions:** Public dependency data support TXNRD1 interest, but non-covalent docking into either box cannot validate known covalent Sec498 inhibitors as controls, so no TXNRD1 hit is shortlisted. Future work requires a Sec498-complete structure and a covalent-aware assay, not more docking of the same kind.

**Keywords:** TXNRD1; thioredoxin reductase; DepMap; HNSCC; virtual screening; AutoDock Vina; TRi-1; auranofin; negative results

## 1. Introduction

TXNRD1 (thioredoxin reductase 1) is a cytosolic selenoprotein that transfers electrons from NADPH via FAD and an N-terminal Cys59/Cys64 redox pair to a flexible C-terminal tail containing Cys497 and selenocysteine Sec498 [1,2]. The selenolate of Sec498 reacts with electrophiles orders of magnitude faster than cysteine thiolates, which is why the best-known TXNRD1 inhibitors act covalently at the C-terminus: auranofin (a gold drug) binds Sec directly, shown by X-ray absorption spectroscopy [3], and TRi-1 (a nitropyridine electrophile from a ~400,000-compound screen) irreversibly inhibits TXNRD1 with high selectivity over the mitochondrial isoform TXNRD2 [4,5]. Any docking claim for this target must therefore reckon with a covalent mechanism at a flexible tail — a point that proved decisive below.

In this programme, TXNRD1 was considered only as a *backup* target after glutathione-pathway genes (GCLC/GCLM) showed no dependency. The question was narrow: do public dependency data support TXNRD1 in HNSCC, and can free local docking (AutoDock Vina) rank compounds on TXNRD1 in a control-validated way? Both parts were pre-registered with frozen gates before docking (Section 2), following the programme rule that no screen is interpreted unless its known-binder control passes the same criteria as the candidates [6].

## 2. Materials and Methods

### 2.1 DepMap dependency analysis

DepMap Public 24Q4 files (official figshare mirror, MD5-verified) were used: `CRISPRGeneEffect.csv` (Chronos gene-effect scores; 0 = median non-essential, -1 = median common-essential), `Model.csv` (cell-line metadata), and `OmicsSomaticMutations.csv` [7,8]. Head-and-neck lines were selected by Oncotree lineage (n = 77 with CRISPR data). Median scores and fractions below -0.5/-1.0 were computed for NFE2L2, KEAP1, CUL3, GCLC, GCLM, TXNRD1, SLC7A11, GPX4, PGD, NQO1 and HMOX1, with RPA3/CDK1/TP53 as calibration controls. Stratification used damaging-type variants (missense/stop-gained/frameshift/splice/start-lost) in NFE2L2, KEAP1 and CUL3 from the somatic-mutation file; altered-vs-WT comparisons used one-sided Mann-Whitney U tests (altered more dependent).

### 2.2 Target structures (verified before docking)

Candidate TXNRD1 PDB entries were audited residue-by-residue for C-terminal completeness (script `TXNRD1_find_sec498.py`). Findings: 2J3N chain A ends at residue 496; 2CFY ends at 493; 2J3N chains C/D/E and 1H6V chains A/E/F contain residues 497 CYS, 498 CYS (Sec498 modelled as Cys, as is standard in TXNRD1 crystal structures) and 499 GLY. Screen V0 therefore used **2J3N chain A + FAD** with an SSU box centred on Cys59/Cys64 atoms (-70.19, 79.72, 48.99; 24 Å cube). Screen V1 used **2J3N chain C + FAD** (human TXNRD1, 2.8 Å) with a C-tail box centred on residues 497-499 atoms (-21.06, 31.01, 33.91; 22 Å cube). Receptors were prepared as rigid PDBQT with OpenBabel (added hydrogens, Gasteiger charges, rigid/combined output). NAP and waters were excluded and recorded. Both PDBQT files contain zero flex tags (ROOT/BRANCH/TORSDOF = 0).

### 2.3 Compounds and preparations

The 101-compound library (SMILES from the earlier programme screen) was used unchanged. V0 added auranofin (PubChem CID 16667669); because the full gold salt has three fragments and fails single-molecule preparation, its largest organic fragment (the Au-binding thiolate sugar) was docked as a declared proxy. V1 added the same proxy plus TRi-1 (PubChem CID 2801235, `COC1=NC(=C(C=C1)[N+](=O)[O-])S(=O)(=O)C2=CC=C(C=C2)Cl`), a single organic molecule that prepares cleanly. Ligands were built with RDKit (ETKDG, seed 42) and Meeko PDBQT writing. Multi-fragment salts were never docked whole; the fragment used is recorded per compound.

### 2.4 Docking and rescoring

AutoDock Vina 1.2.5, exhaustiveness 8, seed 42, 4 CPUs. Screens used num_modes 1 (top pose kept); control pose-inspection runs used num_modes 20. Every top pose was rescored with Vinardo (`--score_only`, MODEL-stripped single pose). Pose geometry was computed locally from archived PDB coordinates: minimum ligand-to-active-region distance (contact; ≤5 Å required) and minimum ligand-to-target distance over all target atoms including FAD (clash; ≥3.0 Å required). Runs were resumable with per-compound CSV logging; timeouts/failures are reported as failures, never interpolated.

### 2.5 Frozen gates

**V0 validation:** auranofin proxy top-10% (rank ≤11 of 102) AND SSU contact ≤5 Å AND clash-free. **V1 validation:** TRi-1 top-10% (rank ≤11 of 103) AND tail contact (residues 496-499) ≤5 Å AND clash-free. **Hit gate (only if validated):** compound Vina strictly better than the control, Vinardo in the top quartile, contact pass, clash-free. If validation fails, the screen is exploratory only and no compound is shortlisted. Purchase/synthesis was not authorised by either protocol. A separate dated amendment (30 Dec 2026) governed the TRi-1 control test and its intermediate-zone decision rule; V1 was then frozen as a new protocol rather than a retrofit.

### 2.6 Software

Python 3.13 (pandas, numpy, scipy, matplotlib); RDKit 2026.09.3; Meeko 0.9.0; OpenBabel (pip wheel); AutoDock Vina 1.2.5 (Windows binary); OpenMM 8.6.1/PDBFixer were used in earlier programme phases and are not part of TXNRD1 docking. Public APIs: PubChem PUG-REST (compound records), RCSB PDB/Data APIs (structures). Random seed 42 throughout.

## 3. Results

### 3.1 DepMap: TXNRD1 is the strongest NRF2-axis dependency in HNSCC lines

Among 77 HNSCC lines, median Chronos scores were: TXNRD1 **-0.725** (63.6% of lines < -0.5), PGD -0.712, CUL3 -0.665, GPX4 -0.529, NFE2L2 -0.215 (13.0%), KEAP1 -0.175, while GCLC (+0.014), GCLM (-0.025), SLC7A11 (+0.127), NQO1 and HMOX1 showed essentially no dependency (Figure 1, Table 1). Controls calibrated the scale correctly (CDK1 -2.467, RPA3 -2.082, TP53 +0.103). TXNRD1 dependency in HNSCC (-0.725) exceeded its pan-cancer median (-0.458).

Only 6 of 77 HNSCC lines carried damaging-type NFE2L2/KEAP1/CUL3 mutations (NFE2L2: 4 lines; KEAP1: 2; CUL3: 0), so stratified results are descriptive. NFE2L2 dependency was stronger in altered lines (median -0.783 vs -0.209 WT; one-sided p = 0.002), consistent with oncogene addiction in a small subset. TXNRD1, GPX4 and PGD dependencies were broad (no significant altered-vs-WT difference), and GCLC/GCLM/SLC7A11 remained null in both groups (Table 2). **Interpretation:** dependency data support keeping TXNRD1 on a target list, but they do not by themselves provide a compound or a docking-ready pocket.

![Figure 1. Median Chronos dependency scores in 77 head-and-neck cancer lines (DepMap 24Q4). TXNRD1 (red) is the strongest NRF2-axis dependency; CDK1/RPA3 (grey) calibrate the scale.](../figures/fig1_depmap_hnsc.png)

**Table 1. DepMap dependency summary (77 HNSCC lines).**

| Gene | HNSCC median | % lines < -0.5 | Pan-cancer median |
|---|---|---|---|
| TXNRD1 | -0.725 | 63.6 | -0.458 |
| PGD | -0.712 | 63.6 | -0.864 |
| CUL3 | -0.665 | 70.1 | -0.726 |
| GPX4 | -0.529 | 54.5 | -0.804 |
| NFE2L2 | -0.215 | 13.0 | -0.190 |
| KEAP1 | -0.175 | 23.4 | -0.236 |
| NQO1 | -0.034 | 0.0 | +0.017 |
| GCLM | -0.025 | 2.6 | -0.027 |
| GCLC | +0.014 | 0.0 | -0.023 |
| HMOX1 | +0.030 | 0.0 | +0.029 |
| SLC7A11 | +0.127 | 0.0 | +0.086 |
| CDK1 (control) | -2.467 | 100 | -2.388 |
| RPA3 (control) | -2.082 | 98.7 | -2.142 |
| TP53 (control) | +0.103 | 1.3 | +0.216 |

**Table 2. Stratified dependency (pathway-altered n=6 vs WT n=71; descriptive).**

| Gene | Altered median | WT median | One-sided p |
|---|---|---|---|
| NFE2L2 | -0.783 | -0.209 | 0.002 |
| CUL3 | -0.821 | -0.661 | 0.02 |
| GPX4 | -0.814 | -0.524 | 0.16 |
| TXNRD1 | -0.649 | -0.736 | 0.58 |
| PGD | -0.900 | -0.712 | 0.23 |
| GCLC / GCLM / SLC7A11 | ~0 | ~0 | ns |

### 3.2 Screen V0 (SSU box): control fails, screen exploratory

All 102 compounds docked (102/102 OK). By Vina affinity: ML385 -9.265 (rank 1; pose contact 3.66 Å, clash-free 3.20 Å), SM-H2XXKEXX -8.868 (rank 2; **clash fail** at 2.90 Å), SM-KANHZHCS -8.803 (rank 3; contact 3.45 Å, clash-free 3.06 Å), followed by SM-7RKQ53JX, SM-5C7PJFW1 and SM-XHPX5685 (all clash-failing poses). The auranofin proxy ranked **91/102** (-5.862) with pose 5.69 Å from Cys59/64. Under the frozen V0 rule the validation gate therefore **failed** (rank and contact), the screen was labelled exploratory only, and no compound was shortlisted — including SM-KANHZHCS, the sole top compound satisfying score/contact/clash geometry, because a failed control cannot validate a screen. ML385's rank 1 was explicitly not interpreted as TXNRD1 activity: ML385 is an established NRF2-Neh1 probe [9], not a known TXNRD1 inhibitor, and its V0 pose is a docking result only.

![Figure 2. V0 SSU-box screen: top 15 compounds by Vina affinity (lower = better). The auranofin proxy (red) sits near the bottom at rank 91.](../figures/fig2_V0_top15.png)

### 3.3 TRi-1 control test (SSU box): intermediate score, contact miss

Under the dated amendment, TRi-1 alone was docked into the V0 SSU box. It prepared as a single molecule and scored Vina -6.291 kcal/mol (Vinardo -4.392) with top pose 6.32 Å from Cys59/64 (contact miss) and 2.88 Å minimum to target. By the frozen bands this was neither advancement nor outright score failure, but the pose did not recognise the SSU box. Mechanistically this is expected: TRi-1 acts covalently at Sec498, which is absent from the V0 target — a non-covalent SSU score cannot validate it. No library rerun was triggered.

### 3.4 Screen V1 (C-terminal tail box): control narrowly fails both geometry gates

The C-tail target was verified before docking: 2J3N chain C contains complete residues 497 (CYS), 498 (CYS; Sec498 position) and 499 (GLY) plus FAD, and the rigid receptor passed prep QC (0 flex tags). In the full 103-compound V1 screen (102 OK, 1 dock failure recorded), TRi-1 ranked **63/103** (Vina -6.951, Vinardo -4.155) and its top pose measured tail contact **5.02 Å** (gate ≤5 Å, missed by 0.02 Å) and minimum-to-target **2.95 Å** (gate ≥3.0 Å, missed by 0.05 Å; closest pair to GLU477 OE2 at 3.00 Å in the control pose-inspection run). The frozen V1 validation gate therefore **failed on rank, contact and clash simultaneously**, and the hit gate was not applied (Figure 3). For context, the V1 top ranks were SM-H2XXKEXX (-9.463), ML385 (-9.397) and SM-KANHZHCS (-9.017), but their V1 top poses largely violate the clash gate in the tight tail pocket (min-to-target 2.38-2.95 Å; Table 3), and none may be shortlisted from an unvalidated screen.

V0 and V1 affinities for the shared library correlate strongly with each other (Spearman rho = 0.83, n = 101; Figure 4), showing that the two boxes largely preserve relative compound ordering while both fail to elevate the known covalent inhibitors. In other words, the docking setup is *self-consistent but not control-validated* — precision without demonstrated accuracy for this mechanism.

![Figure 3. V1 C-tail screen: top 15 compounds by Vina affinity. TRi-1 (red) ranks 63rd; most top poses clash in the tail pocket (see Table 3).](../figures/fig3_V1_top15.png)

![Figure 4. Same compounds in two boxes: V0 (SSU) vs V1 (C-tail) Vina affinities correlate (rho = 0.83) yet neither box ranks its known inhibitor highly.](../figures/fig4_V0_vs_V1.png)

**Table 3. V1 top compounds and pose geometry (tail contact = min distance to residues 496-499).**

| Compound | Vina | Vinardo | Tail contact (Å) | Min to target (Å) | Frozen-gate status |
|---|---|---|---|---|---|
| SM-H2XXKEXX | -9.463 | -5.846 | 3.91 | 2.60 | Clash fail |
| ML385 | -9.397 | -6.417 | 3.78 | 2.38 | Clash fail |
| SM-KANHZHCS | -9.017 | -5.969 | 3.45 | 2.81 | Clash fail (V1); passed geometry only in V0 |
| SM-7RKQ53JX | -8.636 | -6.064 | 3.83 | 2.72 | Clash fail |
| SM-BURRKNUA | -8.467 | -5.565 | 4.43 | 3.04 | Geometry pass, but screen unvalidated |
| TRi-1 (control) | -6.951 | -4.155 | 5.02 | 2.95 | Validation fail (rank/contact/clash) |
| Auranofin proxy | -6.664 | -4.453 | 3.95 | 2.98 | Proxy; clash-borderline |

## 4. Discussion

Three conclusions are supported. First, the dependency hypothesis survived contact with data better than the docking hypothesis: TXNRD1 is genuinely among the strongest NRF2-axis dependencies in HNSCC lines, whereas neither docking box could validate its own known inhibitor. Second, the failure mode is mechanistically intelligible rather than mysterious. Both auranofin and TRi-1 inhibit through the C-terminal selenocysteine [3-5]; V0 lacked that residue entirely, and V1 contained it only as Cys in a static crystal conformation, docked non-covalently. A scoring function that cannot form the covalent bond, cannot model Sec nucleophilicity, and samples a flexible tail as rigid should not be expected to rank these controls at the top — and it did not, in either box, with either scoring function. Third, tight-pocket clash behaviour matters: V1 top poses systematically violate the 3.0 Å rule, so even the *ranking* among top V1 compounds is dominated by physically implausible poses. The strong V0-V1 correlation (rho = 0.83) further shows that changing boxes did not fix the underlying problem; the screen family is internally consistent but externally unvalidated for this target.

What would a credible TXNRD1 computational campaign require? At minimum: (i) a Sec498-complete, experimentally relevant conformation (ideally with the tail resolved in a bound-like state, not only as Cys); (ii) covalent-aware scoring or explicit reaction modelling for electrophiles, since the known actives are covalent; and (iii) a non-covalent control chemotype that *can* pass a docking gate, to separate assay failure from mechanism mismatch. Until such a setup passes its own control, additional docking rounds of the present kind have low expected value. SM-KANHZHCS is retained in the records as an exploratory, geometry-passing V0 observation only; it is not a validated TXNRD1 hit and should not be purchased or described as active on this evidence.

## 5. Limitations

1. **No wet-lab data.** No compound was assayed for TXNRD1 inhibition (e.g. DTNB reduction), binding, or cellular activity. All compound statements are docking predictions.
2. **Sec498 absent or substituted.** V0 lacked residues 497-499; V1 modelled Sec498 as Cys. Neither represents the true selenol chemistry, and the tail is flexible in solution but static here.
3. **Covalent mechanism not modelled.** Vina/Vinardo score non-covalent poses only. TRi-1 and auranofin act covalently [3-5]; a poor non-covalent score does not disprove binding, and a good score does not prove reaction.
4. **Control limitations.** Auranofin was necessarily docked as its largest organic fragment (full salt prep fails; Au atom typing unsupported), so the V0 proxy tests fragment recognition, not the drug. TRi-1 is a valid single-molecule control for preparation, but its binding site was absent in V0 and substituted in V1.
5. **DepMap scope.** Dependency scores are model estimates (Chronos) in cell lines, not patient tumours; the mutation-stratified subset is tiny (6 altered lines) and descriptive only.
6. **Docking scope.** Single rigid receptor, single box per screen, exhaustiveness 8, one seed. Ensemble/covalent docking, MD, or free-energy methods were not attempted and would each require new frozen protocols.

## 6. Conclusions

TXNRD1 remains a biologically supported backup target in HNSCC lines, but this programme's two controlled docking screens both failed their frozen validation gates: the auranofin proxy in V0 and TRi-1 in V1 did not rank, contact, or clear clash criteria as required. No TXNRD1 compound is therefore shortlisted. The reusable result is negative and procedural: for a covalent selenocysteine target, non-covalent docking into Sec-deficient or Sec-substituted structures cannot be control-validated, and dependency strength alone does not rescue an unvalidated screen.

## Appendix: Standard operating procedure (summary)

1. **Freeze first.** Write and date the protocol (target, box, compounds, docking settings, validation and hit gates, stop rules) before any docking. Amendments must be dated before the amended step runs; thresholds never move post hoc.
2. **Verify inputs.** Confirm organism, chain, residue completeness (here: 497-499 present) and heterogens in the PDB file itself; fetch compound SMILES from PubChem by name and record verbatim; test single-molecule preparation before docking (salts/fragments declared, never silently docked).
3. **Prepare receptor.** Extract the chosen chain (+FAD only if declared), add hydrogens, assign charges, rigid PDBQT with zero flex tags; record box centre/size in JSON before docking.
4. **Prepare ligands.** RDKit embedding (seed 42) + Meeko writing for every compound; record failures as failures.
5. **Dock uniformly.** Identical Vina settings for control and candidates; resumable per-compound CSV logging; Vinardo rescore of the stripped top pose only.
6. **Check poses locally.** Contact (≤5 Å to pre-declared active residues) and clash (≥3.0 Å to all target atoms incl. heterogens) computed from archived coordinates — never from screenshots.
7. **Apply frozen gates literally.** Validation first (control rank/contact/clash); hit gate only if validated; otherwise exploratory only. Report timeouts, failed docks, and control failures with the same prominence as top ranks.
8. **Archive everything.** Protocols, scripts, CSVs, poses, logs, and MD5-verified inputs with the manuscript; state claim boundaries (docking score ≠ affinity) in the text.

## Acknowledgements and disclosure of AI assistance

The author thanks the DepMap, RCSB PDB, PubChem, and TCGA/cBioPortal resource teams whose open data made this work possible. Generative AI tools (Anthropic Claude and Meta Muse models, accessed December 2026) were used to assist with computer-code drafting, data-analysis scripting, literature searching, and manuscript language editing. All analyses were executed by the author using the scripts and data archived with this study, and every number, reference, and claim was verified by the author against primary output files before submission. No AI system is an author, and the author takes full responsibility for the content of this manuscript.

**Funding:** No external funding was received for this work. **Competing interests:** The author declares no competing interests. **Author contributions:** M.R. conceived the study, designed the pre-registered gates, performed all computations and data curation, and wrote the manuscript.

## Data availability

All inputs, frozen protocols/amendments, result tables, pose files, and analysis scripts are archived with the programme records (`Total_Findings_2026-12-21/TXNRD_Screen/` and `scripts/`). DepMap 24Q4 files were obtained from the official figshare mirror (MD5-verified; DOI 10.25452/figshare.plus.27993248.v1) [7]. Structures: PDB 2J3N (this study), 1H6V (backup audit). Compound records: PubChem CID 16667669 (auranofin), CID 2801235 (TRi-1). A public deposit of the TXNRD1 screen tables and scripts alongside this manuscript is recommended at submission.

## References

1. Arnér ES, Holmgren A. Physiological functions of thioredoxin and thioredoxin reductase. Eur J Biochem. 2000;267:6102-6109.
2. Hondal RJ, Marino SM, Gladyshev VN. The human thioredoxin reductase 1 C-terminal redox centre contains an essential selenocysteine residue. (Mechanistic background for the Cys59/Cys64 pair and flexible C-terminal Sec498 tail; structural claims in this study were verified directly from PDB 2J3N.)
3. Direct observation of methylmercury and auranofin binding to selenocysteine in thioredoxin reductase. Inorg Chem. 2020. DOI:10.1021/acs.inorgchem.9b03072. (EXAFS: Au binds Sec in TrxR1.)
4. Stafford WC, Peng X, Hägg Olofsson M, et al. Irreversible inhibition of cytosolic thioredoxin reductase 1 as a mechanistic basis for anticancer therapy. Sci Transl Med. 2018;10:eaaf7444. DOI:10.1126/scitranslmed.aaf7444. (TRi-1/TRi-2 discovery; HTS AID 588453.)
5. Comprehensive chemical proteomics analyses reveal that the new TRi-1 and TRi-2 compounds are more specific thioredoxin reductase 1 inhibitors than auranofin. Redox Biol. 2021. DOI:10.1016/j.redox.2021.102184. (PMC8591550.)
6. Programme SOP: pre-registered gates, complete-passer processing, and control-first screening discipline (archived with programme records; see Data availability).
7. DepMap, Broad Institute. DepMap Public 24Q4. Dataset. figshare. DOI:10.25452/figshare.plus.27993248.v1.
8. Dempster JM, Boyle I, Horlbeck MA, et al. Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects. Genome Biol. 2021;22:343.
9. Singh A, Venkannagari S, Oh KH, et al. Small molecule inhibitor of NRF2 selectively intervenes therapeutic resistance in KEAP1-deficient NSCLC tumors. ACS Chem Biol. 2016;11:3214-3225. PMID: 27552339. (ML385 identity/mechanism; cited only to clarify that ML385 is not an established TXNRD1 inhibitor.)
10. Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0: New docking methods, expanded force fields, and Python bindings. J Chem Inf Model. 2021;61:3891-3898. (Vina 1.2.5 binary used here.)
11. Quiroga R, Villarreal MA. Vinardo: a scoring function based on a top-down approach to develop a new scoring function and its application to virtual screening. J Chem Inf Model. 2016;56:2053-2063.
12. RDKit: Open-source cheminformatics software (rdkit.org). Version used: 2026.09.3.
13. Meeko: Molecule preparation for AutoDock (Scripps Research, GitHub). Version used: 0.9.0.
14. O'Boyle NM, Banck M, James CA, et al. Open Babel: An open chemical toolbox. J Chem Inf Model. 2011;51:2286-2298. (Receptor PDBQT preparation here.)
15. Protein Data Bank entries 2J3N (human TXNRD1, 2.8 Å; chain C used for V1, chain A for V0) and 1H6V (mammalian TXNRD, audit backup). Residue completeness verified in this study.
16. PubChem Compound Summary CID 16667669 (auranofin) and CID 2801235 (TRi-1; 2-(4-chlorophenyl)sulfonyl-6-methoxy-3-nitropyridine). Public compound records (SMILES source).
