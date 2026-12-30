# Amendment — TRi-1 Non-Gold Control Test (frozen 30 December 2026, BEFORE any TRi-1 docking)

## Why a new amendment (not a V0 retrofit)
- V0 (frozen 28 Dec 2026) used auranofin organic-fragment proxy because full auranofin salt (Au+, 3 fragments) fails single-molecule preparation. Result: proxy rank 91/102, pose 5.69 Å from Cys59/64 → validation FAIL, screen exploratory only.
- Literature verified 30 Dec 2026: TRi-1 is the most specific cytosolic TXNRD1 inhibitor described (Stafford et al., Sci Transl Med 2018, DOI 10.1126/scitranslmed.aaf7444; proteomics confirmation 2021, doi:10.1016/j.redox.2021.102184). TRi-1 is an organic nitropyridine electrophile (no metal), a single molecule suitable for RDKit/Meeko/Vina preparation.
- **Mechanism caveat (pre-declared):** TRi-1 irreversibly inhibits TXNRD1 by covalent attack on Sec498 (C-terminal selenocysteine). Our screening target (2J3N chain A) lacks residues 497-499, so Sec498 is physically absent. Non-covalent Vina docking therefore CANNOT model the covalent step. This amendment tests only whether TRi-1 (non-covalent pose/score) behaves as a recognizable control in our SSU box; it cannot validate covalent engagement.

## Scope of this amendment (narrow)
1. Fetch TRi-1 SMILES from PubChem by name (record verbatim CID/SMILES; do not guess). Fallback control candidates if TRi-1 not found in PubChem: TRi-2, then stop and report.
2. Prepare TRi-1 (RDKit ETKDG seed 42 + Meeko PDBQT). Single-molecule prep must succeed; if multi-fragment/salt, STOP and report (do not dock fragments silently).
3. Dock TRi-1 alone into the SAME receptor/box/settings as V0 (2J3N chain A+FAD rigid PDBQT; box txnd_box.json centroid [-70.19,79.72,48.99], 24x24x24; exh8/nm20 for control pose inspection, seed 42). Rescore top pose with Vinardo.
4. Report descriptively: Vina affinity, Vinardo affinity, pose min-to-Cys59/64, min-to-target, centroid shift vs auranofin-proxy pose if comparable. **No rank claim** (single-compound test has no library rank).
5. Decision rule (frozen): 
   - If TRi-1 docks with score in the range of prior top compounds (≤ −7.0 kcal/mol) AND pose contacts Cys59/64 ≤5 Å AND min-to-target ≥3.0 Å → proceed to a NEW full-screen protocol (V1) with TRi-1 as control.
   - If TRi-1 scores weak (≥ −6.0) or pose misses SSU box → TXNRD1 SSU-box docking is judged unable to recognize even the best organic control; STOP TXNRD1 docking route, keep V0 exploratory result as final, do not shortlist SM-KANHZHCS from docking alone.
   - Intermediate (−7.0 < score < −6.0): report, investigator decides; no automatic rerun.
6. No purchase/synthesis authorised. No re-ranking of the V0 102-compound results under this amendment.

## Result (30 Dec 2026, control test only)
- TRi-1 (CID 2801235, single molecule) prepared and docked OK. Vina top pose **-6.291 kcal/mol** (top-5 modes -6.291 to -5.976), Vinardo **-4.392**.
- Pose: min-to-Cys59/64 **6.32 A** (SSU contact gate ≤5 A **missed**), min-to-target 2.88 A.
- By the frozen decision bands: score is intermediate (-7.0 < score < -6.0; specifically -6.291), but pose contact fails. **No automatic V1 rerun.** Investigator decision required; docking alone cannot rescue the Sec498-absent target for a covalent inhibitor.

## Honesty notes
- TRi-1/TRi-2 structures: PubChem AID 588453 / Stafford supplement Table S2 are the authoritative sources; this amendment uses PubChem name lookup only, recorded at run time.
- Because Sec498 is absent, even a perfect TRi-1 score here validates only SSU-pocket recognition, not the covalent mechanism. Any future claim must state this explicitly.
