# Intracellular Gαs-Interface Allosteric Incretin Agonism for MASH

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24918244.svg)](https://doi.org/10.5281/zenodo.24918244)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (Independent Researcher, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint DOI:** [https://doi.org/10.5281/zenodo.24918244](https://doi.org/10.5281/zenodo.24918244)  
**Repository:** [https://github.com/jmbailey-bio/Incretin-Allosteric-Triple-Agonism-MASH](https://github.com/jmbailey-bio/Incretin-Allosteric-Triple-Agonism-MASH)

## Overview
Fully reproducible, 100% live-verified multi-modal translational analysis integrating late-2026 Class B1 metabolic GPCR cryo-EM structures—`SIM1` (`A1E0Y`), a PCO371-derived intracellular `GCGR`/`GIPR` Gs-preferential agonist bound to wild-type `GIPR` (`9XN3`), wild-type `GCGR` (`9XN4`), and the engineered gain-of-function `GLP-1R(L244I/L360F)` (`GLP1R_2M`) rescue comparator (`9XN2`; `PMID 42736455`), alongside `9NTU`/`9NT9`/`9NSI` and inactive `GIPR-BREL` `9ZJG` (`PMID 43069246`)—with cross-sectional 4-cohort human MASLD/MASH liver biopsy RNA-seq (`N = 646`), confounding-controlled official 5-quarter FDA FAERS ASCII forensics (`2025Q3–2026Q3`; `1,899,130` deduplicated cases), section-scoped 2026 DailyMed SPL label audits (`50,354–211,665` chars), unified static 160-point Shrake–Rupley SASA & multi-chain `Gαs` coordinate ablation, and full connected atom-mapped CCD-verified RDKit optimization hypotheses for `SIM1`.

## Key Findings
1. **Cross-Sectional 4-Cohort Human MASH Liver Atlas (`N = 646`; `GSE126848`, `GSE162694`, `GSE130970`, `GSE213621`):** Hepatic `GCGR` (`10.90–51.48` CPM/TPM across `278/646` biopsies) and `THRB` (`25.84–92.77` CPM/TPM/eq) are universally abundant (`100.0%` ≥ 1), whereas bulk hepatic `GLP1R` (`0.000–0.085` across `135/646`, `0%` ≥ 1) is virtually undetectable and `GIPR` is minimal (`0.000–4.77`, `4.59×–105×` lower). MASH vs Control (`k = 4`) drives `FASN` (`+0.83`, `I² = 0%`, nominal `HKSJ p = 0.0062`, `HKSJ q = 0.0515`), `PPARA` suppression (`−0.52`), and `COL1A1`/`COL3A1` (`HKSJ q = 0.0494`), `SPP1`/`TREM2`/`TIMP1` fibrogenesis; in `F3–F4` vs `F0–F1`, neither `THRB` (`−0.40`, `HKSJ p = 0.110`, `I² = 88.4%`) nor `GCGR` (`k = 2`, `N = 147`, `−0.27`, `HKSJ p = 0.342`) reaches conservative HKSJ significance.
2. **Confounding-Controlled FDA FAERS (`2025Q3–2026Q3`) & Section-Scoped 2026 DailyMed Labels:** Semaglutide PS (`44,455`) vs tirzepatide PS (`88,722`) shows elevated pure MedDRA PT `Optic ischaemic neuropathy` (NAION proxy; Global `OR = 12.88`, `adjOR = 10.58`; strict explicit Obesity `OR = 18.45`, explicit T2D `OR = 8.00`), yet attenuates sharply in HCP-only (`MD`/`PH`/`HP`) reports (`OR = 4.21`, `adjOR = 4.15` vs `15.11` Non-HCP/Missing) with `42.5%` Non-US reporting amid the June 2025 EMA PRAC warning and 4.5-year launch-maturity lag. Semaglutide `Impaired gastric emptying` (1,176.5-day start-to-`INIT_FDA_DT` lag) collapses completely to null in Non-US reports (`OR = 1.05`, `p = 0.842`), and strict explicit `DRUG_SEQ` stratification exposes T2D-stratum pancreatitis reversal (`Global OR = 1.40` vs `Explicit Obesity 1.00` vs `Explicit T2D 0.42`, `adjOR = 0.43`). Within real-world resmetirom (`1,757` Any-Role / `1,573` PS; `4/1,757 [0.23%]` co-reporting gemfibrozil), label-capped statins (`n = 329`) show borderline composite myopathy (`crude OR = 2.72`, IRLS `adjOR = 2.27 [1.00–5.20, p = 0.051]`; PS `adjOR = 2.11 [0.84–5.30, p = 0.111]`), benchmarked against baseline statin main-effect confounding within Tirzepatide PS (`crude OR = 2.53 → adjOR = 1.00`); concomitant `GLP-1RA` (`n = 238`, including orforglipron/Foundayo) yields null point estimates with wide CIs (`hepatobiliary adjOR = 1.09 [0.77–1.53]`, `gallbladder 5/238, adjOR = 0.75 [0.27–2.09]`).
3. **Unified Static `Gαs` Chain `A` Coordinate Ablation (`10` PDBs):** Across the 10-structure comparative panel, whole `Gαs` chain `A` directly buries `76.80 Å²` (`10.21%`) of `SIM1` in engineered `9XN2` `GLP-1R(L244I/L360F)`, `64.72 Å²` (`9.04%`) in `9XN3` `GIPR`, and `76.14 Å²` (`10.47%`) in `9XN4` `GCGR` (primarily mediated by the α5-helix `QYE` contacting motif in the `361-aa GαiN/Gαi-AHD–Gαs chimera` of `9XN2`/`9XN3` and `394-aa DNGs` of `9XN4`) vs `0.00 Å²` for covalent `Cys347` PAMs (`9NTU`/`9NT9`), peptide-glue `cpd19` (`9NSI`, `194.16 Å²` peptide burial), and orthosteric `orforglipron`/`danuglipron`.
4. **Full Connected Atom-Mapped CCD-Verified `SIM1` Hypotheses (`SIM1-OPT-1..6`):** Pairing inner-leaflet `-OCF3` exit truncation (`82.75 Å²` static SASA, `0.00 Å²` `Gαs` burial) with `O32` succinimide-to-γ-lactam de-risking eliminates parent SIM1's sole RDKit Brenk (`phthalimide`) alert (`PAINS = 0`, `Brenk = 0`, `BasN = 0`, all `Ro5 = 1` [`MW > 500 Da`]; Series B `MW 508.64–526.63 Da`, `TPSA 99.15 Å²`, `QED 0.626–0.649`, Wager CNS MPO proxy `4.01–4.17`; strictly in-silico hypotheses).

## Reproducibility
```bash
python3 -m venv .cache/venv && source .cache/venv/bin/activate
pip install numpy pandas scipy statsmodels matplotlib biopython rdkit requests markdown pillow pymupdf
python geo_incretin_mash_analysis.py
python faers_incretin_mash_analysis.py
python pdb_incretin_allosteric_sasa.py
python validate_sim1_analogs_rdkit.py
python make_incretin_figures.py
python build_pdf.py
```

## Repository Contents
- **Preprint:** `Incretin_Allosteric_Triple_Agonism_MASH_Preprint.md` & `Incretin_Allosteric_Triple_Agonism_MASH_Preprint.pdf`
- **Scripts (6):** `geo_incretin_mash_analysis.py`, `faers_incretin_mash_analysis.py`, `pdb_incretin_allosteric_sasa.py`, `validate_sim1_analogs_rdkit.py`, `make_incretin_figures.py`, `build_pdf.py`
- **Tracked Empirical CSVs (15):** `geo_mash_cohort_audit.csv`, `geo_mash_liver_results.csv`, `incretin_genetics_trials_summary.csv`, `incretin_receptor_variants.csv`, `fda_incretin_mash_label_comparison.csv`, `faers_incretin_cohort_audit.csv`, `faers_incretin_results.csv`, `faers_incretin_ddi_results.csv`, `faers_incretin_multivariable_audit.csv`, `faers_incretin_durations.csv`, `incretin_pdb_sasa_summary.csv`, `incretin_pdb_atom_sasa.csv`, `incretin_pdb_pocket_contacts.csv`, `incretin_pdb_variants_distance.csv`, `incretin_analog_candidates.csv`
- **300-DPI Figures (4):** `figures/Figure1_MASH_Liver_Transcriptomics.png`, `figures/Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png`, `figures/Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png`, `figures/Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png`
