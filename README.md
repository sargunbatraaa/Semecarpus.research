# Semecarpus anacardium Aqueous Seed Extract: Integrated Wet-Lab and In-Silico Study

Research repository containing raw spectroscopy exports, laboratory photographs, verified analysis scripts, curated computational datasets, publication-grade color figures, and supplementary Excel workbooks examining aqueous *Semecarpus anacardium* seed extract and unoptimized room-temperature 1:9 (v/v) reactions with 1 mM AgNO3 and 1 mM CuSO4.5H2O.

## Authors

1. Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947, email: sargunbatraa@gmail.com)
2. Yash Chandrakant Hirap (email: yashhirap7@gmail.com)

Affiliation: Institute of Biosciences and Technology (IBT), MGM University, Chhatrapati Sambhajinagar, Maharashtra, India

## Repository Structure

```text
.
|-- data/
|   |-- raw/                  # Raw UV-Vis (Extract.txt, Ag.txt, Cu.txt) and FTIR exports
|   |   `-- photos/           # 9 laboratory and agar-plate photographs (01 to 09)
|   |-- curated/              # wetlab_observations.json, phytochemical_library.json, docking_summary.json
|   `-- structures/           # Validated PDB structures (4KFG, 3OIG) and ideal ligand SDFs (DOO, IMJ)
|-- results/                  # Table1 through Table7 CSV outputs
|-- figures/                  # Fig0 through Fig7 (polished 300 DPI full-color RGB PNGs)
|   `-- bw/                   # Archived native mode='L' 300 DPI grayscale Fig0-Fig7 variants
|-- reports/                  # Semecarpus_WetLab_Results_Workbook.xlsx and Supplementary_Tables.xlsx
|-- src/                      # Reproducible scripts: src/01_*.py through src/05c_*.py
|-- paper/                    # Complete full-color classic-journal manuscript package
|   |-- manuscript_draft.md
|   |-- verified_references.json
|   |-- sargunsingh.semecarpus.research.pdf
|   |-- sargunsingh.semecarpus.research.docx
|   `-- Supplementary_Tables.xlsx
|-- CITATION.cff              # CFF v1.2.0 citation metadata
`-- README.md
```

## Summary of Key Verified Findings

### 1. Wet-Lab Spectral Verification (`src/01_verify_wetlab_spectra.py`)

All 29 automated checks passed directly against raw ASCII exports (`data/raw/*.txt`) and matched `results/Table3_uvvis_metrics.csv` and `results/Table4_ftir_metrics.csv`. Outputs are recorded in `data/curated/wetlab_observations.json`.

- UV-Vis (200-900 nm, 0.2 nm step): Seed extract peaked at 288.0 nm (A = 0.208265). The Ag mixture (1:9) peaked at 287.8 nm (A = 0.250174) with only a flat vertical offset across 400-450 nm (mean Delta-A = +0.043813, SD = 0.000433), providing no surface plasmon resonance support for AgNP formation.
- Cu mixture (1:9): Emerged discrete features at 269.6 nm (A = 0.477707), 289.2 nm (A = 0.421504), and 432.6 nm (A = 0.864615, Delta-A = +0.672389, baseline-corrected A = 0.4620, FWHM = 30.83 nm). Two-Gaussian deconvolution resolved components at 421.95 nm (FWHM = 32.27 nm) and 434.35 nm (FWHM = 10.98 nm; R^2 = 0.99714), with second-derivative minima at 417.8 and 433.8 nm. Direct-allowed Tauc fitting across 435-439 nm gave an apparent optical band gap Eg = 2.8045 eV (R^2 = 0.99961), consistent with a Cu(II)-flavonoid ligand-to-metal charge transfer complex or ultrasmall oxide rather than bulk Cu2O (~2.1-2.2 eV) or metallic Cu0 SPR (550-600 nm).
- Aqueous FTIR (399-4000 cm^-1): Shared water-dominated bands appeared at 3325.28 / 3323.35 cm^-1, 1635.64 cm^-1, and 1386.82 cm^-1 (Ag/Cu). Water-matrix cancellation (A_Cu - A_Ag) isolated Cu-only features at 1259.52 cm^-1 (Delta-A = +0.0037, C-O stretching) and 1143.79 cm^-1 (Delta-A = +0.0046, C-O-C / possible SO4^2- overlap).
- Antibacterial agar well diffusion (MHA, 37 C, 24 h; single-plate photographic estimates): Aqueous seed extract (100%) produced 29.0 mm against *E. coli* (193.3% relative to Streptomycin 15.0 mm) and 25.0 mm against *B. subtilis* (92.6% relative to Streptomycin 27.0 mm). Unpurified 1:9 Ag and Cu mixtures and negative controls (distilled water, ethanol) showed 0.0 mm inhibition zones.

### 2. Phytochemical Curation, Aqueous Partitioning & Safety Triage (`src/02_curate_and_partition.py`)

Twenty-four single-component *S. anacardium* seed/nut constituents plus Streptomycin (+ve comparator) were verified live via PubChem REST API (CID and canonical SMILES). Five literature biflavonoid names (`jeediflavanone`, `semecarpuflavanone`, `galluflavanone`, `semecarpetin`, `nallaflavanone`) returned HTTP 404 from PubChem REST name lookup and were strictly excluded.

- Partitioning thresholds: `Aqueous-Extractable` (ESOL LogS >= -3.5 and cLogP <= 2.5), `Lipid-Trapped` (ESOL LogS < -5.0 or cLogP > 4.5), and `Borderline` (intermediate).
- Fraction counts (excluding Streptomycin): 9 `Aqueous-Extractable` (mean cLogP = 0.84, mean ESOL LogS = -2.63, mean Cu(II)-chelation motifs = 1.89, 100% bearing at least one chelation site, mean PAINS = 1.00, mean Brenk = 1.33), 3 `Borderline` (mean cLogP = 2.36, mean ESOL LogS = -3.53, mean Cu motifs = 1.67, mean PAINS = 0.33, mean Brenk = 0.33), and 12 `Lipid-Trapped` (mean cLogP = 6.43, mean ESOL LogS = -5.77, mean Cu motifs = 0.67, mean PAINS = 0.33, mean Brenk = 1.75).
- Lipophilic marking-nut vesicants (bhilawanol A/B, 3-pentadecylcatechol, urushiol IV) and anacardic lipids cluster strictly inside the Lipid-Trapped zone (cLogP 6.05-6.73, ESOL LogS -5.07 to -5.42, Brenk alerts 2-4 for catechol/alkene alkylphenols), explaining both the negative aqueous phenolic/tannin qualitative test and the relative safety enrichment of polar water-extractable flavonoids and glycosides.
- Outputs: `results/Table6_phytochemical_descriptors.csv`, `data/curated/phytochemical_library.json`, `figures/Fig6_Aqueous_Partitioning_and_Safety.png`.

### 3. Redocking-Validated Molecular Docking (`src/03_docking_pipeline.py`)

Executed with AutoDock Vina v1.2.5 (`exhaustiveness = 16` for redocking, `12` for candidates, `num_modes = 9`, `seed = 42`), Meeko v0.9.0 ligand preparation (RDKit ETKDGv3 + MMFF94 conformers), and OpenBabel v3.1.1 receptor preparation (rigid chain A at pH 7.4). Symmetry-corrected, in-place (non-superposed) heavy-atom redocking RMSD < 2.0 A was enforced as a strict gate before docking candidates.

- *E. coli* DNA Gyrase B ATPase domain (`4KFG`, 1.60 A, native ligand `DOO`): **PASS**, Mode 1 score = -9.51 kcal/mol, Mode 1 RMSD = 1.220 A. (Alternative structures screened and strictly rejected by the Mode 1 < 2.0 A gate: `4DUH` 1.50 A Mode 1 RMSD = 7.183 A [Mode 5 = 0.424 A], `6F86` 1.90 A Mode 1 RMSD = 2.836 A.)
- *B. subtilis* Enoyl-ACP Reductase I / FabI (`3OIG`, 1.25 A, native ligand `IMJ` with retained `NAD` cofactor): **PASS**, Mode 1 score = -11.20 kcal/mol, Mode 1 RMSD = 0.437 A.
- Top *E. coli* GyrB (`4KFG`) aqueous/borderline hits: Rutin (-9.16 kcal/mol, LE = 0.213), Luteolin (-8.35 kcal/mol, LE = 0.398), Ellagic acid (-8.31 kcal/mol, LE = 0.378), Quercetin (-8.00 kcal/mol, LE = 0.363). Sugar decoys: Sucrose (-6.13), myo-Inositol (-5.75), D-Glucose (-5.67). Streptomycin (30S ribosome comparator): -6.96 kcal/mol.
- Top *B. subtilis* FabI (`3OIG`) aqueous/borderline hits: Ellagic acid (-9.42 kcal/mol, LE = 0.428), Rutin (-9.25 kcal/mol, LE = 0.215), and Isoquercetin (-8.94 kcal/mol, LE = 0.271), all within Vina's < 0.5 kcal/mol noise band; followed by Naringenin (-8.89), Taxifolin (-8.84), and Luteolin (-8.82). Sugar decoys: Sucrose (-6.33), myo-Inositol (-4.93), D-Glucose (-4.92). Streptomycin (30S ribosome comparator): -6.66 kcal/mol.
- Note on interpretation: Streptomycin acts on the bacterial 30S ribosomal subunit rather than GyrB or FabI and is shown strictly as a chemical comparator. Vina scores represent single-target binding enthalpy estimates and cannot independently account for Gram-negative outer-membrane uptake, efflux, or multi-component synergy in crude aqueous extracts.
- Outputs: `results/Table7_docking_results.csv`, `data/curated/docking_summary.json`, `figures/Fig7_Docking_and_Selectivity.png`.

### 4. Supplementary Workbook & Manuscript Package (`src/04_build_workbook.py`, `src/05a_polish_color_figures.py` to `src/05c_build_deliverables.py`)

- `reports/Supplementary_Tables.xlsx` (synced SHA-256 identically to `paper/Supplementary_Tables.xlsx`) consolidates all wet-lab and dry-lab outputs with an `Overview_Dashboard` sheet (cross-sheet live Excel formulas and embedded charts), `Table1_Phytochemicals` through `Table7_Docking_Results`, and an SHA-256 `Data_Manifest` sheet. The original `reports/Semecarpus_WetLab_Results_Workbook.xlsx` is preserved intact.
- `figures/` stores polished 300-DPI full-color RGB figures (`Fig0_WetLab_Workflow.png` through `Fig7_Docking_and_Selectivity.png`), including normalized circular Petri dish panels in `Fig5`; `figures/bw/` archives the optional native `mode='L'` grayscale variants (`src/05a_generate_bw_figures.py`).
- `paper/sargunsingh.semecarpus.research.pdf` (14 pages, ~2.14 MiB, 100% Liberation Serif, zero `/Helvetica`, 1.5 justified line spacing, plain B&W full-grid Word-style tables, sequential full-color Figures 1-8, aligned single-page two-column References, zero asterisks/underscores in PDF text, and clickable blue internal citations and external ORCID/email/GitHub/DOI/PMID links) and `paper/sargunsingh.semecarpus.research.docx` (matching Times New Roman with real Word bookmarks and hyperlinks) are built from `paper/manuscript_draft.md` and `paper/verified_references.json` (35 live-verified PubMed/Crossref citations), passing `src/05b_audit_manuscript.py` with 0 errors and 0 warnings.

## Reproducibility

```bash
python3 src/01_verify_wetlab_spectra.py
python3 src/02_curate_and_partition.py
python3 src/03_docking_pipeline.py
python3 src/04_build_workbook.py
python3 src/05a_polish_color_figures.py
python3 src/05c_build_deliverables.py
python3 src/05b_audit_manuscript.py
```

Required software: Python 3.12 with `numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `Pillow`, `openpyxl`, `requests`, `rdkit`, `meeko`, `python-docx`, `reportlab`, and `pypdfium2`; system binaries `vina` (AutoDock Vina v1.2.5) and `obabel` (OpenBabel v3.1.1).

## Status

This repository is strictly private pending manuscript preparation and peer review. No public release has been issued.