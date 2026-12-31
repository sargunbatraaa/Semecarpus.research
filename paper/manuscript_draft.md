# Aqueous Partitioning, Copper-Dominated Spectroscopy, and Molecular Docking of *Semecarpus anacardium* Seed Extract

Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947) and Yash Chandrakant Hirap

Institute of Biosciences and Technology (IBT), MGM University, Chhatrapati Sambhajinagar, Maharashtra, India

*Correspondence: sargunbatraa@gmail.com | yashhirap7@gmail.com*

---

> **Document Scope**
>
> - Study design: Experimental characterization of aqueous *Semecarpus anacardium* seed extract and room-temperature AgNO₃ and CuSO₄·5H₂O mixtures, paired with PubChem curation, RDKit descriptor analysis, and AutoDock Vina docking.
> - Data and reproducibility: Raw spectra, plate photographs, analysis scripts, and supplementary workbooks are available at https://github.com/sargunbatraaa/Semecarpus.research.
> - Funding: None.

---

## Abstract

Aqueous extracts of *Semecarpus anacardium* seeds are used in traditional preparations, yet their room-temperature reactions with silver and copper salts remain poorly documented. We prepared an aqueous seed extract (10 g/100 mL, 60–70 °C) and mixed it 1:9 (v/v) with 1 mM AgNO₃ or CuSO₄·5H₂O without heating or pH control, pairing measurements with solubility partitioning and docking. Screening detected flavonoids, steroids, terpenoids, reducing sugars, and glycosides (5/8 classes); phenolics and tannins, saponins, and alkaloids tested negative, reversing five leaf reports. UV-Vis spectra showed no silver surface plasmon resonance (mean ΔA = +0.0438 across 400–450 nm). The copper mixture yielded a sharp 432.6 nm band (A = 0.8646, ΔA = +0.6724, FWHM 30.83 nm; two Gaussian components at 421.95 and 434.35 nm, R² = 0.99714). An exploratory direct allowed Tauc fit placed an optical edge at 2.805 eV (R² = 0.99961), above bulk Cu₂O and consistent with Cu(II) flavonoid charge transfer or ultrasmall oxide clusters. Differential FTIR isolated copper-associated signals at 1259.52 and 1143.79 cm⁻¹. Crude extract inhibited *Escherichia coli* (29.0 mm, 193.3% vs. streptomycin) and *Bacillus subtilis* (25.0 mm, 92.6%), whereas diluted 1:9 mixtures gave no zones. Across 24 verified PubChem constituents, nine Aqueous-Extractable polyphenols (mean cLogP = 0.84; all bearing ≥1 Cu(II) site) separated from 12 Lipid-Trapped compounds (mean cLogP = 6.43), leaving vesicant bhilawanols and urushiol IV insoluble. Docking on *E. coli* GyrB (4KFG, RMSD 1.220 Å) and *B. subtilis* FabI (3OIG, RMSD 0.437 Å) ranked compact polyphenols above glycosides and sugar decoys.

**Keywords:** *Semecarpus anacardium*; aqueous partitioning; UV-Vis deconvolution; Cu(II) coordination; aqueous FTIR; molecular docking; antibacterial activity

---

## 1. Introduction

*Semecarpus anacardium* Linn. (Anacardiaceae), widely known as the marking nut tree or Bhallataka, appears frequently in Indian traditional medicine for inflammatory, infectious, and proliferative conditions (Semalty et al., 2010; Mishra et al., 2024). Its nuts and seeds hold two very different chemical fractions. Polar flavonoids, phenolic acids, and glycosides sit beside high-mass biflavonoids such as jeediflavanone and tetrahydroamentoflavone (Murthy, 1983; Murthy, 1985; Arimboor et al., 2011), while strongly lipophilic alkylcatechols (bhilawanols and urushiol analogs) and anacardic acids occupy the oily matrix (Nagabhushana et al., 2002; Nair et al., 2009; Saedtler et al., 2020). Because those alkylcatechols cause severe contact sensitization and vesication (Sundaram et al., 2018; Yoo and Carius, 2019), the choice of extraction solvent decides both biological activity and dermal safety.

Plant-mediated synthesis of metal nanoparticles attracts sustained interest because polyphenols and reducing sugars can reduce and stabilize metal ions in water (Mousavi et al., 2018). Most published *S. anacardium* syntheses relied on leaf, stem, or methanolic nut extracts heated with AgNO₃ or adjusted in pH, yielding silver nanoparticles (AgNPs) verified by microscopy and clear surface plasmon resonance (SPR) peaks (Raju et al., 2013; Mohanta et al., 2020; Lavudi et al., 2024; Pagolu et al., 2024). Far less attention has gone to simple aqueous seed extracts left at room temperature with no pH control, where brown darkening is easy to mistake for AgNP formation. Room-temperature reactions between *S. anacardium* seed extract and CuSO₄·5H₂O are also poorly described, even though catechol and hydroxy-keto flavonoids readily chelate Cu(II) and give intense ligand-to-metal charge transfer (LMCT) bands around 420–440 nm (van Acker et al., 1996; Bukhari et al., 2009).

Interpreting raw spectra from unwashed aqueous mixtures is rarely straightforward. Tauc band-gap estimates are sensitive to scattering and baseline choice whenever samples fall outside single-phase bulk semiconductors (Makula et al., 2018; Zhong et al., 2023). Aqueous FTIR carries its own handicap: strong O-H stretching near 3325 cm⁻¹ and H-O-H bending near 1636 cm⁻¹ swamp amide, carbonyl, and aromatic peaks (Max and Chapados, 2009). Careful reporting therefore calls for direct checks against instrument exports, differential water subtraction, and plain statements of negative outcomes rather than confident nanoparticle claims built on color changes alone.

Computational descriptors help tie these bench measurements to molecular structure. ESOL solubility estimates (Delaney, 2004), PAINS and Brenk structural alert filters (Baell and Holloway, 2010; Brenk et al., 2008; Baell, 2016), and Gram-negative accumulation criteria adapted from the eNTRy rules (Richter et al., 2017) indicate which seed metabolites actually enter water and which remain in the oil phase. Docking against validated bacterial crystal structures (Trott and Olson, 2010; Eberhardt et al., 2021; Flachsenberg et al., 2024), interpreted with ligand efficiency (Hopkins et al., 2004), then helps prioritize plausible aqueous scaffolds without treating binding scores as direct predictors of whole-cell inhibition.

In this work, we report experimental characterization of an aqueous *S. anacardium* seed extract and its unoptimized 1:9 Ag and Cu mixtures alongside PubChem curation, RDKit partitioning, alert screening, and AutoDock Vina docking. We separate what the spectra actually support from claims that still require solid-state microscopy or diffraction.

---

## 2. Materials and Methods

### 2.1 Seed Extraction, Phytochemical Screening, Metal Salt Reactions, and Agar Well Diffusion

Mature *S. anacardium* seeds were washed, shade-dried for 7–10 days, and ground into coarse powder. Ten grams of powder were stirred in 100 mL distilled water at 60–70 °C for 30 min, filtered through Whatman No. 1 paper, and stored at 4 °C (Figure 1A–B). Eight standard qualitative assays tested for flavonoids, saponins, steroids, terpenoids, phenolics and tannins, reducing sugars, alkaloids, and glycosides. Outcomes were set directly beside the published aqueous leaf extract profile (Mohanta et al., 2020).

Precursor solutions of 1 mM AgNO₃ and 1 mM CuSO₄·5H₂O (200 mL each) were prepared in distilled water (Figure 1C). Ten milliliters of seed extract were mixed with 90 mL of each salt solution (1:9 v/v) at room temperature without heating or pH adjustment (Figure 1E). A matched 1:9 dilution of extract in distilled water served as the visual reference (Figure 1D). Both mixtures stood for 24 h (with the silver vessel wrapped in foil) and were examined unwashed and unpurified.

Antibacterial activity was screened by agar well diffusion on Mueller-Hinton agar at 37 °C for 24 h against *Bacillus subtilis* (Gram-positive) and *Escherichia coli* (Gram-negative). Each organism was tested against undiluted aqueous seed extract, unpurified Ag mixture (1:9), unpurified Cu mixture (1:9), streptomycin positive control, distilled water, and ethanol. Inhibition zone diameters were estimated photographically from single plates (mm), and the Relative Activity Index (%) was calculated as ZOI(sample) / ZOI(streptomycin) × 100.

### 2.2 UV-Vis and FTIR Signal Processing and Exploratory Tauc Analysis

Instrument UV-Vis files (200–900 nm, 0.2 nm step, n = 3501 points) and Shimadzu LabSolutions aqueous FTIR exports (399.26–4000.36 cm⁻¹, n = 1867 points) were read directly in Python. Extract-subtracted UV-Vis difference spectra were obtained as ΔA = A(mixture) − A(extract).

Across the copper visible band (380–465 nm), a linear baseline anchored at 360 and 480 nm was subtracted prior to measuring full width at half maximum (FWHM) and fitting a two-Gaussian sum by nonlinear least squares. Overlapping components were checked against Savitzky-Golay second derivatives (window 15, polynomial order 3). To inspect the absorption edge diagnostically rather than assume a crystalline semiconductor phase (Makula et al., 2018; Zhong et al., 2023), an exploratory direct allowed Tauc plot of (A<sub>corr</sub> · hν)² against photon energy hν (eV; hν = 1239.84193 / λ) was fitted linearly from 435 to 439 nm. Transmittance (%T) in FTIR was converted to absorbance via A = −log₁₀(%T / 100), and water contribution was reduced by taking ΔA = A(Cu) − A(Ag), smoothed over 1800–900 cm⁻¹ with a Savitzky-Golay filter (window 11, order 3).

### 2.3 PubChem Curation, RDKit Partitioning, and Structural Alert Analysis

A literature-based panel of *S. anacardium* seed and nut constituents, plus streptomycin as a positive control comparator, was queried live against the PubChem REST API. Each retained molecule required an unambiguous single-component record with a verified CID and canonical SMILES; mixtures and salt strings were excluded. Five historical biflavonoid names (jeediflavanone, semecarpuflavanone, galluflavanone, semecarpetin, and nallaflavanone) returned HTTP 404 responses on name lookup and were left out rather than drawn without verification.

Molecular weight (MW), calculated lipophilicity (cLogP), topological polar surface area (TPSA), hydrogen-bond donors and acceptors (HBD, HBA), rotatable bonds (RotBonds), quantitative estimate of drug-likeness (QED), and Delaney ESOL solubility (ESOL log S = 0.16 − 0.63 × cLogP − 0.0062 × MW + 0.066 × RotBonds − 0.74 × AP) (Delaney, 2004) were calculated in RDKit 2026.09.3. Three-dimensional PCA globularity was derived from ETKDGv3 conformers minimized with MMFF94 to approximate Gram-negative accumulation heuristics adapted from eNTRy rules (Richter et al., 2017): ionizable or polar proxy (TPSA ≥ 90 Å² or ionizable motif), RotBonds ≤ 5, and PCA globularity ≤ 0.25. RDKit alert catalogs flagged PAINS (Baell and Holloway, 2010) and Brenk (Brenk et al., 2008) substructures. Canonical Cu(II) chelation sites (ortho-dihydroxy catechol or galloyl pairs, flavonol 3-hydroxy-4-keto, and flavonoid 5-hydroxy-4-keto motifs) (van Acker et al., 1996) were counted topologically, keeping anacardic acid salicylate motifs separate. Plant compounds were grouped into Aqueous-Extractable (ESOL log S ≥ −3.5 and cLogP ≤ 2.5), Lipid-Trapped (ESOL log S < −5.0 or cLogP > 4.5), or Borderline classes.

### 2.4 Molecular Docking Against 4KFG and 3OIG

Two high-resolution bacterial crystal structures (≤ 2.2 Å) bound to non-covalent inhibitors were downloaded from the RCSB Protein Data Bank: *E. coli* DNA Gyrase B ATPase domain (4KFG, 1.60 Å, chain A, native ligand DOO) (Tari et al., 2013; Bensen et al., 2014) and *B. subtilis* Enoyl-ACP Reductase I, FabI (3OIG, 1.25 Å, chain A, native ligand IMJ with retained NAD cofactor) (Kim et al., 2011). Waters, alternate conformers, and native inhibitors were stripped, and rigid receptors were prepared at pH 7.4 using OpenBabel 3.1.1. Two alternative *E. coli* GyrB structures tested earlier (4DUH, 1.50 Å, ligand RLI; 6F86, 1.90 Å, ligand CWW) failed Mode 1 redocking and were dropped.

Native inhibitors and 16 screening ligands (nine Aqueous-Extractable, three Borderline, streptomycin, and three PubChem-verified carbohydrate decoys matching detected reducing sugars: D-glucose CID 5793, myo-inositol CID 892, and sucrose CID 5988) were built from canonical SMILES with ETKDGv3 and MMFF94, then converted via Meeko 0.9.0. Grid boxes centered on crystal ligand centroids measured 24 × 24 × 24 Å for 4KFG (29.71, 18.85, −5.23) and 26 × 24 × 24 Å for 3OIG (17.50, −54.33, 95.87). AutoDock Vina 1.2.5 (Trott and Olson, 2010; Eberhardt et al., 2021) ran with exhaustiveness 16 for redocking and 12 for screening (9 poses, seed 42). Screening began only after symmetry-corrected, in-place Mode 1 heavy-atom RMSD fell below 2.0 Å (Flachsenberg et al., 2024). Ligand efficiency was computed as LE = −ΔG / N<sub>heavy</sub>, where N<sub>heavy</sub> is the heavy-atom count (Hopkins et al., 2004). Given empirical scoring uncertainty near 0.5–1.0 kcal/mol, ligands within < 0.5 kcal/mol of the top *S. anacardium* hit were labeled Within noise (< 0.5), 0.5–1.0 kcal/mol as Marginal (0.5–1.0), and ≥ 1.0 kcal/mol as Resolved (≥ 1.0).

---

## 3. Results

### 3.1 Qualitative Phytochemistry and Visual Reaction Response

Figure 1 records seed grinding, aqueous extraction at 60–70 °C, metal precursor bottles, the 1:9 dilution control, and color changes within 5 min of mixing. The Ag mixture turned dark brown and the Cu mixture turned reddish brown relative to the pale brown extract control, showing rapid reactivity without distinguishing ion reduction from coordination. Five of eight qualitative tests returned positive (flavonoids, steroids, terpenoids, reducing sugars, and glycosides), while saponins, phenolics and tannins, and alkaloids tested negative (Table 1, Figure 2). Relative to the published aqueous leaf extract (Mohanta et al., 2020), five classes inverted: saponins, phenolics and tannins, and alkaloids were absent in seed water, whereas steroids and reducing sugars appeared positive.

![Figure 1](figures/Fig0_WetLab_Workflow.png)

*Figure 1. Experimental workflow for Semecarpus anacardium aqueous extraction and room-temperature metal salt reactions: (A) shade-dried seed powder, (B) aqueous extraction (10 g / 100 mL, 60–70 °C, 30 min) and filtration, (C) 1 mM AgNO₃ and 1 mM CuSO₄·5H₂O precursor bottles, (D) 1:9 extract to distilled water dilution control, and (E) unoptimized 1:9 Ag (left) and Cu (right) mixtures photographed within 5 min of mixing.*

**Table 1. Qualitative phytochemical screening of aqueous *S. anacardium* seed extract compared with the published aqueous leaf benchmark (Mohanta et al., 2020).**

| Phytochemical Class | Seed Extract | Observation | Leaf Benchmark | Comparison | Mechanistic Role |
|---|---|---|---|---|---|
| Flavonoids | Positive | Red | Positive (reported) | Present in both | Plausible reducing or chelating agent |
| Saponins | Negative | No colour | Positive | Inverted (absent in seed) | Not extracted or below detection |
| Steroids | Positive | Reddish brown | Negative | Inverted (present in seed) | Seed lipid or sterol fraction |
| Terpenoids | Positive | Reddish brown | Not emphasized | Present in seed | Plausible capping or bioactive class |
| Phenolics and tannins | Negative | No colour | Positive | Inverted (absent in aqueous seed) | Oil-associated, poorly water-soluble |
| Reducing sugars | Positive | Green | Negative | Inverted (present in seed) | Plausible mild reducing agent |
| Alkaloids | Negative | No colour | Positive | Inverted (absent in seed) | Absent or below test threshold |
| Glycosides | Positive | Brown ring | Not emphasized | Present in seed | Polar bioactive or capping class |

![Figure 2](figures/Fig4_Phytochemical_Screening_Matrix.png)

*Figure 2. Qualitative phytochemical comparison between the aqueous S. anacardium seed extract and the published aqueous leaf extract (Mohanta et al., 2020): (A) assay matrix (green = positive, red dashed = negative, gray dotted = not reported) and (B) class counts (five detected, three not detected, and five inverted relative to leaf).*

### 3.2 UV-Vis Deconvolution, Exploratory Tauc Fit, and Aqueous FTIR

Spectral measurements taken directly from the instrument files are summarized in Table 2. Raw UV-Vis traces (Figure 3A) showed a single broad UV maximum at 288.0 nm (A = 0.2083) in the aqueous seed extract. The 1:9 Ag mixture tracked the same curve at 287.8 nm (A = 0.2502) with a flat vertical offset across the 400–450 nm Ag SPR window (mean ΔA = +0.0438, SD = 0.0004; Figure 3B) and no discrete SPR peak.

The 1:9 Cu mixture behaved very differently, developing new absorption features at 269.6 nm (A = 0.4777, ΔA = +0.3384), 289.2 nm (A = 0.4215, ΔA = +0.2138), and a sharp asymmetric band at 432.6 nm (A = 0.8646, ΔA = +0.6724; baseline-corrected A = 0.4620, FWHM = 30.83 nm). Two-Gaussian deconvolution (Figure 4A) resolved a broad shoulder at 421.95 nm (amplitude 0.3609, FWHM = 32.27 nm) and a narrower primary band at 434.35 nm (amplitude 0.2057, FWHM = 10.98 nm; R² = 0.99714), aligning with Savitzky-Golay second-derivative minima at 417.8 and 433.8 nm. The exploratory direct allowed Tauc fit between 435 and 439 nm (Figure 4B) produced an apparent optical edge at E<sub>g</sub> = 2.805 eV (R² = 0.99961). A weak shoulder at 545.8 nm (A = 0.4172) sat on a ~0.40 AU baseline, without a distinct metallic Cu⁰ SPR peak between 550 and 600 nm.

Raw aqueous FTIR curves (Figure 5A) overlapped almost point for point across water-rich regions: O-H stretching at 3325.28 cm⁻¹ (Ag, 49.51 %T) and 3323.35 cm⁻¹ (Cu, 48.95 %T), weak combination bands at 2110.12 and 2112.05 cm⁻¹, H-O-H bending overlapping C=O or aromatic C=C at 1635.64 cm⁻¹ (Ag 71.26 %T, Cu 70.76 %T), and a shared peak at 1386.82 cm⁻¹ (Ag 91.30 %T, Cu 90.31 %T). Taking A(Cu) − A(Ag) (Figure 5B) uncovered two copper-only bands: 1259.52 cm⁻¹ (ΔA = +0.0037, phenolic or flavonoid C-O stretch) and 1143.79 cm⁻¹ (ΔA = +0.0046, C-O-C stretch overlapping possible SO₄²⁻ from unwashed CuSO₄). Near-cutoff signals below 500 cm⁻¹ (480.28 cm⁻¹ in Ag; 468.70 cm⁻¹ in Cu) sit close to the 400 cm⁻¹ detector limit and were excluded from structural assignment.

**Table 2. Quantitative UV-Vis deconvolution, optical edge, and aqueous FTIR metrics derived from raw instrument spectra.**

| Modality / Sample | Spectral Feature | Position | Raw Value | ΔA | Notes / Fit Metrics |
|---|---|---|---|---|---|
| UV-Vis: Extract | 250–300 nm UV band | 288.0 nm | 0.2083 AU | 0.0000 | Conjugated organics |
| UV-Vis: Ag (1:9) | 250–300 nm UV band | 287.8 nm | 0.2502 AU | +0.0421 | Flat offset vs. extract |
| UV-Vis: Ag (1:9) | 400–450 nm window | Mean | 0.2360 AU | +0.0438 | SD = 0.0004; no SPR peak |
| UV-Vis: Cu (1:9) | 265–275 nm UV band | 269.6 nm | 0.4777 AU | +0.3384 | New Cu–extract band |
| UV-Vis: Cu (1:9) | 400–450 nm main band | 432.6 nm | 0.8646 AU | +0.6724 | FWHM 30.83 nm; corrected A = 0.4620 |
| UV-Vis: 2-Gaussian | Comp. 1 / Comp. 2 | 421.95 / 434.35 nm | 0.3609 / 0.2057 | N/A | FWHM 32.27 / 10.98 nm; R² = 0.99714 |
| UV-Vis: Tauc fit | Direct allowed edge | 2.805 eV | 435–439 nm | N/A | R² = 0.99961 (exploratory) |
| UV-Vis: Cu (1:9) | 535–560 nm weak band | 545.8 nm | 0.4172 AU | +0.2387 | No distinct Cu⁰ SPR |
| FTIR: Ag / Cu | O-H stretch (water) | 3325.28 / 3323.35 cm⁻¹ | 49.51 / 48.95 %T | +0.0050 | Water matrix dominated |
| FTIR: Ag / Cu | H-O-H / C=O overlap | 1635.64 / 1635.64 cm⁻¹ | 71.26 / 70.76 %T | +0.0030 | Water masks capping signals |
| FTIR: Ag / Cu | C-H / C-N, NO₃⁻ (possible) | 1386.82 / 1386.82 cm⁻¹ | 91.30 / 90.31 %T | +0.0047 | Shared matrix band |
| FTIR: Cu only | C-O stretch | 1259.52 cm⁻¹ | 90.72 %T (Cu) | +0.0037 | Isolated by A(Cu) − A(Ag) |
| FTIR: Cu only | C-O-C / SO₄²⁻ overlap | 1143.79 cm⁻¹ | 90.52 %T (Cu) | +0.0046 | Residual sulfate possible |

![Figure 3](figures/Fig1_UVVis_Overlay_and_Difference.png)

*Figure 3. UV-Vis spectra (250–800 nm) of the aqueous seed extract and 1:9 metal mixtures: (A) raw absorbance curves for the Cu mixture (green), Ag mixture (blue dashed), and extract (slate dotted) across the shaded 380–500 nm window; (B) extract-subtracted difference spectra (ΔA) contrasting the 432.6 nm Cu band with the flat +0.0438 AU Ag offset inside the 400–450 nm SPR window.*

![Figure 4](figures/Fig2_Cu_Deconvolution_and_Tauc.png)

*Figure 4. Optical modeling of the baseline-corrected Cu reaction band: (A) two-Gaussian deconvolution separating Component 1 (421.95 nm, orange) and Component 2 (434.35 nm, red) beneath the observed curve (green) and sum fit (dashed black, R² = 0.99714); (B) exploratory direct allowed Tauc plot showing the linear 435–439 nm edge fit (red dashed, E<sub>g</sub> = 2.805 eV, R² = 0.99961).*

![Figure 5](figures/Fig3_FTIR_Overlay_and_Difference.png)

*Figure 5. Aqueous FTIR spectra of unwashed 1:9 mixtures: (A) full overlay (4000–399 cm⁻¹) for Ag (blue) and Cu (green dashed), dominated by water O-H and H-O-H bands; (B) differential fingerprint region (1800–900 cm⁻¹) showing raw noise (slate) and Savitzky-Golay smoothed ΔA = A(Cu) − A(Ag) (green) across the 1259.5 cm⁻¹ (green band) and 1143.8 cm⁻¹ (orange band) features.*

### 3.3 Antibacterial Agar Well Diffusion

On Mueller-Hinton agar (Figure 6), undiluted aqueous seed extract produced clear inhibition zones against both test organisms: 25.0 mm on *B. subtilis* (92.6% relative to streptomycin at 27.0 mm) and 29.0 mm on *E. coli* (193.3% relative to streptomycin at 15.0 mm; Gram-negative to Gram-positive ratio 1.16). Unpurified 1:9 Ag and Cu mixtures showed 0.0 mm zones, matching the distilled water and ethanol negative controls (0.0 mm). Negative controls remained free of contamination, and measurable diffusion activity disappeared upon ten-fold dilution.

![Figure 6](figures/Fig5_Antibacterial_Plates_and_ZOI.png)

*Figure 6. Agar well diffusion results on Mueller-Hinton agar (37 °C, 24 h): normalized circular color plates for (A) B. subtilis test wells, (B) B. subtilis controls, (C) E. coli test wells (rotated upright), and (D) E. coli controls; (E) inhibition zone diameters comparing B. subtilis (blue) and E. coli (green); (F) Relative Activity Index (%) of the aqueous seed extract benchmarked to streptomycin (100% red dashed line).*

### 3.4 PubChem Curation, Solubility Partitioning, and Safety Alerts

All 24 single-component *S. anacardium* constituents and streptomycin resolved cleanly from PubChem. Partitioning by predicted solubility and lipophilicity (Table 3, Figure 7A) separated the plant library into three groups:

- **Aqueous-Extractable (n = 9):** gallic acid, protocatechuic acid, ellagic acid, rutin, isoquercetin, catechin, taxifolin, quercetin, and butein (mean cLogP = 0.84, range −1.69 to 2.41; mean ESOL log S = −2.63, range −3.44 to −1.51; mean QED = 0.378).
- **Borderline (n = 3):** kaempferol, luteolin, and naringenin (mean cLogP = 2.36, range 2.28 to 2.51; mean ESOL log S = −3.53, range −3.55 to −3.49; mean QED = 0.600).
- **Lipid-Trapped (n = 12):** tetrahydroamentoflavone, amentoflavone, beta-sitosterol, stigmasterol, bhilawanol A (C15:1), bhilawanol B (C15:2), 3-pentadecylcatechol (C15:0), urushiol IV (C15:3), anacardic acid (C15:0, C15:1, C15:3), and cardanol (C15:3) (mean cLogP = 6.43, range 5.00 to 8.02; mean ESOL log S = −5.77, range −7.07 to −5.07; mean QED = 0.304).

Cu(II) chelation sites clustered heavily in the polar fractions (Figure 7B). Every Aqueous-Extractable molecule (mean 1.89 sites per compound, led by quercetin and taxifolin with three each) and every Borderline molecule (mean 1.67) carried ≥1 canonical chelation motif, compared with 50% of Lipid-Trapped compounds (mean 0.67). Brenk alerts showed the reverse trend, peaking in the Lipid-Trapped fraction (mean 1.75, driven by vesicants: bhilawanol A = 3, bhilawanol B = 3, urushiol IV = 4, 3-pentadecylcatechol = 2) versus Aqueous-Extractable (1.33) and Borderline (0.33). Catechol rings also triggered PAINS alerts across the Aqueous-Extractable fraction (mean 1.00 vs. 0.33 Borderline and 0.33 Lipid-Trapped), reflecting catechol redox reactivity.

**Table 3. Aqueous partitioning, Cu(II) chelation motifs, and structural alerts across 24 verified *S. anacardium* constituents (excluding streptomycin) plus representative compounds.**

| Fraction / Representative | n or CID | cLogP | ESOL log S | Cu Motifs | PAINS | Brenk | QED |
|---|---|---|---|---|---|---|---|
| **Aqueous-Extractable (mean)** | **n = 9** | **0.84** | **−2.63** | **1.89** | **1.00** | **1.33** | **0.378** |
| **Borderline (mean)** | **n = 3** | **2.36** | **−3.53** | **1.67** | **0.33** | **0.33** | **0.600** |
| **Lipid-Trapped (mean)** | **n = 12** | **6.43** | **−5.77** | **0.67** | **0.33** | **1.75** | **0.304** |
| Quercetin (Aqueous) | CID 5280343 | 1.99 | −3.44 | 3 | 1 | 1 | 0.434 |
| Ellagic acid (Aqueous) | CID 5281855 | 1.31 | −3.08 | 2 | 1 | 3 | 0.216 |
| Rutin (Aqueous) | CID 5280805 | −1.69 | −2.44 | 2 | 1 | 1 | 0.140 |
| Luteolin (Borderline) | CID 5280445 | 2.28 | −3.55 | 2 | 1 | 1 | 0.511 |
| Kaempferol (Borderline) | CID 5280863 | 2.28 | −3.55 | 2 | 0 | 0 | 0.546 |
| Tetrahydroamentoflavone (Lipid) | CID 91884783 | 5.00 | −6.60 | 2 | 0 | 0 | 0.207 |
| Bhilawanol A C15:1 (Lipid) | CID 5478167 | 6.51 | −5.25 | 1 | 1 | 3 | 0.247 |
| Urushiol IV C15:3 (Lipid) | CID 71587307 | 6.06 | −5.07 | 1 | 1 | 4 | 0.225 |
| Anacardic acid C15:0 (Lipid) | CID 167551 | 6.72 | −5.42 | 0 (Sal = 1) | 0 | 1 | 0.346 |
| Streptomycin (+ve control) | CID 19649 | −8.16 | 2.29 | 0 | 0 | 3 | 0.068 |

*Note: Quantitative estimate of drug-likeness (QED) and physicochemical descriptors were calculated in RDKit from verified PubChem structures. Sal = 1 denotes a salicylate chelation motif tracked separately from the three flavonoid and catechol motifs.*

![Figure 7](figures/Fig6_Aqueous_Partitioning_and_Safety.png)

*Figure 7. In-silico aqueous partitioning and alert summary: (A) ESOL log S versus RDKit cLogP across 24 verified S. anacardium constituents and streptomycin (orange star), showing Aqueous-Extractable (green circles), Borderline (blue triangles), and Lipid-Trapped (red squares) groups; (B) mean Cu(II) chelation motifs (green), PAINS alerts (blue), and Brenk alerts (orange) per fraction.*

### 3.5 Molecular Docking Against 4KFG and 3OIG

Both bacterial targets satisfied unbiased Mode 1 redocking validation (< 2.0 Å in-place symmetry-corrected heavy-atom RMSD):
- **4KFG (*E. coli* DNA Gyrase B, 1.60 Å, native ligand DOO):** Mode 1 affinity = −9.51 kcal/mol, RMSD = 1.220 Å (best of 9 modes).
- **3OIG (*B. subtilis* FabI, 1.25 Å, native ligand IMJ with NAD):** Mode 1 affinity = −11.20 kcal/mol, RMSD = 0.437 Å (best of 9 modes).

Across the 16 docked ligands (Table 4, Figure 8A), polycyclic polyphenols consistently outscored the three carbohydrate negative decoys (D-glucose, myo-inositol, and sucrose: −4.92 to −6.33 kcal/mol). On *E. coli* GyrB (4KFG), top *S. anacardium* scorers were rutin (−9.16 kcal/mol, LE = 0.213), luteolin (−8.35 kcal/mol, LE = 0.398; 0.81 kcal/mol gap), ellagic acid (−8.31 kcal/mol, LE = 0.378; 0.85 kcal/mol gap), and quercetin (−8.00 kcal/mol, LE = 0.363). On *B. subtilis* FabI (3OIG), ellagic acid (−9.42 kcal/mol, LE = 0.428), rutin (−9.25 kcal/mol, LE = 0.215; Δ = 0.17 kcal/mol), and isoquercetin (−8.94 kcal/mol, LE = 0.271; Δ = 0.48 kcal/mol) fell inside Vina's < 0.5 kcal/mol noise band, followed closely by naringenin (−8.89 kcal/mol, LE = 0.444), taxifolin (−8.84 kcal/mol, LE = 0.402), and luteolin (−8.82 kcal/mol, LE = 0.420).

Plotted against the eNTRy polar proxy (Figure 8B), compact planar polyphenols (ellagic acid, luteolin, quercetin, kaempferol, taxifolin, catechin, and butein) satisfied all three criteria (3/3: TPSA ≥ 90 Å² or ionizable, RotBonds ≤ 5, PCA globularity ≤ 0.25), whereas bulkier glycosides scored 1/3 (rutin) or 2/3 (isoquercetin). Almost every polyphenol bound 0.2 to 1.5 kcal/mol more tightly to *B. subtilis* FabI than to *E. coli* GyrB, opposite to the higher relative extract ZOI observed against *E. coli* (29.0 mm, 193.3% vs. streptomycin) compared with *B. subtilis* (25.0 mm, 92.6%).

**Table 4. AutoDock Vina binding affinities (kcal/mol), ligand efficiency (LE), and score difference flags on *E. coli* GyrB (4KFG) and *B. subtilis* FabI (3OIG).**

| Compound | Role | GyrB 4KFG (kcal/mol) | 4KFG LE | 4KFG Flag | FabI 3OIG (kcal/mol) | 3OIG LE | 3OIG Flag | eNTRy Proxy |
|---|---|---|---|---|---|---|---|---|
| **DOO** (native) | Native inhibitor | **−9.51** | 0.297 | RMSD 1.220 Å | N/A | N/A | N/A | N/A |
| **IMJ** (native) | Native inhibitor | N/A | N/A | N/A | **−11.20** | 0.386 | RMSD 0.437 Å | N/A |
| Ellagic acid | Aqueous-Extractable | −8.31 | 0.378 | Marginal (0.5–1.0) | −9.42 | 0.428 | Within noise (< 0.5) | 3/3 |
| Rutin | Aqueous-Extractable | −9.16 | 0.213 | Within noise (< 0.5) | −9.25 | 0.215 | Within noise (< 0.5) | 1/3 |
| Luteolin | Borderline | −8.35 | 0.398 | Marginal (0.5–1.0) | −8.82 | 0.420 | Marginal (0.5–1.0) | 3/3 |
| Isoquercetin | Aqueous-Extractable | −7.43 | 0.225 | Resolved (≥ 1.0) | −8.94 | 0.271 | Within noise (< 0.5) | 2/3 |
| Taxifolin | Aqueous-Extractable | −7.79 | 0.354 | Resolved (≥ 1.0) | −8.84 | 0.402 | Marginal (0.5–1.0) | 3/3 |
| Naringenin | Borderline | −7.62 | 0.381 | Resolved (≥ 1.0) | −8.89 | 0.444 | Marginal (0.5–1.0) | 2/3 |
| Catechin | Aqueous-Extractable | −7.87 | 0.375 | Resolved (≥ 1.0) | −8.35 | 0.398 | Resolved (≥ 1.0) | 3/3 |
| Quercetin | Aqueous-Extractable | −8.00 | 0.363 | Resolved (≥ 1.0) | −8.22 | 0.374 | Resolved (≥ 1.0) | 3/3 |
| Butein | Aqueous-Extractable | −7.86 | 0.393 | Resolved (≥ 1.0) | −8.22 | 0.411 | Resolved (≥ 1.0) | 3/3 |
| Kaempferol | Borderline | −7.64 | 0.364 | Resolved (≥ 1.0) | −8.27 | 0.394 | Resolved (≥ 1.0) | 3/3 |
| Gallic acid | Aqueous-Extractable | −5.94 | 0.495 | Resolved (≥ 1.0) | −5.85 | 0.488 | Resolved (≥ 1.0) | 3/3 |
| Protocatechuic acid | Aqueous-Extractable | −5.84 | 0.531 | Resolved (≥ 1.0) | −5.88 | 0.534 | Resolved (≥ 1.0) | 3/3 |
| Streptomycin | Off-target comparator | −6.96 | 0.174 | Resolved (≥ 1.0) | −6.66 | 0.166 | Resolved (≥ 1.0) | 1/3 |
| Sucrose | Negative decoy | −6.13 | 0.266 | Resolved (≥ 1.0) | −6.33 | 0.275 | Resolved (≥ 1.0) | 2/3 |
| myo-Inositol | Negative decoy | −5.75 | 0.479 | Resolved (≥ 1.0) | −4.93 | 0.411 | Resolved (≥ 1.0) | 3/3 |
| D-Glucose | Negative decoy | −5.67 | 0.472 | Resolved (≥ 1.0) | −4.92 | 0.410 | Resolved (≥ 1.0) | 3/3 |

*Note: Streptomycin targets the 30S ribosomal subunit (Carter et al., 2000) and is included as a wet-lab comparator rather than a native GyrB or FabI inhibitor.*

![Figure 8](figures/Fig7_Docking_and_Selectivity.png)

*Figure 8. Molecular docking and antibacterial selectivity summary: (A) AutoDock Vina affinities on E. coli GyrB (4KFG, blue) and B. subtilis FabI (3OIG, green), with the ±0.5 kcal/mol noise band shaded around rutin (−9.16 kcal/mol); (B) target affinity difference (4KFG minus 3OIG) plotted against the Gram-negative eNTRy polar proxy, with an inset comparing experimental inhibition zones.*

---

## 4. Discussion

### 4.1 Solubility Partitioning and Vesicant Exclusion

*Semecarpus anacardium* nuts are famous for phenolics and irritating alkylcatechols, yet our aqueous seed extract gave a negative qualitative phenolic and tannin test. Physicochemical partitioning makes sense of that contrast. All nine Aqueous-Extractable molecules (mean cLogP = 0.84, ESOL log S = −2.63) are polar phenolic acids, flavan-3-ols, flavonols, dihydroflavonols, chalcones, or flavonoid glycosides able to dissolve in water at 60–70 °C. The 12 Lipid-Trapped compounds (mean cLogP = 6.43, ESOL log S = −5.77) stay virtually insoluble, keeping marking nut vesicants such as bhilawanol A, bhilawanol B, 3-pentadecylcatechol, and urushiol IV (cLogP 6.06–6.73; Brenk alerts 2–4), as well as anacardic acids, cardanol, phytosterols, and bulky biflavonoids, out of the aqueous layer. Water extraction thus diverges from reported leaf extracts (Mohanta et al., 2020) while leaving dermatotoxic alkylcatechols behind (Sundaram et al., 2018; Yoo and Carius, 2019).

### 4.2 Cu(II) Coordination versus Absence of Silver Nanoparticles

Heated, pH-adjusted *S. anacardium* leaf preparations consistently show AgNP SPR bands between 420 and 446 nm (Raju et al., 2013; Mohanta et al., 2020; Pagolu et al., 2024). Our unheated, unadjusted 1:9 Ag mixture gave only a flat +0.0438 AU baseline shift without an SPR peak. Rapid darkening within 5 min does not establish AgNP formation, matching earlier cautions regarding visual color checks in green synthesis (Mousavi et al., 2018).

The copper system behaved quite differently. Every Aqueous-Extractable compound carries ≥1 canonical Cu(II) chelation site (mean 1.89 motifs per molecule, led by quercetin and taxifolin with three each). That matches both the sharp 432.6 nm band (FWHM = 30.83 nm; Gaussian components at 421.95 and 434.35 nm) and the differential FTIR peaks at 1259.52 and 1143.79 cm⁻¹. The exploratory direct allowed Tauc fit from 435 to 439 nm placed an apparent optical edge at 2.805 eV (R² = 0.99961). Treated strictly as a diagnostic check rather than proof of a bulk semiconductor phase (Makula et al., 2018; Zhong et al., 2023), 2.805 eV sits far above bulk Cu₂O (~2.1–2.2 eV) (Mahmoud et al., 2021) and lines up closely with Cu(II) flavonoid LMCT transitions (~2.8–3.0 eV, near 415–445 nm) (van Acker et al., 1996; Bukhari et al., 2009) or ultrasmall oxide clusters. Together with the absence of a metallic Cu⁰ SPR peak (550–600 nm) and likely SO₄²⁻ overlap at 1143.79 cm⁻¹ (Max and Chapados, 2009), the spectra point to a Cu(II) polyphenol complex or nascent oxide species rather than metallic copper nanoparticles.

### 4.3 Loss of Inhibition in Diluted Metal Mixtures

Undiluted seed extract inhibited both *B. subtilis* (25.0 mm) and *E. coli* (29.0 mm), fitting known antibacterial activity of flavonoids and polyphenols via membrane disruption and enzyme inhibition (Cushnie and Lamb, 2005). Both 1:9 mixtures gave 0.0 mm zones. Two simple reasons likely explain that drop: ten-fold dilution left only 10% (v/v) extract in each well, and any unconfirmed silver species or unpurified copper complex fell below agar-diffusion detection thresholds. Note also that the 193.3% relative potency against *E. coli* reflects a smaller streptomycin zone on *E. coli* (15.0 mm) than on *B. subtilis* (27.0 mm), not stronger clinical efficacy than purified antibiotics.

### 4.4 Interpreting Docking Scores, Ligand Efficiency, and Interference Alerts

Rigid docking validated on 4KFG (Mode 1 RMSD = 1.220 Å) and 3OIG (Mode 1 RMSD = 0.437 Å) gives defensible binding hypotheses when read beside proper controls (Flachsenberg et al., 2024). The co-crystallized native inhibitors (DOO on 4KFG: −9.51 kcal/mol; IMJ on 3OIG: −11.20 kcal/mol) serve as the true target controls and outscore every plant molecule tested. Streptomycin (−6.96 kcal/mol on 4KFG; −6.66 kcal/mol on 3OIG) acts on the bacterial 30S ribosome (Carter et al., 2000), which explains its weaker scores inside ATPase and enoyl-ACP reductase pockets.

Dividing binding energy by heavy-atom count corrects for molecular size bias (Hopkins et al., 2004). Rutin scores lowest numerically on 4KFG (−9.16 kcal/mol), yet its 43 heavy atoms produce weak ligand efficiency (LE = 0.213) and a low eNTRy proxy (1/3). Smaller planar polyphenols perform much more cleanly: luteolin (LE = 0.398 on 4KFG, 0.420 on 3OIG), ellagic acid (0.378 and 0.428), and naringenin (0.381 and 0.444) beat the three carbohydrate decoys (−4.92 to −6.33 kcal/mol) by roughly 2 to 4.5 kcal/mol. On 3OIG, ellagic acid (−9.42), rutin (−9.25), and isoquercetin (−8.94) cluster within the < 0.5 kcal/mol noise band and cannot be separated reliably from static scores alone. Readers should also weigh assay-interference risk: the Aqueous-Extractable fraction averages 1.00 PAINS alert per compound due to redox-active catechol rings (Baell and Holloway, 2010; Baell, 2016). The slight predicted FabI preference does not mirror the wider *E. coli* zone measured in agar, showing that single-target docking ignores outer-membrane uptake, efflux, synergy among extract components, and uncharacterized constituents.

---

## 5. Limitations

1. **Unoptimized synthesis and missing solid-state characterization:** Metal salt reactions were performed once at room temperature without pH control, heating, centrifugation, or washing. Separating a Cu(II) flavonoid complex from Cu₂O or CuO requires XRD, XPS, TEM with SAED, and SEM-EDX, while compound-level verification in the extract requires LC-MS/MS or HPLC against authentic standards.
2. **Aqueous FTIR baseline:** Spectra were acquired on unwashed liquid mixtures without an extract-only aqueous FTIR reference or dried pellets, so water bending (~1636 cm⁻¹) and residual SO₄²⁻ (~1144 cm⁻¹) prevent unambiguous assignment of capping interactions.
3. **Single-plate antibacterial estimates:** Zone diameters come from single agar plates photographed without biological replicates, standard deviations, broth microdilution MIC or MBC measurements, or a matched 10% (1:9) extract-only dilution control.
4. **Omitted literature biflavonoids:** Five classic *S. anacardium* biflavonoids (jeediflavanone, semecarpuflavanone, galluflavanone, semecarpetin, and nallaflavanone) returned HTTP 404 responses on PubChem name lookup and were excluded rather than guessed.
5. **Docking approximations:** AutoDock Vina treats receptors rigidly with an empirical scoring function (~0.5–1.0 kcal/mol uncertainty) and omits explicit water, Cu(II)-mediated bridging, molecular dynamics equilibration, and free-energy refinement. Two *E. coli* GyrB crystal structures (4DUH and 6F86) failed Mode 1 redocking and were excluded.

---

## 6. Data and Code Availability

All raw UV-Vis and FTIR instrument exports, laboratory and agar plate photographs, curated JSON datasets, prepared receptor and ligand structures, all seven tabular result files, full-color and archived grayscale figures, Python analysis scripts, and the supplementary Excel workbook are archived online in the study repository.

Repository: https://github.com/sargunbatraaa/Semecarpus.research

---

## References

- Arimboor R, Rangan M, Aravind SG, Arumughan C. Tetrahydroamentoflavone (THA) from Semecarpus anacardium as a potent inhibitor of xanthine oxidase. *J. Ethnopharmacol*. 2011;133:1117-20. doi:10.1016/j.jep.2010.10.027. PMID:20965242.
- Baell JB, Holloway GA. New Substructure Filters for Removal of Pan Assay Interference Compounds (PAINS) from Screening Libraries and for Their Exclusion in Bioassays. *J. Med. Chem*. 2010;53:2719-2740. doi:10.1021/jm901137j. PMID:20131845.
- Baell JB. Feeling Nature's PAINS: Natural Products, Natural Product Drugs, and Pan Assay Interference Compounds (PAINS). *J. Nat. Prod*. 2016;79:616-628. doi:10.1021/acs.jnatprod.5b00947. PMID:26900761.
- Bensen D, Akers-Rodriguez S, Lam T, Tari L. The DNA Gyrase B ATP binding domain of Escherichia coli in complex with a small molecule inhibitor. *Worldwide Protein Data Bank*. 2014. doi:10.2210/pdb4kfg/pdb.
- Brenk R, Schipani A, James D, Krasowski A, Gilbert IH, Frearson J, et al. Lessons Learnt from Assembling Screening Libraries for Drug Discovery for Neglected Diseases. *ChemMedChem*. 2008;3:435-444. doi:10.1002/cmdc.200700139. PMID:18064617.
- Bukhari SB, Memon S, Mahroof-Tahir M, Bhanger M. Synthesis, characterization and antioxidant activity copper-quercetin complex. *Spectrochim. Acta A Mol. Biomol. Spectrosc*. 2009;71:1901-1906. doi:10.1016/j.saa.2008.07.030. PMID:18783981.
- Carter AP, Clemons WM, Brodersen DE, Morgan-Warren RJ, Wimberly BT, Ramakrishnan V. Functional insights from the structure of the 30S ribosomal subunit and its interactions with antibiotics. *Nature*. 2000;407:340-348. doi:10.1038/35030019. PMID:11014183.
- Cushnie TP, Lamb AJ. Antimicrobial activity of flavonoids. *Int. J. Antimicrob. Agents*. 2005;26:343-56. doi:10.1016/j.ijantimicag.2005.09.002. PMID:16323269.
- Delaney JS. ESOL: Estimating Aqueous Solubility Directly from Molecular Structure. *J. Chem. Inf. Comput. Sci*. 2004;44:1000-1005. doi:10.1021/ci034243x. PMID:15154768.
- Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. *J. Chem. Inf. Model*. 2021;61:3891-3898. doi:10.1021/acs.jcim.1c00203. PMID:34278794.
- Flachsenberg F, Ehrt C, Gutermuth T, Rarey M. Redocking the PDB. *J. Chem. Inf. Model*. 2024;64:219-237. doi:10.1021/acs.jcim.3c01573. PMID:38108627.
- Hopkins AL, Groom CR, Alex A. Ligand efficiency: a useful metric for lead selection. *Drug Discov. Today*. 2004;9:430-431. doi:10.1016/S1359-6446(04)03069-7. PMID:15109945.
- Kim KH, Ha BH, Kim SJ, Hong SK, Hwang KY, Kim EE. Crystal structures of Enoyl-ACP reductases I (FabI) and III (FabL) from B. subtilis. *J. Mol. Biol*. 2011;406:403-15. doi:10.1016/j.jmb.2010.12.003. PMID:21185310.
- Lavudi K, Kokkanti RR, Patnaik S, Penchalaneni J. Chemotherapeutic Potential of AgNP Orchestrated Semecarpus anacardium Nut Extracts Against Ovarian Cancer Cell Line, PA-1. *Eur. J. Med. Health Res*. 2024;2:51-62. doi:10.59324/ejmhr.2024.2(2).05.
- Mahmoud AED, Al-Qahtani KM, Alflaij SO, Al-Qahtani SF, Alsamhan FA. Green copper oxide nanoparticles for lead, nickel, and cadmium removal from contaminated water. *Sci. Rep*. 2021;11:12547. doi:10.1038/s41598-021-91093-7. PMID:34131155.
- Makula P, Pacia M, Macyk W. How To Correctly Determine the Band Gap Energy of Modified Semiconductor Photocatalysts Based on UV-Vis Spectra. *J. Phys. Chem. Lett*. 2018;9:6814-6817. doi:10.1021/acs.jpclett.8b02892. PMID:30990726.
- Max JJ, Chapados C. Isotope effects in liquid water by infrared spectroscopy. III. H₂O and D₂O spectra from 6000 to 0 cm⁻¹. *J. Chem. Phys*. 2009;131. doi:10.1063/1.3258646. PMID:19916610.
- Mishra AK, SLN, Jain A, Jagtap CY, Dane G, Paroha S, et al. Effectiveness of Semecarpus anacardium Linn. fruits in cancer and inflammatory diseases: A mini review. *Fitoterapia*. 2024;175:105978. doi:10.1016/j.fitote.2024.105978. PMID:38685508.
- Mohanta YK, Biswas K, Jena SK, Hashem A, Abd Allah EF, Mohanta TK. Anti-biofilm and Antibacterial Activities of Silver Nanoparticles Synthesized by the Reducing Activity of Phytoconstituents Present in the Indian Medicinal Plants. *Front. Microbiol*. 2020;11:1143. doi:10.3389/fmicb.2020.01143. PMID:32655511.
- Mousavi SM, Hashemi SA, Ghasemi Y, Atapour A, Amani AM, Savar Dashtaki A, et al. Green synthesis of silver nanoparticles toward bio and medical applications: review study. *Artif. Cells Nanomed. Biotechnol*. 2018;46:S855-S872. doi:10.1080/21691401.2018.1517769. PMID:30328732.
- Murthy S. A biflavanone from Semecarpus anacardium. *Phytochemistry*. 1983;22:2636-2638. doi:10.1016/0031-9422(83)80192-7.
- Murthy S. Jeediflavanone, a biflavonoid from Semecarpus anacardium. *Phytochemistry*. 1985;24:1065-1069. doi:10.1016/s0031-9422(00)83184-2.
- Nagabhushana KS, Umamaheshwari S, Tocoli FE, Prabhu SK, Green IR, Ramadoss CS. Inhibition of soybean and potato lipoxygenases by bhilawanols from bhilawan (Semecarpus anacardium) nut shell liquid and some synthetic salicylic acid analogues. *J. Enzyme Inhib. Med. Chem*. 2002;17:255-9. doi:10.1080/1475636021000006243. PMID:12530478.
- Nair PR, Melnick SJ, Wnuk SF, Rapp M, Escalon E, Ramachandran C. Isolation and characterization of an anticancer catechol compound from Semecarpus anacardium. *J. Ethnopharmacol*. 2009;122:450-456. doi:10.1016/j.jep.2009.02.001. PMID:19429311.
- Pagolu KR, Gaurav G, Shivanarayana C, Rao DA. Facile and Eco-Friendly Synthesis of Silver Nanoparticles using Semecarpus anacardium and their Antibacterial and Anticancer Activity. *Asian J. Chem*. 2024;36:725-730. doi:10.14233/ajchem.2024.31030.
- Raju D, Hazra S, Mehta UJ. Phytosynthesis of silver nanoparticles by Semecarpus anacardium L. leaf extract. *Mater. Lett*. 2013;102-103:5-7. doi:10.1016/j.matlet.2013.03.091.
- Richter MF, Drown BS, Riley AP, Garcia A, Shirai T, Svec RL, et al. Predictive compound accumulation rules yield a broad-spectrum antibiotic. *Nature*. 2017;545:299-304. doi:10.1038/nature22308. PMID:28489819.
- Saedtler M, Förtig N, Ohlsen K, Faber F, Masota N, Kowalick K, et al. Antibacterial Anacardic Acid Derivatives. *ACS Infect. Dis*. 2020;6:1674-1685. doi:10.1021/acsinfecdis.9b00378. PMID:32519844.
- Semalty M, Semalty A, Badola A, Joshi G, Rawat MSM. Semecarpus anacardium Linn.: A review. *Pharmacogn. Rev*. 2010;4:88. doi:10.4103/0973-7847.65328. PMID:22228947.
- Sundaram R, Karuppaiah M, Shanthi P, Sachdanandam P. Acute and sub acute studies of catechol derivatives from Semecarpus anacardium. *Toxicol. Rep*. 2018;5:231-239. doi:10.1016/j.toxrep.2018.01.004. PMID:29854594.
- Tari LW, Li X, Trzoss M, Bensen DC, Chen Z, Lam T, et al. Tricyclic GyrB/ParE (TriBE) inhibitors: a new class of broad-spectrum dual-targeting antibacterial agents. *PLoS One*. 2013;8:e84409. doi:10.1371/journal.pone.0084409. PMID:24386374.
- Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. *J. Comput. Chem*. 2010;31:455-61. doi:10.1002/jcc.21334. PMID:19499576.
- van Acker SA, van den Berg DJ, Tromp MN, Griffioen DH, van Bennekom WP, van der Vijgh WJ, et al. Structural aspects of antioxidant activity of flavonoids. *Free Radic. Biol. Med*. 1996;20:331-42. doi:10.1016/0891-5849(95)02047-0. PMID:8720903.
- Yoo MJ, Carius BM. Mango Dermatitis After Urushiol Sensitization. *Clin. Pract. Cases Emerg. Med*. 2019;3:361-363. doi:10.5811/cpcem.2019.6.43196. PMID:31763588.
- Zhong H, Pan F, Yue S, Qin C, Hadjiev V, Tian F, et al. Idealizing Tauc Plot for Accurate Bandgap Determination of Semiconductor with Ultraviolet-Visible Spectroscopy: A Case Study for Cubic Boron Arsenide. *J. Phys. Chem. Lett*. 2023;14:6702-6708. doi:10.1021/acs.jpclett.3c01416. PMID:37467492.
