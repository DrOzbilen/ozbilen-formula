Özbilen Formula — Dataset and Analysis Code
DOI (concept) License: MIT Data License: CC BY 4.0

Reproducible dataset, analysis code and figure code for the Özbilen Formula, a physiology-based intravenous (IV) iron dosing formula that incorporates body size, sex, and menstrual blood loss.

Companion repository to the manuscript:

Özbilen M. Individualised Intravenous Iron Dosing Based on Body Size, Sex, And Menstrual Blood Loss: Development And In Silico Evaluation. Submitted, 2026.

Open web-based calculator: ozbilenformula.com (investigational tool; not for routine clinical use without prospective validation)

What this repository contains
A fully reproducible pipeline from dataset generation through all tables, figures, and sensitivity analyses reported in the manuscript.

.
├── data/
│   └── Dataset (Ozbilen Formula).parquet       # 367,650-profile simulated dataset
│
├── scripts/
│   ├── Dataset generation codes (Ozbilen Formula).R      # regenerate the dataset from scratch
│   ├── Analysis and tables (Ozbilen Formula).R            # Tables 2-5, agreement analysis, coefficient decomposition
│   ├── Figures (Ozbilen Formula).R                        # Figures 1-4 and Supplementary Figure S1
│   ├── Sensitivity analysis - Table 1 trajectory (Ozbilen Formula).R   # NEW in v1.1
│   └── Sensitivity analysis - Hb target (Ozbilen Formula).R             # NEW in v1.1
│
├── CITATION.cff
├── LICENSE          # MIT (code)
├── DATA_LICENSE.md  # CC BY 4.0 (dataset)
└── README.md
Reproducing the analyses
Requirements. R ≥ 4.5.1 with packages: tidyverse, ggplot2, dplyr, reshape2, psych, officer, scales, patchwork, flextable, arrow.

Option A — use the archived dataset (fastest):

# From repo root:
source("scripts/Analysis and tables (Ozbilen Formula).R")
source("scripts/Figures (Ozbilen Formula).R")

# Sensitivity analyses:
source("scripts/Sensitivity analysis - Table 1 trajectory (Ozbilen Formula).R")
source("scripts/Sensitivity analysis - Hb target (Ozbilen Formula).R")
Option B — regenerate the dataset from scratch (deterministic; ≈1–2 minutes):

source("scripts/Dataset generation codes (Ozbilen Formula).R")
# then run the analysis / figure / sensitivity scripts as above
The dataset is a full factorial grid of anthropometric and haematological profiles (height 150–200 cm × weight 40–100 kg × haemoglobin 5.0–12.9 g/dL, by sex, filtered to BMI ≥ 17 kg/m²), producing 367,650 observations.

Citation
If you use this dataset or code, please cite both the manuscript and this repository. The repository has a persistent Zenodo archive:

Concept DOI (always points to the latest version): 10.5281/zenodo.21924412
Latest version-specific DOI: see Releases on this repository.
A CITATION.cff is provided so GitHub, Zotero and other reference managers can pick up citation metadata automatically ("Cite this repository" button on the GitHub landing page).

Version history
v1.1.0 — Sensitivity analyses added (this release)
New: Sensitivity analysis - Table 1 trajectory (Ozbilen Formula).R — tests robustness of the Advanced Version menstrual component to perturbations of the Table 1 haemoglobin-recovery trajectory (deterministic ±2 g/dL shifts; Monte Carlo at SD 1 and SD 2 g/dL, 1000 iterations). Confirms that the rounded administered dose is essentially unaffected by plausible trajectory imprecision.
New: Sensitivity analysis - Hb target (Ozbilen Formula).R — quantifies how the Standard vs Ganzoni dose gap changes when Ganzoni is simulated at its original 1972 Hb target of 15 g/dL versus the modern 13/14 g/dL. Supports Supplementary Table S6 of the manuscript.
README restructured; Zenodo concept DOI badge added.
v1.0.0 — Initial release
Dataset generation, analysis/tables, and figures as submitted with the manuscript.
Related resources
Web calculator: ozbilenformula.com
ORCID: 0000-0001-6052-7486
Contact: muhammetozbilen@odu.edu.tr
Licenses
Code (all R scripts): MIT License — free to use, modify, and distribute with attribution.
Dataset (the parquet file): CC BY 4.0 — free to share and adapt with attribution.
Disclaimer
The web-based calculator and this analysis framework are investigational research tools. They have not been evaluated in prospective clinical trials and are not intended for routine clinical decision-making without such validation. Clinicians using the calculator should interpret dose estimates in the context of the patient's complete clinical picture and current institutional guidelines.
