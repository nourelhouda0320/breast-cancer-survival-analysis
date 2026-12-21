# Breast Cancer Survival Analysis (R)

Biostatistical survival analysis of a clinical cohort of **54 breast cancer patients** (13 deaths, 41 right-censored; follow-up 13–180 months), conducted during a summer research internship at the **Department of Biodiversity and Biostatistics, Institute of Biosciences of Botucatu (UNESP, Brazil)**.

## Objectives
- Evaluate the prognostic impact of clinical variables (**age, tumor stage, tumor size, lymph-node involvement, metastasis**) and tumor markers (**HER2, P53, KI67**) on overall survival (OS).
- Estimate survival functions using **Kaplan-Meier** curves with 95% confidence intervals.
- Compare survival distributions across groups using the **log-rank test** ($\alpha = 0.05$).
- Perform exploratory **Cox proportional hazards regression** (univariate and multivariable) and check proportional-hazards assumptions (`cox.zph`).

## Key Results (Log-Rank Test)

| Variable | $\chi^2$ | df | p-value | Significant ($p < 0.05$) |
| :--- | :---: | :---: | :---: | :---: |
| **Metastasis** | 28.06 | 1 | $1.18 \times 10^{-7}$ | Yes |
| **Tumor Stage (T1/T2/T3)** | 12.48 | 2 | 0.0019 | Yes |
| **HER2 Status** | 9.13 | 1 | 0.0025 | Yes |
| **Tumor Size (<5 cm vs ≥5 cm)** | 8.33 | 1 | 0.0039 | Yes |
| **P53 Status** | 6.62 | 1 | 0.0101 | Yes |
| Age (<50 vs ≥50 years) | 2.32 | 1 | 0.128 | No |
| KI67 (<25%, 25–50%, 50–75%) | 2.20 | 2 | 0.332 | No |
| Lymph Nodes (<20 vs ≥20) | 0.06 | 1 | 0.808 | No |

> **Methodological note:** Due to the limited number of events ($n = 13$ deaths), non-significant results are not interpreted as proof of absence of effect, and multivariable Cox modeling is kept strictly exploratory.

## Selected Kaplan-Meier Curves

![Tumor Stage](resultats/KM_stade.png)
![HER2 Status](resultats/KM_her2.png)

## Tech Stack
- **Language:** R
- **Packages:** `survival`, `readxl`

## Data Availability
Raw clinical patient data (`Cancer de mama.xlsx`) are excluded from this repository to respect institutional and patient data confidentiality. Summary outputs and Kaplan-Meier figures are available in the `resultats/` folder.

## Usage
```r
source("survival analysis.R")
