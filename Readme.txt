# Education × Experience Compounding and Household Specialisation

Replication code for:

> **"The Dynamic Cost of Household Specialisation: Parenthood and Wage-Growth Compounding Within Couples"**  
> under review
> Ainura Tursunalieva and Ratbek Dzhumashev



## Overview

This repository contains all code required to replicate the empirical results,
tables, and figures in the paper using the **HILDA Survey (Waves 15–24)**.

Because HILDA data are confidential, raw data are **not distributed** here.
Once access is obtained, the replication runs fully automatically.

---

## Data Availability

This paper uses the **Household, Income and Labour Dynamics in Australia (HILDA) Survey**, Waves 15–24 (2015–2024), managed by the Melbourne Institute of Applied Economic and Social Research.

Raw HILDA data cannot be shared publicly.

Researchers must apply via:

https://dataverse.ada.edu.au/dataverse/hilda

Access is free for academic researchers.

After approval:

1. Download `.dta` files.
2. Place them in:

data/raw/


3. Run:

```r
source("LOADING_HILDA15_24.R")
This creates:

hilda_panel_data.rds

Software Requirements
R ≥ 4.2.0

Recommended: R ≥ 4.3

Install packages once:

source("PACKAGES.R")
Package Versions Used
Package	Version
tidyverse	2.0.0
fixest	0.11.2
DoubleML	0.7.0
mlr3	0.16.1
ranger	0.16.0
glmnet	4.1.8
grf	2.3.1
ivcrtest	0.1.0
How to Replicate
Step 1 — Build Panel Dataset
source("LOADING_HILDA15_24.R")
Output:

hilda_panel_data.rds
Step 2 — Run Full Analysis
source("within_couples_MASTER_ANALYSIS.R")
The script executes sequentially.

Section	Content	Runtime
Sample map	Verification	<1 min
Part A	Parenthood transitions	~5 min
Part B	Housework mediation	~5 min
Part C	Panel IV + CR test	~15 min
Part D	DML + causal forest	3–4 hrs
Part E	Robustness + figures	~30 min
Total runtime: ≈ 4–5 hours on a standard laptop (16GB RAM, 8 cores).

Output
All results are written automatically:

output/figures/
output/tables/
No manual intervention is required.

Key Variables
Constructed in LOADING_HILDA15_24.R:

Variable	Description
person_id	Cross-wave person identifier
wave	Survey wave
ln_hourly_wage_real	Log real hourly wage
educ_years	Education years
experience_years	Labour market experience
ever_parent	Absorbing parent indicator
partner_id	HILDA partner ID
parent_educ_avg	IV instrument
analysis_weight	Population weight
Notes on Specific Results
Table 1 Benchmarks
Hardcoded benchmark values correspond to Equation (2) baseline estimates
before the age–experience filter. Part E estimates differ slightly due to
sample restrictions; both appear in the paper.

Cluster Variable
xwaveid equals person_id.

Oster δ Values
Published values differ from early drafts due to revised (R^2_{max})
calculation. Script outputs match the published version.

Reproducibility Notes
All random seeds are fixed inside the master script.

Output folders are created automatically.

Paths are relative; no user editing required.


