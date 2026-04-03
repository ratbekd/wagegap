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