# Analysis code for a district-level Bayesian spatiotemporal study of pneumonia deaths in Korea, 2011-2024

Analysis code (code only, MIT licence). Author: Seongdae Kim, Hongik University (ORCID 0000-0002-1525-0091). Archived version: https://doi.org/10.5281/zenodo.24596956

## What the code does
District-year (229 Korean districts, 2011-2024) analysis of deaths with pneumonia (ICD-10 J12-J18) as the underlying cause (Statistics Korea cause-of-death statistics) with a resident population denominator and age-standardised expected deaths (18 age groups, both sexes). Negative binomial models with a scaled Besag-York-Mollie (BYM2) district effect, a year random walk and an unstructured year effect are fitted with R-INLA (space-time interaction types I-IV as sensitivity analyses). Robustness: 200-specification multiverse, six sensitivity versions, period and post-2020 interactions, negative controls, alternative spatial and space-time structures and post hoc checks.

## Inputs (not included; obtain from the original public sources)
- `ST_REF_DATASET`: checked reference SQLite of district-year public statistics (outcome, denominators, covariates), opened read-only.
- `02_패널/MASTER_시군구_연도_wide.parquet`: district-year master panel of public statistics (district keys, population, area).
- `00_shp/final.shp` (or `ST_SHP`): 229-district boundary file; `ST_GRAPH`: 593-edge adjacency graph.
No data, results, figures or manuscript text are included.

## Run order
1. `python3 04_분석/PNEU/gate/code/06_village_corrections.py`
2. `python3 04_분석/PNEU/build_pool_pneu.py`
3. `python3 04_분석/PNEU/make_pool_sets_pneu.py`
4. `ST_GRAPH=<graph> ST_REF_DATASET=<reference SQLite> bash 04_분석/PNEU/run_pneu_chain.sh` (from the repository root; builds the seven panel versions, fits all reported models and writes numbers_pneu.json)

## Korean identifiers
Some folder names (`01_스크립트`, `02_패널`, `04_분석`), source column names (for example `vil__계`), district and province names used to match rows of Korean public statistics, and Korean keywords parsed from source labels in `_st_config.py` are kept in Korean because they are data identifiers. They are listed in `hangul_identifiers.txt`.

Software: R 4.6.0 with INLA 25.10.19, spdep, sf; Python 3.9 with pandas, numpy, scipy, geopandas, pymannkendall. INLA threads fixed at 1 (`ST_THREADS=1`). Newer INLA versions may shift DIC/WAIC and posterior summaries slightly.
