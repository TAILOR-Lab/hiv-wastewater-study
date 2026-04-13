HIV Wastewater Study – prevalence_correlation
=============================================

This folder contains the scripts used to relate community-level HIV prevalence
to wastewater HIV read counts at the level of individual sewershed catchments.
It supports the statistical analyses shown in Figure 8 and Supplemental
Figure 5 of the manuscript.

Overview
--------
The workflow has three stages:

1. Estimate a population-weighted HIV prevalence for each wastewater catchment
   by spatially intersecting sewershed polygons with Census ZCTA boundaries
   carrying AIDSVu ZIP-level HIV prevalence rates.
2. Compute the Pearson correlation between the resulting catchment-level
   prevalence (z-scored) and the mean HIV reads recovered per wastewater
   sample, and generate the corresponding scatter plot.
3. Evaluate regression influence diagnostics (Cook's distance, leverage,
   studentized residuals) for the correlation model.

Scripts
-------

### `weighted_hiv_prevalence.py`
Computes population-weighted HIV prevalence estimates for wastewater
catchments by spatially intersecting sewershed boundaries with Census ZCTA
polygons and AIDSVu ZIP-level prevalence data (year 2023, stable rates).

Steps:
1. Load per-city AIDSVu ZIP-level prevalence and compute an implied ZIP
   population from reported cases and the rate per 100,000.
2. Load ZCTA polygon boundaries and join to the AIDSVu rows.
3. Load sewershed polygons listed in the site-mapping CSV and reproject all
   layers to EPSG:5070 (CONUS Albers equal-area).
4. Intersect catchments with ZCTAs; each fragment's population contribution
   is the intersected area fraction multiplied by the ZIP's implied
   population.
5. Aggregate per catchment to a weighted mean prevalence, estimated
   population, and estimated people living with HIV (PLWH).
6. Optionally merge per-facility flow metadata (actual/design MGD) from a
   CWNS or ECHO CSV.
7. Write a CSV of per-catchment results and per-city QA maps.

### `correlation.py`
Generates the Pearson correlation scatter plot between wastewater HIV read
counts (`Reads_per_sample`) and standardized community HIV prevalence
(`Standardized_HIV_Rate`). Reports Pearson's r, p-value, and the Fisher
z-transformed 95% confidence interval, and writes both PNG and SVG copies of
the figure. This is the script used to render Figure 8 and Supplemental
Figure 5.

### `cook_distance.py`
Fits an OLS regression of `Reads_per_sample` on `Standardized_HIV_Rate` and
writes per-observation influence diagnostics (leverage, internally
studentized residuals, Cook's distance) to `influence_results.csv`. Flags
observations exceeding the 4/n and 1 thresholds for Cook's distance.

Input Requirements
------------------

### `weighted_hiv_prevalence.py`
- **Site mapping CSV** (e.g., `data/site_mapping.csv`) with columns:
  `city`, `catchment_id`, `facility_name`, `sewershed_source`,
  `sewershed_name_field`, `site_id`, `aidsvu_file`.
- **ZCTA boundaries** (e.g., Census TIGER/Line `tl_2023_us_zcta520.shp`).
- **AIDSVu prevalence files** (one per city), with a "Prevalence Data"
  sheet and ZIP-level rate, cases, and stability columns.
- **Sewershed polygon files** referenced by the site mapping CSV.
- *(Optional)* CWNS/ECHO **flow CSV** with facility flow values.

### `correlation.py`
- CSV with columns `Reads_per_sample` and either `Standardized_HIV_Rate`
  (preferred) or `Weighted_Mean_Prevalence`. Default filename:
  `correlation_input.csv`.

### `cook_distance.py`
- CSV with columns `Reads_per_sample` and `Standardized_HIV_Rate`.

Output Files
------------
- `catchment_weighted_hiv_prevalence_2023.csv` – per-catchment weighted
  prevalence, estimated population, and estimated PLWH.
- `<city>_qa_map.png` – QA maps of catchments over ZIP prevalence.
- `correlation_plot.png` / `correlation_plot.svg` – scatter plot with
  Pearson statistics.
- `influence_results.csv` – per-observation influence diagnostics.

Dependencies
------------
- Python 3.6+
- Python packages: `pandas`, `numpy`, `scipy`, `matplotlib`, `seaborn`,
  `openpyxl`, `statsmodels`, `geopandas`, `shapely`, `pyproj`, `fiona`

Example Usage
-------------
Compute catchment-weighted prevalence:
```bash
python weighted_hiv_prevalence.py \
    --base-dir . \
    --mapping-csv data/site_mapping.csv \
    --zip-boundaries data/ZIP/tl_2023_us_zcta520.shp \
    --out-tables outputs/tables \
    --out-maps outputs/maps
```

Generate correlation plot and statistics:
```bash
python correlation.py
```

Evaluate influence diagnostics:
```bash
python cook_distance.py correlation_input.csv
```

Contact
-------
Author: Justin R. Clark, Ph.D.  
Lab: TAILΦR Labs, Baylor College of Medicine
