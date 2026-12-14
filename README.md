# Supplementary material

**What is the cosmic-ray dose in Brazil? High-resolution mapping and the roles of altitude, geomagnetism, and the South Atlantic Anomaly**

<p align="center">
  <a href="figures/fig03_effective_dose.png"><img src="figures/preview/fig03_effective_dose.png" alt="Cosmic-ray effective dose at ground level in Brazil" width="88%"></a>
</p>
<p align="center"><b>Cosmic-ray effective dose at ground level in Brazil</b>, outdoors and without building shielding, on a grid of 30 arc-seconds (Fig. 3 of the article).</p>

This folder holds what is needed to document, check and repeat the results of the article: the supplementary document, the processing code, the derived data on which the dose calculation depends, the rasters of the inputs and of the main dose quantities, the result files from which the numbers, tables and figures are drawn, and the figures. Paths below are relative to this folder.

[Contents](#1-contents) · [Code](#2-code) · [Derived data](#3-derived-data-data) · [Rasters](#4-rasters-rasters) · [Results](#5-results-results) · [Figures](#6-figures-figures) · [Input data](#7-input-data-and-models-from-other-sources) · [Running the analyses](#8-running-the-analyses) · [Limits](#9-limits-of-verification-and-reproduction)

## The maps

<p align="center">
  <a href="figures/fig01_absorbed_dose_rate_air.png"><img src="figures/preview/fig01_absorbed_dose_rate_air.png" alt="Absorbed dose rate in air" width="88%"></a>
</p>
<p align="center"><b>Absorbed dose rate in air</b> from the directly ionizing component (Fig. 1).</p>

<p align="center">
  <a href="figures/fig04_particle_components.png"><img src="figures/preview/fig04_particle_components.png" alt="Particle components of the effective dose rate" width="88%"></a>
</p>
<p align="center"><b>Particle components</b> of the effective dose rate and shares of muons and neutrons (Fig. 4).</p>

<p align="center">
  <a href="figures/fig05_counterfactual_experiments.png"><img src="figures/preview/fig05_counterfactual_experiments.png" alt="Counterfactual experiments" width="88%"></a>
</p>
<p align="center"><b>Altitude and geomagnetism</b>: the actual map, the real elevation with a uniform cut-off rigidity, and the whole country at sea level (Fig. 5).</p>

| | |
|:---:|:---:|
| <a href="figures/fig02_elevation_geomagnetic_field_cutoff.png"><img src="figures/preview/fig02_elevation_geomagnetic_field_cutoff.png" alt="Inputs of the calculation" width="100%"></a> | <a href="figures/fig06_drivers_of_spatial_variability.png"><img src="figures/preview/fig06_drivers_of_spatial_variability.png" alt="Drivers of the spatial variability" width="100%"></a> |
| **Inputs**: elevation, geomagnetic field intensity, cut-off rigidity and atmospheric depth (Fig. 2) | **Drivers of the spatial variability**: effect of each factor, dominant driver and partition of the variance (Fig. 6) |
| <a href="figures/fig07_south_atlantic_anomaly_signature.png"><img src="figures/preview/fig07_south_atlantic_anomaly_signature.png" alt="Effect of the non-dipolar field" width="100%"></a> | <a href="figures/fig10_population_exposure.png"><img src="figures/preview/fig10_population_exposure.png" alt="Exposure of the population" width="100%"></a> |
| **Non-dipolar field**: cut-off rigidity and dose relative to a centred dipole (Fig. 7) | **Exposure of the population**: population, collective dose and distributions (Fig. 10) |

| | | |
|:---:|:---:|:---:|
| <a href="figures/figS01_elevation.png"><img src="figures/preview/figS01_elevation.png" alt="Elevation" width="100%"></a> | <a href="figures/figS03_cutoff_rigidity.png"><img src="figures/preview/figS03_cutoff_rigidity.png" alt="Cut-off rigidity" width="100%"></a> | <a href="figures/figS08_neutron_dose.png"><img src="figures/preview/figS08_neutron_dose.png" alt="Neutron component" width="100%"></a> |
| **Elevation** (Fig. S1) | **Cut-off rigidity**, 2025 (Fig. S3) | **Neutron component** (Fig. S8) |
| <a href="figures/figS12_population_dose.png"><img src="figures/preview/figS12_population_dose.png" alt="Collective dose density" width="100%"></a> | <a href="figures/figS14_saa_signature_neutrons.png"><img src="figures/preview/figS14_saa_signature_neutrons.png" alt="Enhancement of the neutron dose by the non-dipolar field" width="100%"></a> | <a href="figures/figS16_seasonal_variability.png"><img src="figures/preview/figS16_seasonal_variability.png" alt="Seasonal range" width="100%"></a> |
| **Collective dose density** (Fig. S12) | **Non-dipolar field**, neutrons (Fig. S14) | **Seasonal range** (Fig. S16) |

Each image links to the file at full resolution (1200 dpi). The figures of the article and of the supplementary document are in `figures/` ([Section 6](#6-figures-figures)).

## 1. Contents

```
Supplementary_Material.docx     supplementary document (Texts S1–S5, Tables S1–S9, Figs. S1–S16); also as PDF
README.md                       this file
requirements.txt                Python packages and versions
code/                           processing pipeline (Python, R) and PARMA table generator (C++)
data/                           derived data: cut-off rigidity grids, PARMA dose table, names of territorial units
rasters/                        GeoTIFF rasters of the inputs and of the main dose quantities
results/                        result files of all analyses (CSV, JSON)
figures/                        figures of the article and of the supplementary document (PNG, 1200 dpi)
```

All rasters share one grid: 30 arc-seconds (1/120°), 5520 × 4800 cells, from 74°W to 28°W and from 34°S to 6°N, SIRGAS 2000 (EPSG:4674). Cells outside Brazil have no data.

## 2. Code

The scripts are run from `code/` in the order of the table. `config.py` defines the grid, the constants and the folders. Parameter values are constants at the top of the script that uses them.

| File | Purpose | Article and supplement |
|---|---|---|
| `config.py` | Folders, grid definition, constants, raster reading and writing | Section 2.1 |
| `01_dem.py` | Aggregates the Copernicus GLO-30 tiles to the 30 arc-second grid (mean, minimum, maximum and standard deviation of each cell) | Section 2.2 |
| `02_masks.py` | Rasterizes the IBGE 2025 meshes (codes of federative units and municipalities) and writes the tables of names | Section 2.1 |
| `01b_gtopo30.py` | Brings GTOPO30 to the grid | Sections 2.2, 2.12 |
| `igrf.py`, `03_igrf.py` | Synthesis of the IGRF-14 field; surface intensity, inclination and dipole latitude; position of the minimum of the South Atlantic Anomaly from 1900 to 2030 | Section 2.3; Fig. 2b; Table S6 |
| `03b_igrf_check.py` | Compares the field synthesis with the `ppigrf` package | Text S3 |
| `04_cutoff_otso.py` | Effective vertical cut-off rigidity over Brazil with OTSO, for a given epoch, field truncation and grid step | Section 2.3; Text S3 |
| `04c_cutoff_global.py` | Same calculation on a global grid of 3° for 2025 | Sections 2.3, 2.10 |
| `04b_rc_rasters.py` | Interpolates the OTSO grids and the cut-off map embedded in PARMA to the 30 arc-second grid | Section 2.3 |
| `04d_cutoff_checks.py` | Penumbra width, smoothness of the 0.5° grid and effect of the external field at twelve points | Section 2.3; Text S3 |
| `parma_table.cpp`, `05_parma_table.py` | Tabulate the dose rates of PARMA 4.19 as a function of solar modulation, cut-off rigidity, atmospheric depth and soil water | Section 2.7; Text S1 |
| `parma.py` | Interpolation of the table | Section 2.7; Text S1 |
| `05b_validate_parma_table.py` | Compares the interpolated table with direct runs of PARMA at 400 random conditions | Section 2.7; Text S1 |
| `atmos.py`, `06_era5.py` | Atmospheric depth and soil water fraction from ERA5-Land (1991–2020), annual and monthly normals | Sections 2.4, 2.5; Text S2 |
| `solar.py` | Solar modulation index of PARMA: mean, minimum and maximum conditions | Section 2.6 |
| `08a_population_grid.py` | Population of the 2022 Census Statistical Grid on the 30 arc-second grid | Section 2.8 |
| `dosecalc.py`, `07_dose.py` | Dose maps for the reference scenario, the solar cycle, the counterfactual, dipole and sensitivity scenarios and the IGRF-14 epochs | Sections 3.1, 3.2, 3.4, 3.7, 3.8; Tables 2, 3, S9; Figs. 1, 3, 4, 5, 7, 11, 12 |
| `07b_time_series.py` | National mean dose as a function of solar modulation, monthly series for 1951–2026 and seasonal cycle | Section 3.5; Fig. 9; Table S7; Fig. S16 |
| `07c_global_context.py` | Sea-level dose on the global grid and profiles along 15°S and 25°S | Section 3.4; Fig. 8 |
| `legacy.py`, `08b_population_stats.py` | Area-weighted and population-weighted means for the country, the federative units and the municipalities; alternative scenarios; UNSCEAR 2000 and Boltneva relations | Sections 3.6, 3.8; Tables 2–4, 6, S1, S2, S8; Fig. 10; Fig. 12d, e |
| `09_drivers.py` | Sixteen counterfactual configurations, variance partition, Shapley attribution, dominant driver, field models at sea level, sample for the additive models | Sections 2.9, 3.3, 3.4; Table 5; Fig. 6; Text S4; Table S5 |
| `09b_gam.R` | Generalized additive models (`mgcv`) | Sections 3.3, 3.4; Fig. 6e; Table S4 |
| `11_validation.py` | Neutron fluence rates at the sites of Federico et al. (2010), reproduction of Sato (2016) for Brazil, comparison of cut-off rigidities with the map embedded in PARMA, correlations and minima | Sections 3.1, 3.4, 3.8; Table 7; Table S3 |
| `12_text_statistics.py` | Statistics quoted in the text that are not in the other result files, and the comparison with Rochedo et al. (2013) for the municipalities with more than 100,000 inhabitants | Sections 2.2–2.5, 3.1–3.8, 4.1 |

## 3. Derived data (`data/`)

| File | Content | Written by |
|---|---|---|
| `cutoff_rigidity/rc_otso_2025_n13_0.5deg.csv` | Upper, effective and lower vertical cut-off rigidity (GV; columns `ru`, `rc`, `rl`) on a 0.5° grid from 35°S to 7°N and from 75°W to 27°W, IGRF-14 for 2025 | `04_cutoff_otso.py 2025 13 0.5` |
| `cutoff_rigidity/rc_otso_2025_n01_0.5deg.csv`, `rc_otso_2025_n02_0.5deg.csv` | Same grid with the field truncated at degree 1 (centred dipole) and at degree 2 | `04_cutoff_otso.py 2025 1 0.5`, `2025 2 0.5` |
| `cutoff_rigidity/rc_otso_<year>_n13_1deg.csv` | Same domain on a 1° grid for 1955, 1965, …, 2015 and for 2030 | `04_cutoff_otso.py <year> 13 1` |
| `cutoff_rigidity/rc_otso_2025_global_3deg.csv` | Global grid of 3° for 2025 | `04c_cutoff_global.py` |
| `parma_dose_table.npz` | Dose rates of PARMA 4.19 for the effective dose (`ICRP116`), the absorbed dose in air (`Air-pGy`) and H*(10) (`h10ICRP`), in nSv h⁻¹ or nGy h⁻¹. Axes: `W` (0–150, step 10), `RC` (0–20 GV, step 0.25), `D` (600–1060 g cm⁻², step 5), `G` (23 water fractions and the free atmosphere, coded as 10). Arrays `charged` (seven particle groups) and `neutron` | `05_parma_table.py` |
| `state_names.csv`, `municipality_names.csv` | Codes, names and areas of the federative units and municipalities | `02_masks.py` |

## 4. Rasters (`rasters/`)

| File | Content | Written by |
|---|---|---|
| `uf_code.tif`, `municipality_code.tif` | IBGE codes of the federative unit and of the municipality of each cell | `02_masks.py` |
| `elevation_mean_m.tif`, `elevation_max_m.tif` | Mean and maximum of the GLO-30 heights inside each cell (m) | `01_dem.py` |
| `elevation_gtopo30_m.tif` | GTOPO30 elevation (m) | `01b_gtopo30.py` |
| `cutoff_rigidity_GV_igrf14_2025.tif` | Effective vertical cut-off rigidity, IGRF-14, 2025 (GV) | `04b_rc_rasters.py` |
| `atmospheric_depth_gcm2_era5land_1991_2020.tif` | Climatological atmospheric depth at the elevation of the cell (g cm⁻²) | `06_era5.py` |
| `atmospheric_depth_sea_level_gcm2_era5land_1991_2020.tif` | Same, at sea level | `06_era5.py` |
| `soil_water_mass_fraction_era5land_1991_2020.tif` | Mass fraction of water in the soil, 0–7 cm | `06_era5.py` |
| `population_census2022.tif` | Residents per cell, 2022 Census | `08a_population_grid.py` |
| `effective_dose_rate_nSvh.tif` | Effective dose rate, reference scenario (nSv h⁻¹) | `07_dose.py` |
| `effective_dose_rate_neutron_nSvh.tif`, `effective_dose_rate_muon_nSvh.tif` | Neutron and muon components of the effective dose rate | `07_dose.py` |
| `absorbed_dose_rate_air_nGyh.tif` | Absorbed dose rate in air, directly ionizing component (nGy h⁻¹) | `07_dose.py` |
| `ambient_dose_equivalent_rate_nSvh.tif` | Ambient dose equivalent rate H*(10) (nSv h⁻¹) | `07_dose.py` |

The pipeline writes 56 further rasters (other components, solar minimum and maximum, counterfactual and sensitivity scenarios, factor effects, differences, geomagnetic field elements and elevation statistics). They are not distributed, because of their size, and are written to the working folder when the scripts are run. The list of distributed rasters is in `config.py` (`PUBLISHED_RASTERS`).

## 5. Results (`results/`)

| File | Written by | Used in |
|---|---|---|
| `summary_dose.json` | `07_dose.py` | Sections 3.1, 3.2, 3.4, 3.7, 3.8; Tables 2, 3, S9; Fig. 11c |
| `summary_population.json` | `08b_population_stats.py` | Section 3.6; Tables 2, 3, S2 |
| `dose_by_state.csv` | `08b_population_stats.py` | Table 6; Fig. 10d |
| `dose_state_capitals.csv` | `08b_population_stats.py` | Tables 4, S1 |
| `dose_by_municipality.csv` | `08b_population_stats.py` | Section 3.6; Table S8 |
| `summary_population_grid.json` | `08a_population_grid.py` | Section 2.8 |
| `summary_drivers.json` | `09_drivers.py` | Sections 3.3, 3.4; Table 5; Fig. 6; Table S5 |
| `summary_gam.json` | `09b_gam.R` | Sections 3.3, 3.4; Fig. 6e; Table S4 |
| `national_mean_dose_vs_W.csv`, `national_mean_dose_monthly_1951_2026.csv`, `national_mean_dose_annual_1951_2026.csv` | `07b_time_series.py` | Section 3.5; Fig. 9c |
| `national_mean_dose_seasonal_cycle.csv` | `07b_time_series.py` | Section 3.5; Table S7 |
| `global_sea_level_dose_3deg.csv`, `summary_global_profiles.json` | `07c_global_context.py` | Section 3.4; Fig. 8 |
| `saa_minimum_1900_2030.csv` | `03_igrf.py` | Sections 3.1, 3.7; Fig. 2b; Table S6 |
| `summary_validation.json` | `11_validation.py` | Sections 3.1, 3.4, 3.8 |
| `validation_sato2016_brazil.csv` | `11_validation.py` | Table 7 |
| `validation_federico2010_neutron_flux.csv` | `11_validation.py` | Section 3.8; Table S3 |
| `validation_parma_table.json` | `05b_validate_parma_table.py` | Section 2.7; Text S1 |
| `validation_igrf_synthesis.json` | `03b_igrf_check.py` | Text S3 |
| `validation_cutoff_checks.json` | `04d_cutoff_checks.py` | Section 2.3; Text S3 |
| `summary_text_statistics.json` | `12_text_statistics.py` | Sections 2.2–2.5, 3.1–3.8, 4.1 |

Dose rates are in nSv h⁻¹ (effective dose, H*(10)) or nGy h⁻¹ (absorbed dose in air), and annual doses in mSv for 8766 h. In the CSV files, the suffixes `_area_mean` and `_pop_mean` denote area-weighted and population-weighted means.

## 6. Figures (`figures/`)

The figures of the article (`fig01` to `fig12`) and of the supplementary document (`figS01` to `figS16`), as PNG files at 1200 dpi (about 8000 pixels wide). They are drawn from the rasters and from the result files listed in Sections 4 and 5. The folder `figures/preview/` has reduced copies (300 dpi), which are the images displayed in this page.

| File | Content | Drawn from |
|---|---|---|
| [`fig01_absorbed_dose_rate_air.png`](figures/fig01_absorbed_dose_rate_air.png) | Absorbed dose rate in air, directly ionizing component | `absorbed_dose_rate_air_nGyh.tif` |
| [`fig02_elevation_geomagnetic_field_cutoff.png`](figures/fig02_elevation_geomagnetic_field_cutoff.png) | Elevation, field intensity, cut-off rigidity and atmospheric depth | `elevation_mean_m.tif`, `atmospheric_depth_gcm2_era5land_1991_2020.tif`, `rc_otso_2025_n13_0.5deg.csv`, `saa_minimum_1900_2030.csv`; field synthesis of `igrf.py` |
| [`fig03_effective_dose.png`](figures/fig03_effective_dose.png) | Effective dose rate and annual effective dose | `effective_dose_rate_nSvh.tif` |
| [`fig04_particle_components.png`](figures/fig04_particle_components.png) | Particle components and shares of muons and neutrons | component rasters of `07_dose.py` |
| [`fig05_counterfactual_experiments.png`](figures/fig05_counterfactual_experiments.png) | Actual map, altitude only and geomagnetism only | rasters of the two counterfactual scenarios of `07_dose.py` |
| [`fig06_drivers_of_spatial_variability.png`](figures/fig06_drivers_of_spatial_variability.png) | Factor effects, dominant driver, variance partition, additive models | rasters of `09_drivers.py`; `summary_drivers.json`, `summary_gam.json` |
| [`fig07_south_atlantic_anomaly_signature.png`](figures/fig07_south_atlantic_anomaly_signature.png) | Cut-off rigidity and dose relative to a centred dipole | `rc_otso_2025_n13_0.5deg.csv`, `rc_otso_2025_n01_0.5deg.csv`; difference rasters of `07_dose.py` |
| [`fig08_global_context_sea_level.png`](figures/fig08_global_context_sea_level.png) | Sea-level dose on the global grid and profiles along two parallels | `global_sea_level_dose_3deg.csv`; field synthesis of `igrf.py` |
| [`fig09_solar_cycle.png`](figures/fig09_solar_cycle.png) | Solar-cycle range and monthly series for 1951–2026 | solar-cycle rasters of `07_dose.py`; `national_mean_dose_monthly_1951_2026.csv`; Oulu count rates (NMDB) |
| [`fig10_population_exposure.png`](figures/fig10_population_exposure.png) | Population, collective dose, distributions and means by federative unit | `population_census2022.tif`, `effective_dose_rate_nSvh.tif`, `dose_by_state.csv` |
| [`fig11_geomagnetic_secular_change.png`](figures/fig11_geomagnetic_secular_change.png) | Change in cut-off rigidity and dose between 1955 and 2025; national means by epoch | difference rasters of `07_dose.py`; `summary_dose.json` |
| [`fig12_sensitivity_and_legacy_methods.png`](figures/fig12_sensitivity_and_legacy_methods.png) | Sensitivity cases, earlier methods and relief inside the cells | difference rasters of `07_dose.py` and `08b_population_stats.py`; elevation rasters of `01_dem.py` |
| [`figS01_elevation.png`](figures/figS01_elevation.png) to [`figS16_seasonal_variability.png`](figures/figS16_seasonal_variability.png) | One map per file: elevation, field intensity, cut-off rigidity, absorbed dose rate in air, effective dose rate, annual effective dose, muon, neutron and other components, geomagnetic contribution, dominant driver, collective dose density, solar-cycle range, enhancement by the non-dipolar field (neutrons and total) and seasonal range (Figs. S1–S16) | rasters of the pipeline at the resolution of the grid |

## 7. Input data and models from other sources

The original inputs are not redistributed. They are public and are listed in Table 1 of the article. The scripts read them from the folder given by the environment variable `COSMIC_RAW` (default `raw_data/`), with the names below.

| Input | Source | Expected location | Read by | Terms stated by the source |
|---|---|---|---|---|
| Copernicus DEM GLO-30, the 820 one-degree tiles that intersect Brazil (`Copernicus_DSM_COG_10_*_DEM.tif`) | Copernicus Data Space Ecosystem; AWS Open Data (https://doi.org/10.5270/ESA-c5d3d65) | `03_Copernicus_GLO30.rar` (one archive with the tiles) | `01_dem.py` | Free of charge; the Copernicus DEM notice must accompany derived products |
| GTOPO30, tiles `w100n40`, `w060n40`, `w100s10`, `w060s10` | USGS EROS (https://doi.org/10.5066/F7DF6PQS) | `02_GTOPO30/<tile>.tar.gz` | `01b_gtopo30.py` | Public domain |
| Territorial meshes of 2025 (`BR_UF_2025.zip`, `BR_Municipios_2025.zip`) | IBGE | `04_IBGE_Limites/` | `02_masks.py` | Open data; source must be cited |
| Statistical Grid of the 2022 Census, 1 km (`BR1KM_20251002.zip`) | IBGE | `05_IBGE_Grade/` | `08a_population_grid.py` | Open data; source must be cited |
| IGRF-14 coefficients (`igrf14coeffs.txt`) | IAGA, distributed by NOAA NCEI | `08_IGRF14/` | `igrf.py` | Public |
| ERA5-Land monthly means, surface pressure and volumetric soil water of layer 1, 6°N–34°S, 74°W–28°W (`data_stream-moda.nc`) | Copernicus Climate Data Store (https://doi.org/10.24381/cds.68d2bb30) | `Climate Data Store.zip` | `06_era5.py` | Licence to use Copernicus products; registration required |
| ERA5-Land invariant geopotential | ECMWF | downloaded by `06_era5.py` | `06_era5.py` | As above |
| PARMA 4.19, C++ distribution (`parma_cpp.zip`) | EXPACS website of the Japan Atomic Energy Agency (https://phits.jaea.go.jp/expacs/) | folder given by `COSMIC_PARMA` (default `parma_cpp/`) | `solar.py`, `atmos.py`, `04b_rc_rasters.py`, `05_parma_table.py`, `05b_validate_parma_table.py`, `11_validation.py` | Terms of the EXPACS website; used here for non-commercial research |
| OTSO 1.3.15 | Python package `OTSO` (Larsen et al., 2023) | installed from `requirements.txt` | `04_cutoff_otso.py`, `04c_cutoff_global.py`, `04d_cutoff_checks.py` | Licence of the package |

From the PARMA distribution, the scripts read the solar modulation table (`input/FFPtable.day`), the standard atmosphere (`input/AtomDepth.inp`), the embedded cut-off map (`input/CORdata.inp`) and the conversion coefficients (`dcc/`); the two compiled programs call `subroutines.cpp`. The count rates of the Oulu neutron monitor shown in Fig. 9c come from the NMDB database (www.nmdb.eu) and are not used by the code in this folder.

The values taken from publications are written in the scripts that use them: the neutron fluence rates of Federico et al. (2010) and the doses of Sato (2016) for Brazil in `11_validation.py`, and the relations of UNSCEAR (2000) and of Boltneva et al. (1974) in `legacy.py`.

The distributed rasters and tables contain modified Copernicus Climate Change Service information and were produced using Copernicus DEM data (© DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA; all rights reserved). The population and the territorial units derive from IBGE data.

## 8. Running the analyses

### 8.1 Software

- Python 3.11 with the packages of `requirements.txt` (`pip install -r requirements.txt`).
- R 4.6 with `mgcv` 1.9 and `jsonlite` 2.0, for `09b_gam.R`.
- A C++17 compiler, to build the two PARMA programs.
- `UnRAR`, for `01_dem.py` only (its location can be given in the environment variable `UNRAR`).

The results in this folder were obtained on Windows 11 with the Microsoft C++ compiler (Visual Studio Build Tools 2022).

### 8.2 Folders

| Environment variable | Default | Content |
|---|---|---|
| `COSMIC_RAW` | `raw_data/` | Original inputs (Section 7) |
| `COSMIC_PARMA` | `parma_cpp/` | Extracted PARMA 4.19 distribution |
| `COSMIC_WORK` | `work/` | Intermediate files, rasters that are not distributed and the compiled programs (`work/parma_build/`) |

### 8.3 PARMA programs

`05_parma_table.py`, `05b_validate_parma_table.py` and `11_validation.py` call two programs, which are built from the PARMA source and placed in `work/parma_build/`:

```
cl /O2 /EHsc /std:c++17 /Fe"work\parma_build\parma_table.exe" code\parma_table.cpp parma_cpp\subroutines.cpp
cl /O2 /EHsc /std:c++17 /Fe"work\parma_build\parma_main.exe"  parma_cpp\main.cpp   parma_cpp\subroutines.cpp
```

PARMA is compiled without changes. The scripts expect these file names.

### 8.4 Order of execution

```
cd code
python 01_dem.py 8                      # GLO-30 archive required
python 02_masks.py                      # IBGE meshes required
python 01b_gtopo30.py                   # GTOPO30 tiles required
python 03_igrf.py
python 03b_igrf_check.py
python 04_cutoff_otso.py 2025 13 0.5 20 # then "2025 1 0.5" and "2025 2 0.5"; "<year> 13 1" for 1955, 1965, ..., 2015 and 2030
python 04c_cutoff_global.py 20
python 04b_rc_rasters.py
python 04d_cutoff_checks.py
python 05_parma_table.py 16
python 05b_validate_parma_table.py
python 06_era5.py                       # ERA5-Land file required
python 08a_population_grid.py           # Census grid required
python 07_dose.py
python 07b_time_series.py
python 07c_global_context.py
python 08b_population_stats.py
python 09_drivers.py
Rscript 09b_gam.R
python 11_validation.py
python 12_text_statistics.py
```

The last argument of `01_dem.py`, `04_cutoff_otso.py`, `04c_cutoff_global.py` and `05_parma_table.py` is the number of processes. The OTSO scripts append to the CSV files of `data/cutoff_rigidity/` and skip the points already present; to recompute a grid, remove its file first. With 20 processes, the grids of Brazil take about 20 minutes.

### 8.5 Repeating the analyses from the distributed files

The outputs of the steps that start from the large downloads (`01_dem.py`, `02_masks.py`, `01b_gtopo30.py`, `06_era5.py`, `08a_population_grid.py`) and of the trajectory calculations are distributed in `rasters/` and `data/`. With these files, the IGRF-14 coefficient file and the PARMA distribution, the following steps can be repeated without the other inputs: `03_igrf.py`, `03b_igrf_check.py`, `04b_rc_rasters.py`, `04d_cutoff_checks.py`, `05_parma_table.py`, `05b_validate_parma_table.py`, `07_dose.py`, `07b_time_series.py` (without the seasonal cycle), `07c_global_context.py`, `08b_population_stats.py`, `09_drivers.py`, `09b_gam.R` and `11_validation.py`. The scripts overwrite the files of `results/` and the rasters they produce.

### 8.6 Parameters of the reference scenario

| Parameter | Value | Defined in |
|---|---|---|
| Epoch of the geomagnetic field | 2025.0 (IGRF-14) | `config.py` |
| Cut-off rigidity | OTSO, vertical direction, internal field only, start at 20 km, outer boundary at 25 Earth radii, rigidity step 0.01 GV | `04_cutoff_otso.py` |
| Solar modulation | Mean of the PARMA index over solar cycles 22–24 (September 1986 to November 2019); minimum and maximum from the calendar years with extreme annual means | `solar.py` |
| Atmosphere | ERA5-Land surface pressure, 1991–2020; lapse rate 6.0 K km⁻¹; Gaussian smoothing of the sea-level pressure with a standard deviation of 1° | `atmos.py`, `06_era5.py` |
| Soil water | ERA5-Land, 0–7 cm, 1991–2020; dry bulk density 1.4 g cm⁻³ | `06_era5.py` |
| Annual dose | 8766 h of exposure outdoors, without shielding | `config.py` |
| Random sample for the additive models | 400,000 cells, seed 20261212 | `09_drivers.py` |
| Random conditions for the check of the table | 400 conditions, seed 1 | `05b_validate_parma_table.py` |

## 9. Limits of verification and reproduction

- The doses are computed with PARMA, which is obtained from its authors and is not part of this folder. Without it, the dose table (`data/parma_dose_table.npz`) still allows the dose maps to be recomputed, but `solar.py`, `atmos.py` and `04b_rc_rasters.py` read three input files of the PARMA distribution.
- The steps that start from the original inputs need downloads of about 35 GB, most of it the elevation tiles. `01_dem.py` reads the tiles from one RAR archive.
- The monthly normals of atmospheric depth and soil water, used for the seasonal cycle, and 56 of the rasters written by the pipeline are not distributed. `12_text_statistics.py` and the seasonal part of `07b_time_series.py` therefore require `06_era5.py` to be run first.
- The trajectory calculations depend on the version of OTSO. The distributed grids were computed with version 1.3.15.
- The figures are provided as image files. The plotting scripts are not part of this folder, and the rasters behind some of the maps are among those that are not distributed (Section 4).
- No measurements of cosmic-ray dose rate in Brazil were available for validation (Sections 3.8 and 4.5 of the article).
