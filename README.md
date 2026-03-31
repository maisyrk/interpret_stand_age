# INTERPRET_STAND_AGE — Packaged R Workflow

This folder contains a packaged R workflow that interprets stand age at 1985/2000 (+ hybrid 2020) and finalizes outputs

This 4-step workflow:
1. Rasterizes NBAC fire polygons to the SCANFI template grid
2. Builds last disturbance year rasters up to 1985/2000/2020 by combining available disturbance data (CanLADm, pre-CanLAD, NBAC)
3. Computes hybrid stand-age rasters at 1985, 2000, and 2020. 
4. Builds provenance/category rasters (exact vs back-calc) on the valid-age domain (optional step 3)
5. Creates a mask of pixels that are valid forest in 2020 but "lost" at 1985/2000 due to post-T resets (optional step 3)
6. Fills gaps in hybrid 1985 and hybrid 2000 using an external 1985 age product, producing **final 1985 and 2000 age rasters**.

NOTE: All user inputs (paths + toggles) were centralized in: `R/00_MASTER_run_all.R`

---

## Run order

Run **only** this file (it will run all steps in order):

- `R/00_MASTER_run_all.R`

Otherwise, individual scripts are ordered 1–4 if you wish to run them separately (paths will need to be reconfigured).

---

## Files

- `R/00_MASTER_run_all.R`  
  - Central configuration (`config`) + step-by-step workflow runner.

- `R/00_functions.R`  
  - All helper/build functions extracted from the original scripts.

- `R/01_fireYear_creation.R`  
- `R/02_infer_age_1985_2000.R`  
- `R/03_OPTIONAL_infer_stand_age_categories.R`  
- `R/04_fill_age_1985_and_2000_with_external1985.R`  
  - Step scripts are parameterized via `config`.

---

## Directory layout (expected under `proj_root`)

```text
proj_root/
  R/
    00_MASTER_run_all.R
    00_functions.R
    01_fireYear_creation.R
    02_infer_age_1985_2000.R
    03_OPTIONAL_infer_stand_age_categories.R
    04_fill_age_1985_and_2000_with_external1985.R

  data/
    raw/
      SCANFI_att_TIDO_age_SW_2020_v1.tif
      SCANFI_att_age_S_1985_v1_1.tif

      fire/
        NBAC_1972to2024_20250506.shp (+ .dbf/.shx/.prj/.cpg etc.)

      canlad_intervals/
        *year_up_to_1985.tif / *code_up_to_1985.tif
        *year_up_to_2000.tif / *code_up_to_2000.tif
        *year_up_to_2020.tif / *code_up_to_2020.tif
        (file names can vary, but must match the patterns above)

      pre-canlad/
        *disturbanceType.tif
        *disturbanceYear.tif

    processed/
      (outputs will be written here)

  temp/
    (terra/GDAL temp files will be written here)
```

---

## Required R packages

- `terra` version 1.8-50
- `sf` version 1.0-21 (Step 1 only)

---

## Setup steps

1. Copy this whole `interpret_stand_age_package` folder to your machine, choose a location with space. 
2. Place the RAW inputs in the expected locations under `data/raw/` (see below) if they aren't already there. 
3. Open `R/00_MASTER_run_all.R` and edit the `config` block if needed (paths + toggles).
4. Run `R/00_MASTER_run_all.R`.
5. Wait. (This full package can take a few days to run all the way through).

---
## *Data

You can access the `data/raw` files that *I used* here: 
You can access the CanLAD interval data here: https://drive.google.com/drive/folders/1lBErljyC3-hRUs5vt9zzxueQwwffK-Y7
You can access the regular CanLAD data here: https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/canlad_including_insect_defoliation/v1/Disturbances_Latest/ ***
You can access the Pre-CanLAD data here: https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/canada_disturbances_1965to1984/v1/ *** 
You can access the NBAC fire polygons here: https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/ ***
You can access the 1985 and 2020 stand age layers here: https://drive.google.com/drive/folders/10HpfyJ2kVyJzN2QHKYs3boW82HYa3Sfm

*** = Publicly available. *Otherwise, special permissions are needed from Luc Guindon (luc.guindon@nrcan-rncan.gc.ca) and/or David Correia (david.correia@nrcan-rncan.gc.ca)*

---

## Outputs (default names)

### Step 1

- `data/processed/fireYear_1972to2024.tif`

### Step 2

- `data/processed/last_upto_1985.tif`  
- `data/processed/last_upto_2000.tif`  
- `data/processed/last_upto_2020.tif`  
- `data/processed/stand_age_1985_hybrid.tif`  
- `data/processed/stand_age_2000_hybrid.tif`  
- `data/processed/stand_age_2020_hybrid.tif`

### Step 3 (optional)

- `data/processed/stand_age_category_validOnly_1985.tif`  
- `data/processed/stand_age_category_validOnly_2000.tif`  
- `data/processed/lost_due_to_postT_1985.tif`  
- `data/processed/lost_due_to_postT_2000.tif`  
- `data/processed/category_lost_summary.csv`

### Step 4

- `data/processed/stand_age_1985_final.tif`  
- `data/processed/stand_age_2000_final.tif`

---

## Notes / troubleshooting

- The scripts include strict geometry checks (CRS/extent/resolution) to ensure all rasters align to the SCANFI template grid.
- For performance, consider putting `proj_root` somewhere with a lot of space and (optionally) increasing GDAL cache limits in the scripts (already set to 2048 MB in env vars).
- The scripts write Cloud/ArcGIS-friendly GeoTIFFs with tiling + LZW compression.

---

## Notes on adapting target years

This project is currently configured to generate stand-age rasters for **1985** and **2000** (plus a strict-0 hybrid **2020** layer used for back-calculation and forest masking). If you want stand-age outputs for different target years, you can adapt the workflow with the same overall approach.

To produce an age layer for a new target year **T** (e.g., 1995), you’ll need the same types of inputs already used in this project:

- A template / reference raster grid (same resolution/extent/projection as all outputs)
- A 2020 age raster (used for back-calculation where there is no direct disturbance history at year T)
- A disturbance history that can be rasterized into a “last stand-replacing disturbance year ≤ T” layer

If an external “age at year X” product exists (like the external 1985 age file used here), you can optionally use it as a gap-fill source in the final step. Otherwise you can skip that type of gap-fill logic.

### Brief how-to for adapting target years

1. **MASTER config (`R/00_MASTER_run_all.R`)**
   - Define new output filenames in `config` based on new target year T (e.g., `stand_age_1995_hybrid.tif`, `last_upto_1995.tif`).

2. **Step 2 (`R/02_infer_age_1985_2000.R`)**
   - Use the same logic to build a new `last_upto_T.tif` file with your new target year T and compute `stand_age_T_hybrid.tif` using `compute_age_T(T_cutoff = T, ...)`.

   **Note on CanLaD interval files**
   - The `data/raw/canlad_intervals/` folder contains CanLaD `up_to_<year>` rasters (year + code) available at **5-year intervals** (e.g., 1985, 1990, 1995, …, 2020).
   - If your target year T is a **multiple of 5** (e.g., 1995, 2010, 2020), you can use the matching CanLaD `up_to_T` raster pair directly (year + code).
   - If your target year T is **not** a multiple of 5 (e.g., 1993, 2001), there is no exact `up_to_T` CanLaD product in this folder. You will need to create an `up_to_T` layer yourself (e.g., by filtering/deriving from the nearest available 5‑year product) before running Step 2 for that year.

3. **Step 4 (`R/04_fill_age_1985_and_2000_with_external1985.R`)**
   - This step is optional and year-specific. Its purpose is to fill remaining empty pixels using an external age layer to provide the best possible coverage.
   - If you want a `final` product for a new target year T, decide whether you have an appropriate external fill source (or whether the hybrid output from Step 2 is sufficient).
   - If you don’t have an external product for the target year, you can either skip Step 4 entirely, or modify Step 4 to fill using a different external dataset that makes sense for your T.
