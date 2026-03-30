# ==========================================================================================================================
# MASTER WORKFLOW — Interpret stand age at 1985/2000 (+ hybrid 2020) and finalize outputs
# ==========================================================================================================================
# This script centralizes ALL user inputs and runs the numbered steps in 
# order by sourcing their scripts.
#
# This MASTER script:
#   - Sets a portable project root (no hard-coded paths)
#   - Collects ALL user-editable settings into `config`
#   - Validates REQUIRED RAW INPUTS exist in data/raw
#   - Creates runtime folders (data/processed, temp)
#   - Routes raster temp files to <root>/temp (terra/raster)
#   - Sources:
#       R/00_functions.R
#       R/01_fireYear_creation.R
#       R/02_infer_age_1985_2000.R
#       R/03_OPTIONAL_infer_stand_age_categories.R  (optional)
#       R/04_fill_age_1985_and_2000_with_external1985.R
#
# DETAILED DESCRIPTIONS OF EACH STEP =======================================================================================
#
# STEP 1 — Create a fire-year raster aligned to the SCANFI template
#   Goal:
#     Rasterize NBAC fire polygons to the SCANFI template grid; if multiple years
#     overlap the same cell, keep the most recent year (fun="max").
#   Inputs:
#     [RAW]  data/raw/fire/NBAC_1972to2024_20250506.shp (+ sidecars)
#     [RAW]  data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif   (template grid)
#   Outputs:
#     [DERIVED] data/processed/fireYear_1972to2024.tif
#
# STEP 2 — Infer stand age at 1985 & 2000; build hybrid age2020
#   Goal:
#     (a) Build last disturbance year rasters up to 1985/2000/2020 by combining
#         pre-CanLaD disturbance layers, CanLaD up_to_* layers, and fireYear.
#     (b) Compute hybrid stand-age rasters at 1985 and 2000 (exact where last<=T
#         exists; else safe back-calc from 2020 age if no post-T reset).
#     (c) Build a strict-0 hybrid age2020 layer.
#   Inputs:
#     [RAW]    data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif
#     [RAW]    data/raw/canlad_intervals/*.tif
#     [RAW]    data/raw/pre-canlad/*.tif
#     [DERIVED] data/processed/fireYear_1972to2024.tif          (from Step 1)
#   Outputs:
#     [DERIVED] data/processed/last_upto_1985.tif
#     [DERIVED] data/processed/last_upto_2000.tif
#     [DERIVED] data/processed/last_upto_2020.tif
#     [DERIVED] data/processed/stand_age_1985_hybrid.tif
#     [DERIVED] data/processed/stand_age_2000_hybrid.tif
#     [DERIVED] data/processed/stand_age_2020_hybrid.tif
#
# STEP 3 (OPTIONAL) — Categories + lost-due-to-postT reset
#   Goal:
#     Build provenance/category rasters (exact vs back-calc) on the valid-age domain,
#     plus masks of pixels that are valid forest in 2020 but "lost" at 1985/2000 due
#     to post-T resets.
#   Inputs:
#     [DERIVED] last_upto_*.tif and stand_age_*_hybrid.tif (from Step 2)
#     [RAW]     data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif
#   Outputs:
#     [DERIVED] data/processed/stand_age_category_validOnly_1985.tif
#     [DERIVED] data/processed/stand_age_category_validOnly_2000.tif
#     [DERIVED] data/processed/lost_due_to_postT_1985.tif
#     [DERIVED] data/processed/lost_due_to_postT_2000.tif
#     [DERIVED] data/processed/category_lost_summary.csv
#
# STEP 4 — Final gap-fill using external 1985 (+15 for year 2000)
#   Goal:
#     Fill gaps in hybrid 1985 and hybrid 2000 using an external 1985 age product,
#     producing final 1985 and 2000 age rasters.
#   Inputs:
#     [RAW]     data/raw/SCANFI_att_age_S_1985_v1_1.tif
#     [DERIVED] data/processed/stand_age_2020_hybrid.tif         (from Step 2)
#     [DERIVED] data/processed/last_upto_1985.tif                (from Step 2)
#     [DERIVED] data/processed/last_upto_2000.tif                (from Step 2)
#     [DERIVED] data/processed/last_upto_2020.tif                (from Step 2)
#     [DERIVED] data/processed/stand_age_1985_hybrid.tif         (from Step 2)
#     [DERIVED] data/processed/stand_age_2000_hybrid.tif         (from Step 2)
#   Outputs:
#     [DERIVED] data/processed/stand_age_1985_final.tif
#     [DERIVED] data/processed/stand_age_2000_final.tif
#
# REQUIRED RAW INPUTS (MUST ALREADY EXIST BEFORE RUNNING) ==================================================================
## These files are NOT created by the scripts — they must be stored in data/raw prior to running
#
#  A) Template / 2020 age raster (used for grid alignment AND age2020 input)
#     - data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif
#
#  B) Fire polygons shapefile (with all sidecars)
#     - data/raw/fire/NBAC_1972to2024_20250506.shp
#       + .dbf, .shx, .prj (and any other sidecar files)
#
#  C) CanLaD disturbance interval rasters (ALL required .tif files)
#     - data/raw/canlad_intervals/*.tif
#     NOTE: Step 2 will ingest EVERY .tif in this folder. Do not put unrelated rasters here.
#
#  D) Pre-CanLaD disturbance rasters (ALL required .tif files)
#     - data/raw/pre-canlad/*.tif
#     NOTE: Step 2 will ingest EVERY .tif in this folder. Do not put unrelated rasters here.
#
#  E) External 1985 age raster used for final gap-fill
#     - data/raw/SCANFI_att_age_S_1985_v1_1.tif
#
# OUTPUTS (CREATED BY THE WORKFLOW) ========================================================================================
#
# Everything created by the scripts is written into:
#   - data/processed/   (final + intermediate rasters)
#   - temp/             (scratch files; safe to delete anytime)
#

# 0) SET PORTABLE PROJECT ROOT =============================================================================================

get_proj_root <- function() {
  
  # 1) If running in RStudio, derive from this MASTER file location
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    
    p <- rstudioapi::getSourceEditorContext()$path
    if (!is.null(p) && nzchar(p)) {
      # MASTER lives in <root>/R/, so project root is one level up
      return(normalizePath(file.path(dirname(p), ".."), winslash = "/", mustWork = TRUE))
    }
  }
  
  # 2) If running via source("R/00_MASTER_run_all.R"), use the sourcing file path
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile) && nzchar(ofile)) {
    return(normalizePath(file.path(dirname(ofile), ".."), winslash = "/", mustWork = TRUE))
  }
  
  # 3) Fallback: current working directory (last resort)
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

proj_root <- get_proj_root()
message("Project root: ", proj_root)


# 1) USER INPUTS (ONLY EDIT IF YOUR FILENAMES/FOLDERS DIFFER) ==============================================================

# In most cases, you should NOT need to touch anything here if you keep the provided folder structure + file names

# Typical edits:
#   - run_optional_step3 = TRUE/FALSE
#   - update *_rel paths if your raw file names differ

config <- list(
  # Root (auto-detected; do not change unless you want to force it)
  proj_root = proj_root,
  
  # Common directories (relative to proj_root)
  processed_dir_rel = "data/processed",
  temp_dir_rel      = "temp",
  
  # RAW inputs
  template_raster_rel = "data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif",
  age2020_raster_rel  = "data/raw/SCANFI_att_TIDO_age_SW_2020_v1.tif",
  
  step1_fire_shp_rel  = "data/raw/fire/NBAC_1972to2024_20250506.shp",
  
  canlad_dir_rel      = "data/raw/canlad_intervals",
  pre_canlad_dir_rel  = "data/raw/pre-canlad",
  
  step4_external_age1985_rel = "data/raw/SCANFI_att_age_S_1985_v1_1.tif",
  
  # Derived outputs (relative to proj_root)
  step1_fireYear_out_rel = "data/processed/fireYear_1972to2024.tif",
  
  # Step 2 outputs (filenames inside data/processed/)
  step2_last_upto_1985_name = "last_upto_1985.tif",
  step2_last_upto_2000_name = "last_upto_2000.tif",
  step2_last_upto_2020_name = "last_upto_2020.tif",
  step2_stand_age_1985_name = "stand_age_1985_hybrid.tif",
  step2_stand_age_2000_name = "stand_age_2000_hybrid.tif",
  step2_stand_age_2020_name = "stand_age_2020_hybrid.tif",
  
  # Step 3 (optional)
  run_optional_step3 = FALSE,
  
  # Step 4 outputs (filenames inside data/processed/)
  step4_stand_age_1985_final_name = "stand_age_1985_final.tif",
  step4_stand_age_2000_final_name = "stand_age_2000_final.tif"
)


# 2) INTERNAL WIRING (DO NOT EDIT) =========================================================================================

# Build commonly used absolute paths once
config$processed_dir   <- file.path(config$proj_root, config$processed_dir_rel)
config$temp_dir        <- file.path(config$proj_root, config$temp_dir_rel)

config$template_raster <- file.path(config$proj_root, config$template_raster_rel)
config$age2020_raster  <- file.path(config$proj_root, config$age2020_raster_rel)

config$step1_fire_shp     <- file.path(config$proj_root, config$step1_fire_shp_rel)
config$step1_fireYear_out <- file.path(config$proj_root, config$step1_fireYear_out_rel)

config$canlad_dir     <- file.path(config$proj_root, config$canlad_dir_rel)
config$pre_canlad_dir <- file.path(config$proj_root, config$pre_canlad_dir_rel)

config$external_age1985 <- file.path(config$proj_root, config$step4_external_age1985_rel)

# Create runtime folders (processed + temp)
dir.create(config$processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(config$temp_dir,      recursive = TRUE, showWarnings = FALSE)

# Route intermediate raster temp files to the project temp folder (portable)
if (requireNamespace("terra", quietly = TRUE)) {
  terra::terraOptions(tempdir = config$temp_dir)
}
if (requireNamespace("raster", quietly = TRUE)) {
  raster::rasterOptions(tmpdir = config$temp_dir)
}


# 3) VALIDATE REQUIRED RAW INPUTS (MUST ALREADY EXIST) =====================================================================

stop_missing <- function(path, label) {
  stop(
    paste0(
      "\nMissing REQUIRED RAW INPUT: ", label,
      "\nExpected at: ", path,
      "\n\nPlace this file in data/raw (or update config$..._rel to match your filename).\n"
    ),
    call. = FALSE
  )
}

# A) Template + age2020 raster
if (!file.exists(config$template_raster)) stop_missing(config$template_raster, "Template raster (config$template_raster_rel)")
if (!file.exists(config$age2020_raster))  stop_missing(config$age2020_raster,  "Age2020 raster (config$age2020_raster_rel)")

# B) Fire shapefile (+ key sidecars)
if (!file.exists(config$step1_fire_shp)) stop_missing(config$step1_fire_shp, "Fire shapefile .shp (config$step1_fire_shp_rel)")
base_shp <- sub("\\.shp$", "", config$step1_fire_shp, ignore.case = TRUE)
sidecars <- c(".dbf", ".shx", ".prj")
missing_sidecars <- sidecars[!file.exists(paste0(base_shp, sidecars))]
if (length(missing_sidecars) > 0) {
  stop(
    paste0(
      "\nMissing REQUIRED shapefile sidecar(s): ", paste(missing_sidecars, collapse = ", "),
      "\nExpected alongside: ", config$step1_fire_shp,
      "\n\nEnsure the full shapefile set is present (.shp + .dbf + .shx + .prj).\n"
    ),
    call. = FALSE
  )
}

# C) CanLaD & pre-CanLaD directories (must exist and contain .tif)
if (!dir.exists(config$canlad_dir)) stop_missing(config$canlad_dir, "CanLaD directory (config$canlad_dir_rel)")
if (!dir.exists(config$pre_canlad_dir)) stop_missing(config$pre_canlad_dir, "Pre-CanLaD directory (config$pre_canlad_dir_rel)")

canlad_tifs <- list.files(config$canlad_dir, pattern = "\\.tif$", full.names = TRUE)
pre_tifs    <- list.files(config$pre_canlad_dir, pattern = "\\.tif$", full.names = TRUE)

if (length(canlad_tifs) == 0) {
  stop(
    paste0(
      "\nNo .tif files found in: ", config$canlad_dir,
      "\nStep 2 expects CanLaD interval rasters in this folder.\n"
    ),
    call. = FALSE
  )
}
if (length(pre_tifs) == 0) {
  stop(
    paste0(
      "\nNo .tif files found in: ", config$pre_canlad_dir,
      "\nStep 2 expects pre-CanLaD disturbance rasters in this folder.\n"
    ),
    call. = FALSE
  )
}

# E) External 1985 age raster
if (!file.exists(config$external_age1985)) stop_missing(config$external_age1985, "External 1985 age raster (config$step4_external_age1985_rel)")

message("\nRAW INPUT CHECK: OK\n")


# 4) RUN WORKFLOW (DO NOT EDIT) ===========================================================================================

# Ensure output + temp dirs exist
dir.create(file.path(config$proj_root, config$processed_dir_rel), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(config$proj_root, config$temp_dir_rel),      recursive = TRUE, showWarnings = FALSE)

# Source functions first (defines all custom helper/build functions)
source(file.path(config$proj_root, "R/00_functions.R"), local = .GlobalEnv)

## RUN STEP 1: Create a fire-year raster aligned to the SCANFI template ---------------------------------------------------
cat("\n=== Running STEP 1 ===\n")
source(file.path(config$proj_root, "R/01_fireYear_creation.R"), local = .GlobalEnv)

## RUN STEP 2: Infer stand age at 1985 & 2000; build hybrid age2020 -------------------------------------------------------
cat("\n=== Running STEP 2 ===\n")
# NOTE: this step uses 'terra' package only, make sure 'raster' is not loaded!
source(file.path(config$proj_root, "R/02_infer_age_1985_2000.R"), local = .GlobalEnv)

## RUN STEP 3 - OPTIONAL: Inspect categories + lost-due-to-postT reset ----------------------------------------------------
if (isTRUE(config$run_optional_step3)) {
  cat("\n=== Running STEP 3 (OPTIONAL) ===\n")
  source(file.path(config$proj_root, "R/03_OPTIONAL_infer_stand_age_categories.R"), local = .GlobalEnv)
} else {
  cat("\n=== Skipping STEP 3 (OPTIONAL) ===\n")
}

## RUN STEP 4: Final gap-fill using external 1985 (+15 for year 2000) -----------------------------------------------------
cat("\n=== Running STEP 4 ===\n")
source(file.path(config$proj_root, "R/04_fill_age_1985_and_2000_with_external1985.R"), local = .GlobalEnv)

cat("\nALL DONE.\n")

