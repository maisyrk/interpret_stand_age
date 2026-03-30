# =================================================================================
# STEP 4 — Fill 1985 & 2000 age gaps using external 1985 (and +15 for year 2000)
# =================================================================================
#
# Fill gaps at 1985 (with external 1985) and at 2000 (with external 1985 + 15)
# Provenance categories: 1=exact_from_last, 2=backcalc_from_2020, 4=external_1985_fill, NA=invalid


# 0) Paths & temp routing =========================================================
stopifnot(exists("config"))

proj_root <- normalizePath(config$proj_root,
                           winslash = "/", mustWork = TRUE)
dir_raw  <- file.path(proj_root, dirname(config$age2020_raster_rel))
dir_proc <- file.path(proj_root, config$processed_dir_rel)
dir.create(dir_proc, showWarnings = FALSE, recursive = TRUE)

# Inputs
path_age1985_ext <- file.path(proj_root, config$step4_external_age1985_rel) # external 1985
path_age2020     <- file.path(dir_proc, config$step2_stand_age_2020_name) # hybrid 2020 (FIXED) layer
path_lu20        <- file.path(dir_proc, config$step2_last_upto_2020_name)
path_lu85        <- file.path(dir_proc, config$step2_last_upto_1985_name)
path_lu00        <- file.path(dir_proc, config$step2_last_upto_2000_name)
path_age85_h     <- file.path(dir_proc, config$step2_stand_age_1985_name)   # hybrid 1985
path_age00_h     <- file.path(dir_proc, config$step2_stand_age_2000_name)   # hybrid 2000

# Outputs
path_age85_final <- file.path(dir_proc, config$step4_stand_age_1985_final_name)
path_age00_final <- file.path(dir_proc, config$step4_stand_age_2000_final_name)

# Temp routing (project-local)
proj_tmp <- file.path(proj_root, config$temp_dir_rel)
dir.create(proj_tmp, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(TMPDIR = proj_tmp, TEMP = proj_tmp, TMP = proj_tmp,
           CPL_TMPDIR = proj_tmp, OGR_TMPDIR = proj_tmp,
           PROJ_USER_WRITABLE_DIR = proj_tmp, R_GDAL_CACHEMAX = "2048")

library(terra)
# (Helper functions are defined in R/00_functions.R)

terra::terraOptions(tempdir = proj_tmp, memfrac = 0.7)
cat("terra tmp:", terra::terraOptions()$tempdir, "\n")
cat("R tmp   :", tempdir(), "\n")

# 1) Load rasters & sanity checks =================================================
stopifnot(file.exists(path_age1985_ext),
          file.exists(path_age2020),
          file.exists(path_lu20), file.exists(path_lu85), file.exists(path_lu00),
          file.exists(path_age85_h), file.exists(path_age00_h))

age2020 <- rast(path_age2020)     ; names(age2020) <- "age2020"
lu20    <- rast(path_lu20)        ; names(lu20)    <- "last_<=2020"
lu85    <- rast(path_lu85)        ; names(lu85)    <- "last_<=1985"
lu00    <- rast(path_lu00)        ; names(lu00)    <- "last_<=2000"
age85_h <- rast(path_age85_h)     ; names(age85_h) <- "age1985_hybrid"
age00_h <- rast(path_age00_h)     ; names(age00_h) <- "age2000_hybrid"
age85_x <- rast(path_age1985_ext) ; names(age85_x) <- "age1985_external"

# Geometry: everything must match age2020 template
for (r in list(lu20, lu85, lu00, age85_h, age00_h, age85_x)) {
  stopifnot(crs(r) == crs(age2020), ext(r) == ext(age2020), all(res(r) == res(age2020)))
}
cat("Geometry checks passed.\n")

# 2) Rebuild 1985 final ===========================================================
counts85 <- build_age1985_final(path_age85_final)
age85_final <- rast(path_age85_final)

# 3) Rebuild 2000 final ===========================================================
# Fills ANY NA in hybrid-2000 with (external 1985 + 15) regardless of 2020 forest, but:
#  - Guard A: keep external-1985 == 0 only when lu85 == 1985; otherwise (<=0) treated as NA
#  - Guard B: zero at 2000 is only allowed when lu00 == 2000; else zero -> NA
counts00 <- build_age2000_final_optB_guarded_true0(path_age00_final)
age00_final <- rast(path_age00_final)


# 4) Quick check ==================================================================

# A) No unbacked zeros at 2000:
z_total  <- global(!is.na(age00_final) & age00_final == 0, "sum", na.rm=TRUE)[[1]]
z_backed <- global(!is.na(age00_final) & age00_final == 0 & !is.na(lu00) & lu00 == 2000, "sum", na.rm=TRUE)[[1]]
cat("Zeros @2000 — total:", z_total, " backed_by_lu00==2000:", z_backed,
    " (unbacked should be 0)\n")

# B) Coverage vs 1985 (optional; requires age85_final if you already have it on disk)
if (file.exists(path_age85_final)) {
  age85_final <- rast(path_age85_final)
  n85 <- global(!is.na(age85_final), "sum", na.rm=TRUE)[[1]]
  n00 <- global(!is.na(age00_final), "sum", na.rm=TRUE)[[1]]
  cat("Valid px — 1985:", format(n85, big.mark=","), "  2000:", format(n00, big.mark=","), "\n")
}



# ## 1985 AND 2020 LOOK SIMILAR, CHECKING THEY ARENT THE SAME:
# 
# library(terra)
# 
# # Load your raster layers
# r1 <- age85_final
# r2 <- age00_final
# r3 <- if (exists("age20_final")) age20_final else age2020
# 
# # This compares values cell-by-cell and returns a logical raster
# diff_raster <- r1 != r3
# 
# # Check if any cell is TRUE (i.e., values differ)
# has_diff <- global(diff_raster, fun = "max", na.rm = TRUE)[1]
# 
# if (has_diff > 0) {
#   print("Rasters are NOT equal in values.")
# } else {
#   print("Rasters have identical values.")
# }
