# ===============================================================================
# STEP 3 (OPTIONAL) — Build provenance/category rasters and 'lost due to post‑T reset' masks
# ===============================================================================

# 0) Paths & temp routing =======================================================
stopifnot(exists("config"))

proj_root <- normalizePath(config$proj_root,
                           winslash = "/", mustWork = TRUE)
dir_raw  <- file.path(proj_root, dirname(config$age2020_raster_rel))
dir_proc <- file.path(proj_root, config$processed_dir_rel)
dir.create(dir_proc, showWarnings = FALSE, recursive = TRUE)

# Keep temps inside the project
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

# 1) Inputs =====================================================================
path_age2020 <- file.path(proj_root, config$age2020_raster_rel)
path_lu20    <- file.path(dir_proc, config$step2_last_upto_2020_name)
path_lu85    <- file.path(dir_proc, config$step2_last_upto_1985_name)
path_lu00    <- file.path(dir_proc, config$step2_last_upto_2000_name)
path_age85   <- file.path(dir_proc, config$step2_stand_age_1985_name)
path_age00   <- file.path(dir_proc, config$step2_stand_age_2000_name)

stopifnot(file.exists(path_age2020), file.exists(path_lu20),
          file.exists(path_lu85),    file.exists(path_lu00),
          file.exists(path_age85),   file.exists(path_age00))

age2020 <- rast(path_age2020)
lu20    <- rast(path_lu20)
lu85    <- rast(path_lu85)
lu00    <- rast(path_lu00)
age85   <- rast(path_age85)
age00   <- rast(path_age00)

# Geometry sanity (CRS, extent, resolution)
for (r in list(lu20, lu85, lu00, age85, age00)) {
  stopifnot(crs(r) == crs(age2020), ext(r) == ext(age2020), all(res(r) == res(age2020)))
}
cat("Geometry checks passed.\n")


# 2) "Lost due to post-T reset" masks (strict-0 forest domain) ==================
# Forest (strict-0) := (age2020 > 1) OR (!is.na(last_upto_2020))
# Lost := forest & is.na(ageT_hybrid) & (last_upto_2020 > T)

# Build rasters
cat85_path  <- file.path(dir_proc, "stand_age_category_validOnly_1985.tif")
cat00_path  <- file.path(dir_proc, "stand_age_category_validOnly_2000.tif")
lost85_path <- file.path(dir_proc, "lost_due_to_postT_1985.tif")
lost00_path <- file.path(dir_proc, "lost_due_to_postT_2000.tif")

cat85 <- write_category_validOnly(1985, path_age85, path_lu85, path_lu20, cat85_path)
cat00 <- write_category_validOnly(2000, path_age00, path_lu00, path_lu20, cat00_path)

lost85 <- write_lost_mask(1985, path_age85, path_lu20, path_age2020, lost85_path, min_age_as_forest = 1)
lost00 <- write_lost_mask(2000, path_age00, path_lu20, path_age2020, lost00_path, min_age_as_forest = 1)

# 3) Summaries ==================================================================
# Logic: 
#       (A) Categories on valid-age domain (only levels 1 & 2)
#       (B) Lost due to post-T reset among forest (strict-0 forest domain)

sum_cat85  <- summarize_categories(cat85_path, age85)
sum_cat00  <- summarize_categories(cat00_path, age00)
sum_lost85 <- summarize_lost(lost85_path, path_age2020, path_lu20)
sum_lost00 <- summarize_lost(lost00_path, path_age2020, path_lu20)

print(sum_cat85); print(sum_cat00)
print(sum_lost85); print(sum_lost00)

summary_df <- rbind(
  cbind(T = 1985, type = "categories_validOnly", sum_cat85),
  cbind(T = 2000, type = "categories_validOnly", sum_cat00),
  cbind(T = 1985, type = "lost_among_forest",   sum_lost85),
  cbind(T = 2000, type = "lost_among_forest",   sum_lost00)
)
out_csv <- file.path(dir_proc, "category_lost_summary.csv")
write.csv(summary_df, out_csv, row.names = FALSE)
cat("Wrote:", out_csv, "\n")

cat("\nLegend:\n",
    "  stand_age_category_validOnly_*.tif: 1=exact_from_last, 2=backcalc_from_2020, NA=invalid age at T\n",
    "  lost_due_to_postT_*.tif: 1=valid forest pixel lost at T due to post-T reset; 0=not lost\n", sep = "")

