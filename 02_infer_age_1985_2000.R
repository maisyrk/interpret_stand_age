# =============================================================================
# STEP 2 — Infer stand age at 1985/2000 and build hybrid 2020 age (Canada-wide, 30 m)
# =============================================================================
# NOTE: function definitions were moved to R/00_functions.R and 
#       paths are provided by `config`.


# Interpret Stand Age at 1985 & 2000 (Canada-wide, 30 m)

# 0: SET TEMP, LIBRARIES, PATHS ===============================================================================
# Route ALL temps to project temp, then load terra
stopifnot(exists("config"))

proj_root  <- normalizePath(config$proj_root, winslash = "/", mustWork = TRUE)
project_tmp <- file.path(proj_root, config$temp_dir_rel)
dir.create(project_tmp, recursive = TRUE, showWarnings = FALSE)

Sys.setenv(
  TMPDIR = project_tmp, TEMP = project_tmp, TMP = project_tmp,
  CPL_TMPDIR = project_tmp, OGR_TMPDIR = project_tmp,
  PROJ_USER_WRITABLE_DIR = project_tmp, R_GDAL_CACHEMAX = "2048"
)

library(terra)
terra::terraOptions(tempdir = project_tmp, memfrac = 0.7)

cat("terra tempdir : ", terra::terraOptions()$tempdir, "\n", sep = "")
cat("R tempdir()   : ", tempdir(), "\n", sep = "")

path_age2020 <- file.path(proj_root, config$age2020_raster_rel)
dir_canlad   <- file.path(proj_root, config$canlad_dir_rel)
dir_pre      <- file.path(proj_root, config$pre_canlad_dir_rel)
path_fire    <- file.path(proj_root, config$step1_fireYear_out_rel)
out_dir      <- file.path(proj_root, config$processed_dir_rel)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

canlad_files <- list.files(dir_canlad, pattern = "\\.tif$", full.names = TRUE)
pre_files    <- list.files(dir_pre,    pattern = "\\.tif$", full.names = TRUE)

## CONSTANTS / ASSUMPTIONS ----------------------------------------------------------------------------------
standReplacingCodes <- c(2L, 3L)   # 2 = fire, 3 = harvest
year_bounds <- list(
  pre = c(1965, 1984), canlad_1985 = c(1965, 1985), canlad_2000 = c(1985, 2000),
  canlad_2020 = c(1985, 2020), fire = c(1972, 2024)
)
## NA encoding choices for ArcGIS-friendly output
AGE_DATATYPE <- "INT2U"   # unsigned 16-bit ages
AGE_NAFLAG   <- 65535     # NoData value for UINT16; if INT2S use -32768


# 1. LOAD TEMPLATE + PRODUCTS ============================================================================
age2020 <- rast(path_age2020); names(age2020) <- "age2020"

pre_type <- rast(pre_files[grepl("disturbanceType\\.tif$", pre_files)])
pre_year <- rast(pre_files[grepl("disturbanceYear\\.tif$", pre_files)])
names(pre_type) <- "pre_type"; names(pre_year) <- "pre_year"

fireYear <- rast(path_fire); names(fireYear) <- "fireYear"

# CanLaD pairs (raw; no mask)
cl_1985 <- find_canlad_pair(1985)
cl_2000 <- find_canlad_pair(2000)
cl_2020 <- find_canlad_pair(2020)

## GEOMETRY CHECKS ---------------------------------------------------------------------------------------
lapply(list(pre_type, pre_year, rast(cl_1985$year), rast(cl_1985$code),
            rast(cl_2000$year), rast(cl_2000$code), rast(cl_2020$year), rast(cl_2020$code),
            fireYear), chk_same)
cat("Geometry checks passed.\n")

canlad_code_1985 <- rast(cl_1985$code)
canlad_code_2000 <- rast(cl_2000$code)
canlad_code_2020 <- rast(cl_2020$code)

canlad_year_1985 <- rast(cl_1985$year)
canlad_year_2000 <- rast(cl_2000$year)
canlad_year_2020 <- rast(cl_2020$year)

# 2. LAST DISTURBANCE YEAR ≤ T ============================================================================
# Combines: pre-CanLaD (type 2/3), CanLaD up_to_T (code 2/3), and fireYear ≤ T
build_last_upto <- function(T_cutoff, cl_year, cl_code, out_name, chunk = 2048) {
  tf <- unique_target(file.path(out_dir, out_name))
  cat("Writing <= ", T_cutoff, " to temp: ", tf$tmp, "\n", sep = "")
  
  out <- rast(age2020); names(out) <- paste0("lastyr_<=", T_cutoff)
  terra::writeStart(out, filename = tf$tmp, overwrite = TRUE,
                    wopt = list(datatype = "INT2S",
                                gdal = c("COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES")))
  
  terra::readStart(pre_type); terra::readStart(pre_year)
  terra::readStart(cl_year);  terra::readStart(cl_code); terra::readStart(fireYear)
  on.exit({
    try(terra::readStop(pre_type), silent=TRUE); try(terra::readStop(pre_year), silent=TRUE)
    try(terra::readStop(cl_year),  silent=TRUE); try(terra::readStop(cl_code),  silent=TRUE)
    try(terra::readStop(fireYear), silent=TRUE); try(terra::writeStop(out),     silent=TRUE)
  }, add=TRUE)
  
  bs <- chunk_plan(age2020, chunk = chunk); nc <- ncol(age2020)
  for (i in seq_len(bs$n)) {
    r <- bs$row[i]; nr <- bs$nrows[i]
    pre_t <- terra::readValues(pre_type, row=r, nrows=nr, mat=FALSE)
    pre_y <- terra::readValues(pre_year, row=r, nrows=nr, mat=FALSE)
    ccode <- terra::readValues(cl_code,  row=r, nrows=nr, mat=FALSE)
    cyear <- terra::readValues(cl_year,  row=r, nrows=nr, mat=FALSE)
    fryr  <- terra::readValues(fireYear, row=r, nrows=nr, mat=FALSE)
    
    pre_vals <- ifelse(
      !is.na(pre_y) & pre_y >= 1965 & pre_y <= 1984 &
        !is.na(pre_t) & (pre_t %in% standReplacingCodes),
      pre_y, NA_real_
    )
    
    cl_vals <- ifelse(
      !is.na(cyear) & cyear >= 1985 & cyear <= T_cutoff &
        !is.na(ccode) & (ccode %in% standReplacingCodes),
      cyear, NA_real_
    )
    
    fire_vals <- ifelse(!is.na(fryr) & fryr >= 1972 & fryr <= T_cutoff, fryr, NA_real_)
    
    last <- pre_vals
    idx <- !is.na(cl_vals)   & (is.na(last) | cl_vals   > last); last[idx] <- cl_vals[idx]
    idx <- !is.na(fire_vals) & (is.na(last) | fire_vals > last); last[idx] <- fire_vals[idx]
    
    stopifnot(length(last) == nc * nr)
    terra::writeValues(out, last, r, nr)
    if (i %% 50 == 0 || i == bs$n) cat(sprintf("<=%s block %d/%d\n", T_cutoff, i, bs$n))
  }
  
  terra::writeStop(out)
  finalize_output(tf$tmp, tf$final)
  rast(tf$final)
}

last_yr_1985 <- build_last_upto(1985, canlad_year_1985, canlad_code_1985, config$step2_last_upto_1985_name)
last_yr_2000 <- build_last_upto(2000, canlad_year_2000, canlad_code_2000, config$step2_last_upto_2000_name)

last_yr_1985 <- rast(file.path(out_dir, config$step2_last_upto_1985_name))
last_yr_2000 <- rast(file.path(out_dir, config$step2_last_upto_2000_name))

# Build last_upto_2020 from disturbance records (Pre-CanLaD + CanLaD up_to_2020 + Fire)
last_yr_2020 <- build_last_upto(2020, canlad_year_2020, canlad_code_2020, config$step2_last_upto_2020_name)
names(last_yr_2020) <- "lastyr_<=2020"

rm(cl_1985, cl_2000, cl_2020)

# 3. AGE AT T (STREAMED, with NAflag) =====================================================================
# Logic:
#   exact: last_≤T known            -> age_T = T - last_≤T
#   back : no last_≤T & no post-T   -> age_T = age2020 - (2020 - T)
#   else : (post-T reset)           -> NA (age unknown at T)
# ---- Builds hybrid age for a single T (exact from CanLaD; safe backfill from age2020)
compute_age_T <- function(
    T_cutoff,
    last_upto_T_path,        # CanLaD/fire last year ≤ T (pre+post stacks handled in its creation)
    last_upto_2020_path,     # CanLaD/fire last year ≤ 2020
    age2020_path,            # provided SCANFI age (years since last SRD in 2020)
    out_path,
    min_age_as_forest = 1,   # strict-0 mask threshold: age2020>1 or (<=1 & last_≤2020 exists)
    chunk = 2048
) {
  a20 <- rast(age2020_path); lT <- rast(last_upto_T_path); l20 <- rast(last_upto_2020_path)
  
  # Check geometry
  stopifnot(crs(lT)==crs(a20), crs(l20)==crs(a20),
            ext(lT)==ext(a20), ext(l20)==ext(a20),
            all(res(lT)==res(a20)), all(res(l20)==res(a20)))
  
  # Prepare output
  stamp   <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp <- file.path(dirname(out_path),
                       paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing HYBRID age ", T_cutoff, " to temp: ", out_tmp, "\n", sep="")
  out <- rast(a20); names(out) <- paste0("age", T_cutoff, "_hybrid")
  writeStart(out, filename=out_tmp, overwrite=TRUE,
             wopt=list(datatype="INT2U", NAflag=65535,
                       gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  
  readStart(a20); readStart(lT); readStart(l20)
  on.exit({
    try(readStop(a20),  silent=TRUE)
    try(readStop(lT),   silent=TRUE)
    try(readStop(l20),  silent=TRUE)
    try(writeStop(out), silent=TRUE)
  }, add=TRUE)
  
  nrows <- nrow(a20); ncols <- ncol(a20)
  starts <- seq(1, nrows, by=chunk)
  nrs    <- pmin(chunk, nrows - starts + 1)
  
  for (i in seq_along(starts)) {
    r <- starts[i]; nr <- nrs[i]
    a20_v <- readValues(a20, row=r, nrows=nr, mat=FALSE)   # SCANFI age in 2020
    lT_v  <- readValues(lT,  row=r, nrows=nr, mat=FALSE)   # last year ≤ T
    l20_v <- readValues(l20, row=r, nrows=nr, mat=FALSE)   # last year ≤ 2020
    
    # Strict-0 forest mask
    valid20 <- !is.na(a20_v) & ( (a20_v > min_age_as_forest) | (!is.na(l20_v)) )
    
    # Exact where CanLaD has ≤T
    age_exact <- rep(NA_real_, ncols*nr)
    has_exact <- !is.na(lT_v)
    age_exact[has_exact] <- T_cutoff - lT_v[has_exact]
    
    # Safe backfill for old undisturbed stands:
    # needs: valid forest in 2020; NO post-T reset; and a 2020 age present to back-calc
    postT <- !is.na(l20_v) & (l20_v > T_cutoff)
    back  <- valid20 & is.na(lT_v) & !postT & !is.na(a20_v)
    age_back <- rep(NA_real_, ncols*nr)
    age_back[back] <- a20_v[back] - (2020 - T_cutoff)
    
    # Merge, clamp to [0, 1000] just in case
    age_out <- ifelse(!is.na(age_exact), age_exact, age_back)
    age_out[age_out < 0] <- 0
    
    writeValues(out, age_out, r, nr)
    if (i %% 100 == 0 || i == length(starts)) cat(sprintf("age %s block %d/%d\n", T_cutoff, i, length(starts)))
  }
  
  writeStop(out); .finalize(out_tmp, out_path)
  rast(out_path)
}


# Paths used by compute_age_T() calls below (provided via config)
lu85_path    <- file.path(out_dir, config$step2_last_upto_1985_name)
lu00_path    <- file.path(out_dir, config$step2_last_upto_2000_name)
lu20_path    <- file.path(out_dir, config$step2_last_upto_2020_name)
age2020_path <- path_age2020

age85 <- compute_age_T(1985, lu85_path, lu20_path, age2020_path, file.path(out_dir, config$step2_stand_age_1985_name))
age00 <- compute_age_T(2000, lu00_path, lu20_path, age2020_path, file.path(out_dir, config$step2_stand_age_2000_name))

# 4. Build age2020 layer using disturbance layers and age2020 as backup (more accurate) ========================================

build_age2020_hybrid_strict0 <- function(
    last_upto_2020_path = file.path(out_dir, config$step2_last_upto_2020_name),
    age2020_path        = path_age2020,
    out_path            = file.path(out_dir, "stand_age_2020_hybrid.tif"),
    min_age_as_forest   = 1,      # strict-0 mask: treat age2020<=1 as non-forest unless l20 exists
    chunk               = 2048
){
  l20 <- rast(last_upto_2020_path)             # disturbance-derived last year ≤ 2020
  a20 <- rast(age2020_path)                    # SCANFI 2020 age
  
  # Geometry sanity
  stopifnot(crs(l20)==crs(a20), ext(l20)==ext(a20), all(res(l20)==res(a20)))
  
  # Prepare output (UINT16 with NAflag; if your viewer still shows NA as 0, switch to FLT4S)
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  stamp   <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp <- file.path(dirname(out_path),
                       paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing HYBRID age2020 (strict zeros) to temp: ", out_tmp, "\n", sep = "")
  
  out <- rast(a20); names(out) <- "age2020_hybrid"
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT2U", NAflag=65535,
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  
  readStart(l20); readStart(a20)
  on.exit({ try(readStop(l20),silent=TRUE); try(readStop(a20),silent=TRUE); try(writeStop(out),silent=TRUE) }, add=TRUE)
  
  nrows <- nrow(a20); ncols <- ncol(a20)
  starts <- seq(1, nrows, by = chunk); nrs <- pmin(chunk, nrows - starts + 1)
  
  kept0 <- 0L; dropped0 <- 0L
  for (i in seq_along(starts)) {
    r  <- starts[i]; nr <- nrs[i]
    L20 <- readValues(l20, row=r, nrows=nr, mat=FALSE)   # last year ≤ 2020
    A20 <- readValues(a20, row=r, nrows=nr, mat=FALSE)   # SCANFI age at 2020
    
    # Exact CanLaD/Fire age where available
    age_exact <- rep(NA_real_, ncols*nr)
    ok <- !is.na(L20)
    age_exact[ok] <- 2020 - L20[ok]
    
    # Strict-0 forest mask for SCANFI fill
    valid20 <- !is.na(A20) & ( (A20 > min_age_as_forest) | ok )
    
    # Merge: prefer exact; else SCANFI (only on valid20); else NA
    age_out <- ifelse(!is.na(age_exact), age_exact,
                      ifelse(valid20, A20, NA_real_))
    
    # Keep zero ONLY where last_≤2020 == 2020; elsewhere turn zero -> NA
    zero  <- !is.na(age_out) & (age_out == 0)
    keep0 <- ok & (L20 == 2020)
    dropped0 <- dropped0 + sum(zero & !keep0)
    kept0    <- kept0    + sum(zero &  keep0)
    age_out[ zero & !keep0 ] <- NA
    
    writeValues(out, age_out, r, nr)
    if (i %% 100 == 0 || i == length(starts))
      cat(sprintf("age2020 block %d/%d | zeros kept:%d dropped:%d (cum)\n", i, length(starts), kept0, dropped0))
  }
  
  writeStop(out)
  # finalize (temp -> final), clean stale sidecars to avoid readers seeing old pyramids
  sfx <- c("", ".aux.xml", ".ovr", ".xml")
  invisible(lapply(paste0(out_path, sfx), function(p) if (file.exists(p)) try(unlink(p, force=TRUE), silent=TRUE)))
  ok <- try(file.rename(out_tmp, out_path), silent=TRUE)
  if (inherits(ok, "try-error") || isFALSE(ok)) { file.copy(out_tmp, out_path, overwrite=TRUE); unlink(out_tmp, force=TRUE) }
  cat("Wrote: ", out_path, "\n", sep="")
  rast(out_path)
}

age20_h <- build_age2020_hybrid_strict0()

# 5. Quick sanity check ====================================================================================================
age20_h <- rast(file.path(out_dir, "stand_age_2020_hybrid.tif"))
l20     <- rast(file.path(out_dir, config$step2_last_upto_2020_name))
a20     <- rast(path_age2020)

# Zero pixels must be backed by l20==2020
count_zeros <- function(age, l20, chunk=4096){
  n0 <- 0; n0_true <- 0; n0_bogus <- 0
  n <- nrow(age); S <- seq(1,n,by=chunk)
  for (s in S){
    v <- readValues(age, row=s, nrows=min(chunk, n - s + 1), mat=FALSE)
    y <- readValues(l20, row=s, nrows=min(chunk, n - s + 1), mat=FALSE)
    z <- !is.na(v) & v==0
    t0 <- z & !is.na(y) & y==2020
    n0      <- n0      + sum(z)
    n0_true <- n0_true + sum(t0)
    n0_bogus<- n0_bogus+ sum(z & !t0)
  }
  c(total_zeros=n0, true_zeros=n0_true, bogus_zeros=n0_bogus)
}

# 2) Confirm NA handling is embedded in file (UINT16 with NAflag)
cat("NAflag age20_h: ", terra::NAflag(age20_h), "\n", sep="")



