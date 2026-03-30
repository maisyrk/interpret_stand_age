# =============================================================================
# 00_functions.R
# =============================================================================
# Custom functions extracted from the original numbered scripts.
# Organized by STEP for readability.
#
# IMPORTANT:
# - This file contains ONLY function definitions.
# - Any driver code / QA checks / runtime logic remains in the step scripts.
# =============================================================================


#############################################################################
# STEP 2 — Infer stand age (1985/2000) + build hybrid age2020
#############################################################################

chunk_plan <- function(x, chunk = 2048) {
  n <- terra::nrow(x); starts <- seq(1, n, by = chunk); nrows <- pmin(chunk, n - starts + 1)
  list(n = length(starts), row = starts, nrows = nrows)
}

find_canlad_pair <- function(target_year) {
  ypat  <- paste0("year_up_to_", target_year, "\\.tif$")
  cpat  <- paste0("code_up_to_", target_year, "\\.tif$")
  yfile <- canlad_files[grepl(ypat, basename(canlad_files))]
  cfile <- canlad_files[grepl(cpat, basename(canlad_files))]
  if (length(yfile) != 1 || length(cfile) != 1)
    stop("Missing CanLaD pair for up_to_", target_year)
  list(year = yfile, code = cfile)
}

unique_target <- function(final_path) {
  dir.create(dirname(final_path), recursive = TRUE, showWarnings = FALSE)
  stamp   <- format(Sys.time(), "%Y%m%d%H%M%S")
  tmpfile <- file.path(dirname(final_path),
                       paste0(tools::file_path_sans_ext(basename(final_path)), "_", stamp, ".tif"))
  list(tmp = tmpfile, final = final_path)
}

finalize_output <- function(tmp, final) {
  sfx <- c("", ".aux.xml", ".ovr", ".xml")
  invisible(lapply(paste0(final, sfx), function(p) if (file.exists(p)) 
    try(unlink(p, force=TRUE), silent=TRUE)))
  ok <- try(file.rename(tmp, final), silent = TRUE)
  if (inherits(ok, "try-error") || isFALSE(ok)) {
    file.copy(tmp, final, overwrite = TRUE); unlink(tmp, force = TRUE)
  }
  cat("Wrote: ", final, "\n", sep = "")
}

chk_same <- function(x) {
  stopifnot(crs(x) == crs(age2020), all(res(x) == res(age2020)), ext(x) == ext(age2020))
}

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
  
  # Geometry sanity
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

build_age2020_hybrid_strict0 <- function(
    last_upto_2020_path = file.path(out_dir, "last_upto_2020.tif"),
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



#############################################################################
# STEP 3 (OPTIONAL) — Categories + lost-due-to-postT reset diagnostics
#############################################################################

.finalize <- function(tmp, final) {
  dir.create(dirname(final), recursive = TRUE, showWarnings = FALSE)
  sfx <- c("", ".aux.xml", ".ovr", ".xml")
  invisible(lapply(paste0(final, sfx), function(p) if (file.exists(p)) try(unlink(p, force=TRUE), silent=TRUE)))
  ok <- try(file.rename(tmp, final), silent=TRUE)
  if (inherits(ok, "try-error") || isFALSE(ok)) { file.copy(tmp, final, overwrite=TRUE); unlink(tmp, force=TRUE) }
  cat("Wrote:", final, "\n")
}

.plan <- function(r, chunk = 2048) {
  n <- nrow(r); s <- seq(1, n, by = chunk); data.frame(row = s, nrows = pmin(chunk, n - s + 1))
}

pix_ha <- function(r) prod(res(r)) / 1e4

# ---- 3) Category rasters on the valid-age domain
# Domain = !is.na(ageT_hybrid)
# 1 = exact_from_last   (has last<=T)
# 2 = backcalc_from_2020 (no last<=T and no post-T reset; but age exists)
write_category_validOnly <- function(T_cutoff, ageT_path, last_preT_path, last_upto2020_path, out_path, chunk = 2048) {
  aT <- rast(ageT_path); lT <- rast(last_preT_path); l20 <- rast(last_upto2020_path)
  stopifnot(crs(aT)==crs(lT), ext(aT)==ext(lT), all(res(aT)==res(lT)))
  stopifnot(crs(aT)==crs(l20),ext(aT)==ext(l20),all(res(aT)==res(l20)))
  
  stamp <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp <- file.path(dirname(out_path),
                       paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing category (valid-only) T=", T_cutoff, " to temp:", out_tmp, "\n", sep="")
  
  out <- rast(aT); names(out) <- paste0("age_category_validOnly_", T_cutoff)
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT1U",
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  readStart(aT); readStart(lT); readStart(l20)
  on.exit({try(readStop(aT),silent=TRUE); try(readStop(lT),silent=TRUE);
    try(readStop(l20),silent=TRUE); try(writeStop(out),silent=TRUE)}, add=TRUE)
  
  bs <- .plan(aT, chunk); nc <- ncol(aT)
  for (i in seq_len(nrow(bs))) {
    r <- bs$row[i]; nr <- bs$nrows[i]
    A  <- readValues(aT, row=r, nrows=nr, mat=FALSE)   # hybrid age at T
    LT <- readValues(lT, row=r, nrows=nr, mat=FALSE)   # last year <= T
    L20<- readValues(l20,row=r, nrows=nr, mat=FALSE)   # last year <= 2020
    
    valid <- !is.na(A)
    postT <- valid & !is.na(L20) & (L20 > T_cutoff)
    exact <- valid & !is.na(LT)
    back  <- valid & !exact & !postT
    
    vals <- rep(NA_integer_, nc * nr)
    vals[exact] <- 1L
    vals[back]  <- 2L
    writeValues(out, vals, r, nr)
    if (i %% 100 == 0 || i == nrow(bs)) cat(sprintf("category T=%s block %d/%d\n", T_cutoff, i, nrow(bs)))
  }
  writeStop(out); .finalize(out_tmp, out_path)
  rast(out_path)
}

write_category_validOnly <- function(T_cutoff, ageT_path, last_preT_path, last_upto2020_path, out_path, chunk = 2048) {
  aT <- rast(ageT_path); lT <- rast(last_preT_path); l20 <- rast(last_upto2020_path)
  stopifnot(crs(aT)==crs(lT), ext(aT)==ext(lT), all(res(aT)==res(lT)))
  stopifnot(crs(aT)==crs(l20),ext(aT)==ext(l20),all(res(aT)==res(l20)))
  
  stamp <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp <- file.path(dirname(out_path),
                       paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing category (valid-only) T=", T_cutoff, " to temp:", out_tmp, "\n", sep="")
  
  out <- rast(aT); names(out) <- paste0("age_category_validOnly_", T_cutoff)
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT1U",
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  readStart(aT); readStart(lT); readStart(l20)
  on.exit({try(readStop(aT),silent=TRUE); try(readStop(lT),silent=TRUE);
    try(readStop(l20),silent=TRUE); try(writeStop(out),silent=TRUE)}, add=TRUE)
  
  bs <- .plan(aT, chunk); nc <- ncol(aT)
  for (i in seq_len(nrow(bs))) {
    r <- bs$row[i]; nr <- bs$nrows[i]
    A  <- readValues(aT, row=r, nrows=nr, mat=FALSE)   # hybrid age at T
    LT <- readValues(lT, row=r, nrows=nr, mat=FALSE)   # last year <= T
    L20<- readValues(l20,row=r, nrows=nr, mat=FALSE)   # last year <= 2020
    
    valid <- !is.na(A)
    postT <- valid & !is.na(L20) & (L20 > T_cutoff)
    exact <- valid & !is.na(LT)
    back  <- valid & !exact & !postT
    
    vals <- rep(NA_integer_, nc * nr)
    vals[exact] <- 1L
    vals[back]  <- 2L
    writeValues(out, vals, r, nr)
    if (i %% 100 == 0 || i == nrow(bs)) cat(sprintf("category T=%s block %d/%d\n", T_cutoff, i, nrow(bs)))
  }
  writeStop(out); .finalize(out_tmp, out_path)
  rast(out_path)
}

write_lost_mask <- function(T_cutoff, ageT_path, last_upto2020_path, age2020_path, out_path,
                            min_age_as_forest = 1, chunk = 2048) {
  aT  <- rast(ageT_path); l20 <- rast(last_upto2020_path); a20 <- rast(age2020_path)
  stopifnot(crs(aT)==crs(l20), ext(aT)==ext(l20), all(res(aT)==res(l20)))
  stopifnot(crs(aT)==crs(a20), ext(aT)==ext(a20), all(res(aT)==res(a20)))
  
  stamp <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp <- file.path(dirname(out_path),
                       paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing lost mask T=", T_cutoff, " to temp:", out_tmp, "\n", sep="")
  
  out <- rast(aT); names(out) <- paste0("lost_postT_", T_cutoff)
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT1U",
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  readStart(aT); readStart(l20); readStart(a20)
  on.exit({try(readStop(aT),silent=TRUE); try(readStop(l20),silent=TRUE);
    try(readStop(a20),silent=TRUE); try(writeStop(out),silent=TRUE)}, add=TRUE)
  
  bs <- .plan(aT, chunk); nc <- ncol(aT)
  for (i in seq_len(nrow(bs))) {
    r <- bs$row[i]; nr <- bs$nrows[i]
    A  <- readValues(aT,  row=r, nrows=nr, mat=FALSE)
    L20<- readValues(l20, row=r, nrows=nr, mat=FALSE)
    A20<- readValues(a20, row=r, nrows=nr, mat=FALSE)
    
    forest <- !is.na(A20) & ( (A20 > min_age_as_forest) | !is.na(L20) )
    lost   <- as.integer( forest & is.na(A) & !is.na(L20) & (L20 > T_cutoff) )
    
    writeValues(out, lost, r, nr)
    if (i %% 100 == 0 || i == nrow(bs)) cat(sprintf("lost T=%s block %d/%d\n", T_cutoff, i, nrow(bs)))
  }
  writeStop(out); .finalize(out_tmp, out_path)
  rast(out_path)
}

summarize_categories <- function(cat_path, ref_r) {
  r <- rast(cat_path); p_ha <- pix_ha(ref_r)
  readStart(r); on.exit(try(readStop(r), silent=TRUE), add=TRUE)
  bs <- .plan(r, 2048)
  n1 <- 0; n2 <- 0
  for (i in seq_len(nrow(bs))) {
    v <- readValues(r, row = bs$row[i], nrows = bs$nrows[i], mat = FALSE)
    n1 <- n1 + sum(v == 1L, na.rm = TRUE)
    n2 <- n2 + sum(v == 2L, na.rm = TRUE)
  }
  n_valid <- n1 + n2
  data.frame(
    file = basename(cat_path),
    n_exact = n1, area_exact_ha = n1 * p_ha,
    n_back  = n2, area_back_ha  = n2 * p_ha,
    n_valid = n_valid, area_valid_ha = n_valid * p_ha,
    prop_exact = if (n_valid > 0) n1 / n_valid else NA_real_,
    prop_back  = if (n_valid > 0) n2 / n_valid else NA_real_
  )
}

summarize_lost <- function(lost_path, age2020_path, lu20_path) {
  L <- rast(lost_path); A20 <- rast(age2020_path); Y20 <- rast(lu20_path)
  readStart(L); readStart(A20); readStart(Y20)
  on.exit({try(readStop(L), silent=TRUE); try(readStop(A20), silent=TRUE); try(readStop(Y20), silent=TRUE)}, add=TRUE)
  bs <- .plan(L, 2048)
  n_forest <- 0; n_lost <- 0
  for (i in seq_len(nrow(bs))) {
    l <- readValues(L,   row=bs$row[i], nrows=bs$nrows[i], mat=FALSE)
    a <- readValues(A20, row=bs$row[i], nrows=bs$nrows[i], mat=FALSE)
    y <- readValues(Y20, row=bs$row[i], nrows=bs$nrows[i], mat=FALSE)
    forest <- !is.na(a) & ( (a > 1) | !is.na(y) )
    n_forest <- n_forest + sum(forest)
    n_lost   <- n_lost   + sum(l == 1L, na.rm = TRUE)
  }
  p_ha <- pix_ha(L)
  data.frame(
    file = basename(lost_path),
    n_forest = n_forest, area_forest_ha = n_forest * p_ha,
    n_lost   = n_lost,   area_lost_ha   = n_lost   * p_ha,
    prop_lost_of_forest = if (n_forest > 0) n_lost / n_forest else NA_real_
  )
}


#############################################################################
# STEP 4 — Final gap-fill using external 1985 (+15 for 2000)
#############################################################################

.finalize <- function(tmp, final) {
  dir.create(dirname(final), recursive = TRUE, showWarnings = FALSE)
  sfx <- c("", ".aux.xml", ".ovr", ".xml")
  invisible(lapply(paste0(final, sfx), function(p) if (file.exists(p)) try(unlink(p, force=TRUE), silent=TRUE)))
  ok <- try(file.rename(tmp, final), silent=TRUE)
  if (inherits(ok, "try-error") || isFALSE(ok)) { file.copy(tmp, final, overwrite=TRUE); unlink(tmp, force=TRUE) }
  cat("Wrote:", final, "\n")
}

.plan <- function(r, chunk=2048) { n <- nrow(r); s <- seq(1, n, by = chunk); data.frame(row=s, nrows=pmin(chunk, n - s + 1)) }

fmt   <- function(x) format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE)

# ---- 3) 1985 builder 
# Uses strict 2020 forest domain: (age2020 > 1) OR (!is.na(lu20))
build_age1985_final <- function(out_path, chunk=2048, min_age_as_forest = 1) {
  stamp  <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp<- file.path(dirname(out_path),
                      paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing age1985 FINAL to temp:", out_tmp, "\n")
  
  out <- rast(age85_h); names(out) <- "age1985_final"
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT2U", NAflag=65535,
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  readStart(age85_h); readStart(age85_x); readStart(age2020); readStart(lu20)
  on.exit({try(readStop(age85_h),silent=TRUE); try(readStop(age85_x),silent=TRUE);
    try(readStop(age2020),silent=TRUE); try(readStop(lu20),silent=TRUE);
    try(writeStop(out),silent=TRUE)}, add=TRUE)
  
  bs <- .plan(age85_h, chunk); nc <- ncol(age85_h)
  n_from_hybrid <- 0.0; n_from_external <- 0.0
  
  for (i in seq_len(nrow(bs))) {
    r  <- bs$row[i]; nr <- bs$nrows[i]
    A_h <- readValues(age85_h, row=r, nrows=nr, mat=FALSE)
    A_x <- readValues(age85_x, row=r, nrows=nr, mat=FALSE)
    A20 <- readValues(age2020, row=r, nrows=nr, mat=FALSE)
    L20 <- readValues(lu20,    row=r, nrows=nr, mat=FALSE)
    
    forest <- (!is.na(A20) & (A20 > min_age_as_forest)) | (!is.na(L20))
    A_x[!is.na(A_x) & A_x < 0] <- NA
    
    fill_here <- is.na(A_h) & forest & !is.na(A_x)
    
    out_vals <- A_h
    out_vals[fill_here] <- A_x[fill_here]
    
    n_from_external <- n_from_external + as.double(sum(fill_here))
    n_from_hybrid   <- n_from_hybrid   + as.double(sum(!is.na(A_h)))
    
    stopifnot(length(out_vals) == nc * nr)
    writeValues(out, out_vals, r, nr)
    if (i %% 100 == 0 || i == nrow(bs)) {
      cat(sprintf("1985 block %d/%d | from_hybrid:%s from_external:%s\n",
                  i, nrow(bs), fmt(n_from_hybrid), fmt(n_from_external)))
    }
  }
  writeStop(out); .finalize(out_tmp, out_path)
  invisible(list(n_from_hybrid = n_from_hybrid, n_from_external = n_from_external))
}

build_age1985_final <- function(out_path, chunk=2048, min_age_as_forest = 1) {
  stamp  <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp<- file.path(dirname(out_path),
                      paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing age1985 FINAL to temp:", out_tmp, "\n")
  
  out <- rast(age85_h); names(out) <- "age1985_final"
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype="INT2U", NAflag=65535,
                         gdal=c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES")))
  readStart(age85_h); readStart(age85_x); readStart(age2020); readStart(lu20)
  on.exit({try(readStop(age85_h),silent=TRUE); try(readStop(age85_x),silent=TRUE);
    try(readStop(age2020),silent=TRUE); try(readStop(lu20),silent=TRUE);
    try(writeStop(out),silent=TRUE)}, add=TRUE)
  
  bs <- .plan(age85_h, chunk); nc <- ncol(age85_h)
  n_from_hybrid <- 0.0; n_from_external <- 0.0
  
  for (i in seq_len(nrow(bs))) {
    r  <- bs$row[i]; nr <- bs$nrows[i]
    A_h <- readValues(age85_h, row=r, nrows=nr, mat=FALSE)
    A_x <- readValues(age85_x, row=r, nrows=nr, mat=FALSE)
    A20 <- readValues(age2020, row=r, nrows=nr, mat=FALSE)
    L20 <- readValues(lu20,    row=r, nrows=nr, mat=FALSE)
    
    forest <- (!is.na(A20) & (A20 > min_age_as_forest)) | (!is.na(L20))
    A_x[!is.na(A_x) & A_x < 0] <- NA
    
    fill_here <- is.na(A_h) & forest & !is.na(A_x)
    
    out_vals <- A_h
    out_vals[fill_here] <- A_x[fill_here]
    
    n_from_external <- n_from_external + as.double(sum(fill_here))
    n_from_hybrid   <- n_from_hybrid   + as.double(sum(!is.na(A_h)))
    
    stopifnot(length(out_vals) == nc * nr)
    writeValues(out, out_vals, r, nr)
    if (i %% 100 == 0 || i == nrow(bs)) {
      cat(sprintf("1985 block %d/%d | from_hybrid:%s from_external:%s\n",
                  i, nrow(bs), fmt(n_from_hybrid), fmt(n_from_external)))
    }
  }
  writeStop(out); .finalize(out_tmp, out_path)
  invisible(list(n_from_hybrid = n_from_hybrid, n_from_external = n_from_external))
}

build_age2000_final_optB_guarded_true0 <- function(out_path, chunk = 2048) {
  stamp  <- format(Sys.time(), "%Y%m%d%H%M%S")
  out_tmp<- file.path(dirname(out_path),
                      paste0(tools::file_path_sans_ext(basename(out_path)), "_", stamp, ".tif"))
  cat("Writing age2000 FINAL (OptB + true0 + zero-guard) to temp:", out_tmp, "\n")
  
  out <- rast(age00_h); names(out) <- "age2000_final"
  writeStart(out, filename = out_tmp, overwrite = TRUE,
             wopt = list(datatype = "INT2U", NAflag = 65535,
                         gdal = c("COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES")))
  
  readStart(age00_h); readStart(age85_x); readStart(lu00); readStart(lu85)
  on.exit({
    try(readStop(age00_h),silent=TRUE)
    try(readStop(age85_x),silent=TRUE)
    try(readStop(lu00),   silent=TRUE)
    try(readStop(lu85),   silent=TRUE)
    try(writeStop(out),   silent=TRUE)
  }, add=TRUE)
  
  bs <- .plan(age00_h, chunk); nc <- ncol(age00_h)
  n_from_hybrid <- 0.0; n_from_ext15 <- 0.0
  
  for (i in seq_len(nrow(bs))) {
    r  <- bs$row[i]; nr <- bs$nrows[i]
    A_h  <- readValues(age00_h, row=r, nrows=nr, mat=FALSE)
    A85x <- readValues(age85_x, row=r, nrows=nr, mat=FALSE)
    L00  <- readValues(lu00,    row=r, nrows=nr, mat=FALSE)
    L85  <- readValues(lu85,    row=r, nrows=nr, mat=FALSE)
    
    # Guard A (revised): allow ext-1985 == 0 only if there is a true 1985 reset (lu85==1985)
    zero_is_true <- !is.na(A85x) & (A85x == 0) & !is.na(L85) & (L85 == 1985)
    A85x[(!zero_is_true) & !is.na(A85x) & (A85x <= 0)] <- NA
    # optional: drop implausible ages
    # A85x[!is.na(A85x) & A85x > 400] <- NA
    
    # Option B: fill ANY NA where external-1985 exists (after Guard A)
    fill_here <- is.na(A_h) & !is.na(A85x)
    
    out_vals <- A_h
    out_vals[fill_here] <- pmax(0, A85x[fill_here] + 15)
    
    # Guard B: zero@2000 must be backed by a real 2000 reset
    zero_bad <- (!is.na(out_vals) & out_vals == 0) & !( !is.na(L00) & (L00 == 2000) )
    out_vals[zero_bad] <- NA
    
    n_from_ext15  <- n_from_ext15  + as.double(sum(fill_here))
    n_from_hybrid <- n_from_hybrid + as.double(sum(!is.na(A_h)))
    
    stopifnot(length(out_vals) == nc * nr)
    writeValues(out, out_vals, r, nr)
    
    if (i %% 100 == 0 || i == nrow(bs)) {
      cat(sprintf("2000 block %d/%d | from_hybrid:%s from_1985+15:%s\n",
                  i, nrow(bs), fmt(n_from_hybrid), fmt(n_from_ext15)))
    }
  }
  
  writeStop(out)
  # finalize
  for (sx in c("", ".aux.xml", ".ovr", ".xml")) try(unlink(paste0(out_path, sx), force=TRUE), silent=TRUE)
  ok <- try(file.rename(out_tmp, out_path), silent=TRUE)
  if (inherits(ok, "try-error") || isFALSE(ok)) { file.copy(out_tmp, out_path, overwrite=TRUE); unlink(out_tmp, force=TRUE) }
  cat("Wrote:", out_path, "\n")
  
  invisible(list(n_from_hybrid = n_from_hybrid, n_from_ext_plus15 = n_from_ext15))
}


