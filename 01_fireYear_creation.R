# =============================================================================
# STEP 1 — Create a fire-year raster aligned to the SCANFI template grid
# =============================================================================
# NOTE: paths are parameterized via `config` (defined in 00_MASTER_run_all.R).

library(terra)
library(sf)

stopifnot(exists("config"))
proj_root <- normalizePath(config$proj_root, winslash = "/", mustWork = TRUE)

# -------------------------------------------------------------------
# 0) Paths
# -------------------------------------------------------------------
shp  <- file.path(proj_root, config$step1_fire_shp_rel)
tmpl_path <- file.path(proj_root, config$template_raster_rel)
out  <- file.path(proj_root, config$step1_fireYear_out_rel)

dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

# Helpful: show progress + (optionally) pick a fast temp dir
terraOptions(progress = 3)  # 0=none, 3=full
# terraOptions(tempdir = "/path/to/fast/ssd")

# -------------------------------------------------------------------
# 1) Read the template (controls grid/res/CRS/extent)
# -------------------------------------------------------------------
template <- rast(tmpl_path)

# -------------------------------------------------------------------
# 2) Read fire polygons and keep only needed bits
# -------------------------------------------------------------------
fire_sf  <- st_read(shp, quiet = TRUE)

# Strictly keep valid years only (max and min years of fire recording)
min = min(fire_sf$YEAR)
max = max(fire_sf$YEAR)
fire_sf  <- subset(fire_sf, !is.na(YEAR) & YEAR >= min & YEAR <= max)
stopifnot(nrow(fire_sf) > 0)                # should have features left

# Convert to terra vector
fire_v <- vect(fire_sf)                     # inherits CRS from sf
rm(fire_sf)

# -------------------------------------------------------------------
# 3) Reproject to the template CRS and clip to template extent
# -------------------------------------------------------------------
if (crs(fire_v) != crs(template)) {
  fire_v <- project(fire_v, template)
}

# Clip to speed things up and avoid unnecessary processing
fire_v <- crop(fire_v, ext(template))

# -------------------------------------------------------------------
# 4) (Optional) dissolve by YEAR: merges all polygons per year, reducing overlaps/feature count.
# -------------------------------------------------------------------
fire_v <- aggregate(fire_v, by = "YEAR")

# Double-check YEAR range after processing
yrs <- sort(unique(values(fire_v)$YEAR))

# -------------------------------------------------------------------
# 5) Rasterize directly to disk with a proper NAflag
#    - background=NA ensures non-fire cells are NA in memory
#    - fun="max": if a cell touched by multiple years, keep latest
#    - touches=TRUE: “any touch burns” (drop for center-in-cell rule)
# -------------------------------------------------------------------
fireYear <- rasterize(
  fire_v, template,
  field     = "YEAR",
  fun       = "max",
  touches   = TRUE,
  background= NA,
  filename  = out,
  overwrite = TRUE,
  wopt = list(
    datatype = "INT2S",                 # signed Int16 (fits 1972–2024)
    NAflag   = -32768,                  # explicit NoData
    gdal     = c("COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES"),
    names    = "fireYear_1972to2024"
  )
)


# Because of a bug with assigning NAs - need to add this part and re-save 
r <- rast(out)
r2 <- ifel(r >= 1972 & r <= 2024, r, NA)
writeRaster(
  r2, out, overwrite = TRUE,
  wopt = list(datatype = "INT2S", NAflag = -32768,
              gdal = c("COMPRESS=LZW","TILED=YES","BIGTIFF=YES"))
)



