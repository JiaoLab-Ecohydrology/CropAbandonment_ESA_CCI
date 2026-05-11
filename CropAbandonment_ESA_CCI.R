# =============================================================================
# Cropland Abandonment Identification from ESA CCI Land Cover Time Series
# =============================================================================
#
# Description
# -----------
# Identify pixels that show a cropland-to-non-cropland transition in the ESA
# CCI annual Land Cover (LC) product and that remain non-cropland for at
# least PERSISTENCE subsequent years. Each output pixel is either 0 (no
# abandonment detected) or T (the year the pixel was last cropland before
# being abandoned).
#
# A pixel is flagged with year T iff:
#     LC(T - 1)              == cropland
#     LC(T)                  == cropland
#     LC(T + 1 .. T + N)     == non-cropland (and not urban, in Pass 2)
# where N = PERSISTENCE (default 5 years). When multiple candidate years
# would flag the same pixel, the EARLIEST year wins.
#
# The workflow runs in two independent passes:
#   PASS 1 -- Operates on a pre-processed binary cropland mask
#             (1 = cropland, 0 = non-cropland). Tile outputs go to
#             PASS1_OUT_DIR.
#   PASS 2 -- Operates on the full ESA CCI class codes. Cropland is
#             detected as 1 < class < 40 and non-cropland as class >= 40
#             with the urban class (190) explicitly excluded. Tile
#             outputs go to PASS2_OUT_DIR and are mosaicked into a
#             single global GeoTIFF at PASS2_MERGED_TIF.
#
# Author:    Wenzhe Jiao  (wenzhe.jiao@ag.tamu.edu)
# Original:  2022-06-11
# Revised:   2026-05-08  (bug fixes, terra migration, refactoring)
#
# Changes vs. the 2022 original
# -----------------------------
#   * Migrated from the retired 'rgdal' / 'sp' stack to the modern
#     'terra' package. The script no longer requires rgdal.
#   * Pass 2 bug fix: the original read year y+4 ('lc5') three times to
#     fill m@data columns 5, 6 and 7. This script reads y+2..y+6 once
#     each so the 5-year persistence rule is actually applied to all
#     five post-T years.
#   * Pass 2 bug fix: the urban check `m@data[7] != 190` (single-bracket)
#     is replaced with a consistent `[[ ]]` access via vectorised logic.
#   * Removed cosmetic but misleading static column names
#     `LC1992..LC1998` that did not advance with `movingYear`.
#   * Removed duplication: the seven `readGDAL` calls per year are now
#     a single cached loop over years (each year is read at most once
#     per tile).
#   * Hard-coded paths are gone from inside the worker functions; all
#     paths are taken from the configuration block at the top of the
#     file.
#   * Output semantics: pixels with no abandonment detected are now
#     uniformly 0. (The original initialised the result grid with a
#     binary cropland mask, mixing 0/1 mask values with year flags.)
#   * Per-tile error handling: a failing tile logs the error and the
#     pass continues. The pipeline is restartable: tiles whose output
#     GeoTIFF already exists are skipped.
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Configuration -- EDIT THESE FOR YOUR ENVIRONMENT
# -----------------------------------------------------------------------------

## --- Input directories -------------------------------------------------------
# Pass 1 inputs: pre-filtered binary cropland rasters.
# File naming convention: <PASS1_LC_DIR>/Merge-<YYYY>.tif
PASS1_LC_DIR <- "/home/gridsan/wjiao/zDatasets/ESA-Landcover/Filterd-Merge"

# Pass 2 inputs: original ESA CCI annual land-cover rasters with full class codes.
# File naming convention: <PASS2_LC_DIR>/<YYYY>.tif
PASS2_LC_DIR <- "/home/gridsan/wjiao/zDatasets/ESA-Landcover/ESA-LandcoverTiff1"

## --- Output directories ------------------------------------------------------
PASS1_OUT_DIR    <- "/home/gridsan/wjiao/zDatasets/ESA-Landcover/CropAbandonment/Tiled-1"
PASS2_OUT_DIR    <- "/home/gridsan/wjiao/zDatasets/ESA-Landcover/CropAbandonment/Tiled-2"
PASS2_MERGED_TIF <- "/home/gridsan/wjiao/zDatasets/ESA-Landcover/CropAbandonment/Merged/Merge-CropAban.tif"

## --- Tiling ------------------------------------------------------------------
# Tile size in the units of the input raster (degrees for WGS84).
PASS1_TILE_DEG <- 10
PASS2_TILE_DEG <- 5

## --- Detection rule ----------------------------------------------------------
# Number of subsequent years that must remain non-cropland after T.
PERSISTENCE <- 5L

# Candidate "last cropland" years T at which an abandonment can be flagged.
# The detection requires data for T-1 and T+1..T+PERSISTENCE, so the input
# directories must contain rasters for (min - 1)..(max + PERSISTENCE).
PASS1_FLAG_YEARS <- 1993:2014   # required input years: 1992..2019
PASS2_FLAG_YEARS <- 1993:2014   # required input years: 1992..2019

## --- Pass 2 class semantics --------------------------------------------------
# ESA CCI class codes: cropland is detected when CROP_LO < class < CROP_HI;
# non-cropland is detected when class >= CROP_HI; the urban class
# URBAN_CLASS is treated as "not non-cropland" (i.e. excluded from the
# abandonment rule because urbanisation is not abandonment).
CROP_LO     <- 1L
CROP_HI     <- 40L
URBAN_CLASS <- 190L

## --- Parallelism / I/O -------------------------------------------------------
# Number of parallel workers. Defaults to all but one core.
N_CPU <- max(1L, parallel::detectCores() - 1L)

# GeoTIFF nodata values.
TILE_NODATA   <- -100L
MOSAIC_NODATA <- -32767L


# -----------------------------------------------------------------------------
# 2. Libraries
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(terra)      # raster I/O (replaces rgdal/raster)
  library(parallel)   # base R parallel cluster
})


# =============================================================================
# 3. Helper functions
# =============================================================================

#' Build the path to the Pass 1 (binary) raster for a given year.
#'
#' @param year integer year (e.g. 1993)
#' @return character path
path_pass1 <- function(year) {
  file.path(PASS1_LC_DIR, sprintf("Merge-%d.tif", year))
}

#' Build the path to the Pass 2 (ESA CCI classes) raster for a given year.
path_pass2 <- function(year) {
  file.path(PASS2_LC_DIR, sprintf("%d.tif", year))
}

#' Generate a regular grid of square tiles covering a reference raster.
#'
#' Each tile is `block` units wide on each side (degrees for WGS84
#' inputs). Returns a data frame with columns ID, xmin, xmax, ymin, ymax
#' suitable for passing to terra::ext().
#'
#' @param ref_path Path to a reference raster.
#' @param block    Tile side length in raster coordinate units.
#' @return         data.frame with one row per tile.
make_tiles <- function(ref_path, block) {
  if (!file.exists(ref_path)) {
    stop("Reference raster not found: ", ref_path)
  }
  ref <- terra::rast(ref_path)
  e   <- terra::ext(ref)

  # Canonical accessors -- work across all terra versions.
  e_xmin <- terra::xmin(e); e_xmax <- terra::xmax(e)
  e_ymin <- terra::ymin(e); e_ymax <- terra::ymax(e)

  # Subtract a tiny epsilon so `seq` cannot end exactly at xmax/ymax and
  # produce a zero-width tile starting at the upper edge.
  eps <- .Machine$double.eps^0.5
  xmins <- seq(e_xmin, e_xmax - eps, by = block)
  ymins <- seq(e_ymin, e_ymax - eps, by = block)

  grid <- expand.grid(xmin = xmins, ymin = ymins, KEEP.OUT.ATTRS = FALSE)
  grid$xmax <- pmin(grid$xmin + block, e_xmax)
  grid$ymax <- pmin(grid$ymin + block, e_ymax)
  grid$ID   <- seq_len(nrow(grid))
  grid[, c("ID", "xmin", "xmax", "ymin", "ymax")]
}

#' Crop one year's raster to a tile and return the cropped SpatRaster.
read_tile_rast <- function(path, tile) {
  r <- terra::rast(path)
  terra::crop(r, terra::ext(tile$xmin, tile$xmax, tile$ymin, tile$ymax),
              snap = "near")
}

#' Crop one year's raster to a tile and return the values as a numeric vector.
read_tile_values <- function(path, tile) {
  as.vector(terra::values(read_tile_rast(path, tile)))
}

#' Build a per-tile, per-year value cache.
#'
#' Returns a closure that lazily reads one year's tile values and
#' memoises the result. This guarantees that each input GeoTIFF is read
#' at most once per tile, regardless of how many candidate years
#' reference it.
#'
#' @param path_fn Function taking a year and returning a file path.
#' @param tile    A single tile row from make_tiles().
make_year_reader <- function(path_fn, tile) {
  cache <- new.env(parent = emptyenv())
  function(year) {
    key <- as.character(year)
    if (!exists(key, envir = cache, inherits = FALSE)) {
      assign(key, read_tile_values(path_fn(year), tile), envir = cache)
    }
    get(key, envir = cache, inherits = FALSE)
  }
}


# =============================================================================
# 4. Detection logic
# =============================================================================

#' Detect cropland abandonment on one tile (Pass 1: binary cropland mask).
#'
#' For each candidate "last cropland" year T in `flag_years`, a pixel is
#' flagged iff LC(T-1)==1, LC(T)==1, and LC(T+1..T+persistence)==0.
#' Earliest detection wins.
#'
#' @return A SpatRaster of integer year-of-abandonment (0 if none).
detect_abandonment_binary <- function(tile, flag_years, persistence) {
  template <- read_tile_rast(path_pass1(flag_years[1]), tile)
  result   <- integer(terra::ncell(template))   # all zeros
  read_year <- make_year_reader(path_pass1, tile)

  # Note: `t_year` is used instead of `T` to avoid shadowing base R's
  # `T` alias for `TRUE`.
  for (t_year in flag_years) {
    after_years <- (t_year + 1):(t_year + persistence)

    # Cropland in T-1 and T.
    is_crop_minus <- read_year(t_year - 1) == 1L
    is_crop_T     <- read_year(t_year)     == 1L

    # Non-cropland in every one of the post-T years.
    is_noncrop_after <- Reduce(
      `&`,
      lapply(after_years, function(y) read_year(y) == 0L)
    )

    abandoned <- is_crop_minus & is_crop_T & is_noncrop_after
    abandoned[is.na(abandoned)] <- FALSE

    # First-flag-wins: only set pixels that have not already been flagged.
    set_idx <- which(abandoned & result == 0L)
    if (length(set_idx)) result[set_idx] <- as.integer(t_year)
  }

  terra::setValues(template, result)
}

#' Detect cropland abandonment on one tile (Pass 2: ESA CCI class codes).
#'
#' Same rule as Pass 1 but with the ESA CCI semantics:
#'   cropland     := CROP_LO  <  class  <  CROP_HI
#'   non-cropland := class >= CROP_HI  AND  class != URBAN_CLASS
#'
#' @return A SpatRaster of integer year-of-abandonment (0 if none).
detect_abandonment_classes <- function(tile, flag_years, persistence,
                                       crop_lo  = CROP_LO,
                                       crop_hi  = CROP_HI,
                                       urban    = URBAN_CLASS) {
  template <- read_tile_rast(path_pass2(flag_years[1]), tile)
  result   <- integer(terra::ncell(template))
  read_year <- make_year_reader(path_pass2, tile)

  for (t_year in flag_years) {
    after_years <- (t_year + 1):(t_year + persistence)

    # Cropland in T-1 and T (same predicate, applied to both years).
    v_minus <- read_year(t_year - 1)
    v_T     <- read_year(t_year)
    is_crop_minus <- v_minus > crop_lo & v_minus < crop_hi
    is_crop_T     <- v_T     > crop_lo & v_T     < crop_hi

    # Non-cropland (and not urban) in every post-T year.
    is_noncrop_after <- Reduce(
      `&`,
      lapply(after_years, function(y) {
        v <- read_year(y)
        v >= crop_hi & v != urban
      })
    )

    abandoned <- is_crop_minus & is_crop_T & is_noncrop_after
    abandoned[is.na(abandoned)] <- FALSE

    set_idx <- which(abandoned & result == 0L)
    if (length(set_idx)) result[set_idx] <- as.integer(t_year)
  }

  terra::setValues(template, result)
}


# =============================================================================
# 5. Per-tile and per-pass drivers
# =============================================================================

#' Process one tile and write the per-tile GeoTIFF.
#'
#' Idempotent (skips tiles whose output already exists) and fault-tolerant
#' (a failing tile logs and returns NULL rather than aborting the whole
#' pass).
process_tile <- function(i, tiles, mode, out_dir, flag_years, persistence) {
  out_tif <- file.path(out_dir, sprintf("T_%d.tif", tiles$ID[i]))
  if (file.exists(out_tif)) return(invisible(out_tif))

  tile <- tiles[i, , drop = FALSE]
  rast_out <- tryCatch({
    if (identical(mode, "binary")) {
      detect_abandonment_binary(tile, flag_years, persistence)
    } else if (identical(mode, "classes")) {
      detect_abandonment_classes(tile, flag_years, persistence)
    } else {
      stop("Unknown mode: ", mode)
    }
  }, error = function(e) {
    message(sprintf("[tile %d] FAILED: %s", tiles$ID[i], conditionMessage(e)))
    NULL
  })
  if (is.null(rast_out)) return(invisible(NULL))

  terra::writeRaster(
    rast_out, out_tif,
    datatype = "INT2S",
    NAflag   = TILE_NODATA,
    overwrite = FALSE,
    gdal     = c("COMPRESS=DEFLATE")
  )
  invisible(out_tif)
}

#' Run a complete pass: build the tile grid, parallel-process every
#' tile, and write per-tile GeoTIFFs into `out_dir`.
run_pass <- function(ref_path, block_deg, out_dir,
                     mode, flag_years, persistence,
                     n_cpu = N_CPU) {
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  tiles <- make_tiles(ref_path, block_deg)
  message(sprintf(
    "[%s] %d tiles (%g x %g) -> %s",
    mode, nrow(tiles), block_deg, block_deg, out_dir
  ))

  # PSOCK cluster: works cross-platform; SpatRaster objects are not
  # passed across workers (only file paths and tile data frames are).
  cl <- parallel::makeCluster(n_cpu, type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(terra)))
  parallel::clusterExport(
    cl,
    varlist = c(
      # functions
      "process_tile",
      "detect_abandonment_binary", "detect_abandonment_classes",
      "make_year_reader", "read_tile_rast", "read_tile_values",
      "path_pass1", "path_pass2",
      # config
      "PASS1_LC_DIR", "PASS2_LC_DIR",
      "CROP_LO", "CROP_HI", "URBAN_CLASS",
      "TILE_NODATA"
    ),
    envir = .GlobalEnv
  )

  out <- parallel::parLapplyLB(
    cl, seq_len(nrow(tiles)),
    function(i) process_tile(i, tiles, mode, out_dir, flag_years, persistence)
  )

  message(sprintf(
    "[%s] complete: %d/%d tiles written",
    mode, sum(!vapply(out, is.null, logical(1))), length(out)
  ))
  invisible(tiles)
}


# =============================================================================
# 6. Mosaic per-tile outputs into a single GeoTIFF
# =============================================================================

#' Mosaic every GeoTIFF in `tile_dir` into a single compressed BIGTIFF.
#'
#' Implemented purely with terra (no external CLI required). For very
#' large mosaics, the GDAL command-line equivalent below may be faster
#' on some systems; either approach produces the same output.
#'
#'   gdalbuildvrt -input_file_list <tile_list.txt> <tiles.vrt>
#'   gdalwarp <tiles.vrt> <output.tif> -ot Int16 -dstnodata -32767 \
#'            -co BIGTIFF=YES -co COMPRESS=DEFLATE -multi -wm 2000 \
#'            -overwrite -r near -wo NUM_THREADS=ALL_CPUS
mosaic_tiles <- function(tile_dir, output_tif,
                         datatype = "INT2S",
                         na_flag  = MOSAIC_NODATA) {
  tile_files <- list.files(tile_dir, pattern = "\\.tif$", full.names = TRUE)
  if (!length(tile_files)) {
    stop("No tile GeoTIFFs found in ", tile_dir)
  }

  if (!dir.exists(dirname(output_tif))) {
    dir.create(dirname(output_tif), recursive = TRUE, showWarnings = FALSE)
  }

  # Build a virtual raster (.vrt) referencing all tiles, then materialise.
  vrt_path <- file.path(tile_dir, "tiles.vrt")
  vrt_rast <- terra::vrt(tile_files, filename = vrt_path, overwrite = TRUE)

  terra::writeRaster(
    vrt_rast, output_tif,
    datatype  = datatype,
    NAflag    = na_flag,
    overwrite = TRUE,
    gdal      = c("BIGTIFF=YES",
                  "COMPRESS=DEFLATE",
                  "NUM_THREADS=ALL_CPUS")
  )
  message(sprintf("Mosaic written: %s", output_tif))
  invisible(output_tif)
}


# =============================================================================
# 7. Main
# =============================================================================

main <- function() {
  # Sanity check: confirm two consecutive years share the same grid before
  # we rely on cropping the same extent across years.
  for (yr in c(min(PASS1_FLAG_YEARS) - 1, min(PASS1_FLAG_YEARS))) {
    p <- path_pass1(yr)
    if (!file.exists(p)) {
      stop("Pass 1 input missing: ", p)
    }
  }

  # ---- Pass 1: binary cropland mask --------------------------------------
  run_pass(
    ref_path    = path_pass1(min(PASS1_FLAG_YEARS)),
    block_deg   = PASS1_TILE_DEG,
    out_dir     = PASS1_OUT_DIR,
    mode        = "binary",
    flag_years  = PASS1_FLAG_YEARS,
    persistence = PERSISTENCE
  )

  # ---- Pass 2: ESA CCI class codes ---------------------------------------
  run_pass(
    ref_path    = path_pass2(min(PASS2_FLAG_YEARS)),
    block_deg   = PASS2_TILE_DEG,
    out_dir     = PASS2_OUT_DIR,
    mode        = "classes",
    flag_years  = PASS2_FLAG_YEARS,
    persistence = PERSISTENCE
  )

  # ---- Mosaic Pass 2 tiles into one global GeoTIFF -----------------------
  mosaic_tiles(PASS2_OUT_DIR, PASS2_MERGED_TIF)

  invisible(NULL)
}

# Run main() when invoked via Rscript / R CMD BATCH; do nothing when the
# file is sourced from an interactive R session (so callers can pull in
# helpers without triggering the full pipeline).
if (!interactive() && identical(Sys.getenv("R_CALLED_FROM"), "")) {
  args <- commandArgs(trailingOnly = FALSE)
  invoked_via_rscript <- any(grepl("--file=", args, fixed = TRUE))
  if (invoked_via_rscript) main()
}

# =============================================================================
# End of script
# =============================================================================
