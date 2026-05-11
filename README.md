# Cropland Abandonment Identification from ESA CCI Land Cover

R workflow for identifying cropland abandonment events at the global scale
from the European Space Agency (ESA) Climate Change Initiative (CCI) annual
Land Cover (LC) product. The script tiles the global raster, processes
tiles in parallel, and (optionally) mosaics the per-tile outputs into a
single GeoTIFF in which every pixel either is `0` (no abandonment
detected) or holds the year in which the pixel was last cropland before
being abandoned.

## What counts as "abandonment"?

A pixel is flagged with year `T` iff:

- The pixel was cropland in year `T - 1` and year `T`.
- The pixel was non-cropland (and not urban, in Pass 2) in each of the
  next `PERSISTENCE` years (default 5).

When several candidate years would flag the same pixel, the **earliest**
year wins.

The script implements this rule in two passes that share the same
detection logic:

| Pass | Input                                                      | Output directory          | Tile size |
| ---- | ---------------------------------------------------------- | ------------------------- | --------- |
| 1    | Pre-filtered binary cropland masks (`Merge-YYYY.tif`)      | `CropAbandonment/Tiled-1` | 10 deg    |
| 2    | Original ESA CCI annual class rasters (`YYYY.tif`)         | `CropAbandonment/Tiled-2` | 5 deg     |

Pass 2 also excludes the urban class (`190`) from the non-cropland test
and merges its tiles into a single global GeoTIFF.

## Repository layout

```
.
├── CropAbandonment_ESA_CCI.R   # Main analysis script
├── DESCRIPTION                 # Package / version manifest (informational)
├── LICENSE                     # MIT license
├── README.md                   # This file
└── .gitignore                  # R/RStudio defaults
```

## Requirements

- R >= 4.0
- `terra` (>= 1.7) -- raster I/O, cropping, VRT, writeRaster
- `parallel` (base R) -- per-tile parallelism

The previous version of the workflow depended on `rgdal`, `sp`,
`raster`, `landmap`, `snowfall`, and `plyr`. None of those are required
any longer; the rewrite uses `terra` and base-R `parallel` exclusively.

External GDAL command-line tools are **not** required: the mosaicking
step uses `terra::vrt()` plus `terra::writeRaster()`. An equivalent
`gdalbuildvrt` + `gdalwarp` invocation is documented in the script
comments for reference.

## Inputs

ESA CCI annual Land Cover GeoTIFFs covering at least the year range
`(min(FLAG_YEARS) - 1)` to `(max(FLAG_YEARS) + PERSISTENCE)`, one file
per year.

For Pass 1, you also need a pre-processed binary cropland version of
the same series (cropland classes collapsed to `1`, all others to `0`).

File-naming conventions are configured at the top of
`CropAbandonment_ESA_CCI.R`:

```r
PASS1_LC_DIR <- ".../Filterd-Merge"          # files: Merge-YYYY.tif
PASS2_LC_DIR <- ".../ESA-LandcoverTiff1"     # files: YYYY.tif
```

## Outputs

- One GeoTIFF per tile in `Tiled-1/` and `Tiled-2/`. Pixel value is the
  year of abandonment (an integer year in `FLAG_YEARS`), or `0` when no
  abandonment was detected. Tile nodata is encoded as `-100`.
- A single global mosaic GeoTIFF written to `PASS2_MERGED_TIF` (default
  `Merged/Merge-CropAban.tif`). Mosaic nodata is `-32767`.

## Configuration

All paths, year ranges, tile sizes, the persistence window, and the
class-code constants are set in the configuration block at the top of
the script. The most useful knobs:

```r
PERSISTENCE      <- 5L              # years that must remain non-cropland
PASS1_FLAG_YEARS <- 1993:2014       # candidate "last cropland" years
PASS2_FLAG_YEARS <- 1993:2014
PASS1_TILE_DEG   <- 10              # degrees per Pass 1 tile
PASS2_TILE_DEG   <- 5
N_CPU            <- max(1L, parallel::detectCores() - 1L)
CROP_LO          <- 1L              # ESA CCI cropland: CROP_LO < class < CROP_HI
CROP_HI          <- 40L
URBAN_CLASS      <- 190L            # excluded from the non-cropland test
```

## Usage

```bash
# Edit the config block in CropAbandonment_ESA_CCI.R first
Rscript CropAbandonment_ESA_CCI.R
```

The script is restartable -- a tile is skipped if its output GeoTIFF
already exists -- and fault-tolerant -- a failing tile logs the error
and the rest of the pass continues.

To run only one pass, source the script from R and call the driver
directly:

```r
source("CropAbandonment_ESA_CCI.R")

run_pass(
  ref_path    = path_pass1(min(PASS1_FLAG_YEARS)),
  block_deg   = PASS1_TILE_DEG,
  out_dir     = PASS1_OUT_DIR,
  mode        = "binary",
  flag_years  = PASS1_FLAG_YEARS,
  persistence = PERSISTENCE
)
```

## Fixes vs. the original 2022 script

- **`rgdal` retirement.** Migrated to `terra`, which is the actively
  maintained successor. The script no longer depends on `rgdal`, `sp`,
  `raster`, `landmap`, `snowfall`, or `plyr`.
- **Pass 2 read bug.** The original populated `m@data` columns 5, 6,
  and 7 from `lc5` (year `T+4`) instead of `lc5`/`lc6`/`lc7`. As a
  result the 5-year persistence rule effectively only checked years
  `T+2`, `T+3`, and `T+4` (with `T+4` triple-counted). The rewrite
  reads each post-`T` year exactly once so the rule is applied to
  `T+1..T+PERSISTENCE` as documented.
- **Inconsistent urban-class check.** The original had
  `m@data[7] != 190` (single-bracket, returning a 1-column data frame
  rather than a vector) on the final clause. The rewrite uses a
  uniform vector predicate.
- **Misleading static band names.** `names(m) <- c("LC1992", ...)`
  inside the year loop was cosmetic but never advanced with the
  candidate year. Removed.
- **Hard-coded paths inside `make_LC_tiles`.** Now centralised in the
  configuration block; the worker functions accept a path-builder.
- **Mixed output semantics.** Pass 2 originally seeded its result grid
  with the 1992 binary cropland mask (0/1) and then overwrote some
  pixels with year flags (>= 1993). Output values were therefore a
  mix of mask and year. The rewrite uniformly outputs `0` (no
  abandonment) or the year of abandonment.
- **Repetition.** Each tile previously triggered seven `readGDAL`
  calls per candidate year, even though many years recur across
  iterations. The rewrite caches per-year tile reads so each input
  GeoTIFF is read at most once per tile.
- **Per-tile error handling.** A failure on one tile no longer aborts
  the whole pass.

## Citation

If you use this code in academic work, please cite:

> Jiao, W. (2022). *Cropland Abandonment Identification from ESA CCI
> Land Cover Time Series* [R script]. Department of Ecology and
> Conservation Biology, Texas A&M University.

## License

Released under the MIT License -- see `LICENSE` for details.

## Contact

Wenzhe Jiao -- <wenzhe.jiao@ag.tamu.edu>
