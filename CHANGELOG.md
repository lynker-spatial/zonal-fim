# Changelog

All notable changes to Coastal-FIM (`lynker-spatial/zonal-fim`) are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html) (existing release tags follow `vX.Y` / `vX.Y.Z`).

## [Unreleased]

## [1.0.1] - 2026-12-22

**Summary:** Eliminates spurious, isolated inundation patches ("illusory puddles") in coarse-resolution mesh regions by reading native SCHISM `.hgrid` node elevations and strictly masking dry nodes prior to barycentric TWL interpolation, consolidates all functional enhancements merged since `v1.0`, and bumps package version in `setup.py` to `1.0.1`.

### Fixed
- **Native `.hgrid` wet/dry node masking (`#61`, relates to `NOAA-OWP/coastal-fim#1`, commit `3b72bfd` / synced to `NOAA-OWP/coastal-fim@3b72bfd`):**
  - Added `ingest_hgrid_node_elevation` in `cfimvis/tools/read_schisim.py` to parse native node elevations (`hgrid_elevation = -1.0 * depth`) directly from SCHISM `hgrid.gr3` into DuckDB table `hgrid_node_elevation` with a unique index on `node_id`.
  - Updated `add_elevation` in `cfimvis/tools/geometry_manipulation.py` to default to `hgrid_node_elevation` (with backward-compatible fallback to `nodes_elevation` / `elevation` if `.hgrid`-derived elevations are absent), compute `node_depth = wse - hgrid_elevation`, record full classification in `nodes_all` (`is_wet`), strictly filter active `nodes` to wet nodes (`is_wet = TRUE`, defaulting `depth_threshold` to `0.0` when `None`) prior to barycentric TWL interpolation, and log Total/Wet/Dry node counts.
  - Updated `zonal_fim.py` to ingest `hgrid_node_elevation` during preprocessing and pass `hgrid_node_elevation` and `depth_threshold` to `gm.add_elevation`.
  - Verified removal of illusory puddles via before/after inundation raster comparisons in coarse-resolution mesh regions, plus `.hgrid` parsing, dry-node masking, and missing-`.hgrid` fallback handling.
- **Strict cell masking filter (`#57`):** Updated `filter_masked` in `cfimvis/tools/zonal_operations.py` from `WHERE cf.mask IS NULL` to `WHERE cf.mask IS FALSE` to drop both `True` and `NULL` masked cells.
- **Dynamic raster edge window sizing (`#58`):** Updated `make_wse_depth_cogs`, `write_ibis_to_zarr`, and `create_in_memory_gdal_array` in `cfimvis/code/bary_interpolation.py` to clamp read/write window dimensions to DEM bounds (`min(block_size, width - x_off)`, `min(block_size, height - y_off)`).
- **CI workflow and environment fixes (`#48`, `#49`, `#52`, `#54`):**
  - Added GitHub Actions `pytest` workflow (`.github/workflows/test.yml`), pinned `python-version: "3.12"` and `mamba-version: "2.3.2"`, and added a GDAL `COG` driver check (`#48`, `#52`, `#54`).
  - Renamed Conda environment from `coastal_fim_vis22` to `coastal_fim_vis` (`#49`).
  - Restored `h5netcdf`, resolved conflicting package versions in `environment.yml`, and updated `requirements.txt` (including `pytest`) (`#48`, `#50`, `#52`).

### Added
- **Memory-efficient pipeline and multi-format outputs (`#52`):**
  - Added `--low_memory` (`-lm`, default `True`) and `--output_format` (`-of`, choices: `COG`, `ZARR`, `IN_MEMORY`, default `COG`) flags in `zonal_fim.py`.
  - Added `sparse_tile_worker`, `make_wse_depth_cogs`, `interpolate_and_rasterize`, `write_ibis_to_zarr`, and `create_in_memory_gdal_array` in `cfimvis/code/bary_interpolation.py`, and `setup_databse` in `cfimvis/tools/format_data.py`.
- **Elevation and depth masking thresholds & path validation (`#50`):**
  - Added optional `--elevation_threshold` (`-et`) and `--depth_threshold` (`-dt`) CLI flags in `zonal_fim.py`.
  - Added elevation threshold filtering in `cfimvis/tools/zonal_operations.py` and `cfimvis/tools/geometry_manipulation.py`, and depth threshold masking in `cfimvis/code/bary_interpolation.py`.
  - Added `tests/validation_checks.py` (`validate_paths`).
- **SCHISM preprocessing CLI utilities (`#59`):**
  - Added `preprocesing/schism_converter.py` to convert `hgrid.gr3` meshes to element and node GeoPackage/Parquet files (with optional mean WSE).
  - Added `preprocesing/process_spatial_mask.py` to process spatial join NetCDF data into a land mask NetCDF and filtered node ID crosswalk CSV.
  - Updated `preprocesing/README.md` with the 5-step preprocessing workflow.
- **Optional mask layers and GeoPackage export (`#58`):**
  - Added `--output_gpkg_path` (`-og`) in `zonal_fim.py` and `cfimvis/tools/mask_bounds.py` to export the combined mask to GeoPackage, and made `levee_table_name`, `nwm_table_name`, `water_table_name`, and shapefile zip extraction optional.
- **URL NetCDF reading and unit tests (`#48`):**
  - Added `is_url` support to `read_netcdf` in `cfimvis/tools/read_schisim.py`.
  - Added `tests/test_schisim.py`.

### Changed
- **Decoupled barycentric computation and rasterization (`#57`):** Split calculation and export into `compute_barycentric_values` and `rasterize_barycentric_values` in `cfimvis/code/bary_interpolation.py` and updated `zonal_fim.py`.
- **Temporary Parquet storage for faster rasterization (`#56`):** Updated `interpolate_and_rasterize` in `cfimvis/code/bary_interpolation.py` to materialize intermediate results to a UUID-named temporary Parquet file (`temp_results_*.parquet`) with automatic cleanup instead of `temp_final_results` in DuckDB.
- **Preprocessing masking pipeline update (`#51`):**
  - Updated `create_general_mask` in `cfimvis/tools/mask_bounds.py` to construct 10-degree exterior ring masks for SCHISM boundary and state boundaries, standardize geometry column names, and stack/merge valid mask components.
  - Updated `convert_elements_file` in `cfimvis/tools/format_data.py` to extract zipped shapefiles via `tempfile.TemporaryDirectory`, handle missing `elementID` or empty GeoDataFrames, and create output directories automatically.
  - Updated `zonal_fim.py` (`zip_file_path`) and `preprocesing/weights_mask_elev_table.R` (`agElementPolygons.parquet`).
- **Package metadata:** Updated `setup.py` version from `0.1.0` to `1.0.1`.

## [1.0] - 2025-03-04

### Added
- Initial release for the Atlantic/Gulf (AtlGulf) domain (tagged at [`be94ee3`](https://github.com/lynker-spatial/zonal-fim/commit/be94ee3808d6ecdcd3cb5e969220410688490df0), PR #47).
- DuckDB + Ibis barycentric interpolation pipeline for computing SCHISM-derived flood depths and WSE on 30 m grids.
- Preprocessed AtlGulf DuckDB resource URL documented in `README.md`.

[Unreleased]: https://github.com/lynker-spatial/zonal-fim/compare/v1.0.1...HEAD
[1.0.1]: https://github.com/lynker-spatial/zonal-fim/compare/v1.0...v1.0.1
[1.0]: https://github.com/lynker-spatial/zonal-fim/releases/tag/v1.0
