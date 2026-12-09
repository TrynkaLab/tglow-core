

# Unreleased

- `AICSImageReader` now reads `.ome.tif` as well as `.ome.tiff`. The default pattern is `["*.ome.tiff", "*.ome.tif"]`, and `pattern` accepts a list of globs. An explicit single pattern keeps its old meaning.
- `AICSImageReader` stores each field's actual file path (new `image_path(query)`) instead of rebuilding it from one plate-wide suffix, so a plate can mix extensions. A field that matches two files (e.g. `1.ome.tif` and `1.ome.tiff` in the same well) raises a `ValueError`.
- Indexing a well with no matching files no longer crashes with `IndexError` when it's the first well found.
- 1536-well plates (rows A–Z, AA–AF) are now supported. The row lookup (`ImageQuery.ROW_TO_ID` / `ID_TO_ROW`, `build_well_index`) used to stop at row Y, so row Z and every two-letter row failed with a `KeyError`. It now covers A–ZZ. `ImageQuery.well_id_to_index` accepts one- or two-letter rows (e.g. `AF48`) and lowercase well ids; `get_row_letter` returns two-letter labels; `AICSImageReader` indexes `AA`–`AF` row folders. New helpers: `tglow_utils.row_number_to_label` and `row_label_to_number`.
- `PerkinElmerParser.write_manifest`: the row column is now the full row label. It was the well id's first character, so `AA01` got row `A`.
- QC report, Registration tab: per-plate heatmaps of the percentage of each well's cells passing registration QC (`tab_registration.build_registration_heatmaps`).
- QC report, Scaling tab: wells with `qc_verdict = fail` in `well_qc.tsv` that fed the scaling factors (registered cells in the dynamic range, or sigmoid control wells from `sigmoid_inputs.tsv`) are added as warnings (`tab_scaling.failed_wells_used_for_scaling`). `build_scaling_tab` takes the new optional `object_features`, `well_qc_path`, `pattern` and `threshold` arguments.
- `WarningLog.info()` records a note at level `info`; the written TSV gains a `level` column. `load_warnings` reads older files without it as all warnings. The report's warnings panel shows the level and only uses warning styling when at least one entry is a warning.

# 0.2.0

- Migrated `AICSImageReader` / `AICSImageWriter` from `aicsimageio` to `bioio` + `bioio-ome-tiff`. Public API (class names, method signatures) is unchanged.
- Bumped minimum supported Python to 3.10 (required by `bioio-ome-tiff`).
- Fixed a latent bug in `AICSImageReader.read_image` where the channel=None/plane=not-None code path called `.compute()` on a plain numpy array.
- Added a pytest suite covering `AICSImageReader`/`AICSImageWriter` (previously untested).
- Added `bioio-tifffile` as a dependency - `bioio-ome-tiff` hard-requires valid OME-XML metadata, so it rejects plain TIFFs with none at all (e.g. Cellpose's `*_cp_masks.tiff` mask output), which broke `mask_reader` in `ProcessedImageProvider` after the migration above. `BioImage`'s own plugin auto-detection already falls back to any other registered plugin when one rejects a file, so this fixes mask reading with no code change - `bioio-ome-tiff` is still preferred (and unaffected) for real OME-TIFF images.
- Added rendering for QC report in the tglow pipeline

# 0.1.4
Should be backwards compatible with 0.1.3

- Added util functions for sigmoid and rescale_stack, rescale_stack_inplace
- ProccessedImageProvider now uses rescale_stack_inplace
- Removed dependency for basicpy, and replaced with a reader that loads the npz file direct


# Prior to 0.1.3

Did not keep a good record 