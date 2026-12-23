# HPCell NEWS

## HPCell 0.8.0

Merges the `hca` branch (CellNexus / Human Cell Atlas work) into `master`,
keeping the species-aware (human/mouse) pipeline from `master`.

### New features

* Added post-transformation sanity checks: `sanity_check_transform_samples()`
  (and its `HPCell` method), `sanity_check_counts_utility()`,
  `sanity_check_transform_merge()` and `append_sanity_check_report()`, plus the
  `sanity_checked_sample_stats_report.qmd` report template. Samples with
  questionable transformed counts are flagged.
* Added `apply_declared_transform()`, `impute_x_approximate_distribution()` and
  `snap_near_integer_floats()` to `transform_utility()`. The latter snaps
  floating-point residuals (e.g. 1e-5) to exact integers after transformation.
* `initialise_hpc()` gains a `default_controller` argument to set the default
  `crew` controller for targets that do not specify their own controller via
  `tar_resources()`. The `species` argument is retained.

### Changes

* `transform_utility()` now follows the `hca` implementation. The assay is
  always named `"X"` (`assay_name <- "X"`) regardless of the input assay name.
  The `identity_with_max_limit()` helper is removed.
* `transform_utility()` computes the mode on the transformed counts and only
  treats a negative mode as a problem when counts are negative.
* `calculate_pseudobulk()` no longer runs the `pseudobulk_merge` step in the
  pipeline; merging is done downstream.
* `non_batch_variation_removal()` now catches `SCTransform()` failures for edge
  cases with very few overdispersion genes, emits a warning, and returns
  `NULL` instead of stopping the pipeline.
* `cell_communication()` skips `computeCommunProbPathway()` when fewer than two
  pathways are found, and reads `sample_id` from the CellChat metadata. It keeps
  the `species_db` argument.
* `annotation_label_transfer()` keeps the mouse `SingleR` branch and attaches
  `Seurat` before calling `Azimuth::RunAzimuth()`.

## HPCell 0.7.0

### Changes

* `.h5ad` files are now read and written with `anndataR` instead of
  `zellkonverter`. `anndataR` replaces `zellkonverter` in Suggests.
* `read_data_container()` reads an `.h5ad` file with
  `anndataR::read_h5ad(as = "SingleCellExperiment", backed = TRUE)`.
  Layers keep their names. The main matrix is an HDF5-backed assay named
  `"X"`, placed after those layers.
* `save_experiment_data()` writes an `.h5ad` file with
  `anndataR::write_h5ad()` using gzip compression. The first assay is stored
  as `X`, and the function returns the object read back from that file.

## HPCell 0.6.0

### New features

* Added a `species` argument to `initialise_hpc()` (`"human"` by default) and
  threaded it through empty-droplet filtering, live-cell QC, cell-type
  annotation, and CellChat.
* Mitochondrial genes are now resolved from the species Ensembl database
  (`EnsDb.Hsapiens.v86` or `EnsDb.Mmusculus.v79`) by chromosome `MT`, for both
  gene symbols and Ensembl IDs. Ribosome genes are matched with `^(RPL|RPS)`
  for human and `^(Rpl|Rps)` for mouse, mapping Ensembl IDs to symbols first.
* Human cells are annotated with Blueprint, Monaco, and optional Azimuth.
  Mouse cells are annotated with `celldex::MouseRNAseqData` (fine and coarse
  labels). CellChat uses `CellChatDB` and `PPI` for the selected species.

## HPCell 0.5.3

### Bug fixes

* Fixed `transform_utility()` to no longer assume the first assay of the input
  object is named `"X"`. The canonical output assay name `"X"` is now set
  explicitly via a single `assay_name` variable rather than being inferred from
  the input, so inputs whose first assay carries any other name are handled
  correctly.

### Warnings

* `transform_utility()` now emits a warning when the input SCE's assay is not
  named `"X"`, reporting the original name before renaming it to `"X"` for
  downstream consistency.