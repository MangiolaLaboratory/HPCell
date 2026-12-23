#' Initialise an HPCell Targets Pipeline
#'
#' @description
#' Sets up and writes a `targets` pipeline script for HPCell. Saves input data
#' and configuration to disk, then returns an `HPCell` object that downstream
#' grammar functions (e.g. `remove_empty_DropletUtils`, `evaluate_hpc`) can
#' extend before the pipeline is executed with `evaluate_hpc()`.
#'
#' @param input_hpc Named character vector of paths to input data files, one
#'   element per sample. If names are not set, integer indices are used.
#' @param store Directory path where pipeline files and targets store are written.
#' @param computing_resources A `crew` controller object (or list of controllers)
#'   specifying the computing back-end. Defaults to a local single-worker controller.
#' @param default_controller Optional character name of the default `crew`
#'   controller to use for targets that do not specify their own controller.
#'   Passed to `targets::tar_resources(crew = tar_resources_crew(controller = ...))`.
#'   `NULL` uses targets defaults.
#' @param tier Integer vector (same length as `input_hpc`) assigning each sample
#'   to a processing tier for tiered execution. Default: all samples in tier 1.
#' @param debug_step Character name of a single target to debug; passed to
#'   `targets::tar_option_set(debug = ...)`. `NULL` disables debugging.
#' @param RNA_assay_name Name of the RNA assay in the input Seurat/SCE object.
#' @param gene_nomenclature Character scalar indicating gene identifier type in
#'   the input data. One of `"symbol"` or `"ensembl"`.
#' @param data_container_type Character scalar specifying the input data format.
#'   Accepted values: `"sce_rds"` (SingleCellExperiment RDS),
#'   `"seurat_rds"` (Seurat RDS), `"sce_hdf5"` (HDF5-backed SCE),
#'   `"seurat_h5"` (HDF5-backed Seurat), `"anndata"` (`.h5ad`, read with the
#'   suggested package `anndataR`).
#' @param verbosity Reporter string passed to `targets::tar_make()`. Defaults to
#'   the current targets configuration value.
#' @param error Error-handling strategy passed to `targets::tar_option_set()`.
#'   `NULL` uses the targets default.
#' @param update Cue mode string for `targets::tar_cue()`, controlling when
#'   targets are re-run. Default: `"thorough"`.
#' @param garbage_collection Numeric interval (in targets) at which R garbage
#'   collection is triggered during the pipeline run. Default: `0` (disabled).
#' @param workspace_on_error Logical; if `TRUE`, saves a workspace snapshot when
#'   a target errors. Default: `FALSE`.
#' @param species Species used for gene annotation, QC, and CellChat. One of
#'   `"human"` or `"mouse"`. Default: `"human"`.
#' @return An `HPCell` S3 object containing the initialisation arguments, ready
#'   to be extended with pipeline step functions.
#'
#' @importFrom glue glue
#' @importFrom targets tar_script
#' @import crew.cluster
#' @import tarchetypes
#' @import targets
#' @import ggplot2
#' @import ggupset
#' @import here
#' @import crew
#' @importFrom future tweak
#' @import crew
#' @import crew.cluster
#' @export
initialise_hpc <- function(input_hpc,
                           store =  targets::tar_config_get("store"),
                           computing_resources = crew_controller_local(workers = 1),
                           default_controller = NULL,
                           tier = rep(1, length(input_hpc)),
                           debug_step = NULL,
                           RNA_assay_name = "RNA",
                           gene_nomenclature = "symbol",
                           data_container_type,
                           verbosity = targets::tar_config_get("reporter_make"),
                           error = NULL,
                           update = "thorough",
                           garbage_collection = 0,
                           workspace_on_error = FALSE,
                           species = "human"
                          ) {
  
  # Capture all arguments including defaults
  args_list <- as.list(environment())
  
  # if simple names are not set, use integers
  if(input_hpc |> names() |> is.null())
    input_hpc = input_hpc |> set_names(seq_len(length(input_hpc)))
  

  # Optionally, you can evaluate the arguments if they are expressions
  args_list <- lapply(args_list, eval, envir = parent.frame())
  
  # Write targets
  dir.create(store, showWarnings = FALSE, recursive = TRUE)
  data_file_names = glue("{store}/{names(input_hpc)}.rds")
  
  # Save parameters to files?
  input_hpc |> as.list() |>  saveRDS("input_file.rds")
  input_hpc |> names() |> saveRDS("sample_names.rds")
  
  gene_nomenclature |> saveRDS("temp_gene_nomenclature.rds")
  data_container_type |> saveRDS("data_container_type.rds")
  computing_resources |> saveRDS("temp_computing_resources.rds")
  species |> saveRDS("temp_species.rds")
  
  tiers = tier |> 
    get_positions() 
  
  # Write pipeline to a file
  {
    library(HPCell)
    do.call("library", list("dplyr"))
    do.call("library", list("magrittr"))
    do.call("library", list("tibble"))
    do.call("library", list("targets"))
    do.call("library", list("tarchetypes"))
    do.call("library", list("crew"))
    do.call("library", list("crew.cluster"))
    
    tar_option_set(
      memory = "transient",
      garbage_collection = g,
      storage = "worker",
      retrieval = "worker",
      error = e,
      # format = "qs",
      debug = d, # Set the target you want to debug.
      cue = tar_cue(mode = u), # Force skip non-debugging outdated targets.
      controller = crew_controller_group ( readRDS("temp_computing_resources.rds") ), 
      packages = c("HPCell"),
      trust_object_timestamps = TRUE, 
      workspace_on_error = w,
      resources = if (!is.null(dc)) tar_resources(crew = tar_resources_crew(controller = dc)) else tar_resources()
    )
     
    target_list = list(  )
    
    } |> 
    substitute(env = list(d = debug_step, e = error, u = update, g = garbage_collection, w = workspace_on_error, dc = default_controller)) |> 
    tar_script_append2(script = glue("{store}.R"), append = FALSE)

  
  input_hpc = 
    list(initialisation = args_list ) |>

    add_class("HPCell")
  
  
  input_hpc |> 
    
    # Nomenclature
    hpc_single("temp_gene_nomenclature_file", "temp_gene_nomenclature.rds", format = "file") |> 
    
    hpc_single(
      target_output = "gene_nomenclature", 
      user_function = readRDS |> quote(),
      file = "temp_gene_nomenclature_file" |> is_target(), 
      deployment = "main"
    ) |>
    
    # Species
    hpc_single("temp_species_file", "temp_species.rds", format = "file") |> 
    
    hpc_single(
      target_output = "species", 
      user_function = readRDS |> quote(),
      file = "temp_species_file" |> is_target(), 
      deployment = "main"
    ) |>
    
    # Container class
    hpc_single("data_container_type_file", "data_container_type.rds", format = "file") |> 
    
    hpc_single(
      target_output = "data_container_type", 
      user_function = readRDS |> quote(),
      file = "data_container_type_file" |> is_target(), 
      deployment = "main"
    ) |>
    
    # Sample names
    hpc_single("sample_names_file", "sample_names.rds", format = "file") |> 
    
    hpc_single(
      target_output = "sample_names", 
      user_function = readRDS |> quote(),
      file = "sample_names_file" |> is_target(), 
      deployment = "main", 
      iterate = "map"
    ) |> 
    
    # Files
    hpc_single("read_file_list_file", "input_file.rds", format = "file") |> 
    
    hpc_single(
      target_output = "read_file_list", 
      user_function = readRDS |> quote(),
      file = "read_file_list_file" |> is_target(), 
      deployment = "main", 
      iterate = "map"
    ) |> 
  
    hpc_iterate(
      target_output = "data_object", 
      user_function = read_data_container |> quote() ,
      file  = "read_file_list" |> is_target(),
      container_type = data_container_type
    )
  
}




#' Identify Empty Droplets Using DropletUtils
#'
#' @description
#' Adds an empty-droplet identification step to the HPCell pipeline using
#' `DropletUtils::emptyDrops()`.
#'
#' @param input_hpc An `HPCell` object (or a `Seurat` object for the Seurat method).
#' @param total_RNA_count_check Minimum total RNA count threshold used as the
#'   lower bound for empty-droplet testing. `NULL` uses the default.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write results to.
#' @param ... Additional arguments passed to the underlying method.
#' @return The updated `HPCell` object with the empty-droplet step appended.
#' @export
remove_empty_DropletUtils <- function(input_hpc, total_RNA_count_check = NULL, target_input = "data_object", target_output = "empty_tbl", ...) {
  UseMethod("remove_empty_DropletUtils")
}

#' @rdname remove_empty_DropletUtils
#' @export
remove_empty_DropletUtils.Seurat = function(input_hpc, total_RNA_count_check = NULL, target_input = "data_object", target_output = "empty_tbl", ...) {
  # Capture all arguments including defaults
  args_list <- as.list(environment())
  
  # Optionally, you can evaluate the arguments if they are expressions
  args_list <- lapply(args_list, eval, envir = parent.frame())
  
  list(initialisation = list(input_hpc = input_hpc)) |>
    add_class("HPCell") |>
    remove_empty_DropletUtils()
  
}

#' @rdname remove_empty_DropletUtils
#' @export
remove_empty_DropletUtils.HPCell = function(input_hpc, total_RNA_count_check = NULL, target_input = "data_object", target_output = "empty_tbl",...) {
  
  input_hpc |> 
    hpc_iterate(
      target_output = target_output, 
      user_function = empty_droplet_id |> quote() , 
      input_read_RNA_assay = target_input |> is_target(),
      total_RNA_count_check = total_RNA_count_check,
      feature_nomenclature = "gene_nomenclature" |> is_target(),
      species_db = "species" |> is_target()
    )
  
}

#' Filter Empty Droplets by RNA Feature Threshold
#'
#' @description
#' Adds an empty-droplet filtering step based on a minimum RNA feature count
#' threshold rather than the statistical DropletUtils test.
#'
#' @param input_hpc An `HPCell` object (or a `Seurat` object for the Seurat method).
#' @param RNA_feature_threshold List of per-sample minimum feature thresholds.
#'   Defaults to 200 features per sample.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write results to.
#' @param ... Additional arguments passed to the underlying method.
#' @return The updated `HPCell` object with the threshold-based filtering step appended.
#' @export
remove_empty_threshold <- function(input_hpc, RNA_feature_threshold = input_hpc$initialisation$input_hpc |> map(~200), target_input = "data_object", target_output = "empty_tbl", ...) {
  UseMethod("remove_empty_threshold")
}

#' @rdname remove_empty_threshold
#' @export
remove_empty_threshold.Seurat = function(input_hpc, RNA_feature_threshold = NULL, target_input = "data_object", target_output = "empty_tbl", ...) {
  # Capture all arguments including defaults
  args_list <- as.list(environment())
  
  # Optionally, you can evaluate the arguments if they are expressions
  args_list <- lapply(args_list, eval, envir = parent.frame())
  
  list(initialisation = list(input_hpc = input_hpc)) |>
    add_class("HPCell") |>
    remove_empty_threshold()
  
}

#' @rdname remove_empty_threshold
#' @export
remove_empty_threshold.HPCell = function(input_hpc,  RNA_feature_threshold = input_hpc$initialisation$input_hpc |> map(~200),
                                         target_input = "data_object", target_output = "empty_tbl",...) {
  
  RNA_feature_threshold |> saveRDS("RNA_feature_thresh.rds")
  
  input_hpc |> 
    
    # Track the file
    hpc_single("RNA_feature_thresh_file", "RNA_feature_thresh.rds", format = "file") |> 
    hpc_iterate(
      target_output = "RNA_feature_thresh", 
      user_function = readRDS |> quote() ,
      file = "RNA_feature_thresh_file" |> is_target() 
    ) |>
    
    hpc_iterate(
      target_output = target_output, 
      user_function = empty_droplet_threshold |> quote() , 
      input_read_RNA_assay = target_input |> is_target(),
      RNA_feature_threshold = "RNA_feature_thresh" |> is_target(),
      feature_nomenclature = "gene_nomenclature" |> is_target(),
      species_db = "species" |> is_target()
    )
  
  
}

target_chunk_undefined_remove_empty_threshold = function(input_hpc){
  input_hpc |> 
    hpc_iterate(
      target_output = "empty_tbl", 
      user_function = (function(x) x |> as_tibble() |>  select(.cell) |> mutate(empty_droplet = FALSE)) |> quote() , 
      x = "data_object" |> is_target(),
      packages = c("dplyr", "tidySingleCellExperiment", "tidyseurat")
    )
}

#' Remove Dead Cells Using scuttle
#'
#' @description
#' Adds a dead-cell removal step to the HPCell pipeline using `scuttle` QC
#' metrics (mitochondrial fraction, library size, etc.).
#'
#' @param input_hpc An `HPCell` object.
#' @param group_by Optional character column name used to stratify QC thresholds
#'   per group (e.g. sample or cell type). `NULL` applies global thresholds.
#' @param target_output Name of the targets target to write alive-cell results to.
#' @param target_input Name of the targets target providing the data object.
#' @param target_empty_droplets Name of the targets target with empty-droplet calls.
#' @param target_annotation Name of the targets target with cell-type annotation
#'   (used when `group_by` is annotation-based). `NULL` skips annotation grouping.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the dead-cell removal step appended.
#' @export
remove_dead_scuttle <- function(input_hpc,
                                group_by = NULL,
                                target_output = "alive_tbl",
                                target_input = "data_object",
                                target_empty_droplets = "empty_tbl",
                                target_annotation = NULL,
                                ...) {
  UseMethod("remove_dead_scuttle")
}

#' @rdname remove_dead_scuttle
#' @export
remove_dead_scuttle.HPCell = function(
    input_hpc, 
    group_by = NULL, 
    target_output = "alive_tbl",
    target_input = "data_object", 
    target_empty_droplets = "empty_tbl",
    target_annotation = NULL,
    ...
  ) {
  
  input_hpc |> 
    hpc_iterate(
      target_output = target_output, 
      user_function = alive_identification |> quote() , 
      input_read_RNA_assay = target_input |> safe_as_name(), 
      empty_droplets_tbl = target_empty_droplets |> safe_as_name() ,
      cell_type_ensembl_harmonised_tbl = target_annotation |> safe_as_name() ,
      cell_type_column = group_by,
      feature_nomenclature = "gene_nomenclature" |> is_target(),
      species_db = "species" |> is_target()
    )
  
}


#' Score Cell Cycle Phase with Seurat
#'
#' @description
#' Adds a cell-cycle scoring step to the HPCell pipeline using
#' `Seurat::CellCycleScoring()`.
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write cell-cycle scores to.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the cell-cycle scoring step appended.
#' @export
score_cell_cycle_seurat <- function(input_hpc, target_input = "data_object", target_output = "cell_cycle_tbl",...) {
  UseMethod("score_cell_cycle_seurat")
}

#' @rdname score_cell_cycle_seurat
#' @export
score_cell_cycle_seurat.HPCell = function(input_hpc, target_input = "data_object", target_output = "cell_cycle_tbl", ...) {
  
  input_hpc |> 
    hpc_iterate(
      target_output = target_output, 
      user_function = cell_cycle_scoring |> quote() , 
      input_read_RNA_assay = target_input |> is_target(), 
      empty_droplets_tbl = "empty_tbl" |> is_target() ,
      feature_nomenclature = "gene_nomenclature" |> is_target(),
      species_db = "species" |> is_target()
    )
  
}

#' Remove Doublets Using scDblFinder
#'
#' @description
#' Adds a doublet-detection and removal step to the HPCell pipeline using
#' `scDblFinder`.
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write doublet calls to.
#' @param target_empry_droplets Name of the targets target with empty-droplet
#'   calls (note: historical spelling retained for compatibility).
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the doublet-removal step appended.
#' @export
remove_doublets_scDblFinder <- function(
    input_hpc, target_input = "data_object", target_output = "doublet_tbl",
    target_empry_droplets = "empty_tbl",
    # , target_annotation = "annotation_tbl", reference_label_group_by = "monaco_first.labels.fine"
    ...) {
  UseMethod("remove_doublets_scDblFinder")
}

#' @rdname remove_doublets_scDblFinder
#' @export
remove_doublets_scDblFinder.HPCell = function(
    input_hpc, target_input = "data_object", target_output = "doublet_tbl",
    target_empry_droplets = "empty_tbl",
    # , target_annotation = "annotation_tbl",
    # reference_label_group_by = "monaco_first.labels.fine"
    ...
  ) {

  input_hpc |>
    hpc_iterate(
      target_output = target_output,
      user_function = doublet_identification |> quote() ,
      input_read_RNA_assay = target_input |> is_target(),
      empty_droplets_tbl = target_empry_droplets |> is_target() ,
      # annotation_label_transfer_tbl = target_annotation |> is_target(),
      # reference_label_fine = reference_label_group_by
    )

}

#' Annotate Cell Types via Azimuth Label Transfer
#'
#' @description
#' Adds an Azimuth-based cell-type annotation step to the HPCell pipeline.
#'
#' @param input_hpc An `HPCell` object.
#' @param azimuth_reference Optional Azimuth reference object or reference name
#'   string. `NULL` uses the default Azimuth PBMC reference.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write annotation results to.
#' @param target_empty_droplets Name of the targets target with empty-droplet calls.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the annotation step appended.
#' @export
annotate_cell_type <- function(input_hpc, azimuth_reference = NULL, target_input = "data_object", 
                               target_output = "annotation_tbl", target_empty_droplets = "empty_tbl", ...) {
  UseMethod("annotate_cell_type")
}

#' @rdname annotate_cell_type
#' @export
annotate_cell_type.HPCell = function(input_hpc, azimuth_reference = NULL, target_input = "data_object", 
                                     target_output = "annotation_tbl", target_empty_droplets = "empty_tbl", ...) {
  

  input_hpc |> 
  
    hpc_iterate(
      target_output = target_output, 
      user_function = annotation_label_transfer |> quote() , 
      input_read_RNA_assay = target_input |> is_target(), 
      empty_droplets_tbl = target_empty_droplets |> safe_as_name() ,
      reference_azimuth = azimuth_reference,
      feature_nomenclature = "gene_nomenclature" |> is_target() ,
      species_db = "species" |> is_target()
    )
  
}

#' Normalise Abundance with Seurat SCTransform
#'
#' @description
#' Adds a Seurat SCTransform normalisation step to the HPCell pipeline for
#' variance-stabilising normalisation and optional batch/covariate regression.
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write the SCT matrix to.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the SCTransform step appended.
#' @export
normalise_abundance_seurat_SCT <- function(input_hpc, factors_to_regress = NULL,
                                           target_input = "data_object",
                                           target_output = "sct_matrix", ...) {
  UseMethod("normalise_abundance_seurat_SCT")
}

#' @rdname normalise_abundance_seurat_SCT
#' @param factors_to_regress Character vector of column names in the Seurat
#'   object metadata to regress out during SCTransform. `NULL` applies no
#'   regression.
#' @export
normalise_abundance_seurat_SCT.HPCell = function(input_hpc, factors_to_regress = NULL, target_input = "data_object", 
                                                 target_output = "sct_matrix", ...) {
  
  input_hpc |> 
  hpc_iterate(
    target_output = target_output, 
    user_function = non_batch_variation_removal |> quote() , 
    input_read_RNA_assay = target_input |> is_target(), 
    empty_droplets_tbl = "empty_tbl" |> is_target() ,
    alive_identification_tbl = "alive_tbl" |> is_target(),
    doublet_identification_tbl = "doublet_tbl" |> is_target(),
    # cell_cycle_score_tbl = "cell_cycle_tbl" |> is_target(),
    factors_to_regress = factors_to_regress,
    external_path = glue("{input_hpc$initialisation$store}/external"),
    container_type = "data_container_type" |> is_target() ,
    ...
  )
  
}

#' Cluster Cells into Metacells
#'
#' @description
#' Adds a metacell clustering step to the HPCell pipeline using SuperCell.
#' Cells are grouped by cell type and then aggregated into metacells.
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the data object.
#' @param target_celltype_ensembl Name of the targets target with consensus
#'   cell-type annotation.
#' @param target_output Name of the targets target to write metacell membership to.
#' @param target_empry_droplets Name of the targets target with empty-droplet calls
#'   (note: historical spelling retained for compatibility).
#' @param target_alive Name of the targets target with alive-cell calls.
#' @param target_doublet Name of the targets target with doublet calls.
#' @param group_by Optional character column name used to stratify metacell
#'   construction by cell type or other grouping variable.
#' @param cell_per_metacell Target number of cells per metacell. Default: `1`
#'   (one-to-one; effectively no aggregation).
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the metacell clustering step appended.
#' @export
cluster_metacell <- function(input_hpc, target_input = "data_object", 
                             target_celltype_ensembl = "cell_type_concensus_tbl",
                             target_output = "metacell_tbl", target_empry_droplets = "empty_tbl",
                             target_alive = "alive_tbl", target_doublet = "doublet_tbl",
                             group_by = NULL, 
                             cell_per_metacell = 1,
                             ...) {
  UseMethod("cluster_metacell")
}

#' @rdname cluster_metacell
#' @export
cluster_metacell.HPCell = function(input_hpc,  target_input = "data_object", 
                                   target_celltype_ensembl = "cell_type_concensus_tbl",
                                   target_output = "metacell_tbl",  target_empry_droplets = "empty_tbl",
                                   target_alive = "alive_tbl", target_doublet = "doublet_tbl",
                                   group_by = NULL, 
                                   cell_per_metacell = 1,
                                   ...) {
  
  input_hpc |> 
    hpc_iterate(
      target_output = target_output, 
      user_function = split_sample_cell_type_calculate_metacell_membership |> quote() , 
      sample_sce = target_input |> is_target(), 
      cell_type_tbl = target_celltype_ensembl |> is_target(),
      empty_droplets_tbl = target_empry_droplets |> is_target(),
      alive_identification_tbl = target_alive |> is_target(),
      doublet_identification_tbl = target_doublet |> is_target(),
      x = group_by,
      min_cells_per_metacell = 1,
      ...
    )
}

#' Calculate Pseudobulk Aggregates
#'
#' @description
#' Adds a pseudobulk aggregation step to the HPCell pipeline. Cells are
#' grouped by sample and optionally by cell type before summing counts into
#' a `SummarizedExperiment`.
#'
#' @param input_hpc An `HPCell` object.
#' @param group_by Optional character column name by which cells are further
#'   grouped within each sample (e.g. cell type). `NULL` aggregates all cells
#'   per sample.
#' @param target_input Name of the targets target providing the data object.
#' @param target_celltype_ensembl Name of the targets target with consensus
#'   cell-type annotation.
#' @param target_output Name of the targets target to write the pseudobulk
#'   `SummarizedExperiment` to.
#' @return The updated `HPCell` object with the pseudobulk step appended.
#' @export
calculate_pseudobulk <- function(input_hpc, group_by = NULL, target_input = "data_object", 
                                 target_celltype_ensembl = "cell_type_concensus_tbl",
                                 target_output = "pseudobulk_se") {
  UseMethod("calculate_pseudobulk")
}

#' @rdname calculate_pseudobulk
#' @export
calculate_pseudobulk.HPCell = function(input_hpc, group_by = NULL, target_input = "data_object", 
                                       target_celltype_ensembl = "cell_type_concensus_tbl",
                                       target_output = "pseudobulk_se") {
  
  pseudobulk_sample = 
    glue("{target_output}_iterated") |> 
    # This is important otherwise targets fails with glue
    as.character()
  
  input_hpc |> 
    
    # aggregate each
    hpc_iterate(
      target_output = pseudobulk_sample, 
      user_function = create_pseudobulk |> quote() , 
      input_read_RNA_assay = target_input |> is_target(), 
      sample_names_vec = "sample_names" |> is_target(),
      empty_droplets_tbl = "empty_tbl" |> is_target() ,
      alive_identification_tbl = "alive_tbl" |> is_target(),
      cell_cycle_score_tbl = "cell_cycle_tbl" |> is_target(),
      annotation_label_transfer_tbl = "annotation_tbl" |> is_target(),
      cell_type_ensembl_harmonised_tbl = target_celltype_ensembl |> is_target(),
      doublet_identification_tbl = "doublet_tbl" |> is_target(),
      x = group_by,
      external_path = glue("{input_hpc$initialisation$store}/external") |> as.character(),
      container_type = "data_container_type" |> is_target() 
    )
    
    # merge: merge step is performed scalably in downstream 
    # hpc_merge(
    #   target_output = target_output,
    #   user_function = pseudobulk_merge |> quote(),
    #   external_path = glue("{input_hpc$initialisation$store}/external") |> as.character(),
    #   pseudobulk_list = pseudobulk_sample |> is_target(),
    #   packages = c("tidySummarizedExperiment", "HPCell")
    # )
  
  
}

#' Ligand-Receptor Analysis Using CellChat
#'
#' @description
#' Adds a ligand-receptor communication analysis step to the HPCell pipeline
#' using the CellChat framework.
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the data object.
#' @param target_output Name of the targets target to write CellChat results to.
#' @param target_empty_droplets Name of the targets target with empty-droplet calls.
#' @param target_alive_tbl Name of the targets target with alive-cell calls.
#' @param target_doublet_tbl Name of the targets target with doublet calls.
#' @param target_cell_type Name of the targets target with consensus cell-type
#'   annotation.
#' @param group_by Column name in the cell metadata used to define cell groups
#'   for communication inference. Default: `"cell_type"`.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the CellChat step appended.
#' @export
ligand_receptor_cellchat <- function(
    input_hpc, target_input = "data_object", target_output = "ligand_receptor_tbl",  
    target_empty_droplets = "empty_tbl",  target_alive_tbl = "alive_tbl", 
    target_doublet_tbl = "doublet_tbl", target_cell_type = "cell_type_concensus_tbl", 
    group_by = "cell_type", ...) {
  UseMethod("ligand_receptor_cellchat")
}

#' @rdname ligand_receptor_cellchat
#' @export
ligand_receptor_cellchat.HPCell = function(
    input_hpc, target_input = "data_object", target_output = "ligand_receptor_tbl", 
    target_empty_droplets = "empty_tbl", target_alive_tbl = "alive_tbl", 
    target_doublet_tbl = "doublet_tbl", target_cell_type = "cell_type_concensus_tbl", 
    group_by = "cell_type", ...) {
  
  input_hpc |> 
    hpc_iterate(
      target_output = target_output, 
      user_function = cell_communication |> quote() , 
      input_read_RNA_assay = target_input |> is_target(), 
      empty_droplets_tbl = target_empty_droplets |> is_target() ,
      alive_identification_tbl = target_alive_tbl |> is_target(),
      doublet_identification_tbl = target_doublet_tbl |> is_target(),
      cell_type_tbl = target_cell_type |> is_target(),
      cell_type_column = group_by,
      feature_nomenclature = "gene_nomenclature" |> is_target(),
      species_db = "species" |> is_target(),
      ...
    )
  
}

#' Retrieve Preprocessed Single-Cell Object
#'
#' @description
#' Adds a step to the HPCell pipeline that assembles and returns the
#' fully preprocessed single-cell object (with QC, normalisation, and
#' annotation metadata attached).
#'
#' @param input_hpc An `HPCell` object.
#' @param target_input Name of the targets target providing the raw data object.
#' @param target_output Name of the targets target to write the final
#'   preprocessed single-cell object to.
#' @param ... Additional arguments (unused; for method dispatch).
#' @return The updated `HPCell` object with the single-cell retrieval step appended.
#' @export
get_single_cell <- function(input_hpc, target_input = "data_object", target_output = "single_cell",...) {
  UseMethod("get_single_cell")
}

#' @rdname get_single_cell
#' @export
get_single_cell.HPCell = function(input_hpc, target_input = "data_object", target_output = "single_cell", ...) {
  
  input_hpc |> 
    
    # aggregate each
    hpc_iterate(
      target_output = target_output, 
      user_function = preprocessing_output |> quote() , 
      input_read_RNA_assay = target_input |> is_target(), 
      empty_droplets_tbl = "empty_tbl" |> is_target() ,
      non_batch_variation_removal_S = "sct_matrix" |> is_target(), 
      alive_identification_tbl = "alive_tbl" |> is_target(),
      cell_cycle_score_tbl = "cell_cycle_tbl" |> is_target(),
      annotation_label_transfer_tbl = "annotation_tbl" |> is_target(),
      doublet_identification_tbl = "doublet_tbl" |> is_target()
    )
  
  
}


#' Test Differential Abundance for HPCell
#'
#' This function tests differential abundance for HPCell objects.
#'
#' @name test_differential_abundance-HPCell-method
#' @rdname test_differential_abundance
#' @noRd
#'
#' @importFrom tidybulk test_differential_abundance
#' @param .data An HPCell object.
#' @param .formula A formula used to model the design matrix.
#' @param .sample Sample parameter.
#' @param .transcript Transcript parameter.
#' @param .abundance Abundance parameter.
#' @param contrasts Contrasts parameter.
#' @param method Method parameter, default is "edgeR_quasi_likelihood".
#' @param test_above_log2_fold_change Test above log2 fold change.
#' @param scaling_method Scaling method, default is "TMM".
#' @param omit_contrast_in_colnames Omit contrast in column names.
#' @param prefix Prefix parameter.
#' @param action Action parameter, default is "add".
#' @param ... Additional parameters.
#' @param significance_threshold Significance threshold.
#' @param fill_missing_values Fill missing values.
#' @param .contrasts Contrasts parameter.
#' @return The result of the differential abundance test.
#'
# setMethod(
#   "test_differential_abundance",
#   signature(.data = "HPCell"),
#   function(.data, .formula, .sample = NULL, .transcript = NULL,
#            .abundance = NULL, contrasts = NULL, method = "edgeR_quasi_likelihood",
#            test_above_log2_fold_change = NULL, scaling_method = "TMM",
#            omit_contrast_in_colnames = FALSE, prefix = "", action = "add", factor_of_interest = NULL,
#            target_input = "pseudobulk_se", target_output = "de", group_by_column = NULL,
#            ..., significance_threshold = NULL, fill_missing_values = NULL,
#            .contrasts = NULL) {
# 
#       if(.formula |> deparse() |> str_detect("\\|"))
#         factory_de_random_effect(
#           se_list_input = target_input,
#           output_se = target_output,
#           formula=.formula,
#           #method="edger_robust_likelihood_ratio",
#           tiers = tiers,
#           factor_of_interest = factor_of_interest,
#           .abundance = .abundance
#         )
# 
#       else
# 
#         .data |>
# 
#           hpc_single(
#             target_output = "chunk_tbl",
#             user_function = function(x){ x |> rownames() |> feature_chunks()} |> quote(),
#             x = "pseudobulk_se" |> is_target()
#           ) |>
# 
#           hpc_single(
#             target_output = "pseudobulk_group_list",
#             user_function = group_split |> quote(),
#             .tbl  = target_input  |> is_target(),
#             gr = as.name(gr) |> substitute(env = list(gr = group_by_column)),
#             packages = c("tidySummarizedExperiment", "S4Vectors", "targets"),
# 
#             # I need this because targets does not know the output
#             # is a list I need to iterate on outside the tiers
#             iterate = "map"
#           ) |>
# 
# 
#           hpc_iterate(
#             target_output = target_output,
#             user_function = internal_de_function |> quote() ,
#             x = "pseudobulk_group_list" |> is_target(),
#             fi = factor_of_interest,
#             a = .abundance,
#             formul = .formula,
#             m = method,
#             packages="tidybulk"
#           )
# 
# 
# 
# })



    #   
    #   factory_collapse(
    #     "colapsed_preprocessing_output",
    #     bind_rows(preprocessing_output_S) ,
    #     "preprocessing_output_S",
    #     tiers
    #   ),
    #   
    #   tar_render(
    #     name = preprocessing_report,
    #     path = paste0(system.file(package = "HPCell"), "/rmd/preprocessing_report.Rmd"),
    #     params = list(
    #       x1 = collapsed_preprocessing_output, 
    #       x2 = group_by|> quo_name()
    #     )
    # ) 


# generate_report = function(tiers){
# 
#   list(
#     factory_split(
#       "final_report",
#       command = {read_file |>
#         read_data_container(container_type = data_container_type) |>
#         # tar_render(
#         #   name = empty_droplets_report,
#         #   path =  paste0(system.file(package = "HPCell"), "/rmd/Empty_droplet_report.Rmd"),
#         #   params = list(x1 = empty_droplets_tbl,
#         #                 # x2 = empty_droplets_tbl,
#         #                 # x3 = annotation_label_transfer_tbl
#         #                 # x4 = tar_read(unique_tissues, store = store),
#         #                 # x5 = sample_column |> quo_name()
#         #                 )) |>
#           quote()
#         },
#         tiers,
#         arguments_to_tier = "read_file",
#         other_arguments_to_tier = c("empty_droplets_tbl"
#                                     # "annotation_label_transfer_tbl",
#                                     # "doublet_identification_tbl"),
#         ),
#         other_arguments_to_map = c("empty_droplets_tbl"
#                                    # "annotation_label_transfer_tbl",
#                                    # "doublet_identification_tbl")
#       )
#     )
# 
#   )
# 
# }



#' Execute the HPCell Targets Pipeline
#'
#' @description
#' Closes the pipeline target list and calls `targets::tar_make()` to execute
#' all queued steps. If `get_single_cell()` was the last step, returns the
#' assembled single-cell object; otherwise returns the `tar_meta()` table.
#'
#' @param input_hpc An `HPCell` object constructed by `initialise_hpc()` and
#'   extended with one or more pipeline step functions.
#' @return Either the assembled single-cell object (if `get_single_cell()` was
#'   called) or a `tibble` with targets metadata.
#' @name evaluate_hpc
#' @export
evaluate_hpc <- function(input_hpc) {
  UseMethod("evaluate_hpc")
}

#' @importFrom glue glue
#' @importFrom purrr imap
#' @export
evaluate_hpc.HPCell = function(input_hpc) {
  
  #-----------------------#
  # Close pipeline
  #-----------------------#
  
  # Call final list
  tar_script_append({
    target_list 
  }, script = glue("{input_hpc$initialisation$store}.R"))
  
  if(input_hpc$initialisation$debug_step |> is.null())
    my_callr_function =  callr::r
  else
    my_callr_function =  NULL
  
  tar_make(
    callr_function = my_callr_function,
    script = glue("{input_hpc$initialisation$store}.R"),
    store = input_hpc$initialisation$store, 
    reporter = input_hpc$initialisation$verbosity 
  )
  
  # # Example usage:
  # c(
  #   "input_file.rds",
  #   "temp_computing_resources.rds",
  #   "temp_debug_step.rds",
  #   "sample_names.rds",
  #   "total_RNA_count_check.rds",
  #   "temp_group_by.rds",
  #   "factors_to_regress.rds",
  #   "pseudobulk_group_by.rds",
  #   "temp_gene_nomenclature.rds"
  # ) |> 
  #   remove_files_safely()
  
  # If get_single_cell is called then return the object 
  if(input_hpc$last_call |> is.null() |> not())
    return(
      tar_meta(store = glue("{input_hpc$initialisation$store}")) |> 
        filter(name |> str_detect("single_cell_?.*$"), type=="pattern") |> 
        pull(name) |> 
        map(tar_read_raw) |> 
        unlist() |> 
        do.call(cbind, args = _) 
    )
  
  else
    return(
      tar_meta(store = glue("{input_hpc$initialisation$store}")) |> 
        filter(name |> str_detect("single_cell_?.*$"), type=="pattern") 
    )
}

#' Print an HPCell Object
#'
#' @description
#' Prints a summary of an `HPCell` pipeline object by evaluating it and
#' displaying the resulting targets metadata or single-cell object.
#'
#' @param x An `HPCell` object.
#' @param ... Additional arguments passed to `print()`.
#' @return Invisibly returns the printed object (called for its side effect).
#' @importFrom methods show
#' @export
print.HPCell <- function(x, ...){
  
  x |>
    evaluate_hpc() |> 
    print()
}