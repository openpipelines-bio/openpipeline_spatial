# openpipeline_spatial x.x.x

## BREAKING CHANGES

* `workflows/spatial_domains/nichecompass_leiden`: moved from the `workflows/niche` namespace (PR #87).

* `workflows/ingestion/spaceranger_hd_mapping`: Change the default of `--create_bam` from `false` to `true` to match other workflows and the Space Ranger recommendations. Set `--create_bam false` to keep the previous behaviour (PR #104).

* Updated AnnData to 0.13.4, MuData to 0.4.1, SpatialData to 0.9.0, SpatialData-IO to 0.7.2, Scanpy to 1.12.5, anndataR to 1.2.3 and Pandas to 3 (PR #107, #110):
  - Modality `.obs`/`.var` columns are no longer synced to the global `.obs`/`.var` of the MuData object.
  - String columns that are not categorical are now written to H5MU as `nullable-string-array`. Readers based on older `anndata` (< 0.11) or `anndataR` (< 1.2.3) can not read these files.
  - `nichecompass/nichecompass`, `nichecompass/gene_program_mask`: switched the base image to `python:3.12-slim` and pinned `nichecompass` to `0.3.3`, patched for Pandas 3.
  - `convert/from_h5mu_to_spatialexperiment`, `convert/from_h5mu_to_seurat_with_fov`: pinned `anndataR` to `1.2.3` through a shared `src/base/requirements/anndataR.yaml`, to support reading `nullable-string-array` columns.

* Bumped OpenPipeline from `v4.1.0` to `v5.0.0`. See the [OpenPipeline changelog](https://github.com/openpipelines-bio/openpipeline/blob/v5.0.0/CHANGELOG.md) for all changes; the ones that affect this package are (PR #118):
  - `workflows/multiomics/spatial_process_samples`: `--rna_scaling_zero_center` is now a regular `boolean` (default `true`) instead of a `boolean_false` flag. Pass `--rna_scaling_zero_center false` to omit centering.
  - `workflows/multiomics/spatial_process_samples`, `workflows/qc/spatial_qc`: log1p-transformed versions of the QC metrics (`log1p_<col>`) are now added to `.obs` and `.var`.
  - `workflows/spatial_domains/spatial_expression_leiden`, `workflows/spatial_domains/nichecompass_leiden`: `leidenalg` was bumped to `0.12.0`, so the cluster assignments differ from previous releases for the same `--leiden_resolution`.
  - `workflows/spatial_domains/scvi_cellcharter`: scVI runs with `scvi-tools` `1.5.1` on a PyTorch `2.13.0` image with CUDA `13.2`, which requires a recent NVIDIA driver.

## NEW FUNCTIONALITY

* `cpu_gpu_wrappers/feature_annotation/spatial_autocorr`: Wrapper that selects with `--device_type` (`cpu` or `gpu`, default `cpu`) between `feature_annotation/spatial_autocorr` (squidpy) and `squidpy/spatial_autocorr` from `openpipeline_rapids` (rapids-singlecell). Requires `openpipeline_rapids` v0.4.0 (PR #122).

* `segmentation/cellpose_sam`: Component to segment cells or nuclei from a spatial image using Cellpose-SAM, Cellpose's SAM-based generalist segmentation model (PR #80, PR #102).

* `segmentation/cellpose3`: Component to segment cells or nuclei from an image in a SpatialData Zarr store (e.g. Xenium `morphology_focus`) using Cellpose3, writing the resulting instance segmentation mask back as a labels element (PR

* `xeniumranger/xeniumranger_relabel`: Component to re-assign the gene identity of already-decoded Xenium transcripts using a corrected or updated gene panel via Xenium Ranger 4.0 (PR #73).

* `workflows/spatial_domains/spatial_expression_leiden`: Workflow to identify spatial domains via Leiden clustering on a fused expression/spatial neighborhood graph (PR #72).

* `cellcharter/aggregate_neighbors`: Aggregate features over multiple hops of the spatial neighborhood graph with CellCharter, as input for spatial domain clustering (PR #92, #109).

* `cellcharter/cluster`: Cluster cells into spatial domains with CellCharter's Gaussian Mixture Model, either with a fixed number of clusters (`cellcharter.tl.Cluster`) or by selecting the number of clusters through a stability analysis (`cellcharter.tl.ClusterAutoK`), with optional GPU acceleration (PR #95, #109).

* `workflows/spatial_domains/scvi_cellcharter`: Workflow to identify spatial domains with CellCharter, running scVI, the spatial neighborhood graph, CellCharter's neighborhood aggregation and CellCharter's clustering (PR #96).

* `banksy/banksy`: Compute a spatially-aware embedding with BANKSY, which augments each cell's expression with that of its spatial neighbourhood, followed by PCA. Depending on `--lambda_param`, the embedding is suited to spatial domain identification or to refining cell typing (PR #83).

* `workflows/spatial_domains/banksy_leiden`: Workflow to identify spatial domains or refine cell typing with BANKSY, running the BANKSY embedding followed by neighbour search, Leiden clustering and UMAP (PR #83).

* `xeniumranger/xeniumranger_rename`: Component to change the region name and cassette name throughout all Xenium Onboard Analysis (XOA) output files via Xenium Ranger 4.0 (PR #82).

* `xeniumranger/xeniumranger_resegment`: Component to generate a new segmentation of the morphology image space by rerunning the Xenium Onboard Analysis (XOA) segmentation algorithms with modified parameters via Xenium Ranger 4.0 (PR #84).

* `xeniumranger/xeniumranger_import_segmentation`: Component to import nucleus and/or cell segmentation results (label masks, GeoJSON polygons or `cells.zarr.zip`) or third-party transcript assignments (Baysor-style CSV + GeoJSON viz polygons) and recalculate all segmentation-dependent Xenium Onboard Analysis outputs via Xenium Ranger 4.0. Adds `resources_test_scripts/xenium_multicellseg_tiny_transcript_assignment.sh` to generate the transcript assignment test resources (PR #85).

* `dataflow/derive_obsm_spatial_from_shapes`: Component to derive `.obsm['spatial']` from the centroids of the shapes that a SpatialData table annotates (PR #113).

* `convert/from_spaceranger_to_spatialdata`: Component to convert the output from Space Ranger for Visium into a SpatialData object (PR #112).

* `convert/from_spaceranger_hd_to_spatialdata`, `workflows/ingestion/spaceranger_hd_mapping`: (PR #111)
  - `--bin_size` and `--output_table` accept several values, so that several bin sizes can be loaded as separate tables.
    Without `--output_table`, a single table is still named `table` and several bin tables keep the `spatialdata-io` names (for example `square_008um`).
    Custom Space Ranger bin sizes are also accepted.
  - Add `--load_nucleus_segmentations` to also load the nucleus segmentation table and shapes with `--mode segmented_cells`.

* `feature_annotation/visium_spatial_statistics`: Component to calculate tissue neighbourhood, local expression density, and position-based spatial statistics for Visium and Visium HD data (PR #79).

* `cells2stats/cells2stats_analyze`: Component to process an Element Biosciences AVITI24 cytoprofiling run directory with `cells2stats analyze` (cells2stats 2.0.0). Adds `resources_test_scripts/aviti_cells2stats_run_tiny.sh` to generate a single-tile run directory as test resource.

* `workflows/multiomics/spatial_process_samples`, `workflows/spatial_domains/nichecompass_leiden`: Add `--device_type` and `--managed_memory` arguments to run the steps that have both a CPU and a GPU implementation (e.g. normalization, PCA, neighbors, Leiden clustering and UMAP) with rapids-singlecell from `openpipeline_rapids`. Add `src/workflows/utils/gpu.config` to give GPU-labelled processes access to the host's NVIDIA devices (PR #118).

* `convert/from_cells2stats_to_h5mu`: Support cells2stats 2.0.0 (PR #131):
  - Read the output directory of an offline `cells2stats analyze` run (`RawCellStats.parquet` and `Panel.json` at the top level), next to the on-instrument output in `Cytoprofiling/Instrument/` of the run directory. `Panel.json` is taken from the directory of `RawCellStats.parquet` or the closest parent directory that contains it.
  - Store the cell assignments of specialized targeted target sites (`MostAbundantTarget`, `MostAbundantTargetCount`, `TotalCount`, `Confidence`, `Gene` and `ControlType`, as `{field}.{target_site}.{batch}`) in `.obs`. The `"NA"` that cells2stats writes in the `MostAbundantTarget`, `Gene` and `ControlType` columns when there is no value (e.g. for cells without guide reads, or guides that are not a control) is stored as NA. `"Undetermined"` (cells without guide reads) is kept.
  - Store the position in the well (`WellX`, `WellY`, `WellXum`, `WellYum`) in `.obsm['{obsm_coordinates}_well']` and `.obsm['{obsm_coordinates}_well_um']`.
  - Add `--obsm_cell_paint_cytoplasmic`, `--obsm_cell_paint_threshold_metrics` and `--obsm_background` to store the cytoplasmic Cell Paint intensities, the Cell Paint threshold metrics (`_FractionAboveThreshold`, `_MeanIntensityOfFractionAboveThreshold` and `_NuclearRatio`) and the background intensities (`Bkg_*`) in `.obsm`.
  - Add `resources_test/aviti/cells2stats_output_tiny`, generated by `resources_test_scripts/aviti_cells2stats_run_tiny.sh` with `cells2stats/cells2stats_analyze`.

## MINOR CHANGES

* `neighbors/spatial_neighborhood_graph`: Add `--input_obs_library_key` argument to compute the spatial neighborhood graph per library for multi-sample input (PR #72).

* `workflows/niche/nichecompass_leiden`: Compute the spatial neighborhood graph per sample with `--input_obs_library_key` of `neighbors/spatial_neighborhood_graph` (PR #98).

* `convert/from_spatialdata_to_h5mu`, `convert/from_h5mu_to_spatialdata`, `dataflow/move_layer_spatialdata`, `dataflow/concatenate_spatialdata`, `convert/from_spaceranger_hd_to_spatialdata`, `convert/from_xenium_to_spatialdata`: Add `--input_table` and/or `--output_table` arguments to set the name of the SpatialData table that is used (default "table") (PR #106).

* `dataflow/move_layer_spatialdata`: Reduce memory usage by copying the input store and rewriting only the table, instead of loading and writing the full SpatialData object (PR #103).

* `dataflow/concatenate_spatialdata`: Add `--add_sample_tables` argument to control whether the main table of each input is added to the output (default `true`) (PR #117).

* `dataflow/concatenate_spatialdata`: Add `--sample_names` argument to set the name of each input sample. If not set, the names come from the input file names (PR #117).

* `neighbors/spatial_neighborhood_graph`: Add `--percentile` argument to prune edges longer than the given distance percentile (PR #93).

* `convert/from_h5mu_to_spatialexperiment`, `convert/from_h5mu_to_seurat_with_fov`: Install `anndataR` from Bioconductor instead of pinning GitHub release `1.2.3`, as in OpenPipeline. The modality extracted from the input H5MU now gets the attributes of the modality group as root attributes, as `anndataR` 1.4.0 refuses to read a file with MuData root attributes as AnnData (PR #118).

* `convert/from_cells2stats_to_h5mu`: Store the `TargetType`, `ControlType`, `Barcode` and `ProbeConcentration` of each barcoding target in `Panel.json` in `.var` as `target_type`, `control_type`, `barcode` and `probe_concentration`. Targets that are not a control have NA as `control_type` (PR #131).

* `convert/from_cells2stats_to_h5mu`: Match the columns of `RawCellStats.parquet` exactly against the target names and batches in `Panel.json` instead of by prefix. Columns that can not be categorized are logged as a warning instead of failing the conversion. The `.obs` columns now follow the column order of `RawCellStats.parquet` (PR #131).

## BUG FIXES

* `neighbors/join_graphs`: Preserve all modalities of the input MuData in the output; previously only the processed modality was written (PR #97).

* `mapping/spaceranger_count`, `workflows/ingestion/spaceranger_mapping`, `workflows/ingestion/spaceranger_hd_mapping`: Remove the default value of `--filter_probes` so that it is only passed to Space Ranger when set, which fixes runs without `--probe_set` such as Visium HD 3' (PR #104).

* `mapping/spaceranger_count`, `workflows/ingestion/spaceranger_mapping`, `workflows/ingestion/spaceranger_hd_mapping`: Remove the default value of `--reorient_images` so that it is only passed to Space Ranger when set, which fixes runs with `--loupe_alignment` (PR #104).

* `mapping/spaceranger_count`, `workflows/ingestion/spaceranger_mapping`, `workflows/ingestion/spaceranger_hd_mapping`: Add `visium-hd-large` to the choices of `--unknown_slide`, matching Space Ranger 4.1.0 (PR #104).

* `mapping/spaceranger_count`: Pass multiple `--lanes` values to Space Ranger as a comma-separated list, which fixes runs with more than one lane (PR #104).

* `neighbors/spatial_neighborhood_graph`: Preserve all modalities of the input in the output, instead of only the processed modality (PR #96).

* `convert/from_spaceranger_hd_to_spatialdata`: With `--mode bins`, no longer write the unannotated `cell_segmentations` table and shapes that `spatialdata-io` loads when cell segmentation files are present.
  Correct the `--output_type` description of the component and `workflows/ingestion/spaceranger_hd_mapping`, which applies only to `--mode bins` (PR #xxx).

* `convert/from_cells2stats_to_h5mu`: Remove the `Cell` index name from the DataFrames in `.obsm` (PR #131).

# openpipeline_spatial 0.7.0

## MINOR CHANGES

* `feature_annotation/xenium_spatial_statistics`: Optimise the density calculation step giving a significant improvement to the runtime of the component. (PR #78)

# openpipeline_spatial 0.6.0

## BREAKING CHANGES

* `mapping/spaceranger_count` and `workflows/ingestion/spaceranger_mapping`: Update Space Ranger from 3.1 to 4.1.0. `--probe_set` is now optional (omit for Visium HD 3' data), telemetry and the web UI are disabled for non-interactive runs, and new 4.x arguments are exposed for nucleus/cell segmentation (`--nucleus_segmentation`, `--custom_segmentation_file`, `--nucleus_expansion_distance_micron`, `--max_nucleus_diameter_px`), UMI-based registration (`--umi_registration`, `--umi_to_image_offset`), cell type annotation (`--cell_annotation_model`, `--tenx_cloud_token_path`, `--disable_cell_annotation`), and intron inclusion (`--include_introns`) (PR #64, PR #70).

## NEW FUNCTIONALITY

* `mapping/spaceranger_count`, `workflows/ingestion/spaceranger_mapping`, `workflows/ingestion/spaceranger_hd_mapping`: Add `--loupe-alignment` argument and pass all arguments in workflows (PR #69).

* `convert/from_spaceranger_hd_to_spatialdata`: Convert the Space Ranger 4.x cell-segmentation output for Visium HD into a SpatialData object (per-cell counts + cell boundary polygons) (PR #64).

* `workflows/ingestion/spaceranger_hd_mapping`: Workflow to align raw Visium HD 3' FASTQ files with Space Ranger (including nucleus/cell segmentation) and convert the segmented output to SpatialData (PR #64).

* `nichecompass/nichecompass`: Component to train a NicheCompass model and project latent space embeddings (PR #28).

* `workflows/niche/nichecompass_leiden`: Workflow to perform niche analysis using NicheCompass, including spatial neighborhood calculation, NicheCompass analysis and Leiden clustering (PR #28)

* `nichecompass/gene_program_mask`: Update container base image to `pytorch/pytorch:2.6.0-cuda12.4-cudnn9-runtime` (28).

## MINOR CHANGES

* `mapping/spaceranger_count`: Add Nextflow resource labels (`highcpu`, `veryhighmem`, `highdisk`) so compute is allocated appropriately (PR #64).

* `convert/from_h5mu_to_seurat_with_fov`: Bump anndataR to the Bioconductor release 1.2.0. Added an `--x_mapping` argument to control the Seurat layer the AnnData `.X` matrix is stored in (default `counts`) (PR #60).

* Bump `spatialdata` to version 0.8.0 and `ome-zarr` to 0.18.0 (PR #65).

* Pin `anndata` in `spatialdata` environments to the same version used by other environments (PR #71).

## BUG FIXES

* `convert/from_xenium_to_h5mu`, `convert/from_xenium_to_spatialdata`, `convert/from_cosmx_to_h5mu`, `convert/from_cells2stats_to_h5mu`: Install `zipfile-inflate64` from PyPI instead of cloning it from codeberg.org, which fixes Docker build failures on infrastructure whose egress IP codeberg blocks (PR #67).

* `dataflow/concatenate_spatialdata`: Handle a single input and make sure regions are properly tracked with the appropriate `"spatialdata_attrs"` (PR #58)

# openpipeline_spatial 0.5.0


* `dataflow/concatenate_spatialdata`: Concatenate two or more SpatialData objects (PR #49).

* `dataflow/move_layer_spatialdata`: Move/rename a layer in a SpatialData object (PR #50).

* `convert/from_h5mu_to_seurat_with_fov`: Added converter component for H5MU data to Seurat objects with spatial FOV (PR #51).

## MAJOR CHANGES

* Pin OpenPipeline dependency to v4.1.0 (PR #56).

## MINOR CHANGES

* Pin ome-zarr to 0.13.0 to avoid a chunk shape incompatibility with zarr 3.x (PR #48).

* Bump Viash to 0.9.7 (PR #57).

* Bump anndata to 0.12.16 (PR #57).

* Bump mudata to 0.3.8 (PR #57).

* Bump scanpy to 1.11.4 (PR #57)

* Testing: bump viashpy to 0.10.0 (PR #57).

## BUG FIXES

* `convert/from_h5mu_to_spatialdata`: Make sure the AnnData table is properly parsed before inserting into the new SpatialData object (PR #53).

* `convert/from_h5mu_to_spatialexperiment`: Add `libuv1-dev` to the test image so reticulate imports successfully (#54).

* `nichecompass/gene_program_mask`: Bump container base image to `nvidia/cuda:12.6.3-cudnn-devel-ubuntu24.04` and pin `decoupler>=2.1.6` to pick up the updated HCOP orthology download URL (PR #55).

# openpipeline_spatial 0.4.0

## NEW FUNCTIONALITY

* `feature_annotation/spatial_autocorr`: Added a spatial autocorrelation component (PR #45).

* `feature_annotation/xenium_spatial_statistics`: Added a component to calculate spatial statistics on Xenium-ingested data (PR #46).

* `neighbors/join_graphs`: Combine spatial and expression neighborhood graphs into a single graph (PR #47).

# openpipeline_spatial 0.3.0

## NEW FUNCTIONALITY

* `convert/from_h5mu_to_spatialdata`: Added a converter component to convert from H5MU to SpatialData (PR #40)

* `nichecompass/gene_program_mask`: Added a component to create a prior knowledge gene program mask for NicheCompass analysis (PR #27).

## MINOR CHANGES

* Bump squidpy to 1.8.1 and spatialdata to 0.7.2 (PR #41).

* Update openpipeline dependencies to v4.0.3 (PR #42, PR #44).

# openpipeline_spatial 0.2.0

## NEW FUNCTIONALITY

* `neighbors/spatial_neighborhood_graph`: Calculate the spatial neighborhood graph (PR #29).

* `convert/from_spaceranger_to_h5mu`: Added converter component for convert Spaceranger output to H5MU files (PR #33).

* `workflows/ingestion/spaceranger_mapping`: Added a workflow to ingest Visium data using Spaceranger and convert the count matrix to an H5MU file (PR #33).

## MINOR CHANGES

* Add `scope` to component and workflow configurations (PR #22).

* `convert/from_xenium_to_spatialexperiment`: Add arrow with zstd codec support to handle I/O of zstd-compressed Xenium parquet files (PR #30).

* `mapping/spaceranger_count`: Allow providing individual FASTQ files instead of directories (PR #32).

* Bump anndata to 0.12.7 and mudata to 0.3.2 (PR #34).

* Bump spatialdata to 0.6.1 and spatialdata-io to 0.5.1 (PR #24, #34).

* Bump squidpy to 1.7.0 (PR #36).

* Update openpipeline dependencies to v4.0.0 (PR #37).

## BUG FIXES

* `convert/from_cosmx_to_h5mu`: Fixed an issue where parent directories of the cosmx output bundle were duplicated when reading in data (PR #25).

* `mapping/spaceranger_count`: Fixed issue with long temporary folder paths causing write failures (PR #31).

# openpipeline_spatial 0.1.1

## MINOR CHANGES

* Add a README (PR #21).

## NEW FUNCTIONALITY

* `convert`: Updated multiple components to accept spatial output bundles in .zip format (for CosMx, Xenium and Aviti) as input (PR #19, PR #20).

* `convert/from_cosmx_to_h5mu`: Updated component to handle CosMx output bundles generated with AtoMx SIP versions < v1.3.2 (PR #25).

# openpipeline_spatial 0.1.0

## NEW FUNCTIONALITY

* `filter/subset_cosmx`: Added a component to subset COSMX data (PR #3, PR #9).

* `convert/from_cosmx_to_h5mu`: Added converter component for COSMX data (PR #3, PR #9).

* `mapping/spaceranger_count`: Added a spaceranger count component (PR #2).

* `convert/from_spatialdata_to_h5mu`, `convert/from_xenium_to_spatialdata`, `convert/from_xenium_to_h5mu`: Added converter components for xenium data (PR #1, #10).

* `convert/from_xenium_to_spatialexperiment`, `convert/from_cosmx_to_spatialexperiment`: Added converter components for Xenium or CosMx data to SpatialExperiment objects (PR #9).

* `convert/from_cells2stats_to_h5mu`: Added a component to convert data resulting from Aviti Teton sequencers processed by Cells2Stats into an H5MU file (PR #15).

* `workflows/qc/qc`: Added a pipeline for calculating qc metrics of spatial omics samples (PR #5).

* `workflows/multiomics/spatial_process_samples`: Added a pipeline to pre-process multiple spatial omics samples (PR #7).

* `convert/from_h5mu_to_spatialexperiment`: Added converter component for H5MU data to SpatialExperiment objects (PR #15).
