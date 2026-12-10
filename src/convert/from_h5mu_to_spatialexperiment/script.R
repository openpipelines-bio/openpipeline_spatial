library(SpatialExperiment)
library(SingleCellExperiment)
library(Matrix)

## VIASH START
par <- list(
  input = "resources_test/xenium/xenium_tiny.h5mu",
  output = "xenium_test.rds",
  modality = "rna",
  obsm_spatial_coordinates = "spatial"
)
## VIASH END

# Reading a single modality from a MuData file via `group` requires
# anndataR >= 1.4.0
stopifnot(packageVersion("anndataR") >= "1.4.0")

read_spatial_coordinates <- function(sce, spatial_coordinates_name) {
  # Check if the specified spatial coordinates exist in reducedDims
  reduced_dims <- SingleCellExperiment::reducedDims(sce)
  if (par$obsm_spatial_coordinates %in% names(reduced_dims)) {
    spatial_coords <- reduced_dims[[par$obsm_spatial_coordinates]]
    if (ncol(spatial_coords) != 2) {
      stop(
        "Spatial coordinates must have 2 columns, but found ",
        ncol(spatial_coords), " columns"
      )
    }
    # Set proper column names for spatial coordinates
    colnames(spatial_coords) <- c("x", "y")
  } else {
    warning(
      "Spatial coordinates '", par$obsm_spatial_coordinates,
      "' not found in reducedDims. Available dimensions: ",
      paste(names(reduced_dims), collapse = ", ")
    )
    spatial_coords <- NULL
  }
  spatial_coords
}

main <- function() {
  # Read the modality directly from the MuData file
  cat("Reading modality '", par$modality, "' as SingleCellExperiment...\n",
    sep = ""
  )
  sce <- anndataR::read_h5ad(
    par$input,
    as = "SingleCellExperiment",
    group = paste0("mod/", par$modality)
  )

  # Extract spatial coordinates if specified
  if (
    !is.null(par$obsm_spatial_coordinates) &&
      length(par$obsm_spatial_coordinates) > 0
  ) {
    cat("Reading in spatial coordinates...\n")
    spatial_coords <- read_spatial_coordinates(
      sce, par$obsm_spatial_coordinates
    )
    SingleCellExperiment::reducedDims(sce)[[
      par$obsm_spatial_coordinates
    ]] <- NULL
  } else {
    spatial_coords <- NULL
  }

  # Converting SingleCellExperiment to SpatialExperiment
  cat("Converting to SpatialExperiment...\n")
  spe <- as(sce, "SpatialExperiment")
  SpatialExperiment::spatialCoords(spe) <- spatial_coords

  # Saving SpatialExperiment object
  cat("Saving SpatialExperiment object to:", par$output, "\n")
  saveRDS(spe, file = par$output, compress = FALSE)
}

main()
