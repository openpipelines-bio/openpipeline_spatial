library(anndataR)
library(Seurat)

rhdf5::h5disableFileLocking()

### VIASH START
par <- list(
  input = "resources_test/xenium/xenium_tiny.h5mu",
  output = "test.rds",
  obsm_centroid_coordinates = "spatial",
  assay = "RNA",
  x_mapping = "counts",
  centroid_nsides = 8,
  centroid_radius = 3,
  centroid_theta = 0.1,
  modality = "rna"
)
### VIASH END

# Reading a single modality from a MuData file via `group` requires
# anndataR >= 1.4.0
stopifnot(packageVersion("anndataR") >= "1.4.0")

# Read the modality directly from the MuData file as a Seurat object
cat(
  "Reading modality '", par$modality, "' from '", par$input,
  "' as Seurat object (assay: '", par$assay, "')\n",
  sep = ""
)
seurat_obj <- read_h5ad(
  par$input,
  mode = "r",
  as = "Seurat",
  group = paste0("mod/", par$modality),
  assay_name = par$assay,
  x_mapping = par$x_mapping
)

# Look up centroid coordinates in .obsm
cat(
  "Looking up centroid coordinates in '",
  par$obsm_centroid_coordinates, "'\n",
  sep = ""
)
available_reductions <- names(seurat_obj@reductions)
if (!par$obsm_centroid_coordinates %in% available_reductions) {
  stop(
    "Centroid coordinates '", par$obsm_centroid_coordinates,
    "' not found in .obsm. Available keys: ",
    paste(available_reductions, collapse = ", ")
  )
}

reductions <- seurat_obj@reductions[[par$obsm_centroid_coordinates]]
spatial_coords <- as.data.frame(reductions@cell.embeddings)
if (ncol(spatial_coords) != 2) {
  stop(
    "Centroid coordinates must have 2 columns, but found ",
    ncol(spatial_coords), " columns"
  )
}
colnames(spatial_coords) <- c("x_coord", "y_coord")

if (is.null(par$centroid_nsides)) {
  par$centroid_nsides <- Inf
}

if (is.null(par$centroid_theta)) {
  par$centroid_theta <- 0
}

# Create Centroids object
cat("Creating Centroids object")
cat(
  "Creating Centroids (nsides=", par$centroid_nsides,
  ", radius=", par$centroid_radius,
  ", theta=", par$centroid_theta, ")"
)
centroids <- CreateCentroids(
  coords = spatial_coords,
  nsides = par$centroid_nsides,
  radius = par$centroid_radius,
  theta = par$centroid_theta
)

# Create FOV object
cat("Creating FOV and attaching to Seurat object")
fov <- CreateFOV(coords = centroids, assay = par$assay)
seurat_obj[["fov"]] <- fov
seurat_obj@reductions[[par$obsm_centroid_coordinates]] <- NULL

cat("Writing output to '", par$output, "'")
saveRDS(seurat_obj, file = par$output)
cat("Done.")
