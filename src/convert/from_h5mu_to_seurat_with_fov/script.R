library(anndataR)
library(hdf5r)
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


h5mu_to_h5ad <- function(h5mu_path, modality_name) {
  tmp_path <- tempfile(fileext = ".h5ad")
  mod_location <- paste("mod", modality_name, sep = "/")
  h5src <- hdf5r::H5File$new(h5mu_path, "r")
  h5dest <- hdf5r::H5File$new(tmp_path, "w")
  # Copy over the child objects and the child attributes from root
  children <- hdf5r::list.objects(h5src,
    path = mod_location,
    full.names = FALSE, recursive = FALSE
  )
  for (child in children) {
    h5dest$obj_copy_from(
      h5src, paste(mod_location, child, sep = "/"),
      paste0("/", child)
    )
  }
  # Also copy the root attributes, taken from the modality group: the
  # attributes of the h5mu root describe a MuData object (encoding-type
  # "MuData"), which anndataR refuses to read as an AnnData object.
  h5mod <- h5src[[mod_location]]
  root_attrs <- hdf5r::h5attr_names(x = h5mod)
  for (attr in root_attrs) {
    h5a <- h5mod$attr_open(attr_name = attr)
    robj <- h5a$read()
    h5dest$create_attr_by_name(
      attr_name = attr,
      obj_name = ".",
      robj = robj,
      space = h5a$get_space(),
      dtype = h5a$get_type()
    )
  }
  # close_all() also closes lingering object handles, which otherwise keep the
  # file locked and prevent rhdf5 (used by anndataR) from opening it.
  h5src$close_all()
  h5dest$close_all()

  tmp_path
}

# Read in H5AD
cat("Reading modality '", par$modality, "' from '", par$input, "'\n", sep = "")
h5ad_path <- h5mu_to_h5ad(par$input, par$modality)

# Convert to Seurat
cat("Converting H5AD to Seurat object (assay: '", par$assay, "')\n", sep = "")
seurat_obj <- read_h5ad(
  h5ad_path,
  mode = "r",
  as = "Seurat",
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
