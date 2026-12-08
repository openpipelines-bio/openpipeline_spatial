import os
import sys

import anndata as ad
import geopandas as gpd
import mudata as mu
import numpy as np
import pandas as pd
import pytest
import spatialdata as sd
from shapely.geometry import Point


def test_simple_execution(run_component, tmp_path):
    input = meta["resources_dir"] + "/xenium_tiny.h5mu"
    input_spatialdata = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--input",
            input,
            "--input_spatialdata",
            input_spatialdata,
            "--output",
            output,
        ]
    )
    assert os.path.exists(output), "output zarr was not created"

    mdata = mu.read_h5mu(input)
    mod = mdata.mod["rna"]

    sdata = sd.read_zarr(output)
    table = sdata["table"]

    # Check that the main table in the SpatialData object matches the selected modality in the MuData object
    assert table.n_obs == mod.n_obs, (
        "The number of observations in the SpatialData table does not match the selected modality in the MuData object."
    )
    assert table.obs_names.equals(mod.obs_names), (
        "The observation names in the SpatialData table do not match the selected modality in the MuData object."
    )
    assert table.n_vars == mod.n_vars, (
        "The number of variables in the SpatialData table does not match the selected modality in the MuData object."
    )
    assert table.var_names.equals(mod.var_names), (
        "The variable names in the SpatialData table do not match the selected modality in the MuData object."
    )
    assert table.obs.keys().equals(mod.obs.keys()), (
        "The observation metadata columns in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert table.var.keys().equals(mod.var.keys()), (
        "The variable metadata columns in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.uns.keys()) == set(mod.uns.keys()), (
        "The unstructured metadata keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.obsm.keys()) == set(mod.obsm.keys()), (
        "The obsm keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.varm.keys()) == set(mod.varm.keys()), (
        "The varm keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )

    sdata_existing = sd.read_zarr(input_spatialdata)

    # Check that remaining slots in the SpatialData object are filled from the existing SpatialData when provided
    assert sdata.images.keys() == sdata_existing.images.keys(), (
        "The image keys in the output SpatialData do not match those in the existing SpatialData."
    )
    assert sdata.labels.keys() == sdata_existing.labels.keys(), (
        "The label keys in the output SpatialData do not match those in the existing SpatialData."
    )
    assert sdata.shapes.keys() == sdata_existing.shapes.keys(), (
        "The shape keys in the output SpatialData do not match those in the existing SpatialData."
    )
    assert sdata.points.keys() == sdata_existing.points.keys(), (
        "The point keys in the output SpatialData do not match those in the existing SpatialData."
    )


def test_execution_without_input_spatialdata(run_component, tmp_path):
    input = meta["resources_dir"] + "/xenium_tiny.h5mu"
    output = tmp_path / "output_no_spatialdata.zarr"

    run_component(
        [
            "--input",
            input,
            "--output",
            output,
        ]
    )
    assert os.path.exists(output), "output zarr was not created"

    mdata = mu.read_h5mu(input)
    mod = mdata.mod["rna"]

    sdata = sd.read_zarr(output)
    table = sdata["table"]

    # Check that the main table in the SpatialData object matches the selected modality in the MuData object
    assert table.n_obs == mod.n_obs, (
        "The number of observations in the SpatialData table does not match the selected modality in the MuData object."
    )
    assert table.obs_names.equals(mod.obs_names), (
        "The observation names in the SpatialData table do not match the selected modality in the MuData object."
    )
    assert table.n_vars == mod.n_vars, (
        "The number of variables in the SpatialData table does not match the selected modality in the MuData object."
    )
    assert table.var_names.equals(mod.var_names), (
        "The variable names in the SpatialData table do not match the selected modality in the MuData object."
    )
    assert table.obs.keys().equals(mod.obs.keys()), (
        "The observation metadata columns in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert table.var.keys().equals(mod.var.keys()), (
        "The variable metadata columns in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.uns.keys()) == set(mod.uns.keys()), (
        "The unstructured metadata keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.obsm.keys()) == set(mod.obsm.keys()), (
        "The obsm keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )
    assert set(table.varm.keys()) == set(mod.varm.keys()), (
        "The varm keys in the SpatialData table do not match those in the selected modality of the MuData object."
    )

    # When no existing SpatialData is provided, remaining slots should be empty
    assert len(sdata.images) == 0, (
        "Expected no images when input_spatialdata is not provided."
    )
    assert len(sdata.labels) == 0, (
        "Expected no labels when input_spatialdata is not provided."
    )
    assert len(sdata.shapes) == 0, (
        "Expected no shapes when input_spatialdata is not provided."
    )
    assert len(sdata.points) == 0, (
        "Expected no points when input_spatialdata is not provided."
    )


def test_execution_with_numpy_region(run_component, tmp_path):
    """Test that a numpy array region in spatialdata_attrs is handled correctly."""
    input_original = meta["resources_dir"] + "/xenium_tiny.h5mu"
    input_spatialdata = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output_numpy_region.zarr"

    # Read the original h5mu and force region to a numpy object array
    mdata = mu.read_h5mu(input_original)
    mod = mdata.mod["rna"]

    attrs = mod.uns["spatialdata_attrs"]
    region = attrs["region"]
    region_list = (
        region.tolist()
        if hasattr(region, "tolist")
        else (region if isinstance(region, list) else [region])
    )
    mod.uns["spatialdata_attrs"]["region"] = np.array(region_list, dtype=object)

    input_modified = tmp_path / "modified_numpy_region.h5mu"
    mdata.write_h5mu(str(input_modified))

    run_component(
        [
            "--input",
            str(input_modified),
            "--input_spatialdata",
            input_spatialdata,
            "--output",
            str(output),
        ]
    )
    assert os.path.exists(output), "output zarr was not created"

    sdata = sd.read_zarr(output)
    table = sdata["table"]

    assert table.n_obs == mod.n_obs, (
        "The number of observations in the SpatialData table does not match the selected modality."
    )
    assert table.obs_names.equals(mod.obs_names), (
        "The observation names in the SpatialData table do not match the selected modality."
    )


def test_table_names(run_component, tmp_path):
    sdata_existing = sd.read_zarr(meta["resources_dir"] + "/xenium_tiny.zarr")
    sdata_existing["cells"] = sdata_existing["table"]
    del sdata_existing["table"]
    input_spatialdata = tmp_path / "existing.zarr"
    sdata_existing.write(input_spatialdata)
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--input",
            meta["resources_dir"] + "/xenium_tiny.h5mu",
            "--input_spatialdata",
            input_spatialdata,
            "--input_table",
            "cells",
            "--output",
            output,
            "--output_table",
            "processed",
        ]
    )

    sdata = sd.read_zarr(output)
    # The input table is kept because the output table has a different name
    assert set(sdata.tables.keys()) == {"cells", "processed"}


def test_categorical_instance_key_labels(run_component, tmp_path):
    """Test that a categorical instance key annotating labels keeps its integer dtype."""
    input_original = meta["resources_dir"] + "/xenium_tiny.h5mu"
    input_spatialdata = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output_categorical.zarr"

    # Make the instance key column categorical, as after concatenate_h5mu
    mdata = mu.read_h5mu(input_original)
    mod = mdata.mod["rna"]
    instance_key = mod.uns["spatialdata_attrs"]["instance_key"]
    original_dtype = mod.obs[instance_key].dtype
    mod.obs[instance_key] = mod.obs[instance_key].astype("category")

    input_modified = tmp_path / "modified_categorical.h5mu"
    mdata.write_h5mu(str(input_modified))

    run_component(
        [
            "--input",
            str(input_modified),
            "--input_spatialdata",
            input_spatialdata,
            "--output",
            str(output),
        ]
    )
    assert os.path.exists(output), "output zarr was not created"

    sdata = sd.read_zarr(output)
    instance_dtype = sdata["table"].obs[instance_key].dtype

    assert instance_dtype == original_dtype, (
        f"The instance key column in the SpatialData table has dtype {instance_dtype}, "
        f"expected {original_dtype}."
    )


def test_categorical_instance_key_shapes(run_component, tmp_path):
    """Test that a categorical instance key annotating shapes gives output that can be read."""
    cell_ids = ["cell_1", "cell_2", "cell_3"]

    def make_table(instance_ids):
        table = ad.AnnData(
            X=np.ones((3, 2)),
            obs=pd.DataFrame(
                {
                    "cell_id": instance_ids,
                    "region": pd.Categorical(["cell_circles"] * 3),
                },
                index=cell_ids,
            ),
        )
        return sd.models.TableModel.parse(
            table,
            region="cell_circles",
            region_key="region",
            instance_key="cell_id",
        )

    # Existing SpatialData with shapes indexed by string ids
    shapes = sd.models.ShapesModel.parse(
        gpd.GeoDataFrame(
            {"radius": [1.0, 1.0, 1.0]},
            geometry=[Point(0, 0), Point(1, 1), Point(2, 2)],
            index=pd.Index(cell_ids),
        )
    )
    sdata_existing = sd.SpatialData(
        shapes={"cell_circles": shapes},
        tables={"table": make_table(cell_ids)},
    )
    input_spatialdata = tmp_path / "input_shapes.zarr"
    sdata_existing.write(input_spatialdata)

    # Input modality with a categorical instance key, as after concatenate_h5mu
    mdata = mu.MuData({"rna": make_table(pd.Categorical(cell_ids))})
    input_h5mu = tmp_path / "input_shapes.h5mu"
    mdata.write_h5mu(str(input_h5mu))

    output = tmp_path / "output_shapes.zarr"
    run_component(
        [
            "--input",
            str(input_h5mu),
            "--input_spatialdata",
            str(input_spatialdata),
            "--output",
            str(output),
        ]
    )
    assert os.path.exists(output), "output zarr was not created"

    # SpatialData validates the instance key dtype when reading
    sdata = sd.read_zarr(output)
    instance_dtype = sdata["table"].obs["cell_id"].dtype

    assert pd.api.types.is_string_dtype(instance_dtype), (
        f"The instance key column in the SpatialData table has dtype {instance_dtype}, "
        "expected a string dtype."
    )


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
