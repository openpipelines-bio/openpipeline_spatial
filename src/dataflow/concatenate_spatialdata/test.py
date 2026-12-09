import subprocess
import sys

import pytest
import spatialdata as sd


def test_two_inputs(run_component, tmp_path):
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--inputs",
            zarr_path,
            "--output",
            str(output),
        ]
    )

    assert output.is_dir(), "Output Zarr store was not created"

    result = sd.read_zarr(output)
    source = sd.read_zarr(zarr_path)

    # Each spatial element should appear twice, once per dataset name
    # (xenium_tiny and xenium_tiny_2)
    for element_type, elements in [
        ("images", source.images),
        ("labels", source.labels),
        ("points", source.points),
        ("shapes", source.shapes),
    ]:
        result_keys = set(getattr(result, element_type).keys())
        for key in elements.keys():
            assert f"{key}-xenium_tiny" in result_keys, (
                f"Expected '{key}-xenium_tiny' in {element_type}, got {result_keys}"
            )
            assert f"{key}-xenium_tiny_2" in result_keys, (
                f"Expected '{key}-xenium_tiny_2' in {element_type}, got {result_keys}"
            )

    # Table should have 2× the original obs count
    assert "table" in result.tables, "Main table not found in output"
    assert result["table"].n_obs == source["table"].n_obs * 2, (
        f"Expected {source['table'].n_obs * 2} observations, got {result['table'].n_obs}"
    )
    assert result["table"].n_vars == source["table"].n_vars, (
        f"Expected {source['table'].n_vars} variables, got {result['table'].n_vars}"
    )

    # spatialdata_attrs should be set and internally consistent
    assert "spatialdata_attrs" in result["table"].uns, (
        "spatialdata_attrs missing from table.uns"
    )
    attrs = result["table"].uns["spatialdata_attrs"]
    assert "region" in attrs and "region_key" in attrs and "instance_key" in attrs
    regions = attrs["region"]
    if hasattr(regions, "tolist"):
        regions = regions.tolist()
    elif isinstance(regions, str):
        regions = [regions]
    else:
        regions = list(regions)
    all_spatial_elements = set(result.shapes.keys()) | set(result.labels.keys())
    assert all(r in all_spatial_elements for r in regions), (
        f"Some regions in spatialdata_attrs are not spatial elements: {regions}"
    )
    assert set(result["table"].obs[attrs["region_key"]].unique()).issubset(
        set(regions)
    ), (
        f"obs[{attrs['region_key']!r}] contains values not in spatialdata_attrs['region']"
    )


def test_anndata_label(run_component, tmp_path):
    """--anndata_label should add a batch column with one value per input."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--inputs",
            zarr_path,
            "--output",
            str(output),
            "--anndata_label",
            "batch",
        ]
    )

    assert output.is_dir(), "Output Zarr store was not created"

    result = sd.read_zarr(output)
    table = result["table"]

    assert "batch" in table.obs.columns, "Batch label column not found in obs"
    assert len(table.obs["batch"].unique()) == 2, (
        f"Expected 2 batch values, got {table.obs['batch'].unique()}"
    )


def test_single_input_passthrough(run_component, tmp_path):
    """A single input should be written through unchanged."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--output",
            str(output),
        ]
    )

    assert output.is_dir(), "Output Zarr store was not created"

    source = sd.read_zarr(zarr_path)
    result = sd.read_zarr(output)

    assert result["table"].n_obs == source["table"].n_obs, (
        "Single-input passthrough changed the table obs count"
    )
    assert result["table"].n_vars == source["table"].n_vars, (
        "Single-input passthrough changed the table var count"
    )
    assert "spatialdata_attrs" in result["table"].uns, (
        "spatialdata_attrs not preserved through single-input passthrough"
    )


def test_single_input_anndata_label(run_component, tmp_path):
    """--anndata_label should add a batch column even for a single input."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--output",
            str(output),
            "--anndata_label",
            "batch",
        ]
    )

    assert output.is_dir(), "Output Zarr store was not created"

    result = sd.read_zarr(output)
    table = result["table"]

    assert "batch" in table.obs.columns, "Batch column 'batch' not found"
    batch_values = table.obs["batch"].unique()
    assert len(batch_values) == 1, f"Expected 1 batch value, got {len(batch_values)}"
    assert batch_values[0] == "xenium_tiny", (
        f"Expected batch value 'xenium_tiny', got '{batch_values[0]}'"
    )


def test_table_names(run_component, tmp_path):
    """Each input can have a different table name."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    sdata = sd.read_zarr(zarr_path)
    sdata["cells"] = sdata["table"]
    del sdata["table"]
    renamed_path = tmp_path / "renamed.zarr"
    sdata.write(renamed_path)
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--inputs",
            str(renamed_path),
            "--input_table",
            "table",
            "--input_table",
            "cells",
            "--output",
            str(output),
            "--output_table",
            "combined",
        ]
    )

    result = sd.read_zarr(output)
    assert result["combined"].n_obs == sdata["cells"].n_obs * 2


def test_sample_tables(run_component, tmp_path):
    """Sample tables are added by default and removed with --add_sample_tables false."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    sample_tables = {"table-xenium_tiny", "table-xenium_tiny_2"}

    output = tmp_path / "output.zarr"
    run_component(
        ["--inputs", zarr_path, "--inputs", zarr_path, "--output", str(output)]
    )
    result = sd.read_zarr(output)
    assert sample_tables.issubset(result.tables.keys()), (
        f"Expected sample tables {sample_tables}, got {list(result.tables.keys())}"
    )

    output = tmp_path / "output_no_samples.zarr"
    run_component(
        [
            "--inputs",
            zarr_path,
            "--inputs",
            zarr_path,
            "--output",
            str(output),
            "--add_sample_tables",
            "false",
        ]
    )
    result = sd.read_zarr(output)
    assert list(result.tables.keys()) == ["table"], (
        f"Expected only the main table, got {list(result.tables.keys())}"
    )


def test_single_input_no_sample_tables(run_component, tmp_path):
    """--add_sample_tables false removes the input table for a single input."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--output",
            str(output),
            "--output_table",
            "combined",
            "--add_sample_tables",
            "false",
        ]
    )

    result = sd.read_zarr(output)
    assert list(result.tables.keys()) == ["combined"], (
        f"Expected only the main table, got {list(result.tables.keys())}"
    )


def test_sample_names(run_component, tmp_path):
    """--sample_names sets the suffixes and batch labels."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--inputs",
            zarr_path,
            "--sample_names",
            "sample_a,sample_b",
            "--output",
            str(output),
            "--anndata_label",
            "batch",
        ]
    )

    result = sd.read_zarr(output)
    source = sd.read_zarr(zarr_path)
    for key in source.shapes.keys():
        assert f"{key}-sample_a" in result.shapes
        assert f"{key}-sample_b" in result.shapes
    assert {"table-sample_a", "table-sample_b"}.issubset(result.tables.keys())
    assert set(result["table"].obs["batch"].unique()) == {"sample_a", "sample_b"}


def test_sample_names_wrong_length(run_component, tmp_path):
    """The number of --sample_names values must match --inputs."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--inputs",
                zarr_path,
                "--inputs",
                zarr_path,
                "--sample_names",
                "sample_a",
                "--output",
                str(tmp_path / "output.zarr"),
            ]
        )
    assert "values for --sample_names" in err.value.stdout.decode("utf-8")


def test_sample_names_not_unique(run_component, tmp_path):
    """--sample_names values must be unique."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--inputs",
                zarr_path,
                "--inputs",
                zarr_path,
                "--sample_names",
                "sample_a,sample_a",
                "--output",
                str(tmp_path / "output.zarr"),
            ]
        )
    assert "must be unique" in err.value.stdout.decode("utf-8")


def write_with_extra_table(zarr_path, path):
    """Write a copy of the input with an extra, non-main table."""
    sdata = sd.read_zarr(zarr_path)
    sdata["extra"] = sdata["table"].copy()
    sdata.write(path)
    return path


def test_no_sample_tables_keeps_other_tables(run_component, tmp_path):
    """--add_sample_tables false removes only the main tables."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    extra_path = write_with_extra_table(zarr_path, tmp_path / "extra.zarr")
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            str(extra_path),
            "--inputs",
            str(extra_path),
            "--sample_names",
            "sample_a,sample_b",
            "--output",
            str(output),
            "--add_sample_tables",
            "false",
        ]
    )

    result = sd.read_zarr(output)
    assert set(result.tables.keys()) == {"table", "extra-sample_a", "extra-sample_b"}


def test_single_input_no_sample_tables_same_name(run_component, tmp_path):
    """For a single input, other tables are kept and the main table is replaced."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    extra_path = write_with_extra_table(zarr_path, tmp_path / "extra.zarr")
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            str(extra_path),
            "--output",
            str(output),
            "--add_sample_tables",
            "false",
            "--anndata_label",
            "batch",
        ]
    )

    result = sd.read_zarr(output)
    assert set(result.tables.keys()) == {"table", "extra"}
    assert "batch" in result["table"].obs.columns


def test_single_input_sample_names(run_component, tmp_path):
    """--sample_names sets the batch label for a single input."""
    zarr_path = meta["resources_dir"] + "/xenium_tiny.zarr"
    output = tmp_path / "output.zarr"

    run_component(
        [
            "--inputs",
            zarr_path,
            "--sample_names",
            "sample_a",
            "--output",
            str(output),
            "--anndata_label",
            "batch",
        ]
    )

    result = sd.read_zarr(output)
    assert list(result["table"].obs["batch"].unique()) == ["sample_a"]


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
