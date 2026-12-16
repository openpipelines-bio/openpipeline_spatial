import subprocess
import sys

import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import spatialdata as sd
from shapely.geometry import Point
from spatialdata.models import Labels2DModel, PointsModel, ShapesModel, TableModel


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


INTEGER_IDS = [0, 1, 2]
STRING_IDS = ["cell-a", "cell-b", "cell-c"]


def write_synthetic(
    path,
    element,
    instance_key,
    ids,
    region_key="region",
    element_type="shapes",
    extra_obs=None,
    extra_uns=None,
    genes=("gene_a", "gene_b"),
):
    """Write a small SpatialData object with a table that annotates one element."""
    coordinates = np.arange(len(ids), dtype=float)
    if element_type == "labels":
        parsed = Labels2DModel.parse(np.array([ids], dtype=np.int64))
    elif element_type == "points":
        parsed = PointsModel.parse(
            pd.DataFrame({"x": coordinates, "y": coordinates}, index=ids)
        )
    else:
        parsed = ShapesModel.parse(
            gpd.GeoDataFrame(
                {"radius": np.ones(len(ids))},
                geometry=[Point(i, i) for i in coordinates],
                index=pd.Index(ids, name=instance_key),
            )
        )

    obs = pd.DataFrame(
        {region_key: pd.Categorical([element] * len(ids)), instance_key: ids},
        index=[f"obs{i}" for i in range(len(ids))],
    ).assign(**(extra_obs or {}))
    table = TableModel.parse(
        ad.AnnData(
            X=np.ones((len(ids), len(genes)), dtype=np.float32),
            obs=obs,
            var=pd.DataFrame(index=list(genes)),
        ),
        region=element,
        region_key=region_key,
        instance_key=instance_key,
    )
    table.uns.update(extra_uns or {})
    sd.SpatialData(tables={"table": table}, **{element_type: {element: parsed}}).write(
        path
    )
    return str(path)


def check_annotation(sdata, table_name, element, ids):
    """Check that a table annotates all instances of a shapes element."""
    _, table = sd.join_spatialelement_table(
        sdata=sdata,
        spatial_element_names=element,
        table_name=table_name,
        how="inner",
    )
    instance_key = table.uns["spatialdata_attrs"]["instance_key"]
    assert list(table.obs[instance_key]) == ids
    assert list(sdata[element].index) == ids


@pytest.mark.parametrize("join", ["inner", "outer"])
@pytest.mark.parametrize(
    "extra_args, expected_key",
    [([], "instance_key"), (["--output_instance_key", "spot_or_cell"], "spot_or_cell")],
)
def test_different_instance_keys(
    run_component, tmp_path, join, extra_args, expected_key
):
    """Different instance keys are combined in --output_instance_key."""
    bins = write_synthetic(tmp_path / "a.zarr", "bins", "location_id", INTEGER_IDS)
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", INTEGER_IDS)
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", bins, "--inputs", cells, "--output", str(output)]
        + ["--anndata_join", join]
        + extra_args
    )

    result = sd.read_zarr(output)
    table = result["table"]
    assert table.uns["spatialdata_attrs"]["instance_key"] == expected_key
    assert list(table.obs[expected_key]) == INTEGER_IDS * 2
    assert not {"location_id", "cell_id"} & set(table.obs.columns)
    check_annotation(result, "table", "bins-a", INTEGER_IDS)
    check_annotation(result, "table", "cells-b", INTEGER_IDS)

    # Sample tables keep their own keys
    for name, key in [("table-a", "location_id"), ("table-b", "cell_id")]:
        assert result[name].uns["spatialdata_attrs"]["instance_key"] == key
        assert key in result[name].obs.columns


@pytest.mark.parametrize(
    "uns_merge, expected",
    [
        ("same", {"shared": "x"}),
        ("unique", {"shared": "x", "extra": "y"}),
        ("first", {"shared": "x", "sample": "a", "extra": "y"}),
        ("only", {"extra": "y"}),
    ],
)
@pytest.mark.parametrize("second_key", ["cell_id", "location_id"])
def test_anndata_uns_merge(run_component, tmp_path, second_key, uns_merge, expected):
    """--anndata_uns_merge merges uns, except for the annotation metadata."""
    first = write_synthetic(
        tmp_path / "a.zarr",
        "cells",
        "cell_id",
        INTEGER_IDS,
        extra_uns={"shared": "x", "sample": "a"},
    )
    second = write_synthetic(
        tmp_path / "b.zarr",
        "cells",
        second_key,
        INTEGER_IDS,
        extra_uns={"shared": "x", "sample": "b", "extra": "y"},
    )
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", first, "--inputs", second, "--output", str(output)]
        + ["--anndata_uns_merge", uns_merge]
    )

    result = sd.read_zarr(output)
    uns = dict(result["table"].uns)
    attrs = uns.pop("spatialdata_attrs")
    assert uns == expected
    assert list(attrs["region"]) == ["cells-a", "cells-b"]
    check_annotation(result, "table", "cells-a", INTEGER_IDS)
    check_annotation(result, "table", "cells-b", INTEGER_IDS)


@pytest.mark.parametrize(
    "extra_args, expected",
    [
        ([], {}),
        (["--attrs_merge", "same"], {"shared": "x", "nested": {"p": 1}}),
        (
            ["--attrs_merge", "unique"],
            {"shared": "x", "nested": {"p": 1}, "extra": "y"},
        ),
        (
            ["--attrs_merge", "first"],
            {"shared": "x", "sample": "a", "nested": {"p": 1, "q": 2}, "extra": "y"},
        ),
        (["--attrs_merge", "only"], {"extra": "y"}),
    ],
)
def test_attrs_merge(run_component, tmp_path, extra_args, expected):
    """--attrs_merge merges the attrs of the SpatialData objects."""
    all_attrs = {
        "a": {"shared": "x", "sample": "a", "nested": {"p": 1, "q": 2}},
        "b": {"shared": "x", "sample": "b", "nested": {"p": 1, "q": 3}, "extra": "y"},
    }
    args = ["--output", str(tmp_path / "output.zarr")]
    for name, attrs in all_attrs.items():
        source = write_synthetic(
            tmp_path / f"source_{name}.zarr", "cells", "cell_id", INTEGER_IDS
        )
        sdata = sd.read_zarr(source)
        sdata.attrs = attrs
        sdata.write(tmp_path / f"{name}.zarr")
        args += ["--inputs", str(tmp_path / f"{name}.zarr")]

    run_component(args + extra_args)

    assert dict(sd.read_zarr(tmp_path / "output.zarr").attrs) == expected


def write_unannotated(path, tmp_path, unannotated_table):
    """Write a SpatialData object with a table that does not annotate an element."""
    sdata = sd.read_zarr(
        write_synthetic(
            tmp_path / f"source_{path.name}", "cells", "cell_id", INTEGER_IDS
        )
    )
    table = sdata["table"].copy()
    del table.uns["spatialdata_attrs"]
    if unannotated_table in sdata.tables:
        del sdata[unannotated_table]
    sdata[unannotated_table] = table
    sdata.write(path)
    return str(path)


@pytest.mark.parametrize(
    "unannotated_tables, extra_args, expected",
    [
        (["table", None], [], "Main tables of some inputs"),
        (["table", None], ["--add_sample_tables", "false"], "Main tables of some"),
        (["table", "table"], [], "Table 'table' in '{a}'"),
        ([None, "extra"], [], "Table 'extra' in '{b}'"),
        ([None, "extra"], ["--add_sample_tables", "false"], "Table 'extra' in '{b}'"),
    ],
)
def test_unannotated_tables(
    run_component, tmp_path, unannotated_tables, extra_args, expected
):
    """Tables that do not annotate an element give a clear error."""
    paths = {}
    for name, unannotated_table in zip(["a", "b"], unannotated_tables):
        path = tmp_path / f"{name}.zarr"
        if unannotated_table is None:
            paths[name] = write_synthetic(path, "cells", "cell_id", INTEGER_IDS)
        else:
            paths[name] = write_unannotated(path, tmp_path, unannotated_table)

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", paths["a"], "--inputs", paths["b"]]
            + ["--output", str(tmp_path / "output.zarr")]
            + extra_args
        )
    assert expected.format(**paths) in err.value.stdout.decode("utf-8")


def test_unannotated_main_tables_no_sample_tables(run_component, tmp_path):
    """Main tables can be concatenated if none of them annotates an element."""
    inputs = [
        write_unannotated(tmp_path / f"{name}.zarr", tmp_path, "table")
        for name in ["a", "b"]
    ]
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", inputs[0], "--inputs", inputs[1], "--output", str(output)]
        + ["--add_sample_tables", "false"]
    )

    table = sd.read_zarr(output)["table"]
    assert table.n_obs == 2 * len(INTEGER_IDS)
    assert "spatialdata_attrs" not in table.uns


@pytest.mark.parametrize(
    "file_names, sample_names, expected",
    [
        (["a", "b"], "sample 1,sample_2", "not valid in element names: ['sample 1']"),
        (["a", "b"], "sample_1,sample/2", "not valid in element names: ['sample/2']"),
        (["a (1)", "b"], None, "not valid in element names: ['a (1)']"),
        (["a", "b"], "Sample,sample", "differ only in case"),
    ],
)
def test_invalid_sample_names(
    run_component, tmp_path, file_names, sample_names, expected
):
    """Sample names that are not valid in element names give a clear error."""
    args = ["--output", str(tmp_path / "output.zarr")]
    for name in file_names:
        path = tmp_path / f"{name}.zarr"
        args += ["--inputs", write_synthetic(path, "cells", "cell_id", INTEGER_IDS)]
    if sample_names:
        args += ["--sample_names", sample_names]

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(args)
    stdout = err.value.stdout.decode("utf-8")
    assert expected in stdout
    assert "--sample_names" in stdout


def test_valid_sample_names(run_component, tmp_path):
    """Dots, hyphens, underscores and non-ASCII letters are valid."""
    first = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    second = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", INTEGER_IDS)
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", first, "--inputs", second, "--output", str(output)]
        + ["--sample_names", "s.1-x_y,é2"]
    )

    assert set(sd.read_zarr(output).shapes) == {"cells-s.1-x_y", "cells-é2"}


def test_single_input_any_sample_name(run_component, tmp_path):
    """The name of a single input is not used in element names."""
    path = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", path, "--output", str(output)]
        + ["--sample_names", "sample 1", "--anndata_label", "batch"]
    )

    assert list(sd.read_zarr(output)["table"].obs["batch"].unique()) == ["sample 1"]


@pytest.mark.parametrize(
    "second_genes, extra_args, n_vars",
    [
        (["gene_c"], [], 0),
        (["gene_c"], ["--anndata_join", "outer"], 3),
        (["gene_b", "gene_c"], [], 1),
    ],
)
def test_no_shared_genes_warning(
    run_component, tmp_path, second_genes, extra_args, n_vars
):
    """A warning is logged if the concatenated table has no genes."""
    first = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    second = write_synthetic(
        tmp_path / "b.zarr", "cells", "cell_id", INTEGER_IDS, genes=second_genes
    )
    output = tmp_path / "output.zarr"

    stdout = run_component(
        ["--inputs", first, "--inputs", second, "--output", str(output)] + extra_args
    )

    assert sd.read_zarr(output)["table"].n_vars == n_vars
    has_warning = "do not share any variables" in stdout.decode("utf-8")
    assert has_warning == (n_vars == 0)


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_output_table_exists(run_component, tmp_path, n_inputs):
    """--output_table must not replace another table."""
    path = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    inputs = write_with_extra_table(path, tmp_path / "inputs.zarr")
    output_table = "extra" if n_inputs == 1 else "extra-inputs_2"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", str(inputs)] * n_inputs
            + ["--output", str(tmp_path / "output.zarr")]
            + ["--output_table", output_table]
        )
    stdout = err.value.stdout.decode("utf-8")
    assert f"already has an element '{output_table}'" in stdout


def test_output_table_replaces_removed_sample_table(run_component, tmp_path):
    """--output_table can have the name of a sample table that is not added."""
    path = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", path, "--inputs", path, "--output", str(output)]
        + ["--output_table", "table-a", "--add_sample_tables", "false"]
    )

    assert list(sd.read_zarr(output).tables) == ["table-a"]


def test_same_instance_key_is_kept(run_component, tmp_path):
    """--output_instance_key is not used if all inputs have the same key."""
    first = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", STRING_IDS)
    second = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    output = tmp_path / "output.zarr"

    run_component(["--inputs", first, "--inputs", second, "--output", str(output)])

    table = sd.read_zarr(output)["table"]
    assert table.uns["spatialdata_attrs"]["instance_key"] == "cell_id"
    assert "instance_key" not in table.obs.columns


@pytest.mark.parametrize(
    "extra_args, expected_key",
    [([], "region"), (["--output_region_key", "element"], "element")],
)
@pytest.mark.parametrize("region_keys", [("region", "fov"), ("fov", "region")])
def test_different_region_keys(
    run_component, tmp_path, region_keys, extra_args, expected_key
):
    """Different region keys are combined in --output_region_key."""
    inputs = [
        write_synthetic(
            tmp_path / f"{name}.zarr", "cells", "cell_id", INTEGER_IDS, region_key=key
        )
        for name, key in zip(["a", "b"], region_keys)
    ]
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", inputs[0], "--inputs", inputs[1], "--output", str(output)]
        + extra_args
    )

    result = sd.read_zarr(output)
    assert result["table"].uns["spatialdata_attrs"]["region_key"] == expected_key
    check_annotation(result, "table", "cells-a", INTEGER_IDS)
    check_annotation(result, "table", "cells-b", INTEGER_IDS)


def test_same_region_key_is_kept(run_component, tmp_path):
    """--output_region_key is not used if all inputs have the same key."""
    inputs = [
        write_synthetic(
            tmp_path / f"{name}.zarr", "cells", "cell_id", INTEGER_IDS, region_key="fov"
        )
        for name in ["a", "b"]
    ]
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", inputs[0], "--inputs", inputs[1], "--output", str(output)]
    )

    table = sd.read_zarr(output)["table"]
    assert table.uns["spatialdata_attrs"]["region_key"] == "fov"
    assert "region" not in table.obs.columns


@pytest.mark.parametrize("add_sample_tables", ["true", "false"])
@pytest.mark.parametrize("integer_first", [True, False])
@pytest.mark.parametrize("integer_key", ["location_id", "cell_id"])
def test_mixed_id_types(
    run_component, tmp_path, integer_key, integer_first, add_sample_tables
):
    """Integer IDs are converted to strings if another input has string IDs."""
    bins = write_synthetic(tmp_path / "a.zarr", "bins", integer_key, INTEGER_IDS)
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    # Another table that annotates the same shapes must stay valid
    bins = write_with_extra_table(bins, tmp_path / "bins.zarr")
    inputs = [str(bins), cells] if integer_first else [cells, str(bins)]
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", inputs[0], "--inputs", inputs[1], "--output", str(output)]
        + ["--add_sample_tables", add_sample_tables]
    )

    result = sd.read_zarr(output)
    converted_ids = [str(i) for i in INTEGER_IDS]
    check_annotation(result, "table", "bins-bins", converted_ids)
    check_annotation(result, "table", "cells-b", STRING_IDS)
    check_annotation(result, "extra-bins", "bins-bins", converted_ids)
    original_ids = result["table"].obs["original_instance_id"]
    if integer_first:
        assert list(original_ids) == converted_ids + STRING_IDS
    else:
        assert list(original_ids) == STRING_IDS + converted_ids
    if add_sample_tables == "true":
        check_annotation(result, "table-bins", "bins-bins", converted_ids)
        check_annotation(result, "table-b", "cells-b", STRING_IDS)


@pytest.mark.parametrize("cells_first", [True, False])
@pytest.mark.parametrize("cells_key", ["cell_id", "instance_key"])
def test_mixed_id_types_labels(run_component, tmp_path, cells_key, cells_first):
    """String IDs are converted to integers if another input annotates labels."""
    labels = write_synthetic(
        tmp_path / "a.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    cells_path = write_synthetic(tmp_path / "b.zarr", "cells", cells_key, STRING_IDS)
    # The order of the table can differ from the order of the shapes
    sdata = sd.read_zarr(cells_path)
    sdata["table"] = sdata["table"][::-1].copy()
    sdata["extra"] = sdata["table"][:2].copy()
    cells = str(tmp_path / "cells.zarr")
    sdata.write(cells)
    inputs = [cells, labels] if cells_first else [labels, cells]
    output = tmp_path / "output.zarr"

    run_component(
        ["--inputs", inputs[0], "--inputs", inputs[1], "--output", str(output)]
    )

    result = sd.read_zarr(output)
    table = result["table"]
    assert table.uns["spatialdata_attrs"]["instance_key"] == "instance_key"
    assert pd.api.types.is_integer_dtype(table.obs["instance_key"])

    label_rows = table.obs[table.obs["region"] == "nuclei-a"]
    assert list(label_rows["instance_key"]) == [1, 2, 3]
    assert list(label_rows["original_instance_id"]) == ["1", "2", "3"]

    cell_rows = table.obs[table.obs["region"] == "cells-cells"]
    assert list(cell_rows["original_instance_id"]) == STRING_IDS[::-1]

    # All tables link to the shape with the same original ID
    shapes = result["cells-cells"]
    assert list(shapes["original_instance_id"]) == STRING_IDS
    for obs in [cell_rows, result["table-cells"].obs, result["extra-cells"].obs]:
        linked = shapes.loc[obs["instance_key"], "original_instance_id"]
        assert list(linked) == list(obs["original_instance_id"])


def test_no_conversion_no_original_ids(run_component, tmp_path):
    """The original IDs are only added if IDs are converted."""
    bins = write_synthetic(tmp_path / "a.zarr", "bins", "location_id", INTEGER_IDS)
    labels = write_synthetic(
        tmp_path / "b.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    output = tmp_path / "output.zarr"

    run_component(["--inputs", bins, "--inputs", labels, "--output", str(output)])

    table = sd.read_zarr(output)["table"]
    assert list(table.obs["instance_key"]) == INTEGER_IDS + [1, 2, 3]
    assert "original_instance_id" not in table.obs.columns


def test_mixed_id_types_duplicate_ids(run_component, tmp_path):
    """Duplicate string IDs in shapes cannot be converted to integers."""
    labels = write_synthetic(
        tmp_path / "a.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    sdata = sd.read_zarr(
        write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    )
    shapes = sdata["cells"]
    sdata["cells"] = ShapesModel.parse(shapes.iloc[[0, 0, 1, 2]].copy())
    cells = tmp_path / "cells.zarr"
    sdata.write(cells)

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", labels, "--inputs", str(cells)]
            + ["--output", str(tmp_path / "output.zarr")]
        )
    assert "has duplicate IDs" in err.value.stdout.decode("utf-8")


def test_mixed_id_types_points(run_component, tmp_path):
    """String IDs of points cannot be converted to integers."""
    labels = write_synthetic(
        tmp_path / "a.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    points = write_synthetic(
        tmp_path / "b.zarr", "spots", "spot_id", STRING_IDS, element_type="points"
    )

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", labels, "--inputs", points]
            + ["--output", str(tmp_path / "output.zarr")]
        )
    assert "Only the IDs of shapes can be converted" in err.value.stdout.decode("utf-8")


def write_linked_tables(path, shapes, tables, labels=None):
    """Write shapes and tables with rows for (element, ID) pairs.

    The radius of each shape is different, so that it identifies the shape.
    """
    elements = {
        "shapes": {
            name: ShapesModel.parse(
                gpd.GeoDataFrame(
                    {"radius": np.arange(len(ids)) + 1.0},
                    geometry=[Point(i, i) for i in range(len(ids))],
                    index=ids,
                )
            )
            for name, ids in shapes.items()
        },
        "labels": {
            name: Labels2DModel.parse(np.array([ids], dtype=np.int64))
            for name, ids in (labels or {}).items()
        },
        "tables": {},
    }
    for name, rows in tables.items():
        regions, ids = zip(*rows)
        obs = pd.DataFrame(
            {"region": pd.Categorical(regions), "cell_id": list(ids)},
            index=[f"obs{i}" for i in range(len(ids))],
        )
        elements["tables"][name] = TableModel.parse(
            ad.AnnData(
                X=np.ones((len(ids), 2), dtype=np.float32),
                obs=obs,
                var=pd.DataFrame(index=["gene_a", "gene_b"]),
            ),
            region=sorted(set(regions)),
            region_key="region",
            instance_key="cell_id",
        )
    sd.SpatialData(**elements).write(path)
    return str(path)


def check_links(source, result, sample, source_table, result_table):
    """Check that table rows link to the same shapes as in the input.

    Rows without a shape in the input must not link to a shape in the output.
    """
    source_obs = source[source_table].obs
    obs = result[result_table].obs
    obs = obs[obs["region"].isin([f"{r}-{sample}" for r in source_obs["region"]])]
    instance_key = result[result_table].uns["spatialdata_attrs"]["instance_key"]
    assert len(obs) == len(source_obs)
    assert not obs.duplicated(["region", instance_key]).any()
    for region, source_id, new_id in zip(
        source_obs["region"], source_obs["cell_id"], obs[instance_key]
    ):
        if region not in source.shapes:
            continue
        source_shapes, shapes = source[region], result[f"{region}-{sample}"]
        assert (source_id in source_shapes.index) == (new_id in shapes.index)
        if source_id in source_shapes.index:
            assert (
                source_shapes.loc[source_id, "radius"] == shapes.loc[new_id, "radius"]
            )


# The same ID is at different positions in the regions. "x", "y" and "z" (or 7, 8
# and 9) have no shape. "extra" links "nuclei" to "rings", and so "table" to
# "rings_only". "gone" does not exist.
LINKED_STRINGS = {
    "shapes": {"cells": ["a", "b", "c"], "nuclei": ["c", "a"], "rings": ["r", "a"]},
    "tables": {
        "table": [
            ("cells", "c"),
            ("cells", "a"),
            ("cells", "x"),
            ("cells", "z"),
            ("nuclei", "a"),
            ("nuclei", "c"),
            ("nuclei", "y"),
        ],
        "extra": [("nuclei", "a"), ("rings", "a"), ("rings", "r"), ("gone", "a")],
        "rings_only": [("rings", "a"), ("rings", "r")],
    },
}
LINKED_INTEGERS = {
    "shapes": {"cells": [0, 1, 2], "nuclei": [2, 0], "rings": [5, 0]},
    "tables": {
        "table": [
            ("cells", 2),
            ("cells", 0),
            ("cells", 7),
            ("cells", 8),
            ("nuclei", 0),
            ("nuclei", 2),
            ("nuclei", 9),
        ],
        "extra": [("nuclei", 0), ("rings", 0), ("rings", 5), ("gone", 0)],
        "rings_only": [("rings", 0), ("rings", 5)],
    },
}


def test_linked_tables_to_integers(run_component, tmp_path):
    """All linked regions and tables are converted to integer IDs."""
    cells = write_linked_tables(tmp_path / "a.zarr", **LINKED_STRINGS)
    labels = write_synthetic(
        tmp_path / "b.zarr", "mask", "label_id", [1, 2, 3], element_type="labels"
    )
    output = tmp_path / "output.zarr"

    run_component(["--inputs", cells, "--inputs", labels, "--output", str(output)])

    source, result = sd.read_zarr(cells), sd.read_zarr(output)
    assert pd.api.types.is_integer_dtype(result["table"].obs["instance_key"])
    check_links(source, result, "a", "table", "table")
    check_links(source, result, "a", "table", "table-a")
    check_links(source, result, "a", "extra", "extra-a")
    check_links(source, result, "a", "rings_only", "rings_only-a")
    original_ids = result["table"].obs["original_instance_id"]
    assert list(original_ids) == list(source["table"].obs["cell_id"]) + ["1", "2", "3"]


def test_linked_tables_to_strings(run_component, tmp_path):
    """All linked regions and tables are converted to string IDs."""
    bins = write_linked_tables(tmp_path / "a.zarr", **LINKED_INTEGERS)
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    output = tmp_path / "output.zarr"

    run_component(["--inputs", bins, "--inputs", cells, "--output", str(output)])

    source, result = sd.read_zarr(bins), sd.read_zarr(output)
    assert pd.api.types.is_string_dtype(result["table"].obs["cell_id"])
    for element in ["cells", "nuclei", "rings"]:
        source[element].index = source[element].index.astype(str)
    for table in ["table", "extra", "rings_only"]:
        source[table].obs["cell_id"] = source[table].obs["cell_id"].astype(str)
    check_links(source, result, "a", "table", "table")
    check_links(source, result, "a", "table", "table-a")
    check_links(source, result, "a", "extra", "extra-a")
    check_links(source, result, "a", "rings_only", "rings_only-a")


def test_linked_labels_prevent_strings(run_component, tmp_path):
    """IDs are integers if another table links the shapes to labels."""
    bins = write_linked_tables(
        tmp_path / "a.zarr",
        shapes={"cells": [1, 2]},
        labels={"mask": [1, 2]},
        tables={
            "table": [("cells", 1), ("cells", 2)],
            "extra": [("cells", 1), ("mask", 1)],
        },
    )
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    output = tmp_path / "output.zarr"

    run_component(["--inputs", bins, "--inputs", cells, "--output", str(output)])

    table = sd.read_zarr(output)["table"]
    assert pd.api.types.is_integer_dtype(table.obs["instance_key"])


def test_output_instance_key_exists_conversion(run_component, tmp_path):
    """Integer IDs must not replace another obs column."""
    labels = write_synthetic(
        tmp_path / "a.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    cells = write_synthetic(
        tmp_path / "b.zarr",
        "cells",
        "cell_id",
        STRING_IDS,
        extra_obs={"instance_key": ["x", "y", "z"]},
    )

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", labels, "--inputs", cells]
            + ["--output", str(tmp_path / "output.zarr")]
        )
    assert "already has a column 'instance_key'" in err.value.stdout.decode("utf-8")


@pytest.mark.parametrize("second_element_type", ["shapes", "labels"])
def test_repeated_concatenation_keeps_original_ids(
    run_component, tmp_path, second_element_type
):
    """The original IDs of the first inputs are kept, with or without conversion."""
    labels = write_synthetic(
        tmp_path / "a.zarr", "nuclei", "label_id", [1, 2, 3], element_type="labels"
    )
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", STRING_IDS)
    if second_element_type == "labels":
        new_ids = [4, 5, 6]
    else:
        new_ids = ["new-a", "new-b", "new-c"]
    new = write_synthetic(
        tmp_path / "c.zarr",
        "new",
        "new_id",
        new_ids,
        element_type=second_element_type,
    )
    first, second = tmp_path / "first.zarr", tmp_path / "second.zarr"

    run_component(["--inputs", cells, "--inputs", labels, "--output", str(first)])
    run_component(["--inputs", str(first), "--inputs", new, "--output", str(second)])

    result = sd.read_zarr(second)
    assert list(result["table"].obs["original_instance_id"]) == (
        STRING_IDS + ["1", "2", "3"] + [str(i) for i in new_ids]
    )
    assert list(result["cells-b-first"]["original_instance_id"]) == STRING_IDS


@pytest.mark.parametrize(
    "argument", ["--output_region_key", "--output_instance_key", "--anndata_label"]
)
def test_original_id_column_is_reserved(run_component, tmp_path, argument):
    """The column for the original IDs cannot be used for other values."""
    cells = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", STRING_IDS)

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", cells, "--inputs", cells]
            + ["--output", str(tmp_path / "output.zarr")]
            + [argument, "original_instance_id"]
        )
    assert f"{argument} cannot be" in err.value.stdout.decode("utf-8")


def test_output_region_key_exists(run_component, tmp_path):
    """--output_region_key must not replace another obs column."""
    first = write_synthetic(tmp_path / "a.zarr", "cells", "cell_id", INTEGER_IDS)
    second = write_synthetic(
        tmp_path / "b.zarr",
        "cells",
        "cell_id",
        INTEGER_IDS,
        region_key="fov",
        extra_obs={"region": ["x", "y", "z"]},
    )

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", first, "--inputs", second]
            + ["--output", str(tmp_path / "output.zarr")]
        )
    stdout = err.value.stdout.decode("utf-8")
    assert "already has a column 'region'" in stdout
    assert "--output_region_key" in stdout


def test_output_instance_key_exists(run_component, tmp_path):
    """--output_instance_key must not replace another obs column."""
    bins = write_synthetic(
        tmp_path / "a.zarr",
        "bins",
        "location_id",
        INTEGER_IDS,
        extra_obs={"instance_key": ["x", "y", "z"]},
    )
    cells = write_synthetic(tmp_path / "b.zarr", "cells", "cell_id", INTEGER_IDS)

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            ["--inputs", bins, "--inputs", cells]
            + ["--output", str(tmp_path / "output.zarr")]
        )
    assert "already has a column 'instance_key'" in err.value.stdout.decode("utf-8")


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
