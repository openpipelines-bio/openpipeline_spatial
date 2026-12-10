import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import cytoprofiling
import mudata as mu
import numpy as np
import pandas as pd
import pytest
from openpipeline_testutils.asserters import assert_annotation_objects_equal
from openpipeline_testutils.utils import remove_annotation_column

## VIASH START
meta = {
    "executable": "./target/executable/filter/filter_teton_cytoprofiling/filter_teton_cytoprofiling",
    "resources_dir": "resources_test/aviti",
}
## VIASH END

teton_dir = Path(meta["resources_dir"]) / "teton_cells2stats_tiny"
OBS_COLUMNS = ["Cell", "Well", "Area", "NuclearArea"]


def raw_cell_stats_to_h5mu(df, panel, path, unassigned_as_array=False):
    """
    Create an H5MU file with the same structure as the output of
    convert/from_cells2stats_to_h5mu with --obsm_unassigned_targets.
    """
    var_names = [
        f"{target['Target']}.{target['BatchName']}"
        for target in panel["BarcodingTargets"]
    ]
    var_names = [col for col in var_names if col in df.columns]
    unassigned_columns = [col for col in df.columns if col.startswith("Unassigned")]
    obs = df[OBS_COLUMNS].copy()
    obs.index = df["Cell"].astype(str).to_numpy()
    adata = ad.AnnData(
        X=df[var_names].to_numpy(dtype=float),
        obs=obs,
        var=pd.DataFrame(
            {
                "target": [col.rsplit(".", 1)[0] for col in var_names],
                "batch": [col.rsplit(".", 1)[1] for col in var_names],
            },
            index=var_names,
        ),
    )
    unassigned = df[unassigned_columns].copy()
    unassigned.index = obs.index
    adata.obsm["unassigned_targets"] = (
        unassigned.to_numpy() if unassigned_as_array else unassigned
    )
    adata.uns["unassigned_targets"] = unassigned_columns
    mu.MuData({"rna": adata}).write_h5mu(path)
    return path


def cytoprofiling_kept_cells(df, min_nuclear_area=None):
    """The cells kept by the filters of the cytoprofiling package, as used in load_teton."""
    df = cytoprofiling.filter_cells_by_area_percentile(df)
    df = cytoprofiling.filter_cells_by_assigned_counts_percentile(df)
    df = cytoprofiling.filter_cells_by_assigned_rate(df)
    if min_nuclear_area is not None:
        df = df[df["NuclearArea"] >= min_nuclear_area]
    return set(df["Cell"].astype(str))


@pytest.fixture(scope="module")
def teton_data():
    df = pd.read_parquet(
        teton_dir / "Cytoprofiling" / "Instrument" / "RawCellStats.parquet"
    )
    with open(teton_dir / "Panel.json") as f:
        panel = json.load(f)
    return df, panel


@pytest.fixture
def teton_h5mu(teton_data, tmp_path):
    df, panel = teton_data
    return raw_cell_stats_to_h5mu(df, panel, tmp_path / "input.h5mu")


def read_filter(path, column="filter_teton_cytoprofiling"):
    adata = mu.read_h5ad(path, mod="rna")
    return adata, adata.obs[column]


def test_matches_cytoprofiling(run_component, teton_data, teton_h5mu, tmp_path):
    df, _ = teton_data
    output = tmp_path / "output.h5mu"
    run_component(
        [
            "--input", str(teton_h5mu),
            "--output", str(output),
            "--min_nuclear_area", "1",
            "--output_compression", "gzip",
        ]
    )  # fmt: skip
    assert output.is_file()
    adata, keep = read_filter(output)
    assert adata.n_obs == len(df), "Cells should only be flagged, not removed"
    assert keep.dtype == bool
    assert 0 < keep.sum() < len(df), "Expected some, but not all, cells to be removed"
    assert set(keep.index[keep]) == cytoprofiling_kept_cells(df, min_nuclear_area=1)

    # Apart from the filter column, the data is not changed
    output_mdata = mu.read_h5mu(output)
    remove_annotation_column(
        output_mdata, "filter_teton_cytoprofiling", axis="obs", modality_name="rna"
    )
    assert_annotation_objects_equal(teton_h5mu, output_mdata)


def test_layer_and_do_subset(run_component, teton_data, tmp_path):
    df, panel = teton_data
    input_path = raw_cell_stats_to_h5mu(df, panel, tmp_path / "input.h5mu")
    mdata = mu.read_h5mu(input_path)
    adata = mdata.mod["rna"]
    adata.layers["counts"] = adata.X.copy()
    adata.X = np.zeros_like(adata.X)
    mdata.write_h5mu(input_path)

    output = tmp_path / "output.h5mu"
    run_component(
        [
            "--input", str(input_path),
            "--output", str(output),
            "--layer", "counts",
            "--obs_name_filter", "keep",
            "--do_subset",
        ]
    )  # fmt: skip
    adata, keep = read_filter(output, column="keep")
    expected = cytoprofiling_kept_cells(df)
    assert keep.all()
    assert set(adata.obs_names) == expected

    # The output is the input, subset to the cells that pass the filters
    output_mdata = mu.read_h5mu(output)
    remove_annotation_column(output_mdata, "keep", axis="obs", modality_name="rna")
    expected_mdata = mu.read_h5mu(input_path)
    expected_mdata.mod["rna"] = expected_mdata.mod["rna"][
        expected_mdata.mod["rna"].obs_names.isin(expected)
    ].copy()
    expected_mdata.update()
    assert_annotation_objects_equal(expected_mdata, output_mdata)


def test_unassigned_without_data_frame(run_component, teton_data, tmp_path):
    df, panel = teton_data
    input_path = raw_cell_stats_to_h5mu(
        df, panel, tmp_path / "input.h5mu", unassigned_as_array=True
    )
    output = tmp_path / "output.h5mu"
    run_component(["--input", str(input_path), "--output", str(output)])
    _, keep = read_filter(output)
    assert set(keep.index[keep]) == cytoprofiling_kept_cells(df)


def test_multiple_wells(run_component, tmp_path):
    """
    Wells with different cell areas and counts: the percentiles are calculated per well.
    Includes NSB and decoy targets, which do not contribute to the assigned counts,
    and cells without assigned counts.
    """
    rng = np.random.default_rng(0)
    n_per_well = 200
    wells = ["A1", "A2", "B1"]
    targets = [f"Gene{i}" for i in range(20)] + ["NSB", "NSB_2", "Gene0_Decoy"]
    batches = ["B01", "B02"]
    df = pd.DataFrame(
        {
            "Cell": np.arange(1, n_per_well * len(wells) + 1),
            "Well": np.repeat(wells, n_per_well),
            "Area": np.concatenate(
                [rng.normal(1000 * (i + 1), 200, n_per_well) for i in range(3)]
            ).round(),
            "NuclearArea": rng.integers(0, 300, n_per_well * len(wells)),
        }
    )
    columns = {}
    for batch_idx, batch in enumerate(batches):
        for target in targets:
            scale = np.repeat([1, 5, 20], n_per_well) * (batch_idx + 1)
            columns[f"{target}.{batch}"] = rng.poisson(scale)
        # About 20% of the counts of a cell are unassigned
        columns[f"Unassigned.{batch}"] = rng.poisson(0.25 * len(targets) * scale)
        columns[f"Unassigned_Nuclear.{batch}"] = rng.poisson(10, len(df))
    df = pd.concat([df, pd.DataFrame(columns)], axis=1)
    # Cells without assigned counts in one of the batches
    df.loc[[0, n_per_well], [f"{target}.B02" for target in targets]] = 0
    panel = {
        "BarcodingTargets": [
            {"Target": target, "BatchName": batch}
            for batch in batches
            for target in targets
        ]
    }
    input_path = raw_cell_stats_to_h5mu(df, panel, tmp_path / "input.h5mu")

    output = tmp_path / "output.h5mu"
    run_component(["--input", str(input_path), "--output", str(output)])
    _, keep = read_filter(output)

    expected = cytoprofiling_kept_cells(df)
    assert set(keep.index[keep]) == expected
    assert not keep[["1", str(n_per_well + 1)]].any()
    kept_per_well = df.loc[df["Cell"].astype(str).isin(expected), "Well"].value_counts()
    assert set(kept_per_well.index) == set(wells)
    assert (kept_per_well > 0.7 * n_per_well).all(), kept_per_well


def test_missing_unassigned_counts(run_component, teton_data, tmp_path):
    df, panel = teton_data
    input_path = raw_cell_stats_to_h5mu(df, panel, tmp_path / "input.h5mu")
    mdata = mu.read_h5mu(input_path)
    del mdata.mod["rna"].obsm["unassigned_targets"]
    mdata.write_h5mu(input_path)

    output = tmp_path / "output.h5mu"
    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(["--input", str(input_path), "--output", str(output)])
    assert "--obsm_unassigned_targets" in err.value.stdout.decode("utf-8")

    # Without the assigned rate filter, the unassigned counts are not needed
    run_component(
        [
            "--input", str(input_path),
            "--output", str(output),
            "--min_assigned_rate", "0",
        ]
    )  # fmt: skip
    _, keep = read_filter(output)
    filtered = cytoprofiling.filter_cells_by_assigned_counts_percentile(
        cytoprofiling.filter_cells_by_area_percentile(df)
    )
    assert set(keep.index[keep]) == set(filtered["Cell"].astype(str))


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
