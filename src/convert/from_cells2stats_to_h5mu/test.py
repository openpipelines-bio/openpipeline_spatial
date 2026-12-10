import pytest
import sys
import mudata as mu
import subprocess

## VIASH START
meta = {
    "executable": "./target/executable/convert/from_cells2stats_to_h5mu/from_cells2stats_to_h5mu",
    "resources_dir": "resources_test/aviti/",
}
## VIASH END

# On-instrument output (older cells2stats version):
# Cytoprofiling/Instrument/RawCellStats.parquet and Panel.json
input_instrument = f"{meta['resources_dir']}/teton_cells2stats_tiny"
# Offline `cells2stats analyze` output (cells2stats 2.0.0):
# RawCellStats.parquet and Panel.json
input_c2s_v2 = f"{meta['resources_dir']}/cells2stats_output_tiny"

expected_obs_keys = [
    "AreaUm",
    "Area",
    "Tile",
    "WellLabel",
    "Well",
    "Cell",
    "NuclearAreaUm",
    "NuclearArea",
]
expected_cell_assignment_keys = [
    f"{field}.A549.B01"
    for field in [
        "MostAbundantTarget",
        "MostAbundantTargetCount",
        "TotalCount",
        "Confidence",
        "Gene",
        "ControlType",
    ]
]


def check_basic_output(adata):
    assert adata.X.dtype.kind == "f"
    obs_counts = ["Area", "Cell", "NuclearArea"]
    assert all([adata.obs[obs].dtype.kind == "u" for obs in obs_counts])
    obs_areas = ["AreaUm", "NuclearAreaUm"]
    assert all([adata.obs[obs].dtype.kind == "f" for obs in obs_areas])
    obs_categories = ["Tile", "WellLabel", "Well"]
    assert all([adata.obs[obs].dtype.kind == "O" for obs in obs_categories])


def test_simple_execution(run_component, tmp_path):
    output = tmp_path / "aviti.h5mu"

    # run component
    run_component(
        [
            "--input",
            input_instrument,
            "--output",
            str(output),
            "--output_compression",
            "gzip",
        ]
    )

    assert output.is_file(), "output file was not created"

    mdata = mu.read_h5mu(output)
    assert list(mdata.mod.keys()) == ["rna"], "Expected modality rna"
    adata = mdata.mod["rna"]

    check_basic_output(adata)
    assert sorted(adata.obs.columns) == sorted(expected_obs_keys)

    expected_obsm_keys = ["spatial", "spatial_um"]
    assert list(adata.obsm.keys()) == expected_obsm_keys
    assert list(adata.uns.keys()) == expected_obsm_keys
    assert all(adata.obsm[obsm].dtype.kind == "f" for obsm in expected_obsm_keys)

    assert list(adata.var.columns) == [
        "target",
        "batch",
        "target_type",
        "control_type",
        "barcode",
        "probe_concentration",
    ]
    assert set(adata.var["target_type"]) == {"Protein", "Transcript"}
    # Targets that are not a control have NA as control type
    control_type = adata.var["control_type"]
    assert "Positive Control 1" in set(control_type.dropna())
    assert control_type.isna().any()
    assert "" not in set(control_type.dropna())
    assert adata.var["probe_concentration"].dtype.kind == "f"
    assert adata.var["barcode"].notna().all()


def test_compressed_input(run_component, tmp_path):
    output = tmp_path / "aviti.h5mu"
    zipped_input = tmp_path / "aviti.zip"

    subprocess.run(
        ["zip", "-r", str(zipped_input), "teton_cells2stats_tiny"],
        cwd=meta["resources_dir"],
        check=True,
    )

    # run component
    run_component(
        [
            "--input",
            zipped_input,
            "--output",
            str(output),
            "--output_compression",
            "gzip",
        ]
    )

    assert output.is_file(), "output file was not created"

    mdata = mu.read_h5mu(output)
    assert list(mdata.mod.keys()) == ["rna"], "Expected modality rna"
    adata = mdata.mod["rna"]

    check_basic_output(adata)
    assert sorted(adata.obs.columns) == sorted(expected_obs_keys)

    expected_obsm_keys = ["spatial", "spatial_um"]
    assert list(adata.obsm.keys()) == expected_obsm_keys
    assert list(adata.uns.keys()) == expected_obsm_keys
    assert all(adata.obsm[obsm].dtype.kind == "f" for obsm in expected_obsm_keys)


def test_extended_parameters(run_component, tmp_path):
    output = tmp_path / "aviti_ext.h5mu"

    # run component
    run_component(
        [
            "--input",
            input_instrument,
            "--modality",
            "mod1",
            "--output",
            str(output),
            "--layer_nuclear_counts",
            "nuclear_counts",
            "--obsm_coordinates",
            "coords",
            "--obsm_cell_paint",
            "cell_paint",
            "--obsm_cell_paint_nuclear",
            "cell_paint_nuclear",
            "--obsm_cell_profiler",
            "cell_profiler",
            "--obsm_unassigned_targets",
            "unassigned_targets",
            "--output_compression",
            "gzip",
        ]
    )

    assert output.is_file(), "output file was not created"

    mdata = mu.read_h5mu(output)
    assert list(mdata.mod.keys()) == ["mod1"]
    adata = mdata.mod["mod1"]

    # Since anndata 0.13, X is also available as layers[None]
    assert [key for key in adata.layers if key is not None] == ["nuclear_counts"]
    assert adata.layers["nuclear_counts"].dtype.kind == "f"

    expected_obsm_keys = [
        "cell_paint",
        "cell_paint_nuclear",
        "cell_profiler",
        "coords",
        "coords_um",
        "unassigned_targets",
    ]

    assert list(adata.uns.keys()) == expected_obsm_keys
    assert list(adata.obsm.keys()) == expected_obsm_keys


def test_cells2stats_v2(run_component, tmp_path):
    output = tmp_path / "aviti_v2.h5mu"

    run_component(
        [
            "--input",
            input_c2s_v2,
            "--output",
            str(output),
            "--output_compression",
            "gzip",
        ]
    )

    assert output.is_file(), "output file was not created"

    mdata = mu.read_h5mu(output)
    adata = mdata.mod["rna"]

    check_basic_output(adata)
    assert adata.shape == (1960, 50)
    assert sorted(adata.obs.columns) == sorted(
        expected_obs_keys + expected_cell_assignment_keys
    )
    # Cells without guide reads: MostAbundantTarget "Undetermined" is kept,
    # Gene "NA" is stored as NA and Confidence is NaN
    obs = adata.obs
    undetermined = obs["MostAbundantTarget.A549.B01"] == "Undetermined"
    assert undetermined.sum() == 97
    assert obs["MostAbundantTarget.A549.B01"].notna().all()
    assert obs.loc[undetermined, "Gene.A549.B01"].isna().all()
    assert obs.loc[~undetermined, "Gene.A549.B01"].notna().all()
    assert obs.loc[undetermined, "Confidence.A549.B01"].isna().all()
    assert (obs.loc[undetermined, "TotalCount.A549.B01"] == 0).all()
    # Non-targeting guides are controls, the ControlType "NA" of other guides is stored as NA
    non_targeting = obs["Gene.A549.B01"] == "NT"
    assert non_targeting.sum() == 167
    assert (
        obs.loc[non_targeting, "ControlType.A549.B01"] == "NontargetingControl"
    ).all()
    assert obs.loc[~non_targeting, "ControlType.A549.B01"].isna().all()
    for col in ["MostAbundantTarget.A549.B01", "Gene.A549.B01", "ControlType.A549.B01"]:
        assert "NA" not in set(obs[col].dropna()), col
    assert adata.obs["Confidence.A549.B01"].dtype.kind == "f"
    assert adata.obs["TotalCount.A549.B01"].dtype.kind == "u"

    expected_obsm_keys = ["spatial", "spatial_um", "spatial_well", "spatial_well_um"]
    assert list(adata.obsm.keys()) == expected_obsm_keys
    assert list(adata.uns.keys()) == expected_obsm_keys
    assert adata.uns["spatial_well"].tolist() == ["WellX", "WellY"]
    assert all(adata.obsm[obsm].shape == (1960, 2) for obsm in expected_obsm_keys)


def test_cells2stats_v2_extended_parameters(run_component, tmp_path):
    output = tmp_path / "aviti_v2_ext.h5mu"

    run_component(
        [
            "--input",
            input_c2s_v2,
            "--output",
            str(output),
            "--layer_nuclear_counts",
            "nuclear_counts",
            "--obsm_cell_paint",
            "cell_paint",
            "--obsm_cell_paint_nuclear",
            "cell_paint_nuclear",
            "--obsm_cell_paint_cytoplasmic",
            "cell_paint_cytoplasmic",
            "--obsm_cell_paint_threshold_metrics",
            "cell_paint_threshold_metrics",
            "--obsm_background",
            "background",
            "--obsm_cell_profiler",
            "cell_profiler",
            "--obsm_unassigned_targets",
            "unassigned_targets",
            "--output_compression",
            "gzip",
        ]
    )

    assert output.is_file(), "output file was not created"

    adata = mu.read_h5mu(output).mod["rna"]

    assert [key for key in adata.layers if key is not None] == ["nuclear_counts"]
    assert adata.layers["nuclear_counts"].shape == adata.X.shape

    # 6 Cell Paint targets in 2 imaging batches, 7 threshold metrics per target
    # and 2 background channels per imaging batch with 10 metrics each
    expected_obsm_sizes = {
        "background": 40,
        "cell_paint": 6,
        "cell_paint_cytoplasmic": 6,
        "cell_paint_nuclear": 6,
        "cell_paint_threshold_metrics": 42,
        "cell_profiler": 563,
        "spatial": 2,
        "spatial_um": 2,
        "spatial_well": 2,
        "spatial_well_um": 2,
        "unassigned_targets": 2,
    }
    assert sorted(adata.obsm.keys()) == sorted(expected_obsm_sizes)
    for key, n_columns in expected_obsm_sizes.items():
        assert adata.obsm[key].shape == (adata.n_obs, n_columns), key
        assert len(adata.uns[key]) == n_columns, key

    # The nuclear intensities do not include the nuclear ratio
    assert "Actin_Nuclear.CP01" in adata.uns["cell_paint_nuclear"]
    assert "Actin_NuclearRatio.CP01" in adata.uns["cell_paint_threshold_metrics"]
    assert "Bkg_RED.CP01" in adata.uns["background"]
    assert not any(
        col.startswith("Bkg_")
        for key in ["cell_paint", "cell_paint_nuclear", "cell_paint_threshold_metrics"]
        for col in adata.uns[key]
    )

    # All 787 columns of RawCellStats.parquet end up in the output:
    # obs (8 + 6 cell assignment), coordinates (8), counts and nuclear counts (2 * 50)
    # and the obsm matrices (except for the coordinates)
    n_obsm_columns = sum(
        n for key, n in expected_obsm_sizes.items() if not key.startswith("spatial")
    )
    assert adata.obs.shape[1] + 8 + 2 * adata.n_vars + n_obsm_columns == 787


def test_cells2stats_v2_compressed_input(run_component, tmp_path):
    output = tmp_path / "aviti_v2.h5mu"
    zipped_input = tmp_path / "aviti_v2.zip"

    # Files at the root of the archive
    subprocess.run(
        ["zip", "-r", str(zipped_input), "."],
        cwd=input_c2s_v2,
        check=True,
    )

    run_component(
        [
            "--input",
            zipped_input,
            "--output",
            str(output),
        ]
    )

    assert output.is_file(), "output file was not created"
    adata = mu.read_h5mu(output).mod["rna"]
    assert adata.shape == (1960, 50)
    assert "Gene.A549.B01" in adata.obs.columns


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
