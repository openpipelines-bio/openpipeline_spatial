import mudata as mu
import re
import subprocess
import sys
import numpy as np
import pytest
import pandas as pd
import scipy.sparse as sp
from statsmodels.stats.multitest import multipletests

## VIASH START
meta = {
    "resources_dir": "resources_test/xenium",
    "executable": "./calculate_spatial_autocorrelation",
}
## VIASH END

# Genes of the test data: the only three that are detected, and two that are
# zero in every cell.
GENE_SUBSET = ["Defa5", "Igha", "Itln1", "A1cf", "A2m"]


def constant_gene_mask(adata):
    """Whether each gene has the same value in every cell."""
    X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
    return (X == X[0]).all(axis=0)


def test_calculate_spatial_autocorrelation_moran(run_component, tmp_path):
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    output_path = tmp_path / "output_moran.h5mu"

    print(f"Running component with Moran's I on {input_path}")

    run_component(
        [
            "--input",
            str(input_path),
            "--output",
            str(output_path),
            "--modality",
            "rna",
            "--obsp_neighborhood_graph",
            "spatial_connectivities",
            "--mode",
            "moran",
            "--n_perms",
            "10",  # Reduce permutations for speed
        ]
    )

    assert output_path.exists(), "Output file not created"

    mdata = mu.read_h5mu(output_path)
    adata = mdata.mod["rna"]

    assert "moranI" in adata.uns, "moranI key missing from .uns"
    df = adata.uns["moranI"]
    assert isinstance(df, pd.DataFrame), "moranI should be a DataFrame"
    assert not df.empty, "moranI DataFrame is empty"

    # Check essential columns
    expected_cols = ["I", "pval_norm", "var_norm"]
    for col in expected_cols:
        assert col in df.columns, f"Missing column {col} in moranI dataframe"

    # Check values range
    assert df["I"].max() <= 1.0, "Moran's I > 1 (theoretical max)"
    assert df["I"].min() >= -1.0, "Moran's I < -1 (theoretical min)"


def test_calculate_spatial_autocorrelation_geary(run_component, tmp_path):
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    output_path = tmp_path / "output_geary.h5mu"

    genes = GENE_SUBSET  # Test with 5 genes, 3 detected and 2 constant
    genes_str = ",".join(genes)

    cmd = [
        "--input",
        str(input_path),
        "--output",
        str(output_path),
        "--modality",
        "rna",
        "--obsp_neighborhood_graph",
        "spatial_connectivities",
        "--mode",
        "geary",
        "--n_perms",
        "10",
        "--input_genes",
        genes_str,
    ]

    print(
        f"Running component with Geary's C on {input_path} for subset of genes: {genes_str}"
    )
    run_component(cmd)

    assert output_path.exists()

    mdata = mu.read_h5mu(output_path)
    adata = mdata.mod["rna"]

    assert "gearyC" in adata.uns
    df = adata.uns["gearyC"]

    assert len(df) == 5, f"Expected results for 5 genes, got {len(df)}"
    assert all(g in df.index for g in genes), (
        "Not all requested genes are in output index"
    )

    assert "C" in df.columns


def test_calculate_spatial_autocorrelation_obs(run_component, tmp_path):
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    output_path = tmp_path / "output_obs.h5mu"

    features = "total_counts,cell_area,nucleus_area"

    print(
        f"Running component with Moran's I on {input_path} for obs features: {features}"
    )

    run_component(
        [
            "--input",
            str(input_path),
            "--output",
            str(output_path),
            "--modality",
            "rna",
            "--obsp_neighborhood_graph",
            "spatial_connectivities",
            "--mode",
            "moran",
            "--attr",
            "obs",
            "--input_genes",
            features,
            "--n_perms",
            "10",
        ]
    )

    assert output_path.exists()

    mdata = mu.read_h5mu(output_path)
    adata = mdata.mod["rna"]

    assert "moranI" in adata.uns
    df = adata.uns["moranI"]

    assert len(df) == 3, f"Expected results for 3 features, got {len(df)}"
    # When attr='obs', the index contains the column names
    for feature in features.split(","):
        assert feature in df.index, f"Feature {feature} missing from index: {df.index}"


def test_calculate_spatial_autocorrelation_use_all_genes(run_component, tmp_path):
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    temp_input_path = tmp_path / "xenium_tiny_hvg.h5mu"
    output_path_hvg = tmp_path / "output_hvg.h5mu"
    output_path_all = tmp_path / "output_all.h5mu"

    # Create dataset with highly variable genes
    mdata = mu.read_h5mu(input_path)
    adata = mdata.mod["rna"]

    # Mark 5 genes as highly variable, 3 detected and 2 constant
    adata.var["highly_variable"] = False
    genes = list(adata.var_names)
    for g in GENE_SUBSET:
        adata.var.loc[g, "highly_variable"] = True

    mdata.write_h5mu(temp_input_path)

    # Test 1: Default behavior (should use only HVG)
    print("Running component with default settings (expecting HVG usage)")
    run_component(
        [
            "--input",
            str(temp_input_path),
            "--output",
            str(output_path_hvg),
            "--modality",
            "rna",
            "--obsp_neighborhood_graph",
            "spatial_connectivities",
            "--mode",
            "moran",
            "--n_perms",
            "10",
        ]
    )

    assert output_path_hvg.exists()
    mdata_hvg = mu.read_h5mu(output_path_hvg)
    df_hvg = mdata_hvg.mod["rna"].uns["moranI"]
    assert len(df_hvg) == 5, f"Expected 5 genes (HVG), got {len(df_hvg)}"

    # Test 2: Override to use all genes
    print("Running component with --use_all_genes (expecting all genes)")
    run_component(
        [
            "--input",
            str(temp_input_path),
            "--output",
            str(output_path_all),
            "--modality",
            "rna",
            "--obsp_neighborhood_graph",
            "spatial_connectivities",
            "--mode",
            "moran",
            "--n_perms",
            "10",
            "--use_all_genes",
            "true",
        ]
    )

    assert output_path_all.exists()
    mdata_all = mu.read_h5mu(output_path_all)
    df_all = mdata_all.mod["rna"].uns["moranI"]
    assert len(df_all) == len(genes), (
        f"Expected all {len(genes)} genes, got {len(df_all)}"
    )


@pytest.mark.parametrize(
    "mode, result_key, stat",
    [("moran", "moranI", "I"), ("geary", "gearyC", "C")],
)
def test_constant_genes(run_component, tmp_path, mode, result_key, stat):
    """Constant genes are reported with NaN in every column, and the p-values of
    the other genes are corrected over those genes only."""
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    output_path = tmp_path / f"output_constant_{mode}.h5mu"

    adata_in = mu.read_h5mu(input_path).mod["rna"]
    assert "highly_variable" not in adata_in.var, "All genes should be selected."
    constant = adata_in.var_names[constant_gene_mask(adata_in)]
    assert 0 < len(constant) < adata_in.n_vars, (
        "Test data should contain constant and non-constant genes."
    )

    run_component(
        [
            "--input",
            str(input_path),
            "--output",
            str(output_path),
            "--mode",
            mode,
            "--n_perms",
            "10",
        ]
    )

    df = mu.read_h5mu(output_path).mod["rna"].uns[result_key]
    assert set(df.index) == set(adata_in.var_names), (
        "Every gene should have a row in the result."
    )
    assert df.loc[constant].isna().all().all(), (
        "Constant genes should have NaN in every column."
    )

    tested = df.drop(index=constant)
    assert tested[stat].notna().all(), (
        f"Non-constant genes should have a '{stat}' score."
    )
    for pval_column in ["pval_norm", "pval_z_sim", "pval_sim"]:
        expected = multipletests(tested[pval_column], method="fdr_bh")[1]
        np.testing.assert_allclose(
            tested[f"{pval_column}_fdr_bh"],
            expected,
            err_msg=f"{pval_column} should be corrected over the non-constant genes.",
        )


def test_constant_obs_feature(run_component, tmp_path):
    """With --attr obs, a constant .obs column is reported with NaN."""
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    temp_input_path = tmp_path / "xenium_tiny_constant_obs.h5mu"
    output_path = tmp_path / "output_constant_obs.h5mu"

    mdata = mu.read_h5mu(input_path)
    mdata.mod["rna"].obs["constant_feature"] = 1.0
    mdata.write_h5mu(temp_input_path)

    features = ["total_counts", "cell_area", "constant_feature"]
    run_component(
        [
            "--input",
            str(temp_input_path),
            "--output",
            str(output_path),
            "--mode",
            "moran",
            "--attr",
            "obs",
            "--input_genes",
            ",".join(features),
            "--n_perms",
            "10",
        ]
    )

    df = mu.read_h5mu(output_path).mod["rna"].uns["moranI"]
    assert set(df.index) == set(features)
    assert df.loc["constant_feature"].isna().all(), (
        "The constant .obs column should have NaN in every column."
    )
    tested = df.drop(index="constant_feature")
    assert tested.notna().all().all(), (
        "The non-constant .obs columns should have no NaN values."
    )


def test_only_constant_genes(run_component, tmp_path):
    """Selecting only constant genes fails with a clear message."""
    input_path = meta["resources_dir"] + "/xenium_tiny.qc.neighbors.h5mu"
    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--input",
                str(input_path),
                "--output",
                str(tmp_path / "output.h5mu"),
                "--input_genes",
                "A1cf,A2m",
            ]
        )
    assert re.search(
        r"All 2 selected features have the same value in every cell",
        err.value.stdout.decode("utf-8"),
    )


if __name__ == "__main__":
    sys.exit(pytest.main([__file__]))
