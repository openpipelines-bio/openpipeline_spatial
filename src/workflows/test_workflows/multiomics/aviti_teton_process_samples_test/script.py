import sys
import pytest
from mudata import read_h5mu

##VIASH START
par = {"input": "output.h5mu"}
##VIASH END


@pytest.fixture(scope="module")
def rna():
    mdata = read_h5mu(par["input"])
    assert list(mdata.mod.keys()) == ["rna"], "Output should only contain the rna modality."
    return mdata.mod["rna"]


def test_samples_are_concatenated(rna):
    assert set(rna.obs["sample_id"]) == {"instrument", "offline"}
    assert rna.obs_names.is_unique


def test_cells_are_filtered(rna):
    assert "filter_teton_cytoprofiling" in rna.obs.columns
    assert rna.obs["filter_teton_cytoprofiling"].all(), (
        "Cells that do not pass the cytoprofiling filters should be removed."
    )


def test_samples_are_processed(rna):
    assert "log_normalized" in rna.layers
    assert "filter_with_hvg" in rna.var.columns
    for key in ["X_pca", "X_umap"]:
        assert key in rna.obsm, f"Expected .obsm['{key}'] in the output."


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "--import-mode=importlib"]))
