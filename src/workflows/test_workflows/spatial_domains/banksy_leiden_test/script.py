import sys

import pytest
from mudata import read_h5mu

##VIASH START
par = {"input": "banksy_leiden/output.h5mu"}

meta = {"resources_dir": "resources_test"}
##VIASH END


def test_run():
    mdata = read_h5mu(par["input"])

    assert list(mdata.mod) == ["rna"], (
        f"Expected only modality 'rna', found: {list(mdata.mod)}."
    )
    adata = mdata.mod["rna"]

    expected_obsm = ["banksy_embedding", "X_banksy_umap"]
    expected_obs = ["banksy_leiden_0.5", "banksy_leiden_1.0"]
    expected_obsp = ["banksy_distances", "banksy_connectivities"]
    expected_uns = ["banksy_neighbors"]

    for key in expected_obsm:
        assert key in adata.obsm, (
            f"Expected '{key}' in .obsm, found: {list(adata.obsm)}."
        )
    for key in expected_obs:
        assert key in adata.obs, f"Expected '{key}' in .obs, found: {list(adata.obs)}."
        assert adata.obs[key].notna().all(), f"Expected no missing labels in '{key}'."
    for key in expected_obsp:
        assert key in adata.obsp, (
            f"Expected '{key}' in .obsp, found: {list(adata.obsp)}."
        )
    for key in expected_uns:
        assert key in adata.uns, f"Expected '{key}' in .uns, found: {list(adata.uns)}."

    assert adata.obsm["banksy_embedding"].shape[0] == adata.n_obs


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "--import-mode=importlib"]))
