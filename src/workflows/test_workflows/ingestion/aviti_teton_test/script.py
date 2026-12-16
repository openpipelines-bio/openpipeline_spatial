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


def test_counts(rna):
    assert rna.n_obs > 0, "Output should contain cells."
    assert rna.n_vars > 0, "Output should contain barcoding targets."
    assert {"target", "batch"}.issubset(rna.var.columns)
    assert "nuclear_counts" in rna.layers


def test_cell_metadata(rna):
    for column in ["Well", "Area", "NuclearArea"]:
        assert column in rna.obs.columns, f"Expected .obs['{column}'] in the output."


def test_obsm(rna):
    for key in ["spatial", "spatial_um", "unassigned_targets"]:
        assert key in rna.obsm, f"Expected .obsm['{key}'] in the output."


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "--import-mode=importlib"]))
