import mudata as mu
import numpy as np
import spatialdata as sd
import sys
import pytest

## VIASH START
par = {"input": "input.zarr", "input_h5mu": "input.h5mu"}
meta = {"resources_dir": "resources_test"}
## VIASH END


def test_run():
    sdata = sd.read_zarr(par["input"])

    assert "table" in sdata.tables, "Output should contain a 'table' element."
    table = sdata.tables["table"]
    assert table.n_obs > 0, "Table should contain cells."

    # Cell boundary polygons from the segmentation.
    assert any("cell_segmentations" in key for key in sdata.shapes), (
        "Output should contain cell segmentation shapes (polygons)."
    )

    # Space Ranger cell-type annotations merged into the table's .obs.
    assert "fine_cell_type" in table.obs, (
        "Output table .obs should contain Space Ranger cell-type annotations."
    )

    # Each cell's position, the centroid of its polygon.
    assert table.obsm["spatial"].shape == (table.n_obs, 2), (
        "Output table .obsm['spatial'] should hold one position per cell."
    )


def test_h5mu():
    table = sd.read_zarr(par["input"]).tables["table"]
    mdata = mu.read_h5mu(par["input_h5mu"])

    assert list(mdata.mod) == ["rna"], "h5mu output should hold an 'rna' modality."
    rna = mdata.mod["rna"]
    assert list(rna.obs_names) == list(table.obs_names), (
        "h5mu output should hold the cells of the SpatialData table."
    )
    np.testing.assert_allclose(rna.obsm["spatial"], table.obsm["spatial"])


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "--import-mode=importlib"]))
