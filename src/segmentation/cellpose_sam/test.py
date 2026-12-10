import re
import subprocess
import sys
import pytest
import numpy as np
import spatialdata as sd
from cellpose.models import cache_model_path

## VIASH START
meta = {
    "executable": "./target/executable/segmentation/cellpose_sam/cellpose_sam",
    "resources_dir": "resources_test/xenium_multichannel/",
}
## VIASH END

input_file = f"{meta['resources_dir']}/xenium_multicellseg_tiny_cropped.zarr"


def _get_image_array(image_element):
    # Multiscale images (DataTree) expose full-resolution pixel data under
    # the "scale0" node; single-scale images expose it directly via .data.
    if hasattr(image_element, "data"):
        return np.asarray(image_element.data)
    return np.asarray(image_element["scale0"]["image"].data)


@pytest.fixture(scope="module")
def pretrained_model_path():
    # Reuse a cached built-in model's checkpoint file as a stand-in for a
    # "custom" pretrained model, rather than shipping a separate model file
    # as a test resource: it goes through the exact same file-based loading
    # path (`--pretrained_model_file`) that a real user-trained model would.
    # `cache_model_path` returns the same path `CellposeModel` loads the
    # weights from, without loading the model.
    return cache_model_path("cpsam_v2")


def test_default_execution_and_tiled_segmentation(run_component, tmp_path):
    # The default run is also the untiled baseline for the tiled run.
    # The test image is 732 x 742 pixels: the default tile size (4096)
    # segments it in a single pass, a tile size of 384 splits it into 2 x 2
    # tiles.
    output = tmp_path / "segmented.zarr"

    stdout = run_component(
        [
            "--input",
            input_file,
            "--output",
            str(output),
        ]
    ).decode("utf-8")

    # The test image has four channels, more than Cellpose-SAM can use.
    assert "only the first three are used" in stdout, (
        "Expected a warning that only the first three channels are used."
    )
    assert "on 1 tile(s)" in stdout

    assert output.is_dir(), "Output Zarr store was not created."
    sdata = sd.read_zarr(output)

    assert "cellpose_sam_labels" in sdata.labels, (
        "Expected default output labels key to be present."
    )

    labels_arr = np.asarray(sdata.labels["cellpose_sam_labels"].data)
    image_arr = _get_image_array(sdata.images["morphology_focus"])

    assert labels_arr.shape == image_arr.shape[-2:], (
        "Labels shape should match the (y, x) shape of the input image."
    )
    assert labels_arr.dtype.kind in ("u", "i"), (
        "Labels should be stored as an integer array."
    )
    n_objects_untiled = len(np.unique(labels_arr)) - 1
    assert n_objects_untiled > 0, (
        "Expected at least one segmented object with the default settings "
        "(the default normalization percentiles matter here: Cellpose's own "
        "default of [1, 99] detects 0 objects on this mostly-background "
        "fluorescence image)."
    )

    output_tiled = tmp_path / "segmented_tiled.zarr"
    stdout = run_component(
        [
            "--input",
            input_file,
            "--output",
            str(output_tiled),
            "--tile_size",
            "384",
        ]
    ).decode("utf-8")
    assert "on 4 tile(s)" in stdout

    sdata = sd.read_zarr(output_tiled)
    labels_arr = np.asarray(sdata.labels["cellpose_sam_labels"].data)
    image_arr = _get_image_array(sdata.images["morphology_focus"])
    assert labels_arr.shape == image_arr.shape[-2:], (
        "Labels shape should match the (y, x) shape of the input image."
    )
    n_objects_tiled = len(np.unique(labels_arr)) - 1

    # Tiling may change the result slightly (cells on tile borders,
    # whole-image instead of per-image normalization), but cells should be
    # neither lost nor counted twice.
    assert n_objects_tiled == pytest.approx(n_objects_untiled, rel=0.05), (
        f"Tiled segmentation found {n_objects_tiled} objects, untiled "
        f"segmentation found {n_objects_untiled}."
    )


def test_dino_backbone_model(run_component, tmp_path):
    # The DINO-backbone models need the `dinov3` package, which is not a
    # cellpose dependency; `cpdino-vitb` is the smallest model using it.
    output = tmp_path / "segmented_dino.zarr"

    run_component(
        [
            "--input",
            input_file,
            "--output",
            str(output),
            "--pretrained_model_name",
            "cpdino-vitb",
        ]
    )

    sdata = sd.read_zarr(output)
    labels_arr = np.asarray(sdata.labels["cellpose_sam_labels"].data)
    n_objects = len(np.unique(labels_arr)) - 1
    assert n_objects > 0, (
        "Expected at least one segmented object using the 'cpdino-vitb' model."
    )


def test_fail_more_than_three_channels(run_component, tmp_path):
    output = tmp_path / "should_not_exist.zarr"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--input",
                input_file,
                "--output",
                str(output),
                "--channels",
                "0",
                "--channels",
                "1",
                "--channels",
                "2",
                "--channels",
                "3",
            ]
        )
    assert re.search(
        r"At most three channels can be selected with '--channels', got 4",
        err.value.stdout.decode("utf-8"),
    )
    assert not output.exists()


def test_fail_channel_out_of_range(run_component, tmp_path):
    output = tmp_path / "should_not_exist.zarr"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--input",
                input_file,
                "--output",
                str(output),
                "--channels",
                "10",
            ]
        )
    assert re.search(
        r"Channel indices \[10\] passed to '--channels' are out of range",
        err.value.stdout.decode("utf-8"),
    )
    assert not output.exists()


def test_fail_missing_image_key(run_component, tmp_path):
    output = tmp_path / "should_not_exist.zarr"

    with pytest.raises(subprocess.CalledProcessError) as err:
        run_component(
            [
                "--input",
                input_file,
                "--output",
                str(output),
                "--input_image",
                "nonexistent_image",
            ]
        )
    assert re.search(
        r"Image key 'nonexistent_image' not found",
        err.value.stdout.decode("utf-8"),
    )


def test_pretrained_model_file_takes_precedence_over_pretrained_model_name(
    run_component, tmp_path, pretrained_model_path
):
    # Also covers plain `--pretrained_model_file` usage (custom pretrained
    # model loading + successful segmentation), `--output_labels` and
    # `--channels`.
    output = tmp_path / "segmented_precedence.zarr"

    stdout = run_component(
        [
            "--input",
            input_file,
            "--output",
            str(output),
            "--pretrained_model_file",
            pretrained_model_path,
            # A pretrained_model_name other than the component default, so
            # that if this branch were (incorrectly) taken instead, it would
            # be visible in the logs.
            "--pretrained_model_name",
            "cpsam",
            "--output_labels",
            "nuclei_masks",
            "--channels",
            "0",
        ]
    ).decode("utf-8")

    assert "Loading custom pretrained model" in stdout, (
        "Expected the component to report that it is using the custom pretrained model."
    )
    assert "Loading built-in model" not in stdout, (
        "'--pretrained_model_file' should take precedence over "
        "'--pretrained_model_name', per the documented behavior of these "
        "two arguments."
    )

    assert output.is_dir(), "Output Zarr store was not created."
    sdata = sd.read_zarr(output)
    assert "nuclei_masks" in sdata.labels, (
        "Expected custom output labels key to be present."
    )
    assert "cellpose_sam_labels" not in sdata.labels, (
        "Default labels key should not be present when a custom key is used."
    )

    labels_arr = np.asarray(sdata.labels["nuclei_masks"].data)
    n_objects = len(np.unique(labels_arr)) - 1
    assert n_objects > 0, (
        "Expected at least one segmented object using the custom pretrained model."
    )


def test_fail_invalid_pretrained_model_file(run_component, tmp_path):
    bad_model_file = tmp_path / "not_a_model.pt"
    bad_model_file.write_bytes(b"this is not a valid cellpose model file")
    output = tmp_path / "should_not_exist.zarr"

    with pytest.raises(subprocess.CalledProcessError):
        run_component(
            [
                "--input",
                input_file,
                "--output",
                str(output),
                "--pretrained_model_file",
                str(bad_model_file),
            ]
        )

    assert not output.exists(), (
        "No (partial) output should be written when the pretrained model "
        "file fails to load."
    )


if __name__ == "__main__":
    sys.exit(
        pytest.main([__file__, "-v", "--durations=0", "-o", "faulthandler_timeout=600"])
    )
