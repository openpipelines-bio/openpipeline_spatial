import sys
from pathlib import Path
import scipy.sparse as sp
import pandas as pd
import mudata as mu
import anndata as ad
import re
import json
from collections import Counter
import zipfile_inflate64 as zipfile

## VIASH START
par = {
    "input": "./resources_test/aviti/cells2stats_output_tiny",
    "modality": "rna",
    "output": "aviti_tiny_test.h5mu",
    "output_compression": "gzip",
    "layer_nuclear_counts": "nuclear_counts",
    "obsm_coordinates": "spatial",
    "obsm_cell_paint": "cell_paint",
    "obsm_cell_paint_nuclear": "cell_paint_nuclear",
    "obsm_cell_paint_cytoplasmic": "cell_paint_cytoplasmic",
    "obsm_cell_paint_threshold_metrics": "cell_paint_threshold_metrics",
    "obsm_background": "background",
    "obsm_cell_profiler": "cell_profiler",
    "obsm_unassigned_targets": "unassigned_targets",
}
meta = {"resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from setup_logger import setup_logger
from unzip_archived_folder import extract_selected_files_from_zip


logger = setup_logger()

# Per-cell metadata, stored in .obs
OBS_COLUMNS = [
    "Area",
    "AreaUm",
    "Cell",
    "NuclearArea",
    "NuclearAreaUm",
    "Tile",
    "Well",
    "WellLabel",
]

# Coordinate columns, stored in .obsm. The keys are suffixes appended to --obsm_coordinates.
# The position in the well (WellX, WellY, WellXum, WellYum) was added in cells2stats 2.0.
COORDINATE_SETS = {
    "": ["X", "Y"],
    "_um": ["Xum", "Yum"],
    "_well": ["WellX", "WellY"],
    "_well_um": ["WellXum", "WellYum"],
}

# Cell assignment columns of specialized targeted (DISS) target sites, stored in .obs
# (format: {field}.{target_site}.{batch}). Added in cells2stats 2.0.
CELL_ASSIGNMENT_FIELDS = [
    "MostAbundantTarget",
    "MostAbundantTargetCount",
    "TotalCount",
    "Confidence",
    "Gene",
    "ControlType",
]
# cells2stats writes "NA" in these cell assignment columns when there is no value:
# - Gene and ControlType: no match in the target cell assignment manifest, e.g. a cell
#   without guide reads (MostAbundantTarget "Undetermined"), or an empty ControlType
#   for guides that are not a control
# - MostAbundantTarget: control target sites
# These are stored as NA. "Undetermined" is kept, as it marks cells without guide reads.
CELL_ASSIGNMENT_NA_FIELDS = ["MostAbundantTarget", "Gene", "ControlType"]

# Suffixes of the intensity columns of imaging targets (format: {target}{suffix}.{batch}).
# The cytoplasmic and threshold metrics were added in cells2stats 2.0.
CELL_PAINT_SUFFIX = ""
CELL_PAINT_NUCLEAR_SUFFIX = "_Nuclear"
CELL_PAINT_CYTOPLASMIC_SUFFIX = "_Cytoplasmic"
CELL_PAINT_THRESHOLD_SUFFIXES = [
    f"{metric}{compartment}"
    for metric in ["_FractionAboveThreshold", "_MeanIntensityOfFractionAboveThreshold"]
    for compartment in ["", "_Nuclear", "_Cytoplasmic"]
] + ["_NuclearRatio"]

# Annotations of the barcoding targets in Panel.json, stored in .var
VAR_PANEL_FIELDS = {
    "target_type": "TargetType",
    "control_type": "ControlType",
    "barcode": "Barcode",
    "probe_concentration": "ProbeConcentration",
}

# CellProfiler morphology metrics
MORPHOLOGY_PATTERNS = [
    r"^AreaShape_",
    r"^Granularity_",
    r"^Texture_",
    r"^Intensity_",
    r"^Location_",
    r"^RadialDistribution_",
]


def select(column_list, names):
    """Return the columns of column_list that are in names, in the order of column_list."""
    names = set(names)
    return [col for col in column_list if col in names]


def categorize_columns(column_list, target_panel):
    """
    Group the columns of RawCellStats.parquet by the kind of measurement they hold.

    Panel.json defines the targets, their batches and the target sites; the kind of
    measurement follows from the cells2stats column naming (suffixes such as `_Nuclear`
    and fixed names and prefixes such as `X`, `Bkg_` or `AreaShape_`). Most columns are
    matched exactly against the names expected from the panel (`{target}{suffix}.{batch}`,
    using the batch of each target); the background, CellProfiler and unassigned
    columns are matched by prefix.

    Within a category, columns keep the order of `column_list`, except for the
    nuclear counts: `nuclear_counts[i]` is the nuclear column of `counts[i]`
    (`{target}_Nuclear.{batch}` for `{target}.{batch}`).

    Args:
        column_list: Column names of RawCellStats.parquet.
        target_panel: Contents of Panel.json.

    Returns:
        A dict mapping each category to its list of column names:
        - obs: cell metadata (Cell, Well, WellLabel, Tile, areas)
        - cell_assignment: guide assignment per target site ({field}.{site}.{batch})
        - coordinates: X, Y, Xum, Yum, WellX, WellY, WellXum, WellYum
        - cell_paint, cell_paint_nuclear, cell_paint_cytoplasmic: imaging target
          intensities in the whole cell, nucleus and cytoplasm
        - cell_paint_threshold_metrics: imaging target threshold metrics
        - background: Bkg_* intensities of the imaging batches
        - cell_profiler: CellProfiler morphology metrics
        - counts: barcoding target counts ({target}.{batch})
        - nuclear_counts: nuclear barcoding target counts
        - unassigned: Unassigned and Unassigned_Nuclear counts
        A category is empty when the input has no such columns (e.g. data produced
        by cells2stats < 2.0).

    Raises:
        AssertionError: if a column is assigned to more than one category.
        Columns that match no category are not returned; they are logged as a warning.
    """
    # Targets with the batch they are measured in (format: {target}.{batch})
    imaging_targets = [
        (target["Target"], target["BatchName"])
        for target in target_panel["ImagingTargets"]
    ]
    barcoding_targets = [
        (target["Target"], target["BatchName"])
        for target in target_panel["BarcodingTargets"]
    ]
    imaging_batches = [tube["BatchName"] for tube in target_panel["ImagingPrimerTubes"]]
    target_sites = [
        (target["TargetSiteName"], tube["BatchName"])
        for tube in target_panel.get("DISSPrimerTubes", [])
        for target in tube.get("DISSTargets", [])
    ]

    def imaging_columns(suffixes):
        return select(
            column_list,
            [
                f"{target}{suffix}.{batch}"
                for target, batch in imaging_targets
                for suffix in suffixes
            ],
        )

    categories = {}

    # METADATA (for .obs and .obsm)
    categories["obs"] = select(column_list, OBS_COLUMNS)
    categories["cell_assignment"] = select(
        column_list,
        [
            f"{field}.{site}.{batch}"
            for field in CELL_ASSIGNMENT_FIELDS
            for site, batch in target_sites
        ],
    )
    categories["coordinates"] = select(
        column_list, [col for cols in COORDINATE_SETS.values() for col in cols]
    )

    # Imaging target (Cell Paint) intensities
    categories["cell_paint"] = imaging_columns([CELL_PAINT_SUFFIX])
    categories["cell_paint_nuclear"] = imaging_columns([CELL_PAINT_NUCLEAR_SUFFIX])
    categories["cell_paint_cytoplasmic"] = imaging_columns(
        [CELL_PAINT_CYTOPLASMIC_SUFFIX]
    )
    categories["cell_paint_threshold_metrics"] = imaging_columns(
        CELL_PAINT_THRESHOLD_SUFFIXES
    )

    # Per-batch (Bkg_RED, Bkg_GRN) and per-target (Bkg_{target}) background intensities
    # (format: Bkg_{channel or target}{suffix}.{imaging batch})
    categories["background"] = [
        col
        for col in column_list
        if col.startswith("Bkg_") and col.rsplit(".", 1)[-1] in imaging_batches
    ]

    # CellProfiler morphology metrics
    categories["cell_profiler"] = [
        col
        for col in column_list
        if any(re.match(pattern, col) for pattern in MORPHOLOGY_PATTERNS)
    ]

    # COUNT MATRICES (for .X and layers)
    # Cellular counts of barcoding targets (format: {target}.{batch})
    categories["counts"] = select(
        column_list, [f"{target}.{batch}" for target, batch in barcoding_targets]
    )
    # Nuclear counts of barcoding targets (format: {target}_Nuclear.{batch}),
    # in the same order as the cellular counts
    column_set = set(column_list)
    categories["nuclear_counts"] = [
        f"{target}_Nuclear.{batch}"
        for target, batch in (col.rsplit(".", 1) for col in categories["counts"])
        if f"{target}_Nuclear.{batch}" in column_set
    ]

    # Unassigned columns (format: {Unassigned.batch} and {Unassigned_Nuclear.batch})
    categories["unassigned"] = [
        col for col in column_list if col.startswith("Unassigned")
    ]

    # Check that no column is assigned to more than one category
    counts = Counter(col for cols in categories.values() for col in cols)
    duplicated = sorted(col for col, n in counts.items() if n > 1)
    assert not duplicated, f"Columns assigned to more than one category: {duplicated}"

    uncategorized = [col for col in column_list if col not in counts]
    if uncategorized:
        logger.warning(
            f"{len(uncategorized)} columns could not be categorized and are not "
            f"included in the output: {uncategorized}"
        )

    return categories


def find_file(root, name, start=None):
    """
    Find a file named `name` in `start` or one of its parent directories up to `root`.
    If `start` is not provided, search the whole of `root` for exactly one match.
    """
    if start is None:
        found = sorted(root.glob(f"**/{name}"))
        assert len(found) == 1, (
            f"Expected exactly one {name} in the input, found {len(found)}: "
            f"{[str(f.relative_to(root)) for f in found]}."
        )
        return found[0]

    directory = start
    while True:
        if (directory / name).is_file():
            return directory / name
        if directory == root:
            break
        directory = directory.parent
    raise FileNotFoundError(
        f"Could not find {name} next to the cell statistics or in one of its parent directories."
    )


def retrieve_input_data(cells2stats_output_bundle):
    # Supported folder structures (showing only relevant files):
    #
    # Offline `cells2stats analyze` output directory (--output):
    # ├── RawCellStats.parquet
    # └── Panel.json
    #
    # On-instrument output, written by the AVITI24 to the run directory:
    # ├── Cytoprofiling/
    # │   └── Instrument/
    # │       └── RawCellStats.parquet
    # └── Panel.json

    if zipfile.is_zipfile(cells2stats_output_bundle):
        cells2stats_output_bundle = extract_selected_files_from_zip(
            cells2stats_output_bundle,
            members=[
                "RawCellStats.parquet",
                "*/RawCellStats.parquet",
                "Panel.json",
                "*/Panel.json",
            ],
        )
    cells2stats_output_bundle = Path(cells2stats_output_bundle)

    assert cells2stats_output_bundle.is_dir(), (
        "Input is expected to be a (compressed) directory."
    )

    count_matrix = find_file(cells2stats_output_bundle, "RawCellStats.parquet")
    target_panel = find_file(
        cells2stats_output_bundle, "Panel.json", start=count_matrix.parent
    )
    logger.info(f"Using cell statistics {count_matrix} and panel {target_panel}")

    return {"count_matrix": count_matrix, "target_panel": target_panel}


def add_obsm(adata, key, df, columns, description):
    if not key:
        return
    if not columns:
        logger.warning(f"No {description} columns found, skipping {key}")
        return
    logger.info(f"Adding {description} ({len(columns)} columns) to obsm {key}")
    adata.obsm[key] = df[columns].copy()
    adata.uns[key] = columns


def main():
    logger.info("Reading input data...")
    input_data = retrieve_input_data(par["input"])
    with open(input_data["target_panel"], "r") as f:
        target_panel = json.load(f)
    df = pd.read_parquet(input_data["count_matrix"], engine="pyarrow")

    logger.info("Categorizing input data...")
    columns = categorize_columns(df.columns.tolist(), target_panel)

    df = df.set_index(df["Cell"].astype(str), drop=False)
    df.index.name = None

    # var and obs names
    var_columns = columns["counts"]
    obs_names = df["Cell"].astype(str).tolist()

    # Count matrix
    logger.info("Creating count matrix...")
    count_matrix_sparse = sp.csr_matrix(df[var_columns].values)

    # Obs field
    obs_columns = columns["obs"] + columns["cell_assignment"]
    logger.info(f"Creating obs field with columns {obs_columns}")
    obs_df = df[obs_columns].copy()
    # Store the "NA" written by cells2stats as NA (see CELL_ASSIGNMENT_NA_FIELDS)
    for col in columns["cell_assignment"]:
        if col.split(".", 1)[0] in CELL_ASSIGNMENT_NA_FIELDS:
            obs_df[col] = obs_df[col].replace("NA", pd.NA)

    # Var field
    var_df = pd.DataFrame(index=pd.Index(var_columns, dtype=str))
    var_df["target"] = [c.rsplit(".", 1)[0] for c in var_columns]
    var_df["batch"] = [c.rsplit(".", 1)[1] for c in var_columns]

    # Target annotations from the panel. Empty values (e.g. the ControlType of
    # targets that are not a control) are stored as NA.
    panel_targets = {
        f"{target['Target']}.{target['BatchName']}": target
        for target in target_panel["BarcodingTargets"]
    }
    for var_key, panel_key in VAR_PANEL_FIELDS.items():
        values = [panel_targets[col].get(panel_key) for col in var_columns]
        var_df[var_key] = pd.Series(values, index=var_df.index).replace("", pd.NA)

    # Create AnnData object
    logger.info("Creating AnnData object...")
    adata = ad.AnnData(
        X=count_matrix_sparse,
        obs=obs_df,
        var=var_df,
    )
    adata.obs_names = pd.Index(obs_names, dtype=str)
    adata.var_names = pd.Index(var_columns, dtype=str)

    # Spatial coordinates
    for suffix, coord_cols in COORDINATE_SETS.items():
        obsm_key = f"{par['obsm_coordinates']}{suffix}"
        missing_cols = [col for col in coord_cols if col not in columns["coordinates"]]
        if missing_cols:
            logger.warning(
                f"Skipping {obsm_key}: missing coordinate columns {missing_cols}"
            )
            continue
        adata.obsm[obsm_key] = df[coord_cols].values
        adata.uns[obsm_key] = coord_cols
        logger.info(f"Added {obsm_key} coordinates ({coord_cols}) to obsm")

    # Add (optional) .obsm fields
    obsm_fields = [
        ("obsm_cell_paint", "cell_paint", "Cell Paint intensity"),
        (
            "obsm_cell_paint_nuclear",
            "cell_paint_nuclear",
            "nuclear Cell Paint intensity",
        ),
        (
            "obsm_cell_paint_cytoplasmic",
            "cell_paint_cytoplasmic",
            "cytoplasmic Cell Paint intensity",
        ),
        (
            "obsm_cell_paint_threshold_metrics",
            "cell_paint_threshold_metrics",
            "Cell Paint threshold metric",
        ),
        ("obsm_background", "background", "background intensity"),
        ("obsm_cell_profiler", "cell_profiler", "CellProfiler morphology"),
        ("obsm_unassigned_targets", "unassigned", "unassigned target"),
    ]
    for argument, category, description in obsm_fields:
        add_obsm(adata, par[argument], df, columns[category], description)

    # Add (optional) nuclear count layer
    if par["layer_nuclear_counts"]:
        nuclear_count_columns = columns["nuclear_counts"]
        assert len(nuclear_count_columns) == len(var_columns), (
            f"Found nuclear counts for {len(nuclear_count_columns)} of the "
            f"{len(var_columns)} barcoding targets."
        )
        logger.info(f"Adding {par['layer_nuclear_counts']} to layers")
        nuclear_count_matrix_sparse = sp.csr_matrix(df[nuclear_count_columns].values)
        adata.layers[par["layer_nuclear_counts"]] = nuclear_count_matrix_sparse

    # Write output MuData
    logger.info("Writing MuData object...")
    mdata = mu.MuData({par["modality"]: adata})
    mdata.write_h5mu(par["output"], compression=par["output_compression"])


if __name__ == "__main__":
    main()
