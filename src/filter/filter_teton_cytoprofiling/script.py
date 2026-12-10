import sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
import mudata as mu

## VIASH START
par = {
    "input": "aviti_tiny_unassigned.h5mu",
    "modality": "rna",
    "layer": None,
    "obs_well": "Well",
    "obs_area": "Area",
    "obs_nuclear_area": "NuclearArea",
    "var_target": "target",
    "var_batch": "batch",
    "obsm_unassigned": "unassigned_targets",
    "output": "output.h5mu",
    "obs_name_filter": "filter_teton_cytoprofiling",
    "do_subset": False,
    "output_compression": None,
    "min_area_percentile": 3,
    "max_area_percentile": 97,
    "min_assigned_counts_percentile": 3,
    "max_assigned_counts_percentile": 97,
    "min_assigned_rate": 0.5,
    "min_nuclear_area": None,
}
meta = {"resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from setup_logger import setup_logger
from compress_h5mu import write_h5ad_to_h5mu_with_compression

logger = setup_logger()

# The filters follow cytoprofiling.filter_cells (cytoprofiling/filtering.py), including
# the 0.001 margin on the percentile thresholds and which bounds are inclusive.
THRESHOLD_MARGIN = 0.001


def assigned_counts_per_batch(adata):
    """
    Sum the counts of the barcoding targets per batch, excluding the nonspecific
    binding (NSB*) and decoy (*_Decoy) targets, like
    cytoprofiling.get_default_normalization_targets.
    """
    for column in [par["var_target"], par["var_batch"]]:
        assert column in adata.var, f"Column {column} not found in .var."
    targets = adata.var[par["var_target"]].astype(str)
    batches = adata.var[par["var_batch"]].astype(str)
    is_assignable = ~targets.str.startswith("NSB") & ~targets.str.contains("_Decoy")

    matrix = adata.layers[par["layer"]] if par["layer"] else adata.X
    result = {}
    for batch in sorted(batches.unique()):
        selected = (batches == batch) & is_assignable
        if not selected.any():
            logger.warning(f"No assignable barcoding targets found for batch {batch}.")
            continue
        counts = matrix[:, selected.to_numpy()]
        if sp.issparse(counts):
            counts = counts.toarray()
        result[batch] = np.nansum(np.asarray(counts, dtype=float), axis=1)
    assert result, "No barcoding targets found to calculate the assigned counts from."
    return pd.DataFrame(result, index=adata.obs_names)


def unassigned_counts_per_batch(adata, batches):
    key = par["obsm_unassigned"]
    assert key in adata.obsm, (
        f"Unassigned counts not found in .obsm['{key}'], but they are required to filter on the "
        "assigned rate. Run convert/from_cells2stats_to_h5mu with --obsm_unassigned_targets, "
        "or set --min_assigned_rate to 0."
    )
    unassigned = adata.obsm[key]
    if not isinstance(unassigned, pd.DataFrame):
        assert key in adata.uns, (
            f".obsm['{key}'] is not a data frame and no column names were found in .uns['{key}']."
        )
        unassigned = pd.DataFrame(
            np.asarray(unassigned), index=adata.obs_names, columns=list(adata.uns[key])
        )
    columns = [f"Unassigned.{batch}" for batch in batches]
    missing = [col for col in columns if col not in unassigned.columns]
    assert not missing, f"Unassigned counts not found in .obsm['{key}'] for {missing}."
    result = unassigned[columns].astype(float)
    result.columns = batches
    return result


def percentile_range(values, min_percentile, max_percentile):
    return (
        np.nanpercentile(values, min_percentile) - THRESHOLD_MARGIN,
        np.nanpercentile(values, max_percentile) + THRESHOLD_MARGIN,
    )


def filter_by_area(keep, wells, area):
    """Per well, keep the cells within the area percentile range (bounds included)."""
    result = np.zeros_like(keep)
    for well in np.unique(wells[keep]):
        in_well = keep & (wells == well)
        low, high = percentile_range(
            area[in_well], par["min_area_percentile"], par["max_area_percentile"]
        )
        result |= in_well & (area >= low) & (area <= high)
    return result


def filter_by_assigned_counts(keep, wells, assigned):
    """
    Per well and batch, keep the cells within the percentile range of the assigned
    counts of the cells with assigned counts (bounds excluded), in all batches.
    """
    result = keep.copy()
    for batch in assigned.columns:
        counts = assigned[batch].to_numpy()
        passed = np.zeros_like(keep)
        for well in np.unique(wells[keep]):
            in_well = keep & (wells == well)
            with_counts = counts[in_well & (counts > 0)]
            if with_counts.size == 0:
                logger.warning(
                    f"No cells with assigned counts in well {well} for batch {batch}."
                )
                continue
            low, high = percentile_range(
                with_counts,
                par["min_assigned_counts_percentile"],
                par["max_assigned_counts_percentile"],
            )
            passed |= in_well & (counts > low) & (counts < high)
        result &= passed
    return result


def filter_by_assigned_rate(keep, assigned, unassigned):
    """Keep the cells with an assigned rate above the threshold, in all batches."""
    result = keep.copy()
    for batch in assigned.columns:
        counts = assigned[batch].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = counts / (counts + unassigned[batch].to_numpy())
        result &= (counts > 0) & (rate > par["min_assigned_rate"])
    return result


def filter_by_nuclear_area(keep, nuclear_area):
    return keep & (nuclear_area >= par["min_nuclear_area"])


def log_removed(name, before, after, wells):
    removed = pd.Series(before & ~after).groupby(wells).sum()
    logger.info(
        f"{name}: removed {int(removed.sum())} cells "
        f"({', '.join(f'{well}: {n}' for well, n in removed.items())})."
    )


def main():
    for arg in ["area", "assigned_counts"]:
        min_pct, max_pct = par[f"min_{arg}_percentile"], par[f"max_{arg}_percentile"]
        assert min_pct <= max_pct, (
            f"--min_{arg}_percentile ({min_pct}) must not be larger than "
            f"--max_{arg}_percentile ({max_pct})."
        )

    logger.info(f"Reading modality {par['modality']} from {par['input']}")
    adata = mu.read_h5ad(par["input"], mod=par["modality"])
    logger.info(f"Input data: {adata}")

    obs_columns = [par["obs_well"], par["obs_area"]]
    if par["min_nuclear_area"] is not None:
        obs_columns.append(par["obs_nuclear_area"])
    missing = [col for col in obs_columns if col not in adata.obs]
    assert not missing, f"Columns {missing} not found in .obs."

    wells = adata.obs[par["obs_well"]].astype(str).to_numpy()
    area = adata.obs[par["obs_area"]].to_numpy(dtype=float)
    assigned = assigned_counts_per_batch(adata)
    logger.info(f"Calculated assigned counts for batches {list(assigned.columns)}")

    keep = np.ones(adata.n_obs, dtype=bool)
    filters = [
        ("Area", lambda keep: filter_by_area(keep, wells, area)),
        (
            "Assigned counts",
            lambda keep: filter_by_assigned_counts(keep, wells, assigned),
        ),
    ]
    if par["min_assigned_rate"] > 0:
        unassigned = unassigned_counts_per_batch(adata, list(assigned.columns))
        filters.append(
            (
                "Assigned rate",
                lambda keep: filter_by_assigned_rate(keep, assigned, unassigned),
            )
        )
    else:
        filters.append(
            (
                "Assigned rate",
                lambda keep: keep & (assigned.to_numpy() > 0).all(axis=1),
            )
        )
    if par["min_nuclear_area"] is not None:
        nuclear_area = adata.obs[par["obs_nuclear_area"]].to_numpy(dtype=float)
        filters.append(
            ("Nuclear area", lambda keep: filter_by_nuclear_area(keep, nuclear_area))
        )

    for name, apply_filter in filters:
        filtered = apply_filter(keep)
        log_removed(name, keep, filtered, wells)
        keep = filtered
    logger.info(f"{int(keep.sum())} of {adata.n_obs} cells pass the filters.")

    adata.obs[par["obs_name_filter"]] = keep
    if par["do_subset"]:
        adata = adata[keep].copy()
        logger.info(f"Filtered data: {adata}")

    logger.info(f"Writing output to {par['output']}")
    write_h5ad_to_h5mu_with_compression(
        par["output"],
        par["input"],
        par["modality"],
        adata,
        par["output_compression"],
    )


if __name__ == "__main__":
    main()
