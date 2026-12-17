import mudata as mu
import numpy as np
import squidpy as sq
from statsmodels.stats.multitest import multipletests

## VIASH START
par = {
    "input": "resources_test/xenium/xenium_tiny_qc_graph.h5mu",
    "output": "output.h5mu",
    "modality": "rna",
    "mode": "moran",
    "input_genes": None,
    "attr": "X",
    "n_perms": 100,
    "layer": None,
    "use_raw": False,
    "obsp_neighborhood_graph": "spatial_connectivities",
    "use_all_genes": False,
}
## VIASH END

# Multiple-testing correction applied to the p-values, squidpy's default.
CORR_METHOD = "fdr_bh"


def handle_constant_features(df, stat):
    """Report constant features as NaN and correct the p-values of the others.

    Features that have the same value in every cell get a NaN score, but
    squidpy still gives them permutation p-values at the minimum,
    1 / (n_perms + 1), and their NaN analytical p-values would make every
    corrected p-value NaN. Their rows are set to NaN in every column, and the
    multiple-testing correction runs over the other features only.
    """
    constant = df[stat].isna().to_numpy()
    if constant.all():
        raise ValueError(
            f"All {len(df)} selected features have the same value in every cell, "
            "so their spatial autocorrelation is undefined."
        )
    if constant.any():
        print(
            f"Warning: {constant.sum()} of the {len(df)} selected features have the "
            "same value in every cell. Their spatial autocorrelation is undefined, "
            "so they are left out of the multiple-testing correction and reported "
            "with NaN in every column.",
            flush=True,
        )
        df.loc[constant, :] = np.nan

    for pval_column in [column for column in df.columns if "pval" in column]:
        corrected = np.full(len(df), np.nan)
        corrected[~constant] = multipletests(
            df.loc[~constant, pval_column], alpha=0.05, method=CORR_METHOD
        )[1]
        df[f"{pval_column}_{CORR_METHOD}"] = corrected
    return df


def main():
    print("Reading input MuData...", flush=True)
    mdata = mu.read_h5mu(par["input"])
    adata = mdata.mod[par["modality"]]

    # Check for connectivity key
    if par["obsp_neighborhood_graph"] not in adata.obsp:
        raise ValueError(
            f"Connectivity key '{par['obsp_neighborhood_graph']}' not found in .obsp of modality '{par['modality']}'."
        )

    genes = par["input_genes"]
    if genes and len(genes) == 0:
        genes = None

    if genes is None and par["use_all_genes"] and par["attr"] == "X":
        genes = list(adata.var_names)

    # Handle layer
    layer = par["layer"]
    if layer == "None":
        layer = None

    print(f"Calculating spatial autocorrelation ({par['mode']})...", flush=True)

    # Run Squidpy spatial_autocorr
    # Note: sq.gr.spatial_autocorr modifies adata in-place, adding results to .uns
    # The p-values are corrected afterwards, in handle_constant_features.
    sq.gr.spatial_autocorr(
        adata,
        connectivity_key=par["obsp_neighborhood_graph"],
        genes=genes,
        mode=par["mode"],
        attr=par["attr"],
        n_perms=par["n_perms"],
        corr_method=None,
        layer=layer,
        use_raw=par["use_raw"],
    )

    result_key = f"{par['mode']}I" if par["mode"] == "moran" else f"{par['mode']}C"

    if result_key in adata.uns:
        sort_col = "I" if par["mode"] == "moran" else "C"
        adata.uns[result_key] = handle_constant_features(
            adata.uns[result_key], sort_col
        )
        # Log top spatially variable genes
        df = adata.uns[result_key]
        if not df.empty:
            print("Top spatially variable genes:", flush=True)
            print(df.sort_values(by=sort_col, ascending=False).head(), flush=True)
    else:
        print(
            f"Warning: Expected key '{result_key}' not found in .uns after calculation.",
            flush=True,
        )

    print("Writing output...", flush=True)
    mdata.write_h5mu(par["output"])
    print("Done!", flush=True)


if __name__ == "__main__":
    main()
