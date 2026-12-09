workflow run_wf {
  take:
    input_ch

  main:
    output_ch = input_ch

    | map { id, state ->
      [id, state + [workflow_output: state.output]]
    }

    // Compute the BANKSY matrix and its PCA embedding
    | banksy.run(
      fromState: [
        "input": "input",
        "modality": "modality",
        "layer": "layer",
        "input_obsm_spatial_coords": "input_obsm_spatial_coords",
        "var_input": "var_input",
        "k_geom": "k_geom",
        "nbr_weight_decay": "nbr_weight_decay",
        "max_m": "max_m",
        "lambda_param": "lambda_param",
        "pca_dims": "pca_dims",
        "random_state": "random_state",
        "output_obsm_embedding": "output_obsm_embedding"
      ],
      toState: ["input": "output"]
    )

    // Neighbour search, Leiden clustering and UMAP on the BANKSY embedding
    | neighbors_leiden_umap.run(
      fromState: { id, state -> [
        "input": state.input,
        "modality": state.modality,
        "obsm_input": state.output_obsm_embedding,
        "output": state.workflow_output,
        "uns_neighbors": state.uns_neighbors,
        "obsp_neighbor_distances": state.obsp_neighbor_distances,
        "obsp_neighbor_connectivities": state.obsp_neighbor_connectivities,
        "leiden_resolution": state.leiden_resolution,
        "obs_cluster": state.obs_cluster,
        "obsm_umap": state.obsm_umap
      ]},
      toState: ["output": "output"]
    )

    | setState(["output": "output"])

  emit:
    output_ch
}
