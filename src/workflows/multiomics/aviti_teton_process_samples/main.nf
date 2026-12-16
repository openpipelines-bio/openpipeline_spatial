workflow run_wf {
  take:
    input_ch

  main:
    output_ch = input_ch
      // Per sample: remove the cells that do not pass the cytoprofiling filters.
      | filter_teton_cytoprofiling.run(
        fromState: { id, state -> [
          "input": state.input,
          "modality": "rna",
          "layer": state.rna_layer,
          "obsm_unassigned": state.obsm_unassigned,
          "obs_name_filter": state.obs_name_filter,
          "min_area_percentile": state.min_area_percentile,
          "max_area_percentile": state.max_area_percentile,
          "min_assigned_counts_percentile": state.min_assigned_counts_percentile,
          "max_assigned_counts_percentile": state.max_assigned_counts_percentile,
          "min_assigned_rate": state.min_assigned_rate,
          "min_nuclear_area": state.min_nuclear_area,
          "do_subset": true,
        ]},
        toState: ["filtered": "output"]
      )
      // All samples are processed together into a single event with ID 'merged'.
      // The output is joined with the state of one of the samples. Viash removes _meta
      // from the output of a step, so _meta.join_id is added to the state beforehand,
      // allowing the output of this workflow to be joined with its input as well.
      | map { id, state ->
        [id, state + ["_meta": ["join_id": id]]]
      }
      | spatial_process_samples.run(
        fromState: { id, state -> [
          "id": id,
          "input": state.filtered,
          "rna_layer": state.rna_layer,
          "add_id_to_obs": state.add_id_to_obs,
          "add_id_obs_output": state.add_id_obs_output,
          "add_id_make_observation_keys_unique": state.add_id_make_observation_keys_unique,
          "rna_min_counts": state.rna_min_counts,
          "rna_max_counts": state.rna_max_counts,
          "rna_min_genes_per_cell": state.rna_min_genes_per_cell,
          "rna_max_genes_per_cell": state.rna_max_genes_per_cell,
          "rna_min_cells_per_gene": state.rna_min_cells_per_gene,
          "highly_variable_features_var_output": state.highly_variable_features_var_output,
          "highly_variable_features_obs_batch_key": state.highly_variable_features_obs_batch_key,
          "var_qc_metrics": state.var_qc_metrics,
          "top_n_vars": state.top_n_vars,
          "pca_overwrite": state.pca_overwrite,
          "rna_enable_scaling": state.rna_enable_scaling,
          "rna_scaling_output_layer": state.rna_scaling_output_layer,
          "rna_scaling_pca_obsm_output": state.rna_scaling_pca_obsm_output,
          "rna_scaling_pca_loadings_varm_output": state.rna_scaling_pca_loadings_varm_output,
          "rna_scaling_pca_variance_uns_output": state.rna_scaling_pca_variance_uns_output,
          "rna_scaling_umap_obsm_output": state.rna_scaling_umap_obsm_output,
          "rna_scaling_max_value": state.rna_scaling_max_value,
          "rna_scaling_zero_center": state.rna_scaling_zero_center,
          "device_type": state.device_type,
          "managed_memory": state.managed_memory,
          "output": state.output,
        ]},
        toState: ["output": "output"]
      )
      | setState(["_meta", "output"])

  emit:
    output_ch
}
