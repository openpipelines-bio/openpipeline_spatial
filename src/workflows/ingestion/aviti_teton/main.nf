workflow run_wf {
  take:
    input_ch

  main:
    output_ch = input_ch
      | cells2stats_analyze.run(
        fromState: { id, state -> [
          "run_directory": state.input,
          "panel": state.panel,
          "run_manifest": state.run_manifest,
          "tca_manifest": state.tca_manifest,
          "segmentation": state.segmentation,
          "projection_dir": state.projection_dir,
          "cellpose_models_directory": state.cellpose_models_directory,
          "batch": state.batch,
          "well": state.well,
          "tile": state.tile,
          "filter_mask": state.filter_mask,
          "error_on_missing": state.error_on_missing,
          "no_error_on_invalid": state.no_error_on_invalid,
          "skip_cellprofiler": state.skip_cellprofiler,
          "max_unassigned": state.max_unassigned,
          "process_imaging_targets": state.process_imaging_targets,
          "disable_per_batch_background": state.disable_per_batch_background,
          "enable_illumination_correction": state.enable_illumination_correction,
          "disable_illumination_correction": state.disable_illumination_correction,
          "process_segmentation": state.process_segmentation,
          "cell_segmentation_model": state.cell_segmentation_model,
          "nuclear_segmentation_model": state.nuclear_segmentation_model,
          "cell_boundary_target": state.cell_boundary_target,
          "nuclear_target": state.nuclear_target,
          "supplementary_cell_boundary_target": state.supplementary_cell_boundary_target,
          "use_corrected_projections_for_segmentation": state.use_corrected_projections_for_segmentation,
          "use_cellpose_normalization": state.use_cellpose_normalization,
          "cell_diameter": state.cell_diameter,
          "output": state.output_cells2stats,
          "qc_report": state.output_qc_report,
        ]},
        // The QC report is optional: when it was not produced, explicitly set it to null so that
        // the filename template from the input state is not published (setState drops null values).
        toState: { id, output, state -> state + [
          "output_cells2stats": output.output,
          "output_qc_report": output.qc_report,
        ]}
      )
      | from_cells2stats_to_h5mu.run(
        fromState: { id, state -> [
          "input": state.output_cells2stats,
          "modality": "rna",
          "obsm_coordinates": state.obsm_coordinates,
          "layer_nuclear_counts": state.layer_nuclear_counts,
          "obsm_cell_paint": state.obsm_cell_paint,
          "obsm_cell_paint_nuclear": state.obsm_cell_paint_nuclear,
          "obsm_cell_paint_cytoplasmic": state.obsm_cell_paint_cytoplasmic,
          "obsm_cell_paint_threshold_metrics": state.obsm_cell_paint_threshold_metrics,
          "obsm_background": state.obsm_background,
          "obsm_cell_profiler": state.obsm_cell_profiler,
          "obsm_unassigned_targets": state.obsm_unassigned_targets,
          "output_compression": state.output_compression,
          "output": state.output_h5mu,
        ]},
        toState: ["output_h5mu": "output"]
      )
      | setState(["output_cells2stats", "output_qc_report", "output_h5mu"])

  emit:
    output_ch
}
