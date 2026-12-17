#!/bin/bash

## VIASH START
par_run_directory='resources_test/aviti/cells2stats_run_tiny'
par_output='cells2stats_output'
par_qc_report='qc_report.html'
par_tile='L1R01C01S1'
## VIASH END

set -eo pipefail

unset_if_false=(
  par_error_on_missing
  par_no_error_on_invalid
  par_skip_cellprofiler
  par_process_imaging_targets
  par_disable_per_batch_background
  par_enable_illumination_correction
  par_disable_illumination_correction
  par_process_segmentation
  par_use_corrected_projections_for_segmentation
  par_use_cellpose_normalization
  par_generate_specialized_targeted_bams
)

for par in "${unset_if_false[@]}"; do
  test_val="${!par}"
  [[ "$test_val" == "false" ]] && unset "$par"
done

# With --process-segmentation and --process-imaging-targets, cells2stats uses
# --segmentation and --projection-dir as write destinations instead of inputs.
if [[ -n "$par_process_segmentation" && -n "$par_segmentation" ]]; then
  echo "ERROR: --segmentation cannot be combined with --process_segmentation." >&2
  exit 1
fi
if [[ -n "$par_process_imaging_targets" && -n "$par_projection_dir" ]]; then
  echo "ERROR: --projection_dir cannot be combined with --process_imaging_targets." >&2
  exit 1
fi

# Arguments with multiple values
IFS=";" read -ra tiles <<< "$par_tile"
IFS=";" read -ra spatialdata_metadata_files <<< "$par_spatialdata_metadata_file"

args=(
  ${par_log_level:+--log-level "$par_log_level"}
  ${meta_cpus:+--num-threads "$meta_cpus"}
  --output "$par_output"
  ${par_panel:+--panel "$par_panel"}
  ${par_run_manifest:+--run-manifest "$par_run_manifest"}
  ${par_tca_manifest:+--tca-manifest "$par_tca_manifest"}
  ${par_segmentation:+--segmentation "$par_segmentation"}
  ${par_projection_dir:+--projection-dir "$par_projection_dir"}
  ${par_cellpose_models_directory:+--cellpose-models-directory "$par_cellpose_models_directory"}
  ${par_batch:+--batch "${par_batch//;/,}"}
  ${par_well:+--well "${par_well//;/,}"}
  ${par_filter_mask:+--filter-mask "$par_filter_mask"}
  ${par_error_on_missing:+--error-on-missing}
  ${par_no_error_on_invalid:+--no-error-on-invalid}
  ${par_skip_cellprofiler:+--skip-cellprofiler}
  ${par_max_unassigned:+--max-unassigned "$par_max_unassigned"}
  ${par_process_imaging_targets:+--process-imaging-targets}
  ${par_disable_per_batch_background:+--disable-per-batch-background}
  ${par_enable_illumination_correction:+--enable-illumination-correction}
  ${par_disable_illumination_correction:+--disable-illumination-correction}
  ${par_process_segmentation:+--process-segmentation}
  ${par_cell_segmentation_model:+--cell-segmentation-model "$par_cell_segmentation_model"}
  ${par_nuclear_segmentation_model:+--nuclear-segmentation-model "$par_nuclear_segmentation_model"}
  ${par_cell_boundary_target:+--cell-boundary-target "$par_cell_boundary_target"}
  ${par_nuclear_target:+--nuclear-target "$par_nuclear_target"}
  ${par_supplementary_cell_boundary_target:+--supplementary-cell-boundary-target "$par_supplementary_cell_boundary_target"}
  ${par_use_corrected_projections_for_segmentation:+--use-corrected-projections-for-segmentation}
  ${par_use_cellpose_normalization:+--use-cellpose-normalization}
  ${par_cell_diameter:+--cell-diameter "$par_cell_diameter"}
  ${par_generate_specialized_targeted_bams:+--generate-specialized-targeted-bams}
  ${par_specialized_targeted_min_query_length:+--specialized-targeted-min-query-length "$par_specialized_targeted_min_query_length"}
  ${par_target_mismatch_threshold:+--target-mismatch-threshold "$par_target_mismatch_threshold"}
)

# Only generate the QC report when it was requested
if [[ -z "$par_qc_report" ]]; then
  args+=( --skip-qc-report )
fi

for tile in "${tiles[@]}"; do
  args+=( --tile "$tile" )
done

for metadata_file in "${spatialdata_metadata_files[@]}"; do
  args+=( --spatialdata-metadata-file "$metadata_file" )
done

echo "> Running cells2stats analyze with arguments: ${args[*]} ${par_run_directory%/}"
cells2stats analyze "${args[@]}" "${par_run_directory%/}"

if [[ -n "$par_qc_report" ]]; then
  echo "> Moving QC report to $par_qc_report"
  mkdir -p "$(dirname "$par_qc_report")"
  mv "$par_output/qc_report.html" "$par_qc_report"
fi

if [[ -n "$par_logs" && -d "$par_output/Logs" ]]; then
  echo "> Moving logs to $par_logs"
  mkdir -p "$par_logs"
  mv "$par_output/Logs/"* "$par_logs/"
  rmdir "$par_output/Logs"
fi
