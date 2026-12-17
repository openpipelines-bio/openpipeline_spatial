#!/bin/bash

## VIASH START
meta_executable="target/executable/cells2stats/cells2stats_analyze/cells2stats_analyze"
meta_resources_dir="resources_test/aviti"
meta_temp_dir="/tmp"
## VIASH END

set -eo pipefail

#############################################
# Helper functions
#############################################

log() {
  echo "$(date '+%Y-%m-%d %H:%M:%S') [TEST] $*"
}

log_error() {
  echo "$(date '+%Y-%m-%d %H:%M:%S') [ERROR] $*" >&2
}

check_file_exists() {
  [[ -f "$1" ]] || { log_error "$2 does not exist: $1"; exit 1; }
  log "Found $2: $1"
}

check_dir_exists() {
  [[ -d "$1" ]] || { log_error "$2 does not exist: $1"; exit 1; }
  log "Found $2: $1"
}

check_file_not_exists() {
  [[ ! -f "$1" ]] || { log_error "$2 exists but should not: $1"; exit 1; }
  log "Confirmed $2 does not exist: $1"
}

check_dir_not_exists() {
  [[ ! -d "$1" ]] || { log_error "$2 exists but should not: $1"; exit 1; }
  log "Confirmed $2 does not exist: $1"
}

check_file_contains() {
  grep -q "$2" "$1" || { log_error "$3 does not contain '$2': $1"; exit 1; }
  log "$3 contains '$2': $1"
}

# Uses the python interpreter that cells2stats ships with, which includes pyarrow
check_parquet_num_rows() {
  local n_rows
  n_rows=$("$C2S_PYTHON" -c 'import sys, pyarrow.parquet as pq; print(pq.read_metadata(sys.argv[1]).num_rows)' "$1")
  [[ "$n_rows" -gt 0 ]] || { log_error "$2 has no rows: $1"; exit 1; }
  log "$2 has $n_rows rows: $1"
}

# Exits with 0 when one of the columns of the parquet file starts with the prefix
parquet_has_column_prefix() {
  "$C2S_PYTHON" -c 'import sys, pyarrow.parquet as pq; sys.exit(0 if any(c.startswith(sys.argv[2]) for c in pq.read_schema(sys.argv[1]).names) else 1)' "$1" "$2"
}

#############################################
# Tests
#############################################

run_directory="$meta_resources_dir/cells2stats_run_tiny"
tile="L1R01C01S1"

log "Starting tests for $meta_name"

# --- Test Case 1: Basic functionality ---
log "Starting TEST 1: Analyze a single tile with QC report and logs"

out1="$meta_temp_dir/test1"
"$meta_executable" \
  --run_directory "$run_directory" \
  --output "$out1/output" \
  --qc_report "$out1/qc_report.html" \
  --logs "$out1/logs" \
  --tile "$tile" \
  ${meta_cpus:+---cpus "$meta_cpus"}

log "Validating TEST 1 outputs..."
check_dir_exists "$out1/output" "output directory"
check_file_exists "$out1/output/RawCellStats.parquet" "raw cell statistics (parquet)"
check_file_exists "$out1/output/RawCellStats.csv" "raw cell statistics (csv)"
check_file_exists "$out1/output/AverageNormWellStats.csv" "average normalized well statistics"
check_file_exists "$out1/output/RunStats.json" "run statistics"
check_file_exists "$out1/output/Panel.json" "panel"
check_dir_exists "$out1/output/SpatialData" "SpatialData directory"
check_dir_exists "$out1/output/Wells" "wells directory"
check_dir_exists "$out1/output/CellSegmentation" "cell segmentation directory"
check_parquet_num_rows "$out1/output/RawCellStats.parquet" "raw cell statistics"
check_file_contains "$out1/output/RunStats.json" '"AnalysisVersion": "2.0.0' "run statistics"
parquet_has_column_prefix "$out1/output/RawCellStats.parquet" "AreaShape" || {
  log_error "Expected CellProfiler morphology (AreaShape) columns in the raw cell statistics"; exit 1;
}
check_file_exists "$out1/qc_report.html" "QC report"
check_file_contains "$out1/qc_report.html" "<html" "QC report"
check_file_not_exists "$out1/output/qc_report.html" "QC report in output directory"
check_dir_exists "$out1/logs" "logs directory"
check_dir_not_exists "$out1/output/Logs" "logs in output directory"

log "TEST 1 completed successfully"

# --- Test Case 2: Optional parameters ---
log "Starting TEST 2: Filters, custom panel and run manifest, skip CellProfiler and QC report"

out2="$meta_temp_dir/test2"
"$meta_executable" \
  --run_directory "$run_directory" \
  --output "$out2/output" \
  --tile "$tile" \
  --well "A2" \
  --batch "B01" \
  --batch "B05" \
  --panel "$run_directory/Panel.json" \
  --run_manifest "$run_directory/RunManifest.json" \
  --skip_cellprofiler \
  --max_unassigned 10 \
  --log_level warning \
  ${meta_cpus:+---cpus "$meta_cpus"}

log "Validating TEST 2 outputs..."
check_file_exists "$out2/output/RawCellStats.parquet" "raw cell statistics (parquet)"
check_parquet_num_rows "$out2/output/RawCellStats.parquet" "raw cell statistics"
check_file_not_exists "$out2/output/qc_report.html" "QC report (not requested)"
check_dir_exists "$out2/output/Logs" "logs in output directory"
if parquet_has_column_prefix "$out2/output/RawCellStats.parquet" "AreaShape"; then
  log_error "Expected no CellProfiler morphology columns with --skip_cellprofiler"; exit 1
fi

log "TEST 2 completed successfully"

# --- Test Case 3: Error handling ---
log "Starting TEST 3: --segmentation cannot be combined with --process_segmentation"

if "$meta_executable" \
  --run_directory "$run_directory" \
  --output "$meta_temp_dir/test3" \
  --segmentation "$run_directory/CellSegmentation" \
  --process_segmentation > /dev/null 2>&1; then
  log_error "Component should have failed when combining --segmentation and --process_segmentation"
  exit 1
fi

log "TEST 3 completed successfully"

log "All tests completed successfully"
