#!/bin/bash

# Create a tiny AVITI cytoprofiling run directory that can be used as input for
# cells2stats. The data is a subset of a public Element Biosciences
# cytoprofiling dataset (s3://element-public-data/cytoprofiling/).
# Only a single tile is kept.

set -eo pipefail

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

SRC="s3://element-public-data/cytoprofiling/20250820_AV222902_WHTF-1078_20251112T053054Z"
DIR="$REPO_ROOT/resources_test/aviti"
ID="cells2stats_run_tiny"
OUT="$DIR/$ID"
WELL="A2"
TILE="L1R01C01S1"

# create tempdir
MY_TEMP="${VIASH_TEMP:-/tmp}"
TMPDIR=$(mktemp -d "$MY_TEMP/$ID-XXXXXX")
function clean_up {
  [[ -d "$TMPDIR" ]] && rm -r "$TMPDIR"
}
trap clean_up EXIT

s3_cp() {
  aws s3 cp --no-sign-request --only-show-errors "$@"
}

rm -rf "$OUT"
mkdir -p "$OUT"

echo "> Downloading run metadata"
for f in Panel.json RunManifest.csv RunManifest.json RunParameters.json \
  TargetCellAssignmentManifest.csv TargetCellAssignmentManifest.json; do
  s3_cp "$SRC/$f" "$OUT/$f"
done

echo "> Downloading per-tile files for tile $TILE (well $WELL)"
# Location, filter and cell transform files per batch
for sub in Location Filter CellXform; do
  s3_cp --recursive "$SRC/BaseCalling/$sub/" "$OUT/BaseCalling/$sub/" \
    --exclude "*" --include "*/${TILE}*"
done
# Projection images and segmentation masks of the well
for sub in Projection CellSegmentation; do
  s3_cp --recursive "$SRC/$sub/Well$WELL/" "$OUT/$sub/Well$WELL/" \
    --exclude "*" --include "*${TILE}*"
done

echo "> Downloading and subsetting base calls"
mkdir -p "$OUT/BaseCalling/BaseCalls"
zips=$(aws s3 ls --no-sign-request "$SRC/BaseCalling/BaseCalls/" | awk '{print $4}' | grep '\.zip$')
for zip in $zips; do
  s3_cp "$SRC/BaseCalling/BaseCalls/$zip" "$TMPDIR/$zip"
  # Repack with Info-ZIP (stored, no directory entries) to keep the same layout
  # as the original archives: cells2stats can not read archives written by
  # e.g. Python's zipfile module.
  mkdir "$TMPDIR/unzipped"
  unzip -q "$TMPDIR/$zip" "${TILE}*" -d "$TMPDIR/unzipped"
  (cd "$TMPDIR/unzipped" && find . -type f | sort | zip -q -0 -D "$OUT/BaseCalling/BaseCalls/$zip" -@)
  rm -r "$TMPDIR/$zip" "$TMPDIR/unzipped"
done

echo "> Tiny AVITI run directory created at $OUT"
du -sh "$OUT"

# Run cells2stats on the tiny run directory and keep the files that are needed
# to convert the output to H5MU (convert/from_cells2stats_to_h5mu)
OUTPUT_ID="cells2stats_output_tiny"
OUTPUT_OUT="$DIR/$OUTPUT_ID"

echo "> Running cells2stats analyze on $OUT"
# Use the JSON target cell assignment manifest: unlike the CSV manifest, which
# cells2stats uses by default, it contains the ControlType of the guides
viash run "$REPO_ROOT/src/cells2stats/cells2stats_analyze/config.vsh.yaml" -- \
  --run_directory "$OUT" \
  --tca_manifest "$OUT/TargetCellAssignmentManifest.json" \
  --output "$TMPDIR/cells2stats_output" \
  --tile "$TILE"

rm -rf "$OUTPUT_OUT"
mkdir -p "$OUTPUT_OUT"
cp "$TMPDIR/cells2stats_output/RawCellStats.parquet" "$TMPDIR/cells2stats_output/Panel.json" "$OUTPUT_OUT/"
echo "> Tiny cells2stats output created at $OUTPUT_OUT"

for id in "$ID" "$OUTPUT_ID"; do
  aws s3 sync \
    --profile di \
    "$DIR/$id" \
    "s3://openpipelines-bio/openpipeline_spatial/resources_test/aviti/$id" \
    --delete \
    --dryrun
done
