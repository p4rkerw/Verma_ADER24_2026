ADER_DATA_PATH="$1"
# If ADER_DATA_PATH is a Windows path, map it to the WSL mount.
case "$ADER_DATA_PATH" in
  C:*|c:*) ADER_DATA_PATH="/mnt/c${ADER_DATA_PATH#?:}" ;;
esac
ADER_DATA_PATH="${ADER_DATA_PATH//\\//}"

for S in F031 F081 M061 M112; do
  OUT="$ADER_DATA_PATH/proseg_output/$S"
  if [[ -f "$OUT/expected-counts.csv.gz" ]]; then
    echo "[$S] already run — skipping"
    continue
  fi
  mkdir -p "$OUT"
  echo "[$S] running Proseg..."
  (cd "$OUT" && proseg --xenium \
      "$ADER_DATA_PATH/proseg_input/$S/transcripts.parquet" \
      --output-counts              expected-counts.mtx.gz \
      --output-cell-metadata       cell-metadata.csv.gz \
      --output-transcript-metadata transcript-metadata.csv.gz \
      --output-cell-polygons       cell-polygons.geojson.gz \
      --ncomponents 25)
done