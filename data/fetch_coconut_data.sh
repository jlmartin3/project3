#!/usr/bin/env sh
set -eu

URL="https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_csv_lite-11-2026.zip"
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)

ARCHIVE_CSV="coconut_csv_lite-11-2026.csv"
ZIP_FILE="$SCRIPT_DIR/coconut_csv_lite-11-2026.zip"
CSV_FILE="$SCRIPT_DIR/$ARCHIVE_CSV"
OUT_FILE="$SCRIPT_DIR/coconut_smiles.csv"

# 1. Download archive
if command -v curl >/dev/null 2>&1; then
  curl -fL --retry 3 --retry-delay 2 -o "$ZIP_FILE" "$URL"
elif command -v wget >/dev/null 2>&1; then
  wget --tries=3 --waitretry=2 -O "$ZIP_FILE" "$URL"
else
  echo "Error: neither curl nor wget is installed." >&2
  exit 1
fi

# 2. Extract CSV
if ! command -v unzip >/dev/null 2>&1; then
  echo "Error: unzip is required to extract $ZIP_FILE." >&2
  exit 1
fi

unzip -tq "$ZIP_FILE" >/dev/null
unzip -o -d "$SCRIPT_DIR" "$ZIP_FILE" "$ARCHIVE_CSV"

if [ ! -f "$CSV_FILE" ]; then
  echo "Error: expected $CSV_FILE inside $ZIP_FILE, but did not find it." >&2
  exit 1
fi

# 3. Extract identifier and canonical_smiles columns
if command -v csvcut >/dev/null 2>&1; then
  csvcut -c identifier,canonical_smiles "$CSV_FILE" > "$OUT_FILE"
else
  awk -F',' '
  NR == 1 {
    for (i = 1; i <= NF; i++) {
      col = $i
      gsub(/^"|"$/, "", col)
      if (col == "identifier") id_col = i
      if (col == "canonical_smiles") smiles_col = i
    }
    if (!id_col || !smiles_col) {
      print "Error: missing required column(s)" > "/dev/stderr"
      exit 1
    }
    print "\"identifier\",\"canonical_smiles\""
    next
  }
  {
    v1 = $id_col
    v2 = $smiles_col
    gsub(/^"|"$/, "", v1)
    gsub(/^"|"$/, "", v2)
    gsub(/"/, "\"\"", v1)
    gsub(/"/, "\"\"", v2)
    printf "\"%s\",\"%s\"\n", v1, v2
  }
  ' "$CSV_FILE" > "$OUT_FILE"
fi

echo "Created $OUT_FILE from $CSV_FILE."
