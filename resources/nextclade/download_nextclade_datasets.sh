#!/usr/bin/env bash
set -euo pipefail

DATASET_LIST="${1:-nextclade-datasets.csv}"
OUT_DIR="${2:-datasets}"

if ! command -v nextclade >/dev/null 2>&1; then
    echo "ERROR: nextclade not found in PATH" >&2
    exit 1
fi

if [[ ! -f "$DATASET_LIST" ]]; then
    echo "ERROR: dataset list not found: $DATASET_LIST" >&2
    exit 1
fi

mkdir -p "$OUT_DIR"

while IFS=$'\t' read -r name tag; do
    # Strip surrounding quotes and whitespace
    name="${name//\"/}"
    tag="${tag//\"/}"
    name="$(echo "$name" | xargs)"
    tag="$(echo "$tag" | xargs)"

    [[ "$name" == "dataset_path" ]] && continue
    [[ -z "$name" ]] && continue

    # nextstrain/flu/vic/pa -> nextstrain---flu---vic---pa
    dirname="${name//\//---}"
    target="${OUT_DIR}/${dirname}"

    if [[ "$tag" == "unknown" || -z "$tag" ]]; then
        echo "SKIP: $name — tag is '$tag'" >&2
        continue
    fi

    if [[ -d "$target" ]]; then
        echo "SKIP: $name — $target already exists" >&2
        continue
    fi

    echo "Downloading: $name (tag: $tag)"
    nextclade dataset get \
        --name "$name" \
        --tag "$tag" \
        --output-dir "$target"
done < "$DATASET_LIST"

echo "Done. Datasets in: $OUT_DIR"
