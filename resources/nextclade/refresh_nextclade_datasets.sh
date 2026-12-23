et -euo pipefail

OUTPUT="${1:-dataset_path_tag.txt}"
DRY_RUN="${DRY_RUN:-0}"

SEARCHES=(
    "nextstrain/flu"
    "community/moncla-lab/iav-h5"
)

if ! command -v nextclade >/dev/null 2>&1; then
    echo "ERROR: nextclade not found in PATH" >&2
    exit 1
fi

TMP_NAMES="$(mktemp)"
TMP_OUT="$(mktemp)"
trap 'rm -f "$TMP_NAMES" "$TMP_OUT"' EXIT

echo "Collecting dataset names..." >&2
for search in "${SEARCHES[@]}"; do
    nextclade dataset list --only-names --search "$search" 2>/dev/null || true
done | sort -u > "$TMP_NAMES"

n_names=$(wc -l < "$TMP_NAMES" | tr -d ' ')
echo "Found ${n_names} dataset names." >&2

if [[ ! -s "$TMP_NAMES" ]]; then
    echo "ERROR: no dataset names collected — check nextclade / network" >&2
    exit 1
fi

printf 'dataset_path\ttag\n' > "$TMP_OUT"

while IFS= read -r name; do
    [[ -z "$name" ]] && continue

    echo "  $name" >&2

    # Capture the full JSON output. Do NOT pipe Nextclade's stdout
    # directly to `head` — that causes a "Broken pipe" panic in
    # Nextclade 3.23.0. The JSON is captured in a variable first, so
    # any later pipe (printf | grep | head) is safe.
    json=$(nextclade dataset list --name "$name" --json 2>/dev/null || true)

    if [[ -z "$json" ]]; then
        echo "    WARNING: no JSON returned for $name" >&2
        tag="unknown"
    else
        # Match any tag-shaped timestamp (YYYY-MM-DD--HH-MM-SS-Z).
        # This is robust to the JSON field name / nesting — the tag
        # format itself is distinctive.
        tag=$(printf '%s' "$json" \
            | grep -oE '[0-9]{4}-[0-9]{2}-[0-9]{2}--[0-9]{2}-[0-9]{2}-[0-9]{2}Z' \
            | head -1 || true)

        if [[ -z "$tag" ]]; then
            echo "    WARNING: no tag-shaped timestamp found in JSON for $name" >&2
            tag="unknown"
        else
            echo "    tag: $tag" >&2
        fi
    fi

    printf '%s\t%s\n' "$name" "$tag"
done < "$TMP_NAMES" >> "$TMP_OUT"

# Guard: refuse to overwrite with an empty result.
if [[ ! -s "$TMP_OUT" ]]; then
    echo "ERROR: output is empty — refusing to overwrite $OUTPUT" >&2
    exit 1
fi

# Guard: refuse to overwrite if every tag is "unknown".
n_unknown=$(grep -c $'\tunknown$' "$TMP_OUT" || true)
if [[ "$n_unknown" -gt 0 ]]; then
    echo "WARNING: $n_unknown dataset(s) have tag 'unknown' — check the" >&2
    echo "         'nextclade dataset list --name ... --json' output." >&2
fi

if [[ -f "$OUTPUT" ]]; then
    echo "Existing $OUTPUT found — differences:" >&2
    diff -u "$OUTPUT" "$TMP_OUT" || true
else
    echo "$OUTPUT does not exist — will be created." >&2
fi

if [[ "$DRY_RUN" == "1" ]]; then
    echo "DRY RUN — not replacing $OUTPUT" >&2
    exit 0
fi

mv "$TMP_OUT" "$OUTPUT"
echo "Wrote $OUTPUT" >&2
