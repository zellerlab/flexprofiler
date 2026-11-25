#!/usr/bin/env bash
# Download the SRA file of a run (SRR, ERR or DRR accession) with parallel streams, for fasterq-dump.
#
#   sra_fetch.sh [--streams N] [--lite] [--retries N] ACCESSION
#
# The file is found with NCBI's locate API (the service prefetch uses), which gives its URLs, size and md5:
# - by default the full SRA file (the original quality scores), from the AWS Open Data bucket of the SRA
# - with --lite, the SRA lite file (the qualities replaced by Q30 for the reads that passed the instrument's filter, Q3
#   for the others: quality filtering and QC reports are not meaningful), from NCBI's own server
# Only the locations that do not need payment are used. The file is downloaded by aria2c in up to N parallel
# connections (--streams, at most 16, the limit of aria2c per server), in pieces of at least 1 MiB; a connection that
# breaks or stalls (10 kB/s or less) is retried, up to --retries times, resuming where it stopped. Its size and md5 are
# then checked against the API. It is written to ACCESSION.sra (or ACCESSION.sralite with --lite) in the current
# directory. Needs curl, jq, aria2c, md5sum and stat.
set -euo pipefail

STREAMS=8
LITE=false
RETRIES=20
LOCATE_API="https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"

usage() {
    sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit 2
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --streams) STREAMS="$2"; shift 2 ;;
        --lite) LITE=true; shift ;;
        --retries) RETRIES="$2"; shift 2 ;;
        -h | --help) usage ;;
        -*) echo "sra_fetch.sh: unknown option $1" >&2; usage ;;
        *) break ;;
    esac
done
[[ $# -eq 1 ]] || usage
ACCESSION="$1"

if ! [[ "$ACCESSION" =~ ^[SED]RR[0-9]+$ ]]; then
    echo "sra_fetch.sh: '$ACCESSION' is not a run accession (SRR, ERR or DRR followed by digits)" >&2
    exit 2
fi
if ! [[ "$STREAMS" =~ ^[1-9][0-9]*$ && "$RETRIES" =~ ^[1-9][0-9]*$ ]] || ((STREAMS > 16)); then
    echo "sra_fetch.sh: --streams must be an integer from 1 to 16 (the limit of aria2c per server), --retries a positive integer" >&2
    exit 2
fi

log() { echo "[sra_fetch $(date +%T)] $*" >&2; }

# the file of the run in the answer of the locate API: name, size, md5 and URL, tab-separated. A run that cannot be
# downloaded is an error of its own (exit 3), not retried as a failed transfer
locate_json=$(curl -sS -L --fail --retry 5 --retry-all-errors --connect-timeout 30 --max-time 300 \
    "${LOCATE_API}?acc=${ACCESSION}&accept-alternate-locations=yes")
if ! location=$(
    jq -r --arg accession "$ACCESSION" --arg lite "$LITE" '
        [.result[]
            | if .status != 200 then error("\($accession): \(.msg) (status \(.status))") else . end
            | .files[]? | select(.type == "sra")] as $files
        # the lite file is the one without the original qualities (noqual), whatever its name (.sralite or .lite)
        | [$files[] | select((.noqual == true) == ($lite == "true"))] as $wanted
        | if ($wanted | length) == 0 then
            error("\($accession): no \(if $lite == "true" then "SRA lite" else "full SRA" end) file (found: \([$files[].name] | join(", ") | if . == "" then "none" else . end))")
          else $wanted[0] end
        | . as $file
        # the free locations, the preferred service first: AWS for the full file, NCBI for the lite one
        | (if $lite == "true" then "ncbi" else "s3" end) as $preferred
        | [.locations[]? | select((.payRequired | not) and (.rehydrationRequired | not) and .link)]
        | sort_by(.service != $preferred)
        | if length == 0 then error("\($accession): \($file.name) has no location that is free to download") else . end
        | [$file.name, ($file.size | tostring), $file.md5, .[0].link] | @tsv
    ' <<<"$locate_json"
); then
    echo "sra_fetch.sh: $ACCESSION cannot be downloaded" >&2
    exit 3
fi
IFS=$'\t' read -r name size md5 url <<<"$location"
output="${ACCESSION}.$([[ "$LITE" == true ]] && echo sralite || echo sra)"
log "$ACCESSION: $name, $size bytes, from $url, in up to $STREAMS streams"

aria2c \
    --dir . \
    --out "$output" \
    --max-connection-per-server "$STREAMS" \
    --split "$STREAMS" \
    --min-split-size 1M \
    --continue=true \
    --max-tries "$RETRIES" \
    --retry-wait 10 \
    --connect-timeout 30 \
    --timeout 120 \
    --lowest-speed-limit 10K \
    --file-allocation none \
    --allow-overwrite=true \
    --auto-file-renaming=false \
    --console-log-level warn \
    --summary-interval 60 \
    --download-result full \
    "$url"

got_size=$(stat -c %s "$output")
got_md5=$(md5sum "$output" | cut -d ' ' -f 1)
if [[ "$got_size" != "$size" || "$got_md5" != "$md5" ]]; then
    echo "sra_fetch.sh: $ACCESSION: $output has $got_size bytes and md5 $got_md5, expected $size bytes and md5 $md5" >&2
    rm -f "$output" "${output}.aria2"
    exit 1
fi
log "$ACCESSION: $output downloaded and checked (md5 $md5)"
