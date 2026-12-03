#!/usr/bin/env bash
# Download the FASTQ files of a run of NODE (the National Omics Data Encyclopedia, https://www.biosino.org/node), given
# by its run accession (OER followed by digits).
#
#   node_fetch.sh [--retries N] ACCESSION
#
# The run and its files are found with the API of NODE's website: the public FASTQ files of the run (.fq or .fastq,
# gzipped or not), with their size and md5. A run with one FASTQ file is single-end; with two, paired-end, if their names
# differ only in a 1 and a 2 (e.g. x.R1.fq.gz and x.R2.fq.gz), the 1 being the first mate. The files are downloaded over
# HTTPS by aria2c in one connection (NODE's server does not serve parts of a file, so a download can be neither split
# nor resumed), retried from the start up to --retries times when it breaks or stalls (10 kB/s or less), then checked
# against their size and md5. A file of the right size but another md5 is downloaded again: if it has the same md5
# again, the file served by NODE is taken to differ from the md5 that NODE gives, and is kept with a warning (column
# downloaded_md5 of ACCESSION.node_files.tsv); otherwise the download is an error (exit 1). They are written to the current directory, gzipped (by pigz if they were not, as found
# from their content, not their name), as ACCESSION_1.fastq.gz and ACCESSION_2.fastq.gz, or ACCESSION.fastq.gz for a
# single-end run, with ACCESSION.node_files.tsv, the downloaded files and their original names. A run that cannot be
# downloaded (not found, not public, no FASTQ file, or files that cannot be paired) exits with 3. Needs curl, jq,
# aria2c, pigz, md5sum, nproc, od and stat.
set -euo pipefail

RETRIES=20
NODE_API="https://www.biosino.org/node/api"

usage() {
    sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit 2
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --retries) RETRIES="$2"; shift 2 ;;
        -h | --help) usage ;;
        -*) echo "node_fetch.sh: unknown option $1" >&2; usage ;;
        *) break ;;
    esac
done
[[ $# -eq 1 ]] || usage
ACCESSION="$1"

if ! [[ "$ACCESSION" =~ ^OER[0-9]+$ ]]; then
    echo "node_fetch.sh: '$ACCESSION' is not a NODE run accession (OER followed by digits)" >&2
    exit 2
fi
if ! [[ "$RETRIES" =~ ^[1-9][0-9]*$ ]]; then
    echo "node_fetch.sh: --retries must be a positive integer" >&2
    exit 2
fi

log() { echo "[node_fetch $(date +%T)] $*" >&2; }
cannot_download() {
    echo "node_fetch.sh: $ACCESSION cannot be downloaded${1:+: $1}" >&2
    exit 3
}
api() { curl -sS -L --fail --retry 5 --retry-all-errors --connect-timeout 30 --max-time 300 "$@"; }

# the run, by the accession given: NODE writes its accessions in a short and a long form (OER373782, OER00373782), and
# lists the files of a run only by the long one
run_json=$(api "${NODE_API}/app/run/findRunByNo/${ACCESSION}")
run_no=$(
    jq -r --arg accession "$ACCESSION" '
        if .code != 200 then error("\($accession): not found (\(.msg), code \(.code))")
        elif .data.visibleStatus != "Accessible" then error("\($accession): not accessible (\(.data.visibleStatus))")
        else .data.runNo end
    ' <<<"$run_json"
) || cannot_download

# its public FASTQ files, by name: name, data accession, size and md5, tab-separated
files_json=$(api -X POST -H 'Content-Type: application/json' \
    --data "{\"type\":\"run\",\"typeNo\":\"${run_no}\",\"pageNum\":1,\"pageSize\":1000}" \
    "${NODE_API}/app/browseDetail/getDataList")
listing=$(
    jq -r --arg accession "$ACCESSION" '
        if .code != 200 then error("\($accession): its files could not be listed (\(.msg), code \(.code))") else .data end
        | if (.list | length) != .total then error("\($accession): \(.list | length) of its \(.total) files listed") else .list end
        | [.[] | select(.name | test("\\.f(ast)?q(\\.gz)?$"; "i"))] as $fastqs
        | if ($fastqs | length) == 0 then
            error("\($accession): no FASTQ file (.fq or .fastq, gzipped or not; found: \([.[].name] | join(", ") | if . == "" then "none" else . end))")
          else . end
        | [$fastqs[] | select(.security != "Public")] as $closed
        | if ($closed | length) > 0 then
            error("\($accession): files not public (\([$closed[] | "\(.name): \(.security)"] | join(", ")))")
          else . end
        | $fastqs | sort_by(.name)[] | [.name, .datNo, (.fileSize | tostring), .md5] | @tsv
    ' <<<"$files_json"
) || cannot_download
mapfile -t files <<<"$listing"

# the mates: one file, single-end; two, paired-end if their names differ only in a 1 and a 2 (after the longest common
# prefix and suffix), the first by name being then the first mate
names=()
for file in "${files[@]}"; do
    IFS=$'\t' read -r name _ <<<"$file"
    names+=("$name")
done
if [[ ${#files[@]} -eq 1 ]]; then
    prefixes=("$ACCESSION")
elif [[ ${#files[@]} -eq 2 ]]; then
    first="${names[0]}"
    second="${names[1]}"
    prefix=0
    while ((prefix < ${#first} && prefix < ${#second})) && [[ "${first:prefix:1}" == "${second:prefix:1}" ]]; do
        prefix=$((prefix + 1))
    done
    suffix=0
    while ((suffix < ${#first} - prefix && suffix < ${#second} - prefix)) && [[ "${first:(-suffix - 1):1}" == "${second:(-suffix - 1):1}" ]]; do
        suffix=$((suffix + 1))
    done
    if [[ "${first:prefix:${#first} - prefix - suffix}" != 1 || "${second:prefix:${#second} - prefix - suffix}" != 2 ]]; then
        cannot_download "its two FASTQ files, $first and $second, are not named as the two mates of a paired-end run (names differing only in a 1 and a 2)"
    fi
    prefixes=("${ACCESSION}_1" "${ACCESSION}_2")
else
    cannot_download "${#files[@]} FASTQ files (${names[*]}), more than the two mates of a paired-end run"
fi

# download URL OUT: --always-resume=false, a download that cannot be resumed (the server does not serve parts of a file)
# starts again
download() {
    aria2c \
        --dir . \
        --out "$2" \
        --max-connection-per-server 1 \
        --split 1 \
        --continue=true \
        --always-resume=false \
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
        "$1"
}

printf 'file\tnode_name\tnode_data_accession\tnode_size\tnode_md5\tdownloaded_md5\tgzipped_here\n' >"${ACCESSION}.node_files.tsv"
for i in "${!files[@]}"; do
    IFS=$'\t' read -r name data_no size md5 <<<"${files[i]}"
    download="${prefixes[i]}.download"
    url="${NODE_API}/download/node/data/public/${data_no}"
    log "$ACCESSION ($run_no): $name ($data_no), $size bytes, from $url"
    download "$url" "$download"

    got_size=$(stat -c %s "$download")
    got_md5=$(md5sum "$download" | cut -d ' ' -f 1)
    if [[ "$got_size" != "$size" ]]; then
        echo "node_fetch.sh: $ACCESSION: $name has $got_size bytes and md5 $got_md5, expected $size bytes and md5 $md5" >&2
        rm -f "$download" "${download}.aria2"
        exit 1
    fi
    # the right size but another md5: a transfer that went wrong, or a file that differs from the md5 given by NODE.
    # Downloaded again: the same md5 twice is the file as NODE serves it
    if [[ "$got_md5" != "$md5" ]]; then
        log "$ACCESSION: $name has md5 $got_md5, expected $md5: downloading it again"
        download "$url" "${download}.again"
        again_md5=$(md5sum "${download}.again" | cut -d ' ' -f 1)
        rm -f "${download}.again" "${download}.again.aria2"
        if [[ "$again_md5" != "$got_md5" ]]; then
            echo "node_fetch.sh: $ACCESSION: $name has md5 $got_md5, then $again_md5 downloaded again, expected $md5" >&2
            rm -f "$download" "${download}.aria2"
            exit 1
        fi
        echo "node_fetch.sh: WARNING: $ACCESSION: $name has md5 $got_md5 in two downloads, but NODE gives $md5: kept" >&2
    fi

    # gzipped or not by its first bytes (the gzip magic number, 1f 8b), whatever its name says; otherwise a FASTQ
    # file starts with @, and is gzipped here
    output="${prefixes[i]}.fastq.gz"
    magic=$(od -A n -t x1 -N 2 "$download" | tr -d ' \n')
    if [[ "$magic" == 1f8b ]]; then
        mv "$download" "$output"
        gzipped=no
    elif [[ "$(head -c 1 "$download")" == @ ]]; then
        pigz --no-name --processes "$(nproc)" --stdout "$download" >"$output"
        rm "$download"
        gzipped=yes
    else
        cannot_download "$name is neither gzipped nor a FASTQ file (it starts with the bytes $magic)"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$output" "$name" "$data_no" "$size" "$md5" "$got_md5" "$gzipped" >>"${ACCESSION}.node_files.tsv"
    log "$ACCESSION: $name downloaded and checked (md5 $got_md5$([[ $got_md5 != "$md5" ]] && echo ", NODE gives $md5")), as $output$([[ $gzipped == yes ]] && echo ' (gzipped here)')"
done
