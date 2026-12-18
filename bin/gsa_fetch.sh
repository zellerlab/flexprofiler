#!/usr/bin/env bash
# Download the FASTQ files of a run of the GSA (the Genome Sequence Archive, https://ngdc.cncb.ac.cn/gsa), given by its
# run accession (CRR followed by digits).
#
#   gsa_fetch.sh [--streams N] [--retries N] ACCESSION
#
# The project (CRA) of the run is found with the search of the GSA's website, and the files of the run, with their md5, in
# the md5sum.txt of the project on the download server. A run with one FASTQ file is single-end; with two, paired-end,
# named as the GSA does (ACCESSION_f1 and ACCESSION_r2, or _r1 and _r2, or _1 and _2). The files are downloaded over HTTPS
# by aria2c in up to N parallel connections (--streams, at most 16, the limit of aria2c per server), in pieces of at
# least 1 MiB; a connection that breaks or stalls (1 kB/s or less) is retried, up to --retries times, resuming where it
# stopped. Their md5 is then checked. They are written to the current directory as ACCESSION_1.fastq.gz and
# ACCESSION_2.fastq.gz, or ACCESSION.fastq.gz for a single-end run, with ACCESSION.gsa_files.tsv, the downloaded files and
# their original names. A run that cannot be downloaded (not found, not public, not gzipped FASTQ files, e.g. BAM, or files
# that cannot be paired) exits with 3. Needs curl, aria2c, md5sum, od and stat.
set -euo pipefail

STREAMS=8
RETRIES=20
GSA_SEARCH="https://ngdc.cncb.ac.cn/gsa/search"
GSA_DOWNLOAD="https://download.cncb.ac.cn"
# the directories of the projects on the download server (gsa, gsa2, gsa3, ...): a project is in one of them, not known
# beforehand
GSA_DIRECTORIES=(gsa gsa{2..20})

usage() {
    sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//' >&2
    exit 2
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --streams) STREAMS="$2"; shift 2 ;;
        --retries) RETRIES="$2"; shift 2 ;;
        -h | --help) usage ;;
        -*) echo "gsa_fetch.sh: unknown option $1" >&2; usage ;;
        *) break ;;
    esac
done
[[ $# -eq 1 ]] || usage
ACCESSION="$1"

if ! [[ "$ACCESSION" =~ ^CRR[0-9]+$ ]]; then
    echo "gsa_fetch.sh: '$ACCESSION' is not a GSA run accession (CRR followed by digits)" >&2
    exit 2
fi
if ! [[ "$STREAMS" =~ ^[1-9][0-9]*$ && "$RETRIES" =~ ^[1-9][0-9]*$ ]] || ((STREAMS > 16)); then
    echo "gsa_fetch.sh: --streams must be an integer from 1 to 16 (the limit of aria2c per server), --retries a positive integer" >&2
    exit 2
fi

log() { echo "[gsa_fetch $(date +%T)] $*" >&2; }
cannot_download() {
    echo "gsa_fetch.sh: $ACCESSION cannot be downloaded: $1" >&2
    exit 3
}
# the GSA's servers refuse or stall connections at times: more retries, further apart
get() {
    curl -sS -L --retry 10 --retry-all-errors --retry-delay 15 --connect-timeout 30 --speed-limit 1 --speed-time 120 "$@"
}

# the project of the run, from its link in the search results (<CRA>/<CRR>)
search_html=$(get --fail "${GSA_SEARCH}?searchTerm=${ACCESSION}")
project=$(grep -oE "CRA[0-9]+/${ACCESSION}([^0-9]|$)" <<<"$search_html" | head -n 1 | cut -d / -f 1 || true)
[[ -n "$project" ]] || cannot_download "not found among the public runs of the GSA"

# the files of the project (<md5> <tab> /<CRA>/<CRR>/<file>), from the directory that has it: the others answer 404. Any
# other answer is a failure of the server, not a missing project
directory=
for candidate in "${GSA_DIRECTORIES[@]}"; do
    status=$(get --output md5sum.txt --write-out '%{http_code}' "${GSA_DOWNLOAD}/${candidate}/${project}/md5sum.txt")
    case "$status" in
        200) directory="$candidate"; break ;;
        404) ;;
        *) echo "gsa_fetch.sh: $ACCESSION: the GSA's download server answered $status for $project" >&2; exit 1 ;;
    esac
done
[[ -n "$directory" ]] || cannot_download "no md5sum.txt of its project, $project, on the GSA's download server"
listing=$(awk -v run="/${project}/${ACCESSION}/" 'index($2, run) == 1 {print $2 "\t" tolower($1)}' md5sum.txt | sort)
rm md5sum.txt
[[ -n "$listing" ]] || cannot_download "no files in the md5sum.txt of its project, $project"
paths=()
md5s=()
while IFS=$'\t' read -r path md5; do
    paths+=("$path")
    md5s+=("$md5")
done <<<"$listing"

# the mates, by the names of the files
names=()
for path in "${paths[@]}"; do
    name="${path##*/}"
    [[ "$name" =~ \.(fastq|fq)\.gz$ ]] || cannot_download "$name is not a gzipped FASTQ file (.fastq.gz or .fq.gz)"
    names+=("$name")
done
mate() {
    case "$1" in
        *[._]f1.f*q.gz | *[._]r1.f*q.gz | *[._]R1.f*q.gz | *[._]1.f*q.gz) echo 1 ;;
        *[._]r2.f*q.gz | *[._]R2.f*q.gz | *[._]2.f*q.gz) echo 2 ;;
    esac
}
if [[ ${#names[@]} -eq 1 ]]; then
    prefixes=("$ACCESSION")
elif [[ ${#names[@]} -eq 2 && "$(mate "${names[0]}")$(mate "${names[1]}")" =~ ^(12|21)$ ]]; then
    prefixes=("${ACCESSION}_$(mate "${names[0]}")" "${ACCESSION}_$(mate "${names[1]}")")
else
    cannot_download "its ${#names[@]} FASTQ files (${names[*]}) are not one file, nor the two mates of a paired-end run (_f1 or _r1 or _1, and _r2 or _2)"
fi

printf 'file\tgsa_name\tgsa_project\tgsa_size\tgsa_md5\n' >"${ACCESSION}.gsa_files.tsv"
for i in "${!paths[@]}"; do
    name="${names[i]}"
    md5="${md5s[i]}"
    url="${GSA_DOWNLOAD}/${directory}${paths[i]}"
    output="${prefixes[i]}.fastq.gz"
    log "$ACCESSION: $name ($project), from $url, in up to $STREAMS streams"
    aria2c \
        --dir . \
        --out "$output" \
        --max-connection-per-server "$STREAMS" \
        --split "$STREAMS" \
        --min-split-size 1M \
        --continue=true \
        --max-tries "$RETRIES" \
        --retry-wait 15 \
        --connect-timeout 30 \
        --timeout 120 \
        --lowest-speed-limit 1K \
        --file-allocation none \
        --allow-overwrite=true \
        --auto-file-renaming=false \
        --console-log-level warn \
        --summary-interval 60 \
        --download-result full \
        "$url"

    size=$(stat -c %s "$output")
    got_md5=$(md5sum "$output" | cut -d ' ' -f 1)
    if [[ "$got_md5" != "$md5" ]]; then
        echo "gsa_fetch.sh: $ACCESSION: $name has md5 $got_md5 ($size bytes), expected $md5" >&2
        rm -f "$output" "${output}.aria2"
        exit 1
    fi
    # gzipped by its first bytes (the gzip magic number, 1f 8b), not only by its name
    magic=$(od -A n -t x1 -N 2 "$output" | tr -d ' \n')
    [[ "$magic" == 1f8b ]] || cannot_download "$name is not gzipped (it starts with the bytes $magic)"
    printf '%s\t%s\t%s\t%s\t%s\n' "$output" "$name" "$project" "$size" "$md5" >>"${ACCESSION}.gsa_files.tsv"
    log "$ACCESSION: $name downloaded and checked (md5 $md5), as $output"
done
