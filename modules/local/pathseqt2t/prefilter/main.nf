// First step of the PathSeq-T2T host filtering (Dohlman et al., Cell 2026, https://doi.org/10.1016/j.cell.2026.04.015):
// from the reads aligned to GRCh38, select those not aligned to it, and those aligned to its viral decoy contigs.
//
// Reimplements src/commands/prefilter.sh of https://github.com/abdohlman/pathseq-t2t (v0.3.0, commit 51d74430), with the
// same read selection. Differences (see docs/pathseq_t2t.md):
// - upstream writes its BAMs through background process substitutions (prefilter.sh:142-155) and validates them after
//   a sleep, so a BAM can be read while still being written, and a failed writer goes unnoticed: here the input is
//   also read once, but through named pipes, whose readers are waited for, with their exit status checked
// - single-end reads are selected by their alignment score alone, as upstream does for the unpaired reads in
//   t2tfilter.sh: upstream requires a proper pair here, which no single-end read is
// - the decoy BAM is written only if it has reads
// - the reads can also be aligned with STAR (aligner star, for RNA-seq), which upstream does not support: they are
//   selected as upstream does for DRAGEN, by the proper pair flag alone (single-end: aligned), STAR reporting only the
//   alignments that pass its own filters, with an alignment score (AS) of the pair
process PATHSEQT2T_PREFILTER {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d7/d7e24dc1e4d93ca4d3a76a78d4c834a7be3985b0e1e56fddd61662e047863a8a/data' :
        'community.wave.seqera.io/library/bwa_htslib_samtools:83b50ff84ead50d0' }"

    input:
    // the reads aligned to GRCh38 with bwa mem -T 0, or with STAR (one alignment per read, the unaligned reads included),
    // with a read group (PathSeqFilterSpark drops the reads without one)
    tuple val(meta), path(bam)
    // the aligner of the BAM: bwa or star
    val aligner
    // the viral decoy contigs of the reference, [] to not rescue the reads aligned to them
    path decoys_bed

    output:
    // the reads not aligned to the host: all but the proper pairs (single-end: reads) with an alignment score above 35
    tuple val(meta), path("*.prefilter.unaligned.bam"), emit: unaligned
    // the reads aligned to the host that overlap the decoy contigs, only if there are any (an empty list if none, so
    // that every sample emits, and the join with the unaligned reads does not wait for the end of the channel)
    tuple val(meta), path("*.prefilter.decoys.bam", arity: '0..*'), emit: decoys
    // samtools flagstat of the input: its primary reads are the raw reads of the read counts
    tuple val(meta), path("*.flagstat.tsv")           , emit: flagstat
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // bwa: paired-end, properly paired (prefilter.sh, aligner bwa); single-end, aligned. The score selects the aligned
    // reads (bwa gives the reads not aligned AS:i:0). star: paired-end, properly paired (as prefilter.sh, aligner
    // dragen); single-end, aligned (-F 4), there being no score to select them
    if (!(aligner in ['bwa', 'star'])) {
        error("PATHSEQT2T_PREFILTER: unknown aligner '${aligner}', expected bwa or star")
    }
    def host_aligned = aligner == 'star'
        ? (meta.single_end ? "-F 4" : "-f 3")
        : (meta.single_end ? "-e '[AS]>35'" : "-f 3 -e '[AS]>35'")
    // no supplementary alignments, and none of the tags that depend on the alignment
    def clean = "-F 2048 -x SA -x OQ -x MD"
    def bed = decoys_bed ? "${decoys_bed}" : ''
    """
    set -euo pipefail

    # The input is read and decompressed once, and passed uncompressed (-u) through named pipes (no data on disk) to
    # the readers, started first since opening a pipe blocks until both ends are open. The readers get their pipe as
    # stdin, opened by the shell before samtools starts: a reader that fails at startup (e.g. reading the BED) then
    # breaks the pipe, failing the writer, instead of leaving it blocked forever on opening the pipe
    mkfifo flagstat.fifo not_host_aligned.fifo host_aligned.fifo

    # each samtools command writes its messages to its own file (*.err), left in the work directory, and printed to
    # stderr with their names at exit, also when the task fails. At exit the background jobs still running (on a
    # failure: e.g. a reader blocked on opening its pipe, if the writer failed first) are killed
    trap 'kill \$(jobs -p) 2> /dev/null || true; tail -n +1 read.err split.err flagstat.err unaligned.err decoys.err >&2 || true' EXIT
    samtools flagstat --output-fmt tsv - < flagstat.fifo > ${prefix}.flagstat.tsv 2> flagstat.err &
    pid_flagstat=\$!
    samtools view -@ ${task.cpus} -b -h ${clean} -o ${prefix}.prefilter.unaligned.bam - < not_host_aligned.fifo 2> unaligned.err &
    pid_unaligned=\$!
    if [ -n "${bed}" ]; then
        samtools view -@ ${task.cpus} -b -h ${clean} -L "${bed}" -o decoys.tmp.bam - < host_aligned.fifo 2> decoys.err &
    else
        # drained, or the split would block once the pipe is full
        cat < host_aligned.fifo > /dev/null 2> decoys.err &
    fi
    pid_decoys=\$!

    samtools view -@ ${task.cpus} -u -h ${bam} 2> read.err \\
        | tee flagstat.fifo \\
        | samtools view -u -h ${host_aligned} -U not_host_aligned.fifo -o host_aligned.fifo - 2> split.err

    # wait returns the exit status of each reader, which fails the task (set -e)
    wait \$pid_flagstat
    wait \$pid_unaligned
    wait \$pid_decoys

    if [ -n "${bed}" ]; then
        # assigned apart, so that a failure of samtools fails the task (set -e is ignored in an if condition)
        n_decoys=\$(samtools view -c decoys.tmp.bam)
        if [ "\$n_decoys" -gt 0 ]; then
            mv decoys.tmp.bam ${prefix}.prefilter.decoys.bam
        fi
    fi
    rm -f flagstat.fifo not_host_aligned.fifo host_aligned.fifo decoys.tmp.bam
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.prefilter.unaligned.bam ${prefix}.flagstat.tsv
    """
}
