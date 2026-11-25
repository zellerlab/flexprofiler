// The reads of a downloaded SRA file (SRATOOLS_FETCH) as gzipped FASTQ, split as fasterq-dump --split-3 does: the two
// mates of the paired-end runs in <prefix>_1 and <prefix>_2, the single-end runs in <prefix>. The reads of a paired-end
// run left without their mate (in <prefix>.fastq too) are dropped, and counted in the log. As SRATOOLS_FASTERQDUMP
// (nf-core), without its NCBI settings and certificate inputs: the file is local, so a settings file with a GUID is
// enough to keep sra-tools from asking to be configured
process SRATOOLS_FASTERQDUMP {
    tag "${meta.id} ${meta.run_accession}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/89/890f3d79c515c63de69ebc6871157fc246ea5e72135f20e4ed5a1c77a6e0081f/data' :
        'community.wave.seqera.io/library/sra-tools_pigz:dd7a0b6dd85ec25a' }"

    input:
    tuple val(meta), path(sra)

    output:
    tuple val(meta), path("${prefix}*.fastq.gz"), emit: reads
    tuple val(meta), path("${prefix}.fasterq-dump.log"), emit: log
    tuple val("${task.process}"), val('sratools'), eval("fasterq-dump --version 2>&1 | grep -Eo '[0-9]+(\\.[0-9]+)+' | head -n 1"), emit: versions_sratools, topic: versions
    tuple val("${task.process}"), val('pigz'), eval("pigz --version 2>&1 | sed 's/pigz //'"), emit: versions_pigz, topic: versions

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '/LIBS/GUID = "%s"\\n/libs/cloud/report_instance_identity = "true"\\n' "\$(cat /proc/sys/kernel/random/uuid)" > user-settings.mkfg
    export NCBI_SETTINGS="\$PWD/user-settings.mkfg"

    fasterq-dump \\
        --split-3 \\
        ${args} \\
        --threads ${task.cpus} \\
        --temp . \\
        --outfile ${prefix}.fastq \\
        ${sra} \\
        2>&1 | tee ${prefix}.fasterq-dump.log

    if [ -f ${prefix}_1.fastq ] && [ -f ${prefix}_2.fastq ]; then
        if [ -f ${prefix}.fastq ]; then
            echo "unpaired reads dropped: \$(( \$(wc -l < ${prefix}.fastq) / 4 ))" | tee -a ${prefix}.fasterq-dump.log
            rm ${prefix}.fastq
        fi
    elif [ -f ${prefix}_1.fastq ] || [ -f ${prefix}_2.fastq ]; then
        echo "ERROR: ${sra} gave only one of the two mate files" >&2
        exit 1
    elif [ ! -f ${prefix}.fastq ]; then
        echo "ERROR: ${sra} gave no reads" >&2
        exit 1
    fi

    pigz \\
        ${args2} \\
        --no-name \\
        --processes ${task.cpus} \\
        ${prefix}*.fastq
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_1.fastq.gz
    echo "" | gzip > ${prefix}_2.fastq.gz
    touch ${prefix}.fasterq-dump.log
    """
}
