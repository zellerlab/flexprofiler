// Download the SRA file of a run from the SRA (bin/sra_fetch.sh): the full file from AWS, or with --lite (ext.args) the
// SRA lite file from NCBI, by aria2c in parallel connections (--streams, ext.args, at most 16), checked against the size
// and md5 given by NCBI's locate API (read with jq)
process SRATOOLS_FETCH {
    tag "${meta.id} ${meta.run_accession}"
    label 'process_single'
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/ddbf092b4e166ee71b90d4e5661fed89f650af298f7d86b3b8e9d118dc03e402/data' :
        'community.wave.seqera.io/library/aria2_coreutils_curl_jq_pigz:acae5a3c30425084' }"

    input:
    tuple val(meta), val(accession)

    output:
    tuple val(meta), path("${accession}.sra*"), emit: sra
    tuple val("${task.process}"), val('aria2'), eval("aria2c --version | head -n 1 | cut -d ' ' -f 3"), emit: versions_aria2, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    sra_fetch.sh ${args} ${accession}
    """

    stub:
    def args = task.ext.args ?: ''
    """
    touch ${accession}.${args.contains('--lite') ? 'sralite' : 'sra'}
    """
}
