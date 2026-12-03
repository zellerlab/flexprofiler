// Download the FASTQ files of a run of NODE (bin/node_fetch.sh), given by its run accession (OER): its public FASTQ
// files, found with the API of NODE's website, downloaded by aria2c in one connection each, checked against the size
// and md5 given by NODE, and gzipped if they were not. A run with two files is paired-end, the files being named as its
// two mates. In the container of SRATOOLS_FETCH (aria2c, jq, curl, coreutils, pigz)
process NODE_FETCH {
    tag "${meta.id} ${meta.run_accession}"
    label 'process_single'
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/ddbf092b4e166ee71b90d4e5661fed89f650af298f7d86b3b8e9d118dc03e402/data' :
        'community.wave.seqera.io/library/aria2_coreutils_curl_jq_pigz:acae5a3c30425084' }"

    input:
    tuple val(meta), val(accession)

    output:
    tuple val(meta), path("${accession}*.fastq.gz"), emit: reads
    tuple val(meta), path("${accession}.node_files.tsv"), emit: files
    tuple val("${task.process}"), val('aria2'), eval("aria2c --version | head -n 1 | cut -d ' ' -f 3"), emit: versions_aria2, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    node_fetch.sh ${args} ${accession}
    """

    stub:
    """
    echo "" | pigz > ${accession}_1.fastq.gz
    echo "" | pigz > ${accession}_2.fastq.gz
    touch ${accession}.node_files.tsv
    """
}
