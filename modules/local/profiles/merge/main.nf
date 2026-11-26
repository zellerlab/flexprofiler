// Merge the per-sample profiles of a profiler (meta.tool) into one Parquet file, the rows of the samples stacked as the
// tool wrote them, with a sample column, and a summary of the samples with empty profiles (bin/profiles_merge.py)
process PROFILES_MERGE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a96c0454d9ffe199a4a751e02360d17c59c5b7a8ca0617418c6391b7de539db4/data'
        : 'community.wave.seqera.io/library/polars_pyarrow:7a0b454a6c826ee5'}"

    input:
    // meta.id: the name of the merged file, meta.tool: the profiler; sheet: one line per profile, the sample, whether it
    // is of the singletons (true or false) and its path (profiles/<name>), separated by tabs; the profiles, staged in a
    // folder under their (unique) names
    tuple val(meta), path(sheet), path(profiles, stageAs: 'profiles/*')

    output:
    tuple val(meta), path("*.parquet"), emit: parquet
    // the number of samples, and the names of those with empty profiles (no rows in the Parquet file)
    tuple val(meta), path("*.summary.json"), emit: summary
    tuple val("${task.process}"), val('polars'), eval('python -c "import polars; print(polars.__version__)"'), emit: versions_polars, topic: versions
    tuple val("${task.process}"), val('pyarrow'), eval('python -c "import pyarrow; print(pyarrow.__version__)"'), emit: versions_pyarrow, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    POLARS_MAX_THREADS=${task.cpus} profiles_merge.py ${meta.tool} ${sheet} ${prefix}.parquet ${prefix}.summary.json
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.parquet
    touch ${prefix}.summary.json
    """
}
