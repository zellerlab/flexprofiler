//
// Concatenate the runs of each sample (--perform_runmerging), separately for each library strategy
//

include { CAT_FASTQ as MERGE_RUNS } from '../../modules/nf-core/cat/fastq/main'
include { publishFiles            } from './utils_zellerlab_flexprofiler_pipeline'

workflow RUN_MERGING {
    take:
    reads           // [ [ meta ], [ reads ] ], the preprocessed reads of each run
    runs_per_sample // value channel: [ [ id, library_strategy ]: number of runs ], from the samplesheet

    main:
    ch_published = channel.empty()

    if (params.perform_runmerging) {
        ch_reads_for_cat_branch = reads
            .combine(runs_per_sample)
            .map { meta, input_reads, run_counts ->
                // single_end is left out of the group key, so that the runs of a sample with mixed endedness (known
                // only once downloaded) are in one group: they would otherwise be in two incomplete groups, emitted only
                // when the channel closes, which with --download_max_parallel auto (TokenGate) is never. The meta of
                // each run is carried along, to keep its single_end (below)
                def meta_new = meta - meta.subMap(['run_accession', 'single_end'])
                [groupKey(meta_new, run_counts[[meta.id, meta.library_strategy]]), meta.run_accession, input_reads, meta]
            }
            // with the number of runs of each sample known, a sample is emitted as soon as its last run is
            // preprocessed, not when all the samples are (which would hold every sample's profiling until every
            // run is preprocessed). remainder: a sample with a run missing is emitted when the channel closes, and
            // is left out or an error below, rather than merged from part of its runs silently
            .groupTuple(remainder: true)
            // left out with --large_scale, where a task that fails is left out, as a sample whose only run failed: its batch
            // is recorded as done only if one of its tasks did fail (recordLargeScaleRun)
            .filter { key, run_accessions, _run_reads, _run_metas ->
                def left_out = run_accessions.size() != key.getGroupSize() && params.large_scale
                if (left_out) {
                    def meta = key.getGroupTarget()
                    log.warn("[zellerlab/flexprofiler] run merging: sample ${meta.id} (${meta.library_strategy}) is left out, as only ${run_accessions.size()} of its ${key.getGroupSize()} runs were preprocessed (${run_accessions.sort().join(', ')})")
                }
                !left_out
            }
            // groupTuple collects the runs in the order in which they finish, so they
            // are sorted to concatenate them always in the same order (the result of
            // mOTUs depends on the order of the reads). The runs are grouped by the meta without run_accession, which
            // contains library_strategy, so the WGS and AMPLICON runs of a sample are merged separately: the merged
            // runs are named merged_<strategy>, a single run keeps its run_accession. The group key is unwrapped, so
            // that the meta given to the tasks (and their hashes) is as before
            .map { key, run_accessions, run_reads, run_metas ->
                def group_meta = key.getGroupTarget()
                if (run_accessions.size() != key.getGroupSize()) {
                    error("[zellerlab/flexprofiler] ERROR: run merging: sample ${group_meta.id} (${group_meta.library_strategy}) has ${key.getGroupSize()} runs in the samplesheet, but only ${run_accessions.size()} were preprocessed: ${run_accessions.sort().join(', ')}")
                }
                // [ run_accession, reads, meta ] of each run
                def runs = [run_accessions, run_reads, run_metas].transpose()
                // mixed endedness (paired-end runs and single-end runs, as downloaded or given): only the paired-end runs
                // are kept, the single-end ones dropped, with a warning
                if (run_metas.collect { run_meta -> run_meta.single_end }.toSet().size() > 1) {
                    def dropped = runs.findAll { run -> run[2].single_end }.collect { run -> run[0].toString() }.sort()
                    runs = runs.findAll { run -> !run[2].single_end }
                    log.warn("[zellerlab/flexprofiler] run merging: sample ${group_meta.id} (${group_meta.library_strategy}) has paired-end and single-end runs: only the paired-end ones are kept (${runs.collect { run -> run[0].toString() }.sort().join(', ')}), the single-end ones dropped (${dropped.join(', ')})")
                }
                // the meta of a kept run, as before: the meta without run_accession, in the same key order (the task
                // hashes depend on it), with the run_accession of the merged runs
                def meta = runs[0][2] - runs[0][2].subMap('run_accession')
                def run_accession = runs.size() > 1 ? "merged_${meta.library_strategy}" : runs[0][0]
                [meta + [run_accession: run_accession], runs.sort { run -> run[0].toString() }.collect { run -> run[1] }.flatten()]
            }
            .branch { meta, run_reads ->
                cat: (meta.single_end && run_reads.size() > 1) || (!meta.single_end && run_reads.size() > 2)
                skip: true
            }
        // we can't concatenate files if there is not a second run, so we branch
        // here to separate them out, and mix back in after for efficiency
        MERGE_RUNS(ch_reads_for_cat_branch.cat)
        ch_reads_runmerged = MERGE_RUNS.out.reads
            .mix(ch_reads_for_cat_branch.skip)
            .map { meta, merged_reads ->
                [meta, [merged_reads].flatten()]
            }

        // the merged runs (--save_runmerged_reads), and, as the reads given to the profilers, those of the samples with
        // more than one run, the others being published by the preprocessing. With --pathseq_t2t the merged runs are
        // the reads before the host filtering, which publishes the reads given to the profilers instead
        ch_published = ch_published
            .mix(params.save_runmerged_reads ? publishFiles(MERGE_RUNS.out.reads, 'run_merging', '*.fastq.gz') : channel.empty())
            .mix(params.save_analysis_ready_fastqs && !params.pathseq_t2t ? publishFiles(MERGE_RUNS.out.reads, 'analysis_ready_fastqs', '*.fastq.gz') : channel.empty())
    }
    else {
        ch_reads_runmerged = reads
    }

    emit:
    reads     = ch_reads_runmerged // channel: [ val(meta), [ reads ] ], one per sample and library strategy with --perform_runmerging, else per run
    published = ch_published       // channel: [ file, target ], the files to publish (publishFiles)
}
