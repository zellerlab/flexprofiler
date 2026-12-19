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
                def meta_new = meta - meta.subMap('run_accession')
                [groupKey(meta_new, run_counts[[meta.id, meta.library_strategy]]), meta.run_accession, input_reads]
            }
            // with the number of runs of each sample known, a sample is emitted as soon as its last run is
            // preprocessed, not when all the samples are (which would hold every sample's profiling until every
            // run is preprocessed). remainder: a sample with a run missing is emitted when the channel closes, and
            // is left out or an error below, rather than merged from part of its runs silently
            .groupTuple(remainder: true)
            // left out with --large_scale, where a task that fails is left out, as a sample whose only run failed: its batch
            // is recorded as done only if one of its tasks did fail (recordLargeScaleRun)
            .filter { key, run_accessions, _run_reads ->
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
            .map { key, run_accessions, run_reads ->
                def meta = key.getGroupTarget()
                if (run_accessions.size() != key.getGroupSize()) {
                    error("[zellerlab/flexprofiler] ERROR: run merging: sample ${meta.id} (${meta.library_strategy}) has ${key.getGroupSize()} runs in the samplesheet, but only ${run_accessions.size()} were preprocessed: ${run_accessions.sort().join(', ')}")
                }
                def run_accession = run_accessions.size() > 1 ? "merged_${meta.library_strategy}" : run_accessions[0]
                [meta + [run_accession: run_accession], [run_accessions, run_reads].transpose().sort { run_reads_pair -> run_reads_pair[0].toString() }.collect { run_reads_pair -> run_reads_pair[1] }.flatten()]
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
