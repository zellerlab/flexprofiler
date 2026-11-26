//
// Merge the per-sample profiles of each profiler into one Parquet file per database (and per category, for gqlib and
// cayman), the rows of the samples stacked as the tool wrote them, with a sample column (bin/profiles_merge.py)
//

include { PROFILES_MERGE } from '../../modules/local/profiles/merge/main'
include { publishFiles   } from './utils_zellerlab_flexprofiler_pipeline'

workflow STANDARDISATION_PROFILES {
    take:
    profiles // channel: [ meta, profile ] or [ meta, [ profiles ] ], with the profiler in meta.tool

    main:
    ch_multiqc_files = channel.empty()

    // [ merge, sample, singletons, profile ], one per profile, merge being the merged file it goes to (mergeOf)
    ch_profiles_for_merge = profiles
        // gqlib emits the profiles of all its categories together
        .flatMap { meta, files -> (files instanceof List ? files : [files]).collect { profile -> [meta, profile] } }
        .map { meta, profile -> [mergeOf(meta, profile), mergeSampleName(meta), meta.singletons ? true : false, profile] }

    // the profiles of each merged file, checked for duplicate samples: [ key, merge, [ profiles ] ]
    ch_profiles_grouped = ch_profiles_for_merge
        .map { merge, sample, singletons, profile -> [merge, [sample: sample, singletons: singletons, profile: profile]] }
        // groupTuple collects the profiles in the order in which they finish: they are sorted by file name (not by path,
        // which starts with the task hash), so that the task inputs are the same in every run, for -resume
        .groupTuple(sort: { entry -> entry.profile.name })
        .map { merge, entries ->
            def names = entries.collect { entry -> entry.profile.name }
            def duplicates = names.findAll { name -> names.count(name) > 1 }.unique()
            def samples = entries.collect { entry -> "${entry.sample}${entry.singletons ? ' (singletons)' : ''}".toString() }
            duplicates += samples.findAll { sample -> samples.count(sample) > 1 }.unique()
            if (duplicates) {
                error(
                    "[zellerlab/flexprofiler] ERROR: Duplicate sample names identified in profile standardisation: ${duplicates.join(', ')}\n" +
                    "This usually happens if sample names collide and run merging is not activated.\n" +
                    "If run merging is active, runs obtained with different sequencing technology or a mix of paired and single end files cannot be merged.\n" +
                    "This can result in multiple merged samples with the same name.\n" +
                    "Please rename your sample column in the samplesheet accordingly."
                )
            }
            [mergeKey(merge), merge, entries.collect { entry -> entry.profile }]
        }

    // the sheet of each merged file (bin/profiles_merge.py): one line per profile, the sample, whether it is of the
    // singletons, and its path in the task (staged under profiles/), sorted, so that it is the same in every run, for
    // -resume: [ key, sheet ]
    ch_sheets = ch_profiles_for_merge
        .collectFile(sort: true) { merge, sample, singletons, profile ->
            ["${mergeKey(merge)}.tsv", "${sample}\t${singletons}\tprofiles/${profile.name}\n"]
        }
        .map { sheet -> [sheet.name - ~/\.tsv$/, sheet] }

    // [ merge, sheet, [ profiles ] ]
    ch_input_for_merge = ch_profiles_grouped
        .join(ch_sheets, failOnMismatch: true)
        .map { _key, merge, files, sheet -> [merge, sheet, files] }

    PROFILES_MERGE(ch_input_for_merge)

    ch_published = publishFiles(
        PROFILES_MERGE.out.parquet.mix(PROFILES_MERGE.out.summary),
        { meta -> meta.directory },
        '*.{parquet,summary.json}',
    )

    emit:
    mqc       = ch_multiqc_files
    published = ch_published     // channel: [ file, target ], the files to publish (publishFiles)
}

// Custom Functions

/**
* The merged file that a profile goes to: one per profiler and database, and per annotation and category for gqlib and
* cayman.
*
* @return a map with `id` (the name of the merged file, without .parquet), `tool` (the profiler, which sets how
*   bin/profiles_merge.py reads the profiles) and `directory` (where the merged file is published)
*/
def mergeOf(meta, profile) {
    if (meta.tool in ['gqlib', 'cayman']) {
        def category = gqlibCategory(profile)
        return [
            id: "${meta.db_name}_${meta.annot_db_name}.${category}".toString(),
            tool: meta.tool,
            directory: "${meta.tool}/merge/${meta.db_name}/${meta.annot_db_name}".toString(),
        ]
    }
    if (meta.tool == 'star') {
        return [id: "${meta.db_name}_gene_counts".toString(), tool: meta.tool, directory: "pathseq_t2t/${meta.db_name}".toString()]
    }
    return [id: "${meta.tool}_${meta.db_name}".toString(), tool: meta.tool, directory: "${meta.tool}/merge".toString()]
}

/**
* A name unique to each merged file, for its sheet: the profiler and the name of the file (cayman and gqlib can have
* files of the same name, e.g. the gene counts of the same database and annotation).
*/
def mergeKey(merge) {
    return "${merge.tool}.${merge.id}".toString()
}

/**
* The name of a sample in the merged files: the sample, or the sample and run without run merging, as in the names of
* the profiles.
*/
def mergeSampleName(meta) {
    return (params.perform_runmerging ? meta.id : "${meta.id}_${meta.run_accession}").toString()
}

/**
* Get the category of a gqlib (or cayman) profile from its file name, <prefix>.<category>.txt.gz.
*
* The prefix can contain dots (the database name usually does), the category cannot.
*/
def gqlibCategory(profile) {
    return (profile.getName() - ~/\.txt\.gz$/).tokenize('.')[-1]
}
