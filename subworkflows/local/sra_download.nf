//
// Download the reads of the runs of the samplesheet without FASTQ files (no fastq_1), whose run_accession is an SRA run
// accession (SRR, ERR or DRR): the SRA file of each run (SRATOOLS_FETCH: the full file, or the SRA lite one with
// --sra_lite, --sra_download_streams parallel streams each, --sra_download_max_parallel runs at a time), converted to
// gzipped FASTQ (SRATOOLS_FASTERQDUMP). Their rows are then as those of the runs given with their FASTQ files, single-
// or paired-end as downloaded; the other rows pass unchanged
//

include { SRATOOLS_FETCH       } from '../../modules/local/sratools/fetch/main'
include { SRATOOLS_FASTERQDUMP } from '../../modules/local/sratools/fasterqdump/main'
include { publishFiles         } from './utils_zellerlab_flexprofiler_pipeline'
include { aggregationOutdir    } from './utils_zellerlab_flexprofiler_pipeline'
include { validateRunMerging   } from './utils_zellerlab_flexprofiler_pipeline'

workflow SRA_DOWNLOAD {
    take:
    samplesheet // channel: [ meta, run_accession, instrument_platform, fastq_1, fastq_2 ], the rows of the samplesheet

    main:
    ch_rows = samplesheet.branch { _meta, _run_accession, _instrument_platform, fastq_1, _fastq_2 ->
        local: fastq_1
        download: true
    }

    // the run accession and platform are carried in the meta map through the download, and taken out of it again
    // after, so that the meta map of the downloaded runs is as that of the others
    SRATOOLS_FETCH(
        ch_rows.download.map { meta, run_accession, instrument_platform, _fastq_1, _fastq_2 ->
            [meta + [run_accession: run_accession, instrument_platform: instrument_platform], run_accession]
        }
    )
    SRATOOLS_FASTERQDUMP(SRATOOLS_FETCH.out.sra)

    ch_downloaded = SRATOOLS_FASTERQDUMP.out.reads.map { meta, reads ->
        def fastqs = [reads].flatten().sort { fastq -> fastq.name }
        def run_meta = meta - meta.subMap(['run_accession', 'instrument_platform'])
        if (meta.instrument_platform == 'PACBIO_SMRT' && fastqs.size() > 1) {
            error("[zellerlab/flexprofiler] ERROR: PACBIO_SMRT runs are single-end, but the reads downloaded for sample ${meta.id}, run ${meta.run_accession} are paired-end: please check its instrument_platform")
        }
        def (fastq_1, fastq_2) = fastqs.size() > 1 ? fastqs : [fastqs[0], []]
        [run_meta, meta.run_accession, meta.instrument_platform, fastq_1, fastq_2]
    }
    ch_samplesheet = ch_rows.local.mix(ch_downloaded)

    // with --perform_runmerging, the runs of a sample must have the same endedness, which for the downloaded runs is
    // known only now: all the runs are checked again (validateRunMerging stops the pipeline with an error)
    if (params.perform_runmerging) {
        ch_samplesheet.toList().map { rows -> validateRunMerging(rows) }
    }

    // --save_sra_fastqs: the reads and the fasterq-dump log of each run, under sra_download/<sample>/, with a
    // samplesheet of the downloaded runs of the sample pointing to them, to run the pipeline again without downloading.
    // The samplesheets of all the samples can be joined with
    // awk 'FNR > 1 || NR == 1' <outdir>/sra_download/*/samplesheet.csv
    if (params.save_sra_fastqs) {
        def outdir = aggregationOutdir()
        ch_sample_samplesheets = ch_downloaded
            .collectFile(sort: true, newLine: true, seed: 'sample,run_accession,instrument_platform,library_strategy,fastq_1,fastq_2') { meta, run_accession, instrument_platform, fastq_1, fastq_2 ->
                def directory = "${outdir}/sra_download/${meta.id}"
                def row = [meta.id, run_accession, instrument_platform, meta.library_strategy, "${directory}/${fastq_1.name}", fastq_2 ? "${directory}/${fastq_2.name}" : '']
                ["${meta.id}.samplesheet.csv", row.join(',')]
            }
            .map { sample_samplesheet -> [[id: sample_samplesheet.name.replaceFirst('\\.samplesheet\\.csv$', '')], sample_samplesheet] }
        ch_published = publishFiles(SRATOOLS_FASTERQDUMP.out.reads.mix(SRATOOLS_FASTERQDUMP.out.log), { meta -> "sra_download/${meta.id}" })
            .mix(
                ch_sample_samplesheets.map { meta, sample_samplesheet -> [sample_samplesheet, "sra_download/${meta.id}/samplesheet.csv"] }
            )
    }
    else {
        ch_published = channel.empty()
    }

    emit:
    samplesheet = ch_samplesheet // channel: [ meta, run_accession, instrument_platform, fastq_1, fastq_2 ], with the FASTQ files of every run
    published   = ch_published   // channel: [ file, target ], the files to publish (publishFiles)
}
