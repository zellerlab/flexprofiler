//
// Download the reads of the runs of the samplesheet without FASTQ files (no fastq_1), from the source their
// run_accession names: an SRA run accession (SRR, ERR or DRR), the SRA file of each run (SRATOOLS_FETCH: the full file,
// or the SRA lite one with --sra_lite, --sra_download_streams parallel streams each), converted to gzipped FASTQ
// (SRATOOLS_FASTERQDUMP); a NODE run accession (OER), its FASTQ files (NODE_FETCH), gzipped if they were not; a GSA run
// accession (CRR), its FASTQ files (GSA_FETCH).
// --download_max_parallel runs at a time per source. Their rows are then as those of the runs given with their FASTQ
// files, single- or paired-end as downloaded; the other rows pass unchanged
//

include { SRATOOLS_FETCH       } from '../../modules/local/sratools/fetch/main'
include { SRATOOLS_FASTERQDUMP } from '../../modules/local/sratools/fasterqdump/main'
include { NODE_FETCH           } from '../../modules/local/node/fetch/main'
include { GSA_FETCH            } from '../../modules/local/gsa/fetch/main'
include { publishFiles         } from './utils_zellerlab_flexprofiler_pipeline'
include { aggregationOutdir    } from './utils_zellerlab_flexprofiler_pipeline'
include { validateRunMerging   } from './utils_zellerlab_flexprofiler_pipeline'
include { downloadSource       } from './utils_zellerlab_flexprofiler_pipeline'

workflow READ_DOWNLOAD {
    take:
    samplesheet // channel: [ meta, run_accession, instrument_platform, fastq_1, fastq_2 ], the rows of the samplesheet

    main:
    ch_rows = samplesheet.branch { _meta, _run_accession, _instrument_platform, fastq_1, _fastq_2 ->
        local: fastq_1
        download: true
    }

    // the run accession and platform are carried in the meta map through the download, and taken out of it again
    // after, so that the meta map of the downloaded runs is as that of the others. The source of each run is chosen from
    // its accession (the samplesheet schema allows only these): the SRA (SRR, ERR, DRR), NODE (OER) or
    // the GSA (CRR)
    ch_to_download = ch_rows.download
        .map { meta, run_accession, instrument_platform, _fastq_1, _fastq_2 ->
            [meta + [run_accession: run_accession, instrument_platform: instrument_platform], run_accession]
        }
        .branch { _meta, run_accession ->
            sra: downloadSource(run_accession) == 'sra'
            node: downloadSource(run_accession) == 'node'
            gsa: downloadSource(run_accession) == 'gsa'
        }
    SRATOOLS_FETCH(ch_to_download.sra)
    SRATOOLS_FASTERQDUMP(SRATOOLS_FETCH.out.sra)
    // the samples come local first, then SRA, then NODE, then GSA (downloadOrder in FLEXPROFILER)
    NODE_FETCH(ch_to_download.node)
    GSA_FETCH(ch_to_download.gsa)

    ch_downloaded = SRATOOLS_FASTERQDUMP.out.reads.mix(NODE_FETCH.out.reads, GSA_FETCH.out.reads).map { meta, reads ->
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

    // --save_downloaded_fastqs: the reads of each run, with the fasterq-dump log (SRA) or the list of the downloaded files
    // (<run_accession>.node_files.tsv or .gsa_files.tsv), under downloaded_reads/<sample>/, with a
    // samplesheet of the downloaded runs of the sample pointing to them, to run the pipeline again without downloading.
    // The samplesheets of all the samples can be joined with
    // awk 'FNR > 1 || NR == 1' <outdir>/downloaded_reads/*/samplesheet.csv
    if (params.save_downloaded_fastqs) {
        def outdir = aggregationOutdir()
        ch_sample_samplesheets = ch_downloaded
            .collectFile(sort: true, newLine: true, seed: 'sample,run_accession,instrument_platform,library_strategy,fastq_1,fastq_2') { meta, run_accession, instrument_platform, fastq_1, fastq_2 ->
                def directory = "${outdir}/downloaded_reads/${meta.id}"
                def row = [meta.id, run_accession, instrument_platform, meta.library_strategy, "${directory}/${fastq_1.name}", fastq_2 ? "${directory}/${fastq_2.name}" : '']
                ["${meta.id}.samplesheet.csv", row.join(',')]
            }
            .map { sample_samplesheet -> [[id: sample_samplesheet.name.replaceFirst('\\.samplesheet\\.csv$', '')], sample_samplesheet] }
        ch_published = publishFiles(SRATOOLS_FASTERQDUMP.out.reads.mix(SRATOOLS_FASTERQDUMP.out.log, NODE_FETCH.out.reads, NODE_FETCH.out.files, GSA_FETCH.out.reads, GSA_FETCH.out.files), { meta -> "downloaded_reads/${meta.id}" })
            .mix(
                ch_sample_samplesheets.map { meta, sample_samplesheet -> [sample_samplesheet, "downloaded_reads/${meta.id}/samplesheet.csv"] }
            )
    }
    else {
        ch_published = channel.empty()
    }

    // the NODE files kept although their md5 is not the one NODE gives (the same md5 in two downloads, bin/node_fetch.sh):
    // a warning each, and their list in downloaded_reads/node_md5_mismatches.tsv (only if there are any)
    ch_md5_mismatches = NODE_FETCH.out.files
        .flatMap { meta, node_files ->
            node_files.splitCsv(header: true, sep: '\t')
                .findAll { node_file -> node_file.downloaded_md5 != node_file.node_md5 }
                .collect { node_file -> [sample: meta.id, run_accession: meta.run_accession, node_file: node_file] }
        }
        .map { mismatch ->
            log.warn("[zellerlab/flexprofiler] NODE gives md5 ${mismatch.node_file.node_md5} for ${mismatch.node_file.node_name} (${mismatch.node_file.node_data_accession}) of run ${mismatch.run_accession}, sample ${mismatch.sample}, but two downloads of it had md5 ${mismatch.node_file.downloaded_md5}: kept, listed in downloaded_reads/node_md5_mismatches.tsv")
            mismatch
        }
        .collectFile(name: 'node_md5_mismatches.tsv', sort: true, newLine: true, seed: ['sample', 'run_accession', 'node_name', 'node_data_accession', 'node_size', 'node_md5', 'downloaded_md5'].join('\t')) { mismatch ->
            [mismatch.sample, mismatch.run_accession, mismatch.node_file.node_name, mismatch.node_file.node_data_accession, mismatch.node_file.node_size, mismatch.node_file.node_md5, mismatch.node_file.downloaded_md5].join('\t')
        }
    ch_published = ch_published.mix(ch_md5_mismatches.map { mismatches -> [mismatches, 'downloaded_reads/'] })

    emit:
    samplesheet = ch_samplesheet // channel: [ meta, run_accession, instrument_platform, fastq_1, fastq_2 ], with the FASTQ files of every run
    published   = ch_published   // channel: [ file, target ], the files to publish (publishFiles)
}
