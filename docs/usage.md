# zellerlab/flexprofiler: Usage

## Introduction

zellerlab/flexprofiler is a pipeline for highly-parallelised taxonomic and functional classification and profiling of shotgun metagenomic and 16S data across multiple tools simultaneously.
In addition to multiple classification and profiling tools, at the same time it allows you to performing taxonomic classification and profiling across multiple databases and settings per tool, as well as produces standardised output tables to allow immediate cross comparison of results between tools.

> [!NOTE]
> Only short-read FASTQ (ILLUMINA, BGISEQ, DNBSEQ, COMPLETE_GENOMICS, ION_TORRENT, LS454), and PACBIO_SMRT FASTQ of AMPLICON runs, can be profiled at present: the samplesheets with other inputs (other platforms, e.g. OXFORD_NANOPORE, or PACBIO_SMRT runs that are not AMPLICON, e.g. WGS, the default `library_strategy`) fail validation, and the pipeline does not start.
> Please reach out to Saul if you would need this functionality.

## General Usage

To run zellerlab/flexprofiler, at a minimum you require two inputs:

- a sequencing read samplesheet
- a database samplesheet

Both contain metadata and paths to the data of your input samples and databases.
When running zellerlab/flexprofiler, every step and tool is 'opt in'.
To run a given classifier or profiler you must make sure to supply both a database in your `<database>.csv` and supply `--run_<profiler>` flag to your command.
Omitting either will result in the profiling tool not executing.
zellerlab/flexprofiler also includes optional pre-processing (adapter clipping, run merging etc.) and post-processing (merged profile tables) steps.
These are also opt in with a `--perform_<step>` flag.
In some cases, the pre- and post-processing steps may also require additional files. Please check the parameters tab of this documentation for more information.
Please see the rest of this page for information about how to prepare input samplesheets and databases and how to run Nextflow pipelines.
See the [parameters](parameters.md) documentation for more information about specific options the pipeline also offers.

## Samplesheet inputs

zellerlab/flexprofiler can accept as input raw or preprocessed single- or paired-end short-read (e.g. Illumina) FASTQ files, or long-read PacBio FASTQ files of AMPLICON runs. FASTA input is not supported.
For PACBIO_SMRT data, please convert BAM files to FASTQ format before input.
You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline.
Use this parameter to specify its location.
It has to be a comma-separated file with 5 or 6 columns (`library_strategy` is optional), and a header row as shown in the examples below.
Furthermore, zellerlab/flexprofiler also requires a second comma-separated file, the database sheet, with a header row as in the examples below (see [Full database sheet](#full-database-sheet)).
This samplesheet is then specified on the command line as follows:

```console
--input '[path to samplesheet file]' --databases '[path to database sheet file]'
```

### Multiple runs of the same sample

The `sample` identifiers have to be the same when you have re-sequenced the same sample more than once e.g. to increase sequencing depth.
The pipeline will concatenate different runs FASTQ files of the same sample before performing profiling, when `--perform_runmerging` is supplied.
All runs of a sample must then have the same instrument platform, otherwise the pipeline stops with an error.
Below is an example for the same sample sequenced across 3 lanes:

```csv title="samplesheet.csv"
sample,run_accession,instrument_platform,fastq_1,fastq_2
2612,lane1,ILLUMINA,2612_lane1_R1.fq.gz,2612_lane1_R2.fq.gz
2612,lane2,ILLUMINA,2612_lane2_R1.fq.gz,2612_lane2_R2.fq.gz
2612,lane3,ILLUMINA,2612_lane3_R1.fq.gz,2612_lane3_R2.fq.gz
```

::: info
Please note that the column name `run_accession` follows the definition of an ENA 'run'.
A 'run' corresponds to a single or paired-end set of demultiplexed FASTQs.
Given that demultiplexing of a given library happens per lane, each sequencing pair from each lane is a 'run'.
Therefore, for each sample, you may get multiple 'runs' consisting of _both_ lanes (of the same library) _and_ sequencing libraries.
Therefore ensure that each `run_accession` ID is unique, even if from the same sample!
:::

:::warning
Runs of the same sample sequenced on Illumina platforms with a combination of single and paired-end data can only be concatenated if read pairs are merged during preprocessing (`--perform_shortread_qc --shortread_qc_mergepairs`, or, for `AMPLICON` runs, `--amplicon_pair_handling` other than `none`), otherwise the pipeline stops with an error.
:::

### Full samplesheet

The pipeline will auto-detect whether a sample is single- or paired-end using the information provided in the samplesheet.
The samplesheet can have as many columns as you desire, however, there is a strict requirement for the columns defined in the table below.
A final samplesheet file consisting of both single- and paired-end data may look something like the one below.
This is for 3 samples.

```csv title="samplesheet.csv"
sample,run_accession,instrument_platform,fastq_1,fastq_2
2612,ERR5766176,ILLUMINA,/<path>/<to>/fastq/ERX5474932_ERR5766176_1.fastq.gz,/<path>/<to>/fastq/ERX5474932_ERR5766176_2.fastq.gz
2612_se,ERR5766180,ILLUMINA,/<path>/<to>/fastq/ERX5474936_ERR5766180_1.fastq.gz,
2613,ERR5766181,ILLUMINA,/<path>/<to>/fastq/ERX5474937_ERR5766181_1.fastq.gz,/<path>/<to>/fastq/ERX5474937_ERR5766181_2.fastq.gz
```

:::warning
Input FASTQ files _must_ be gzipped.
:::

:::warning
While one can include both short-read and long-read data in one run, we recommend that you split these across _two_ pipeline runs and database sheets (see below).
This will allow classification optimisation for each data type, and make MultiQC run-reports more readable (due to run statistics having vary large number differences).
:::

| Column                | Description                                                                                                                                                                             |
| --------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`              | Unique sample name [required].                                                                                                                                                          |
| `run_accession`       | Run ID or name unique for each (pairs of) file(s) .Can also supply sample name again here, if only a single run was generated [required]. Without `fastq_1`, the accession of the run in the SRA (SRR, ERR or DRR followed by digits) in NODE (OER followed by digits) or in the GSA (CRR followed by digits), whose reads are downloaded (see [Runs downloaded from the SRA, NODE or the GSA](#runs-downloaded-from-the-sra-node-or-the-gsa)). |
| `instrument_platform` | Sequencing platform reads generated on, from the EBI ENA [controlled vocabulary](https://www.ebi.ac.uk/ena/portal/api/controlledVocab?field=instrument_platform): `ILLUMINA`, `BGISEQ`, `DNBSEQ`, `COMPLETE_GENOMICS`, `ION_TORRENT` or `LS454` (short reads), or `PACBIO_SMRT` for `AMPLICON` runs only [required]. |
| `library_strategy`    | `WGS` (shotgun metagenomics) or `AMPLICON` (e.g. 16S), from the EBI ENA [controlled vocabulary](https://www.ebi.ac.uk/ena/portal/api/controlledVocab?field=library_strategy). Defaults to `WGS` when empty or when the column is missing [optional]. |
| `fastq_1`             | Path or URL to sequencing reads or for Illumina R1 sequencing reads in FASTQ format. Must be gzipped [required, unless the reads are downloaded: then left empty].         |
| `fastq_2`             | Path or URL to Illumina R2 sequencing reads in FASTQ format. Must be gzipped. Can be left empty if single end data.                                                                     |
| `processing_batch`    | The batch of the run, for large datasets processed one batch at a time with `--large_scale` (see [Large datasets](zellerlab.md#large-datasets-processed-in-batches)), or a batch processed alone with `--processing_batch <batch>`. All the runs of a sample must be in the same batch. Ignored otherwise [optional]. |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Runs downloaded from the SRA, NODE or the GSA

A run can be given by its accession instead of its FASTQ files, with `--download_reads` (off by default, set by the profile `zellerlab_large_scale`; without it a run without `fastq_1` is an error at startup): with `fastq_1` and `fastq_2` empty, `run_accession` must be the accession of a run whose reads the pipeline downloads before processing them as those of the other runs, from the source the accession names:

- an INSDC run (SRR, ERR or DRR followed by digits, from the SRA, ENA or DDBJ): downloaded from the SRA (see [SRA runs](#sra-runs))
- a run of [NODE](https://www.biosino.org/node), the National Omics Data Encyclopedia (OER followed by digits, e.g. `OER00373782`, or its short form `OER373782`): its FASTQ files, downloaded from NODE (see [NODE runs](#node-runs))
- a run of the [GSA](https://ngdc.cncb.ac.cn/gsa/), the Genome Sequence Archive of the CNCB-NGDC (CRR followed by digits, e.g. `CRR1310237`): its FASTQ files, downloaded from the GSA (see [GSA runs](#gsa-runs))

Any other accession is an error at startup. The sources, their servers and their limits are listed in [Download sources](downloads.md). The samples enter the pipeline by the source of their runs, otherwise in the samplesheet order: first those with local runs only (given by their FASTQ files, preprocessed while the others download), then those with SRA runs, then those with NODE runs, then those with GSA runs, a sample going by its slowest source (e.g. a sample with a local and a NODE run goes with the NODE ones). With `--download_max_parallel auto` this delays the NODE and GSA downloads until the SRA samples have entered (they can overlap the last SRA downloads); with a number, the limit is per source, so the NODE and GSA downloads start at once, alongside the SRA ones. Runs given by accession and runs given by their FASTQ files can be in the same samplesheet, and in the same sample:

```csv title="samplesheet.csv"
sample,run_accession,instrument_platform,library_strategy,fastq_1,fastq_2
2612,SRR1553607,ILLUMINA,WGS,,
2612,lane1,ILLUMINA,WGS,2612_lane1_R1.fq.gz,2612_lane1_R2.fq.gz
2613,ERR5766181,ILLUMINA,WGS,,
0A001,OER00373782,ILLUMINA,AMPLICON,,
```

`instrument_platform` (and `library_strategy`, unless WGS) must still be given: they are not looked up (NODE, for one, calls "Metagenomic" studies that are 16S amplicons). Whether a run is single- or paired-end is known from its downloaded reads. Each accession can be given only once.

#### SRA runs

Each run is downloaded as its SRA file, found with NCBI's locate API, the service of `prefetch`:

- by default the full SRA file, from the AWS Open Data bucket of the SRA, with the original base qualities
- with `--sra_lite`, the SRA lite file, from NCBI's own server: a third to two thirds of the size, so faster to download and convert, but without the base qualities (every base of a read gets Q30, or Q3 if the read did not pass the filter of the instrument). Quality filtering and trimming then do nothing, and the QC reports of these reads are not meaningful

The file is downloaded by aria2c in `--sra_download_streams` parallel connections (default 8, at most 16, the limit of aria2c per server; 16 in `zellerlab_shark` and `zellerlab_alice`, the fastest that aria2c can open in tests from their compute nodes), resumed and retried when they break or stall, and checked against the size and md5 given by NCBI. With a number, at most `--download_max_parallel` runs are downloaded at a time (from each source: the SRA, NODE and the GSA), so that the connections open at a time are at most the streams times this. With `--download_max_parallel auto` (the default) the runs instead enter the pipeline as fast as the samples before them are preprocessed: each run takes a token from the start of its download, all the runs of a sample (merged together with `--perform_runmerging`) entering together as soon as one token is free, and the sample gives them back once its reads are ready for profiling (after run merging and PathSeq-T2T), or once it is left out because one of its tasks failed and was ignored. There are as many tokens as the cluster executor's `queueSize` (100 in `zellerlab_shark`, 1000 in `zellerlab_alice`), the jobs that Nextflow keeps in the cluster's queue: the runs beyond them could only wait. The downloads are then not limited to a number at a time, so that they keep up with the rest of the pipeline without downloading far ahead of it. The SRA file is then converted to gzipped FASTQ with `fasterq-dump --split-3 --skip-technical`: the reads of a paired-end run left without their mate are dropped (their number is in the log of fasterq-dump). The compute nodes need access to the internet.

#### NODE runs

The public FASTQ files of each run (`.fq` or `.fastq`, gzipped or not) are found with the API of NODE's website, downloaded over HTTPS (`NODE_FETCH`, `bin/node_fetch.sh`), checked against the size and md5 given by NODE, and gzipped if they were not. A run with one FASTQ file is single-end; with two, paired-end, if their names differ only in a 1 and a 2 (e.g. `x.R1.fq.gz` and `x.R2.fq.gz`), the file with the 1 being the first mate. A run that is not found or not public, or with no FASTQ file, more than two, or two that are not named as mates, fails without retries. A file of the right size whose md5 is not the one given by NODE is downloaded again: with the same md5 twice it is the file as NODE serves it, kept with a warning and listed in `downloaded_reads/node_md5_mismatches.tsv` (sample, run, file, NODE data accession, size, the md5 given by NODE and the md5 downloaded; only if there are any); with another md5, the download fails and is retried. NODE's server does not serve parts of a file, so each file is downloaded in one connection (`--sra_download_streams` does not apply), and a broken download starts again from the beginning; the speed is low from Europe (0.3-3 MB/s per file in a test), so more runs in parallel (`--download_max_parallel`) make up for it. The reads are named as those of the SRA runs, `<run_accession>_{1,2}.fastq.gz` or `<run_accession>.fastq.gz`, with `run_accession` as given in the samplesheet, and `<run_accession>.node_files.tsv` lists the original names, NODE data accessions (OED), md5 given by NODE and md5 downloaded of the files.

#### GSA runs

The FASTQ files of each run (`.fastq.gz` or `.fq.gz`) are found in the `md5sum.txt` of its project (CRA, found with the search of the GSA's website) on the GSA's download server, downloaded over HTTPS (`GSA_FETCH`, `bin/gsa_fetch.sh`) by aria2c in 8 parallel connections per file (`ext.args`, below), resumed and retried when they break or stall, and checked against their md5: with another md5, the download fails and is retried. A run with one FASTQ file is single-end; with two, paired-end, named as the GSA does (`_f1` or `_r1` or `_1`, and `_r2` or `_2`). A run that is not found or not public, or whose files are not gzipped FASTQ (e.g. BAM or FASTA), fails without retries. The GSA is slow from Europe and refuses connections at times. The reads are named as those of the SRA runs, and `<run_accession>.gsa_files.tsv` lists the original names, project, sizes and md5 of the files.

#### Saving the downloaded reads


The downloaded reads are kept only in the work directory, unless `--save_downloaded_fastqs` is given: then they are saved under `downloaded_reads/<sample>/` (see [output docs](output.md#downloaded-reads)), with a `samplesheet.csv` of the downloaded runs of the sample pointing to them, to run the pipeline again on the saved reads without downloading them. The samplesheets of all the samples can be joined with

```bash
awk 'FNR > 1 || NR == 1' <outdir>/downloaded_reads/*/samplesheet.csv > samplesheet.csv
```

With `--large_scale`, the runs of each batch are downloaded by the run that processes it, and their files are deleted with the task directories of the batch once it is done; `--save_downloaded_fastqs` then needs a `--publish_dir_mode` that copies the files (`copy`, the default, `move` or `link`).

The options of the steps can be changed with `ext.args` in a custom config, e.g. the tries of aria2c (20 by default) and the options of fasterq-dump:

```groovy
process {
    withName: SRATOOLS_FETCH {
        ext.args = { "--streams ${params.sra_download_streams} --retries 50" }
    }
    withName: SRATOOLS_FASTERQDUMP {
        ext.args = '--skip-technical --min-read-len 50'
    }
    withName: NODE_FETCH {
        ext.args = '--retries 50'
    }
    withName: GSA_FETCH {
        ext.args = '--streams 16 --retries 50'
    }
}
```

### Full database sheet

zellerlab/flexprofiler supports multiple databases being classified/profiled against in parallel for each tool.
Databases can be supplied either in the form of a compressed `.tar.gz` archive of a directory containing all relevant database files or the path to a directory on the filesystem, except for cayman and gqlib, whose database is a gene catalogue fasta with its bwa index and an annotation file.

:::warning
zellerlab/flexprofiler does not provide any databases by default, nor does it currently generate them for you.
This must be performed manually by the user.
See the [databases documentation](databases.md) for details.
:::

The pipeline takes the paths and specific classification/profiling parameters of the tool of these databases as input via a comma-separated sheet.
The optional `db_type` column allows to use specific database/parameters against specific data types.
By specifying if a database is for short-or long-reads (or even both), the samples sequenced with Illumina are combined with the short-read databases and the samples sequenced with PacBio are combined with long-read databases.
If `db_type` is not provided, it is assumed the database and parameters are applicable for both short- and long-read data.
The runs also meet only the databases of the profilers of their `library_strategy`: IDTAXA for `AMPLICON` runs, the other profilers for `WGS` runs.
When at least one profiler is enabled (`--run_<tool>`), the pipeline stops before starting if an enabled profiler has no database in the sheet, if a run would not meet any database of the enabled profilers (it would be preprocessed but not profiled), or if an enabled profiler has no run to meet.
With no profiler enabled, the reads are only preprocessed.

:::warning
To allow user freedom, zellerlab/flexprofiler does not check for mandatory or the validity of non-file database parameters for correct execution of the tool - excluding options offered via pipeline level parameters!
:::

An example database sheet can look as follows.
Since the `db_type` column is missing, it is therefore assumed that the database and parameters are suitable for both short- and long-read data.
In the second example database sheet, the `db_type` column has been provided.
The valid options are `short`, `long` and `short;long`.

```csv
tool,db_name,db_params,db_path,annot_db_name,annot_db_path
motus4,db_mOTU,,/path/to/db_mOTU,,
cayman,GMGC10.human-gut.95nr.0.5.percent.prevalence,,/path/to/GMGC10.human-gut.95nr.0.5.percent.prevalence.fna.gz,cayman_v3,/path/to/GMGC10.human-gut.95nr.no-rare.0.5.percent.prevalence_all_v3_FINAL.csv
gqlib,GMGC10.human-gut.95nr.0.5.percent.prevalence,,/path/to/GMGC10.human-gut.95nr.0.5.percent.prevalence.fna.gz,emapper_v2.1.7,/path/to/GMGC10.human-gut.95nr.0.5pv.20230422.2101.sqlite3
```

```csv
tool,db_name,db_params,db_type,db_path,annot_db_name,annot_db_path
motus4,db_mOTU,,short,/path/to/db_mOTU,,
cayman,GMGC10.human-gut.95nr.0.5.percent.prevalence,,long,/path/to/GMGC10.human-gut.95nr.0.5.percent.prevalence.fna.gz,cayman_v3,/path/to/GMGC10.human-gut.95nr.no-rare.0.5.percent.prevalence_all_v3_FINAL.csv
```

Column specifications are as follows:

| Column      | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                |
| ----------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `tool`      | Profiling tool (supported by zellerlab/flexprofiler) that the database has been indexed for [required].                                                                                                                                                                                                                                                                                                                                                                    |
| `db_name`   | A unique name per tool for the particular database [required].                                                                                                                                                                                                                                                                                                                                                                                                             |
| `db_params` | Any parameters of the given classifier/profiler that you wish to specify that the classifier/profiling tool should use when profiling against this specific database. Can be empty to use classifier/profiler defaults. Must not be surrounded by quotes [required]. We generally do not recommend specifying parameters here that turn on/off saving of output files or specifying particular file extensions - this should be already addressed via pipeline parameters. |
| `db_type`   | An optional column to distinguish between short- and long-read databases. If the column is empty, the pipeline will assume all databases (and their settings specified in `db_params`!) will be applicable for both short and long read data. Possible values: `long`, `short`, or `short;long`. If the `db_type` column is missing from the database.csv, it will take the default value short;long                                                                       |
| `db_path`   | Path to the database. Can either be a path to a directory containing the database index files or a `.tar.gz` file which contains the compressed database directory with the same name as the tar archive, minus `.tar.gz`. For cayman and gqlib, the gene catalogue fasta, with its bwa index alongside [required].                                                                                                                                                                                                                                      |
| `annot_db_name` | Only for `cayman` and `gqlib` [required for them]: a name for the annotation in `annot_db_path`, unique per `tool` and `db_name`. To profile several annotations of the same gene catalogue, add one row for each with the same `db_name` and `db_path` and a different `annot_db_name`: the reads are aligned only once. Leave empty for the other tools. |
| `annot_db_path` | Only for `cayman` and `gqlib` [required for them]: the annotation file of the gene catalogue in `db_path` (`.csv` for cayman, `.bed` annotations are not supported, see [Cayman](databases.md#cayman); `.sqlite3` for gqlib). Leave empty for the other tools. |

:::tip
You can also specify the same database directory/file twice (ensuring unique `db_name`s) and specify different parameters for each database to compare the effect of different parameters during classification/profiling.
:::

zellerlab/flexprofiler will automatically decompress and extract any compressed archives for you.
The optional `db_type` column enables the use of specific databases or parameters for different data types.
By specifying if a database is for short-reads, long-reads, or both, Illumina samples are combined with short-read databases, while PacBio samples are combined with long-read databases.

:::tip
Click the links in the list below for short quick-reference tutorials how to generate download 'pre-made' and/or custom databases for each tool.
:::

The database paths (`db_path`) for each tool are expected to contain:

- [**mOTUs v4**:](databases.md#motus4) the directory `db_mOTU/` that is downloaded via `motus4 downloadMGDB`.
  - Note that you must use `motus downloadMGDB` and if installed via `conda`, will be placed in a specific `site-package` directory in the conda environment. For more details see the [mOTUs database documentation](databases.md#motus4).
- [**Cayman**:](databases.md#cayman) the gene catalogue fasta, e.g. `GMGC10.human-gut.95nr.0.5.percent.prevalence.fna.gz`, with the index files created by `bwa index` (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`) in the same directory; `annot_db_path` is the annotation `.csv`.
- **gqlib**: the same gene catalogue fasta as cayman; `annot_db_path` is the gqlib `.sqlite3` database. The reads are aligned only once to each gene catalogue: all the cayman and gqlib rows with the same `db_name` and `db_path` share the alignment.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run zellerlab/flexprofiler --input samplesheet.csv --databases databases.csv --outdir <OUTDIR> -profile docker --run_<TOOL1> --run_<TOOL2>
```

This will launch the pipeline with the `docker` configuration profile.
See below for more information about profiles.

When running zellerlab/flexprofiler, every step and tool is 'opt in'.
To run a given classifier/profiler you must make sure to supply both a database in your `<database>.csv` and supply `--run_<profiler>` flag to your command.
Omitting either will result in the classification/profiling tool not executing.
If you wish to perform pre-processing (adapter clipping, run merging etc.) steps, these are also opt in with a `--perform_<step>` flag (the amplicon primer trimming is on by default), and the merged profile tables with `--run_profile_standardisation`.
In some cases, the pre- and post-processing steps may also require additional files. Please check the parameters tab of this documentation for more information.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.
Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run zellerlab/flexprofiler -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

### Sequencing quality control

[`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your reads.
It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences.
zellerlab/flexprofiler runs by default [`falco`](https://github.com/smithlabcode/falco), a faster drop-in replacement of FastQC with much lower memory use; FastQC can be used instead with `--preprocessing_qc_tool fastqc`.

### Preprocessing Steps

zellerlab/flexprofiler offers the following preprocessing steps for raw sequencing reads:

- [**Paired-end read repair**](#paired-end-read-repair): correctly pair read order in PE files that have become unpaired.
- [**Read processing**](#read-processing): adapter clipping and pair-merging.
- [**Host read-removal**](#host-read-removal): removal of reads aligning to reference genome(s) of a host.
- [**Run merging**](#run-merging): concatenation of multiple FASTQ chunks/sequencing runs/libraries of a sample.

:::info
You can save the 'final' reads used for classification/profiling from any combination of these steps with `--save_analysis_ready_fastqs`.
:::

#### Paired-end read repair

If sequencing files are processed with tools that are not PE-aware, reads may become unpaired (that is, not in the same order) across PE files.
This breaks almost every PE tool, so PE repair is done using [BBMap's repair.sh](https://github.com/BioInfoTools/BBMap/blob/master/sh/repair.sh) BEFORE any other step when `--perform_repair_pe_order` is set.
This is also before FASTQC raw is run, because with incorrectly paired reads the FASTQC output is nonsensical.

:::info
Paired-end repair applies only to short reads.
:::

#### Read Processing

Raw sequencing read processing in the form of adapter clipping and paired-end read merging can be activated via the `--perform_shortread_qc` flag. For PacBio reads, `--perform_longread_qc` turns on their quality filtering (VSEARCH and BBDuk).

It is highly recommended to run this on raw reads to remove artifacts from sequencing that can cause false positive identification of taxa (e.g. contaminated reference genomes) and/or skews in taxonomic abundance profiles.
If you have public data, normally these should have been corrected for, however you should still check that these steps have indeed been already performed.

The short reads are preprocessed with [`fastp`](https://github.com/OpenGene/fastp).
The single-end 454 reads (`LS454`) are also trimmed at their end (`--cut_tail`, up to the first window of 10 bases of mean quality 20): those of the SRA have the low-quality tail, full of Ns, that the 454 software clips, for which fastp would discard whole reads.

For adapter clipping, you can either rely on the default adapter sequences of fastp, or supply your own adapters (`--shortread_qc_adapter1` and `--shortread_qc_adapter2`)
By default, paired-end merging is not activated.
In this case paired-end 'alignment' against the reference databases is performed where supported, and if not, supported pairs will be independently classified/profiled.
If paired-end merging is activated you can also specify whether to include unmerged reads in the reads sent for classification/profiling (`--shortread_qc_mergepairs` and `--shortread_qc_includeunmerged`).
You can also turn off clipping and only perform paired-end merging, if requested.
This can be useful when processing data downloaded from the ENA, SRA, or DDBJ (`--shortread_qc_skipadaptertrim`).
fastp filters the reads by length, as set by `--shortread_qc_minlength`.
Performing length filtering can be useful to remove short (often low sequencing complexity) sequences that result in unspecific classification and therefore slow down runtime during classification/profiling, with minimal gain.

You can optionally save the resulting processed reads with `--save_preprocessed_reads`.

#### Host-Read Removal

Removal of possible-host reads from FASTQ files prior classification/profiling can be activated with `--perform_shortread_hostremoval` (short reads only).

Host-removal can be useful for runtime optimisation and reduction in misclassified reads.
It is not always necessary to report classification of reads from a host when you already know the host of the sample, therefore you can gain a run-time and computational advantage by removing these prior typically resource-heavy classification/profiling with more efficient methods.
Furthermore, particularly with human samples, you can reduce the number of false positives during classification/profiling that occur due to host-sequence contamination in reference genomes on public databases.

zellerlab/flexprofiler currently offers host-removal via alignment against a reference genome with Bowtie2 for short reads, and the use of the unaligned reads for downstream classification/profiling.
For paired-end short reads, the two mates are aligned separately and a pair is removed if either mate aligns to the host, as recommended by [Forbes et al. 2025](https://doi.org/10.1016/j.crmeth.2025.101218).

You can supply your reference genome in FASTA format with `--hostremoval_reference`.
You can also optionally supply a directory containing pre-indexed Bowtie2 index files with `--shortread_hostremoval_index`, however zellerlab/flexprofiler will generate these for you if necessary.
Pre-supplying the index directory or files can greatly speed up the process, and these can be re-used.

:::tip
If you have multiple taxa or sequences you wish to remove (e.g., the host genome and then also PhiX - common quality-control reagent during sequencing) you can simply concatenate the FASTAs of each taxa or sequences into a single reference file.
:::

#### PathSeq-T2T host filtering (low-biomass samples)

For human samples with few microbial reads, such as tumour or blood whole-genome sequencing, a single alignment to the host genome leaves enough human reads to cause false microbial calls.
`--pathseq_t2t` replaces the host removal with the PathSeq-T2T host filtering of [Dohlman et al. 2026](https://doi.org/10.1016/j.cell.2026.04.015): alignment to GRCh38, GATK PathSeqFilterSpark (quality, complexity, host k-mer and duplicate filters), and alignment to T2T-CHM13.
It needs the bwa indexes (or FASTAs) of GRCh38 and T2T-CHM13 (for RNA-seq, the STAR index of GRCh38 instead of its bwa index, with `--pathseq_t2t_grch38_aligner star`) and the GATK PathSeq host files, accepts only Illumina `WGS` FASTQ, and cannot be combined with `--perform_shortread_hostremoval`, `--shortread_qc_dedup` or `--shortread_qc_mergepairs`, nor with `--run_cayman` or `--run_gqlib`.
With `--perform_shortread_qc` (set by the `zellerlab_pathseq_t2t` profiles), fastp trims the adapters before the filtering, without its quality filters, which PathSeqFilterSpark replaces.
It runs after run merging, so that with `--perform_runmerging` the duplicates are removed over the whole sample.
See [the PathSeq-T2T page](pathseq_t2t.md) for the references, the outputs, and the differences from the upstream implementation.

#### Run Merging

For samples that may have been sequenced over multiple runs, or for FASTQ files split into multiple chunks, you can activate the ability to merge across all runs or chunks with `--perform_runmerging`.
For more information how to set up your input samplesheet, see [Multiple runs of the same sample](#multiple-runs-of-the-same-sample).
Activating this functionality will concatenate the FASTQ files with the same sample name _after_ the optional preprocessing steps and _before_ classification/profiling.
All runs of a sample must have the same pairing type (single- or paired-end), unless pairs are merged during preprocessing (`--perform_shortread_qc --shortread_qc_mergepairs`, or, for `AMPLICON` runs, `--amplicon_pair_handling` other than `none`), otherwise the pipeline stops with an error.
The `WGS` and `AMPLICON` runs of a sample (`library_strategy` column) are never merged together: they are merged separately, into the runs `merged_WGS` and `merged_AMPLICON` of the sample, and a sample with a single run of a strategy keeps its `run_accession`.

You can optionally save the FASTQ output of the run merging with the `--save_runmerged_reads`.

#### Classification and Profiling

The following sections provide tips and suggestions for running the different classification and profiling tools _within the pipeline_.
For advice and/or guidance whether you should run a particular tool on your specific data, please see the documentation of each tool!
An important distinction between the different tools in included in the pipeline is classification versus profiling.
For advice as to which tool to run in your context, please see the documentation of each tool.

##### IDTaxa

IDTAXA (DECIPHER) classifies 16S amplicon reads, the samples with `AMPLICON` in the `library_strategy` column of the samplesheet, against a training set. Turn it on with `--run_idtaxa` and an `idtaxa` row in the database CSV, with `db_path` a training set as distributed with DECIPHER (`.RData`).

The database CSV can list several training sets, e.g. the GTDB release matching the taxonomy of the mOTUs version used for the WGS samples (R207 for mOTUs 3.x, with its GTDB metadata of 3.0.2 and 3.1.0; R220 for mOTUs 4.0, used by `--run_motus4`; R226 for mOTUs 4.1), a newer GTDB release, or SILVA. By default all the `idtaxa` rows are used. To use only some of them, list their `db_name` with `--idtaxa_db_names`, e.g. `--idtaxa_db_names gtdb_r220_motus4.0` or `--idtaxa_db_names gtdb_r220_motus4.0,silva_r138_2`. This way the paths are set once in the database CSV:

```csv title="databases.csv"
tool,db_name,db_params,db_path
idtaxa,gtdb_r220_motus4.0,,/path/to/GTDB_r220.RData
idtaxa,gtdb_r232,,/path/to/GTDB_r232-mod.RData
idtaxa,silva_r138_2,,/path/to/SILVA_SSU_r138_2-mod.RData
```

The `db_name` also names the output files and directories, so it is worth stating the release in it, and the mOTUs version sharing its taxonomy (e.g. `gtdb_r220_motus4.0`).

The amplicon reads are first preprocessed as the other reads of their read type (short reads: `--perform_shortread_qc` etc.), then by the amplicon preprocessing: the primers of each amplicon run are found with PIMENTO and trimmed with cutadapt (`--perform_amplicon_primertrimming`, on by default), and the read pairs are made into single sequences (`--amplicon_pair_handling`, see below). The amplicon reads are not host-removed.

PacBio amplicon reads (`PACBIO_SMRT`, e.g. full-length 16S, as FASTQ of HiFi reads) are preprocessed following the best practice for full-length 16S (Callahan et al. 2019, https://doi.org/10.1093/nar/gkz569, and PacBio's pb-16S-nf):

- With `--perform_longread_qc`, the reads with more than 10 expected errors (about 0.7% of a full-length 16S; relaxed from the 2 of Callahan et al. 2019, as IDTAXA classifies single reads and tolerates a few errors) or with Ns are removed with vsearch (`--fastq_maxee 10 --fastq_maxns 0`), then those with a base of quality below 3 with BBDuk (`mbq=3`), as by `filterAndTrim(maxN = 0, minQ = 3)` in Callahan et al. 2019 (HiFi reads need neither adapter nor quality trimming).
- PacBio reads are sequenced from either end of the amplicon, so, to find their primers with PIMENTO, they are first oriented with `vsearch --orient` against reference sequences of their gene, in its orientation (`--amplicon_orient_reference`, required for long-read AMPLICON runs unless the primers are given). A few diverse sequences are enough, as only the strand is found (e.g. a 16S of a few bacterial phyla and an archaeon, or a 16S database such as GTDB `ssu_all`); the reads that cannot be oriented (not of the gene of the reference) are dropped. The oriented reads are then searched as single-end reads (`--merged`), with the full-length 16S primers of PacBio, also used for Kinnex 16S (27F `AGRGTTYGATYMTGGCTCAG` and the 19-nt 1492R `RGYTACCTTGTTACGACTT`, PacBio PN 101-599-700), added to the PIMENTO standard library (`--amplicon_pimento_primers_pacbio`). The PIMENTO library has not them: PIMENTO would find in their place its 27F and 1492modR, by fuzzy matching, but 1492modR is 3 bases longer than the end of the reads, and cutadapt, which requires the primers of the long reads in full, would discard nearly all the reads.
- The primers can instead be given, for all the AMPLICON runs, with `--amplicon_primer_fwd` and `--amplicon_primer_rev` (e.g. PacBio's full-length 16S primers: `--amplicon_primer_fwd AGRGTTYGATYMTGGCTCAG --amplicon_primer_rev RGYTACCTTGTTACGACTT`): PIMENTO and the orientation are skipped.
- The primers are trimmed as a pair, both required in full (cutadapt linked adapter): the reads without both primers (truncated or chimeric) are discarded. The reads are written in the orientation of the forward primer (`--revcomp`), and only those of 1000-1600 bp after trimming are kept (full-length 16S). For shorter amplicons change the length window, keeping the primers argument:

```groovy
process {
    withName: CUTADAPT_LINKED {
        ext.args = { "-g '${meta.primer_linked}' --revcomp --discard-untrimmed -m 200 -M 600" }
    }
}
```

The read counts give the reads after each step (`longread_qc_input_reads`, `longread_qc_reads`, `oriented_reads`, `primer_trimmed_reads`).

:::warning
The primer detection has some limitations, so check `amplicon_primers/primers.tsv` and the read counts (`primer_trimmed_reads`, `readthrough_trimmed_reads`):

- PIMENTO reports a primer only if it is at the start of more than 60% of the reads of a mate (`-m 0.60`). In short-read libraries ligated in both orientations, with 40-60% of the pairs flipped (e.g. 50/50), neither primer passes in either mate: no primer is found and the run is not trimmed, as a run without primers. The threshold can be lowered with `ext.args` (e.g. `withName: PIMENTO_STD { ext.args = { meta.single_end ? '--merged -m 0.4' : '-m 0.4' } }`), at the risk of finding primers that are not there, or the primers can be given (`--amplicon_primer_fwd`, `--amplicon_primer_rev`).
- Single-end reads are searched with `--merged`, as if they spanned the whole amplicon: the forward primers at the start of the reads, the reverse primers at their end. In single-end reads shorter than the amplicon only the forward primer is found, so the reads running past the end of the amplicon keep the reverse complement of the reverse primer, and the adapter after it (removed by fastp only if it detects it, in files of at least 10000 reads). Single-end reads starting with the reverse primer (sequenced in the other orientation) are not recognised either.
- The reverse primer of a library cannot be deduced from the forward primer: the PIMENTO standard library has several reverse primers per region (V3-V4: 805R, 806R, 806BR, 785R, 798R), some of them binding inside the amplicon of the others.

:::

IDTAXA classifies single sequences, so at the end of the amplicon preprocessing (after primer trimming, before run merging) the pairs of paired-end reads are merged if their mates overlap. The other pairs are handled as set by `--amplicon_pair_handling`:

- `merged_plus_joined` (default): vsearch merges the overlapping pairs and joins the others with a padding of Ns (R1, `NNNNNNNN`, reverse complement of R2). Each pair is classified once, as one sequence.
- `merged_plus_unmerged`: fastp merges the overlapping pairs and keeps both mates of the others as separate sequences, so these pairs count twice in the profile.
- `none`: the pairs are kept as they are, e.g. to save the trimmed pairs with `--save_analysis_ready_fastqs` for another tool. IDTAXA cannot be run then.

Single-end and long reads are classified as they are. The analysis-ready reads of the amplicon runs are those after pair handling.

With `--run_profile_standardisation`, the profiles of the samples are merged, for each training set, into one Parquet file of the lineages assigned in each sample (see [Merged profiles](output.md#merged-profiles)). The counts at a rank (e.g. the genus) are the sums of those of the lineages cut at that rank (`ranks` gives the rank of each level of a lineage), the lineages not reaching it being unassigned at that rank.

The confidence threshold of IdTaxa is set with `--idtaxa_threshold` (default 40, as in vknight; DECIPHER suggests 60 for very high, 50 for high and 40 for moderate confidence). IdTaxa classifies both strands of the short reads (`strand = 'both'`, the DECIPHER default), as they can be in either orientation, and only the top strand of the long reads, oriented as the gene by the primer trimming (by vsearch, or by cutadapt with the primers given; both strands without `--perform_amplicon_primertrimming`). The strand is changed with `ext.strand` in a custom config; the vsearch and fastp options with `ext.args`:

```groovy
process {
    withName: IDTAXA_CLASSIFY {
        ext.strand = { meta.type == 'long' ? 'top' : 'both' }
    }
    withName: VSEARCH_MERGEJOIN {
        ext.args = '--fastq_allowmergestagger --fastq_minovlen 20'
    }
}
```

Keep the strand `both` for short-read libraries with reads in both orientations.

##### Kraken2

To run Kraken2, specify `--run_kraken2` and give `kraken2` rows in the database sheet, with the directory of the database (the `hash.k2d`, `opts.k2d` and `taxo.k2d` files, or a `.tar.gz` of them) as `db_path`.
By default all the `kraken2` rows are used: to use only some of them, list their `db_name` with `--kraken2_db_names`, e.g. `--kraken2_db_names pluspf`, as `--idtaxa_db_names` does for IDTAXA.
The options of a database (`db_params`) default to `--report-minimizer-data`, with `--confidence 0.15` added with `--pathseq_t2t`, as in PathSeq-T2T ([Dohlman et al. 2026](https://doi.org/10.1016/j.cell.2026.04.015)), which used the [PlusPF database of 2024-06-05](https://benlangmead.github.io/aws-indexes/k2): give other options in `db_params` to replace them (not with `--pathseq_t2t`, which uses its own options and rejects the `db_params` of the kraken2 databases).
With `--pathseq_t2t`, the reads left without their mate are classified too, on their own, and added to the pairs in the merged tables.
With `--run_profile_standardisation`, the reports are merged into tables of reads per taxon (see [the output documentation](output.md#kraken2)).
The PlusPF database needs about 80 GB of memory: `KRAKEN2_KRAKEN2` asks for 128 GB.

##### Bracken

The Kraken2 reports are re-estimated with [Bracken](https://ccb.jhu.edu/software/bracken/) by default when `--run_kraken2` is set (`--run_bracken` defaults to `--run_kraken2`); turn it off with `--run_bracken false`, e.g. for a database without the k-mer distributions.
Bracken redistributes the reads that Kraken2 assigns above a rank (species by default) to the taxa of that rank, with the k-mer distribution of the read length in the directory of each `kraken2` database (`database<read_len>mers.kmer_distrib`), which needs no row of its own in the database sheet.
The [prebuilt Kraken2 databases](https://benlangmead.github.io/aws-indexes/k2), such as PlusPF, include them for reads of 50 to 300 bp; for another database, make them with `bracken-build` (see [the database documentation](databases.md#kraken2)).
The options are the defaults of Bracken (`-r 100 -l S -t 10`: read length, rank and minimum reads of a taxon before the re-estimation): set them with `ext.args` in a custom config, e.g. for 150 bp reads:

```groovy
process {
    withName: BRACKEN_BRACKEN {
        ext.args = '-r 150'
    }
}
```

A sample with no reads at the rank (none classified, or all its taxa below the threshold) has no taxa, instead of failing.
With `--pathseq_t2t`, the reports of the reads left without their mate are re-estimated on their own too, and added to the pairs in the merged table.

##### mOTUs v4

mOTUs v4 has a number of breaking changes compared to v3, in particular:

- The taxonomy is based on GTDB and not NCBI
- Many command line options have been removed

To run mOTUs v4, you need to specify the parameter `--run_motus4`.
You also need to provide appropriate databases (see the [database documentation](databases.md) for details).
The parameter `--motus4_rename_reads` is useful when working with paired-end reads with a `/1` and `/2` suffix in the read names.
mOTUs v4 expects the reads in a pair to have identical names, so this steps renames all the reads accordingly removing the suffixes.

##### mOTUs v3

To run mOTUs v3, you need to specify the parameter `--run_motus3`.
You also need to provide appropriate databases (see the [database documentation](databases.md) for details).

##### Cayman

To run cayman, you need to specify the parameter `--run_cayman`.
You also need to provide appropriate databases (see the [database documentation](databases.md) for details).
The reads are aligned to the gene catalogue with `bwa mem`, and the profiling library used by cayman, gqlib, is run directly on the alignment, as `cayman profile` does: only the cayman `.csv` annotations are supported.

##### gqlib

To run gqlib, you need to specify the parameter `--run_gqlib`.
You also need to provide appropriate databases (see the [database documentation](databases.md) for details).
gqlib counts the reads aligned to each gene of a gene catalogue and summarises the counts for each functional category of its annotation database (e.g. KEGG orthologs, CAZy, COG categories, GO terms).
The reads are aligned to each gene catalogue only once, and the alignment is shared by cayman and gqlib and by all the annotations of the catalogue.
The alignments can be saved with `--save_bwa_alignments`.
The reads are counted as by [gffquant](https://github.com/cschu/gff_quantifier) in [nevermore](https://github.com/cschu/nevermore) (`--mode genes --ambig_mode 1overN`, alignment identity >= 97% and length >= 45 bp): see [how gqlib and cayman count the reads](output.md#how-gqlib-and-cayman-count-the-reads) for the counting model and the metrics in the count tables.

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version.
When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since.
To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull zellerlab/flexprofiler
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data.
This ensures that a specific version of the pipeline code and software are used when you run your pipeline.
If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [zellerlab/flexprofiler releases page](https://github.com/zellerlab/flexprofiler/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`).
Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`.
Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future.
For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time.
For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`.
This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test_<tool_name>` and `test_all`
  - Profiles with a complete configuration for the automated tests of one tool or of all the tools, run with [nf-test](https://www.nf-test.com/) (`nf-test test --tag pipeline --profile +docker`)
  - The paths to the test data are relative to the directory where nf-test runs the pipeline, so these profiles work only in nf-test
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline.
Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously.
For input to be considered the same, not only the names must be identical but the files' contents as well.
For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command).
See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests.
Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original).
If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool.
By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects.
However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/usage/configuration#updating-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/usage/configuration#customising-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter.
You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session.
The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
