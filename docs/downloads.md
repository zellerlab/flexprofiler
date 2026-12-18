# zellerlab/flexprofiler: Download sources

With `--download_reads`, a run can be given by its accession instead of its FASTQ files: leave `fastq_1` and `fastq_2` empty and put the accession in `run_accession`. The pipeline recognises the source from the accession and downloads the reads; any other accession is an error at startup. See [Runs downloaded from the SRA, NODE or the GSA](usage.md#runs-downloaded-from-the-sra-node-or-the-gsa) for the samplesheet and the options.

## Supported sources

| Accession (regex) | Example                                                    | Source                                                                   | What you get                                                                                        |
| ----------------- | ---------------------------------------------------------- | ------------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------- |
| `^[SED]RR[0-9]+$` | `SRR1553607` (SRA), `ERR5766181` (ENA), `DRR000001` (DDBJ) | SRA, ENA or DDBJ (all downloaded from the SRA)                           | the reads of the run with their original base qualities, or without them with `--sra_lite` (faster) |
| `^OER[0-9]+$`     | `OER00373782`, `OER373782`                                 | [NODE](https://www.biosino.org/node) (National Omics Data Encyclopedia)  | the FASTQ files of the run as submitted to NODE                                                     |
| `^CRR[0-9]+$`     | `CRR1310237`                                               | [GSA](https://ngdc.cncb.ac.cn/gsa/) (Genome Sequence Archive, CNCB-NGDC) | the FASTQ files of the run as submitted to the GSA                                                  |

Whether a run is single- or paired-end is found from its downloaded reads. `instrument_platform` and `library_strategy` must still be given in the samplesheet: they are not looked up (NODE, for one, calls some 16S amplicon studies "Metagenomic"). The downloaded reads can be kept with `--save_downloaded_fastqs` (see [output docs](output.md#downloaded-reads)).

The samples whose reads are already local enter the pipeline first, then those with SRA runs, then those with NODE runs, then those with GSA runs.

## SRA, ENA and DDBJ

- Runs of the ENA (`ERR`) and DDBJ (`DRR`) are mirrored by the SRA, and downloaded from it.
- By default the full file of the run is downloaded, with the original base qualities. With `--sra_lite`, the smaller SRA lite file is downloaded instead (a third to two thirds of the size), but its reads have no real base qualities: quality filtering and trimming do nothing, and the QC reports are not meaningful.

## NODE

- Only public runs can be downloaded.
- A run must have one FASTQ file (single-end), or two named as the two mates of a paired-end run, differing only in a 1 and a 2 (e.g. `x.R1.fq.gz` and `x.R2.fq.gz`). A run with more files (e.g. one per lane) cannot be downloaded.
- Downloads are slow from Europe (0.3-3 MB/s per file in a test): allow for hours on large studies, and download more runs at a time (`--download_max_parallel`) to make up for it.
- The files are downloaded through NODE's website, not through a documented interface: if NODE changes its website, the downloads may break.

## GSA

- Only public runs can be downloaded (`CRR` accessions, not the controlled-access `HRR` ones).
- A run must have gzipped FASTQ files: one (single-end), or two (paired-end), named as the GSA does (e.g. `CRR1310237_f1.fq.gz` and `CRR1310237_r2.fq.gz`). Runs submitted as BAM or FASTA, and those of the first projects, with files named otherwise (`CRD...`), cannot be downloaded.
- Downloads are slow from Europe, and the servers refuse connections at times: they are retried, and resumed.
- The project of a run is found with the search of the GSA's website, not through a documented interface: if the GSA changes its website, the downloads may break.

## Not supported

- other archives, e.g. [MG-RAST](https://www.mg-rast.org/): download the reads yourself and give them with `fastq_1` and `fastq_2`
- controlled-access data (e.g. dbGaP, restricted NODE files, or the GSA for human data, `HRR` accessions)
- accessions of projects, studies, experiments or samples (e.g. `PRJNA...`, `SRP...`, `OEP...`): give each run by its run accession

A run that cannot be downloaded (not found, not public, or not in a supported form) stops the pipeline with an error naming it.
