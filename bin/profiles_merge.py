#!/usr/bin/env python3
"""Merge the per-sample profiles of a profiler into one Parquet file, the rows of the samples stacked.

usage: profiles_merge.py <tool> <sheet.tsv> <output.parquet> <summary.json>

<tool> is one of: motus4, motus3, kraken2, bracken, idtaxa, gqlib, cayman, star.

<sheet.tsv> has one line per profile, without a header, separated by tabs: the sample, whether the profile is of the
singletons of the sample (true or false: the reads left without their mate by --pathseq_t2t, profiled apart by Kraken2
and Bracken), and the path of the profile.

The output has the rows of the profiles as the tool wrote them, with the column `sample` first (then `singletons`, for
Kraken2 and Bracken). Nothing is added, summed or removed: rows that the tool writes with zeros are kept, and a sample
whose profile has no rows has no rows in the output. The columns are those of the header of the profiles, or, for the
files without a header, named after the documentation of the tool:
- motus4, motus3: the columns of the header, the last one (named after the sample) renamed count (integer)
- kraken2, bracken (the Kraken2-style report of Bracken): percent_fragments, fragments_clade, fragments_taxon,
  [minimizers, distinct_minimizers], rank, taxid, name (indented by 2 spaces per level of the taxonomy). A read pair
  is one fragment
- idtaxa: lineage, ranks, count
- gqlib, cayman: feature (or gene), then the count columns, as decimals with 5 digits after the point (as written by
  the tools). A column missing from some profiles (gqlib writes the combined_ columns only for the samples with
  ambiguous reads) is null for them
- star (ReadsPerGene.out.tab): gene_id, unstranded, forward, reverse, the 4 summary lines (N_unmapped, ...) first

<summary.json> has the number of samples (total_samples), the number of samples with empty profiles
(samples_with_empty_profiles: no rows, or a header only, e.g. no feature detected; they have no rows in the output) and
their names (empty_profile_samples). For Kraken2 and Bracken, the same for the singletons profiles, under singletons.

The profiles are scanned lazily and streamed to the output, and the summary is read back from the output with the
streaming engine too, so that the memory used does not grow with the number of samples. The rows are sorted by
sample (singletons last), then as in the profile.

The code is in two parts: the formats of the profilers (one class per format, registered in PROFILERS), and the merge,
shared by all of them.
"""

import json
import sys

import polars as pl


def scan(path, **options):
    """A tab-separated profile, all the values as strings, exactly as written."""
    return pl.scan_csv(
        path,
        separator="\t",
        infer_schema=False,
        quote_char=None,
        empty_string_is_null=False,
        raise_if_empty=False,
        **options,
    )


# ---------------------------------------------------------------------------------------------------------------------
# The formats of the profilers
# ---------------------------------------------------------------------------------------------------------------------


class Profiler:
    """The format of the profiles of a tool. A subclass defines scan, and overrides the rest if needed."""

    # whether the profiles can be of the singletons of a sample (the `singletons` column of the output)
    singletons = False
    # the columns that are not strings, and their types
    types = {}
    # added to the error when values cannot be converted to their types: the options of the tool that cause it
    conversion_hint = ""

    def scan(self, path):
        """The rows of a profile, with named columns."""
        return scan(path)

    def merged_columns(self, columns):
        """The columns of the output, from those of all the profiles, in the order in which they are first seen."""
        return columns

    def column_type(self, column, feature_column):
        return self.types.get(column, pl.String)


class Motus4(Profiler):
    """A line of metadata starting with #, then the header. The last column, named after the sample, is renamed count.

    The counts are integers: mOTUs rounds them when it writes counts of inserts (mOTUs v4 by default, v3 with -c, as
    set in conf/modules.config). Relative abundances, and the NORM and base coverage modes, are written with decimals,
    which the merge rejects."""

    types = {"count": pl.Int64}
    conversion_hint = (
        "The mOTUs counts must be integers, which mOTUs writes by default (v4) or with -c (v3), with the insert count "
        "modes: check the ext.args of MOTUS4_PROFILE and MOTUS3_PROFILE in your configuration (no relative abundances, "
        "NORM or base coverage count modes, CAMI or BIOM formats)."
    )

    def scan(self, path):
        profile = scan(path, comment_prefix="#")
        *_, sample_column = profile.collect_schema().names()
        return profile.rename({sample_column: "count"})


class Motus3(Motus4):
    """The lines of the version and of the command, then the header, starting with # (#mOTU...)."""

    def scan(self, path):
        profile = scan(path, skip_rows=2)
        feature_column, *_, sample_column = profile.collect_schema().names()
        return profile.rename({feature_column: feature_column.removeprefix("#"), sample_column: "count"})


class Kraken2Report(Profiler):
    """A Kraken2 report (or the Kraken2-style report of Bracken), without a header, with or without the minimizer
    columns. An empty report has no rows."""

    COLUMNS = ["percent_fragments", "fragments_clade", "fragments_taxon", "rank", "taxid", "name"]
    COLUMNS_MINIMIZERS = [
        "percent_fragments",
        "fragments_clade",
        "fragments_taxon",
        "minimizers",
        "distinct_minimizers",
        "rank",
        "taxid",
        "name",
    ]
    singletons = True
    types = {
        "percent_fragments": pl.Float64,
        "fragments_clade": pl.Int64,
        "fragments_taxon": pl.Int64,
        "minimizers": pl.Int64,
        "distinct_minimizers": pl.Int64,
        "taxid": pl.Int64,
    }

    def scan(self, path):
        profile = scan(path, has_header=False)
        names = profile.collect_schema().names()
        if not names:
            return profile
        columns_by_width = {len(columns): columns for columns in (self.COLUMNS, self.COLUMNS_MINIMIZERS)}
        if len(names) not in columns_by_width:
            raise ValueError(f"{path}: {len(names)} columns, not a Kraken2 report")
        return profile.rename(dict(zip(names, columns_by_width[len(names)])))

    def merged_columns(self, columns):
        # the minimizer columns in their place, null for the reports without them
        return self.COLUMNS_MINIMIZERS if "minimizers" in columns else self.COLUMNS


class Idtaxa(Profiler):
    types = {"count": pl.Int64}


class Gqlib(Profiler):
    """gqlib and cayman: the feature (or gene), then the count columns.

    The counts are written with 5 decimals (raw counts are fractional too: ambiguous reads are split among their
    genes). They are stored as decimals of the same scale, exactly as written, which compress better than floats (by
    about a quarter): the binary fraction of a float does not end where the decimal one does. 18 digits leave 13 for
    the integer part."""

    COUNT_TYPE = pl.Decimal(18, 5)

    def column_type(self, column, feature_column):
        return pl.String if column == feature_column else self.COUNT_TYPE


class StarReadsPerGene(Profiler):
    """ReadsPerGene.out.tab of STAR, without a header."""

    types = {"unstranded": pl.Int64, "forward": pl.Int64, "reverse": pl.Int64}

    def scan(self, path):
        return scan(path, has_header=False, new_columns=["gene_id", "unstranded", "forward", "reverse"])


PROFILERS = {
    "motus4": Motus4(),
    "motus3": Motus3(),
    "kraken2": Kraken2Report(),
    "bracken": Kraken2Report(),
    "idtaxa": Idtaxa(),
    "gqlib": Gqlib(),
    "cayman": Gqlib(),
    "star": StarReadsPerGene(),
}


# ---------------------------------------------------------------------------------------------------------------------
# The merge, shared by all the profilers
# ---------------------------------------------------------------------------------------------------------------------


def read_sheet(sheet):
    """The lines of the sheet, as dicts, sorted by sample (singletons last)."""
    entries = pl.read_csv(
        sheet,
        separator="\t",
        has_header=False,
        quote_char=None,
        schema={"sample": pl.String, "singletons": pl.Boolean, "path": pl.String},
    )
    duplicated = entries.filter(pl.struct("sample", "singletons").is_duplicated())
    if not duplicated.is_empty():
        raise ValueError(f"Duplicated samples: {', '.join(sorted(set(duplicated['sample'])))}")
    return list(entries.sort("sample", "singletons").iter_rows(named=True))


def typed_column(column, dtype, present):
    """A column of the output, of its type."""
    if column not in present:  # no profile has rows (e.g. all the Kraken2 reports empty)
        value = pl.lit(None)
    elif dtype in (pl.String, pl.Boolean):
        value = pl.col(column)
    else:
        # numbers can be padded with spaces (the percentages of Kraken2)
        value = pl.col(column).str.strip_chars(" ")
    return value.cast(dtype, strict=True).alias(column)


def write_summary(entries, output, singletons, summary):
    """The number of samples, and the samples with empty profiles (no rows in the output, read back from its sample
    columns), as JSON. The singletons profiles of Kraken2 and Bracken are counted apart."""
    keys = ["sample", "singletons"] if singletons else ["sample"]
    # streaming: the in-memory engine would load the whole sample column (billions of rows for a gene profile) before
    # taking its unique values
    with_rows = set(pl.scan_parquet(output).select(keys).unique().collect(engine="streaming").iter_rows())

    def counts(selected):
        empty = [entry["sample"] for entry in selected if tuple(entry[key] for key in keys) not in with_rows]
        return {
            "total_samples": len(selected),
            "samples_with_empty_profiles": len(empty),
            "empty_profile_samples": empty,
        }

    result = counts([entry for entry in entries if not entry["singletons"]])
    if singletons:
        result["singletons"] = counts([entry for entry in entries if entry["singletons"]])
    with open(summary, "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")


def main(tool, sheet, output, summary):
    if tool not in PROFILERS:
        sys.exit(f"unknown tool {tool}, expected one of {', '.join(PROFILERS)}")
    profiler = PROFILERS[tool]
    entries = read_sheet(sheet)
    if not profiler.singletons and any(entry["singletons"] for entry in entries):
        raise ValueError(f"{tool} has no singletons profiles")

    profiles = [profiler.scan(entry["path"]) for entry in entries]
    profile_columns = [profile.collect_schema().names() for profile in profiles]
    # the first column (the feature, gene, mOTU or taxon) must be the same in all the profiles
    feature_columns = {feature_column for feature_column, *_ in filter(None, profile_columns)}
    if len(feature_columns) > 1:
        raise ValueError(f"The profiles have different first columns: {', '.join(sorted(feature_columns))}")
    columns = profiler.merged_columns(list(dict.fromkeys(column for names in profile_columns for column in names)))
    feature_column, *_ = columns
    schema = {"sample": pl.String} | ({"singletons": pl.Boolean} if profiler.singletons else {})
    schema |= {column: profiler.column_type(column, feature_column) for column in columns}

    # the profiles stacked, the columns missing from some of them null
    merged = pl.concat(
        [
            profile.with_columns(sample=pl.lit(entry["sample"]), singletons=pl.lit(entry["singletons"]))
            for entry, profile in zip(entries, profiles)
            if profile.collect_schema().len() > 0
        ]
        # no profile has rows: no rows (the other columns, null, take the length of sample)
        or [pl.LazyFrame(schema={"sample": pl.String})],
        how="diagonal",
    )
    present = merged.collect_schema().names()
    typed = [typed_column(column, dtype, present) for column, dtype in schema.items()]
    try:
        merged.select(typed).sink_parquet(output)  # zstd, row groups sized by polars
    except (pl.exceptions.InvalidOperationError, pl.exceptions.ComputeError) as error:
        if profiler.conversion_hint:
            error.add_note(profiler.conversion_hint)
        raise
    write_summary(entries, output, profiler.singletons, summary)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    _script, tool, sheet, output, summary = sys.argv
    main(tool, sheet, output, summary)
