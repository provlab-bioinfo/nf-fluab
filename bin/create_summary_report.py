#!/usr/bin/env python3

"""
create_summary_report.py

Create an influenza analysis summary report for the nf-fluab pipeline.

Inputs:
1. all_consensus.fasta
2. report/all_consensus_report.tsv
3. (optional) typing/all_consensus.subtype.tsv
4. nextclade/ha_na_nextclade_report.tsv

Consensus FASTA headers use:

    >sample-segN|platform|SUBTYPE ref=ACCESSION|SUBTYPE

and, for segments 4 (HA), 6 (NA), and 7 (M), an additional field:

    >sample-segN|platform|SUBTYPE ref=ACCESSION|SUBTYPE type=TYPE

Example:

    >260611_S_N_030-barcode20-seg4|nanopore|H3N2 ref=PZ477390|H3N2 type=H3
    >260611_S_N_030-barcode20-seg7|nanopore|H3N2 ref=PV885526|H3N2 type=A

One row represents one sample/platform/segment-subtype combination.

The platform is included in the grouping key so that results from
different sequencing platforms are not combined.

Legacy consensus IDs without a platform field are also supported:

    >sample-segN|SUBTYPE ref=ACCESSION|SUBTYPE

For legacy IDs, platform is reported as "None".

Segment subtype (seg_subtype)
------------------------------

seg_subtype is extracted from the subtype field of the consensus ID:

    >sample-segN|platform|SUBTYPE

In the current pipeline, that subtype is the all-DB BLAST best-hit
subtype written into the consensus ID by consensus_filter_and_rename.py.

When the consensus ID subtype is missing ("None"), grouping depends on
whether the sample/platform is a coinfection (more than one non-None ID
subtype across its segments):

- Single infection (exactly one non-None ID subtype): the None segment
  is grouped into that one subtype's row.
- Coinfection (more than one non-None ID subtype): the None segment is
  kept as its own group (seg_subtype = "None"), not merged into a
  subtype row.

The consensus ID itself is not modified: segN_id still carries the
original ID (with "None" where applicable).

seg_subtype is used to group consensus segments.

seg_subtype_index is the 1-based ordinal of seg_subtype within each
sample/platform combination, assigned in sorted order.

Typing results (segN_typing, segN_typing_pident, segN_typing_qcov)
-------------------------------------------------------------------

Typing results are included for seg4 (HA), seg6 (NA), and seg7 (M).

segN_typing is taken from the "type=" field in the consensus FASTA
header when present:

    type=H3   (seg4)
    type=N2   (seg6)
    type=A    (seg7)

If the header has no "type=" field, the value falls back to the typing
report's subtype column when --typing-report is provided, and otherwise
to "None".

segN_typing_pident and segN_typing_qcov are taken from the typing report
(--typing-report) when it is provided; otherwise they are "None".

HA and NA type (HA_NA_type)
---------------------------

Derived from the HA (seg4) and NA (seg6) typing results:

- Influenza A: seg4_typing + seg6_typing
      e.g. H3 + N2 -> H3N2
- Influenza B: seg4_typing is the lineage
      (Victoria or Yamagata); seg6_typing is ignored.
- If only one typing result is available, that result is used.
- If neither is available, the value is "None".

Per-row genome coverage summary
--------------------------------

avg_genome_completeness and avg_genome_meandepth are arithmetic
means across all eight influenza segments.

Missing or non-numeric segment values count as zero. The denominator
is always eight.

Recovered and missing segments
-------------------------------

recovered_segments lists the segment numbers that have a non-missing
consensus ID (segN_id) for this sample/platform/seg_subtype
combination, semicolon-separated (e.g. "1;2;3;4;5;6;7;8").

missing_segments lists the segment numbers without a consensus ID,
semicolon-separated (e.g. "2;3;5").

When all eight segments are recovered, missing_segments is "None".
When no segments are recovered, both columns are "None".

Run-level provenance
--------------------

flu_db_ver and nf_fluab_ver are supplied on the command line and
written into every output row.

Nextclade results are included for seg4 (HA) and seg6 (NA).

The Nextclade short report is indexed by seg4_id and seg6_id.
The " ref=..." suffix is stripped before matching consensus IDs.
"""

import argparse
import csv
import re
from collections import defaultdict


MISSING_VALUE = "None"
MISSING_TOKENS = {"", "NA", "N/A", "NONE", "NULL", "NAN"}

SEGMENTS = ("1", "2", "3", "4", "5", "6", "7", "8")

TYPING_SEGMENTS = {"4", "6", "7"}
NEXTCLADE_SEGMENTS = {"4", "6"}

FLU_B_LINEAGES = {"Victoria", "Yamagata"}

CONSENSUS_COLUMNS = [
    "length",
    "numreads",
    "completeness",
    "meandepth",
]

COVERAGE_SUMMARY_METRICS = [
    "completeness",
    "meandepth",
]

TYPING_COLUMNS = [
    "typing",
    "typing_pident",
    "typing_qcov",
    #"typing_evalue",
]

NEXTCLADE_GENE_COLUMNS = {
    "HA": {
        "HA_clade": "clade",
        "HA_subclade": "subclade",
        "HA_nextclade_qc.overallStatus": "nextclade_qc.overallStatus",
    },
    "NA": {
        "NA_clade": "clade",
    },
}


def get_gene_for_segment(segment):
    """Map segment number to gene name for Nextclade lookup."""

    if segment == "4":
        return "HA"
    if segment == "6":
        return "NA"
    return None


def get_nextclade_output_columns(segment):
    """Return full output column names for Nextclade fields on a segment."""

    gene = get_gene_for_segment(segment)
    if not gene:
        return []

    prefix = f"seg{segment}"
    mapping = NEXTCLADE_GENE_COLUMNS.get(gene, {})
    return [f"{prefix}_{suffix}" for suffix in mapping.values()]


def is_missing(value):
    """Return True when a value is empty or represents a missing placeholder."""

    if value is None:
        return True

    return str(value).strip().upper() in MISSING_TOKENS


def normalize_missing(value, default=MISSING_VALUE):
    """Normalize missing placeholders to MISSING_VALUE ('None')."""

    if is_missing(value):
        return default

    return str(value).strip()


def normalize_seq_id(value):
    """Return the bare sequence ID without the reference suffix."""

    if is_missing(value):
        return ""

    return str(value).strip().split(None, 1)[0]


def parse_consensus_id(consensus_id):
    """
    Parse consensus IDs.

    Current format:
        sample-segN|platform|SUBTYPE

    Legacy format:
        sample-segN|SUBTYPE
    """

    match = re.match(
        r"^(?P<sample>.+)-seg(?P<segment>\d+)"
        r"(?P<suffix>.*)$",
        consensus_id,
    )

    if not match:
        raise ValueError(
            f"Unable to parse consensus ID: {consensus_id}"
        )

    sample = match.group("sample")
    segment = match.group("segment")
    suffix = match.group("suffix")

    if not suffix.startswith("|"):
        raise ValueError(
            f"Unable to parse platform/subtype in consensus ID: "
            f"{consensus_id}"
        )

    fields = suffix[1:].split("|")

    if len(fields) == 1:
        platform = MISSING_VALUE
        subtype = fields[0]

    elif len(fields) == 2:
        platform, subtype = fields

    else:
        raise ValueError(
            f"Unexpected number of fields in consensus ID: "
            f"{consensus_id}"
        )

    if not sample or not subtype:
        raise ValueError(
            f"Missing sample or subtype in consensus ID: "
            f"{consensus_id}"
        )

    return {
        "sample": sample,
        "segment": segment,
        "platform": platform,
        "subtype": subtype,
    }


def read_fasta_headers(fasta):
    """Read and parse consensus FASTA headers."""

    records = {}

    with open(fasta, "r") as in_f:

        for line in in_f:

            if not line.startswith(">"):
                continue

            header = line[1:].strip()
            fields = header.split()

            if not fields:
                continue

            consensus_id = fields[0]

            parsed = parse_consensus_id(consensus_id)

            segment = parsed["segment"]

            if segment not in SEGMENTS:
                raise ValueError(
                    f"Invalid influenza segment '{segment}' "
                    f"in consensus ID: {consensus_id}"
                )

            ref = ""
            reference_subtype = ""
            typing_type = ""

            for field in fields[1:]:

                if field.startswith("ref="):

                    ref_value = field[4:]

                    if "|" in ref_value:
                        ref, reference_subtype = ref_value.split(
                            "|",
                            1,
                        )
                    else:
                        ref = ref_value

                elif field.startswith("type="):

                    typing_type = field[5:]

            records[consensus_id] = {
                **parsed,
                "ref": ref,
                "reference_subtype": reference_subtype,
                "typing": typing_type,
            }

    return records


def read_tsv(path):

    with open(path, "r", newline="") as in_f:

        reader = csv.DictReader(
            in_f,
            delimiter="\t",
        )

        return list(reader)


def read_consensus_report(path):
    """Index consensus QC records by consensus sequence ID."""

    records = {}

    for row in read_tsv(path):

        segment_id = normalize_seq_id(row.get("segment", ""))

        if not segment_id:
            continue

        if segment_id in records:
            raise ValueError(
                f"Multiple consensus report rows found for "
                f"segment: {segment_id}"
            )

        records[segment_id] = {
            column: normalize_missing(row.get(column))
            for column in CONSENSUS_COLUMNS
        }

    return records


def read_typing_report(path):
    """Index typing records by seqid (with fallback to qseqid)."""

    records = {}

    for row in read_tsv(path):

        raw_id = row.get("seqid") or row.get("qseqid") or ""
        seq_id = normalize_seq_id(raw_id)

        if seq_id:
            records[seq_id] = row

    return records


def read_nextclade_report(path):
    """
    Read the HA/NA Nextclade short report.

    The report is indexed by seg4_id and seg6_id. The reference
    suffix is removed so the IDs match the consensus FASTA IDs.

    A long-format report with a seqName column is also supported.
    """

    records = {}

    with open(path, "r", newline="") as in_f:

        reader = csv.DictReader(
            in_f,
            delimiter="\t",
        )

        fieldnames = reader.fieldnames or []

        if not any(
            column in fieldnames
            for column in ("seg4_id", "seg6_id", "seqName")
        ):
            raise ValueError(
                f"Nextclade report {path} has none of the expected "
                f"columns: seg4_id, seg6_id, seqName. "
                f"Found: {fieldnames}"
            )

        id_columns = [
            column
            for column in ("seg4_id", "seg6_id")
            if column in fieldnames
        ]

        if not id_columns and "seqName" in fieldnames:
            id_columns = ["seqName"]

        for row_number, row in enumerate(reader, start=2):

            for column in id_columns:

                seq_id = normalize_seq_id(row.get(column, ""))

                if not seq_id:
                    continue

                if seq_id in records:
                    raise ValueError(
                        f"Duplicate nextclade seq ID {seq_id!r} "
                        f"at {path}:{row_number}"
                    )

                records[seq_id] = row

    print(
        f"Read {len(records)} nextclade seq IDs from {path}",
        flush=True,
    )

    return records


def get_consensus_rows(fasta_records):
    """
    Group consensus records by sample, platform, and segment subtype.

    The grouping subtype is the consensus ID subtype when present.

    When the ID subtype is missing ("None"):
      - single infection (exactly one non-None ID subtype for this
        sample/platform): group into that one subtype's row.
      - coinfection (more than one non-None ID subtype): keep the
        None subtype as its own group (seg_subtype = "None").

    The consensus ID subtype is preserved on the record (consensus_id)
    so the output segN_id still carries the original ID.
    """

    # Per sample/platform: the set of non-missing ID subtypes
    non_none_subtypes = defaultdict(set)
    for record in fasta_records.values():
        sp = (record["sample"], record["platform"])
        id_sub = record["subtype"]
        if not is_missing(id_sub):
            non_none_subtypes[sp].add(id_sub)

    combinations = defaultdict(
        lambda: defaultdict(
            lambda: defaultdict(
                lambda: defaultdict(list)
            )
        )
    )

    for consensus_id, record in fasta_records.items():

        sample = record["sample"]
        platform = record["platform"]
        segment = record["segment"]
        sp = (sample, platform)

        id_subtype = record["subtype"]

        if is_missing(id_subtype):
            sp_subtypes = non_none_subtypes.get(sp, set())
            if len(sp_subtypes) == 1:
                # single infection: group into the one ID subtype row
                grouping_subtype = next(iter(sp_subtypes))
            else:
                # coinfection (or no ID subtypes): own None group
                grouping_subtype = MISSING_VALUE
        else:
            grouping_subtype = id_subtype

        combinations[sample][platform][grouping_subtype][segment].append(
            {
                "consensus_id": consensus_id,
                **record,
            }
        )

    return combinations


def get_single_segment_record(
    sample,
    platform,
    seg_subtype,
    segment,
    records,
):

    if len(records) == 0:
        return None

    if len(records) == 1:
        return records[0]

    consensus_ids = [
        record["consensus_id"]
        for record in records
    ]

    raise ValueError(
        "Multiple consensus sequences found for the same "
        "sample/platform/segment-subtype/segment combination:\n"
        f"  sample: {sample}\n"
        f"  platform: {platform}\n"
        f"  segment subtype: {seg_subtype}\n"
        f"  segment: {segment}\n"
        f"  consensus IDs: {', '.join(consensus_ids)}"
    )


def add_missing_segment(row, segment):

    prefix = f"seg{segment}"

    row[f"{prefix}_id"] = MISSING_VALUE

    for column in CONSENSUS_COLUMNS:
        row[f"{prefix}_{column}"] = MISSING_VALUE

    if segment in TYPING_SEGMENTS:

        for column in TYPING_COLUMNS:
            row[f"{prefix}_{column}"] = MISSING_VALUE

    if segment in NEXTCLADE_SEGMENTS:

        for col_name in get_nextclade_output_columns(segment):
            row[col_name] = MISSING_VALUE


def add_typing_record(
    row,
    segment,
    record,
    typing,
):

    prefix = f"seg{segment}"
    consensus_id = record["consensus_id"]

    header_type = record.get("typing") or ""

    typing_record = typing.get(consensus_id, {}) if typing else {}

    subtype = header_type if header_type else typing_record.get("subtype")

    row[f"{prefix}_typing"] = normalize_missing(subtype)

    row[f"{prefix}_typing_pident"] = normalize_missing(
        typing_record.get("pident")
    )

    row[f"{prefix}_typing_qcov"] = normalize_missing(
        typing_record.get("qcov")
    )


def add_nextclade_record(
    row,
    segment,
    consensus_id,
    nextclade,
):

    prefix = f"seg{segment}"

    nextclade_record = nextclade.get(
        consensus_id,
        {},
    )

    if not nextclade_record:
        print(
            f"WARNING: no nextclade record for {consensus_id!r}",
            flush=True,
        )

    gene = get_gene_for_segment(segment)
    mapping = NEXTCLADE_GENE_COLUMNS.get(gene or "", {})

    for source_column, target_suffix in mapping.items():

        row[f"{prefix}_{target_suffix}"] = normalize_missing(
            nextclade_record.get(source_column)
        )


def add_segment_record(
    row,
    segment,
    record,
    consensus_qc,
    typing,
    nextclade,
):

    prefix = f"seg{segment}"
    consensus_id = record["consensus_id"]

    row[f"{prefix}_id"] = consensus_id

    qc = consensus_qc.get(
        consensus_id,
        {},
    )

    for column in CONSENSUS_COLUMNS:

        row[f"{prefix}_{column}"] = normalize_missing(
            qc.get(column)
        )

    if segment in TYPING_SEGMENTS:

        add_typing_record(
            row=row,
            segment=segment,
            record=record,
            typing=typing,
        )

    if segment in NEXTCLADE_SEGMENTS:

        add_nextclade_record(
            row=row,
            segment=segment,
            consensus_id=consensus_id,
            nextclade=nextclade,
        )


def derive_ha_na_type(row):
    """Derive an Influenza A subtype or Influenza B lineage."""

    ha_raw = row.get("seg4_typing")
    na_raw = row.get("seg6_typing")

    ha = "" if is_missing(ha_raw) else str(ha_raw).strip()
    na = "" if is_missing(na_raw) else str(na_raw).strip()

    ha_missing = not ha
    na_missing = not na

    if not ha_missing and ha in FLU_B_LINEAGES:
        return ha

    if ha_missing and na_missing:
        return MISSING_VALUE

    if ha_missing:
        return na

    if na_missing or ha == na:
        return ha

    return f"{ha}{na}"


def add_coverage_summary(row):
    """
    Calculate average completeness and mean depth across all
    eight influenza segments. Missing or non-numeric values count
    as zero.
    """

    segment_count = len(SEGMENTS)

    for metric in COVERAGE_SUMMARY_METRICS:

        total = 0.0

        for segment in SEGMENTS:

            raw = row.get(
                f"seg{segment}_{metric}",
                MISSING_VALUE,
            )

            if is_missing(raw):
                continue

            try:
                total += float(raw)
            except (ValueError, TypeError):
                continue

        row[f"avg_genome_{metric}"] = (
            f"{total / segment_count:.2f}"
        )


def add_recovered_segment_list(row):
    """List segment numbers with a consensus ID, semicolon-separated."""

    recovered = [
        segment
        for segment in SEGMENTS
        if not is_missing(row.get(f"seg{segment}_id"))
    ]

    row["recovered_segments"] = ";".join(recovered) if recovered else MISSING_VALUE


def add_missing_segment_list(row):
    """List segment numbers with no consensus ID, semicolon-separated."""

    missing = [
        segment
        for segment in SEGMENTS
        if is_missing(row.get(f"seg{segment}_id"))
    ]

    row["missing_segments"] = ";".join(missing) if missing else MISSING_VALUE


def build_report(
    fasta_records,
    consensus_qc,
    typing,
    nextclade,
    flu_db_ver,
    nf_fluab_ver,
):

    combinations = get_consensus_rows(fasta_records)

    rows = []

    for sample in sorted(combinations):

        for platform in sorted(combinations[sample]):

            platform_combinations = combinations[sample][platform]

            seg_subtypes = sorted(platform_combinations)

            for seg_subtype_index, seg_subtype in enumerate(
                seg_subtypes,
                start=1,
            ):

                row = {
                    "sample": sample,
                    "platform": platform,
                    "seg_subtype_index": seg_subtype_index,
                    "seg_subtype": normalize_missing(seg_subtype),
                }

                segment_records = platform_combinations[seg_subtype]

                for segment in SEGMENTS:

                    records = segment_records.get(
                        segment,
                        [],
                    )

                    record = get_single_segment_record(
                        sample=sample,
                        platform=platform,
                        seg_subtype=seg_subtype,
                        segment=segment,
                        records=records,
                    )

                    if record is None:

                        add_missing_segment(
                            row,
                            segment,
                        )

                    else:

                        add_segment_record(
                            row=row,
                            segment=segment,
                            record=record,
                            consensus_qc=consensus_qc,
                            typing=typing,
                            nextclade=nextclade,
                        )

                row["HA_NA_type"] = (
                    derive_ha_na_type(row)
                )

                add_coverage_summary(row)

                add_recovered_segment_list(row)

                add_missing_segment_list(row)

                row["flu_db_ver"] = normalize_missing(flu_db_ver)
                row["nf_fluab_ver"] = normalize_missing(nf_fluab_ver)

                rows.append(row)

    return rows


def get_output_columns():

    columns = [
        "sample",
        "platform",
        "seg_subtype_index",
        "seg_subtype",
        "HA_NA_type",
        "recovered_segments",
        "missing_segments",
    ]

    for segment in SEGMENTS:

        prefix = f"seg{segment}"

        columns.extend(
            [
                f"{prefix}_id",
                f"{prefix}_length",
                f"{prefix}_numreads",
                f"{prefix}_completeness",
                f"{prefix}_meandepth",
            ]
        )

        if segment in TYPING_SEGMENTS:

            columns.extend(
                [
                    f"{prefix}_typing",
                    f"{prefix}_typing_pident",
                    f"{prefix}_typing_qcov",
                    #f"{prefix}_typing_evalue",
                ]
            )

        if segment in NEXTCLADE_SEGMENTS:

            columns.extend(get_nextclade_output_columns(segment))

    columns.extend(
        [
            "avg_genome_completeness",
            "avg_genome_meandepth",
            "flu_db_ver",
            "nf_fluab_ver",
        ]
    )

    return columns


def write_report(rows, output):

    columns = get_output_columns()

    with open(
        output,
        "w",
        newline="",
    ) as out_f:

        writer = csv.DictWriter(
            out_f,
            fieldnames=columns,
            delimiter=",",
            extrasaction="ignore",
        )

        writer.writeheader()

        for row in rows:

            writer.writerow(
                {
                    column: normalize_missing(row.get(column))
                    for column in columns
                }
            )


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Create an influenza analysis summary report "
            "for the nf-fluab pipeline."
        )
    )

    parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        help="All consensus FASTA file.",
    )

    parser.add_argument(
        "--consensus-report",
        required=True,
        help="Consensus QC report TSV.",
    )

    parser.add_argument(
        "--typing-report",
        help="HA/NA/M typing report TSV. Optional: the consensus header "
             "type= field is used for segN_typing; the report only fills "
             "segN_typing_pident and segN_typing_qcov.",
    )

    parser.add_argument(
        "--nextclade-report",
        required=True,
        help="HA/NA Nextclade short report TSV.",
    )

    parser.add_argument(
        "--flu-db-ver",
        required=True,
        help="Version string of the influenza database used.",
    )

    parser.add_argument(
        "--nf-fluab-ver",
        required=True,
        help="Version string of the nf-fluab pipeline used.",
    )

    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output summary report CSV.",
    )

    args = parser.parse_args()

    fasta_records = read_fasta_headers(args.fasta)

    consensus_qc = read_consensus_report(
        args.consensus_report
    )

    typing = (
        read_typing_report(args.typing_report)
        if args.typing_report
        else {}
    )

    nextclade = read_nextclade_report(
        args.nextclade_report
    )

    rows = build_report(
        fasta_records=fasta_records,
        consensus_qc=consensus_qc,
        typing=typing,
        nextclade=nextclade,
        flu_db_ver=args.flu_db_ver,
        nf_fluab_ver=args.nf_fluab_ver,
    )

    write_report(
        rows,
        args.output,
    )

    print(
        f"Created summary report: {args.output} "
        f"({len(rows)} rows)",
        flush=True,
    )


if __name__ == "__main__":
    main()
