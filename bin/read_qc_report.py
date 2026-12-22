#!/usr/bin/env python3

import argparse
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="Combine input and dehosted SeqKit summaries into a read QC report."
    )
    parser.add_argument("--input", required=True, help="Input SeqKit summary TSV")
    parser.add_argument(
        "--trimmed",
        required=False,
        default=None,
        help="Trimmed SeqKit summary TSV (optional; not included in report)",
    )
    parser.add_argument("--dehosted", required=True, help="Dehosted SeqKit summary TSV")
    parser.add_argument("-o", "--output", required=True, help="Output read QC report TSV")
    return parser.parse_args()


def read_summary(path):
    return pd.read_csv(path, sep="\t")


def validate_unique_samples(df, name):
    if df["sample"].duplicated().any():
        duplicates = df.loc[df["sample"].duplicated(), "sample"].astype(str).unique()
        raise ValueError(
            f"Duplicate sample(s) found in {name} summary: "
            f"{', '.join(duplicates)}"
        )


def main():
    args = parse_args()

    input_df = read_summary(args.input)
    dehosted_df = read_summary(args.dehosted)

    validate_unique_samples(input_df, "input")
    validate_unique_samples(dehosted_df, "dehosted")

    if args.trimmed is not None:
        trimmed_df = read_summary(args.trimmed)
        validate_unique_samples(trimmed_df, "trimmed")

    # Rename stage-specific columns
    input_df = input_df.rename(
        columns={
            "num_reads": "input_num_reads",
            "total_bases": "input_total_bases",
            "min_len": "input_min_len",
            "avg_len": "input_avg_len",
            "max_len": "input_max_len",
        }
    )

    dehosted_df = dehosted_df.rename(
        columns={
            "num_reads": "dehosted_num_reads",
            "total_bases": "dehosted_total_bases",
            "min_len": "dehosted_min_len",
            "avg_len": "dehosted_avg_len",
            "max_len": "dehosted_max_len",
        }
    )

    input_cols = [
        "sample",
        "platform",
        "read_type",
        "input_num_reads",
        "input_total_bases",
        "input_avg_len",
    ]

    dehosted_cols = [
        "sample",
        "dehosted_num_reads",
        "dehosted_total_bases",
        "dehosted_avg_len",
    ]

    # Left join from input: all input samples are kept.
    # Samples with no dehosted row (e.g. filtered out because they had
    # zero reads after dehosting) are kept with dehosted counts = 0.
    report = input_df[input_cols].merge(
        dehosted_df[dehosted_cols],
        on="sample",
        how="left",
        validate="one_to_one",
    )

    report["dehosted_num_reads"] = report["dehosted_num_reads"].fillna(0)
    report["dehosted_total_bases"] = report["dehosted_total_bases"].fillna(0)
    report["dehosted_avg_len"] = report["dehosted_avg_len"].fillna(0)

    # Ensure all input samples are present (input is the base)
    if report["input_num_reads"].isna().any():
        missing = report.loc[report["input_num_reads"].isna(), "sample"]
        raise ValueError(
            "Samples are missing from input QC summary: "
            + ", ".join(missing.astype(str))
        )

    # Calculate read retention percentage relative to input
    report["dehosted_pct_of_input"] = (
        report["dehosted_num_reads"]
        / report["input_num_reads"].replace(0, float("nan"))
        * 100
    ).round(1)
    report["dehosted_pct_of_input"] = report["dehosted_pct_of_input"].fillna(0)

    # Round average lengths
    report["input_avg_len"] = report["input_avg_len"].round(1)
    report["dehosted_avg_len"] = report["dehosted_avg_len"].round(1)

    # Final column order
    report = report[
        [
            "sample",
            "platform",
            "read_type",
            "input_num_reads",
            "input_total_bases",
            "input_avg_len",
            "dehosted_num_reads",
            "dehosted_total_bases",
            "dehosted_avg_len",
            "dehosted_pct_of_input",
        ]
    ]

    report.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
