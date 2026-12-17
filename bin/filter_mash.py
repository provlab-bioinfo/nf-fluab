#!/usr/bin/env python

"""
Filter mash screen output to one best reference per segment, with
coinfection handling based on the HA/NA subtypes.

Pass 1 keeps the best hit per segment plus any additional distinct-subtype
hit above the identity threshold; pass 2 drops internal-segment hits whose
subtype doesn't appear in HA/NA, unless HA/NA themselves show multiple
subtypes, in which case all matching subtypes are kept.
"""

import argparse
import csv
import sys
from collections import defaultdict

HA_NA = {"4", "6"}
INTERNAL = {"1", "2", "3", "5", "7", "8"}


def parse(row):
    """Return a dict with identity, segNum, segName, subType, qid, joined."""
    identity = float(row[0])
    shared_s, total_s = row[1].split("/")
    hash_coverage = int(shared_s) / int(total_s)
    multiplicity = float(row[2])
    fields = row[5].split("|")
    return {
        "identity": identity,
        "hash_coverage": hash_coverage,
        "multiplicity": multiplicity,
        "segNum": fields[1].strip() if len(fields) > 1 else "",
        "segName": fields[2] if len(fields) > 2 else "",
        "subType": fields[3] if len(fields) > 3 else "",
        "qid": row[4],
        "joined": "\t".join(row),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Two-pass mash screen filter (keyed by segment number)."
    )
    parser.add_argument("-i", "--input", required=True,
                        help="The screen file name from the mash screen output\n")
    parser.add_argument("-o", "--output", required=True,
                        help="The filtered output file\n")
    parser.add_argument("-m", "--min_hash_coverage", type=float, default=0.5,
                        help="The min hash coverage value\n")
    parser.add_argument("-a", "--min_median_multiplicity", type=float, default=0,
                        help="The min median multiplicity value\n")
    parser.add_argument("-t", "--min_identity", type=float, default=0.95,
                        help="Minimum identity for an additional hit to be considered (default 0.95)\n")
    args = parser.parse_args()

    header = ['identity', 'shared-hashes', 'median-multiplicity',
              'p-value', 'query-ID', 'query-comment']

    # ---------------- PASS 1: original logic, keyed by segment number ----------------
    with open(args.input) as file:
        csvData = csv.reader(file, delimiter="\t")
        csvData = sorted(
            (row for row in csvData
             if row and row[0].strip() and row[0].strip() != "identity"),
            key=lambda r: float(r[0]),
            reverse=True,
        )

        segments = {}          # segNum -> list of kept subtypes
        kept_rows = []         # records kept by pass 1, in emission order

        with open(args.output, "w", encoding="utf-8") as f:
            f.writelines("\t".join(header) + "\n")

            for line in csvData:
                identity = float(line[0])
                shared_s, total_s = line[1].split("/")
                hash_coverage = int(shared_s) / int(total_s)
                multiplicity = float(line[2])

                fields = line[5].split("|")
                if len(fields) < 4:
                    sys.stderr.write(f"WARNING: cannot parse query-comment: {line[5]}\n")
                    continue

                segNum = fields[1].strip()
                segName = fields[2]
                subType = fields[3]
                qid = line[4]

                if hash_coverage < args.min_hash_coverage:
                    sys.stderr.write(
                        f'skipped {qid} ({subType}) for segment {segNum} ({segName}): '
                        f'hash coverage {hash_coverage:.4f} < min_hash_coverage {args.min_hash_coverage}\n')
                    continue
                if multiplicity < args.min_median_multiplicity:
                    sys.stderr.write(
                        f'skipped {qid} ({subType}) for segment {segNum} ({segName}): '
                        f'multiplicity {multiplicity} < min_median_multiplicity {args.min_median_multiplicity}\n')
                    continue

                if segNum not in segments:
                    segments[segNum] = [subType]
                    f.writelines("\t".join(line) + "\n")
                    kept_rows.append(parse(line))
                else:
                    if all(subType not in item for item in segments[segNum]) \
                       and identity >= args.min_identity:
                        segments[segNum].append(subType)
                        f.writelines("\t".join(line) + "\n")
                        kept_rows.append(parse(line))
                    else:
                        dup = any(subType in item for item in segments[segNum])
                        if dup:
                            sys.stderr.write(
                                f'skipped {qid} ({subType}) for segment {segNum} '
                                f'({segName}): subtype already kept '
                                f'({", ".join(segments[segNum])})\n')
                        else:
                            sys.stderr.write(
                                f'skipped {qid} ({subType}) for segment {segNum} '
                                f'({segName}): identity {identity:.4f} < '
                                f'min_identity {args.min_identity}\n')

    # ---------------- PASS 2: HA/NA coinfection preference (segment number) ----------------
    ha_na_subtypes = set()
    for r in kept_rows:
        if r["segNum"] in HA_NA:
            ha_na_subtypes.add(r["subType"])

    sys.stderr.write(f"HA/NA subtype set: {sorted(ha_na_subtypes) or '(empty)'}\n")

    by_seg_num = defaultdict(list)
    for r in kept_rows:
        by_seg_num[r["segNum"]].append(r)

    survivors = []
    for r in kept_rows:
        seg = r["segNum"]
        if seg not in INTERNAL:
            survivors.append(r)
            continue

        rows_here = by_seg_num[seg]
        if len(rows_here) <= 1:
            survivors.append(r)
            continue

        if not ha_na_subtypes:
            survivors.append(r)
            continue

        if len(ha_na_subtypes) == 1:
            if r["subType"] in ha_na_subtypes:
                survivors.append(r)
            else:
                has_match = any(x["subType"] in ha_na_subtypes for x in rows_here)
                if has_match:
                    sys.stderr.write(
                        f'dropped {r["qid"]} ({r["subType"]}) for segment '
                        f'{seg} ({r["segName"]}): subtype not in HA/NA set '
                        f'{sorted(ha_na_subtypes)}\n')
                else:
                    if r is rows_here[0]:
                        survivors.append(r)
                    else:
                        sys.stderr.write(
                            f'dropped {r["qid"]} ({r["subType"]}) for segment '
                            f'{seg} ({r["segName"]}): no HA/NA match, keeping best only\n')
        else:
            if r["subType"] in ha_na_subtypes:
                survivors.append(r)
            else:
                sys.stderr.write(
                    f'dropped {r["qid"]} ({r["subType"]}) for segment '
                    f'{seg} ({r["segName"]}): subtype not in HA/NA set '
                    f'{sorted(ha_na_subtypes)}\n')

    # ---------------- rewrite output with survivors ----------------
    with open(args.output, "w", encoding="utf-8") as f:
        f.writelines("\t".join(header) + "\n")
        for r in survivors:
            f.writelines(r["joined"] + "\n")


if __name__ == "__main__":
    main()
