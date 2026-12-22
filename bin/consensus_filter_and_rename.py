#!/usr/bin/env python
import argparse
from collections import defaultdict
import os
import re
import sys


TYPING_TYPE_SEGMENTS = {"4", "6", "7"}

# Marker for an unassigned subtype in the FASTA header ID.
SUBTYPE_MISSING = "unassigned"


def readFasta(fasta):
    id2seq = defaultdict(str)
    id2desc = defaultdict(str)

    with open(fasta, "r") as in_f:
        seqid = ""

        for line in in_f:
            if line.startswith(">"):
                full_header = line[1:].strip()

                if full_header:
                    seqid = full_header.split()[0]
                    id2desc[seqid] = full_header
                    id2seq[seqid] = ""
            elif seqid:
                id2seq[seqid] += re.sub(r"\s+", "", line)

    return id2seq, id2desc


def filterSeq(id2seq, maxambigs):
    allowed_bases = {"A", "T", "G", "C", "a", "t", "g", "c"}
    excluded_reasons = {}

    for seqid in list(id2seq):
        seq = id2seq[seqid]
        seqlen = len(seq)

        if seqlen == 0:
            excluded_reasons[seqid] = (
                "Reason=Empty_sequence Ambig_Bases=0 "
                "Ambig_Pct=0.00% Total_Length=0"
            )
            del id2seq[seqid]
            continue

        total_atcg_count = sum(b in allowed_bases for b in seq)
        ambig_count = seqlen - total_atcg_count
        ambig_ratio = ambig_count / seqlen

        if ambig_ratio > maxambigs:
            excluded_reasons[seqid] = (
                f"Reason=Too_many_ambiguities "
                f"Ambig_Bases={ambig_count} "
                f"Ambig_Pct={ambig_ratio:.2%} "
                f"Total_Length={seqlen} "
                f"Limit={maxambigs:.2%}"
            )
            del id2seq[seqid]

    return id2seq, excluded_reasons


def parse_fasta_subtypes(fasta_path):
    """Parse '>ACC Host|seg|seg_name|subtype|...' headers into {acc: subtype}."""
    acc_to_subtype = {}
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            parts = header.split("|")
            acc = parts[0].split()[0] if parts and parts[0].strip() else ""
            subtype = parts[3].strip() if len(parts) > 3 else ""
            if acc:
                acc_to_subtype[acc] = subtype or SUBTYPE_MISSING
    return acc_to_subtype


def parse_typing_subtype(sseqid):
    """Extract subtype/type from typing sseqid like 'KC853765~~6~~N9'."""
    parts = sseqid.split("~~")
    return parts[2].strip() if len(parts) > 2 and parts[2].strip() else SUBTYPE_MISSING


def _to_float(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def read_blast_tsv(path):
    """Return list of dict rows from a BLAST TSV; empty if missing/empty."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if not header:
            return []
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            row = dict(zip(header, parts))
            rows.append(row)
    return rows


def best_hit_subtype_by_qseqid(blast_rows, subtype_lookup=None):
    """
    Return {qseqid: subtype} using the best hit per qseqid
    (highest pident, then qcovs, then lowest evalue).

    subtype_lookup is None    -> subtype comes from typing sseqid ('acc~~seg~~subtype')
    subtype_lookup is a dict  -> subtype is looked up by sseqid accession
                                 (all-DB reference FASTA)
    """
    best = {}
    for row in blast_rows:
        qseqid = (row.get("qseqid") or "").strip()
        if not qseqid:
            continue

        sseqid = (row.get("sseqid") or "").strip()

        if subtype_lookup is None:
            subtype = parse_typing_subtype(sseqid)
        else:
            acc = sseqid.split()[0] if sseqid else ""
            subtype = subtype_lookup.get(acc, SUBTYPE_MISSING)

        key = (
            _to_float(row.get("pident"), -1.0),
            _to_float(row.get("qcovs"), -1.0),
            -_to_float(row.get("evalue"), float("inf")),
        )

        cur = best.get(qseqid)
        if cur is None or key > cur[0]:
            best[qseqid] = (key, subtype)

    return {q: v[1] for q, v in best.items()}


def reheader(id2desc, seqPrefix, platform, subtype_by_seqid, typing_type_by_seqid):
    """
    Build new consensus IDs of the form:

        {sample}-seg{N}|{platform}|{SUBTYPE}

    SUBTYPE comes from the all-DB BLAST best hit (subtype_by_seqid),
    or "unassigned" when no subtype is available.

    For segments 4, 6, 7, the header also gets:

        type=<typing-DB best-hit subtype>

    appended after the ref= field when a typing hit is available.
    When there is no typing hit, the type= field is omitted.

    ref= always carries the ORIGINAL reference accession and subtype
    (from the input header), not the BLAST-derived subtype.

    Unmapped sequences are named:

        {sample}-unmapped_{original_id}|{platform}
    """

    id2newid = {}
    id2ref = {}
    id2type = {}

    clean_prefix = seqPrefix.replace(".", "_")

    parsed = {}

    for seqid in sorted(id2desc.keys()):
        desc = id2desc[seqid]

        if not desc:
            parsed[seqid] = (None, "", seqid)
            continue

        parts = desc.split("|")

        if len(parts) > 3:
            segid = parts[1].strip()
            ref_subtype = parts[3].strip()
            parsed[seqid] = (segid, ref_subtype, seqid)
        else:
            parsed[seqid] = (None, "", seqid)

    seen = {}

    for seqid, (segid, ref_subtype, ref) in parsed.items():

        if segid is None:
            newid = f"{clean_prefix}-unmapped_{seqid}|{platform}"

            if newid in seen:
                raise ValueError(
                    "Duplicate consensus ID would be produced:\n"
                    f"  id: {newid}\n"
                    f"  sequences: {seen[newid]}, {seqid}"
                )

            seen[newid] = seqid
            id2newid[seqid] = newid
            id2ref[seqid] = (seqid, ref_subtype)
            id2type[seqid] = None
            continue

        blast_subtype = subtype_by_seqid.get(seqid)
        if blast_subtype in (None, "", "None", SUBTYPE_MISSING):
            tag = SUBTYPE_MISSING
        else:
            tag = blast_subtype

        newid = f"{clean_prefix}-seg{segid}|{platform}|{tag}"

        if newid in seen:
            raise ValueError(
                "Duplicate consensus ID would be produced:\n"
                f"  id: {newid}\n"
                f"  sequences: {seen[newid]}, {seqid}"
            )

        seen[newid] = seqid
        id2newid[seqid] = newid
        # ref= keeps the ORIGINAL reference accession + subtype
        id2ref[seqid] = (seqid, ref_subtype)

        # type= only for segments 4, 6, 7, from the typing DB best hit;
        # omitted when there is no typing hit.
        if segid in TYPING_TYPE_SEGMENTS:
            typing_type = typing_type_by_seqid.get(seqid)
            if typing_type in (None, "", "None", SUBTYPE_MISSING):
                id2type[seqid] = None
            else:
                id2type[seqid] = typing_type
        else:
            id2type[seqid] = None

    return id2newid, id2ref, id2type


def write_mapping(mapping_out, id2newid):
    """Write new_id -> original_id as a two-column TSV."""

    with open(mapping_out, "w") as out_f:
        out_f.write("new_id\toriginal_id\n")

        for original_id in sorted(id2newid, key=lambda s: id2newid[s]):
            out_f.write(f"{id2newid[original_id]}\t{original_id}\n")


def write_fasta(output, sorted_by_new_id, id2ref, id2type, id2seq):
    with open(output, "w") as out_f:
        for seqid, newid in sorted_by_new_id:
            ref_acc, ref_subtype = id2ref[seqid]
            typing_type = id2type[seqid]

            if ref_subtype:
                header = f">{newid} ref={ref_acc}|{ref_subtype}"
            else:
                header = f">{newid} ref={ref_acc}"

            if typing_type:
                header += f" type={typing_type}"

            out_f.write(header + "\n")
            out_f.write(f"{id2seq[seqid]}\n")


def write_excluded(excluded_fasta, id2desc, original_id2seq, excluded_reasons):
    with open(excluded_fasta, "w") as ex_f:
        for seqid in sorted(id2desc.keys()):
            if seqid in excluded_reasons:
                stats = excluded_reasons[seqid]
                ex_f.write(f">{id2desc[seqid]} {stats}\n")
                ex_f.write(f"{original_id2seq[seqid]}\n")


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Filter consensus sequences by ambiguity ratio, rename surviving "
            "FASTA headers as {sample}-seg{N}|{platform}|{SUBTYPE} using the "
            "best hit of the all-DB BLAST. For segments 4, 6, 7, append "
            "type=<typing-DB best-hit subtype> after ref= when a typing hit "
            "exists. Missing subtypes are written as 'unassigned'; the type= "
            "field is omitted when there is no typing hit."
        )
    )

    parser.add_argument("-f", "--fasta", required=True, help="FASTA file input")
    parser.add_argument("-p", "--prefix", required=True,
                        help="Sample ID used as prefix for renamed IDs")
    parser.add_argument("--platform", required=True,
                        choices=["illumina", "nanopore"],
                        help="Sequencing platform")
    parser.add_argument("-o", "--output", required=True,
                        help="Output renamed FASTA file")
    parser.add_argument("-m", "--mapping_out",
                        help="Mapping TSV (new_id -> original_id). "
                             "Defaults to {prefix}.id_mapping.tsv")
    parser.add_argument("--maxambigs", type=float, default=0.25,
                        help="Max ratio of ambiguity bases (default: 0.25)")
    parser.add_argument("-e", "--excluded_out",
                        help="Excluded sequences FASTA. "
                             "Defaults to {prefix}.excluded.fasta")

    parser.add_argument("--all-blast", required=True,
                        help="BLASTN vs all DB TSV. Determines the ID subtype.")
    parser.add_argument("--all-db-fasta", required=True,
                        help="All-DB reference FASTA to map sseqid -> subtype.")
    parser.add_argument("--typing-blast",
                        help="BLASTN vs typing DB TSV. Required for type= on "
                             "segments 4, 6, 7.")

    args = parser.parse_args()

    if not 0 <= args.maxambigs <= 1:
        parser.error("--maxambigs must be between 0 and 1")

    mapping_out = args.mapping_out or f"{args.prefix}.id_mapping.tsv"
    excluded_fasta = args.excluded_out or f"{args.prefix}.excluded.fasta"

    # 1. All-DB subtype map (used for the ID subtype in every segment).
    all_db_lookup = parse_fasta_subtypes(args.all_db_fasta)
    all_rows = read_blast_tsv(args.all_blast)
    all_subtype_by_seqid = best_hit_subtype_by_qseqid(
        all_rows, subtype_lookup=all_db_lookup
    )
    print(
        f"INFO: {len(all_subtype_by_seqid)} all-DB subtype lookups from "
        f"'{args.all_blast}'",
        file=sys.stderr,
    )

    # 2. Typing-DB subtype map (used for type= on segments 4, 6, 7).
    typing_type_by_seqid = {}
    if args.typing_blast:
        typing_rows = read_blast_tsv(args.typing_blast)
        typing_type_by_seqid = best_hit_subtype_by_qseqid(
            typing_rows, subtype_lookup=None
        )
        print(
            f"INFO: {len(typing_type_by_seqid)} typing-DB lookups from "
            f"'{args.typing_blast}'",
            file=sys.stderr,
        )

    # 3. Read the original FASTA.
    id2seq, id2desc = readFasta(args.fasta)
    original_id2seq = id2seq.copy()

    # 4. Drop sequences whose ambiguity ratio exceeds the threshold.
    final_id2seq, excluded_reasons = filterSeq(id2seq, args.maxambigs)

    # 5. Write excluded sequences.
    write_excluded(excluded_fasta, id2desc, original_id2seq, excluded_reasons)
    if excluded_reasons:
        print(
            f"INFO: Wrote {len(excluded_reasons)} excluded sequences to "
            f"'{excluded_fasta}'",
            file=sys.stderr,
        )
    else:
        print(
            f"INFO: No sequences excluded; wrote empty '{excluded_fasta}'",
            file=sys.stderr,
        )

    # 6. Rename headers for the surviving sequences.
    surviving_desc = {seqid: id2desc[seqid] for seqid in final_id2seq}

    id2newid, id2ref, id2type = reheader(
        surviving_desc,
        args.prefix,
        args.platform,
        all_subtype_by_seqid,
        typing_type_by_seqid,
    )

    # 7. Write the mapping TSV.
    write_mapping(mapping_out, id2newid)
    print(
        f"INFO: Wrote {len(id2newid)} mapping rows to '{mapping_out}'",
        file=sys.stderr,
    )

    # 8. Write the renamed FASTA.
    sorted_by_new_id = sorted(id2newid.items(), key=lambda item: item[1])
    write_fasta(args.output, sorted_by_new_id, id2ref, id2type, final_id2seq)
    print(
        f"INFO: Wrote {len(id2newid)} renamed sequences to '{args.output}'",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
