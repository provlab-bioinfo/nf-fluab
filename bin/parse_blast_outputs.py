#!/usr/bin/env python3
import argparse
import os
import sys
import pandas as pd

MISSING_TOKENS = {"", "NA", "N/A", "NONE", "NULL", "NAN", "None"}


def clean_val(val) -> str:
    if pd.isna(val):
        return "None"
    s = str(val).strip()
    return "None" if s in MISSING_TOKENS else s


def _to_float(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def read_blast_tsv(path: str) -> pd.DataFrame:
    """Read a BLAST TSV safely, returning an empty DataFrame if empty or header-only."""
    expected_cols = [
        "qseqid", "sseqid", "pident", "length", "mismatch",
        "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovs"
    ]
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return pd.DataFrame(columns=expected_cols)
    try:
        df = pd.read_csv(path, sep="\t", dtype=str)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=expected_cols)
    return df


def parse_fasta_subtypes(fasta_path: str) -> dict[str, str]:
    """Parse '>ACC Host|seg|seg_name|subtype|...' headers into {acc: subtype}."""
    acc_to_subtype: dict[str, str] = {}
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            parts = header.split("|")
            acc = parts[0].split()[0] if parts and parts[0].strip() else ""
            subtype = clean_val(parts[3]) if len(parts) > 3 else "None"
            if acc:
                acc_to_subtype[acc] = subtype
    return acc_to_subtype


def parse_qseqid(qseqid: str) -> tuple[str, str]:
    """Extract (sample, platform) from qseqid like '250716_S_I_057-75_S75-seg4|illumina|H1N1'."""
    q_parts = qseqid.split("|")
    head = q_parts[0]
    platform = clean_val(q_parts[1]) if len(q_parts) > 1 else "None"
    sample = head.split("-seg")[0] if "-seg" in head else head
    return clean_val(sample), platform


def parse_typing_subtype(sseqid: str) -> str:
    """Extract subtype from typing sseqid like 'FJ966974~~4~~H1'."""
    parts = sseqid.split("~~")
    return clean_val(parts[2]) if len(parts) > 2 else "None"


def build_parsed_table(
    blast_df: pd.DataFrame,
    subtype_lookup: dict[str, str] | None = None,
) -> pd.DataFrame:
    rows = []
    for _, row in blast_df.iterrows():
        qseqid = clean_val(row.get("qseqid", ""))
        sseqid = clean_val(row.get("sseqid", ""))
        if qseqid == "None":
            continue

        sample, platform = parse_qseqid(qseqid)
        if subtype_lookup is None:
            subtype = parse_typing_subtype(sseqid)
        else:
            acc = sseqid.split()[0] if sseqid != "None" else ""
            subtype = clean_val(subtype_lookup.get(acc, "None"))

        pident = clean_val(row.get("pident", ""))
        qcov = clean_val(row.get("qcovs", ""))
        evalue = clean_val(row.get("evalue", ""))

        rows.append(
            {
                "sample": sample,
                "platform": platform,
                "seqid": qseqid,
                "subtype": subtype,
                "pident": pident,
                "qcov": qcov,
                "evalue": evalue,
            }
        )

    return pd.DataFrame(
        rows,
        columns=["sample", "platform", "seqid", "subtype", "pident", "qcov", "evalue"],
    )


def select_best_hits(df: pd.DataFrame) -> pd.DataFrame:
    """Keep one row per seqid: highest pident, then qcov, then lowest evalue."""
    if df.empty:
        return df

    ranked = df.copy()
    ranked["_pident"] = ranked["pident"].map(lambda v: _to_float(v, -1.0))
    ranked["_qcov"] = ranked["qcov"].map(lambda v: _to_float(v, -1.0))
    ranked["_evalue"] = ranked["evalue"].map(lambda v: _to_float(v, float("inf")))

    ranked = ranked.sort_values(
        by=["seqid", "_pident", "_qcov", "_evalue"],
        ascending=[True, False, False, True],
        kind="mergesort",
    )

    best = ranked.drop_duplicates(subset="seqid", keep="first")

    return best.drop(columns=["_pident", "_qcov", "_evalue"]).reset_index(drop=True)


def make_new_qseqid(qseqid: str, new_subtype: str) -> str:
    """Return the renamed consensus ID for a qseqid (same logic as the FASTA header)."""
    subtype_val = clean_val(new_subtype)
    parts = qseqid.split("|")
    if len(parts) >= 3:
        parts[2] = subtype_val
    elif len(parts) == 2:
        parts.append(subtype_val)
    else:
        parts = [parts[0], "None", subtype_val]
    return "|".join(parts)


def replace_header_subtype(header_line: str, new_subtype: str) -> str:
    """
    Replace subtype in FASTA header id while preserving trailing tokens (e.g. 'ref=...').
    Example:
      >250716_S_I_057-83_S83-seg3|illumina|H3N2 ref=OQ820996|H3N2
      -> >250716_S_I_057-83_S83-seg3|illumina|<new_subtype> ref=OQ820996|H3N2
    """
    raw = header_line[1:].rstrip("\r\n")
    first_ws = next((i for i, ch in enumerate(raw) if ch.isspace()), len(raw))
    qseqid = raw[:first_ws]
    suffix = raw[first_ws:]

    new_id = make_new_qseqid(qseqid, new_subtype)

    return f">{new_id}{suffix}\n"


def rename_query_fasta(
    query_fasta: str,
    out_fasta: str,
    subtype_by_seqid: dict[str, str],
) -> None:
    with open(query_fasta, "r", encoding="utf-8") as fin, open(out_fasta, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                raw = line[1:].rstrip("\r\n")
                first_ws = next((i for i, ch in enumerate(raw) if ch.isspace()), len(raw))
                qseqid = raw[:first_ws]
                new_subtype = clean_val(subtype_by_seqid.get(qseqid, "None"))
                fout.write(replace_header_subtype(line, new_subtype))
            else:
                fout.write(line)


def rewrite_seqid_column(
    df: pd.DataFrame,
    id_map: dict[str, str],
) -> pd.DataFrame:
    """Replace seqid values using id_map (old -> new)."""
    if df.empty or "seqid" not in df.columns:
        return df
    out = df.copy()
    out["seqid"] = out["seqid"].map(lambda v: id_map.get(clean_val(v), v))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Parse BLASTN_TYPING and BLASTN_ALL TSV outputs into standardized TSVs, "
            "rename query FASTA using blast_all_parsed, and rewrite the seqid column "
            "in both parsed TSVs to match the renamed consensus IDs."
        )
    )
    parser.add_argument("--typing-blast", required=True, help="Input typing BLAST TSV (with header)")
    parser.add_argument("--all-blast", required=True, help="Input BLASTN_ALL TSV (with header)")
    parser.add_argument("--ref-fasta", required=True, help="Reference FASTA for BLASTN_ALL subtype lookup")
    parser.add_argument("--query-fasta", required=True, help="Input query FASTA used for BLAST")
    parser.add_argument("--out-typing", default="typing_parsed.tsv", help="Output TSV for typing results")
    parser.add_argument("--out-all", default="blast_all_parsed.tsv", help="Output TSV for BLASTN_ALL results")
    parser.add_argument("--out-renamed-fasta", default="renamed_consensus.fasta", help="Output FASTA renamed from blast_all_parsed")
    args = parser.parse_args()

    typing_df = read_blast_tsv(args.typing_blast)
    all_df = read_blast_tsv(args.all_blast)
    subtype_lookup = parse_fasta_subtypes(args.ref_fasta)

    out_typing_df = select_best_hits(
        build_parsed_table(typing_df, subtype_lookup=None)
    )
    out_all_df = select_best_hits(
        build_parsed_table(all_df, subtype_lookup=subtype_lookup)
    )

    # Map original qseqid -> subtype from the all-database best hit.
    all_map = (
        dict(zip(out_all_df["seqid"], out_all_df["subtype"]))
        if not out_all_df.empty
        else {}
    )

    # Build old_seqid -> new_seqid from the seqids actually present in the TSVs.
    qseqids = set()
    for df in (out_typing_df, out_all_df):
        if not df.empty and "seqid" in df.columns:
            qseqids.update(df["seqid"].tolist())

    id_map = {}
    for qid in qseqids:
        if qid in all_map:
            id_map[qid] = make_new_qseqid(qid, all_map[qid])
        else:
            id_map[qid] = qid
            print(
                f"WARNING: no blast_all hit for {qid}; keeping original seqid",
                file=sys.stderr,
            )

    # Rewrite the seqid column in both parsed TSVs to the renamed IDs.
    out_typing_df = rewrite_seqid_column(out_typing_df, id_map)
    out_all_df = rewrite_seqid_column(out_all_df, id_map)

    out_typing_df.to_csv(args.out_typing, sep="\t", index=False)
    out_all_df.to_csv(args.out_all, sep="\t", index=False)

    rename_query_fasta(args.query_fasta, args.out_renamed_fasta, all_map)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
