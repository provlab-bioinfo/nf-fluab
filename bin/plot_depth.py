#!/usr/bin/env python3
import argparse
import csv
import os
import sys
import matplotlib.pyplot as plt

PALETTE = [
    "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231", "#911eb4",
    "#46f0f0", "#f032e6", "#bcf60c", "#fabebe", "#008080", "#e6beff",
    "#9a6324", "#fffac8", "#800000", "#aaffc3", "#808000", "#ffd8b1",
    "#000075", "#808080", "#000000",
]


def parse_fasta_segments(fasta_path: str) -> dict[str, str]:
    """Parse '>ACC Host|seg|...' headers into {acc: seg}."""
    acc_to_seg: dict[str, str] = {}
    if not fasta_path or not os.path.exists(fasta_path):
        return acc_to_seg

    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            parts = header.split("|")
            acc = parts[0].split()[0] if parts and parts[0].strip() else ""
            seg = parts[1].strip() if len(parts) >= 2 and parts[1].strip() else "Unknown"
            if acc:
                acc_to_seg[acc] = seg
    return acc_to_seg


def read_bga(depth_path: str, seg_map: dict[str, str]) -> dict[tuple[str, str], list[tuple[float, float]]]:
    """Read 4-column -bga rows into {(chrom, segment): [(pos, depth), ...]} sorted by pos."""
    series: dict[tuple[str, str], list[tuple[float, float]]] = {}
    if not depth_path or not os.path.exists(depth_path) or os.path.getsize(depth_path) == 0:
        return series

    with open(depth_path, "r", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) < 4:
                continue
            chrom = row[0].strip()
            if not chrom:
                continue
            try:
                pos = float(row[2])
                depth = float(row[3])
            except ValueError:
                continue

            seg = seg_map.get(chrom, "Unknown") if seg_map else chrom
            series.setdefault((chrom, seg), []).append((pos, depth))

    for key in series:
        series[key].sort(key=lambda item: item[0])
    return series


def sort_segment_labels(segments: list[str]) -> list[str]:
    unique_segs = list(dict.fromkeys(segments))
    try:
        return [str(x) for x in sorted(unique_segs, key=lambda v: int(v))]
    except ValueError:
        return sorted(unique_segs)


def make_plot(series: dict[tuple[str, str], list[tuple[float, float]]], out_pdf: str) -> None:
    fig, ax = plt.subplots(figsize=(11, 8.5), dpi=300)

    if series:
        seg_order = sort_segment_labels([seg for (_, seg) in series.keys()])
        color_by_seg = {seg: PALETTE[i % len(PALETTE)] for i, seg in enumerate(seg_order)}
        plotted_legends: set[str] = set()

        for (_, seg), pts in series.items():
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            label = seg if seg not in plotted_legends else "_nolegend_"
            plotted_legends.add(seg)

            ax.plot(
                xs,
                ys,
                color=color_by_seg[seg],
                linewidth=0.4,
                marker="o",
                markersize=1.5,
                label=label,
            )

        ax.legend(title="Segments", frameon=True)

    ax.set_title("Flu segment position vs depth plot")
    ax.set_xlabel("Segment Position")
    ax.set_ylabel("Sequence depth")
    ax.set_xlim(0, 2500)
    ax.set_xticks(range(0, 2501, 200))

    fig.savefig(out_pdf, format="pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot flu segment depth from 4-column -bga BED.")
    parser.add_argument("depth_file", help="4-column bedGraph (-bga) coverage file")
    parser.add_argument("prefix", help="Output file prefix")
    parser.add_argument("fasta_file", nargs="?", default="", help="Reference FASTA with '>ACC Host|seg|...' headers")
    args = parser.parse_args()

    seg_map = parse_fasta_segments(args.fasta_file)
    series = read_bga(args.depth_file, seg_map)
    make_plot(series, f"{args.prefix}_plot.pdf")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
