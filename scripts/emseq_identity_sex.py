#!/usr/bin/env python3
"""
X and Y read depth of one library against its autosomes, from `samtools idxstats`.

Usage:
    samtools idxstats BAM | emseq_identity_sex.py LIBRARY_ID > SEX.tsv

Writes library_id, x_ratio, and y_ratio: mapped reads per base of the
chromosome over mapped reads per base of chromosomes 1 to 22. A ratio is NA
when the chromosome is not in the header or the autosomes hold no read. No sex
is inferred: tumor X and Y copy number shifts both ratios.
"""

import argparse
import math
import sys


def parse_args():
    parser = argparse.ArgumentParser(description="X and Y depth ratios from idxstats.")
    parser.add_argument("library_id")
    return parser.parse_args()


def depth_ratios(lines) -> tuple[float, float]:
    """X and Y mapped reads per base over the autosomes' mapped reads per base."""
    length, mapped = {}, {}
    for line in lines:
        chrom, size, reads, _ = line.rstrip("\n").split("\t")
        name = chrom.removeprefix("chr")
        part = "auto" if name in {str(i) for i in range(1, 23)} else name
        length[part] = length.get(part, 0) + int(size)
        mapped[part] = mapped.get(part, 0) + int(reads)
    if not mapped.get("auto"):
        return float("nan"), float("nan")
    autosomes = mapped["auto"] / length["auto"]
    return tuple(
        mapped[x] / length[x] / autosomes if x in length else float("nan")
        for x in ("X", "Y")
    )


def main() -> int:
    args = parse_args()
    ratios = ["NA" if math.isnan(r) else f"{r:.4f}" for r in depth_ratios(sys.stdin)]
    print("library_id\tx_ratio\ty_ratio")
    print("\t".join([args.library_id, *ratios]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
