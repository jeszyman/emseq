# tests/unit/test_emseq_identity_sex.py
"""X and Y depth ratios of scripts/emseq_identity_sex.py on constructed idxstats tables."""
import math

import emseq_identity_sex as sx


def idxstats(x, y, prefix="chr", autosomes=(200, 100)):
    rows = [(f"{prefix}1", 1000, autosomes[0], 0), (f"{prefix}2", 500, autosomes[1], 0)]
    rows += [(f"{prefix}X", 400, x, 0)] if x is not None else []
    rows += [(f"{prefix}Y", 100, y, 0)] if y is not None else []
    rows += [(f"{prefix}1_KI270706v1_random", 50, 900, 0), ("*", 0, 0, 70)]
    return ["\t".join(map(str, r)) + "\n" for r in rows]


def test_ratio_is_reads_per_base_over_the_autosomes():
    # autosomes 0.2 reads per base, X 0.1, Y 0.1; the unplaced contig is not an autosome
    assert sx.depth_ratios(idxstats(40, 10)) == (0.5, 0.5)


def test_contig_names_without_chr():
    assert sx.depth_ratios(idxstats(80, 0, prefix="")) == (1.0, 0.0)


def test_absent_chromosome_is_missing():
    x, y = sx.depth_ratios(idxstats(None, 10))
    assert math.isnan(x) and y == 0.5


def test_no_autosomal_reads_is_missing():
    assert all(math.isnan(r) for r in sx.depth_ratios(idxstats(40, 10, autosomes=(0, 0))))
