#!/usr/bin/env python3
"""
Check the sample identity outputs of a finished run of workflows/test.smk.

Usage:
    python tests/check_identity_outputs.py config/test.yaml

The test libraries hold far too few reads for a call, so this checks that the
rules connect, not that the calls are right: the library names in the pair table
are the config's, every output exists, and every library is unconfirmed because
its pairs are not callable. Run from the repository root.
"""

import argparse
from itertools import combinations
from pathlib import Path

import pandas as pd
import yaml

NOT_CALLABLE = "every pair with its subject's other libraries is not callable"


def parse_args():
    parser = argparse.ArgumentParser(description="Check the identity test outputs.")
    parser.add_argument("config", type=Path)
    return parser.parse_args()


def main() -> int:
    config = yaml.safe_load(parse_args().config.read_text())
    libraries = sorted(config["library-ids"])
    out = Path(config["main-data-dir"]) / "emseq"
    for ref in config["emseq-identity"]["sites"]:
        tables = {
            x: pd.read_csv(out / f"identity/identity.{ref}.{x}.tsv", sep="\t", comment="#")
            for x in ("pair_calls", "flagged_pairs", "library_verdicts", "libraries")
        }
        files = [f"identity/{x}.{ref}.{y}" for x in libraries for y in ("somalier", "sex.tsv")]
        files += [f"identity/relate.{ref}.{x}" for x in ("pairs.tsv", "samples.tsv", "html")]
        files += [f"qc/identity.{ref}.multiqc.html"]
        absent = [f for f in files if not (out / f).is_file()]
        assert not absent, f"missing outputs: {absent}"

        pairs = tables["pair_calls"]
        named = {frozenset(x) for x in zip(pairs.library_a, pairs.library_b)}
        assert named == {frozenset(x) for x in combinations(libraries, 2)}, named
        assert set(pairs.call) == {"not_callable"}, pairs
        assert tables["flagged_pairs"].empty
        verdicts = tables["library_verdicts"]
        assert sorted(verdicts.library_id) == libraries
        assert set(verdicts.verdict) == {"unconfirmed"}, verdicts
        assert set(verdicts.reason) == {NOT_CALLABLE}, verdicts
        assert sorted(tables["libraries"].library_id) == libraries
        print(f"{ref}: {len(libraries)} libraries, {len(pairs)} pairs, all outputs present")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
