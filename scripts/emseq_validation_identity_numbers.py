#!/usr/bin/env python3
"""
Measure k, p, and N_min of the sample identity check on a cohort of EM-seq libraries.

Usage:
    emseq_validation_identity_numbers.py LIBRARIES EARLIER_PAIRS BAM_DIR
        SITES FASTA OUT_DIR [--seed 1] [--jobs 8]

Inputs:
    LIBRARIES      table with the columns sample_id, batch, and subject
    EARLIER_PAIRS  pairs.tsv of an earlier `somalier relate` over the cohort,
                   with sample names that start with the sample_id and "__"
    BAM_DIR        {sample_id}.bam for every library
    SITES, FASTA   transversion site file and the reference

Outputs in OUT_DIR:
    halves.tsv          the half of each library
    numbers.json        k, p, and N_min with what they were measured on
    changes.tsv         calls on thinned site files against the full one, by the
                        pair's shared sites
    half1/, thin/       Somalier's output

Libraries that the key or an earlier same-person call links stay in one half.
Only pairs within the first half are read for the three numbers.
"""

import argparse
import gzip
import json
import os
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import emseq_identity_calls as ic  # noqa: E402

MIN_DEPTH = 7
SAME_GENOTYPE = 0.952
DIFFERENT_GENOTYPE = 0.296
SAME_LINE = 0.8
DIFFERENT_LINE = 0.3
USABLE_SITES = 10  # below this a genotype rests on a failed conversion
RATE_SITES = 400  # shared sites of a pair whose rate enters p
SITE_COUNTS = [10, 25, 50, 100, 200, 400, 800, 1600, 2400, 3200]
SEEDS = [1, 2, 3]


def parse_args():
    parser = argparse.ArgumentParser(description="Measure k, p, and N_min.")
    parser.add_argument("libraries", type=Path)
    parser.add_argument("earlier_pairs", type=Path)
    parser.add_argument("bam_dir", type=Path)
    parser.add_argument("sites", type=Path)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=8)
    return parser.parse_args()


def linked_sets(names, links) -> list[list[str]]:
    """Connected sets of names under the links."""
    root = {n: n for n in names}

    def find(x):
        while root[x] != x:
            x = root[x]
        return x

    for a, b in links:
        root[find(a)] = find(b)
    sets = {}
    for n in sorted(names):
        sets.setdefault(find(n), []).append(n)
    return sorted(sets.values())


def split_halves(libraries, earlier, seed) -> pd.Series:
    """Half (1 or 2) of each library; linked libraries share one."""
    links = [
        (ids[0], other)
        for ids in libraries.groupby("subject").sample_id.agg(list)
        for other in ids[1:]
    ]
    same = earlier[(earlier.relatedness >= SAME_GENOTYPE) & (earlier.n >= USABLE_SITES)]
    links += list(zip(same.a, same.b))
    sets = linked_sets(list(libraries.sample_id), links)
    random.Random(seed).shuffle(sets)
    half, count = {}, 0
    for names in sets:
        part = 1 if count < len(libraries) / 2 else 2
        count += len(names)
        half.update(dict.fromkeys(names, part))
    return pd.Series(half, name="half").rename_axis("sample_id")


def extract(name, bam, sites, fasta, out_dir) -> Path:
    path = out_dir / f"{name}.somalier"
    if not path.exists():
        subprocess.run(
            ["somalier", "extract", "-s", sites, "-f", fasta, "-d", out_dir, bam],
            env={**os.environ, "SOMALIER_SAMPLE_NAME": name},
            check=True,
            capture_output=True,
        )
    return path


def relate(extracts, prefix) -> pd.DataFrame:
    """All pairs of the extracts at the pinned minimum depth."""
    command = ["somalier", "relate", "--min-depth", str(MIN_DEPTH), "-o", prefix]
    subprocess.run(
        [*command, *extracts],
        env={**os.environ, "SOMALIER_REPORT_ALL_PAIRS": "1"},
        check=True,
        capture_output=True,
    )
    pairs, _ = ic.read_relate(f"{prefix}.pairs.tsv", f"{prefix}.samples.tsv")
    if len(pairs) != len(extracts) * (len(extracts) - 1) // 2:
        raise ValueError(f"{prefix}: pairs are missing")
    return pairs.set_index(["library_a", "library_b"])


def thin_sites(sites, count, seed, path) -> None:
    """Write a random subset of the site file's records."""
    lines = gzip.open(sites, "rt").read().splitlines()
    head = [x for x in lines if x.startswith("#")]
    body = [x for x in lines if not x.startswith("#")]
    keep = sorted(random.Random(seed).sample(range(len(body)), count))
    text = "\n".join(head + [body[i] for i in keep]) + "\n"
    subprocess.run(
        ["bgzip", "-c"], input=text.encode(), stdout=open(path, "wb"), check=True
    )
    subprocess.run(["tabix", "-f", "-p", "vcf", path], check=True)


def calls_without_minimum(pairs, k) -> pd.Series:
    return pd.Series(
        [
            ic.call_pair(r, o, n, 0, k, SAME_LINE, DIFFERENT_LINE)
            for r, o, n in zip(
                pairs.relatedness, pairs.opposite_hom_sites, pairs.shared_sites
            )
        ],
        index=pairs.index,
    )


def measure_k_p(pairs) -> dict:
    """k and p as defined in the Method text, with the pairs each rests on."""
    same = pairs[
        (pairs.relatedness >= SAME_GENOTYPE) & (pairs.shared_sites >= USABLE_SITES)
    ]
    other = pairs[
        (pairs.relatedness <= DIFFERENT_GENOTYPE) & (pairs.shared_sites >= RATE_SITES)
    ]
    rate = other.opposite_hom_sites / other.shared_sites
    return {
        "same_person_pairs": len(same),
        "same_person_shared_sites": [
            int(same.shared_sites.min()),
            int(same.shared_sites.max()),
        ],
        "largest_opposite_hom_count": int(same.opposite_hom_sites.max()),
        "k": int(same.opposite_hom_sites.max()) + 1,
        "two_people_pairs": len(other),
        "p": round(float(np.percentile(rate, 5)), 4),
        "rate_median": round(float(rate.median()), 4),
        "rate_min": round(float(rate.min()), 4),
    }


def main() -> int:
    args = parse_args()
    out = args.out_dir
    for d in ("half1", "thin"):
        (out / d).mkdir(parents=True, exist_ok=True)
    libraries = pd.read_csv(args.libraries, sep="\t", dtype=str)
    earlier = pd.read_csv(args.earlier_pairs, sep="\t")
    earlier["a"] = earlier["#sample_a"].str.split("__").str[0]
    earlier["b"] = earlier["sample_b"].str.split("__").str[0]
    half = split_halves(libraries, earlier, args.seed)
    half.to_csv(out / "halves.tsv", sep="\t")
    batch = libraries.set_index("sample_id").batch
    names = sorted(half.index[half == 1])
    print(f"first half: {len(names)} libraries", file=sys.stderr)

    def extract_all(sites, folder):
        folder.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            return list(
                pool.map(
                    lambda n: extract(
                        n, args.bam_dir / f"{n}.bam", sites, args.fasta, folder
                    ),
                    names,
                )
            )

    full = relate(extract_all(args.sites, out / "half1/extract"), out / "half1/relate")
    later = [n for n in names if batch[n] != "Batch 0"]
    in_later = [a in later and b in later for a, b in full.index]
    numbers = {
        "all_batches": measure_k_p(full),
        "batches_1_to_3": measure_k_p(full[in_later]),
    }
    k = numbers["batches_1_to_3"]["k"]

    reference = calls_without_minimum(full, k)
    rows = []
    for count in SITE_COUNTS:
        for seed in SEEDS:
            folder = out / "thin" / f"{count}.{seed}"
            folder.mkdir(exist_ok=True)
            thin_sites(args.sites, count, seed, folder / "sites.vcf.gz")
            pairs = relate(
                extract_all(folder / "sites.vcf.gz", folder / "extract"),
                folder / "relate",
            )
            pairs["site_count"], pairs["seed"] = count, seed
            pairs["call"] = calls_without_minimum(pairs, k)
            pairs["full_call"] = reference.reindex(pairs.index)
            rows.append(pairs.reset_index())
            print(f"thinned to {count} sites, seed {seed}", file=sys.stderr, flush=True)
    thinned = pd.concat(rows)
    opposite = {ic.SAME: ic.DIFFERENT, ic.DIFFERENT: ic.SAME}
    thinned["wrong_direction"] = thinned.call == thinned.full_call.map(opposite)
    thinned["ambiguous_change"] = (thinned.call != thinned.full_call) & (
        (thinned.call == ic.AMBIGUOUS) | (thinned.full_call == ic.AMBIGUOUS)
    )
    wrong = thinned[thinned.wrong_direction]
    n_min = int(wrong.shared_sites.max()) + 1 if len(wrong) else 1
    edges = [0, 1, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 80, 100, 150, 200, 400, 5000]
    bins = pd.cut(thinned.shared_sites, edges, right=False)
    by_bin = thinned.groupby([bins, "full_call"], observed=True).agg(
        pairs=("call", "size"),
        wrong_direction=("wrong_direction", "sum"),
        ambiguous_change=("ambiguous_change", "sum"),
    )
    by_bin.to_csv(out / "changes.tsv", sep="\t")
    columns = [
        "library_a",
        "library_b",
        "relatedness",
        "opposite_hom_sites",
        "shared_sites",
    ]
    wrong[[*columns, "site_count", "seed", "call", "full_call"]].sort_values(
        "shared_sites"
    ).to_csv(out / "wrong_direction.tsv", sep="\t", index=False)
    numbers["n_min"] = {
        "n_min": n_min,
        "thinned_pairs": len(thinned),
        "thinned_pairs_at_or_above": int((thinned.shared_sites >= n_min).sum()),
        "wrong_direction_pairs": len(wrong),
    }
    numbers["first_half_libraries"] = len(names)
    (out / "numbers.json").write_text(json.dumps(numbers, indent=1) + "\n")
    print(json.dumps(numbers, indent=1), by_bin.to_string(), sep="\n", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
