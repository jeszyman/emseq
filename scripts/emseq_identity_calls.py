#!/usr/bin/env python3
"""
Call library pairs from SNP genotypes and check the libraries against the key.

Usage:
    emseq_identity_calls.py PAIRS SAMPLES
        OUT_PAIRS OUT_FLAGGED OUT_VERDICTS OUT_LIBRARIES
        --libraries ID [ID ...] [--earlier ID [ID ...]]
        [--key KEY.tsv] [--sex SEX.tsv [SEX.tsv ...]]
        --k K --p P --n-min N_MIN --same-relatedness R --different-relatedness R

Inputs:
    PAIRS, SAMPLES  the pairs.tsv and samples.tsv of `somalier relate`, which
                    must hold every pair (SOMALIER_REPORT_ALL_PAIRS)
    --key           sample key with the columns library_id, subject, and an
                    optional sex; without it the libraries are only grouped
    --sex           tables of emseq_identity_sex.py, one library each

Outputs (tab-separated; lines that start with # precede the column names):
    OUT_PAIRS       one row per pair with its call
    OUT_FLAGGED     pairs whose call disagrees with the key
    OUT_VERDICTS    one row per library with its verdict and the reason
    OUT_LIBRARIES   genotyped sites, depth, and X and Y depth ratios

The call and the verdicts are described in the Method document under "Sample
identity check".
"""

import argparse
import math
import sys
from itertools import combinations
from pathlib import Path

import pandas as pd

SAME = "same_person"
DIFFERENT = "not_same_person"
AMBIGUOUS = "ambiguous"
NOT_CALLABLE = "not_callable"

VERDICTS = ["contradicted", "confirmed", "unconfirmed", "not_in_key"]
NO_KEY = "no_key"

REASON_OTHER_SUBJECT = "same person as a library of another subject"
REASON_SPLIT = "not the same person as another library of its subject"
REASON_CONFIRMED = "same person as another library of its subject"
REASON_ALONE = "no other library of its subject"
REASON_CONFLICTING = (
    "conflicting: its same-person group holds a pair called not the same person"
)
REASON_NOT_CALLABLE = "every pair with its subject's other libraries is not callable"
REASON_OTHERS_CONTRADICTED = (
    "its subject's other libraries are all contradicted: they match another subject"
)
REASON_AMBIGUOUS = "a pair with its subject's other libraries is ambiguous"
REASON_MIXED = "its subject's other libraries are not callable or match another subject"


# =============================================================================
# SECTION: PARSE
# =============================================================================


def parse_args():
    parser = argparse.ArgumentParser(
        description="Call library pairs from SNP genotypes and check the sample key."
    )
    parser.add_argument("pairs", type=Path)
    parser.add_argument("samples", type=Path)
    parser.add_argument("out_pairs", type=Path)
    parser.add_argument("out_flagged", type=Path)
    parser.add_argument("out_verdicts", type=Path)
    parser.add_argument("out_libraries", type=Path)
    parser.add_argument("--libraries", nargs="+", required=True, metavar="ID")
    parser.add_argument("--earlier", nargs="*", default=[], metavar="ID")
    parser.add_argument("--key", type=Path)
    parser.add_argument("--sex", nargs="*", default=[], type=Path)
    parser.add_argument("--k", type=int, required=True)
    parser.add_argument("--p", type=float, required=True)
    parser.add_argument("--n-min", type=int, required=True)
    parser.add_argument("--same-relatedness", type=float, required=True)
    parser.add_argument("--different-relatedness", type=float, required=True)
    return parser.parse_args()


def read_key(path) -> pd.DataFrame:
    """
    Sample key indexed by library_id.

    Raises ValueError on a missing column, a repeated library, or a blank field.
    """
    key = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = [c for c in ("library_id", "subject") if c not in key.columns]
    if missing:
        raise ValueError(f"{path} lacks the column(s): {', '.join(missing)}")
    for column in ("library_id", "subject"):
        if (key[column].str.strip() == "").any():
            raise ValueError(f"{path} has a row with no {column}")
    repeated = sorted(key.library_id[key.library_id.duplicated()].unique())
    if repeated:
        raise ValueError(
            f"{path} lists a library more than once: {', '.join(repeated)}"
        )
    return key.set_index("library_id")


def read_relate(pairs_path, samples_path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pairs and samples of `somalier relate`, with library IDs as text."""
    pairs = pd.read_csv(
        pairs_path, sep="\t", dtype={"#sample_a": str, "sample_b": str}
    ).rename(
        columns={
            "#sample_a": "library_a",
            "sample_b": "library_b",
            "ibs0": "opposite_hom_sites",
            "n": "shared_sites",
        }
    )
    samples = pd.read_csv(samples_path, sep="\t", dtype={"sample_id": str})
    return pairs, samples.set_index("sample_id")


def check_names(names, libraries, earlier, key) -> None:
    """Raise on an unknown or repeated name, or a library without genotypes."""
    names = list(names)
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise ValueError(f"extract files share a sample name: {', '.join(repeated)}")
    known = (
        set(libraries) | set(earlier) | (set(key.index) if key is not None else set())
    )
    unknown = sorted(set(names) - known)
    if unknown:
        raise ValueError(
            "sample name(s) that are not a library of the run, an earlier extract, "
            f"or a row of the key: {', '.join(unknown)}"
        )
    absent = sorted(set(libraries) - set(names))
    if absent:
        raise ValueError(f"no genotypes for library: {', '.join(absent)}")


# =============================================================================
# SECTION: PAIR CALLS
# =============================================================================


def probability_below(k: int, n: int, p: float) -> float:
    """Probability that a binomial(n, p) count is below k."""
    return sum(
        math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(min(k, n + 1))
    )


def run_based_sites(k: int, p: float, n_pairs: int) -> int:
    """
    Smallest shared-site count that keeps chance matches below one pair.

    At that count, fewer than one of n_pairs pairs of two people is expected to
    read fewer than k opposite-homozygous sites.
    """
    n = 0
    while n_pairs * probability_below(k, n, p) >= 1:
        n += 1
    return n


def minimum_sites(k: int, p: float, n_pairs: int, n_min: int) -> tuple[int, str, float]:
    """Minimum shared-site count N, what set it, and the expected pairs below k."""
    from_run = run_based_sites(k, p, n_pairs)
    n = max(from_run, n_min)
    set_by = "number of pairs" if from_run > n_min else "fixed floor"
    return n, set_by, n_pairs * probability_below(k, n, p)


def call_pair(relatedness, opposite, shared, n, k, same_line, different_line) -> str:
    """Call one pair; n is the minimum number of shared sites."""
    if shared < n:
        return NOT_CALLABLE
    if opposite < k and relatedness >= same_line:
        return SAME
    if opposite >= k and relatedness <= different_line:
        return DIFFERENT
    return AMBIGUOUS


# =============================================================================
# SECTION: LIBRARY VERDICTS
# =============================================================================


def connected_groups(libraries, calls) -> list[list[str]]:
    """Sets of libraries connected by same-person calls, in sorted order."""
    left, groups = sorted(libraries), []
    while left:
        group, queue = {left[0]}, [left[0]]
        while queue:
            a = queue.pop()
            for b in left:
                if b not in group and calls.get(frozenset((a, b))) == SAME:
                    group.add(b)
                    queue.append(b)
        groups.append(sorted(group))
        left = [x for x in left if x not in group]
    return groups


def holds_different_pair(group, calls) -> bool:
    return any(calls.get(frozenset(x)) == DIFFERENT for x in combinations(group, 2))


def library_verdicts(libraries, calls, subjects) -> dict[str, tuple[str, str]]:
    """
    Verdict and reason of every library.

    calls maps frozenset((a, b)) to a pair call, subjects maps the libraries of
    the key to their subject (None: no key was given).
    """
    if subjects is None:
        return {x: (NO_KEY, "") for x in libraries}
    keyed = [x for x in libraries if x in subjects]
    out = {
        x: ("not_in_key", "no row in the sample key")
        for x in libraries
        if x not in subjects
    }

    def call(a, b):
        return calls.get(frozenset((a, b)))

    crossed = {
        a
        for a in keyed
        for b in keyed
        if subjects[a] != subjects[b] and call(a, b) == SAME
    }
    for subject in sorted({subjects[x] for x in keyed}):
        members = [x for x in keyed if subjects[x] == subject]
        groups = connected_groups([x for x in members if x not in crossed], calls)
        split = set()
        for g, h in combinations(groups, 2):
            if any(call(a, b) == DIFFERENT for a in g for b in h):
                split.update(g, h)
        conflicting = {x for g in groups if holds_different_pair(g, calls) for x in g}
        for a in members:
            others = [b for b in members if b != a]
            states = {call(a, b) for b in others}
            matches = [b for b in others if call(a, b) == SAME]
            if a in crossed:
                out[a] = ("contradicted", REASON_OTHER_SUBJECT)
            elif a in split:
                out[a] = ("contradicted", REASON_SPLIT)
            elif a in conflicting:
                out[a] = ("unconfirmed", REASON_CONFLICTING)
            elif matches:
                note = (
                    "; each of them also matches another subject"
                    if all(b in crossed for b in matches)
                    else ""
                )
                out[a] = ("confirmed", REASON_CONFIRMED + note)
            elif not others:
                out[a] = ("unconfirmed", REASON_ALONE)
            elif states == {NOT_CALLABLE}:
                out[a] = ("unconfirmed", REASON_NOT_CALLABLE)
            elif all(b in crossed for b in others):
                out[a] = ("unconfirmed", REASON_OTHERS_CONTRADICTED)
            elif AMBIGUOUS in states:
                out[a] = ("unconfirmed", REASON_AMBIGUOUS)
            else:
                out[a] = ("unconfirmed", REASON_MIXED)
    return out


# =============================================================================
# SECTION: TABLES
# =============================================================================


def key_relation(a, b, subjects) -> str:
    if subjects is None:
        return NO_KEY
    if a not in subjects or b not in subjects:
        return "not_in_key"
    return "same_subject" if subjects[a] == subjects[b] else "different_subject"


def flag(relation, call) -> str:
    """Why a pair disagrees with the key, or an empty string."""
    if relation == "same_subject" and call == DIFFERENT:
        return "one subject in the key, not the same person"
    if relation == "different_subject" and call == SAME:
        return "different subjects in the key, same person"
    return ""


def call_table(pairs, subjects, n, k, same_line, different_line) -> pd.DataFrame:
    """Numbers from `relate`, the call, what the key says, and the flag."""
    t = pairs[
        ["library_a", "library_b", "relatedness", "opposite_hom_sites", "shared_sites"]
    ].copy()
    t["call"] = [
        call_pair(r, o, s, n, k, same_line, different_line)
        for r, o, s in zip(t.relatedness, t.opposite_hom_sites, t.shared_sites)
    ]
    t["key"] = [key_relation(a, b, subjects) for a, b in zip(t.library_a, t.library_b)]
    t["flag"] = [flag(r, c) for r, c in zip(t.key, t.call)]
    for side in "ab":
        t[f"subject_{side}"] = [
            (subjects or {}).get(x, "") for x in t[f"library_{side}"]
        ]
    return t


def verdict_table(names, libraries, calls, subjects) -> pd.DataFrame:
    """Verdict, same-person matches, and same-person group of every library."""
    verdicts = library_verdicts(names, calls, subjects)
    groups = connected_groups(names, calls)
    group_of = {x: (i, g) for i, g in enumerate(groups, 1) for x in g}
    rows = []
    for a in names:
        number, group = group_of[a]
        matches = [b for b in names if b != a and calls.get(frozenset((a, b))) == SAME]
        rows.append(
            {
                "library_id": a,
                "set": "run" if a in libraries else "earlier",
                "subject": (subjects or {}).get(a, ""),
                "verdict": verdicts[a][0],
                "reason": verdicts[a][1],
                "same_person_as": ",".join(matches),
                "same_person_group": number,
                "group_conflicting": "yes"
                if holds_different_pair(group, calls)
                else "no",
            }
        )
    return pd.DataFrame(rows)


def library_table(names, samples, sex_tables, key) -> pd.DataFrame:
    """Genotyped sites, their depth, X and Y ratios, and the key's sex."""
    ratios = {}
    for path in sex_tables:
        row = pd.read_csv(path, sep="\t", dtype={"library_id": str}).iloc[0]
        ratios[row.library_id] = (row.x_ratio, row.y_ratio)
    s = samples.loc[names]
    nan = float("nan")
    has_sex = key is not None and "sex" in key.columns
    return pd.DataFrame(
        {
            "library_id": names,
            "genotyped_sites": (s.n_hom_ref + s.n_het + s.n_hom_alt).to_numpy(),
            "genotyped_site_depth": s.gt_depth_mean.to_numpy(),
            "x_autosome_ratio": [ratios.get(x, (nan, nan))[0] for x in names],
            "y_autosome_ratio": [ratios.get(x, (nan, nan))[1] for x in names],
            "key_sex": [key.sex.get(x, "") if has_sex else "" for x in names],
        }
    )


def write_table(path, table, header) -> None:
    with open(path, "w") as out:
        out.writelines(f"# {line}\n" for line in header)
        table.to_csv(out, sep="\t", index=False, na_rep="NA")


def main() -> int:
    args = parse_args()
    try:
        key = read_key(args.key) if args.key else None
        pairs, samples = read_relate(args.pairs, args.samples)
        check_names(samples.index, args.libraries, args.earlier, key)
        names = sorted(samples.index)
        expected = len(names) * (len(names) - 1) // 2
        if len(pairs) != expected:
            raise ValueError(
                f"{args.pairs} holds {len(pairs)} pairs of {len(names)} libraries, "
                f"not {expected}"
            )
    except ValueError as err:
        print(f"[identity-calls] error: {err}", file=sys.stderr)
        return 1

    subjects = None if key is None else key.subject.to_dict()
    n, set_by, chance = minimum_sites(args.k, args.p, len(pairs), args.n_min)
    table = call_table(
        pairs, subjects, n, args.k, args.same_relatedness, args.different_relatedness
    )
    calls = {
        frozenset((a, b)): c
        for a, b, c in zip(table.library_a, table.library_b, table.call)
    }
    verdicts = verdict_table(names, set(args.libraries), calls, subjects)
    flagged = table[table.flag != ""]
    counts = verdicts.verdict.value_counts()
    counts = {v: int(counts.get(v, 0)) for v in ([NO_KEY] if key is None else VERDICTS)}

    call_counts = table.call.value_counts()
    header = [
        f"k (opposite-homozygous sites): {args.k}",
        f"p (different-person opposite-homozygous rate): {args.p}",
        f"N (minimum shared sites): {n}",
        f"N set by: {set_by} (floor {args.n_min}, {len(pairs)} pairs)",
        f"expected different-person pairs below k by chance at N: {chance:.3g}",
        f"same-person relatedness: {args.same_relatedness} or more",
        f"not-the-same-person relatedness: {args.different_relatedness} or less",
    ] + [
        f"pairs {c}: {int(call_counts.get(c, 0))}"
        for c in (SAME, DIFFERENT, AMBIGUOUS, NOT_CALLABLE)
    ]
    summary = [f"libraries {v}: {c}" for v, c in counts.items()] + [
        f"pairs flagged against the key: {len(flagged)}"
    ]
    write_table(args.out_pairs, table, header)
    write_table(args.out_flagged, flagged, header[:7])
    write_table(args.out_verdicts, verdicts, summary)
    write_table(args.out_libraries, library_table(names, samples, args.sex, key), [])
    print("\n".join(header + summary), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
