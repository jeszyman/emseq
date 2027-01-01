# tests/unit/test_emseq_identity_calls.py
"""Pair calls and library verdicts of scripts/emseq_identity_calls.py on hand-built pair tables."""
from itertools import combinations
import sys

import pandas as pd
import pytest

import emseq_identity_calls as ic

# (relatedness, opposite-homozygous sites, shared sites) of one pair
SAME = (0.98, 0, 800)
DIFF = (-0.15, 60, 800)
HIGH_WITH_OPPOSITE = (0.90, 9, 800)
LOW_WITHOUT_OPPOSITE = (0.10, 0, 800)
HALF = (0.50, 12, 800)
FEW = (1.00, 0, 3)

K, P, N_MIN = 1, 0.077, 40


def run(tmp_path, monkeypatch, libraries, pairs, key=None, earlier=(), sex=None,
        n_min=N_MIN, names=None, default=DIFF, drop=()):
    """Run the script; pairs not given read as `default`. Returns (exit code, output tables, header lines)."""
    names = sorted(names or [*libraries, *earlier])
    lookup = {frozenset(k): v for k, v in pairs.items()}
    rows = [(a, b, *lookup.get(frozenset((a, b)), default)) for a, b in combinations(names, 2)
            if (a, b) not in drop]
    pd.DataFrame(rows, columns=["#sample_a", "sample_b", "relatedness", "ibs0", "n"]).to_csv(
        tmp_path / "pairs.tsv", sep="\t", index=False)
    pd.DataFrame({"#family_id": names, "sample_id": names, "gt_depth_mean": 15.5, "n_hom_ref": 700,
                  "n_het": 500, "n_hom_alt": 750}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    outs = [tmp_path / f"out_{x}.tsv" for x in ("pairs", "flagged", "verdicts", "libraries")]
    argv = ["x", tmp_path / "pairs.tsv", tmp_path / "samples.tsv", *outs, "--libraries", *libraries,
            "--earlier", *earlier, "--k", K, "--p", P, "--n-min", n_min,
            "--same-relatedness", 0.8, "--different-relatedness", 0.3]
    if key is not None:
        pd.DataFrame(key).to_csv(tmp_path / "key.tsv", sep="\t", index=False)
        argv += ["--key", tmp_path / "key.tsv"]
    if sex:
        argv.append("--sex")
        for lib, (x, y) in sex.items():
            (tmp_path / f"{lib}.sex.tsv").write_text(f"library_id\tx_ratio\ty_ratio\n{lib}\t{x}\t{y}\n")
            argv.append(tmp_path / f"{lib}.sex.tsv")
    monkeypatch.setattr(sys, "argv", [str(a) for a in argv])
    code = ic.main()
    if code:
        return code, None, None
    tables = [pd.read_csv(o, sep="\t", comment="#", dtype={"library_id": str}, keep_default_na=False) for o in outs]
    header = dict(line[2:].rstrip("\n").split(": ", 1) for line in open(outs[0]) if line.startswith("#"))
    return code, tables, header


def key_of(**subjects):
    return {"library_id": list(subjects), "subject": list(subjects.values())}


def calls_of(tables):
    return {(r.library_a, r.library_b): r.call for r in tables[0].itertuples()}


def verdicts_of(tables):
    return {r.library_id: (r.verdict, r.reason) for r in tables[2].itertuples()}


def flagged_of(tables):
    return {(r.library_a, r.library_b) for r in tables[1].itertuples()}


@pytest.fixture
def check(tmp_path, monkeypatch):
    return lambda *a, **k: run(tmp_path, monkeypatch, *a, **k)


CONFIRMED = ("confirmed", ic.REASON_CONFIRMED)
CROSSED = ("contradicted", ic.REASON_OTHER_SUBJECT)
SPLIT = ("contradicted", ic.REASON_SPLIT)


# --- one pair ---------------------------------------------------------------

def test_same_subject_match(check):
    _, t, _ = check(["a1", "a2"], {("a1", "a2"): SAME}, key_of(a1="A", a2="A"))
    assert calls_of(t) == {("a1", "a2"): "same_person"}
    assert verdicts_of(t) == {"a1": CONFIRMED, "a2": CONFIRMED}
    assert flagged_of(t) == set()


def test_same_subject_mismatch_contradicts_both(check):
    _, t, _ = check(["a1", "a2"], {}, key_of(a1="A", a2="A"))
    assert calls_of(t) == {("a1", "a2"): "not_same_person"}
    assert verdicts_of(t) == {"a1": SPLIT, "a2": SPLIT}
    assert flagged_of(t) == {("a1", "a2")}


def test_cross_subject_match_contradicts_both(check):
    _, t, _ = check(["a1", "b1"], {("a1", "b1"): SAME}, key_of(a1="A", b1="B"))
    assert verdicts_of(t) == {"a1": CROSSED, "b1": CROSSED}
    assert flagged_of(t) == {("a1", "b1")}
    assert t[1].flag.tolist() == ["different subjects in the key, same person"]


def test_different_subjects_with_one_library_each_are_unconfirmed(check):
    _, t, _ = check(["a1", "b1"], {}, key_of(a1="A", b1="B"))
    assert calls_of(t) == {("a1", "b1"): "not_same_person"}
    assert set(verdicts_of(t).values()) == {("unconfirmed", ic.REASON_ALONE)}
    assert flagged_of(t) == set()


def test_pair_under_n_is_not_callable(check):
    _, t, _ = check(["a1", "a2"], {("a1", "a2"): (-0.4, 9, N_MIN - 1)}, key_of(a1="A", a2="A"))
    assert calls_of(t) == {("a1", "a2"): "not_callable"}
    assert set(verdicts_of(t).values()) == {("unconfirmed", ic.REASON_NOT_CALLABLE)}


def test_pair_at_n_is_called(check):
    _, t, _ = check(["a1", "a2"], {("a1", "a2"): (-0.4, 9, N_MIN)}, key_of(a1="A", a2="A"))
    assert calls_of(t) == {("a1", "a2"): "not_same_person"}


@pytest.mark.parametrize("values", [HIGH_WITH_OPPOSITE, LOW_WITHOUT_OPPOSITE, HALF])
def test_conflicting_evidence_is_ambiguous(check, values):
    _, t, _ = check(["a1", "a2"], {("a1", "a2"): values}, key_of(a1="A", a2="A"))
    assert calls_of(t) == {("a1", "a2"): "ambiguous"}
    assert set(verdicts_of(t).values()) == {("unconfirmed", ic.REASON_AMBIGUOUS)}
    assert flagged_of(t) == set()


@pytest.mark.parametrize("relatedness, opposite, call", [
    (0.8, K - 1, "same_person"), (0.799, K - 1, "ambiguous"), (0.8, K, "ambiguous"),
    (0.3, K, "not_same_person"), (0.301, K, "ambiguous"), (0.3, K - 1, "ambiguous"),
])
def test_call_lines_are_inclusive(relatedness, opposite, call):
    assert ic.call_pair(relatedness, opposite, 800, 40, K, 0.8, 0.3) == call


# --- verdicts ---------------------------------------------------------------

def test_library_absent_from_the_key_lists_its_matches(check):
    _, t, _ = check(["a1", "a2", "x"], {("a1", "a2"): SAME, ("a1", "x"): SAME, ("a2", "x"): SAME},
                    key_of(a1="A", a2="A"))
    v = verdicts_of(t)
    assert v["x"][0] == "not_in_key"
    assert v["a1"] == v["a2"] == CONFIRMED
    assert t[2].set_index("library_id").same_person_as["x"] == "a1,a2"
    assert flagged_of(t) == set()


def test_only_other_library_of_the_subject_is_not_callable(check):
    # the subject's other library is a failed conversion
    _, t, _ = check(["a1", "a2", "b1", "b2"],
                    {("a1", "a2"): FEW, ("a2", "b1"): FEW, ("a2", "b2"): FEW, ("b1", "b2"): SAME},
                    key_of(a1="A", a2="A", b1="B", b2="B"))
    v = verdicts_of(t)
    assert v["a1"] == v["a2"] == ("unconfirmed", ic.REASON_NOT_CALLABLE)
    assert v["b1"] == v["b2"] == CONFIRMED


def test_library_with_three_sites_against_every_other_is_never_contradicted(check):
    # relatedness 1.0 over 3 sites with libraries of its own and of other subjects
    libs = ["a1", "a2", "a3", "b1"]
    _, t, _ = check(libs, {("a1", "a3"): FEW, ("a2", "a3"): (-1.0, 3, 3), ("a3", "b1"): FEW},
                    key_of(a1="A", a2="A", a3="A", b1="B"))
    v = verdicts_of(t)
    assert v["a3"] == ("unconfirmed", ic.REASON_NOT_CALLABLE)
    assert v["a1"] == v["a2"] == SPLIT


def test_one_library_and_two_replicates_of_another_person(check):
    _, t, _ = check(["a1", "a2", "a3"], {("a2", "a3"): SAME}, key_of(a1="A", a2="A", a3="A"))
    assert set(verdicts_of(t).values()) == {SPLIT}
    assert flagged_of(t) == {("a1", "a2"), ("a1", "a3")}


def test_subject_split_two_and_two(check):
    _, t, _ = check(["a1", "a2", "a3", "a4"], {("a1", "a2"): SAME, ("a3", "a4"): SAME},
                    key_of(a1="A", a2="A", a3="A", a4="A"))
    assert set(verdicts_of(t).values()) == {SPLIT}


def test_odd_library_of_three_matches_another_subject(check):
    _, t, _ = check(["a1", "a2", "a3", "b1"], {("a1", "a2"): SAME, ("a3", "b1"): SAME},
                    key_of(a1="A", a2="A", a3="A", b1="B"))
    assert verdicts_of(t) == {"a1": CONFIRMED, "a2": CONFIRMED, "a3": CROSSED, "b1": CROSSED}
    assert flagged_of(t) == {("a1", "a3"), ("a2", "a3"), ("a3", "b1")}


def test_only_other_library_matches_another_subject(check):
    _, t, _ = check(["a1", "a2", "b1"], {("a2", "b1"): SAME}, key_of(a1="A", a2="A", b1="B"))
    assert verdicts_of(t) == {"a1": ("unconfirmed", ic.REASON_OTHERS_CONTRADICTED), "a2": CROSSED, "b1": CROSSED}


def test_group_holding_a_different_person_pair_is_conflicting(check):
    _, t, _ = check(["a1", "a2", "a3"], {("a1", "a2"): SAME, ("a2", "a3"): SAME}, key_of(a1="A", a2="A", a3="A"))
    assert set(verdicts_of(t).values()) == {("unconfirmed", ic.REASON_CONFLICTING)}
    assert flagged_of(t) == {("a1", "a3")}


def test_mixed_reason_when_no_single_one_covers_the_other_libraries(check):
    _, t, _ = check(["a1", "a2", "a3", "b1"],
                    {("a1", "a3"): FEW, ("a2", "a3"): FEW, ("a3", "b1"): FEW, ("a2", "b1"): SAME},
                    key_of(a1="A", a2="A", a3="A", b1="B"))
    assert verdicts_of(t)["a1"] == ("unconfirmed", ic.REASON_MIXED)


def test_match_to_a_contradicted_library_is_named_in_the_reason(check):
    _, t, _ = check(["a1", "a2", "b1"], {("a1", "a2"): SAME, ("a2", "b1"): SAME, ("a1", "b1"): FEW},
                    key_of(a1="A", a2="A", b1="B"))
    verdict, reason = verdicts_of(t)["a1"]
    assert verdict == "confirmed"
    assert "also matches another subject" in reason


def test_confirmed_only_through_an_earlier_extract(check):
    _, t, _ = check(["a2", "b1"], {("a1", "a2"): SAME}, key_of(a1="A", a2="A", b1="B"), earlier=["a1"])
    assert verdicts_of(t) == {"a1": CONFIRMED, "a2": CONFIRMED, "b1": ("unconfirmed", ic.REASON_ALONE)}
    assert t[2].set_index("library_id")["set"].to_dict() == {"a1": "earlier", "a2": "run", "b1": "run"}


def test_verdict_counts_are_in_the_header(check, tmp_path):
    check(["a1", "a2", "x"], {("a1", "a2"): SAME}, key_of(a1="A", a2="A"))
    head = [line for line in open(tmp_path / "out_verdicts.tsv") if line.startswith("#")]
    assert head == ["# libraries contradicted: 0\n", "# libraries confirmed: 2\n", "# libraries unconfirmed: 0\n",
                    "# libraries not_in_key: 1\n", "# pairs flagged against the key: 0\n"]


# --- no key -----------------------------------------------------------------

def test_without_a_key_libraries_are_grouped_and_nothing_is_flagged(check):
    _, t, _ = check(["a", "b", "c", "d", "e"], {("a", "b"): SAME, ("b", "c"): SAME, ("d", "e"): SAME})
    v = t[2].set_index("library_id")
    assert v.same_person_group.to_dict() == {"a": 1, "b": 1, "c": 1, "d": 2, "e": 2}
    assert v.group_conflicting.to_dict() == {"a": "yes", "b": "yes", "c": "yes", "d": "no", "e": "no"}
    assert set(v.verdict) == {"no_key"}
    assert flagged_of(t) == set()


# --- minimum shared sites ---------------------------------------------------

def test_floor_sets_n_in_a_two_library_run(check):
    _, _, h = check(["a1", "a2"], {}, key_of(a1="A", a2="A"))
    assert h["N (minimum shared sites)"] == str(N_MIN)
    assert h["N set by"] == f"fixed floor (floor {N_MIN}, 1 pairs)"


def test_number_of_pairs_sets_n_in_a_large_run(check):
    _, _, h = check([f"l{i:02d}" for i in range(50)], {})
    # 1,225 pairs: 1225 * 0.923^n < 1 from n = 89
    assert h["N (minimum shared sites)"] == "89"
    assert h["N set by"] == f"number of pairs (floor {N_MIN}, 1225 pairs)"
    assert float(h["expected different-person pairs below k by chance at N"]) == pytest.approx(1225 * 0.923**89, rel=0.01)


@pytest.mark.parametrize("k, pairs, n", [(1, 0, 0), (1, 1, 1), (1, 3, 14), (2, 1, 2)])
def test_run_based_count(k, pairs, n):
    assert ic.run_based_sites(k, P, pairs) == n


def test_earlier_extracts_raise_n(check):
    _, _, alone = check(["a", "b", "c"], {}, n_min=1)
    _, _, both = check(["a", "b", "c"], {}, n_min=1, earlier=["d", "e", "f"])
    assert int(both["N (minimum shared sites)"]) > int(alone["N (minimum shared sites)"])


# --- input checks and the library table ---------------------------------------

def test_unknown_extract_name_stops(check, capsys):
    code, _, _ = check(["a1", "a2"], {}, key_of(a1="A", a2="A"), names=["a1", "a2", "stray"])
    assert code == 1
    assert "stray" in capsys.readouterr().err


def test_extract_named_in_the_key_only_is_kept(check):
    code, t, _ = check(["a1"], {("a1", "a2"): SAME}, key_of(a1="A", a2="A"), names=["a1", "a2"])
    assert code == 0
    assert verdicts_of(t)["a1"] == CONFIRMED


def test_run_library_without_genotypes_stops(check, capsys):
    code, _, _ = check(["a1", "a2"], {}, names=["a1"])
    assert code == 1
    assert "a2" in capsys.readouterr().err


def test_missing_pair_stops(check, capsys):
    code, _, _ = check(["a", "b", "c"], {}, drop={("a", "c")})
    assert code == 1
    assert "2 pairs of 3 libraries, not 3" in capsys.readouterr().err


@pytest.mark.parametrize("key, message", [
    ({"library_id": ["a1"], "patient": ["A"]}, "subject"),
    ({"library_id": ["a1", "a1"], "subject": ["A", "B"]}, "more than once"),
    ({"library_id": ["a1", "a2"], "subject": ["A", ""]}, "no subject"),
])
def test_malformed_key_stops(check, capsys, key, message):
    code, _, _ = check(["a1", "a2"], {}, key)
    assert code == 1
    assert message in capsys.readouterr().err


def test_library_table_gives_ratios_beside_the_key_sex(check):
    key = {"library_id": ["a1", "a2"], "subject": ["A", "A"], "sex": ["male", ""]}
    _, t, _ = check(["a1", "a2"], {("a1", "a2"): SAME}, key, sex={"a1": (0.51, 0.4)})
    row = t[3].set_index("library_id")
    assert row.genotyped_sites.tolist() == [1950, 1950]
    assert row.genotyped_site_depth.tolist() == [15.5, 15.5]
    assert row.key_sex.to_dict() == {"a1": "male", "a2": ""}
    assert row.x_autosome_ratio.astype(str).to_dict() == {"a1": "0.51", "a2": "NA"}
    assert "sex" not in {c for c in row.columns if c != "key_sex"}


def test_one_library_run(check):
    _, t, h = check(["a1"], {}, key_of(a1="A"))
    assert verdicts_of(t) == {"a1": ("unconfirmed", ic.REASON_ALONE)}
    assert h["N set by"] == f"fixed floor (floor {N_MIN}, 0 pairs)"
