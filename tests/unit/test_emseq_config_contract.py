# tests/unit/test_emseq_config_contract.py
import emseq_config_contract as ecc


def test_slice_preamble_stops_at_first_rule_and_drops_configfile():
    text = (
        'configfile: "config/test.yaml"\n'
        "x = config['a']\n"
        "rule all:\n"
        "    input: x\n"
        "y = config['should_not_appear']\n"
    )
    pre = ecc.slice_preamble(text)
    assert "configfile:" not in pre
    assert "config['a']" in pre
    assert "should_not_appear" not in pre


def test_configpath_is_hashable_and_value_equal():
    a = ecc.ConfigPath(path=("envs", "emseq"), requiredness="mandatory")
    b = ecc.ConfigPath(path=("envs", "emseq"), requiredness="mandatory")
    assert a == b
    assert len({a, b}) == 1


def test_extract_mandatory_flat_and_nested():
    src = (
        "a = config['main-data-dir']\n"
        "b = config['envs']['emseq']\n"
        "c = config[\"library-ids\"]\n"
    )
    contract = ecc.extract_from_preamble(src, "w.smk")
    paths = {p.path: p for p in contract.paths}
    assert paths[("main-data-dir",)].requiredness == "mandatory"
    assert paths[("envs", "emseq")].requiredness == "mandatory"
    assert ("library-ids",) in paths


def test_extract_optional_and_conditional_get():
    src = (
        "m = config.get('mosdepth-quant-levels', '1,5,10,20')\n"
        "n = config.get('emseq-mincov', 2)\n"
        "f = config.get('fastp', {}).get('extra', '')\n"
    )
    contract = ecc.extract_from_preamble(src, "w.smk")
    paths = {p.path: p for p in contract.paths}
    assert paths[("mosdepth-quant-levels",)].requiredness == "optional"
    assert paths[("mosdepth-quant-levels",)].default == "1,5,10,20"
    assert paths[("emseq-mincov",)].default == 2
    fx = paths[("fastp", "extra")]
    assert fx.requiredness == "conditional"
    assert fx.condition == ("fastp",)
    assert fx.default == ""


def test_extract_aliases_and_baked_in():
    src = (
        "meth_map = config['meth-map']\n"
        "ENV = config['envs']['emseq']\n"
        "emseq_ref_names = ['chr22']\n"
        "emseq_align_methods = ['bwa_meth', 'biscuit']\n"
    )
    contract, aliases = ecc.extract_from_preamble(src, "w.smk", return_aliases=True)
    assert aliases["meth_map"] == ("meth-map",)
    assert aliases["ENV"] == ("envs", "emseq")
    assert contract.baked_in["emseq_ref_names"] == ["chr22"]
    assert contract.baked_in["emseq_align_methods"] == ["bwa_meth", "biscuit"]


def test_dynamic_key_marks_incomplete():
    src = "name = 'x'\nv = config[name]\n"
    contract = ecc.extract_from_preamble(src, "w.smk")
    assert contract.incomplete is True
    assert any("dynamic config key" in w for w in contract.warnings)


def test_extract_comprehension_wildcard_subkey():
    src = "REF = {k: v['input'] for k, v in config['emseq_ref_assemblies'].items()}\n"
    contract = ecc.extract_from_preamble(src, "w.smk")
    paths = {p.path for p in contract.paths}
    assert ("emseq_ref_assemblies",) in paths
    assert ("emseq_ref_assemblies", "*", "input") in paths


def test_extract_comprehension_values_branch():
    src = "{v['k']: v['w'] for v in config['sec'].values()}\n"
    contract = ecc.extract_from_preamble(src, "w.smk")
    paths = {p.path for p in contract.paths}
    assert ("sec", "*", "k") in paths
    assert ("sec", "*", "w") in paths


import pathlib


def test_find_includes_resolves_relative_and_warns_on_conditional(tmp_path):
    wrapper = tmp_path / "w.smk"
    wrapper.write_text(
        'include: "emseq.smk"\n'
        "if cond:\n"
        '    include: "maybe.smk"\n'
    )
    (tmp_path / "emseq.smk").write_text("# module\n")
    includes, warnings = ecc.find_includes(wrapper.read_text(), wrapper.parent)
    assert (tmp_path / "emseq.smk").resolve() in includes
    assert any("conditional include" in w for w in warnings)


REPO = pathlib.Path(__file__).resolve().parents[2]


def _paths(contract):
    return {p.path for p in contract.paths}


def test_build_contract_test_smk_snapshot():
    c = ecc.build_contract(REPO / "workflows" / "test.smk")
    p = _paths(c)
    for expect in [("main-data-dir",), ("library-ids",), ("keep-bed",),
                   ("exclude-bed",), ("meth-map",), ("envs", "emseq"),
                   ("envs", "methylkit"), ("repos", "emseq"),
                   ("emseq_ref_assemblies",), ("emseq_ref_assemblies", "*", "input")]:
        assert expect in p, f"missing {expect}"
    byp = {x.path: x for x in c.paths}
    assert byp[("mosdepth-quant-levels",)].requiredness == "optional"
    assert byp[("mosdepth-quant-levels",)].default == "1,5,10,20"
    assert byp[("emseq-mincov",)].default == 2
    # test.smk does NOT include the analysis module: no meth-map inner schema
    assert not any(x[:2] == ("meth-map", "*") for x in p)
    # analysis-only keys absent
    assert ("haplotype", "cpg-ref") not in p
    assert ("deconv", "atlas") not in p


def test_build_contract_analysis_superset_and_methmap_schema():
    c = ecc.build_contract(REPO / "workflows" / "test-analysis.smk")
    p = _paths(c)
    for leaf in ["libs", "tx", "mincov", "mingroup", "chunksize", "win_size",
                 "emseq_ref_name", "align_method"]:
        assert ("meth-map", "*", leaf) in p, f"missing meth-map.*.{leaf}"
    for expect in [("haplotype", "cpg-ref"), ("haplotype", "mhb-bed"),
                   ("haplotype", "metrics"), ("deconv", "genome-name"),
                   ("deconv", "atlas"), ("repos", "mhaptools"),
                   ("envs", "haplotype"), ("envs", "deconv")]:
        assert expect in p, f"missing {expect}"


def test_test_smk_is_subset_of_analysis():
    c_test = _paths(ecc.build_contract(REPO / "workflows" / "test.smk"))
    c_an = _paths(ecc.build_contract(REPO / "workflows" / "test-analysis.smk"))
    assert c_test <= c_an


def test_alias_subkey_word_boundary_and_multibracket():
    aliases = {"meth_map": ("meth-map",)}
    text = (
        'a = meth_map[wc.e]["tx"]\n'
        'b = big_meth_map[wc.e]["libs"]\n'          # substring of alias: must NOT match
        'c = meth_map[wc.e][wc.a]["mincov"]\n'      # two dynamic brackets: must match
    )
    got = {p.path for p in ecc.extract_alias_subkeys(text, aliases, "m.smk")}
    assert ("meth-map", "*", "tx") in got
    assert ("meth-map", "*", "mincov") in got
    assert ("meth-map", "*", "libs") not in got


def test_alias_subkey_scan():
    aliases = {"meth_map": ("meth-map",)}
    module_text = (
        '        library_id=meth_map[wc.experiment]["libs"],\n'
        "        tx = lambda wc: meth_map[wc.experiment]['tx'],\n"
        "        other = some_other[wc.x]['nope'],\n"
    )
    paths = ecc.extract_alias_subkeys(module_text, aliases, "mod.smk")
    got = {p.path for p in paths}
    assert ("meth-map", "*", "libs") in got
    assert ("meth-map", "*", "tx") in got
    assert ("meth-map", "*", "nope") not in got


# ---------------------------------------------------------------------------
# Task 10: render_list
# ---------------------------------------------------------------------------

def test_render_list_human_groups_and_marks():
    c = ecc.build_contract(REPO / "workflows" / "test-analysis.smk")
    out = ecc.render_list(c, fmt="human")
    assert "MANDATORY" in out
    assert "OPTIONAL" in out
    assert "meth-map.*.libs" in out or "meth-map -> * -> libs" in out
    assert "mosdepth-quant-levels" in out and "1,5,10,20" in out


def test_render_list_yaml_is_loadable():
    import yaml
    c = ecc.build_contract(REPO / "workflows" / "test.smk")
    skeleton = ecc.render_list(c, fmt="yaml")
    loaded = yaml.safe_load(skeleton)
    assert "library-ids" in loaded
    assert "envs" in loaded and "emseq" in loaded["envs"]


# ---------------------------------------------------------------------------
# Task 11: resolve_config_paths + validate_config
# ---------------------------------------------------------------------------

def test_validate_happy_path_test_yaml():
    import yaml
    c = ecc.build_contract(REPO / "workflows" / "test-analysis.smk")
    cfg = yaml.safe_load((REPO / "config" / "test.yaml").read_text())
    ecc.resolve_config_paths(cfg)
    violations = ecc.validate_config(c, cfg)
    errors = [v for v in violations if v.level == "error"]
    assert errors == [], f"unexpected errors: {errors}"


def test_validate_collects_all_errors_at_once():
    c = ecc.build_contract(REPO / "workflows" / "test-analysis.smk")
    cfg = {
        # 'library-ids' intentionally MISSING (top-level error)
        "main-data-dir": "x", "keep-bed": "k", "exclude-bed": "e",
        "envs": {"emseq": "a", "methylkit": "b", "haplotype": "c", "deconv": "d"},
        "repos": {"emseq": ".", "mhaptools": "m", "wgbs_tools": "w",
                  "uxm_deconv": "u"},
        "haplotype": {"cpg-ref": "c", "mhb-bed": "m", "metrics": ["MHL"]},
        "deconv": {"genome-name": "g", "atlas": "a"},
        "emseq_ref_assemblies": {
            "chr22": {"input": "i", "url": "u", "name": "n"},
            "broken": {"url": "u", "name": "n"},  # MISSING 'input'
        },
        "meth-map": {
            "test": {"libs": [], "tx": [], "mincov": 10, "mingroup": 1,
                     "chunksize": "1e9", "win_size": 10}  # MISSING emseq_ref_name/align_method
        },
    }
    violations = ecc.validate_config(c, cfg)
    missing = {tuple(v.path) for v in violations if v.level == "error"}
    assert ("library-ids",) in missing
    assert ("emseq_ref_assemblies", "broken", "input") in missing
    assert ("meth-map", "test", "emseq_ref_name") in missing
    assert ("meth-map", "test", "align_method") in missing
    # all reported together (more than one)
    assert len(missing) >= 4


def test_resolve_config_paths_expands_user():
    cfg = {"repos": {"x": "~/repos/foo"}, "list": ["~/a", 3]}
    ecc.resolve_config_paths(cfg)
    assert not cfg["repos"]["x"].startswith("~")
    assert not cfg["list"][0].startswith("~")
    assert cfg["list"][1] == 3


# ---------------------------------------------------------------------------
# Task 12: CLI
# ---------------------------------------------------------------------------

def test_cli_list_runs(capsys):
    rc = ecc.main(["list", str(REPO / "workflows" / "test.smk")])
    out = capsys.readouterr().out
    assert rc == 0
    assert "MANDATORY" in out


def test_cli_validate_good_returns_zero():
    rc = ecc.main(["validate", str(REPO / "workflows" / "test-analysis.smk"),
                   str(REPO / "config" / "test.yaml")])
    assert rc == 0


def test_cli_validate_bad_returns_nonzero(tmp_path):
    import yaml
    bad = tmp_path / "bad.yaml"
    bad.write_text(yaml.safe_dump({"main-data-dir": "x"}))
    rc = ecc.main(["validate", str(REPO / "workflows" / "test.smk"), str(bad)])
    assert rc != 0


def test_non_config_subscript_not_flagged_dynamic():
    # A dynamic subscript on a NON-config variable must be ignored entirely:
    # no path, no warning, not incomplete.
    src = (
        "def resolve(config_dict):\n"
        "    for k in config_dict:\n"
        "        config_dict[k] = 1\n"
        "x = config['real']\n"
    )
    contract = ecc.extract_from_preamble(src, "w.smk")
    assert contract.incomplete is False
    assert contract.warnings == []
    assert ("real",) in {p.path for p in contract.paths}


def test_real_wrappers_are_complete():
    import pathlib
    repo = pathlib.Path(__file__).resolve().parents[2]
    for wf in ("test.smk", "test-analysis.smk"):
        c = ecc.build_contract(repo / "workflows" / wf)
        assert c.incomplete is False, f"{wf}: unexpected warnings {c.warnings}"


def test_conditional_no_default_errors_when_parent_present():
    # config.get('p',{}).get('child')  -> conditional, default None -> error if parent present & child absent
    src = "v = config.get('p', {}).get('child')\n"
    c = ecc.extract_from_preamble(src, "w.smk")
    cond = [p for p in c.paths if p.requiredness == "conditional"][0]
    assert cond.path == ("p", "child") and cond.default is None
    errs = [v for v in ecc.validate_config(c, {"p": {}}) if v.level == "error"]
    assert any(tuple(v.path) == ("p", "child") for v in errs)
    # parent absent -> no error
    errs2 = [v for v in ecc.validate_config(c, {}) if v.level == "error"]
    assert not any(tuple(v.path) == ("p", "child") for v in errs2)


def test_defaulted_conditional_stays_info():
    src = "v = config.get('fastp', {}).get('extra', '')\n"
    c = ecc.extract_from_preamble(src, "w.smk")
    # no spurious standalone ('fastp',) optional with default None
    assert not any(p.path == ("fastp",) and p.requiredness == "optional" for p in c.paths)
    errs = [v for v in ecc.validate_config(c, {"fastp": {}}) if v.level == "error"]
    assert errs == []


def test_validate_dedupes_parent_violations():
    c = ecc.build_contract(__import__("pathlib").Path(__file__).resolve().parents[2]
                           / "workflows" / "test.smk")
    viol = ecc.validate_config(c, {})  # everything missing
    seen = [(v.level, tuple(v.path)) for v in viol]
    assert len(seen) == len(set(seen)), "violations should be deduped by (level, path)"


# ---------------------------------------------------------------------------
# Identity module: checked only for wrappers that include it
# ---------------------------------------------------------------------------

IDENTITY_PREAMBLE = (
    "EMSEQ_IDENTITY_SITES = config['emseq-identity']['sites']\n"
    "EMSEQ_IDENTITY_MIN_DEPTH = config['emseq-identity']['min-depth']\n"
    "EMSEQ_SUBJECT_TSV = config.get('emseq-identity', {}).get('subject-tsv', '')\n"
)


def _identity_errors(tmp_path, cfg, preamble=IDENTITY_PREAMBLE, include=True):
    (tmp_path / "emseq_identity.smk").write_text("# module\n")
    wrapper = tmp_path / "w.smk"
    wrapper.write_text(preamble + ('include: "emseq_identity.smk"\n' if include else ""))
    violations = ecc.validate_config(ecc.build_contract(wrapper), cfg)
    return {tuple(v.path): v.message for v in violations if v.level == "error"}


def _identity_cfg(tmp_path, header="library_id\tsubject\tsex", **extra):
    key = tmp_path / "key.tsv"
    key.write_text(header + "\n")
    return {"emseq-identity": {"sites": {"hg38": "https://example.org/sites.vcf.gz"},
                               "min-depth": 7, "subject-tsv": str(key), **extra}}


def test_identity_config_passes(tmp_path):
    assert _identity_errors(tmp_path, _identity_cfg(tmp_path)) == {}


def test_identity_needs_sites_and_min_depth(tmp_path):
    errors = _identity_errors(tmp_path, {"emseq-identity": {}})
    assert set(errors) == {("emseq-identity", "sites"), ("emseq-identity", "min-depth")}


def test_identity_sites_are_checked_per_reference(tmp_path):
    cfg = _identity_cfg(tmp_path, sites={"hg38": "https://example.org/s.vcf.gz", "chr22": "absent.vcf.gz"})
    assert set(_identity_errors(tmp_path, cfg)) == {("emseq-identity", "sites", "chr22")}
    assert set(_identity_errors(tmp_path, _identity_cfg(tmp_path, sites={}))) == {("emseq-identity", "sites")}


def test_identity_key_is_optional_but_checked_when_given(tmp_path):
    cfg = _identity_cfg(tmp_path)
    del cfg["emseq-identity"]["subject-tsv"]
    assert _identity_errors(tmp_path, cfg) == {}
    absent = _identity_errors(tmp_path, _identity_cfg(tmp_path, **{"subject-tsv": "absent.tsv"}))
    assert "file not found" in absent[("emseq-identity", "subject-tsv")]
    lacking = _identity_errors(tmp_path, _identity_cfg(tmp_path, header="library_id\tpatient"))
    assert "lacks the column(s) subject" in lacking[("emseq-identity", "subject-tsv")]


def test_identity_variable_left_out_of_the_wrapper(tmp_path):
    lines = IDENTITY_PREAMBLE.splitlines(keepends=True)
    errors = _identity_errors(tmp_path, _identity_cfg(tmp_path), preamble=lines[0] + lines[2])
    assert set(errors) == {("EMSEQ_IDENTITY_MIN_DEPTH",)}


def test_wrapper_without_the_identity_module_needs_none_of_it(tmp_path):
    assert _identity_errors(tmp_path, {}, preamble="", include=False) == {}
    contract = ecc.build_contract(REPO / "workflows" / "validation.smk")
    assert contract.identity_keys == {} and contract.unassigned == []
    assert not any(p[0] == "emseq-identity" for p in _paths(contract))
