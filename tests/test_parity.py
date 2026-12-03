"""Compare pyepagn with the epa-ng command line tool (requires $EPA_NG or epa-ng on PATH)"""

import pytest
import pyepang

# pyepang kwargs <---> epa-ng CLI flags
HEURISTICS = [
    pytest.param({}, [], id="dynamic-default"),
    pytest.param(
        {"heuristic": "dynamic", "heuristic_threshold": 0.9},
        ["-g", "0.9"],
        id="dynamic-0.9",
    ),
    pytest.param(
        {"heuristic": "fixed", "heuristic_threshold": 0.5},
        ["-G", "0.5"],
        id="fixed-0.5",
    ),
    pytest.param({"heuristic": "baseball"}, ["--baseball-heur"], id="baseball"),
    pytest.param({"heuristic": "none"}, ["--no-heur"], id="no-heur"),
    pytest.param(
        {"heuristic": "none", "raxml_blo": True},
        ["--no-heur", "--raxml-blo"],
        id="raxml-blo",
    ),
    pytest.param(
        {"heuristic": "none", "filter_acc_lwr": 0.999, "filter_max": 3},
        ["--no-heur", "--filter-acc-lwr", "0.999", "--filter-max", "3"],
        id="filter-acc",
    ),
]


def by_name(jplace):
    return {pq["n"][0]: pq["p"] for pq in jplace["placements"]}


def assert_same_placements(ours, theirs):
    assert set(ours) == set(theirs)
    for name, expected in theirs.items():
        observed = ours[name]
        assert [p[0] for p in observed] == [p[0] for p in expected], name  # edge numbers, in order
        for o, e in zip(observed, expected):
            assert o[1] == pytest.approx(e[1], rel=1e-9, abs=1e-6), name
            assert o[2] == pytest.approx(e[2], abs=1e-6), name  # LWR
            assert o[3] == pytest.approx(e[3], abs=1e-5), name  # distal length
            assert o[4] == pytest.approx(e[4], abs=1e-5), name  # pendant length



@pytest.mark.parametrize("dataset", ["dna", "aa"])
@pytest.mark.parametrize("kwargs, flags", HEURISTICS)
def test_batch_masking_is_identical_to_cli(request, run_cli, dataset, kwargs, flags):
    d = request.getfixturevalue(dataset)
    expected = run_cli(d["tree"], d["alignment"], d["queries"], d["model"], *flags)

    ref = pyepang.Reference(d["tree"], d["alignment"], d["model"])

    # masking="batch" masks with the query set, like the CLI, and reproduces its output.
    result = ref.place(d["queries"], masking="batch", **kwargs)

    assert result.tree == expected["tree"]
    assert_same_placements(by_name(result.to_jplace()), by_name(expected))


@pytest.mark.parametrize("dataset", ["dna", "aa"])
def test_mask_with_is_identical_to_cli(request, run_cli, dataset):
    d = request.getfixturevalue(dataset)
    expected = run_cli(d["tree"], d["alignment"], d["queries"], d["model"], "-G", "0.05")

    ref = pyepang.Reference(d["tree"], d["alignment"], d["model"], mask_with=d["queries"])
    result = ref.place(d["queries"], heuristic="fixed", heuristic_threshold=0.05)

    assert_same_placements(by_name(result.to_jplace()), by_name(expected))


@pytest.mark.parametrize("dataset", ["dna", "aa"])
def test_query_masking_is_identical_to_cli_one_by_one(request, run_cli, tmp_path, dataset):
    d = request.getfixturevalue(dataset)
    ref = pyepang.Reference(d["tree"], d["alignment"], d["model"])
    result = ref.place(d["queries"], heuristic="fixed", heuristic_threshold=0.05, masking="query")
    ours = by_name(result.to_jplace())

    for i, (name, seq) in enumerate(pyepang.read_fasta(d["queries"])):
        query = tmp_path / f"q{i}.fasta"
        query.write_text(f">{name}\n{seq}\n")
        expected = run_cli(d["tree"], d["alignment"], query, d["model"], "-G", "0.05")
        assert_same_placements({name: ours[name]}, by_name(expected))
