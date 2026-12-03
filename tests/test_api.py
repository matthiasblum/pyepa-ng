import json
from concurrent.futures import ThreadPoolExecutor

import pytest

import pyepang


@pytest.fixture(scope="module")
def aa_ref(aa):
    return pyepang.Reference(aa["tree"], aa["alignment"], aa["model"])


def placements(result):
    return [(pq.name, pq.placements) for pq in result]


def test_metadata(aa_ref):
    assert pyepang.__epa_version__
    assert aa_ref.num_tips == 8
    assert aa_ref.num_branches == 13
    assert aa_ref.width == 750
    assert aa_ref.num_states == 20
    assert aa_ref.model == "WAG"
    assert aa_ref.model_parameters.startswith("WAG")
    assert aa_ref.log_likelihood() < 0
    assert aa_ref.newick().endswith(";")
    assert "{12}" in aa_ref.newick()


def test_result_structure(aa, aa_ref):
    result = aa_ref.place(aa["queries"])
    assert [pq.name for pq in result] == ["Rat", "Carp"]
    for pq in result:
        assert 1 <= len(pq) <= 7
        lwrs = [p.like_weight_ratio for p in pq]
        assert lwrs == sorted(lwrs, reverse=True)
        assert sum(lwrs) == pytest.approx(1.0, abs=0.1)
        assert pq.best == pq.placements[0]
        assert 0 <= pq.best.edge_num < aa_ref.num_branches


def test_input_types_are_equivalent(aa, aa_ref):
    records = pyepang.read_fasta(aa["queries"])
    a = aa_ref.place(aa["queries"])
    b = aa_ref.place(records)
    c = aa_ref.place(dict(records))
    assert placements(a) == placements(b) == placements(c)


def test_newick_string_and_mapping_reference(aa, aa_ref):
    ref = pyepang.Reference(
        aa["tree"].read_text(), dict(pyepang.read_fasta(aa["alignment"])), "WAG"
    )
    assert placements(ref.place(aa["queries"])) == placements(
        aa_ref.place(aa["queries"])
    )


def test_batch_independence(aa, aa_ref):
    # With the reference-only mask, a query's result does not depend on its batch
    records = pyepang.read_fasta(aa["queries"])
    together = aa_ref.place(records)
    alone = [aa_ref.place([r])[0] for r in records]
    chunked = aa_ref.place(records, chunk_size=1)
    assert placements(together) == [(pq.name, pq.placements) for pq in alone]
    assert placements(together) == placements(chunked)


def test_reuse_and_threads(aa, aa_ref):
    a = aa_ref.place(aa["queries"], threads=1)
    b = aa_ref.place(aa["queries"], threads=4)
    assert placements(a) == placements(b)


def test_concurrent_python_threads(aa, dna):
    refs = [
        pyepang.Reference(aa["tree"], aa["alignment"], aa["model"]),
        pyepang.Reference(dna["tree"], dna["alignment"], dna["model"]),
    ]
    tasks = [(refs[i % 2], [aa, dna][i % 2]["queries"]) for i in range(8)]
    sequential = [placements(r.place(q, threads=1)) for r, q in tasks]
    with ThreadPoolExecutor(max_workers=4) as executor:
        concurrent = list(
            executor.map(
                lambda task: placements(task[0].place(task[1], threads=1)), tasks
            )
        )

    assert sequential == concurrent


def test_jplace_roundtrip(aa, aa_ref, tmp_path):
    result = aa_ref.place(aa["queries"])
    out = tmp_path / "out.jplace"
    result.write_jplace(out)
    doc = json.loads(out.read_text())
    assert doc["version"] == 3
    assert doc["fields"] == list(pyepang.Placement._fields)
    assert doc["tree"] == result.tree
    assert [pq["n"] for pq in doc["placements"]] == [["Rat"], ["Carp"]]
    assert doc["placements"][0]["p"][0] == list(result[0].placements[0])


@pytest.mark.parametrize("masking", ["reference", "batch", "query"])
def test_empty_queries(aa_ref, masking):
    assert len(aa_ref.place([], masking=masking)) == 0


def test_masking_modes_keep_input_order(aa, aa_ref):
    for masking in ["reference", "batch", "query"]:
        result = aa_ref.place(aa["queries"], masking=masking)
        assert [pq.name for pq in result] == ["Rat", "Carp"]
        assert result.tree == aa_ref.newick()


def test_query_wrong_width(aa_ref):
    with pytest.raises(ValueError, match="length 3"):
        aa_ref.place([("q", "ACD")])


def test_query_invalid_character(aa_ref):
    with pytest.raises(ValueError, match="invalid character 'J'"):
        aa_ref.place([("q", "J" * 750)])


def test_query_all_gaps(aa_ref):
    with pytest.raises(ValueError, match="no non-gap"):
        aa_ref.place([("q", "-" * 750)])


def test_fixed_heuristic_requires_threshold(aa, aa_ref):
    with pytest.raises(ValueError, match="heuristic_threshold is required"):
        aa_ref.place(aa["queries"], heuristic="fixed")


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"heuristic": "magic"}, "heuristic must be one of"),
        ({"heuristic_threshold": 2.0}, r"heuristic_threshold must be within \[0, 1\]"),
        (
            {"filter_min": 5, "filter_max": 2},
            "filter_min and filter_max must satisfy 1 <= min <= max",
        ),
        ({"chunk_size": 0}, "chunk_size must be positive"),
        ({"masking": "everything"}, "masking must be one of"),
    ],
)
def test_bad_options(aa, aa_ref, kwargs, match):
    with pytest.raises(ValueError, match=match):
        aa_ref.place(aa["queries"], **kwargs)


def test_bad_model(aa, aa_ref):
    with pytest.raises(ValueError, match="Invalid model"):
        pyepang.Reference(aa["tree"], aa["alignment"], "XXX")


def test_missing_tup(aa):
    records = pyepang.read_fasta(aa["alignment"])[1:]
    with pytest.raises(ValueError, match="missing from the reference alignment"):
        pyepang.Reference(aa["tree"], records, "WAG")


def test_unaligned_reference(aa):
    records = pyepang.read_fasta(aa["alignment"])
    r, q = records[0]
    records[0] = (r, q[:-1])
    with pytest.raises(ValueError, match="must be aligned"):
        pyepang.Reference(aa["tree"], records, "WAG")


def test_polytomy(aa):
    records = pyepang.read_fasta(aa["alignment"])
    names = [name for name, _ in records]
    tree = "".join(
        [
            "(",
            ",".join(f"{n}:0.1" for n in names[:4]),
            ",(",
            ",".join(f"{n}:0.1" for n in names[4:]),
            "):0.1);",
        ]
    )
    with pytest.raises(
        ValueError, match=r"EPA-ng requires a fully resolved \(bifurcating\) tree"
    ):
        pyepang.Reference(tree, records, "WAG")


def test_bad_newick(aa):
    with pytest.raises(ValueError, match="Could not read the reference tree"):
        pyepang.Reference("((A,B),C)", pyepang.read_fasta(aa["alignment"]), "WAG")


def test_missing_tree_file(aa, tmp_path):
    with pytest.raises(FileNotFoundError):
        pyepang.Reference(tmp_path / "nope.newick", aa["alignment"], "WAG")
