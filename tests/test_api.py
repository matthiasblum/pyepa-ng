import json
from concurrent.futures import ThreadPoolExecutor

import pytest

import pyepang


@pytest.fixture(scope="module")
def aa_ref(aa):
    return pyepang.Reference(
        aa["tree"],
        aa["alignment"],
        aa["model"]
    )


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
        assert 0<= pq.best.edge_num < aa_ref.num_branches


def test_input_types_are_equivalent(aa, aa_ref):
    records = pyepang.read_fasta(aa["queries"])
    a = aa_ref.place(aa["queries"])
    b = aa_ref.place(records)
    c = aa_ref.place(dict(records))
    assert placements(a) == placements(b) == placements(c)


def test_newick_string_and_mapping_reference(aa, aa_ref):
    ref = pyepang.Reference(
        aa["tree"].read_text(),
        dict(pyepang.read_fasta(aa["alignment"])),
        "WAG"
    )
    assert placements(ref.place(aa["queries"])) == placements(aa_ref.place(aa["queries"]))


def test_batch_independence(aa, aa_ref):
    # With the reference-only mask, a query's result does not depend on its batch
    records = pyepang.read_fasta(aa["queries"])
    together = aa_ref.place(records)
    alone = [aa_ref.place([r])[0] for r in records]
    chunked = aa_ref.place(records, chunk_size=1)
    assert placements(together) == [(pq.name, pq.placements) for pq in alone]
    assert placements(together) == placements(chunked)
