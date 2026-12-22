import pytest
from helpers import tree

from phylocompare.bipartitions import TaxonIndex, extract_splits
from phylocompare.branch_analysis import compare_branches, relative_difference


def run(a, b):
    sets = []
    for x in (a, b):
        t = tree(x)
        sets.append(extract_splits(t, TaxonIndex.of(t.taxa), "unrooted"))
    return compare_branches(*sets)


A = "((A:1,B:2):3,C:4,(D:5,E:6):7);"
B = "((A:2,C:4):1,B:2,(D:5,E:8):5);"


def test_only_shared_branches_are_matched():
    r = run(A, B)
    # five terminal branches and DE; differences -1, 0, 0, 0, -2, +2
    assert r.n_measured == 6
    assert sorted(p.difference for p in r.pairs) == [-2, -1, 0, 0, 0, 2]
    assert r.mean_difference == pytest.approx(-1 / 6)
    assert r.mean_absolute_difference == pytest.approx(5 / 6)
    assert (r.median_absolute_difference, r.max_absolute_difference) == (0.5, 2)
    assert r.total_length_ratio == pytest.approx(28 / 27)
    assert [p.terminal for p in r.pairs].count(False) == 1


def test_perfect_correlation_under_scaling():
    r = run(A, "((A:10,B:20):30,C:40,(D:50,E:60):70);")
    assert (r.pearson_r, r.spearman_rho) == (pytest.approx(1), pytest.approx(1))
    assert "factor of 10" in r.warnings[0]
    assert "same units" in r.warnings[1]


def test_no_lengths():
    r = run("((A,B),C,D);", "((A,B),C,D);")
    assert r.n_measured == 0
    assert r.mean_difference is None
    assert all(p.relative_difference is None for p in r.pairs)


def test_constant_lengths_have_no_correlation():
    r = run("((A:1,B:1):1,C:1,D:1);", A.replace(",(D:5,E:6):7", ",D:1"))
    assert r.pearson_r is None


def test_zero_length_tree_is_flagged():
    r = run("((A:0,B:0):0,C:0,D:0);", "((A:1,B:1):1,C:1,D:1);")
    assert "zero total length" in r.warnings[0]


@pytest.mark.parametrize(
    ("a", "b", "expected"), [(1, 3, 1.0), (0, 2, 2.0), (0, 0, None), (-1, 2, None)]
)
def test_relative_difference(a, b, expected):
    assert relative_difference(a, b) == expected
