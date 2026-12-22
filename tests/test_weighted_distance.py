import pytest
from helpers import tree

from phylocompare.bipartitions import TaxonIndex, extract_splits
from phylocompare.weighted_distance import weighted_distances

A = "((A:1,B:2):3,C:4,(D:5,E:6):7);"  # total 28
B = "((A:2,C:4):1,B:2,(D:5,E:8):5);"  # total 27


def run(a, b, **kw):
    sets = []
    for x in (a, b):
        t = tree(x)
        sets.append(extract_splits(t, TaxonIndex.of(t.taxa), "unrooted"))
    return weighted_distances(*sets, **kw)


def test_relative_value():
    r = run(A, B)
    assert (r.total_length_a, r.total_length_b) == (28, 27)
    assert r.relative_weighted_rf == pytest.approx(9 / 55)


def test_missing_lengths_make_the_metric_unavailable():
    r = run("((A:1,B:2),C:4,(D:5,E:6):7);", B)
    assert not r.available
    assert r.weighted_rf is None
    assert r.reason == "tree A lacks a length on 1 of 7 branches"
    both = run("((A,B),C,(D,E));", "((A,B),C,(D,E));")
    assert "tree A" in both.reason
    assert "tree B" in both.reason


def test_missing_as_zero_is_explicit():
    # AB contributes 0 instead of 3, so 9 - 3 = 6
    r = run("((A:1,B:2),C:4,(D:5,E:6):7);", B, missing="zero")
    assert r.weighted_rf == 6
    assert r.notes == ("1 missing length(s) in tree A were set to 0",)


def test_scaling_removes_a_constant_factor():
    double = "((A:2,B:4):6,C:8,(D:10,E:12):14);"
    assert run(A, double).weighted_rf == 28
    r = run(A, double, scaling="total")
    assert r.weighted_rf == pytest.approx(0)
    assert "divided by the total length" in r.notes[0]


def test_scaling_needs_positive_total():
    zero = "((A:0,B:0):0,C:0,(D:0,E:0):0);"
    assert "positive total" in run(zero, A, scaling="total").reason
    assert run(zero, zero).relative_weighted_rf is None
    assert run(zero, zero).weighted_rf == 0


def test_negative_lengths_disable_only_the_relative_value():
    r = run("((A:-1,B:2):3,C:4,(D:5,E:6):7);", A)
    assert (r.weighted_rf, r.relative_weighted_rf) == (2, None)


def test_bad_option():
    with pytest.raises(ValueError, match="unknown"):
        run(A, B, missing="guess")
