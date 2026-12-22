"""Scientific validation: hand-derived cases, metric properties and DendroPy."""

import json
import math

import dendropy
import pytest
from dendropy.calculate import treecompare
from helpers import ROOT, random_newick, tree

from phylocompare.bipartitions import TaxonIndex, extract_splits
from phylocompare.rf_distance import robinson_foulds
from phylocompare.weighted_distance import weighted_distances

CASES = json.loads((ROOT / "data" / "validation" / "cases.json").read_text("utf-8"))


def splits(newick, mode):
    t = tree(newick)
    return extract_splits(t, TaxonIndex.of(t.taxa), mode)


@pytest.mark.parametrize("case", CASES, ids=lambda c: c["id"])
def test_hand_derived_cases(case):
    a, b = splits(case["a"], case["mode"]), splits(case["b"], case["mode"])
    r = robinson_foulds(a, b)
    for key in ("rf", "max_rf", "shared", "unique_a", "unique_b"):
        assert getattr(r, key) == case[key], key
    assert r.normalized == pytest.approx(case["rf"] / case["max_rf"])
    if "weighted_rf" in case:
        w = weighted_distances(a, b)
        assert w.weighted_rf == pytest.approx(case["weighted_rf"])
        assert w.branch_score == pytest.approx(math.sqrt(case["branch_score_squared"]))


def test_both_normalisations_with_polytomy():
    r = robinson_foulds(
        splits("((A,B),(C,D),(E,F));", "unrooted"), splits("((A,B),(C,D),E,F);", "unrooted")
    )
    assert (r.normalized, r.normalized_by_splits) == (pytest.approx(1 / 6), pytest.approx(1 / 5))
    assert (r.fully_resolved_a, r.fully_resolved_b) == (True, False)
    assert r.similarity == pytest.approx(5 / 6)


def test_undefined_normalisations_are_none():
    star = splits("(A,B,C,D);", "unrooted")
    assert robinson_foulds(star, star).normalized_by_splits is None
    tiny = splits("(A,B,C);", "unrooted")
    r = robinson_foulds(tiny, tiny)
    assert (r.rf, r.normalized, r.similarity) == (0, None, None)


def test_incomparable_inputs_are_refused():
    a = splits("((A,B),C,D);", "unrooted")
    with pytest.raises(ValueError, match="different taxon sets"):
        robinson_foulds(a, splits("((A,B),C,E);", "unrooted"))
    with pytest.raises(ValueError, match="rooted clades"):
        robinson_foulds(a, splits("((A,B),C,D);", "rooted"))


@pytest.mark.parametrize("mode", ["rooted", "unrooted"])
def test_metric_properties(rng, mode):
    for _ in range(40):
        a, b, c = (
            splits(random_newick(rng, 9, rooted=mode == "rooted", polytomies=0.2), mode)
            for _ in range(3)
        )
        for d in (
            lambda x, y: robinson_foulds(x, y).rf,
            lambda x, y: weighted_distances(x, y).weighted_rf,
            lambda x, y: weighted_distances(x, y).branch_score,
        ):
            assert d(a, a) == 0
            assert d(a, b) == d(b, a)
            assert d(a, c) <= d(a, b) + d(b, c) + 1e-9
        assert 0 <= robinson_foulds(a, b).normalized <= 1


def dendropy_distances(a, b):
    namespace = dendropy.TaxonNamespace()
    trees = [dendropy.Tree.get(data=x, schema="newick", taxon_namespace=namespace) for x in (a, b)]
    return (
        treecompare.symmetric_difference(*trees),
        treecompare.weighted_robinson_foulds_distance(*trees),
        treecompare.euclidean_distance(*trees),
    )


@pytest.mark.parametrize("polytomies", [0.0, 0.4])
@pytest.mark.parametrize("mode", ["rooted", "unrooted"])
def test_agrees_with_dendropy(rng, mode, polytomies):
    different = 0
    for _ in range(60):
        n = rng.randint(4, 25)
        a, b = (
            random_newick(rng, n, rooted=mode == "rooted", polytomies=polytomies) for _ in range(2)
        )
        sa, sb = splits(a, mode), splits(b, mode)
        w = weighted_distances(sa, sb)
        rf, wrf, bsd = dendropy_distances(a, b)
        assert robinson_foulds(sa, sb).rf == rf
        assert w.weighted_rf == pytest.approx(wrf)
        assert w.branch_score == pytest.approx(bsd)
        different += rf > 0
    assert different > 30  # the comparison is not vacuous
