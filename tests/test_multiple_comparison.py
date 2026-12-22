import numpy as np
import pytest
from helpers import EXAMPLES, random_newick, settings, tree

from phylocompare.clustering import cluster
from phylocompare.comparison import compare_pair
from phylocompare.errors import MetricUnavailableError, TreeValidationError
from phylocompare.interpretation import interpret_many
from phylocompare.multiple_comparison import compare_many
from phylocompare.parser import read_tree

NAMES = ("reference", "one_split_changed", "taxon_moved", "partly_unresolved", "distant_topology")


def simple(**kw):
    texts = ["((A,B),(C,D),(E,F));", "((B,A),(C,D),(F,E));", "((A,C),(B,E),(D,F));"]
    trees = [tree(x, n) for x, n in zip(texts, "xyz", strict=True)]
    return compare_many(trees, settings(**kw))


def test_matrix_by_hand():
    r = simple()
    assert r.matrices["rf"].tolist() == [[0, 0, 6], [0, 0, 6], [6, 6, 0]]
    assert r.similarity.tolist() == [[1, 1, 0], [1, 1, 0], [0, 0, 1]]
    s = r.summary()["rf"]
    assert (s.mean, s.median, s.minimum, s.maximum) == (4, 6, 0, 6)
    assert r.mean_distance_per_tree() == {"x": 3, "y": 3, "z": 6}
    assert r.topology_groups == (("x", "y"), ("z",))
    assert r.clusters == (1, 1, 2)


def test_missing_lengths_are_explained():
    r = simple()
    assert set(r.unavailable) == {"wrf", "bsd"}
    assert "A = x, B = y" in r.unavailable["wrf"]
    assert any("matrix was not computed" in s for s in interpret_many(r))
    with pytest.raises(MetricUnavailableError):
        simple(metric="wrf")


def test_example_collection():
    trees = [read_tree(EXAMPLES / f"{n}.nwk") for n in NAMES]
    r = compare_many(trees, settings())
    for m in r.matrices.values():
        assert np.array_equal(m, m.T)
        assert not np.diag(m).any()
    # Counted by hand from the Newick strings in data/example_trees.
    assert r.matrices["rf"][0].tolist() == [0, 2, 6, 2, 18]
    text = " ".join(interpret_many(r))
    assert "No two trees have the same topology" in text
    assert "not fully resolved" in text


def test_common_taxon_set_is_shared_by_all():
    trees = [
        tree(x, n)
        for x, n in (("((A,B),C,D,E);", "a"), ("((A,B),C,D,F);", "b"), ("((A,C),B,D);", "c"))
    ]
    r = compare_many(trees, settings(taxa="intersection"))
    assert r.taxa.shared == tuple("ABCD")
    assert r.max_rf == 2
    assert "pruned to the taxa shared by every tree" in " ".join(interpret_many(r))


def test_needs_two_trees():
    with pytest.raises(TreeValidationError, match="at least two"):
        compare_many([tree("(A,B,C,D);")], settings())


def test_rooted_mode_mentions_presumed_roots():
    trees = [tree("(((A,B),C),D);", "a"), tree("(((A,C),B),D);", "b")]
    r = compare_many(trees, settings(mode="rooted"))
    assert r.matrices["rf"][0, 1] == 2
    assert "arbitrary roots" in " ".join(interpret_many(r))


def test_average_linkage_by_hand():
    d = np.array([[0, 2, 6], [2, 0, 10], [6, 10, 0]], dtype=float)
    # 0 and 1 merge at 2, then with 2 at (6 + 10) / 2 = 8
    c = cluster(d)
    assert c.linkage[:, 2].tolist() == [2, 8]
    # condensed (2, 6, 10) against cophenetic (2, 8, 8)
    assert c.cophenetic_correlation == pytest.approx(np.sqrt(3) / 2)
    assert cluster(np.zeros((3, 3))).cophenetic_correlation is None


@pytest.mark.parametrize("mode", ["rooted", "unrooted"])
@pytest.mark.parametrize("scaling", ["none", "total"])
def test_matrices_equal_pairwise_results(rng, mode, scaling):
    kw = {"mode": mode, "length_scaling": scaling}
    trees = [
        tree(random_newick(rng, 10, rooted=mode == "rooted", polytomies=0.3), f"t{i}")
        for i in range(7)
    ]
    many = compare_many(trees, settings(**kw))
    for i in range(7):
        for j in range(i):
            pair = compare_pair(trees[i], trees[j], settings(**kw))
            assert many.matrices["rf"][i, j] == pair.rf.rf
            assert many.matrices["nrf"][i, j] == pytest.approx(pair.rf.normalized)
            assert many.matrices["wrf"][i, j] == pytest.approx(pair.weighted.weighted_rf)
            assert many.matrices["bsd"][i, j] == pytest.approx(pair.weighted.branch_score)


def test_star_trees_only():
    stars = [tree("(A,B,C,D);", n) for n in "ab"]
    assert not compare_many(stars, settings()).matrices["rf"].any()
