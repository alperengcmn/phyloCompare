import pytest
from helpers import EXAMPLES, settings, tree

from phylocompare.comparison import compare_pair, unique_names
from phylocompare.errors import MetricUnavailableError, TaxonMismatchError, TreeValidationError
from phylocompare.interpretation import interpret_pair
from phylocompare.parser import read_tree


def example(a, b, **kw):
    return compare_pair(
        read_tree(EXAMPLES / f"{a}.nwk"), read_tree(EXAMPLES / f"{b}.nwk"), settings(**kw)
    )


def test_root_position_only():
    r = example("rooted_position_1", "rooted_position_2", mode="rooted")
    assert (r.rf.rf, r.unrooted_rf.rf) == (2, 0)
    assert any("only in the position of the root" in s for s in interpret_pair(r))
    assert r.primary_groups.kind == "clade"
    u = example("rooted_position_1", "rooted_position_2")
    assert (u.rf.rf, u.weighted.weighted_rf) == (0, pytest.approx(0))
    assert (u.clades, u.unrooted_rf) == (None, None)


def test_taxon_policies():
    with pytest.raises(TaxonMismatchError):
        example("reference", "fewer_taxa")
    r = example("reference", "fewer_taxa", taxa="intersection")
    assert r.rf.n_taxa == 8
    assert any("8 shared taxa only" in s for s in interpret_pair(r))


def test_pruning_does_not_turn_an_unrooted_tree_into_a_rooted_one():
    # Removing X leaves a top node with two children, which must not count as a root.
    r = compare_pair(
        tree("(X,A,((B,C),(D,E)));", "a"), tree("((A,B),C,(D,E));", "b"),
        settings(taxa="intersection"),
    )  # fmt: skip
    assert r.analysed[0].root_degree == 2
    assert not r.statistics[0].root_dependent_valid


@pytest.mark.parametrize("metric", ["wrf", "bsd"])
def test_requested_metric_must_exist(metric):
    a = tree("((A,B),C,D);")
    with pytest.raises(MetricUnavailableError, match="lacks a length"):
        compare_pair(a, a, settings(metric=metric))
    assert compare_pair(a, a, settings()).weighted.available is False


def test_headline_follows_metric():
    values = [
        example("reference", "one_split_changed", metric=m).headline
        for m in ("rf", "nrf", "wrf", "bsd")
    ]
    assert values[:2] == [2, pytest.approx(2 / 18)]
    assert values[2] > values[3] > 0


def test_invalid_tree_is_refused():
    with pytest.raises(TreeValidationError, match="duplicate"):
        compare_pair(tree("(A,A,B,C);"), tree("(A,B,C,D);"), settings())


def test_names_are_made_unique():
    t = tree("(A,B,C);", "x")
    assert [u.name for u in unique_names([t, t, t])] == ["x", "x (2)", "x (3)"]
    assert t.name == "x"


@pytest.mark.parametrize(
    ("a", "b", "kw", "phrase"),
    [
        ("((A:1,B:1):1,C:1,D:1);", "((A:2,B:1):1,C:1,D:1);", {}, "agree in topology but not"),
        ("((A,B),(C,D),(E,F));", "((A,B),(C,D),E,F);", {}, "not to disagreement"),
        ("((A,B),(C,D),E,F);", "((A,C),B,D,E,F);", {}, "Trees A and B are not fully resolved"),
        ("((A,B),(C,D),(E,F));", "((A,C),B,D,E,F);", {}, "merely unresolved"),
        ("(A,B,C,D);", "(A,B,C,D);", {}, "undefined (neither tree"),
        ("((A,B)90,C,D);", "((A,C)40,B,D);", {}, "weakly supported"),
        ("(((A,B),C),D);", "(((A,C),D),B);", {"mode": "rooted"}, "Ignoring the root"),
        ("(((A,B),C),D);", "(((A,C),D),B);", {"mode": "rooted"}, "arbitrary roots"),
    ],
)
def test_interpretation(a, b, kw, phrase):
    result = compare_pair(tree(a, "a"), tree(b, "b"), settings(**kw))
    assert any(phrase in s for s in interpret_pair(result))


def test_three_taxa_rooted_has_no_unrooted_counterpart():
    r = compare_pair(tree("[&R] ((A,B),C);"), tree("[&R] ((A,C),B);"), settings(mode="rooted"))
    assert (r.rf.rf, r.rf.max_rf, r.unrooted_rf) == (2, 2, None)
