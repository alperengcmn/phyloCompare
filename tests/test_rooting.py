import pytest
from helpers import random_newick, tree

from phylocompare.bipartitions import TaxonIndex, extract_splits
from phylocompare.errors import RootingError
from phylocompare.rooting import prepare_rooting, root_with_outgroup
from phylocompare.tree import Rooting, display_root_at_tip


def test_outgroup_rooting_by_hand():
    t = root_with_outgroup(tree("((A:1,B:2)90:3,C:4,(D:5,E:6)80:7);"), ["D", "E"])
    # Branch DE (7) is halved; the old top node now sits below the new root.
    assert t.to_newick() == "((D:5.0,E:6.0)80:3.5,((A:1.0,B:2.0)90:3.0,C:4.0)80:3.5);"
    assert t.rooting is Rooting.ROOTED


def test_support_follows_its_branch():
    t = root_with_outgroup(tree("(((A,B)90,C)80,D,E);"), ["A"])
    # Edges of the original: AB|CDE has 90, ABC|DE has 80.
    index = TaxonIndex.of(t.taxa)
    s = extract_splits(t, index, "unrooted")
    assert {index.members(m): s.splits[m].support for m in s.nontrivial} == {
        ("C", "D", "E"): 90,
        ("D", "E"): 80,
    }


def test_already_rooted_there():
    text = "((A:1,B:1):1,(C:1,D:1):3);"
    assert root_with_outgroup(tree(text), ["C", "D"]).to_newick() == tree(text).to_newick()


def test_rerooting_never_changes_the_unrooted_tree(rng):
    for _ in range(40):
        t = tree(random_newick(rng, 12, rooted=rng.random() < 0.5, polytomies=0.2))
        index = TaxonIndex.of(t.taxa)
        before = extract_splits(t, index, "unrooted").splits
        taxon = rng.choice(index.taxa)
        for other in (root_with_outgroup(t, [taxon]), display_root_at_tip(t, taxon)):
            after = extract_splits(other, index, "unrooted").splits
            assert after.keys() == before.keys()
            for m in before:
                assert after[m].length == pytest.approx(before[m].length)


def test_display_root_is_independent_of_the_file_root():
    a = display_root_at_tip(tree("(((A:1,B:1):1,C:1):2,(D:1,E:1):3);"), "A")
    b = display_root_at_tip(tree("((A:1,B:1):1,C:1,(D:1,E:1):5);"), "A")
    assert sorted(e.length for e in a.edges()) == sorted(e.length for e in b.edges())
    assert a.root_degree == b.root_degree == 3


@pytest.mark.parametrize(
    ("outgroup", "message"),
    [
        (["Z"], "not in the tree: Z"),
        (list("ABCDE"), "every taxon"),
        (["A", "D"], "not separated"),
    ],
)
def test_bad_outgroups(outgroup, message):
    with pytest.raises(RootingError, match=message):
        root_with_outgroup(tree("((A,B),C,(D,E));"), outgroup)


@pytest.mark.parametrize("text", ["[&U] ((A,B),C);", "((A,B),C,D);"])
def test_rooted_mode_refuses_unrooted_trees(text):
    with pytest.raises(RootingError, match="--outgroup"):
        prepare_rooting(tree(text), "rooted")
    t, info = prepare_rooting(tree(text), "rooted", assume_rooted=True)
    assert t.rooting is Rooting.ROOTED
    assert info.warnings


def test_rooting_basis():
    assert prepare_rooting(tree("[&R] ((A,B),C);"), "rooted")[1].basis == "declared in the file"
    info = prepare_rooting(tree("((A,B),C);"), "rooted")[1]
    assert info.basis == "presumed from a bifurcating top node"
    assert "arbitrary roots" in info.warnings[0]
    assert prepare_rooting(tree("((A,B),C);"), "unrooted")[1].basis == "root position ignored"
    info = prepare_rooting(tree("((A,B),C,D);"), "rooted", ["D"])[1]
    assert (info.basis, info.outgroup, info.declared) == ("outgroup", ("D",), "unspecified")
