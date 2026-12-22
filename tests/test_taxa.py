import pytest
from helpers import tree

from phylocompare.errors import TaxonMismatchError
from phylocompare.taxa import find_label_variants, harmonise
from phylocompare.tree import prune_to

A = "((A:1,B:2):3,(C:4,X:5):6,(D:7,E:8):9);"
B = "((A:1,B:1):1,(C:1,D:1):1,(E:1,Y:1):1);"


def pair():
    return [tree(A, "a"), tree(B, "b")]


def test_strict_refuses_and_names_the_taxa():
    with pytest.raises(TaxonMismatchError, match=r"a: X; b: Y.*--taxa intersection"):
        harmonise(pair(), "strict", "unrooted")


def test_intersection_prunes_copies_and_reports():
    originals = pair()
    before = [t.to_newick() for t in originals]
    pruned, report = harmonise(originals, "intersection", "unrooted")
    assert [t.to_newick() for t in originals] == before
    assert all(t.taxa == set("ABCDE") for t in pruned)
    assert report.removed == {"a": ("X",), "b": ("Y",)}
    assert not report.identical
    assert "pruned 1 taxa: X" in pruned[0].history


def test_pruning_adds_edge_lengths():
    # C hung below an edge of length 6; after removing X that node disappears: 4 + 6 = 10
    assert prune_to(tree(A), "ABCDE").to_newick() == "((A:1.0,B:2.0):3.0,C:10.0,(D:7.0,E:8.0):9.0);"


def test_pruning_collapses_the_top_node():
    t = tree("((A:1,(B:1,C:1)90:1)80:1,D:1);")
    assert prune_to(t, "ABC").to_newick() == "(A:1.0,(B:1.0,C:1.0)90:1.0);"


def test_pruning_with_unknown_length_stays_unknown():
    assert prune_to(tree("((A:1,X:1),B:1,C:1);"), "ABC").root.children[0].length is None


def test_pruning_inherits_support_when_a_node_disappears():
    t = prune_to(tree("(((A,B),X)70,C,D);"), "ABCD")
    assert t.root.children[0].support == 70


def test_pruning_preserves_path_lengths(rng):
    from helpers import random_newick

    def distances(t):
        paths = {}
        stack = [(t.root, [])]
        while stack:
            node, path = stack.pop()
            if node.is_leaf:
                paths[node.name] = dict(path)
            stack.extend((c, [*path, (id(c), c.length)]) for c in node.children)
        return {
            (x, y): sum(v for k, v in (paths[x].items() ^ paths[y].items()))
            for x in paths
            for y in paths
        }

    for _ in range(20):
        t = tree(random_newick(rng, 12, rooted=True, polytomies=0.3))
        keep = rng.sample(sorted(t.taxa), 6)
        full, small = distances(t), distances(prune_to(t, keep))
        assert small == {k: full[k] for k in small}


@pytest.mark.parametrize(("mode", "n"), [("unrooted", 4), ("rooted", 3)])
def test_too_few_shared_taxa(mode, n):
    text = "(" + ",".join("ABCD"[: n - 1]) + ");"
    with pytest.raises(TaxonMismatchError, match=f"needs at least {n}"):
        harmonise([tree(text, "a"), tree(text, "b")], "strict", mode)


def test_label_variants_are_suggested_never_merged():
    assert find_label_variants({"Mus_musculus", "Mus musculus", "Homo"}) == (
        ("Mus musculus", "Mus_musculus"),
    )
    a = tree("(('Mus musculus',B),C,D);", "a")
    b = tree("((Mus_musculus,B),C,D);", "b")
    with pytest.raises(
        TaxonMismatchError, match="written differently: Mus musculus / Mus_musculus"
    ):
        harmonise([a, b], "strict", "unrooted")
