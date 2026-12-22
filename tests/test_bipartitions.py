import pytest
from helpers import tree

from phylocompare.bipartitions import (
    TaxonIndex,
    compatible,
    extract_splits,
    format_group,
    max_splits,
)
from phylocompare.clade_analysis import compare_groups, split_frequencies


def groups(newick, mode):
    t = tree(newick)
    index = TaxonIndex.of(t.taxa)
    s = extract_splits(t, index, mode)
    return {format_group(m, index, mode) for m in s.nontrivial}


def compare(a, b, mode="unrooted"):
    ta, tb = tree(a), tree(b)
    index = TaxonIndex.of(ta.taxa)
    return compare_groups(extract_splits(ta, index, mode), extract_splits(tb, index, mode))


def test_unrooted_splits_by_hand():
    assert groups("((A,B),C,(D,E));", "unrooted") == {"A, B | C, D, E", "D, E | A, B, C"}


def test_rooted_clades_by_hand():
    assert groups("(((A,B),C),(D,E));", "rooted") == {"A, B", "A, B, C", "D, E"}


def test_root_position_is_irrelevant_only_when_unrooted():
    a, b = "(((A,B),C),(D,E));", "((A,B),(C,(D,E)));"
    assert groups(a, "unrooted") == groups(b, "unrooted")
    assert groups(a, "rooted") != groups(b, "rooted")


def test_root_edges_are_merged():
    t = tree("(((A:1,B:1)90:1,C:1)80:2,(D:1,E:1)70:3);")
    index = TaxonIndex.of(t.taxa)
    s = extract_splits(t, index, "unrooted")
    de = next(x for m, x in s.splits.items() if index.members(m) == ("D", "E"))
    assert (de.length, de.support) == (5, 70)


def test_root_edge_with_one_missing_length_is_missing():
    t = tree("((A:1,B:1):1,(C:1,D:1));")
    s = extract_splits(t, TaxonIndex.of(t.taxa), "unrooted")
    assert [s.splits[m].length for m in s.nontrivial] == [None]


def test_unary_chain_is_merged():
    t = tree("(((A:1,B:1):1):2,C:1,D:1);")
    for mode in ("rooted", "unrooted"):
        s = extract_splits(t, TaxonIndex.of(t.taxa), mode)
        assert [s.splits[m].length for m in s.nontrivial] == [3]


def test_star_tree_has_no_nontrivial_split():
    assert groups("(A,B,C,D,E);", "unrooted") == set()


@pytest.mark.parametrize(
    ("n", "mode", "expected"),
    [
        (3, "unrooted", 0),
        (4, "unrooted", 1),
        (10, "unrooted", 7),
        (3, "rooted", 1),
        (2, "rooted", 0),
    ],
)
def test_max_splits(n, mode, expected):
    assert max_splits(n, mode) == expected


def test_compatibility():
    assert compatible(0b0110, 0b1110)
    assert compatible(0b0110, 0b1000)
    assert not compatible(0b0110, 0b1100)


def test_unknown_mode():
    t = tree("(A,B,C);")
    with pytest.raises(ValueError, match="unknown mode"):
        extract_splits(t, TaxonIndex.of(t.taxa), "sideways")


def test_conflict_is_distinguished_from_lack_of_resolution():
    result = compare("((A,B),(C,D),(E,F));", "((A,C),B,D,E,F);")
    relation = {r.group.split(" |")[0]: (r.status, r.relation) for r in result.records}
    assert relation == {
        "A, B": ("unique_to_A", "conflicting"),
        "C, D": ("unique_to_A", "conflicting"),
        "E, F": ("unique_to_A", "compatible_but_absent"),
        "A, C": ("unique_to_B", "conflicting"),
    }
    counts = result.counts()
    assert (counts["conflicting_A"], counts["compatible_but_absent_A"]) == (2, 1)
    ac = next(r for r in result.records if r.members == ("A", "C"))
    assert ac.missing_from == "A"
    # AC contradicts AB and CD, which are listed first and second among the groups of A
    assert ac.conflicts_with == ("A1", "A2")


def test_long_side_of_a_split_is_counted():
    names = [f"x{i:02d}" for i in range(20)]
    text = f"(({names[0]},{names[1]}),{','.join(names[2:])});"
    assert groups(text, "unrooted") == {"x00, x01 | 18 other taxa"}


def test_shared_group_keeps_both_supports_and_lengths():
    r = compare("((A:1,B:1)90:2,C:1,D:1);", "((B:1,A:1)60:3,C:1,D:1);").records[0]
    assert (r.support_a, r.support_b, r.length_a, r.length_b) == (90, 60, 2, 3)


def test_frequencies():
    trees = [tree(x) for x in ("((A,B),C,D);", "((B,A),D,C);", "((A,C),B,D);")]
    index = TaxonIndex.of("ABCD")
    rows = split_frequencies([extract_splits(t, index, "unrooted") for t in trees])
    assert [(r["n_trees"], r["frequency"]) for r in rows] == [(2, 2 / 3), (1, 1 / 3)]
