import pytest
from helpers import tree

from phylocompare.statistics import cherry_count, colless, compute_statistics, sackin

CATERPILLAR = "[&R] (((A:1,B:1):1,C:2):1,D:3);"
BALANCED = "[&R] ((A:1,B:1):1,(C:1,D:1):1);"


def test_counts_and_lengths_by_hand():
    s = compute_statistics(tree("[&R] ((A:1,B:2):3,(C:4,D:0):5);"))
    assert (s.n_taxa, s.n_terminal_nodes, s.n_internal_nodes, s.n_branches) == (4, 4, 3, 6)
    assert (s.total_length, s.mean_branch_length, s.median_branch_length) == (15, 2.5, 2.5)
    assert (s.min_branch_length, s.max_branch_length, s.n_zero_lengths) == (0, 5, 1)
    # tips lie at 4, 5, 9 and 5
    assert (s.max_root_to_tip, s.mean_root_to_tip, s.max_depth_edges) == (9, 5.75, 2)


def test_balance_by_hand():
    # Caterpillar: tip depths 3+3+2+1 = 9; |2-1| + |3-1| + |1-1| = 3, the maximum for n = 4
    s = compute_statistics(tree(CATERPILLAR))
    assert (s.sackin_index, s.colless_index, s.colless_normalized, s.cherries) == (9, 3, 1.0, 1)
    s = compute_statistics(tree(BALANCED))
    assert (s.sackin_index, s.colless_index, s.colless_normalized, s.cherries) == (8, 0, 0.0, 2)


def test_colless_is_undefined_for_polytomies():
    root = tree("[&R] ((A,B,C),D);").root
    assert colless(root) is None
    assert (sackin(root), cherry_count(root)) == (7, 0)


def test_unrooted_tree_has_no_balance():
    s = compute_statistics(tree("[&U] ((A,B),(C,D));"))
    assert not s.root_dependent_valid
    assert (s.sackin_index, s.colless_index, s.cherries) == (None, None, None)


def test_undeclared_rooting_depends_on_top_node():
    assert compute_statistics(tree("((A,B),(C,D));")).root_dependent_valid
    assert not compute_statistics(tree("((A,B),C,D);")).root_dependent_valid


def test_missing_lengths_are_not_imputed():
    s = compute_statistics(tree("((A:1,B):3,C:2,D:2);"))
    assert (s.n_missing_lengths, s.total_length, s.max_root_to_tip) == (1, None, None)
    assert s.mean_branch_length == 2
    s = compute_statistics(tree("((A,B),C,D);"))
    assert (s.mean_branch_length, s.max_branch_length) == (None, None)


def test_resolution():
    assert compute_statistics(tree("((A,B),C,D,E);")).resolution == pytest.approx(0.5)
    assert compute_statistics(tree("(A,B,C);")).resolution is None
    assert compute_statistics(tree("A;")).n_branches == 0
