import pytest
from helpers import tree

from phylocompare.errors import TreeValidationError
from phylocompare.validation import ensure_valid, validate_tree


def codes(newick):
    return {i.code for i in validate_tree(tree(newick))}


@pytest.mark.parametrize(
    ("newick", "code"),
    [
        ("(A,(B,A),C);", "duplicate_taxa"),
        ("(A,,B);", "unnamed_tip"),
        ("();", "unnamed_tip"),
        ("(A,B);", "few_taxa"),
        ("(A,((B,C)),D);", "unary_node"),
        ("(A,B,(C,D,E));", "polytomy"),
        ("(A,B,C,D);", "polytomy"),
        ("[&R] (A,B,C);", "polytomy"),
        ("(A,B,C);", "no_lengths"),
        ("(A:1,B:1,C);", "missing_lengths"),
        ("(A:0,B:1,C:1);", "zero_lengths"),
        ("((A:1,B:1):0,C:1,D:1);", "zero_internal"),
        ("(A:-0.1,B:1,C:1);", "negative_lengths"),
        ("(A,B,C);", "rooting_unspecified"),
        ("(A,B,C):1;", "parser_note"),
    ],
)
def test_issue_is_detected(newick, code):
    assert code in codes(newick)


def test_clean_tree_has_no_issues():
    assert codes("[&U] ((A:1,B:1):1,C:1,D:1);") == set()


def test_top_trifurcation_of_unrooted_tree_is_not_a_polytomy():
    assert "polytomy" not in codes("((A,B),C,D);")


def test_ensure_valid_reports_all_errors():
    with pytest.raises(TreeValidationError, match=r"no taxon label; duplicate taxon label\(s\): A"):
        ensure_valid(tree("(A,A,);"))


def test_long_lists_are_shortened():
    text = "(" + ",".join(f"x{i:02d},x{i:02d}" for i in range(15)) + ");"
    message = next(i.message for i in validate_tree(tree(text)) if i.code == "duplicate_taxa")
    assert message.endswith("and 5 more")
