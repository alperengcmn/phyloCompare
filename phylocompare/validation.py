"""Structural checks applied to every tree before analysis."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass

from phylocompare.errors import TreeValidationError
from phylocompare.tree import PhyloTree, Rooting


@dataclass(frozen=True)
class Issue:
    severity: str  # error | warning | info
    code: str
    message: str

    def to_dict(self) -> dict[str, str]:
        return asdict(self)


def _shorten(items: list[str], limit: int = 10) -> str:
    text = ", ".join(items[:limit])
    return text + (f" and {len(items) - limit} more" if len(items) > limit else "")


def validate_tree(tree: PhyloTree) -> list[Issue]:
    """Return every issue found. Errors make the tree unusable; warnings do not."""
    issues: list[Issue] = []

    def add(severity: str, code: str, message: str) -> None:
        issues.append(Issue(severity, code, message))

    names = [n.name for n in tree.root.leaves()]
    unnamed = sum(1 for n in names if not n)
    if unnamed:
        add("error", "unnamed_tip", f"{unnamed} terminal node(s) have no taxon label")
    duplicates = sorted(n for n, c in Counter(n for n in names if n).items() if c > 1)
    if duplicates:
        add("error", "duplicate_taxa", f"duplicate taxon label(s): {_shorten(duplicates)}")
    if len(names) < 3:
        add(
            "warning",
            "few_taxa",
            f"number of taxa is {len(names)}: the tree holds no topological information",
        )

    nodes = list(tree.root.preorder())
    unary = sum(1 for n in nodes if len(n.children) == 1)
    if unary:
        add("warning", "unary_node", f"{unary} internal node(s) have a single child")

    poly = polytomy_count(tree)
    if poly:
        add("warning", "polytomy", f"the tree is not fully resolved (polytomies: {poly})")

    edges = tree.edges()
    lengths = [e.length for e in edges]
    missing = sum(1 for x in lengths if x is None)
    if edges and missing == len(edges):
        add("info", "no_lengths", "no branch lengths: only topology can be compared")
    elif missing:
        add("warning", "missing_lengths", f"{missing} of {len(edges)} branches have no length")
    zero = sum(1 for x in lengths if x == 0)
    if zero:
        add("warning", "zero_lengths", f"{zero} branch(es) have length zero")
    zero_internal = sum(1 for e in edges if e.length == 0 and e.children)
    if zero_internal:
        add(
            "warning",
            "zero_internal",
            f"{zero_internal} internal branch(es) have length zero: the resolution there is "
            "arbitrary but is still counted as a split",
        )
    negative = sum(1 for x in lengths if x is not None and x < 0)
    if negative:
        add(
            "warning",
            "negative_lengths",
            f"{negative} branch(es) have negative length (can occur in neighbour-joining trees)",
        )

    if tree.rooting is Rooting.UNSPECIFIED:
        shape = "two" if tree.root_degree == 2 else str(tree.root_degree)
        add(
            "info",
            "rooting_unspecified",
            f"the file does not state whether the tree is rooted (the top node has {shape} "
            "children)",
        )
    for note in tree.notes:
        add("info", "parser_note", note)
    return issues


def polytomy_count(tree: PhyloTree) -> int:
    """Count nodes with unresolved branching.

    A top node with three children is how an unrooted binary tree is written, so it counts
    as a polytomy only when the file declares the tree rooted.
    """
    count = 0
    for node in tree.root.preorder():
        limit = 3 if node is tree.root and tree.rooting is not Rooting.ROOTED else 2
        count += len(node.children) > limit
    return count


def ensure_valid(tree: PhyloTree) -> list[Issue]:
    """Validate and raise if any error-level issue exists."""
    issues = validate_tree(tree)
    errors = [i.message for i in issues if i.severity == "error"]
    if errors:
        raise TreeValidationError(f"{tree.source} ({tree.name}): {'; '.join(errors)}")
    return issues
