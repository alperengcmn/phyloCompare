"""Descriptive statistics of a single tree, as encoded in the file."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from phylocompare.bipartitions import UNROOTED, TaxonIndex, extract_splits, max_splits
from phylocompare.tree import Node, PhyloTree, Rooting
from phylocompare.validation import polytomy_count


@dataclass(frozen=True)
class TreeStatistics:
    """``root_dependent_valid`` tells whether depth and balance refer to a real root.

    Depth values are always computed from the top node of the file. If the tree is not
    rooted, that node is a notational device and those values have no biological meaning.
    Balance indices are left empty in that case.
    """

    name: str
    n_taxa: int
    n_terminal_nodes: int
    n_internal_nodes: int
    n_branches: int
    n_polytomies: int
    resolution: float | None
    root_dependent_valid: bool
    max_depth_edges: int
    max_root_to_tip: float | None
    mean_root_to_tip: float | None
    total_length: float | None
    mean_branch_length: float | None
    median_branch_length: float | None
    min_branch_length: float | None
    max_branch_length: float | None
    n_missing_lengths: int
    n_zero_lengths: int
    n_negative_lengths: int
    sackin_index: int | None
    colless_index: int | None
    colless_normalized: float | None
    cherries: int | None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def is_treated_as_rooted(tree: PhyloTree) -> bool:
    """Declared rooted, or undeclared with a bifurcating top node."""
    if tree.rooting is Rooting.UNSPECIFIED:
        return tree.root_degree == 2
    return tree.rooting is Rooting.ROOTED


def sackin(root: Node) -> int:
    """Sum over all tips of the number of internal nodes above them (Sackin 1972)."""
    total, stack = 0, [(root, 0)]
    while stack:
        node, depth = stack.pop()
        if node.children:
            stack.extend((c, depth + 1) for c in node.children)
        else:
            total += depth
    return total


def colless(root: Node) -> int | None:
    """Sum over internal nodes of |left tips - right tips| (Colless 1982).

    Defined here for strictly bifurcating trees only; otherwise None.
    """
    tips: dict[int, int] = {}
    total = 0
    for node in root.postorder():
        if not node.children:
            tips[id(node)] = 1
            continue
        if len(node.children) != 2:
            return None
        left, right = (tips.pop(id(c)) for c in node.children)
        total += abs(left - right)
        tips[id(node)] = left + right
    return total


def cherry_count(root: Node) -> int:
    """Internal nodes whose children are exactly two tips."""
    return sum(
        1 for n in root.preorder() if len(n.children) == 2 and all(c.is_leaf for c in n.children)
    )


def compute_statistics(tree: PhyloTree, rooted: bool | None = None) -> TreeStatistics:
    """Compute all statistics. Lengths of missing branches are never imputed.

    ``rooted`` overrides the inference from the tree itself. Callers that prune must pass
    it, because pruning an unrooted tree can leave a top node with two children.
    """
    nodes = list(tree.root.preorder())
    n_tips = sum(1 for n in nodes if n.is_leaf)
    edges = tree.edges()
    known = np.array([e.length for e in edges if e.length is not None], dtype=float)
    complete = tree.has_all_lengths

    depths: list[int] = []
    distances: list[float] = []
    stack: list[tuple[Node, int, float]] = [(tree.root, 0, 0.0)]
    while stack:
        node, depth, distance = stack.pop()
        if node.is_leaf:
            depths.append(depth)
            distances.append(distance)
        for child in node.children:
            stack.append((child, depth + 1, distance + (child.length or 0.0)))

    if rooted is None:
        rooted = is_treated_as_rooted(tree)
    splits = extract_splits(tree, TaxonIndex.of(tree.taxa), UNROOTED)
    possible = max_splits(n_tips, UNROOTED)
    colless_value = colless(tree.root) if rooted and n_tips > 1 else None
    colless_max = (n_tips - 1) * (n_tips - 2) / 2
    has = known.size > 0
    return TreeStatistics(
        name=tree.name,
        n_taxa=n_tips,
        n_terminal_nodes=n_tips,
        n_internal_nodes=len(nodes) - n_tips,
        n_branches=len(edges),
        n_polytomies=polytomy_count(tree),
        resolution=len(splits.nontrivial) / possible if possible else None,
        root_dependent_valid=rooted,
        max_depth_edges=max(depths),
        max_root_to_tip=max(distances) if complete else None,
        mean_root_to_tip=float(np.mean(distances)) if complete else None,
        total_length=float(known.sum()) if complete else None,
        mean_branch_length=float(known.mean()) if has else None,
        median_branch_length=float(np.median(known)) if has else None,
        min_branch_length=float(known.min()) if has else None,
        max_branch_length=float(known.max()) if has else None,
        n_missing_lengths=len(edges) - int(known.size),
        n_zero_lengths=int((known == 0).sum()),
        n_negative_lengths=int((known < 0).sum()),
        sackin_index=sackin(tree.root) if rooted else None,
        colless_index=colless_value,
        colless_normalized=(
            colless_value / colless_max if colless_value is not None and colless_max else None
        ),
        cherries=cherry_count(tree.root) if rooted else None,
    )
