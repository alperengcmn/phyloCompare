"""Splits (bipartitions) and clades encoded as integer bit masks.

Taxa are sorted and taxon *i* owns bit *i*. In unrooted mode a split is stored as the
side that does not contain taxon 0, which gives each split exactly one encoding. In
rooted mode a clade is stored as the set of its descendants.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from phylocompare.tree import PhyloTree, add_lengths

ROOTED = "rooted"
UNROOTED = "unrooted"
MAX_LISTED = 15


@dataclass(frozen=True)
class TaxonIndex:
    """Fixed ordering of a taxon set."""

    taxa: tuple[str, ...]

    @classmethod
    def of(cls, taxa: Iterable[str]) -> TaxonIndex:
        return cls(tuple(sorted(taxa)))

    @property
    def full(self) -> int:
        return (1 << len(self.taxa)) - 1

    def members(self, mask: int) -> tuple[str, ...]:
        return tuple(t for i, t in enumerate(self.taxa) if mask >> i & 1)


@dataclass(frozen=True, slots=True)
class Split:
    """One bipartition or clade with the attributes of its edge."""

    mask: int
    length: float | None
    support: float | None
    trivial: bool


@dataclass(frozen=True)
class SplitSet:
    """All splits of one tree, keyed by mask."""

    index: TaxonIndex
    mode: str
    splits: dict[int, Split]
    edge_masks: dict[int, int]  # id(node) -> mask, for colouring drawings

    @property
    def nontrivial(self) -> frozenset[int]:
        return frozenset(m for m, s in self.splits.items() if not s.trivial)


def max_splits(n_taxa: int, mode: str) -> int:
    """Non-trivial splits of a fully resolved tree: n-3 unrooted, n-2 rooted."""
    return max(0, n_taxa - (2 if mode == ROOTED else 3))


def is_trivial(mask: int, n_taxa: int, mode: str) -> bool:
    size = mask.bit_count()
    return size == 1 or (mode == UNROOTED and size == n_taxa - 1)


def compatible(a: int, b: int) -> bool:
    """Whether two groups can occur in the same tree.

    Clades are compatible if nested or disjoint. For unrooted splits the general rule is
    that one of four intersections is empty; because neither stored side contains taxon 0,
    the intersection of the complements never is, and the same test applies.
    """
    both = a & b
    return both == 0 or both in (a, b)


def extract_splits(tree: PhyloTree, index: TaxonIndex, mode: str) -> SplitSet:
    """Collect the splits of ``tree``.

    Edges that induce the same split (the two edges at a bifurcating root of an unrooted
    tree, or edges around a single-child node) are merged: lengths add up, and the
    smaller support value is kept.
    """
    if mode not in (ROOTED, UNROOTED):
        raise ValueError(f"unknown mode '{mode}'")
    position = {t: i for i, t in enumerate(index.taxa)}
    below: dict[int, int] = {}
    splits: dict[int, Split] = {}
    edge_masks: dict[int, int] = {}
    for node in tree.root.postorder():
        mask = 0
        if node.children:
            for child in node.children:
                mask |= below.pop(id(child))
        else:
            mask = 1 << position[node.name or ""]
        below[id(node)] = mask
        if node is tree.root or mask == index.full:
            continue
        if mode == UNROOTED and mask & 1:
            mask ^= index.full
        edge_masks[id(node)] = mask
        previous = splits.get(mask)
        length, support = node.length, node.support
        if previous is not None:
            length = add_lengths(previous.length, length)
            known = [s for s in (previous.support, support) if s is not None]
            support = min(known) if known else None
        splits[mask] = Split(mask, length, support, is_trivial(mask, len(index.taxa), mode))
    return SplitSet(index, mode, splits, edge_masks)


def display_sides(mask: int, index: TaxonIndex, mode: str) -> tuple[tuple[str, ...], ...]:
    """Members for display: the clade itself, or both sides with the smaller one first."""
    inside = index.members(mask)
    if mode == ROOTED:
        return (inside,)
    outside = index.members(mask ^ index.full)
    if len(outside) <= len(inside):
        return outside, inside
    return inside, outside


def format_group(mask: int, index: TaxonIndex, mode: str) -> str:
    """Readable and unique name of a group.

    The larger side of a split is only counted if it is long; the smaller side already
    determines the split.
    """
    sides = display_sides(mask, index, mode)
    text = ", ".join(sides[0])
    if len(sides) == 1:
        return text
    other = sides[1]
    rest = ", ".join(other) if len(other) <= MAX_LISTED else f"{len(other)} other taxa"
    return f"{text} | {rest}"
