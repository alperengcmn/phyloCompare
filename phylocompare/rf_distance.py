"""Robinson-Foulds distance (Robinson & Foulds 1981)."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

from phylocompare.bipartitions import SplitSet, max_splits


@dataclass(frozen=True)
class RFResult:
    """RF distance with every quantity needed to interpret it.

    ``normalized`` divides by the maximum for two fully resolved trees, 2(n-3) unrooted
    or 2(n-2) rooted. ``normalized_by_splits`` divides by the number of non-trivial
    splits the two trees actually have. The two agree when both trees are resolved.
    """

    mode: str
    n_taxa: int
    rf: int
    shared: int
    unique_a: int
    unique_b: int
    splits_a: int
    splits_b: int
    max_rf: int
    normalized: float | None
    normalized_by_splits: float | None
    fully_resolved_a: bool
    fully_resolved_b: bool

    @property
    def similarity(self) -> float | None:
        return None if self.normalized is None else 1.0 - self.normalized

    def to_dict(self) -> dict[str, Any]:
        return {**asdict(self), "similarity": self.similarity}


def _require_comparable(a: SplitSet, b: SplitSet) -> None:
    if a.index != b.index:
        raise ValueError("split sets refer to different taxon sets")
    if a.mode != b.mode:
        raise ValueError("cannot compare rooted clades with unrooted splits")


def robinson_foulds(a: SplitSet, b: SplitSet) -> RFResult:
    """Size of the symmetric difference of the two non-trivial split sets."""
    _require_comparable(a, b)
    sa, sb = a.nontrivial, b.nontrivial
    shared = len(sa & sb)
    rf = len(sa) + len(sb) - 2 * shared
    n = len(a.index.taxa)
    per_tree = max_splits(n, a.mode)
    observed = len(sa) + len(sb)
    return RFResult(
        mode=a.mode,
        n_taxa=n,
        rf=rf,
        shared=shared,
        unique_a=len(sa) - shared,
        unique_b=len(sb) - shared,
        splits_a=len(sa),
        splits_b=len(sb),
        max_rf=2 * per_tree,
        normalized=rf / (2 * per_tree) if per_tree else None,
        normalized_by_splits=rf / observed if observed else None,
        fully_resolved_a=len(sa) == per_tree,
        fully_resolved_b=len(sb) == per_tree,
    )
