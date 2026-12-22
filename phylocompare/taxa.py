"""Taxon set comparison and explicit pruning."""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

from phylocompare.errors import TaxonMismatchError
from phylocompare.tree import PhyloTree, prune_to

STRICT = "strict"
INTERSECTION = "intersection"
# Below these sizes every topology is identical, so no comparison is meaningful.
MIN_TAXA = {"rooted": 3, "unrooted": 4}


@dataclass(frozen=True)
class TaxonReport:
    """How the taxon sets of the compared trees relate."""

    policy: str
    shared: tuple[str, ...]
    absent_somewhere: dict[str, tuple[str, ...]]  # taxa of a tree not present in every tree
    removed: dict[str, tuple[str, ...]]
    label_variants: tuple[tuple[str, ...], ...]

    @property
    def identical(self) -> bool:
        return not any(self.absent_somewhere.values())

    def to_dict(self) -> dict[str, Any]:
        return {
            "policy": self.policy,
            "identical_taxon_sets": self.identical,
            "n_shared": len(self.shared),
            "shared": list(self.shared),
            "not_shared_by_all": {k: list(v) for k, v in self.absent_somewhere.items()},
            "removed_before_comparison": {k: list(v) for k, v in self.removed.items()},
            "possible_label_variants": [list(v) for v in self.label_variants],
        }


def find_label_variants(labels: set[str]) -> tuple[tuple[str, ...], ...]:
    """Labels that differ only in case, spaces, underscores, hyphens or dots.

    These are reported as a hint and are never merged.
    """
    groups: dict[str, set[str]] = defaultdict(set)
    for label in labels:
        groups[re.sub(r"[\s_.\-]+", "", label).casefold()].add(label)
    return tuple(sorted(tuple(sorted(g)) for g in groups.values() if len(g) > 1))


def harmonise(
    trees: Sequence[PhyloTree], policy: str, mode: str
) -> tuple[list[PhyloTree], TaxonReport]:
    """Bring trees onto one taxon set, or refuse.

    ``strict`` raises if the sets differ. ``intersection`` prunes copies to the taxa that
    occur in every tree and lists what was removed.
    """
    sets = [t.taxa for t in trees]
    shared = frozenset.intersection(*sets)
    extras = {t.name: tuple(sorted(s - shared)) for t, s in zip(trees, sets, strict=True)}
    differing = set().union(*extras.values())
    variants = find_label_variants(differing)
    hint = ""
    if variants:
        hint = " Possibly the same taxon written differently: " + "; ".join(
            " / ".join(v) for v in variants[:5]
        )
    if differing and policy == STRICT:
        detail = "; ".join(f"{k}: {', '.join(v[:8])}" for k, v in extras.items() if v)
        raise TaxonMismatchError(
            f"taxon sets differ ({len(shared)} shared). Not in every tree - {detail}. "
            f"Use --taxa intersection to compare the shared taxa only.{hint}"
        )
    if len(shared) < MIN_TAXA[mode]:
        raise TaxonMismatchError(
            f"{len(shared)} shared taxa; a {mode} comparison needs at least {MIN_TAXA[mode]} "
            f"because smaller trees all have the same topology.{hint}"
        )
    report = TaxonReport(
        policy=policy,
        shared=tuple(sorted(shared)),
        absent_somewhere=extras,
        removed=extras,
        label_variants=variants,
    )
    return [prune_to(t, shared) for t in trees], report
