"""Which groupings two trees share, and how the remaining ones relate."""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any

from phylocompare.bipartitions import SplitSet, compatible, display_sides, format_group

SHARED = "shared"
UNIQUE_A = "unique_to_A"
UNIQUE_B = "unique_to_B"

IDENTICAL = "present_in_both"
CONFLICTING = "conflicting"
UNRESOLVED = "compatible_but_absent"


@dataclass(frozen=True)
class GroupRecord:
    """One clade (rooted) or bipartition (unrooted).

    A group found in only one tree is ``conflicting`` if it contradicts at least one group
    of the other tree. It is ``compatible_but_absent`` if the other tree merely leaves the
    relationship unresolved, which is lack of information and not disagreement.
    ``conflicts_with`` holds the ``id`` of the contradicting groups.
    """

    id: str  # S1, S2, ... shared; A1, ... only in A; B1, ... only in B
    group: str
    members: tuple[str, ...]
    size: int
    status: str
    missing_from: str | None
    relation: str
    support_a: float | None
    support_b: float | None
    length_a: float | None
    length_b: float | None
    conflicts_with: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["members"] = list(self.members)
        data["conflicts_with"] = list(self.conflicts_with)
        return data


@dataclass(frozen=True)
class GroupComparison:
    kind: str  # clade | bipartition
    records: tuple[GroupRecord, ...]

    def select(self, status: str | None = None, relation: str | None = None) -> list[GroupRecord]:
        return [
            r
            for r in self.records
            if (status is None or r.status == status)
            and (relation is None or r.relation == relation)
        ]

    def counts(self) -> dict[str, int]:
        return {
            "shared": len(self.select(SHARED)),
            "unique_to_A": len(self.select(UNIQUE_A)),
            "unique_to_B": len(self.select(UNIQUE_B)),
            "conflicting_A": len(self.select(UNIQUE_A, CONFLICTING)),
            "conflicting_B": len(self.select(UNIQUE_B, CONFLICTING)),
            "compatible_but_absent_A": len(self.select(UNIQUE_A, UNRESOLVED)),
            "compatible_but_absent_B": len(self.select(UNIQUE_B, UNRESOLVED)),
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "counts": self.counts(),
            "records": [r.to_dict() for r in self.records],
        }


def compare_groups(a: SplitSet, b: SplitSet) -> GroupComparison:
    """Classify every non-trivial group of both trees."""
    index, mode = a.index, a.mode
    in_a, in_b = a.nontrivial, b.nontrivial
    labels = {m: format_group(m, index, mode) for m in in_a | in_b}
    members = {m: display_sides(m, index, mode)[0] for m in in_a | in_b}
    blocks = (
        ("S", SHARED, None, in_a & in_b, frozenset[int]()),
        ("A", UNIQUE_A, "B", in_a - in_b, in_b),
        ("B", UNIQUE_B, "A", in_b - in_a, in_a),
    )
    ids: dict[int, str] = {}
    for prefix, _, _, masks, _ in blocks:
        ordered = sorted(masks, key=lambda m: (len(members[m]), labels[m]))
        ids |= {m: f"{prefix}{k}" for k, m in enumerate(ordered, 1)}
    position = {m: k for k, m in enumerate(ids)}
    records = []
    for _, status, missing, masks, others in blocks:
        for mask in sorted(masks, key=position.__getitem__):
            # A shared group is compatible with both trees, so only unique ones can clash.
            clashes = sorted(
                (m for m in others if not compatible(mask, m)), key=position.__getitem__
            )
            relation = CONFLICTING if clashes else UNRESOLVED
            ea, eb = a.splits.get(mask), b.splits.get(mask)
            records.append(
                GroupRecord(
                    id=ids[mask],
                    group=labels[mask],
                    members=members[mask],
                    size=len(members[mask]),
                    status=status,
                    missing_from=missing,
                    relation=IDENTICAL if status == SHARED else relation,
                    support_a=ea.support if ea else None,
                    support_b=eb.support if eb else None,
                    length_a=ea.length if ea else None,
                    length_b=eb.length if eb else None,
                    conflicts_with=tuple(ids[m] for m in clashes),
                )
            )
    return GroupComparison("clade" if mode == "rooted" else "bipartition", tuple(records))


def split_frequencies(split_sets: Sequence[SplitSet]) -> list[dict[str, Any]]:
    """How many trees contain each non-trivial group.

    These are plain frequencies in the supplied collection. They equal bootstrap or
    posterior support only if the collection is a bootstrap or posterior sample.
    """
    counter = Counter(m for s in split_sets for m in s.nontrivial)
    first = split_sets[0]
    rows = [
        {
            "group": format_group(mask, first.index, first.mode),
            "size": len(display_sides(mask, first.index, first.mode)[0]),
            "n_trees": count,
            "frequency": count / len(split_sets),
        }
        for mask, count in counter.items()
    ]
    return sorted(rows, key=lambda r: (-r["n_trees"], r["size"], r["group"]))
