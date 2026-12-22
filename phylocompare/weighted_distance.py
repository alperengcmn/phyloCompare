"""Branch-length-aware distances.

Weighted Robinson-Foulds (Robinson & Foulds 1979) is the L1 distance, and the branch
score distance (Kuhner & Felsenstein 1994) the L2 distance, between the vectors of edge
lengths indexed by split. A split absent from a tree has length 0 there. Terminal edges
are included in both.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

from phylocompare.bipartitions import SplitSet
from phylocompare.rf_distance import _require_comparable

MISSING_POLICIES = ("unavailable", "zero")
SCALINGS = ("none", "total")


@dataclass(frozen=True)
class WeightedResult:
    available: bool
    reason: str | None
    weighted_rf: float | None
    relative_weighted_rf: float | None
    branch_score: float | None
    total_length_a: float | None
    total_length_b: float | None
    missing_policy: str
    scaling: str
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {**asdict(self), "notes": list(self.notes)}


def _lengths(
    splits: SplitSet, label: str, missing: str
) -> tuple[dict[int, float] | None, str | None]:
    absent = sum(1 for s in splits.splits.values() if s.length is None)
    if absent and missing == "unavailable":
        total = len(splits.splits)
        return None, f"tree {label} lacks a length on {absent} of {total} branches"
    values = {m: s.length if s.length is not None else 0.0 for m, s in splits.splits.items()}
    note = f"{absent} missing length(s) in tree {label} were set to 0" if absent else None
    return values, note


def length_vector(splits: SplitSet, scaling: str) -> dict[int, float]:
    """Edge lengths by split, missing ones as 0, scaled if requested.

    Callers have to establish with ``weighted_distances`` that the metric is defined.
    """
    values = {m: s.length or 0.0 for m, s in splits.splits.items()}
    if scaling == "total":
        total = math.fsum(values.values())
        values = {m: v / total for m, v in values.items()}
    return values


def weighted_distances(
    a: SplitSet, b: SplitSet, missing: str = "unavailable", scaling: str = "none"
) -> WeightedResult:
    """Weighted RF and branch score distance.

    ``scaling='total'`` first divides each tree's lengths by their sum. That is a
    preprocessing step offered by this program and not part of either published metric.
    """
    _require_comparable(a, b)
    if missing not in MISSING_POLICIES or scaling not in SCALINGS:
        raise ValueError("unknown missing-length policy or scaling")
    la, info_a = _lengths(a, "A", missing)
    lb, info_b = _lengths(b, "B", missing)

    def unavailable(reason: str) -> WeightedResult:
        return WeightedResult(False, reason, None, None, None, None, None, missing, scaling)

    if la is None or lb is None:
        reasons = [i for x, i in ((la, info_a), (lb, info_b)) if x is None and i]
        return unavailable("; ".join(reasons))
    notes = [i for i in (info_a, info_b) if i]
    total_a, total_b = math.fsum(la.values()), math.fsum(lb.values())
    if scaling == "total":
        if total_a <= 0 or total_b <= 0:
            return unavailable("scaling by total length needs a positive total in both trees")
        la = {m: v / total_a for m, v in la.items()}
        lb = {m: v / total_b for m, v in lb.items()}
        notes.append("lengths were divided by the total length of their tree")
    differences = [abs(la.get(m, 0.0) - lb.get(m, 0.0)) for m in la.keys() | lb.keys()]
    wrf = math.fsum(differences)
    denominator = math.fsum(la.values()) + math.fsum(lb.values())
    negative = any(v < 0 for v in (*la.values(), *lb.values()))
    if negative:
        notes.append("negative lengths are present; the relative value is not reported")
    return WeightedResult(
        available=True,
        reason=None,
        weighted_rf=wrf,
        relative_weighted_rf=None if negative or denominator <= 0 else wrf / denominator,
        branch_score=math.sqrt(math.fsum(d * d for d in differences)),
        total_length_a=total_a,
        total_length_b=total_b,
        missing_policy=missing,
        scaling=scaling,
        notes=tuple(notes),
    )
