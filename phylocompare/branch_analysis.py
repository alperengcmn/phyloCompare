"""Comparison of branch lengths on edges that both trees contain."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
from scipy import stats

from phylocompare.bipartitions import SplitSet, format_group
from phylocompare.rf_distance import _require_comparable

# Total lengths further apart than this trigger a warning about units. The value is a
# reporting convention of this program, not a statistical test.
SCALE_WARNING_RATIO = 3.0


@dataclass(frozen=True)
class BranchPair:
    """The same split in both trees. Differences are A minus B."""

    group: str
    terminal: bool
    length_a: float | None
    length_b: float | None
    difference: float | None
    absolute_difference: float | None
    relative_difference: float | None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class BranchComparison:
    pairs: tuple[BranchPair, ...]
    n_measured: int
    mean_difference: float | None
    mean_absolute_difference: float | None
    median_absolute_difference: float | None
    max_absolute_difference: float | None
    total_length_ratio: float | None
    pearson_r: float | None
    spearman_rho: float | None
    lengths_a: tuple[float, ...]
    lengths_b: tuple[float, ...]
    warnings: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["pairs"] = [p.to_dict() for p in self.pairs]
        for key in ("lengths_a", "lengths_b", "warnings"):
            data[key] = list(data[key])
        return data


def relative_difference(a: float, b: float) -> float | None:
    """|a-b| divided by the mean of a and b; undefined unless both are >= 0 and one > 0."""
    if a < 0 or b < 0 or a + b == 0:
        return None
    return abs(a - b) / ((a + b) / 2)


def _correlations(x: list[float], y: list[float]) -> tuple[float | None, float | None]:
    if len(x) < 3 or len(set(x)) == 1 or len(set(y)) == 1:
        return None, None
    return float(stats.pearsonr(x, y).statistic), float(stats.spearmanr(x, y).statistic)


def compare_branches(a: SplitSet, b: SplitSet) -> BranchComparison:
    """Match edges by the split they induce and compare their lengths."""
    _require_comparable(a, b)
    pairs = []
    for mask in sorted(a.splits.keys() & b.splits.keys(), key=lambda m: (m.bit_count(), m)):
        ea, eb = a.splits[mask], b.splits[mask]
        la, lb = ea.length, eb.length
        measured = la is not None and lb is not None
        diff = la - lb if la is not None and lb is not None else None
        pairs.append(
            BranchPair(
                group=format_group(mask, a.index, a.mode),
                terminal=ea.trivial,
                length_a=la,
                length_b=lb,
                difference=diff,
                absolute_difference=None if diff is None else abs(diff),
                relative_difference=(
                    relative_difference(la, lb)
                    if measured and la is not None and lb is not None
                    else None
                ),
            )
        )
    diffs = np.array([p.difference for p in pairs if p.difference is not None], dtype=float)
    xs = [p.length_a for p in pairs if p.difference is not None and p.length_a is not None]
    ys = [p.length_b for p in pairs if p.difference is not None and p.length_b is not None]
    all_a = tuple(sorted(s.length for s in a.splits.values() if s.length is not None))
    all_b = tuple(sorted(s.length for s in b.splits.values() if s.length is not None))

    warnings = []
    ratio = None
    complete = len(all_a) == len(a.splits) and len(all_b) == len(b.splits)
    if complete and math.fsum(all_b) > 0:
        ratio = math.fsum(all_a) / math.fsum(all_b)
        if ratio > SCALE_WARNING_RATIO or 0 <= ratio < 1 / SCALE_WARNING_RATIO:
            warnings.append(
                f"total tree lengths differ by a factor of {max(ratio, 1 / ratio):.3g}"
                if ratio > 0
                else "tree A has zero total length"
            )
            warnings.append(
                "check that both trees use the same units (for example substitutions per site "
                "versus time) before interpreting length differences"
            )
    pearson, spearman = _correlations(xs, ys)
    absolute = np.abs(diffs)
    has = diffs.size > 0
    return BranchComparison(
        pairs=tuple(pairs),
        n_measured=int(diffs.size),
        mean_difference=float(diffs.mean()) if has else None,
        mean_absolute_difference=float(absolute.mean()) if has else None,
        median_absolute_difference=float(np.median(absolute)) if has else None,
        max_absolute_difference=float(absolute.max()) if has else None,
        total_length_ratio=ratio,
        pearson_r=pearson,
        spearman_rho=spearman,
        lengths_a=all_a,
        lengths_b=all_b,
        warnings=tuple(warnings),
    )
