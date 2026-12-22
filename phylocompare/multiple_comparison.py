"""All-against-all comparison of a collection of trees."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.spatial.distance import pdist, squareform

from phylocompare.bipartitions import SplitSet, TaxonIndex, extract_splits, max_splits
from phylocompare.clade_analysis import split_frequencies
from phylocompare.clustering import Clustering, Matrix, cluster, flat_clusters
from phylocompare.comparison import unique_names
from phylocompare.errors import MetricUnavailableError, TreeValidationError
from phylocompare.rooting import RootingInfo, prepare_rooting
from phylocompare.settings import Settings
from phylocompare.statistics import TreeStatistics, compute_statistics, is_treated_as_rooted
from phylocompare.taxa import TaxonReport, harmonise
from phylocompare.tree import PhyloTree
from phylocompare.validation import Issue, ensure_valid
from phylocompare.weighted_distance import length_vector, weighted_distances


@dataclass(frozen=True)
class DistanceSummary:
    mean: float
    median: float
    minimum: float
    maximum: float

    @classmethod
    def of(cls, values: Any) -> DistanceSummary:
        v = np.asarray(values, dtype=float)
        return cls(float(v.mean()), float(np.median(v)), float(v.min()), float(v.max()))


@dataclass(frozen=True)
class MultipleResult:
    originals: tuple[PhyloTree, ...]
    analysed: tuple[PhyloTree, ...]
    settings: Settings
    issues: tuple[tuple[Issue, ...], ...]
    taxa: TaxonReport
    rooting: tuple[RootingInfo, ...]
    statistics: tuple[TreeStatistics, ...]
    splits: tuple[SplitSet, ...]
    matrices: dict[str, Matrix]
    unavailable: dict[str, str]
    max_rf: int
    clustering: Clustering
    topology_groups: tuple[tuple[str, ...], ...]
    clusters: tuple[int, ...]
    frequencies: list[dict[str, Any]]

    @property
    def names(self) -> list[str]:
        return [t.name for t in self.analysed]

    @property
    def similarity(self) -> Matrix:
        return 1.0 - self.matrices["nrf"]

    def summary(self) -> dict[str, DistanceSummary]:
        upper = np.triu_indices(len(self.names), k=1)
        return {k: DistanceSummary.of(m[upper]) for k, m in self.matrices.items()}

    def mean_distance_per_tree(self) -> dict[str, float]:
        """Mean headline distance from each tree to all others."""
        matrix = self.matrices[self.settings.metric]
        n = len(self.names)
        return {name: float(matrix[i].sum() / (n - 1)) for i, name in enumerate(self.names)}


def _group_by_topology(names: Sequence[str], splits: Sequence[SplitSet]) -> tuple[Any, ...]:
    groups: dict[frozenset[int], list[str]] = {}
    for name, split_set in zip(names, splits, strict=True):
        groups.setdefault(split_set.nontrivial, []).append(name)
    return tuple(sorted((tuple(g) for g in groups.values()), key=lambda g: (-len(g), g)))


def _rf_matrix(splits: Sequence[SplitSet]) -> Matrix:
    """All pairwise RF distances from a tree-by-group incidence matrix M.

    (M M')[i, j] is the number of groups shared by trees i and j. All numbers are small
    integers, which floating point represents exactly.
    """
    column = {m: k for k, m in enumerate(sorted({m for s in splits for m in s.nontrivial}))}
    incidence = np.zeros((len(splits), len(column)), dtype=np.float64)
    for i, split_set in enumerate(splits):
        incidence[i, [column[m] for m in split_set.nontrivial]] = 1.0
    sizes = incidence.sum(axis=1)
    result: Matrix = sizes[:, None] + sizes[None, :] - 2.0 * (incidence @ incidence.T)
    return result


def _length_matrices(splits: Sequence[SplitSet], scaling: str) -> dict[str, Matrix]:
    """Weighted RF (L1) and branch score (L2) between vectors of branch lengths."""
    column = {m: k for k, m in enumerate(sorted({m for s in splits for m in s.splits}))}
    lengths = np.zeros((len(splits), len(column)), dtype=np.float64)
    for i, split_set in enumerate(splits):
        for mask, value in length_vector(split_set, scaling).items():
            lengths[i, column[mask]] = value
    return {
        "wrf": squareform(pdist(lengths, "cityblock")),
        "bsd": squareform(pdist(lengths, "euclidean")),
    }


def compare_many(trees: Sequence[PhyloTree], settings: Settings) -> MultipleResult:
    """Compare every pair of trees on one common taxon set.

    With the intersection policy the taxa shared by *all* trees are used for every pair,
    so that all entries of a matrix refer to the same taxa and are comparable.
    """
    if len(trees) < 2:
        raise TreeValidationError("a comparison needs at least two trees")
    originals = unique_names(trees)
    issues = tuple(tuple(ensure_valid(t)) for t in originals)
    rooted = [
        prepare_rooting(t, settings.mode, settings.outgroup, settings.assume_rooted)
        for t in originals
    ]
    analysed, taxa = harmonise([t for t, _ in rooted], settings.taxa, settings.mode)
    index = TaxonIndex.of(taxa.shared)
    splits = [extract_splits(t, index, settings.mode) for t in analysed]

    max_rf = 2 * max_splits(len(index.taxa), settings.mode)
    rf = _rf_matrix(splits)
    matrices = {"rf": rf, "nrf": rf / max_rf}
    # Comparing the first tree with every other one examines the lengths of all trees.
    reason: str | None = None
    for i in range(1, len(splits)):
        check = weighted_distances(
            splits[0], splits[i], settings.missing_lengths, settings.length_scaling
        )
        if not check.available:
            reason = f"{check.reason} (A = {originals[0].name}, B = {originals[i].name})"
            break
    unavailable: dict[str, str] = {}
    if reason is None:
        matrices |= _length_matrices(splits, settings.length_scaling)
    else:
        unavailable = {"wrf": reason, "bsd": reason}
    if settings.metric in unavailable:
        raise MetricUnavailableError(f"metric '{settings.metric}' cannot be computed: {reason}")

    by_topology = cluster(matrices["nrf"], settings.linkage)
    names = [t.name for t in analysed]
    return MultipleResult(
        originals=tuple(originals),
        analysed=tuple(analysed),
        settings=settings,
        issues=issues,
        taxa=taxa,
        rooting=tuple(info for _, info in rooted),
        statistics=tuple(
            compute_statistics(t, is_treated_as_rooted(r))
            for t, (r, _) in zip(analysed, rooted, strict=True)
        ),
        splits=tuple(splits),
        matrices=matrices,
        unavailable=unavailable,
        max_rf=max_rf,
        clustering=cluster(matrices[settings.metric], settings.linkage),
        topology_groups=_group_by_topology(names, splits),
        clusters=tuple(flat_clusters(by_topology, settings.cluster_threshold)),
        frequencies=split_frequencies(splits),
    )
