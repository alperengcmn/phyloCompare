"""Pairwise comparison: the one place where the analytical modules are combined."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace

from phylocompare.bipartitions import (
    ROOTED,
    UNROOTED,
    SplitSet,
    TaxonIndex,
    extract_splits,
)
from phylocompare.branch_analysis import BranchComparison, compare_branches
from phylocompare.clade_analysis import GroupComparison, compare_groups
from phylocompare.errors import MetricUnavailableError
from phylocompare.rf_distance import RFResult, robinson_foulds
from phylocompare.rooting import RootingInfo, prepare_rooting
from phylocompare.settings import Settings
from phylocompare.statistics import TreeStatistics, compute_statistics, is_treated_as_rooted
from phylocompare.taxa import TaxonReport, harmonise
from phylocompare.tree import PhyloTree
from phylocompare.validation import Issue, ensure_valid
from phylocompare.weighted_distance import WeightedResult, weighted_distances


@dataclass(frozen=True)
class PairwiseResult:
    originals: tuple[PhyloTree, PhyloTree]
    analysed: tuple[PhyloTree, PhyloTree]
    settings: Settings
    issues: tuple[tuple[Issue, ...], tuple[Issue, ...]]
    taxa: TaxonReport
    rooting: tuple[RootingInfo, RootingInfo]
    statistics: tuple[TreeStatistics, TreeStatistics]
    splits: tuple[SplitSet, SplitSet]
    rf: RFResult
    unrooted_rf: RFResult | None  # rooted mode only; None if fewer than four taxa
    weighted: WeightedResult
    bipartitions: GroupComparison
    clades: GroupComparison | None  # rooted mode only
    branches: BranchComparison

    @property
    def primary_groups(self) -> GroupComparison:
        return self.clades if self.clades is not None else self.bipartitions

    @property
    def headline(self) -> float:
        value = metric_value(self.settings.metric, self.rf, self.weighted)
        assert value is not None  # guaranteed by compare_pair
        return value


def metric_value(metric: str, rf: RFResult, weighted: WeightedResult) -> float | None:
    return {
        "rf": float(rf.rf),
        "nrf": rf.normalized,
        "wrf": weighted.weighted_rf,
        "bsd": weighted.branch_score,
    }[metric]


def unique_names(trees: Sequence[PhyloTree]) -> list[PhyloTree]:
    """Give trees distinct display names; the parsed objects stay untouched."""
    used: set[str] = set()
    out = []
    for tree in trees:
        name, k = tree.name, 2
        while name in used:
            name = f"{tree.name} ({k})"
            k += 1
        used.add(name)
        if name != tree.name:
            tree = replace(tree, name=name)
        out.append(tree)
    return out


def compare_pair(tree_a: PhyloTree, tree_b: PhyloTree, settings: Settings) -> PairwiseResult:
    """Validate, root, harmonise and compare two trees."""
    originals = unique_names([tree_a, tree_b])
    issues = [tuple(ensure_valid(t)) for t in originals]
    rooted = [
        prepare_rooting(t, settings.mode, settings.outgroup, settings.assume_rooted)
        for t in originals
    ]
    has_root = [is_treated_as_rooted(t) for t, _ in rooted]
    analysed, taxa = harmonise([t for t, _ in rooted], settings.taxa, settings.mode)
    a, b = analysed
    index = TaxonIndex.of(taxa.shared)
    main = [extract_splits(t, index, settings.mode) for t in analysed]
    unrooted = [extract_splits(t, index, UNROOTED) for t in analysed]
    rf = robinson_foulds(main[0], main[1])
    weighted = weighted_distances(
        main[0], main[1], settings.missing_lengths, settings.length_scaling
    )
    if metric_value(settings.metric, rf, weighted) is None:
        raise MetricUnavailableError(
            f"metric '{settings.metric}' cannot be computed: {weighted.reason}"
        )
    is_rooted = settings.mode == ROOTED
    return PairwiseResult(
        originals=(originals[0], originals[1]),
        analysed=(a, b),
        settings=settings,
        issues=(issues[0], issues[1]),
        taxa=taxa,
        rooting=(rooted[0][1], rooted[1][1]),
        statistics=(compute_statistics(a, has_root[0]), compute_statistics(b, has_root[1])),
        splits=(main[0], main[1]),
        rf=rf,
        unrooted_rf=(robinson_foulds(*unrooted) if is_rooted and len(index.taxa) >= 4 else None),
        weighted=weighted,
        bipartitions=compare_groups(*unrooted),
        clades=compare_groups(*main) if is_rooted else None,
        branches=compare_branches(*main),
    )
