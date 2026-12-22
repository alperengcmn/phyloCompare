"""Hierarchical clustering of trees from a distance matrix."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy.cluster import hierarchy
from scipy.spatial.distance import squareform

Matrix = NDArray[np.float64]


@dataclass(frozen=True)
class Clustering:
    method: str
    linkage: Matrix
    leaf_order: tuple[int, ...]
    cophenetic_correlation: float | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "method": self.method,
            "linkage": self.linkage.tolist(),
            "leaf_order": list(self.leaf_order),
            "cophenetic_correlation": self.cophenetic_correlation,
        }


def cluster(distances: Matrix, method: str = "average") -> Clustering:
    """Agglomerative clustering.

    Ward and centroid linkage are not offered: they assume Euclidean distances, which RF
    distances are not. The cophenetic correlation says how faithfully the dendrogram
    reproduces the matrix.
    """
    condensed = squareform(distances, checks=True)
    linked = hierarchy.linkage(condensed, method=method)
    correlation = None
    cophenetic = hierarchy.cophenet(linked)
    if len(condensed) > 1 and np.ptp(condensed) > 0 and np.ptp(cophenetic) > 0:
        correlation = float(np.corrcoef(condensed, cophenetic)[0, 1])
    order = tuple(int(i) for i in hierarchy.leaves_list(linked))
    return Clustering(method, linked, order, correlation)


def flat_clusters(clustering: Clustering, threshold: float) -> list[int]:
    """Cluster number of each tree after cutting the dendrogram at ``threshold``."""
    labels = hierarchy.fcluster(clustering.linkage, t=threshold, criterion="distance")
    renumber: dict[int, int] = {}
    return [renumber.setdefault(int(x), len(renumber) + 1) for x in labels]
