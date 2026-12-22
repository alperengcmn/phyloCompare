"""Compare PhyloCompare with independent libraries on random trees.

    python scripts/cross_validate.py [number of pairs per setting]

DendroPy (a development dependency) is required, scikit-bio is used if installed. Exits
with status 1 at the first disagreement.
"""

from __future__ import annotations

import io
import math
import random
import sys
from pathlib import Path

import dendropy
from dendropy.calculate import treecompare

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))

from helpers import random_newick, tree

from phylocompare.bipartitions import TaxonIndex, extract_splits
from phylocompare.rf_distance import robinson_foulds
from phylocompare.weighted_distance import weighted_distances

try:
    from skbio import TreeNode
except ImportError:
    TreeNode = None


def ours(a: str, b: str, mode: str) -> tuple[float, float, float]:
    sets = []
    for text in (a, b):
        t = tree(text)
        sets.append(extract_splits(t, TaxonIndex.of(t.taxa), mode))
    w = weighted_distances(*sets)
    return robinson_foulds(*sets).rf, w.weighted_rf, w.branch_score


def with_dendropy(a: str, b: str) -> tuple[float, float, float]:
    space = dendropy.TaxonNamespace()
    pair = [dendropy.Tree.get(data=x, schema="newick", taxon_namespace=space) for x in (a, b)]
    return (
        treecompare.symmetric_difference(*pair),
        treecompare.weighted_robinson_foulds_distance(*pair),
        treecompare.euclidean_distance(*pair),
    )


def with_skbio(a: str, b: str, mode: str) -> float:
    pair = [TreeNode.read(io.StringIO(x.split("] ")[1]), convert_underscores=False) for x in (a, b)]
    return pair[0].compare_rfd(pair[1], rooted=mode == "rooted")


def main() -> int:
    pairs = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    rng = random.Random(1)
    libraries = ["DendroPy"] + (["scikit-bio (RF only)"] if TreeNode else [])
    print(f"compared with: {', '.join(libraries)}")
    for mode in ("unrooted", "rooted"):
        for polytomies in (0.0, 0.4):
            nonzero = 0
            for _ in range(pairs):
                n = rng.randint(4, 40)
                a, b = (
                    random_newick(rng, n, rooted=mode == "rooted", polytomies=polytomies)
                    for _ in range(2)
                )
                mine, theirs = ours(a, b, mode), with_dendropy(a, b)
                same = all(
                    math.isclose(x, y, abs_tol=1e-9) for x, y in zip(mine, theirs, strict=True)
                )
                if TreeNode and same:
                    same = with_skbio(a, b, mode) == mine[0]
                if not same:
                    print(f"DISAGREEMENT ({mode})\n{a}\n{b}\n{mine} != {theirs}")
                    return 1
                nonzero += mine[0] > 0
            print(f"{mode:<9} polytomies={polytomies}: {pairs} pairs agree ({nonzero} with RF > 0)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
