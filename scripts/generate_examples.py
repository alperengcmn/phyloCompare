"""Regenerate everything in results/ and the figures in docs/images/.

The timestamp is fixed so that repeated runs with the same package versions produce the
same files. Run from the repository root: python scripts/generate_examples.py
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys

TREES = "data/example_trees"
BATCH = ["reference", "one_split_changed", "taxon_moved", "partly_unresolved", "distant_topology"]
RUNS = {
    "pairwise": [
        "compare", "--tree1", f"{TREES}/reference.nwk", "--tree2", f"{TREES}/taxon_moved.nwk",
    ],
    "rooted": [
        "compare", "--tree1", f"{TREES}/rooted_position_1.nwk",
        "--tree2", f"{TREES}/rooted_position_2.nwk", "--mode", "rooted",
    ],
    "different_taxa": [
        "compare", "--tree1", f"{TREES}/reference.nwk", "--tree2", f"{TREES}/fewer_taxa.nwk",
        "--taxa", "intersection",
    ],
    "batch": ["batch", *(x for n in BATCH for x in ("--input", f"{TREES}/{n}.nwk"))],
}  # fmt: skip
IMAGES = {
    "pairwise/figures/side_by_side.png": "side_by_side.png",
    "pairwise/figures/shared_unique_groups.png": "shared_unique_groups.png",
    "pairwise/figures/tree_A.png": "tree.png",
    "pairwise/figures/branch_lengths.png": "branch_lengths.png",
    "pairwise/figures/tree_statistics.png": "tree_statistics.png",
    "batch/figures/rf_heatmap.png": "rf_heatmap.png",
    "batch/figures/similarity_matrix.png": "similarity_matrix.png",
    "batch/figures/dendrogram.png": "dendrogram.png",
}


def main() -> None:
    env = {**os.environ, "SOURCE_DATE_EPOCH": "1797897600"}
    for name, args in RUNS.items():
        folder = f"results/{name}"
        shutil.rmtree(folder, ignore_errors=True)
        command = [sys.executable, "-m", "phylocompare", *args, "--output", folder, "--dpi", "150"]
        subprocess.run(command, check=True, env=env)
    os.makedirs("docs/images", exist_ok=True)
    for source, target in IMAGES.items():
        shutil.copyfile(f"results/{source}", f"docs/images/{target}")


if __name__ == "__main__":
    main()
