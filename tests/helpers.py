"""Shared constructors for tests."""

from __future__ import annotations

import random
from pathlib import Path

from phylocompare.parser import parse_newick
from phylocompare.settings import Settings, load_settings
from phylocompare.tree import PhyloTree

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "data" / "example_trees"


def tree(newick: str, name: str = "t") -> PhyloTree:
    return parse_newick(newick, name)[0]


def settings(**overrides: object) -> Settings:
    return load_settings(overrides={"dpi": 50, **overrides})


def random_newick(
    rng: random.Random, n: int, *, rooted: bool, polytomies: float = 0.0, lengths: bool = True
) -> str:
    """Random topology by joining random subtrees. Lengths are multiples of 1/64, which
    are exact in binary, so rounding cannot hide or create differences."""

    def edge() -> str:
        return f":{rng.randint(1, 128) / 64}" if lengths else ""

    parts = [f"t{i}" for i in range(n)]
    stop = 2 if rooted else 3
    while len(parts) > stop:
        size = 3 if len(parts) > stop + 1 and rng.random() < polytomies else 2
        chosen = [parts.pop(rng.randrange(len(parts))) for _ in range(size)]
        parts.append("(" + ",".join(c + edge() for c in chosen) + ")")
    return ("[&R] " if rooted else "[&U] ") + "(" + ",".join(p + edge() for p in parts) + ");"
