"""Draw the banner and the two explanatory figures of the README.

The figures are drawn with PhyloCompare's own layout code, and the distances printed in
them are computed here and checked against the values that the README states.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from phylocompare.bipartitions import extract_splits
from phylocompare.clade_analysis import UNIQUE_A, UNIQUE_B
from phylocompare.comparison import PairwiseResult, compare_pair
from phylocompare.parser import parse_newick
from phylocompare.settings import load_settings
from phylocompare.tree import PhyloTree
from phylocompare.visualization import (
    COLOR_A,
    COLOR_B,
    STYLE,
    _draw_edges,
    _edge_styles,
    layout,
)

OUT = Path("docs/images")

APES = "[&R] (Macaque,(Gibbon,(Orangutan,(Gorilla,(Chimpanzee,Human)))));"
APES_ROTATED = "[&R] (((Orangutan,((Human,Chimpanzee),Gorilla)),Gibbon),Macaque);"
APES_SWAPPED = "[&R] (Macaque,(Gibbon,(Orangutan,(Chimpanzee,(Gorilla,Human)))));"

REFERENCE = "[&U] ((A,B),(C,D),((E,F),(G,H)));"
CONFLICTING = "[&U] ((A,B),(C,D),(((E,F),G),H));"
UNRESOLVED = "[&U] ((A,B),(C,D),(E,F,G,H));"


def compare(a: str, b: str, mode: str) -> PairwiseResult:
    trees = [parse_newick(x, n)[0] for x, n in ((a, "a"), (b, "b"))]
    return compare_pair(*trees, load_settings(overrides={"mode": mode}))


def draw(ax: Axes, tree: PhyloTree, styles: dict, size: float = 11) -> None:
    xy = layout(tree, proportional=False)
    _draw_edges(ax, tree.root, xy, styles)
    for leaf in tree.root.leaves():
        x, y = xy[id(leaf)]
        ax.annotate(
            leaf.name, (x, y), xytext=(6, 0), textcoords="offset points", va="center", fontsize=size
        )
    ax.set_ylim(tree.n_taxa - 0.5, -0.6)
    ax.axis("off")


def puzzle() -> None:
    """Two pairs: one looks different and is not, one looks alike and is not."""
    same, other = compare(APES, APES_ROTATED, "rooted"), compare(APES, APES_SWAPPED, "rooted")
    assert (same.rf.rf, other.rf.rf, other.rf.max_rf) == (0, 2, 8)
    with mpl.rc_context(STYLE):
        fig = Figure(figsize=(12, 3.7), layout="constrained")
        halves = fig.subfigures(1, 2, wspace=0.08)
        for half, result, title in zip(halves, (same, other), ("Pair 1", "Pair 2"), strict=True):
            half.suptitle(title, fontsize=15, fontweight="bold", x=0.02, ha="left")
            for ax, tree in zip(half.subplots(1, 2), result.originals, strict=True):
                draw(ax, tree, {})
        fig.savefig(OUT / "puzzle.png", dpi=150, pad_inches=0.15)


def same_number() -> None:
    """One reference, two comparisons with equal RF and different meaning."""
    conflict = compare(REFERENCE, CONFLICTING, "unrooted")
    soft = compare(REFERENCE, UNRESOLVED, "unrooted")
    assert conflict.rf.rf == soft.rf.rf == 2
    assert conflict.bipartitions.counts()["conflicting_B"] == 1
    assert soft.bipartitions.select(relation="conflicting") == []
    with mpl.rc_context(STYLE):
        fig = Figure(figsize=(12, 3.9), layout="constrained")
        halves = fig.subfigures(1, 2, wspace=0.08)
        titles = ("RF = 2: they disagree", "RF = 2: one tree just knows less")
        for half, result, title in zip(halves, (conflict, soft), titles, strict=True):
            half.suptitle(title, fontsize=15, fontweight="bold", x=0.02, ha="left")
            sides = zip(
                half.subplots(1, 2),
                result.originals,
                result.splits,
                (UNIQUE_A, UNIQUE_B),
                strict=True,
            )
            for ax, tree, splits, own in sides:
                index = splits.index
                fresh = extract_splits(tree, index, "unrooted")
                draw(ax, tree, _edge_styles(fresh, result.bipartitions, own))
        fig.savefig(OUT / "same_number.png", dpi=150, pad_inches=0.15)


FONT = "-apple-system,'Segoe UI',Helvetica,Arial,sans-serif"
LEFT = "((((T1,T2),T3),(T4,T5)),((T6,T7),T8));"
RIGHT = "(((T1,T2),(T4,T5)),((T3,(T6,T7)),T8));"


def banner(dark: bool) -> None:
    """Two facing trees; one taxon moves from the upper to the lower clade."""
    ink, muted, line = (
        ("#f0f3f6", "#9aa7b4", "#6e7b88") if dark else ("#14202b", "#566472", "#8a97a3")
    )
    background = "#0d1720" if dark else "#f4f8fb"
    result = compare(LEFT, RIGHT, "rooted")
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1280 340" role="img" '
        'aria-label="PhyloCompare: see where evolutionary trees agree, and where they do not">',
        f'<rect width="1280" height="340" rx="18" fill="{background}"/>',
        f'<g font-family="{FONT}"><text x="64" y="158" font-size="72" font-weight="700" '
        f'letter-spacing="-2" fill="{ink}">PhyloCompare</text>',
        f'<text x="67" y="208" font-size="25" fill="{muted}">See where evolutionary trees '
        "agree,</text>",
        f'<text x="67" y="241" font-size="25" fill="{muted}">and where they do not.</text></g>',
        '<g fill="none" stroke-linecap="round" stroke-linejoin="round">',
    ]
    left, right = result.originals
    place = {}
    for tree, splits, own, x0, sign in (
        (left, result.splits[0], UNIQUE_A, 690, 1),
        (right, result.splits[1], UNIQUE_B, 1220, -1),
    ):
        xy = layout(tree, proportional=False)
        depth = max(x for x, _ in xy.values())
        fresh = extract_splits(tree, splits.index, "rooted")
        styles = _edge_styles(fresh, result.primary_groups, own)
        spot = {k: (x0 + sign * x / depth * 175, 48 + y * 35) for k, (x, y) in xy.items()}
        for node in tree.root.preorder():
            x, y = spot[id(node)]
            for child in node.children:
                cx, cy = spot[id(child)]
                changed = styles[id(child)]["color"] in (COLOR_A, COLOR_B)
                color, width = (styles[id(child)]["color"], 7) if changed else (line, 3)
                for path, stroke, size in (
                    (f"M{x:.1f} {y:.1f}V{cy:.1f}H{cx:.1f}", line, 3),
                    (f"M{x:.1f} {cy:.1f}H{cx:.1f}", color, width),
                ):
                    parts.append(f'<path d="{path}" stroke="{stroke}" stroke-width="{size}"/>')
        for leaf in tree.root.leaves():
            place.setdefault(leaf.name, []).append(spot[id(leaf)])
    for name, ((x1, y1), (x2, y2)) in place.items():
        moved = name == "T3"
        a, b = x1 + 14, x2 - 14
        mid = (a + b) / 2
        color, width = (("#ffc34d" if dark else "#c77d00"), 4) if moved else (line, 1.5)
        extra = "" if moved else ' stroke-dasharray="1 7"'
        parts.append(
            f'<path d="M{a:.1f} {y1:.1f}C{mid:.1f} {y1:.1f} {mid:.1f} {y2:.1f} {b:.1f} {y2:.1f}" '
            f'stroke="{color}" stroke-width="{width}"{extra}/>'
        )
    parts.append("</g></svg>")
    name = "banner_dark.svg" if dark else "banner_light.svg"
    (OUT / name).write_text("\n".join(parts) + "\n", encoding="utf-8")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    puzzle()
    same_number()
    banner(dark=False)
    banner(dark=True)
