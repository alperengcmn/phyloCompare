"""Figures. Nothing here computes a result; all numbers come from the analysis modules.

Every tree drawing states whether it is a phylogram (horizontal distance proportional to
branch length) or a cladogram (topology only). Colours are fixed by meaning: tree A blue,
tree B orange, shared structure grey. Identity is never carried by colour alone.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from scipy.cluster import hierarchy

from phylocompare.bipartitions import UNROOTED, SplitSet, extract_splits, format_group
from phylocompare.branch_analysis import BranchComparison
from phylocompare.clade_analysis import (
    CONFLICTING,
    SHARED,
    UNIQUE_A,
    UNIQUE_B,
    GroupComparison,
    GroupRecord,
)
from phylocompare.clustering import Clustering, Matrix
from phylocompare.comparison import PairwiseResult
from phylocompare.multiple_comparison import MultipleResult
from phylocompare.statistics import TreeStatistics
from phylocompare.tree import Node, PhyloTree, display_root_at_tip

INK, MUTED, FAINT = "#191919", "#666666", "#d9d9d9"
COLOR_SHARED, COLOR_A, COLOR_B = "#8a8a8a", "#257de0", "#f47230"
_BLUES = ["#eef5fe", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
_ORANGES = ["#fef3ec", "#fcd9c5", "#f8ab82", "#f47230", "#b94c12", "#742d07"]
CMAP_DISTANCE = LinearSegmentedColormap.from_list("pc_distance", _BLUES)
CMAP_SIMILARITY = LinearSegmentedColormap.from_list("pc_similarity", _ORANGES)

MAX_LABELLED_TIPS = 200
MAX_GROUP_ROWS = 40
MAX_GROUP_TAXA = 80
MAX_ANNOTATED = 15
MAX_TREE_HEIGHT = 60.0  # inches
MAX_PIXELS = 30_000  # per side; larger PNG files cannot be opened by many programs

STYLE: Any = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 9,
    "axes.labelcolor": MUTED,
    "axes.edgecolor": "#b0b0b0",
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "legend.frameon": False,
    "legend.fontsize": 8.5,
    "figure.facecolor": "white",
    "svg.hashsalt": "phylocompare",
    "text.parse_math": False,  # a label such as "a$b$" is a name, not a formula
}


@dataclass(frozen=True)
class FigureRecord:
    key: str
    title: str
    caption: str
    png: Path
    svg: Path

    def to_dict(self) -> dict[str, str]:
        return {
            "key": self.key,
            "title": self.title,
            "caption": self.caption,
            "png": f"figures/{self.png.name}",
            "svg": f"figures/{self.svg.name}",
        }


class _Writer:
    """Saves figures as PNG and SVG and remembers their captions."""

    def __init__(self, folder: Path, dpi: int) -> None:
        self.folder, self.dpi = folder, dpi
        self.records: list[FigureRecord] = []
        folder.mkdir(parents=True, exist_ok=True)

    def save(self, fig: Figure, key: str, title: str, caption: str) -> None:
        png, svg = self.folder / f"{key}.png", self.folder / f"{key}.svg"
        dpi = min(self.dpi, int(MAX_PIXELS / max(fig.get_size_inches())))
        if dpi < self.dpi:
            caption += f" PNG resolution was reduced to {dpi} dpi; the SVG has no such limit."
        fig.savefig(png, dpi=dpi, bbox_inches="tight", pad_inches=0.12)
        fig.savefig(svg, bbox_inches="tight", pad_inches=0.12, metadata={"Date": None})
        self.records.append(FigureRecord(key, title, caption, png, svg))


# --------------------------------------------------------------------------- tree layout


def can_draw_phylogram(tree: PhyloTree) -> bool:
    """Proportional drawing needs a complete set of non-negative lengths, not all zero."""
    lengths = [e.length for e in tree.edges()]
    known = [x for x in lengths if x is not None]
    return len(known) == len(lengths) > 0 and min(known) >= 0 and max(known) > 0


def layout(tree: PhyloTree, proportional: bool) -> dict[int, tuple[float, float]]:
    """Coordinates per node. Tips take rows 0, 1, 2, ... in file order."""
    xy: dict[int, tuple[float, float]] = {}
    rows: dict[int, float] = {}
    height: dict[int, int] = {}
    for row, leaf in enumerate(tree.root.leaves()):
        rows[id(leaf)] = float(row)
    for node in tree.root.postorder():
        if node.children:
            rows[id(node)] = (rows[id(node.children[0])] + rows[id(node.children[-1])]) / 2
        height[id(node)] = 1 + max((height[id(c)] for c in node.children), default=-1)
    distance = {id(tree.root): 0.0}
    top = height[id(tree.root)]
    for node in tree.root.preorder():
        x = distance[id(node)] if proportional else float(top - height[id(node)])
        xy[id(node)] = (x, rows[id(node)])
        for child in node.children:
            distance[id(child)] = distance[id(node)] + (child.length or 0.0)
    return xy


def order_like(tree: PhyloTree, reference: Sequence[str]) -> PhyloTree:
    """Copy with children rotated towards a reference tip order (topology unchanged)."""
    out = tree.copy()
    rank = {t: i for i, t in enumerate(reference)}
    total: dict[int, tuple[float, int]] = {}
    for node in out.root.postorder():
        if node.children:
            node.children.sort(key=lambda c: total[id(c)][0] / total[id(c)][1])
            parts = [total[id(c)] for c in node.children]
            total[id(node)] = (sum(p[0] for p in parts), sum(p[1] for p in parts))
        else:
            total[id(node)] = (float(rank[node.name or ""]), 1)
    return out


def _nice_length(span: float) -> float:
    raw = span / 4
    base = 10.0 ** math.floor(math.log10(raw))
    return max(m * base for m in (1, 2, 5) if m * base <= raw)


def _scale_bar(ax: Axes, span: float, y: float) -> None:
    bar = _nice_length(span)
    ax.plot([0, bar], [y, y], color=INK, lw=1.4, solid_capstyle="butt")
    ax.annotate(
        f"{bar:g}",
        (bar / 2, y),
        xytext=(0, -4),
        textcoords="offset points",
        ha="center",
        va="top",
        fontsize=8,
        color=MUTED,
    )


def _tip_font(n: int) -> float:
    return 9.0 if n <= 40 else max(4.0, 9.0 - (n - 40) * 0.04)


def _row_height(n: int) -> float:
    return 0.27 if n <= 40 else max(0.12, 0.27 - (n - 40) * 0.001)


def _tree_height(n: int, margin: float) -> float:
    return min(MAX_TREE_HEIGHT, margin + n * _row_height(n))


def _label_inches(labels: Sequence[str], font: float) -> float:
    """Approximate width of the longest label."""
    return max((len(t) for t in labels), default=0) * font * 0.0088


def _draw_edges(
    ax: Axes, root: Node, xy: Mapping[int, tuple[float, float]], styles: Mapping[int, Any]
) -> None:
    default = {"color": INK, "lw": 1.3}
    for node in root.preorder():
        x, _y = xy[id(node)]
        if node.children:
            ys = [xy[id(c)][1] for c in node.children]
            ax.plot([x, x], [min(ys), max(ys)], color="#9a9a9a" if styles else INK, lw=1.1)
        for child in node.children:
            cx, cy = xy[id(child)]
            style = styles.get(id(child), default)
            ax.plot([x, cx], [cy, cy], solid_capstyle="butt", **style)


def _finish_tree_axes(ax: Axes, n: int, extra: float = 0.0) -> None:
    ax.set_ylim(n - 0.4 + extra, -0.6)
    ax.axis("off")


def _tree_figure(tree: PhyloTree, heading: str, proportional: bool) -> Figure:
    n = tree.n_taxa
    xy = layout(tree, proportional)
    labels = tree.leaf_names if n <= MAX_LABELLED_TIPS else []
    width = 6.4 + _label_inches(labels, _tip_font(n))
    fig = Figure(figsize=(width, max(2.4, _tree_height(n, 1.0))), layout="constrained")
    ax = fig.add_subplot()
    _draw_edges(ax, tree.root, xy, {})
    span = max(x for x, _ in xy.values())
    if n <= MAX_LABELLED_TIPS:
        for leaf in tree.root.leaves():
            x, y = xy[id(leaf)]
            ax.annotate(
                leaf.name or "",
                (x, y),
                xytext=(4, 0),
                textcoords="offset points",
                va="center",
                fontsize=_tip_font(n),
            )
    if n <= 60:
        for node in tree.root.preorder():
            if node.children and node.support_label and node is not tree.root:
                x, y = xy[id(node)]
                ax.annotate(
                    node.support_label,
                    (x, y),
                    xytext=(-3, 2),
                    textcoords="offset points",
                    ha="right",
                    va="bottom",
                    fontsize=7,
                    color=MUTED,
                )
    if proportional:
        _scale_bar(ax, span, n + 0.1)
    _finish_tree_axes(ax, n, 1.2 if proportional else 0.0)
    kind = "phylogram, branch lengths to scale" if proportional else "cladogram, topology only"
    ax.set_title(f"{heading}\n", pad=2)
    ax.text(0, 1.0, kind, transform=ax.transAxes, fontsize=8.5, color=MUTED, va="bottom")
    return fig


def _layout_choice(tree: PhyloTree, requested: str = "auto") -> bool:
    return requested != "cladogram" and can_draw_phylogram(tree)


def _tree_caption(tree: PhyloTree, proportional: bool, display_tip: str | None) -> str:
    text = (
        "Phylogram: horizontal distance is proportional to branch length, in the units of the "
        "input file."
        if proportional
        else "Cladogram: only the branching order is meaningful; horizontal distances are not."
    )
    if display_tip is not None:
        text += (
            f" The comparison is unrooted. The tree is drawn from the node next to "
            f"{display_tip} for display only, which does not imply a root."
        )
    if any(n.support_label for n in tree.root.preorder() if n.children):
        text += " Numbers at nodes are the support labels of the input."
    if tree.n_taxa > MAX_LABELLED_TIPS:
        text += f" Tip labels are omitted above {MAX_LABELLED_TIPS} taxa."
    return text


def draw_single_tree(
    tree: PhyloTree, folder: Path, dpi: int, key: str = "tree", requested: str = "auto"
) -> tuple[FigureRecord, bool]:
    """Draw one tree as written in its file; returns the record and 'is a phylogram'."""
    with mpl.rc_context(STYLE):
        writer = _Writer(folder, dpi)
        proportional = _layout_choice(tree, requested)
        caption = _tree_caption(tree, proportional, None)
        caption += f" Rooting according to the file: {tree.rooting.value}."
        writer.save(_tree_figure(tree, tree.name, proportional), key, tree.name, caption)
        return writer.records[0], proportional


# --------------------------------------------------------------------- pairwise figures


def _edge_styles(splits: SplitSet, groups: GroupComparison, own: str) -> Any:
    """Style per edge id: grey shared, solid colour conflicting, dashed unresolved."""
    relation = {r.group: r for r in groups.records}
    color = COLOR_A if own == UNIQUE_A else COLOR_B
    styles: dict[int, Any] = {}
    for node_id, mask in splits.edge_masks.items():
        if splits.splits[mask].trivial:
            styles[node_id] = {"color": COLOR_SHARED, "lw": 1.1}
            continue
        record = relation[format_group(mask, splits.index, splits.mode)]
        if record.status == SHARED:
            styles[node_id] = {"color": COLOR_SHARED, "lw": 1.6}
        elif record.relation == CONFLICTING:
            styles[node_id] = {"color": color, "lw": 3.0}
        else:
            styles[node_id] = {"color": color, "lw": 2.4, "ls": (0, (2, 1.2))}
    return styles


def _side_by_side(result: PairwiseResult, a: PhyloTree, b: PhyloTree) -> tuple[Figure, str]:
    b = order_like(b, a.leaf_names)
    n = a.n_taxa
    proportional = can_draw_phylogram(a) and can_draw_phylogram(b)
    font = _tip_font(n)
    label_width = _label_inches(a.leaf_names, font) if n <= MAX_LABELLED_TIPS else 0.0
    middle = 0.9 + 2 * label_width
    fig = Figure(figsize=(7.0 + middle, max(2.8, _tree_height(n, 1.5))), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[3.5, middle, 3.5], wspace=0.0)
    left, mid, right = (fig.add_subplot(grid[0, i]) for i in range(3))
    groups = result.primary_groups
    mode = result.settings.mode
    spans, positions = [], []
    for ax, tree, own in ((left, a, UNIQUE_A), (right, b, UNIQUE_B)):
        xy = layout(tree, proportional)
        splits = extract_splits(tree, result.splits[0].index, mode)
        _draw_edges(ax, tree.root, xy, _edge_styles(splits, groups, own))
        spans.append(max(x for x, _ in xy.values()))
        positions.append({leaf.name or "": xy[id(leaf)] for leaf in tree.root.leaves()})
    same_scale = proportional and max(spans) <= 4 * min(spans)
    if same_scale:
        spans = [max(spans)] * 2
    bottom = 1.2 if proportional else 0.0
    for ax, span, heading, where in (
        (left, spans[0], f"A: {a.name}", positions[0]),
        (right, spans[1], f"B: {b.name}", positions[1]),
    ):
        for x, y in where.values():  # leader from the tip to the label column
            ax.plot([x, span * 1.02], [y, y], color=FAINT, lw=0.7, ls=":", zorder=0)
        if proportional:
            _scale_bar(ax, span, n + 0.1)
        ax.set_xlim(-0.02 * span, 1.02 * span)
        _finish_tree_axes(ax, n, bottom)
        ax.set_title(heading, loc="left" if ax is left else "right")
    right.invert_xaxis()
    mid.set_xlim(0, 1)
    edge = 0.06 + label_width / middle
    for name, (_, ya) in positions[0].items():
        yb = positions[1][name][1]
        moved = ya != yb
        mid.plot(
            [edge, 1 - edge],
            [ya, yb],
            color="#7a7a7a" if moved else FAINT,
            lw=1.0 if moved else 0.8,
            zorder=0,
        )
        if label_width:
            mid.text(0.02, ya, name, ha="left", va="center", fontsize=font)
            mid.text(0.98, yb, name, ha="right", va="center", fontsize=font)
    _finish_tree_axes(mid, n, bottom)
    word = "clade" if mode != UNROOTED else "split"
    fig.legend(
        handles=[
            Line2D([], [], color=COLOR_SHARED, lw=1.6, label=f"shared {word} or terminal branch"),
            Line2D([], [], color=COLOR_A, lw=3, label="A only, conflicts with B"),
            Line2D([], [], color=COLOR_B, lw=3, label="B only, conflicts with A"),
            Line2D([], [], color=INK, lw=2.4, ls=(0, (2, 1.2)), label="only in one, no conflict"),
        ],
        loc="outside lower center",
        ncols=4,
        handlelength=2.6,
        columnspacing=1.4,
    )
    if not proportional:
        caption = "Cladograms: topology only, horizontal distances carry no meaning."
    elif same_scale:
        caption = "Phylograms drawn to one common branch-length scale."
    else:
        caption = (
            "Phylograms drawn to two different scales because the trees differ strongly in "
            "length; compare the scale bars, not the drawings."
        )
    caption += (
        f" Thick coloured branches mark {word}s found in one tree only. Lines in the middle "
        "join identical taxa; darker lines mark taxa in different rows. Branches of B were "
        "rotated to match A, which does not alter its topology."
    )
    return fig, caption


def _select_rows(groups: GroupComparison) -> tuple[list[GroupRecord], int]:
    """Prefer differences over agreements if there are too many rows."""
    records = list(groups.records)
    if len(records) <= MAX_GROUP_ROWS:
        return records, 0
    ranked = sorted(records, key=lambda r: r.status == SHARED)[:MAX_GROUP_ROWS]
    chosen = {id(r) for r in ranked}
    return [r for r in records if id(r) in chosen], len(records) - MAX_GROUP_ROWS


def _group_matrix(groups: GroupComparison, order: Sequence[str]) -> tuple[Figure, str]:
    """Rows are clades or splits, columns are taxa, filled dots are members."""
    noun = groups.kind
    rows, hidden = _select_rows(groups)
    counts = groups.counts()
    totals = {SHARED: "shared", UNIQUE_A: "unique_to_A", UNIQUE_B: "unique_to_B"}
    names = {SHARED: "In both trees", UNIQUE_A: "Only in tree A", UNIQUE_B: "Only in tree B"}
    colors = {SHARED: COLOR_SHARED, UNIQUE_A: COLOR_A, UNIQUE_B: COLOR_B}
    if not rows or len(order) > MAX_GROUP_TAXA:
        fig = Figure(figsize=(6.4, 2.2), layout="constrained")
        ax = fig.add_subplot()
        for i, status in enumerate(names):
            value = counts[totals[status]]
            ax.barh(i, value, height=0.55, color=colors[status])
            ax.annotate(
                str(value), (value, i), xytext=(4, 0), textcoords="offset points", va="center"
            )
        ax.set_yticks(range(3), list(names.values()))
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel(f"number of {noun}s")
        return fig, f"Number of non-trivial {noun}s shared by both trees or found in one only."
    tilt = _label_inches(order, 9)  # labels under the matrix are rotated by 60 degrees
    width = max(5.6, 2.6 + 0.3 * len(order)) + 0.5 * tilt
    height = 1.6 + 0.29 * (len(rows) + 4) + 0.9 * tilt
    fig = Figure(figsize=(width, height), layout="constrained")
    ax = fig.add_subplot()
    column = {t: i for i, t in enumerate(order)}
    y = 0.0
    for status, heading in names.items():
        block = [r for r in rows if r.status == status]
        ax.text(-0.9, y, f"{heading} ({counts[totals[status]]})", fontweight="bold", va="center")
        y += 1
        for record in block:
            inside = sorted(column[m] for m in record.members)
            ax.plot(
                range(len(order)),
                [y] * len(order),
                ls="",
                marker="o",
                ms=4.5,
                mfc="white",
                mec=FAINT,
                mew=0.9,
            )
            ax.plot([inside[0], inside[-1]], [y, y], color=colors[status], lw=1.0, alpha=0.45)
            ax.plot(inside, [y] * len(inside), ls="", marker="o", ms=7.5, color=colors[status])
            ax.text(-0.9, y, record.id, fontsize=8, color=MUTED, va="center")
            if record.status != SHARED:
                note = "conflict" if record.relation == CONFLICTING else "unresolved in other"
                ax.text(len(order) - 0.3, y, note, fontsize=8, color=MUTED, va="center")
            y += 1
        y += 0.4
    ax.set_xlim(-1, len(order) + 3.2)
    ax.set_ylim(y - 0.4, -0.8)
    ax.set_xticks(range(len(order)), list(order), rotation=60, ha="right", color=INK)
    ax.set_yticks([])
    ax.tick_params(length=0)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)
    caption = f"Each row is one non-trivial {noun}; filled dots are its members"
    if noun == "bipartition":
        caption += " (the smaller side of the split, all open dots forming the other side)"
    caption += (
        ". Row names are the IDs used in the tables. "
        "'conflict' means that the group contradicts the other tree; 'unresolved in other' "
        "means that the other tree has a polytomy there and does not contradict it."
    )
    if hidden:
        caption += f" {hidden} further {noun}(s) are listed in the tables only."
    return fig, caption


def _branch_figure(branches: BranchComparison, names: tuple[str, str]) -> tuple[Figure, str]:
    fig = Figure(figsize=(8.8, 4.0), layout="constrained")
    left, right = fig.subplots(1, 2)
    for values, color, label, ls in (
        (branches.lengths_a, COLOR_A, f"A: {names[0]}", "-"),
        (branches.lengths_b, COLOR_B, f"B: {names[1]}", (0, (4, 1.5))),
    ):
        if values:
            left.ecdf(np.array(values), color=color, lw=2, label=label, ls=ls)
    left.set_title("Distribution of all branch lengths")
    left.set_xlabel("branch length (units of the input files)")
    left.set_ylabel("cumulative proportion of branches")
    left.legend(loc="lower right")
    pairs = [p for p in branches.pairs if p.difference is not None]
    top = max([p.length_a or 0 for p in pairs] + [p.length_b or 0 for p in pairs], default=0)
    for terminal, marker, label, color in (
        (True, "o", "terminal", COLOR_SHARED),
        (False, "D", "internal", INK),
    ):
        xs = [p.length_a for p in pairs if p.terminal is terminal]
        ys = [p.length_b for p in pairs if p.terminal is terminal]
        if xs:
            right.scatter(
                np.array(xs, dtype=float),
                np.array(ys, dtype=float),
                s=38,
                marker=marker,
                color=color,
                edgecolor="white",
                linewidth=0.8,
                label=label,
                zorder=3,
            )
    if top > 0:
        right.plot([0, top * 1.05], [0, top * 1.05], color="#b0b0b0", lw=1, ls="--", zorder=1)
        right.annotate(
            "equal length",
            (top, top),
            xytext=(-4, 6),
            textcoords="offset points",
            ha="right",
            fontsize=8,
            color=MUTED,
        )
    right.set_title("Branches present in both trees")
    right.set_xlabel(f"length in A: {names[0]}")
    right.set_ylabel(f"length in B: {names[1]}")
    if pairs:
        right.legend(loc="upper left")
    return fig, (
        "Left: empirical cumulative distribution of all branch lengths. Right: branches that "
        "induce the same split in both trees. Only these correspond to each other; lengths are "
        "comparable only if both trees use the same units."
    )


_STAT_PANELS = (
    ("n_internal_nodes", "Internal nodes"),
    ("n_polytomies", "Polytomies"),
    ("resolution", "Resolution"),
    ("total_length", "Total tree length"),
    ("mean_branch_length", "Mean branch length"),
    ("max_root_to_tip", "Max root-to-tip distance"),
)


def _statistics_figure(
    stats: Sequence[TreeStatistics], labels: Sequence[str], colors: Sequence[str]
) -> tuple[Figure, str]:
    panels = [
        (key, title)
        for key, title in _STAT_PANELS
        if any(getattr(s, key) is not None for s in stats)
        and (key != "max_root_to_tip" or all(s.root_dependent_valid for s in stats))
    ]
    cols = 3
    rows = math.ceil(len(panels) / cols)
    height = rows * (0.75 + 0.26 * len(stats))
    fig = Figure(figsize=(8.2 + _label_inches(labels, 9), height), layout="constrained")
    axes = fig.subplots(rows, cols, squeeze=False, sharey=True)
    for ax in axes.flat[len(panels) :]:
        ax.axis("off")
    for ax, (key, title) in zip(axes.flat, panels, strict=False):
        values = [getattr(s, key) for s in stats]
        numbers = [v if v is not None else 0.0 for v in values]
        ax.barh(range(len(stats)), numbers, height=0.62, color=list(colors))
        for i, v in enumerate(values):
            text = "n/a" if v is None else f"{v:.3g}" if isinstance(v, float) else str(v)
            ax.annotate(
                text,
                (numbers[i], i),
                xytext=(4, 0),
                textcoords="offset points",
                va="center",
                fontsize=8,
            )
        ax.set_title(title, fontsize=9)
        ax.set_yticks(range(len(stats)), list(labels), color=INK)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(length=0)
        ax.margins(x=0.25)
    axes[0, 0].invert_yaxis()
    return fig, (
        "Descriptive statistics of the analysed trees. Resolution is the number of non-trivial "
        "splits divided by n-3, so 1 means fully resolved. Root-to-tip distance appears only if "
        "all trees are rooted."
    )


def display_trees(result: PairwiseResult) -> tuple[PhyloTree, PhyloTree, str | None]:
    """Trees as drawn. In unrooted mode both start next to the same taxon."""
    a, b = result.analysed
    if result.settings.mode != UNROOTED:
        return a, b, None
    tip = result.taxa.shared[0]
    return display_root_at_tip(a, tip), display_root_at_tip(b, tip), tip


def draw_pairwise(result: PairwiseResult, folder: Path) -> list[FigureRecord]:
    """All figures of a pairwise comparison."""
    with mpl.rc_context(STYLE):
        writer = _Writer(folder, result.settings.dpi)
        a, b, tip = display_trees(result)
        fig, caption = _side_by_side(result, a, b)
        writer.save(fig, "side_by_side", "Side-by-side comparison", caption)
        fig, caption = _group_matrix(result.primary_groups, a.leaf_names)
        writer.save(
            fig, "shared_unique_groups", f"Shared and unique {result.primary_groups.kind}s", caption
        )
        for tree, label in ((a, "A"), (b, "B")):
            proportional = can_draw_phylogram(tree)
            writer.save(
                _tree_figure(tree, f"{label}: {tree.name}", proportional),
                f"tree_{label}",
                f"Tree {label}: {tree.name}",
                _tree_caption(tree, proportional, tip),
            )
        names = (a.name, b.name)
        if result.branches.lengths_a or result.branches.lengths_b:
            fig, caption = _branch_figure(result.branches, names)
            writer.save(fig, "branch_lengths", "Branch lengths", caption)
        fig, caption = _statistics_figure(
            result.statistics, [f"A: {names[0]}", f"B: {names[1]}"], [COLOR_A, COLOR_B]
        )
        writer.save(fig, "tree_statistics", "Tree statistics", caption)
        return writer.records


# --------------------------------------------------------------------- multiple figures


def _heatmap(
    matrix: Matrix,
    names: Sequence[str],
    order: Sequence[int],
    cmap: Any,
    label: str,
    vmax: float | None,
    fmt: str,
) -> Figure:
    n = len(names)
    side = min(11.0, max(4.2, 1.8 + 0.5 * n)) if n <= 60 else 11.0
    extra = max(0.0, _label_inches(names, 9) - 1.2)
    fig = Figure(figsize=(side + 1.0 + extra, side + 0.7 * extra), layout="constrained")
    ax = fig.add_subplot()
    shown = matrix[np.ix_(order, order)]
    top = vmax if vmax else float(np.max(shown)) or 1.0
    image = ax.imshow(shown, cmap=cmap, vmin=0, vmax=top)
    font = 9 if n <= 25 else max(4, 9 - (n - 25) * 0.1)
    labels = [names[i] for i in order]
    ax.set_xticks(range(n), labels, rotation=45, ha="right", fontsize=font, color=INK)
    ax.set_yticks(range(n), labels, fontsize=font, color=INK)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    if n <= 40:
        ax.set_xticks(np.arange(-0.5, n), minor=True)
        ax.set_yticks(np.arange(-0.5, n), minor=True)
        ax.grid(which="minor", color="white", lw=2)
        ax.tick_params(which="minor", length=0)
    if n <= MAX_ANNOTATED:
        for i in range(n):
            for j in range(n):
                value = shown[i, j]
                ax.text(
                    j,
                    i,
                    format(value, fmt),
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    color="white" if value / top > 0.55 else INK,
                )
    bar = fig.colorbar(image, ax=ax, shrink=0.75, pad=0.02)
    bar.set_label(label)
    bar.outline.set_visible(False)
    return fig


def _dendrogram(clustering: Clustering, names: Sequence[str], label: str) -> Figure:
    n = len(names)
    width = 6.0 + _label_inches(names, 9)
    height = min(MAX_TREE_HEIGHT, max(2.4, 1.1 + (0.32 if n <= 40 else 0.15) * n))
    fig = Figure(figsize=(width, height), layout="constrained")
    ax = fig.add_subplot()
    with warnings.catch_warnings():
        # SciPy sets an axis of zero width if all trees are identical; replaced below.
        warnings.filterwarnings("ignore", message="Attempting to set identical")
        hierarchy.dendrogram(
            clustering.linkage,
            labels=np.array(names),
            orientation="left",
            ax=ax,
            color_threshold=0,
            above_threshold_color=COLOR_A,
            leaf_font_size=9 if n <= 40 else 6,
        )
    ax.set_xlim(float(np.max(clustering.linkage[:, 2])) * 1.05 or 1.0, 0)
    for line in ax.collections:
        line.set_linewidth(1.8)
    ax.invert_yaxis()
    ax.set_xlabel(f"{label} at which clusters merge")
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    return fig


def _branch_boxplot(result: MultipleResult) -> Figure:
    data = [
        np.array([s.length for s in split_set.splits.values() if s.length is not None])
        for split_set in result.splits
    ]
    n = len(data)
    size = (6.4 + _label_inches(result.names, 9), min(MAX_TREE_HEIGHT, max(2.6, 1.0 + 0.36 * n)))
    fig = Figure(figsize=size, layout="constrained")
    ax = fig.add_subplot()
    ax.boxplot(
        data,
        orientation="horizontal",
        widths=0.55,
        showfliers=False,
        medianprops={"color": INK, "lw": 1.8},
        boxprops={"color": MUTED},
        whiskerprops={"color": MUTED},
        capprops={"color": MUTED},
    )
    for i, values in enumerate(data, 1):
        ax.plot(values, np.full(values.size, i), "o", ms=4, color=COLOR_A, alpha=0.45, mew=0)
    ax.set_yticks(range(1, n + 1), result.names, color=INK)
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("branch length (units of the input files)")
    return fig


METRIC_LABELS = {
    "rf": "RF distance",
    "nrf": "normalized RF distance",
    "wrf": "weighted RF distance",
    "bsd": "branch score distance",
}


def draw_multiple(result: MultipleResult, folder: Path) -> list[FigureRecord]:
    """All figures of a multiple-tree comparison."""
    with mpl.rc_context(STYLE):
        settings = result.settings
        writer = _Writer(folder, settings.dpi)
        names, order = result.names, result.clustering.leaf_order
        mode = settings.mode
        writer.save(
            _heatmap(
                result.matrices["rf"],
                names,
                order,
                CMAP_DISTANCE,
                f"RF distance ({mode})",
                float(result.max_rf),
                ".0f",
            ),
            "rf_heatmap",
            "RF distance matrix",
            f"Pairwise {mode} RF distances on {len(result.taxa.shared)} taxa. The colour scale "
            f"ends at {result.max_rf}, the maximum for fully resolved trees. Trees are ordered "
            "as in the dendrogram.",
        )
        writer.save(
            _heatmap(
                result.similarity,
                names,
                order,
                CMAP_SIMILARITY,
                "similarity = 1 - normalized RF",
                1.0,
                ".2f",
            ),
            "similarity_matrix",
            "Tree similarity matrix",
            "Similarity is 1 minus the normalized RF distance: 1 for identical topologies, 0 "
            "for fully resolved trees without a common non-trivial group.",
        )
        label = METRIC_LABELS[settings.metric]
        cophenetic = result.clustering.cophenetic_correlation
        text = "" if cophenetic is None else f" Cophenetic correlation: {cophenetic:.3f}."
        writer.save(
            _dendrogram(result.clustering, names, label),
            "dendrogram",
            "Hierarchical clustering of the trees",
            f"Clustering of the trees by {label} with {settings.linkage} linkage.{text} This "
            "dendrogram groups trees by similarity. It is not a phylogeny.",
        )
        if all(any(x.length is not None for x in s.splits.values()) for s in result.splits):
            writer.save(
                _branch_boxplot(result),
                "branch_lengths",
                "Branch length distributions",
                "Dots are individual branches; boxes show median and quartiles, whiskers the "
                "most extreme values within 1.5 interquartile ranges. Comparable only if all "
                "trees use the same units.",
            )
        if len(names) <= 30:
            fig, caption = _statistics_figure(result.statistics, names, [COLOR_A] * len(names))
            writer.save(fig, "tree_statistics", "Tree statistics", caption)
        return writer.records
