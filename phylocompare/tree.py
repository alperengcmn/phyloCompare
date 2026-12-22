"""In-memory tree model.

The model is deliberately small. Traversals are iterative so that very unbalanced
trees (thousands of nested nodes) do not hit Python's recursion limit. Operations that
alter a tree return a new object; the parsed tree is never edited in place.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from enum import StrEnum
from itertools import pairwise

_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_SUPPORT_RE = re.compile(rf"^{_NUMBER}(?:/{_NUMBER})*$")
_SAFE_LABEL_RE = re.compile(r"^[^\s()\[\]{}:;,'\"=]+$")


class Rooting(StrEnum):
    """What the *input file* states about the root."""

    ROOTED = "rooted"
    UNROOTED = "unrooted"
    UNSPECIFIED = "unspecified"


@dataclass(eq=False, slots=True)
class Node:
    """A node together with the edge that connects it to its parent.

    ``support_label`` belongs to that edge, whereas ``name`` belongs to the node. The
    distinction matters when a tree is re-rooted.
    """

    name: str | None = None
    length: float | None = None
    support_label: str | None = None
    children: list[Node] = field(default_factory=list)

    @property
    def is_leaf(self) -> bool:
        return not self.children

    @property
    def support(self) -> float | None:
        """Support as a number, or None if absent or composite (e.g. ``98.1/100``)."""
        if self.support_label is None or "/" in self.support_label:
            return None
        return float(self.support_label)

    def preorder(self) -> Iterator[Node]:
        """Yield nodes parent-first, children in file order."""
        stack = [self]
        while stack:
            node = stack.pop()
            yield node
            stack.extend(reversed(node.children))

    def postorder(self) -> Iterator[Node]:
        """Yield nodes children-first (siblings from right to left)."""
        yield from reversed(list(self.preorder()))

    def leaves(self) -> Iterator[Node]:
        return (n for n in self.preorder() if n.is_leaf)


def is_support_label(label: str) -> bool:
    """True for internal labels that look like support values (``95``, ``0.98/100``)."""
    return bool(_SUPPORT_RE.match(label))


@dataclass(eq=False)
class PhyloTree:
    """A parsed tree plus its provenance."""

    root: Node
    name: str = "tree"
    source: str = "<memory>"
    format: str = "newick"
    rooting: Rooting = Rooting.UNSPECIFIED
    rooting_evidence: str = "no rooting statement in the input"
    notes: list[str] = field(default_factory=list)
    history: list[str] = field(default_factory=list)

    @property
    def leaf_names(self) -> list[str]:
        return [n.name or "" for n in self.root.leaves()]

    @property
    def taxa(self) -> frozenset[str]:
        return frozenset(self.leaf_names)

    @property
    def n_taxa(self) -> int:
        return sum(1 for _ in self.root.leaves())

    @property
    def root_degree(self) -> int:
        return len(self.root.children)

    def edges(self) -> list[Node]:
        """Every node except the root; each stands for the edge above it."""
        return [n for n in self.root.preorder() if n is not self.root]

    @property
    def has_all_lengths(self) -> bool:
        edges = self.edges()
        return bool(edges) and all(e.length is not None for e in edges)

    @property
    def has_any_length(self) -> bool:
        return any(e.length is not None for e in self.edges())

    def copy(self) -> PhyloTree:
        return PhyloTree(
            root=_copy_nodes(self.root),
            name=self.name,
            source=self.source,
            format=self.format,
            rooting=self.rooting,
            rooting_evidence=self.rooting_evidence,
            notes=list(self.notes),
            history=list(self.history),
        )

    def to_newick(self) -> str:
        return to_newick(self.root)


def _copy_nodes(root: Node) -> Node:
    clone = Node(root.name, root.length, root.support_label)
    stack = [(root, clone)]
    while stack:
        old, new = stack.pop()
        for child in old.children:
            twin = Node(child.name, child.length, child.support_label)
            new.children.append(twin)
            stack.append((child, twin))
    return clone


def quote_label(label: str) -> str:
    """Quote a label only if Newick syntax requires it."""
    if _SAFE_LABEL_RE.match(label):
        return label
    return "'" + label.replace("'", "''") + "'"


def to_newick(root: Node) -> str:
    """Serialise to Newick; lengths use ``repr`` so they round-trip exactly."""
    text: dict[int, str] = {}
    for node in root.postorder():
        body = ""
        if node.children:
            body = "(" + ",".join(text.pop(id(c)) for c in node.children) + ")"
        label = node.name if node.name is not None else node.support_label
        if label is not None:
            body += quote_label(label)
        if node.length is not None:
            body += f":{node.length!r}"
        text[id(node)] = body
    return text[id(root)] + ";"


def add_lengths(a: float | None, b: float | None) -> float | None:
    """Length of two edges in series; unknown if either part is unknown."""
    return None if a is None or b is None else a + b


def _suppress_unary(root: Node) -> Node:
    """Remove internal nodes with a single child, adding the two edge lengths."""
    while len(root.children) == 1 and root.children[0].children:
        root = root.children[0]
        root.length = None
        root.support_label = None
    for node in root.preorder():
        for i, child in enumerate(node.children):
            while len(child.children) == 1:
                only = child.children[0]
                only.length = add_lengths(child.length, only.length)
                if only.children and only.support_label is None:
                    only.support_label = child.support_label
                child = only
            node.children[i] = child
    return root


def prune_to(tree: PhyloTree, keep: Iterable[str]) -> PhyloTree:
    """Return a copy restricted to ``keep``.

    Nodes left with one child are suppressed and their edge lengths summed, so path
    lengths between the retained taxa are unchanged.
    """
    wanted = set(keep)
    removed = sorted(tree.taxa - wanted)
    out = tree.copy()
    if not removed:
        return out
    alive: set[int] = set()
    for node in out.root.postorder():
        if node.children:
            node.children = [c for c in node.children if id(c) in alive]
            if node.children:
                alive.add(id(node))
        elif node.name in wanted:
            alive.add(id(node))
    out.root = _suppress_unary(out.root)
    out.history.append(f"pruned {len(removed)} taxa: {', '.join(removed)}")
    return out


def _parent_map(root: Node) -> dict[int, Node]:
    return {id(c): n for n in root.preorder() for c in n.children}


def _reverse_path(start: Node, parents: dict[int, Node]) -> None:
    """Make ``start`` the top of its tree by reversing every edge above it."""
    chain = [start]
    while id(chain[-1]) in parents:
        chain.append(parents[id(chain[-1])])
    edges = [(n.length, n.support_label) for n in chain[:-1]]
    for child, parent in pairwise(chain):
        parent.children.remove(child)
    for (length, support), (child, parent) in zip(edges, pairwise(chain), strict=True):
        child.children.append(parent)
        parent.length = length
        parent.support_label = support
    start.length = None
    start.support_label = None


def reroot_on_split(tree: PhyloTree, group: Iterable[str]) -> PhyloTree:
    """Root on the edge that separates ``group`` from all other taxa.

    Raises ``ValueError`` if no such edge exists. The edge is divided at its midpoint
    because topology alone does not say where along the edge the root lies.
    """
    out = tree.copy()
    target = frozenset(group)
    everything = out.taxa
    below: dict[int, frozenset[str]] = {}
    found: list[Node] = []
    for node in out.root.postorder():
        if node.children:
            tips = frozenset().union(*(below.pop(id(c)) for c in node.children))
        else:
            tips = frozenset([node.name or ""])
        below[id(node)] = tips
        if node is not out.root and tips in (target, everything - target):
            found.append(node)
    if not found:
        raise ValueError("group is not separated from the other taxa by a single edge")
    parents = _parent_map(out.root)
    node = found[-1]
    if parents[id(node)] is out.root and len(out.root.children) == 2:
        return out
    parent = parents[id(node)]
    half = None if node.length is None else node.length / 2
    support = node.support_label
    parent.children.remove(node)
    _reverse_path(parent, parents)
    parent.length = node.length = half
    parent.support_label = support if parent.children else None
    out.root = _suppress_unary(Node(children=[node, parent]))
    return out


def display_root_at_tip(tree: PhyloTree, taxon: str) -> PhyloTree:
    """Copy of the tree drawn from the node next to ``taxon``; for figures only.

    An artificial bifurcating root is dissolved first, so two files that encode the same
    unrooted tree with different roots are drawn identically.
    """
    out = tree.copy()
    root = out.root
    if len(root.children) == 2:
        inner = next((c for c in root.children if c.children), None)
        if inner is not None:
            other = next(c for c in root.children if c is not inner)
            other.length = add_lengths(other.length, inner.length)
            if other.children and other.support_label is None:
                other.support_label = inner.support_label
            root.children = [*inner.children, other]
    parents = _parent_map(root)
    leaf = next(n for n in root.leaves() if n.name == taxon)
    top = parents[id(leaf)]
    _reverse_path(top, parents)
    out.root = top
    return out
