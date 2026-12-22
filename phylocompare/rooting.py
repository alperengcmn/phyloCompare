"""Decide whether, and on what evidence, a tree may be analysed as rooted."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass
from typing import Any

from phylocompare.bipartitions import ROOTED
from phylocompare.errors import RootingError
from phylocompare.tree import PhyloTree, Rooting, reroot_on_split


@dataclass(frozen=True)
class RootingInfo:
    tree: str
    declared: str
    evidence: str
    top_node_children: int
    analysed_as: str
    basis: str
    outgroup: tuple[str, ...]
    warnings: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["outgroup"], data["warnings"] = list(self.outgroup), list(self.warnings)
        return data


def root_with_outgroup(tree: PhyloTree, outgroup: Sequence[str]) -> PhyloTree:
    """Root on the edge between a user-supplied outgroup and all other taxa."""
    group = set(outgroup)
    unknown = sorted(group - tree.taxa)
    if unknown:
        raise RootingError(f"{tree.name}: outgroup taxa not in the tree: {', '.join(unknown)}")
    if len(group) >= tree.n_taxa:
        raise RootingError(f"{tree.name}: the outgroup cannot contain every taxon")
    try:
        rooted = reroot_on_split(tree, group)
    except ValueError as exc:
        raise RootingError(
            f"{tree.name}: the outgroup ({', '.join(sorted(group))}) is not separated from the "
            "remaining taxa by a single branch, so it cannot define a root"
        ) from exc
    rooted.rooting = Rooting.ROOTED
    rooted.rooting_evidence = f"outgroup supplied by the user: {', '.join(sorted(group))}"
    rooted.history.append("rooted on the outgroup branch; that branch was divided at its midpoint")
    return rooted


def prepare_rooting(
    tree: PhyloTree, mode: str, outgroup: Sequence[str] = (), assume_rooted: bool = False
) -> tuple[PhyloTree, RootingInfo]:
    """Return the tree to analyse and a record of why it may be treated that way.

    In rooted mode a tree is accepted if an outgroup is given, if the file declares it
    rooted, if its undeclared top node is bifurcating (with a warning), or if the user
    insists through ``assume_rooted``. Anything else is refused. An outgroup is never
    guessed.
    """
    declared, evidence = tree.rooting, tree.rooting_evidence
    degree = tree.root_degree
    warnings: list[str] = []
    if outgroup:
        tree = root_with_outgroup(tree, outgroup)
        basis = "outgroup"
    elif mode != ROOTED:
        basis = "root position ignored"
    elif declared is Rooting.ROOTED:
        basis = "declared in the file"
    elif assume_rooted:
        basis = "asserted by the user (--assume-rooted)"
        warnings.append("the top node was taken as the root at the user's request")
        tree = tree.copy()
        tree.rooting, tree.rooting_evidence = Rooting.ROOTED, basis
    elif declared is Rooting.UNSPECIFIED and degree == 2:
        basis = "presumed from a bifurcating top node"
        warnings.append(
            "the file does not say whether the tree is rooted; its bifurcating top node was "
            "taken as the root. Many programs write arbitrary roots this way"
        )
    else:
        why = (
            f"is declared unrooted ({evidence})"
            if declared is Rooting.UNROOTED
            else f"has a top node with {degree} children and no rooting statement, the usual "
            "notation for an unrooted tree"
        )
        raise RootingError(
            f"{tree.name} {why}. Use --mode unrooted, supply --outgroup, or state "
            "--assume-rooted if the top node really is the root"
        )
    return tree, RootingInfo(
        tree=tree.name,
        declared=declared.value,
        evidence=evidence,
        top_node_children=degree,
        analysed_as=mode,
        basis=basis,
        outgroup=tuple(sorted(outgroup)),
        warnings=tuple(warnings),
    )
