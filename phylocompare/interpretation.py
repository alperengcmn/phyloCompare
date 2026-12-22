"""Plain-language statements derived from the results by fixed rules.

The sentences describe what was computed. They never say which tree is right, because no
distance between two trees can answer that.
"""

from __future__ import annotations

from phylocompare.bipartitions import ROOTED
from phylocompare.comparison import PairwiseResult
from phylocompare.multiple_comparison import MultipleResult


def _plural(n: int, noun: str) -> str:
    return f"{n} {noun}" + ("" if n == 1 else "s")


def interpret_pair(r: PairwiseResult) -> list[str]:
    rf, groups = r.rf, r.primary_groups
    counts, noun = groups.counts(), groups.kind
    out = []
    if rf.rf == 0:
        out.append(
            f"The two trees have the same {r.settings.mode} topology on {rf.n_taxa} taxa: every "
            f"non-trivial {noun} occurs in both (RF = 0)."
        )
    else:
        share = "" if rf.normalized is None else f", {rf.normalized:.1%} of the maximum"
        out.append(
            f"The {r.settings.mode} RF distance is {rf.rf} out of at most {rf.max_rf} for "
            f"{rf.n_taxa} taxa{share}. The trees share {_plural(rf.shared, noun)}; "
            f"{rf.unique_a} occur only in A and {rf.unique_b} only in B."
        )
        conflicts = counts["conflicting_A"] + counts["conflicting_B"]
        soft = counts["compatible_but_absent_A"] + counts["compatible_but_absent_B"]
        if conflicts == 0:
            out.append(
                f"None of the differing {noun}s contradict the other tree. The distance is due "
                "entirely to differences in resolution (polytomies), not to disagreement."
            )
        else:
            subject = f"All {rf.rf}" if conflicts == rf.rf else f"{conflicts} of the {rf.rf}"
            text = f"{subject} differing {noun}s contradict the other tree"
            if soft:
                text += f", while {soft} are merely unresolved in it"
            out.append(text + ".")
    if not (rf.fully_resolved_a and rf.fully_resolved_b):
        which = [
            n for n, full in (("A", rf.fully_resolved_a), ("B", rf.fully_resolved_b)) if not full
        ]
        subject = "Trees A and B are" if len(which) == 2 else f"Tree {which[0]} is"
        observed = (
            "undefined (neither tree has a non-trivial group)"
            if rf.normalized_by_splits is None
            else f"{rf.normalized_by_splits:.3f}"
        )
        out.append(
            f"{subject} not fully resolved, so the maximum of {rf.max_rf} cannot be reached and "
            "the normalized RF distance understates the difference. Relative to the groups "
            f"actually present it is {observed}."
        )
    if r.settings.mode == ROOTED and r.unrooted_rf is not None and rf.rf > 0:
        if r.unrooted_rf.rf == 0:
            out.append(
                "The unrooted topologies are identical (unrooted RF = 0). The trees differ only "
                "in the position of the root."
            )
        else:
            out.append(
                f"Ignoring the root, the RF distance is {r.unrooted_rf.rf} out of at most "
                f"{r.unrooted_rf.max_rf}. Rooted and unrooted values answer different questions "
                "and must not be mixed."
            )
    supported = [
        g
        for g in groups.records
        if g.relation == "conflicting" and (g.support_a is not None or g.support_b is not None)
    ]
    if supported:
        out.append(
            "Some conflicting groups carry support values (see the table). A conflict between "
            "weakly supported groups may reflect little more than estimation error."
        )
    w = r.weighted
    if w.available and w.weighted_rf is not None:
        text = f"The weighted RF distance is {w.weighted_rf:.6g}"
        if w.relative_weighted_rf is not None:
            text += f" ({w.relative_weighted_rf:.1%} of the summed length of both trees)"
        out.append(text + f" and the branch score distance is {w.branch_score:.6g}.")
        if rf.rf == 0 and w.weighted_rf > 0:
            out.append("The trees agree in topology but not in branch lengths.")
    else:
        out.append(f"Weighted distances were not computed: {w.reason}.")
    out.extend(f"Branch lengths: {text}." for text in r.branches.warnings)
    if not r.taxa.identical:
        removed = sum(len(v) for v in r.taxa.removed.values())
        out.append(
            f"The taxon sets differ. {_plural(removed, 'tip')} were pruned and all results refer "
            f"to the {len(r.taxa.shared)} shared taxa only."
        )
    for info in r.rooting:
        out.extend(f"{info.tree}: {text}." for text in info.warnings)
    return out


def interpret_many(r: MultipleResult) -> list[str]:
    n = len(r.names)
    summary = r.summary()["rf"]
    out = [
        f"{n} trees were compared on {len(r.taxa.shared)} taxa. The mean pairwise "
        f"{r.settings.mode} RF distance is {summary.mean:.2f} (median {summary.median:g}, range "
        f"{summary.minimum:g} to {summary.maximum:g}; maximum possible {r.max_rf})."
    ]
    repeated = [g for g in r.topology_groups if len(g) > 1]
    if repeated:
        text = "; ".join(" = ".join(g) for g in repeated)
        out.append(f"Trees with identical topology: {text}.")
    else:
        out.append("No two trees have the same topology.")
    everywhere = [f for f in r.frequencies if f["n_trees"] == n]
    noun = "clade" if r.settings.mode == ROOTED else "bipartition"
    out.append(
        f"Of {len(r.frequencies)} non-trivial {noun}s found in at least one tree, "
        f"{len(everywhere) or 'none'} occur in every tree."
    )
    k = len(set(r.clusters))
    out.append(
        f"Cutting the {r.settings.linkage}-linkage dendrogram of normalized RF distances at "
        f"{r.settings.cluster_threshold:g} gives {_plural(k, 'group')}. This threshold is a "
        "user setting and has no statistical meaning."
    )
    if any(not s.resolution or s.resolution < 1 for s in r.statistics):
        out.append(
            "At least one tree is not fully resolved. Its distances to other trees cannot reach "
            "the maximum, which can make it look closer than it is."
        )
    for key, reason in r.unavailable.items():
        out.append(f"The {key} matrix was not computed: {reason}.")
    if not r.taxa.identical:
        out.append(
            "The taxon sets differ. All trees were pruned to the taxa shared by every tree, and "
            "all results refer to these only."
        )
    for info in r.rooting:
        out.extend(f"{info.tree}: {text}." for text in info.warnings)
    return out
