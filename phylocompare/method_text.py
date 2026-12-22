"""Methodology, limitations and references shown in the reports."""

from __future__ import annotations

from phylocompare.bipartitions import ROOTED
from phylocompare.settings import Settings

REFERENCES = [
    "Colless DH (1982). Review of 'Phylogenetics: the theory and practice of phylogenetic "
    "systematics'. Systematic Zoology 31(1):100-104. doi:10.2307/2413420",
    "Kuhner MK, Felsenstein J (1994). A simulation comparison of phylogeny algorithms under "
    "equal and unequal evolutionary rates. Molecular Biology and Evolution 11(3):459-468. "
    "doi:10.1093/oxfordjournals.molbev.a040126",
    "Robinson DF, Foulds LR (1979). Comparison of weighted labelled trees. In: Horadam AF, "
    "Wallis WD (eds) Combinatorial Mathematics VI. Lecture Notes in Mathematics 748. Springer. "
    "doi:10.1007/BFb0102690",
    "Robinson DF, Foulds LR (1981). Comparison of phylogenetic trees. Mathematical Biosciences "
    "53(1-2):131-147. doi:10.1016/0025-5564(81)90043-2",
    "Sackin MJ (1972). 'Good' and 'bad' phenograms. Systematic Biology 21(2):225-226. "
    "doi:10.1093/sysbio/21.2.225",
    "Smith MR (2020). Information theoretic generalized Robinson-Foulds metrics for comparing "
    "phylogenetic trees. Bioinformatics 36(20):5007-5013. doi:10.1093/bioinformatics/btaa614",
]


def methodology(settings: Settings, multiple: bool) -> list[str]:
    rooted = settings.mode == ROOTED
    if rooted:
        groups = (
            "Rooted mode: each internal node below the root defines a clade, the set of its "
            "descendant taxa. Clades with 2 to n-1 taxa are non-trivial. A fully resolved "
            "rooted tree has n-2 of them."
        )
    else:
        groups = (
            "Unrooted mode: each branch divides the taxa into two sets, a bipartition or split. "
            "Splits with at least two taxa on both sides are non-trivial. A fully resolved "
            "unrooted tree has n-3 of them. The position of the root in the file is ignored, "
            "and the two branches at a bifurcating top node count as one."
        )
    top = "2(n-2)" if rooted else "2(n-3)"
    out = [
        groups,
        "The Robinson-Foulds (RF) distance is the number of non-trivial groups found in exactly "
        "one of the two trees, RF = |S(A) \\ S(B)| + |S(B) \\ S(A)| (Robinson & Foulds 1981).",
        f"The normalized RF distance is RF / {top}, the largest value two fully resolved trees "
        "can have. A second value, RF / (|S(A)| + |S(B)|), is relative to the groups the trees "
        "actually contain. Both agree for fully resolved trees.",
        "The weighted RF distance is the sum over all splits, terminal branches included, of the "
        "absolute difference in branch length; a split absent from a tree has length 0 there "
        "(Robinson & Foulds 1979). The branch score distance is the square root of the sum of "
        "squared differences (Kuhner & Felsenstein 1994).",
        (
            "Weighted distances are not computed if any branch length is missing."
            if settings.missing_lengths == "unavailable"
            else "Missing branch lengths were treated as 0 at the user's request."
        ),
        "Two groups conflict if they cannot occur in one tree. A group that is absent from the "
        "other tree without conflicting with it is only unresolved there.",
    ]
    if settings.length_scaling == "total":
        out.append(
            "Before computing weighted distances, branch lengths were divided by the total "
            "length of their tree. This rescaling is not part of the published metrics."
        )
    if settings.taxa == "intersection":
        out.append(
            "Trees were pruned to their shared taxa. Nodes left with one child were removed and "
            "their branch lengths added, which preserves path lengths between the kept taxa."
        )
    if settings.outgroup:
        out.append(
            "Trees were rooted on the branch leading to the user-supplied outgroup. This branch "
            "was divided at its midpoint, a convention that affects root-to-tip distances."
        )
    if multiple:
        out.append(
            f"Trees were clustered by {settings.linkage} linkage. The groups come from the "
            "normalized RF distances, the dendrogram from the selected metric "
            f"({settings.metric})."
        )
    return out


LIMITATIONS = [
    "RF counts differing groups without grading them. Moving a single taxon to a distant place "
    "can change many groups and even reach the maximum distance.",
    "RF takes few distinct values and saturates quickly, so two pairs with equal RF can differ "
    "in very different ways. Smith (2020) discusses alternatives, which are not implemented "
    "here.",
    "RF ignores branch support. A weakly supported group counts as much as a strongly supported "
    "one.",
    "Branch-length-aware distances are meaningful only if both trees use the same units. This "
    "cannot be verified from the files.",
    "A small distance shows that two trees are similar. It does not show that either is correct. "
    "Trees from the same data can share the same systematic error.",
    "Rooted results are only as good as the root. The program does not infer or test roots.",
    "No statistical test of topologies is performed. Whether data reject a topology has to be "
    "tested with the alignment, for example by a likelihood-based topology test.",
]
