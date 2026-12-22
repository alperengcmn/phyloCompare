# reference versus fewer_taxa

PhyloCompare 1.0.0, 2026-12-22T00:00:00Z, unrooted mode

## Summary

- The two trees have the same unrooted topology on 8 taxa: every non-trivial bipartition occurs in both (RF = 0).
- The weighted RF distance is 0.14 (4.3% of the summed length of both trees) and the branch score distance is 0.0951315.

## Methodology

- Unrooted mode: each branch divides the taxa into two sets, a bipartition or split. Splits with at least two taxa on both sides are non-trivial. A fully resolved unrooted tree has n-3 of them. The position of the root in the file is ignored, and the two branches at a bifurcating top node count as one.
- The Robinson-Foulds (RF) distance is the number of non-trivial groups found in exactly one of the two trees, RF = \|S(A) \\ S(B)\| + \|S(B) \\ S(A)\| (Robinson & Foulds 1981).
- The normalized RF distance is RF / 2(n-3), the largest value two fully resolved trees can have. A second value, RF / (\|S(A)\| + \|S(B)\|), is relative to the groups the trees actually contain. Both agree for fully resolved trees.
- The weighted RF distance is the sum over all splits, terminal branches included, of the absolute difference in branch length; a split absent from a tree has length 0 there (Robinson & Foulds 1979). The branch score distance is the square root of the sum of squared differences (Kuhner & Felsenstein 1994).
- Weighted distances are not computed if any branch length is missing.
- Two groups conflict if they cannot occur in one tree. A group that is absent from the other tree without conflicting with it is only unresolved there.
- Trees were pruned to their shared taxa. Nodes left with one child were removed and their branch lengths added, which preserves path lengths between the kept taxa.

## Input trees

| Tree | File | Format | Taxa | Rooting in file | Analysed as | Basis | SHA-256 |
|---|---|---|---:|---|---|---|---|
| reference | reference.nwk | newick | 12 | unspecified | unrooted | root position ignored | abf234e0973c091f40803230e9c8303751517caf2bcd09b55ca64fc55f96a556 |
| fewer_taxa | fewer_taxa.nwk | newick | 9 | unspecified | unrooted | root position ignored | 360031b35db58e4e1156a2bfc4c06d7a135815f6b1cf3df0d5b3a355629f4a62 |

The taxon sets differ. The comparison uses the 8 shared taxa. Removed from the copies used here:

- reference: Taxon_G, Taxon_I, Taxon_J, Taxon_L
- fewer_taxa: Taxon_X

- reference, info: the file does not state whether the tree is rooted (the top node has 3 children)
- fewer_taxa, info: the file does not state whether the tree is rooted (the top node has 3 children)

## Results

### Distances

| Quantity | Value |
|---|---:|
| RF distance (unrooted) | 0 |
| Maximum RF for fully resolved trees | 10 |
| Normalized RF distance | 0 |
| RF relative to groups present | 0 |
| Weighted RF distance | 0.14 |
| Weighted RF relative to summed tree lengths | 0.04281 |
| Branch score distance | 0.0951315 |

![Side-by-side comparison](figures/side_by_side.png)

*Side-by-side comparison. Phylograms drawn to one common branch-length scale. Thick coloured branches mark splits found in one tree only. Lines in the middle join identical taxa; darker lines mark taxa in different rows. Branches of B were rotated to match A, which does not alter its topology.*

![Tree A: reference](figures/tree_A.png)

*Tree A: reference. Phylogram: horizontal distance is proportional to branch length, in the units of the input file. The comparison is unrooted. The tree is drawn from the node next to Taxon_A for display only, which does not imply a root. Numbers at nodes are the support labels of the input.*

![Tree B: fewer_taxa](figures/tree_B.png)

*Tree B: fewer_taxa. Phylogram: horizontal distance is proportional to branch length, in the units of the input file. The comparison is unrooted. The tree is drawn from the node next to Taxon_A for display only, which does not imply a root. Numbers at nodes are the support labels of the input.*

### Shared, unique and conflicting groups

![Shared and unique bipartitions](figures/shared_unique_groups.png)

*Shared and unique bipartitions. Each row is one non-trivial bipartition; filled dots are its members (the smaller side of the split, all open dots forming the other side). Row names are the IDs used in the tables. 'conflict' means that the group contradicts the other tree; 'unresolved in other' means that the other tree has a polytomy there and does not contradict it.*

#### Bipartitions (unrooted)

| ID | Group | Found in | Relation to the other tree | Support A | Support B | Length A | Length B |
|---|---|---|---|---:|---:|---:|---:|
| S1 | Taxon_A, Taxon_B \| Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_H, Taxon_K | A and B | present in both | 98 | 98 | 0.05 | 0.05 |
| S2 | Taxon_D, Taxon_E \| Taxon_A, Taxon_B, Taxon_C, Taxon_F, Taxon_H, Taxon_K | A and B | present in both | 88 | 88 | 0.06 | 0.06 |
| S3 | Taxon_H, Taxon_K \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F | A and B | present in both | 90 | 90 | 0.065 | 0.065 |
| S4 | Taxon_A, Taxon_B, Taxon_C \| Taxon_D, Taxon_E, Taxon_F, Taxon_H, Taxon_K | A and B | present in both | 91 | 91 | 0.075 | 0.075 |
| S5 | Taxon_D, Taxon_E, Taxon_F \| Taxon_A, Taxon_B, Taxon_C, Taxon_H, Taxon_K | A and B | present in both | 72 | 72 | 0.03 | 0.03 |

### Branch lengths

| Quantity | Value |
|---|---:|
| Shared branches measured in both trees | 13 |
| Mean difference (A - B) | 0.01077 |
| Mean absolute difference | 0.01077 |
| Median absolute difference | 0 |
| Largest absolute difference | 0.085 |
| Total length of A / total length of B | 1.089 |
| Pearson correlation | 0.9733 |
| Spearman correlation | 0.9945 |

![Branch lengths](figures/branch_lengths.png)

*Branch lengths. Left: empirical cumulative distribution of all branch lengths. Right: branches that induce the same split in both trees. Only these correspond to each other; lengths are comparable only if both trees use the same units.*

### Tree statistics

| Tree | Taxa | Internal nodes | Branches | Polytomies | Resolution | Total length | Mean length | Colless | Sackin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| reference | 8 | 6 | 13 | 0 | 1 | 1.705 | 0.1312 | n/a | n/a |
| fewer_taxa | 8 | 6 | 13 | 0 | 1 | 1.565 | 0.1204 | n/a | n/a |

![Tree statistics](figures/tree_statistics.png)

*Tree statistics. Descriptive statistics of the analysed trees. Resolution is the number of non-trivial splits divided by n-3, so 1 means fully resolved. Root-to-tip distance appears only if all trees are rooted.*

## Interpretation

- The two trees have the same unrooted topology on 8 taxa: every non-trivial bipartition occurs in both (RF = 0).
- The weighted RF distance is 0.14 (4.3% of the summed length of both trees) and the branch score distance is 0.0951315.
- The trees agree in topology but not in branch lengths.
- The taxon sets differ. 5 tips were pruned and all results refer to the 8 shared taxa only.

## Limitations

- RF counts differing groups without grading them. Moving a single taxon to a distant place can change many groups and even reach the maximum distance.
- RF takes few distinct values and saturates quickly, so two pairs with equal RF can differ in very different ways. Smith (2020) discusses alternatives, which are not implemented here.
- RF ignores branch support. A weakly supported group counts as much as a strongly supported one.
- Branch-length-aware distances are meaningful only if both trees use the same units. This cannot be verified from the files.
- A small distance shows that two trees are similar. It does not show that either is correct. Trees from the same data can share the same systematic error.
- Rooted results are only as good as the root. The program does not infer or test roots.
- No statistical test of topologies is performed. Whether data reject a topology has to be tested with the alignment, for example by a likelihood-based topology test.

## References

- Colless DH (1982). Review of 'Phylogenetics: the theory and practice of phylogenetic systematics'. Systematic Zoology 31(1):100-104. doi:10.2307/2413420
- Kuhner MK, Felsenstein J (1994). A simulation comparison of phylogeny algorithms under equal and unequal evolutionary rates. Molecular Biology and Evolution 11(3):459-468. doi:10.1093/oxfordjournals.molbev.a040126
- Robinson DF, Foulds LR (1979). Comparison of weighted labelled trees. In: Horadam AF, Wallis WD (eds) Combinatorial Mathematics VI. Lecture Notes in Mathematics 748. Springer. doi:10.1007/BFb0102690
- Robinson DF, Foulds LR (1981). Comparison of phylogenetic trees. Mathematical Biosciences 53(1-2):131-147. doi:10.1016/0025-5564(81)90043-2
- Sackin MJ (1972). 'Good' and 'bad' phenograms. Systematic Biology 21(2):225-226. doi:10.1093/sysbio/21.2.225
- Smith MR (2020). Information theoretic generalized Robinson-Foulds metrics for comparing phylogenetic trees. Bioinformatics 36(20):5007-5013. doi:10.1093/bioinformatics/btaa614

## Reproducibility

```
phylocompare compare --tree1 data/example_trees/reference.nwk --tree2 data/example_trees/fewer_taxa.nwk --taxa intersection --output results/different_taxa --dpi 150
```

Python 3.12.3 on Linux x86_64, biopython 1.89, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, jinja2 3.1.6, typer 0.29.5, pyyaml 6.0.5.
