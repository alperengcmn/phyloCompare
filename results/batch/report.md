# Comparison of 5 trees

PhyloCompare 1.0.0, 2026-12-22T00:00:00Z, unrooted mode

## Summary

- 5 trees were compared on 12 taxa. The mean pairwise unrooted RF distance is 9.80 (median 8, range 2 to 18; maximum possible 18).
- No two trees have the same topology.

## Methodology

- Unrooted mode: each branch divides the taxa into two sets, a bipartition or split. Splits with at least two taxa on both sides are non-trivial. A fully resolved unrooted tree has n-3 of them. The position of the root in the file is ignored, and the two branches at a bifurcating top node count as one.
- The Robinson-Foulds (RF) distance is the number of non-trivial groups found in exactly one of the two trees, RF = \|S(A) \\ S(B)\| + \|S(B) \\ S(A)\| (Robinson & Foulds 1981).
- The normalized RF distance is RF / 2(n-3), the largest value two fully resolved trees can have. A second value, RF / (\|S(A)\| + \|S(B)\|), is relative to the groups the trees actually contain. Both agree for fully resolved trees.
- The weighted RF distance is the sum over all splits, terminal branches included, of the absolute difference in branch length; a split absent from a tree has length 0 there (Robinson & Foulds 1979). The branch score distance is the square root of the sum of squared differences (Kuhner & Felsenstein 1994).
- Weighted distances are not computed if any branch length is missing.
- Two groups conflict if they cannot occur in one tree. A group that is absent from the other tree without conflicting with it is only unresolved there.
- Trees were clustered by average linkage. The groups come from the normalized RF distances, the dendrogram from the selected metric (rf).

## Input trees

| Tree | File | Format | Taxa | Rooting in file | Analysed as | Basis | SHA-256 |
|---|---|---|---:|---|---|---|---|
| reference | reference.nwk | newick | 12 | unspecified | unrooted | root position ignored | abf234e0973c091f40803230e9c8303751517caf2bcd09b55ca64fc55f96a556 |
| one_split_changed | one_split_changed.nwk | newick | 12 | unspecified | unrooted | root position ignored | 64449518e25b0494376b65ecd97f72c38a80760ded38eddc72b9c148970dec61 |
| taxon_moved | taxon_moved.nwk | newick | 12 | unspecified | unrooted | root position ignored | 93801f32b3fb0727c939a0e3c734f201a5fc0d4d9e402cb425d4bc074f2d48f6 |
| partly_unresolved | partly_unresolved.nwk | newick | 12 | unspecified | unrooted | root position ignored | e3dfc4b38ce0dc785d2c70f76b6b512305461f13a2c7c937d1aebba483940bb8 |
| distant_topology | distant_topology.nwk | newick | 12 | unspecified | unrooted | root position ignored | 5aedb56a3397fa6460096c01dd7c3a50463dc5773563d4f5f2661a3fdf437660 |

All trees contain the same 12 taxa.

- reference, info: the file does not state whether the tree is rooted (the top node has 3 children)
- one_split_changed, info: the file does not state whether the tree is rooted (the top node has 3 children)
- taxon_moved, info: the file does not state whether the tree is rooted (the top node has 3 children)
- partly_unresolved, warning: the tree is not fully resolved (polytomies: 2)
- partly_unresolved, info: the file does not state whether the tree is rooted (the top node has 3 children)
- distant_topology, info: the file does not state whether the tree is rooted (the top node has 3 children)

## Results

### Distance matrices

![RF distance matrix](figures/rf_heatmap.png)

*RF distance matrix. Pairwise unrooted RF distances on 12 taxa. The colour scale ends at 18, the maximum for fully resolved trees. Trees are ordered as in the dendrogram.*

![Tree similarity matrix](figures/similarity_matrix.png)

*Tree similarity matrix. Similarity is 1 minus the normalized RF distance: 1 for identical topologies, 0 for fully resolved trees without a common non-trivial group.*

#### RF distance

| | reference | one_split_changed | taxon_moved | partly_unresolved | distant_topology |
|---|---:|---:|---:|---:|---:|
| reference | 0 | 2 | 6 | 2 | 18 |
| one_split_changed | 2 | 0 | 8 | 2 | 18 |
| taxon_moved | 6 | 8 | 0 | 8 | 18 |
| partly_unresolved | 2 | 2 | 8 | 0 | 16 |
| distant_topology | 18 | 18 | 18 | 16 | 0 |

#### Normalized RF distance

| | reference | one_split_changed | taxon_moved | partly_unresolved | distant_topology |
|---|---:|---:|---:|---:|---:|
| reference | 0 | 0.1111 | 0.3333 | 0.1111 | 1 |
| one_split_changed | 0.1111 | 0 | 0.4444 | 0.1111 | 1 |
| taxon_moved | 0.3333 | 0.4444 | 0 | 0.4444 | 1 |
| partly_unresolved | 0.1111 | 0.1111 | 0.4444 | 0 | 0.8889 |
| distant_topology | 1 | 1 | 1 | 0.8889 | 0 |

#### Weighted RF distance

| | reference | one_split_changed | taxon_moved | partly_unresolved | distant_topology |
|---|---:|---:|---:|---:|---:|
| reference | 0 | 0.209 | 0.417 | 0.209 | 1.066 |
| one_split_changed | 0.209 | 0 | 0.548 | 0.246 | 1.041 |
| taxon_moved | 0.417 | 0.548 | 0 | 0.564 | 1.049 |
| partly_unresolved | 0.209 | 0.246 | 0.564 | 0 | 0.983 |
| distant_topology | 1.066 | 1.041 | 1.049 | 0.983 | 0 |

#### Branch score distance

| | reference | one_split_changed | taxon_moved | partly_unresolved | distant_topology |
|---|---:|---:|---:|---:|---:|
| reference | 0 | 0.06733 | 0.1393 | 0.07857 | 0.245 |
| one_split_changed | 0.06733 | 0 | 0.155 | 0.08376 | 0.2432 |
| taxon_moved | 0.1393 | 0.155 | 0 | 0.1652 | 0.238 |
| partly_unresolved | 0.07857 | 0.08376 | 0.1652 | 0 | 0.2373 |
| distant_topology | 0.245 | 0.2432 | 0.238 | 0.2373 | 0 |

### Distance summary

| Metric | Mean | Median | Minimum | Maximum |
|---|---:|---:|---:|---:|
| rf | 9.8 | 8 | 2 | 18 |
| nrf | 0.5444 | 0.4444 | 0.1111 | 1 |
| wrf | 0.6332 | 0.556 | 0.209 | 1.066 |
| bsd | 0.1653 | 0.1601 | 0.06733 | 0.245 |

### Groups of trees

![Hierarchical clustering of the trees](figures/dendrogram.png)

*Hierarchical clustering of the trees. Clustering of the trees by RF distance with average linkage. Cophenetic correlation: 0.994. This dendrogram groups trees by similarity. It is not a phylogeny.*

| Tree | Cluster | Mean RF distance to the others |
|---|---:|---:|
| reference | 1 | 7 |
| one_split_changed | 1 | 7.5 |
| taxon_moved | 1 | 10 |
| partly_unresolved | 1 | 7 |
| distant_topology | 2 | 17.5 |

### Frequency of each bipartition

| Group | Trees | Frequency |
|---|---:|---:|
| Taxon_D, Taxon_E \| Taxon_A, Taxon_B, Taxon_C, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 4 | 0.8 |
| Taxon_H, Taxon_I \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_J, Taxon_K, Taxon_L | 4 | 0.8 |
| Taxon_K, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J | 4 | 0.8 |
| Taxon_D, Taxon_E, Taxon_F, Taxon_G \| Taxon_A, Taxon_B, Taxon_C, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 4 | 0.8 |
| Taxon_F, Taxon_G \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 3 | 0.6 |
| Taxon_A, Taxon_B, Taxon_C \| Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 3 | 0.6 |
| Taxon_J, Taxon_K, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I | 3 | 0.6 |
| Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G | 3 | 0.6 |
| Taxon_A, Taxon_B \| Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 2 | 0.4 |
| Taxon_A, Taxon_C \| Taxon_B, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_A, Taxon_H \| Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_B, Taxon_K \| Taxon_A, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_J, Taxon_L | 1 | 0.2 |
| Taxon_C, Taxon_G \| Taxon_A, Taxon_B, Taxon_D, Taxon_E, Taxon_F, Taxon_H, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_C, Taxon_J \| Taxon_A, Taxon_B, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_D, Taxon_J \| Taxon_A, Taxon_B, Taxon_C, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_I, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_J, Taxon_K | 1 | 0.2 |
| Taxon_A, Taxon_E, Taxon_H \| Taxon_B, Taxon_C, Taxon_D, Taxon_F, Taxon_G, Taxon_I, Taxon_J, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_F, Taxon_I, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_G, Taxon_H, Taxon_J, Taxon_K | 1 | 0.2 |
| Taxon_A, Taxon_B, Taxon_C, Taxon_J \| Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_K, Taxon_L | 1 | 0.2 |
| Taxon_B, Taxon_D, Taxon_J, Taxon_K \| Taxon_A, Taxon_C, Taxon_E, Taxon_F, Taxon_G, Taxon_H, Taxon_I, Taxon_L | 1 | 0.2 |
| Taxon_H, Taxon_I, Taxon_K, Taxon_L \| Taxon_A, Taxon_B, Taxon_C, Taxon_D, Taxon_E, Taxon_F, Taxon_G, Taxon_J | 1 | 0.2 |
| Taxon_C, Taxon_F, Taxon_G, Taxon_I, Taxon_L \| Taxon_A, Taxon_B, Taxon_D, Taxon_E, Taxon_H, Taxon_J, Taxon_K | 1 | 0.2 |

![Branch length distributions](figures/branch_lengths.png)

*Branch length distributions. Dots are individual branches; boxes show median and quartiles, whiskers the most extreme values within 1.5 interquartile ranges. Comparable only if all trees use the same units.*

### Tree statistics

| Tree | Taxa | Internal nodes | Branches | Polytomies | Resolution | Total length | Mean length | Colless | Sackin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| reference | 12 | 10 | 21 | 0 | 1 | 2.415 | 0.115 | n/a | n/a |
| one_split_changed | 12 | 10 | 21 | 0 | 1 | 2.38 | 0.1133 | n/a | n/a |
| taxon_moved | 12 | 10 | 21 | 0 | 1 | 2.368 | 0.1128 | n/a | n/a |
| partly_unresolved | 12 | 8 | 19 | 2 | 0.7778 | 2.412 | 0.1269 | n/a | n/a |
| distant_topology | 12 | 10 | 21 | 0 | 1 | 2.291 | 0.1091 | n/a | n/a |

![Tree statistics](figures/tree_statistics.png)

*Tree statistics. Descriptive statistics of the analysed trees. Resolution is the number of non-trivial splits divided by n-3, so 1 means fully resolved. Root-to-tip distance appears only if all trees are rooted.*

## Interpretation

- 5 trees were compared on 12 taxa. The mean pairwise unrooted RF distance is 9.80 (median 8, range 2 to 18; maximum possible 18).
- No two trees have the same topology.
- Of 22 non-trivial bipartitions found in at least one tree, none occur in every tree.
- Cutting the average-linkage dendrogram of normalized RF distances at 0.5 gives 2 groups. This threshold is a user setting and has no statistical meaning.
- At least one tree is not fully resolved. Its distances to other trees cannot reach the maximum, which can make it look closer than it is.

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
phylocompare batch --input data/example_trees/reference.nwk --input data/example_trees/one_split_changed.nwk --input data/example_trees/taxon_moved.nwk --input data/example_trees/partly_unresolved.nwk --input data/example_trees/distant_topology.nwk --output results/batch --dpi 150
```

Python 3.12.3 on Linux x86_64, biopython 1.89, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, jinja2 3.1.6, typer 0.29.5, pyyaml 6.0.5.
