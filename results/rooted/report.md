# rooted_position_1 versus rooted_position_2

PhyloCompare 1.0.0, 2026-12-22T00:00:00Z, rooted mode

## Summary

- The rooted RF distance is 2 out of at most 8 for 6 taxa, 25.0% of the maximum. The trees share 3 clades; 1 occur only in A and 1 only in B.
- All 2 differing clades contradict the other tree.

## Methodology

- Rooted mode: each internal node below the root defines a clade, the set of its descendant taxa. Clades with 2 to n-1 taxa are non-trivial. A fully resolved rooted tree has n-2 of them.
- The Robinson-Foulds (RF) distance is the number of non-trivial groups found in exactly one of the two trees, RF = \|S(A) \\ S(B)\| + \|S(B) \\ S(A)\| (Robinson & Foulds 1981).
- The normalized RF distance is RF / 2(n-2), the largest value two fully resolved trees can have. A second value, RF / (\|S(A)\| + \|S(B)\|), is relative to the groups the trees actually contain. Both agree for fully resolved trees.
- The weighted RF distance is the sum over all splits, terminal branches included, of the absolute difference in branch length; a split absent from a tree has length 0 there (Robinson & Foulds 1979). The branch score distance is the square root of the sum of squared differences (Kuhner & Felsenstein 1994).
- Weighted distances are not computed if any branch length is missing.
- Two groups conflict if they cannot occur in one tree. A group that is absent from the other tree without conflicting with it is only unresolved there.

## Input trees

| Tree | File | Format | Taxa | Rooting in file | Analysed as | Basis | SHA-256 |
|---|---|---|---:|---|---|---|---|
| rooted_position_1 | rooted_position_1.nwk | newick | 6 | rooted | rooted | declared in the file | 4c0ffeba5a81926acc3fa74172868178e35aa5a6ac3d6ae3f62136001a7d46f2 |
| rooted_position_2 | rooted_position_2.nwk | newick | 6 | rooted | rooted | declared in the file | ec4fe412b47327101876d3bf3e60ab2282f7ced53e27584481417c1e1e74418d |

All trees contain the same 6 taxa.

## Results

### Distances

| Quantity | Value |
|---|---:|
| RF distance (rooted) | 2 |
| Maximum RF for fully resolved trees | 8 |
| Normalized RF distance | 0.25 |
| RF relative to groups present | 0.25 |
| Unrooted RF distance, for reference | 0 of 6 |
| Weighted RF distance | 0.2 |
| Weighted RF relative to summed tree lengths | 0.1136 |
| Branch score distance | 0.1 |

![Side-by-side comparison](figures/side_by_side.png)

*Side-by-side comparison. Phylograms drawn to one common branch-length scale. Thick coloured branches mark clades found in one tree only. Lines in the middle join identical taxa; darker lines mark taxa in different rows. Branches of B were rotated to match A, which does not alter its topology.*

![Tree A: rooted_position_1](figures/tree_A.png)

*Tree A: rooted_position_1. Phylogram: horizontal distance is proportional to branch length, in the units of the input file.*

![Tree B: rooted_position_2](figures/tree_B.png)

*Tree B: rooted_position_2. Phylogram: horizontal distance is proportional to branch length, in the units of the input file.*

### Shared, unique and conflicting groups

![Shared and unique clades](figures/shared_unique_groups.png)

*Shared and unique clades. Each row is one non-trivial clade; filled dots are its members. Row names are the IDs used in the tables. 'conflict' means that the group contradicts the other tree; 'unresolved in other' means that the other tree has a polytomy there and does not contradict it.*

#### Clades (rooted)

| ID | Group | Found in | Relation to the other tree | Support A | Support B | Length A | Length B |
|---|---|---|---|---:|---:|---:|---:|
| S1 | Taxon_A, Taxon_B | A and B | present in both | n/a | n/a | 0.05 | 0.05 |
| S2 | Taxon_D, Taxon_E | A and B | present in both | n/a | n/a | 0.07 | 0.07 |
| S3 | Taxon_D, Taxon_E, Taxon_F | A and B | present in both | n/a | n/a | 0.05 | 0.1 |
| A1 | Taxon_A, Taxon_B, Taxon_C | A only | conflicting with B1 | n/a | n/a | 0.05 | n/a |
| B1 | Taxon_A, Taxon_B, Taxon_D, Taxon_E, Taxon_F | B only | conflicting with A1 | n/a | n/a | n/a | 0.05 |

#### Bipartitions (unrooted)

| ID | Group | Found in | Relation to the other tree | Support A | Support B | Length A | Length B |
|---|---|---|---|---:|---:|---:|---:|
| S1 | Taxon_A, Taxon_B \| Taxon_C, Taxon_D, Taxon_E, Taxon_F | A and B | present in both | n/a | n/a | 0.05 | 0.05 |
| S2 | Taxon_D, Taxon_E \| Taxon_A, Taxon_B, Taxon_C, Taxon_F | A and B | present in both | n/a | n/a | 0.07 | 0.07 |
| S3 | Taxon_A, Taxon_B, Taxon_C \| Taxon_D, Taxon_E, Taxon_F | A and B | present in both | n/a | n/a | 0.1 | 0.1 |

### Branch lengths

| Quantity | Value |
|---|---:|
| Shared branches measured in both trees | 9 |
| Mean difference (A - B) | -1.542e-18 |
| Mean absolute difference | 0.01111 |
| Median absolute difference | 0 |
| Largest absolute difference | 0.05 |
| Total length of A / total length of B | 1 |
| Pearson correlation | 0.7428 |
| Spearman correlation | 0.7115 |

![Branch lengths](figures/branch_lengths.png)

*Branch lengths. Left: empirical cumulative distribution of all branch lengths. Right: branches that induce the same split in both trees. Only these correspond to each other; lengths are comparable only if both trees use the same units.*

### Tree statistics

| Tree | Taxa | Internal nodes | Branches | Polytomies | Resolution | Total length | Mean length | Colless | Sackin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| rooted_position_1 | 6 | 5 | 10 | 0 | 1 | 0.88 | 0.088 | 2 | 16 |
| rooted_position_2 | 6 | 5 | 10 | 0 | 1 | 0.88 | 0.088 | 6 | 18 |

![Tree statistics](figures/tree_statistics.png)

*Tree statistics. Descriptive statistics of the analysed trees. Resolution is the number of non-trivial splits divided by n-3, so 1 means fully resolved. Root-to-tip distance appears only if all trees are rooted.*

## Interpretation

- The rooted RF distance is 2 out of at most 8 for 6 taxa, 25.0% of the maximum. The trees share 3 clades; 1 occur only in A and 1 only in B.
- All 2 differing clades contradict the other tree.
- The unrooted topologies are identical (unrooted RF = 0). The trees differ only in the position of the root.
- The weighted RF distance is 0.2 (11.4% of the summed length of both trees) and the branch score distance is 0.1.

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
phylocompare compare --tree1 data/example_trees/rooted_position_1.nwk --tree2 data/example_trees/rooted_position_2.nwk --mode rooted --output results/rooted --dpi 150
```

Python 3.12.3 on Linux x86_64, biopython 1.89, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, jinja2 3.1.6, typer 0.29.5, pyyaml 6.0.5.
