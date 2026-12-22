# Methodology

## 1. Reading

Newick and NEXUS files are read by a strict parser that reports line and column of an error.
Labels are kept exactly as written: underscores are not turned into spaces, and numeric tip labels
stay labels. An unquoted number after a closing parenthesis is taken as support of the branch
above that node. Composite labels such as `98.1/100` are kept as text.

`[&R]`, `[&U]`, `UTREE` and the phyloXML attribute `rooted` are the only accepted statements about
rooting. Everything else is recorded as "unspecified".

## 2. Validation

Unnamed and duplicate tips stop the analysis. Polytomies, single-child nodes, and missing, zero or
negative lengths are reported and do not stop it. An internal branch of length zero still counts
as a split, because the file asserts it. Collapse such branches beforehand if you consider them
unresolved.

## 3. Rooting

| Mode | Accepted trees |
|---|---|
| `unrooted` | all; the root position has no effect |
| `rooted` | outgroup supplied; or declared rooted; or undeclared with a bifurcating top node (with a warning); or `--assume-rooted` |

Trees declared unrooted, and undeclared trees with three or more branches at the top, are refused
in rooted mode. An outgroup must be separated from all other taxa by a single branch. The root is
placed at the midpoint of that branch. RF does not depend on this choice, but root-to-tip
distances and the two weighted terms at the root do. Support values move with their branches.

In unrooted mode the two branches at a bifurcating top node induce the same split. They are merged
into one: lengths are added, and if both carry support, the smaller value is kept.

## 4. Taxa

`strict` stops if the taxon sets differ. `intersection` prunes copies of the trees to the taxa
found in all of them. A node left with one child is removed and its length added to the child, so
path lengths between the remaining taxa do not change. If one of the lengths is missing, the sum
is missing too. In batch runs one common set is used for all pairs; otherwise the entries of a
matrix would refer to different problems.

Support values shown after pruning were estimated on the full tree and may not apply to the pruned
one.

Labels that differ only in case, spaces, underscores, hyphens or dots are listed as a hint. They
are never merged.

## 5. Comparison

Each group is an integer with one bit per taxon, so set operations are exact and involve no
floating-point numbers. Two clades are compatible if they are nested or disjoint. Two splits are
compatible if at least one of the four intersections of their sides is empty.

Every group found in only one tree is classified:

- **conflicting**: incompatible with at least one group of the other tree;
- **compatible but absent**: the other tree is unresolved there and does not contradict it.

Branch lengths are compared only between branches that induce the same group. Correlations are
descriptive. No p-values are given because branches of one tree are not independent.

## 6. Collections

Trees are clustered with average (default), complete or single linkage. Ward and centroid linkage
assume Euclidean distances and are not offered. The cophenetic correlation shows how well the
dendrogram represents the matrix. Groups at `cluster_threshold` always refer to the normalized RF
distance, whichever metric drives the dendrogram.

## 7. Drawing

A phylogram is drawn only if all lengths are present and non-negative. Otherwise a cladogram is
drawn, and labelled as such. In side-by-side views both trees share one scale unless one is more
than four times deeper than the other; the caption then says so. In unrooted mode both trees are
drawn from the same taxon, so that differences in the drawing reflect differences in topology and
not in the arbitrary root of the files.
