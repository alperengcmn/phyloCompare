# Interpreting the results

## What a distance tells you

RF counts groups on which two trees differ. It does not say which tree is better, why they differ,
or whether the difference is significant.

| Observation | Reasonable reading | Not justified |
|---|---|---|
| RF = 0 | Same topology on these taxa | Both trees are correct |
| Small RF | Few groups differ | The differences are unimportant |
| RF at maximum | No non-trivial group is shared | The trees have nothing in common |
| Rooted RF > 0, unrooted RF = 0 | Only the root differs | The relationships conflict |
| Only "compatible but absent" groups | One tree is less resolved | The trees disagree |

## One taxon can cause the maximum distance

In the caterpillar tree `(L1,(L2,(L3,(L4,(L5,L6)))))`, moving `L1` next to `L6` changes all three
splits. RF is then 6, the maximum for six taxa, although the other five taxa keep their order. This
case is part of the test suite. If you see a large RF, look at the side-by-side figure for a single
long crossing line. Smith (2020) discusses this weakness and generalized metrics.

## Check the support of conflicting groups

RF treats a group with 30% bootstrap support like one with 100%. The group tables list both values.
Conflict between well supported groups deserves an explanation, such as different gene histories,
model misspecification or contamination. Conflict between weakly supported groups often does not.

Support measures are not interchangeable. Bootstrap proportions, ultrafast bootstrap values,
SH-aLRT and posterior probabilities have different scales and thresholds.

## Branch lengths

Compare lengths only if both trees use the same unit. Trees from maximum likelihood usually give
expected substitutions per site, dated trees give time, parsimony trees may give numbers of changes.
Different alignments, partitions or models also change lengths without any change in topology.
`--length-scaling total` removes a global factor but cannot make different units equivalent.

## Different taxa

With `--taxa intersection` you compare what the trees say about the shared taxa. A taxon that was
removed may have influenced how the others were placed when the tree was estimated, so this is not
the same as re-estimating the trees with fewer taxa.

## Collections of trees

Clusters show which analyses gave similar topologies. They do not show that a cluster is right:
analyses that share an alignment or a model can share its errors. Group frequencies are support
values only if the collection is a bootstrap or posterior sample.

## Testing topologies

To ask whether the data reject a topology, use a likelihood-based topology test on the alignment.
PhyloCompare never sees the alignment and performs no such test.
