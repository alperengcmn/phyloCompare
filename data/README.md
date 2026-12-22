# Data

All trees here are synthetic. They were written by hand to have known relationships and do not
come from biological data. Their support values and branch lengths are made up as well.

`example_trees/`

| File | Construction |
|---|---|
| `reference.nwk` | Fully resolved, 12 taxa |
| `one_split_changed.nwk` | (A,B),C replaced by (A,C),B |
| `taxon_moved.nwk` | Taxon_J moved next to Taxon_C |
| `partly_unresolved.nwk` | Two groups of `reference.nwk` collapsed into polytomies |
| `distant_topology.nwk` | Shares no non-trivial split with `reference.nwk` |
| `rooted_position_1.nwk`, `rooted_position_2.nwk` | One unrooted tree with two different roots |
| `fewer_taxa.nwk` | 9 taxa, 8 of them shared with `reference.nwk` |
| `reference.nex` | NEXUS with TRANSLATE table and two unrooted trees |
| `rooted.phyloxml` | Rooted phyloXML tree with support values |

`validation/cases.json` holds pairs of small trees with distances derived by hand. The field
`why` gives the derivation. The test suite checks every case.
