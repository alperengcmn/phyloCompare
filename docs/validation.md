# Validation

## Hand-derived cases

`data/validation/cases.json` contains nine pairs of small trees with derivations. They cover equal
trees, one changed split, no shared split, rooted against unrooted mode, a polytomy, the
one-taxon-to-maximum case, and weighted distances including a root that divides a branch.

## Independent libraries

`python scripts/cross_validate.py 1000` generates random pairs with 4 to 40 taxa and compares RF,
weighted RF and branch score with DendroPy, and RF with scikit-bio if installed. Branch lengths are
multiples of 1/64, which binary floating point represents exactly.

Result with DendroPy 5.1.3 and scikit-bio 0.7.4:

```text
compared with: DendroPy, scikit-bio (RF only)
unrooted  polytomies=0.0: 1000 pairs agree (988 with RF > 0)
unrooted  polytomies=0.4: 1000 pairs agree (993 with RF > 0)
rooted    polytomies=0.0: 1000 pairs agree (1000 with RF > 0)
rooted    polytomies=0.4: 1000 pairs agree (1000 with RF > 0)
```

The test suite repeats a smaller version with DendroPy.

## Differences in conventions

The numbers agree when the same question is asked. Defaults differ, as observed with the versions
above:

| Situation | PhyloCompare | DendroPy 5.1.3 | scikit-bio 0.7.4 |
|---|---|---|---|
| Rooting | chosen with `--mode`; the file must support it | from `[&R]`/`[&U]` in the file; no statement is treated as unrooted | argument `rooted`; by default inferred from the trees |
| Some lengths missing | weighted metrics unavailable unless `--missing-lengths zero` | missing length on an internal branch counted as 0 | not examined |
| All lengths missing | weighted metrics unavailable | raises `ValueError` | not examined |
| Different taxa | stops, or prunes on request and lists the taxa | not checked by the function; result depends on the taxon namespace | `compare_rfd` ignores taxa not shared, without a message |

## Properties

Tests on random trees also check that all three distances are symmetric, zero for identical trees
and satisfy the triangle inequality; that re-rooting never changes the unrooted splits or their
lengths; and that pruning preserves path lengths between the remaining taxa.
