# Metrics

Notation: $n$ is the number of taxa, $S(T)$ the set of non-trivial groups of tree $T$, and
$w_T(s)$ the length of the branch of $T$ that induces split $s$, with $w_T(s) = 0$ if $s$ is not
in $T$.

## Groups

| | Unrooted mode | Rooted mode |
|---|---|---|
| Group | bipartition: the two sides of a branch | clade: all descendants of a node |
| Non-trivial if | both sides have at least 2 taxa | it has 2 to $n-1$ taxa |
| Number in a resolved tree | $n-3$ | $n-2$ |
| Minimum number of taxa | 4 | 3 |

## Robinson-Foulds distance

$$RF(A,B) = |S(A) \setminus S(B)| + |S(B) \setminus S(A)|$$

Robinson and Foulds (1981). RF is a metric: it is zero only for equal topologies, symmetric, and
satisfies the triangle inequality. Some programs report half this value; PhyloCompare reports the
full symmetric difference.

## Normalized RF

| Field | Definition | Meaning |
|---|---|---|
| `normalized` | $RF / 2(n-3)$ unrooted, $RF / 2(n-2)$ rooted | Fraction of the maximum for two resolved trees |
| `normalized_by_splits` | $RF / (\lvert S(A)\rvert + \lvert S(B)\rvert)$ | Fraction of the groups present that are not shared |

They are equal if both trees are fully resolved. With polytomies the first cannot reach 1 and
understates the difference; the second is undefined if neither tree has a non-trivial group.
Always say which one you report. `similarity` is $1 - $ `normalized`.

## Weighted RF and branch score distance

$$wRF(A,B) = \sum_{s} |w_A(s) - w_B(s)| \qquad BSD(A,B) = \sqrt{\sum_{s} (w_A(s) - w_B(s))^2}$$

Weighted RF goes back to Robinson and Foulds (1979), the branch score distance to Kuhner and
Felsenstein (1994). The sums run over all splits of either tree. Terminal branches are included.
Some programs leave them out, which gives smaller values.

- **Incompatible splits.** A split found in one tree only contributes its full length (squared
  for BSD).
- **Missing lengths.** By default the metric is not computed and the reason is reported. With
  `--missing-lengths zero` they count as 0, which is noted in the report.
- **Units.** Both trees must use the same units. The program warns if the total lengths differ by
  more than a factor of 3. This threshold is a convention of this program.
- **Negative lengths.** They enter the sums as they are.

`relative_weighted_rf` is $wRF / (\sum_s w_A(s) + \sum_s w_B(s))$, between 0 and 1 for
non-negative lengths. It is a descriptive ratio defined by this program.

`--length-scaling total` divides all lengths by the total length of their tree first. The result
then compares relative branch lengths. This is preprocessing offered by this program and not
part of the published metrics.

## Tree statistics

| Statistic | Definition | Reported for |
|---|---|---|
| Resolution | non-trivial splits / $(n-3)$ | all trees with at least 4 taxa |
| Sackin index | sum over tips of the number of internal nodes above them (Sackin 1972) | rooted trees |
| Colless index | sum over internal nodes of the difference in tip number between both children (Colless 1982) | rooted, strictly bifurcating trees |
| Colless, normalized | Colless index / $((n-1)(n-2)/2)$ | as above |
| Cherries | internal nodes whose children are exactly two tips | rooted trees |
| Root-to-tip distance | sum of branch lengths from the top node to a tip | trees with all lengths; meaningful only if rooted |

## References

The full list with DOIs is in the [README](../README.md#references).
