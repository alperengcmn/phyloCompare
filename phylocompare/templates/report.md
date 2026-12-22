{% macro fig(key) %}
{% for f in r.figures if f.key == key %}
![{{ f.title|cell }}]({{ f.png }})

*{{ f.title|cell }}. {{ f.caption|cell }}*

{% endfor %}
{% endmacro %}
{% set c = r.configuration %}
{% set pair = r.analysis == "pairwise" %}
# {{ r.title|cell }}

PhyloCompare {{ r.software.version }}, {{ r.generated_at }}, {{ c.mode }} mode

## Summary

{% for t in r.interpretation[:2] %}
- {{ t|cell }}
{% endfor %}

## Methodology

{% for t in r.methodology %}
- {{ t|cell }}
{% endfor %}

## Input trees

| Tree | File | Format | Taxa | Rooting in file | Analysed as | Basis | SHA-256 |
|---|---|---|---:|---|---|---|---|
{% for i in r.inputs %}
{% set q = r.rooting[loop.index0] %}
| {{ i.name|cell }} | {{ i.file|cell }} | {{ i.format }}{{ " (" ~ i.compression ~ ")" if i.compression }} | {{ i.n_taxa }} | {{ q.declared }} | {{ q.analysed_as }} | {{ q.basis|cell }} | {{ i.sha256 or "n/a" }} |
{% endfor %}

{% if r.taxa.identical_taxon_sets %}
All trees contain the same {{ r.taxa.n_shared }} taxa.

{% else %}
The taxon sets differ. The comparison uses the {{ r.taxa.n_shared }} shared taxa. Removed from the copies used here:

{% for name, removed in r.taxa.removed_before_comparison.items() %}
- {{ name|cell }}: {{ removed|join(", ")|cell if removed else "none" }}
{% endfor %}
{% if r.taxa.possible_label_variants %}

Possibly the same taxon written differently (not merged): {% for v in r.taxa.possible_label_variants %}{{ v|join(" / ")|cell }}{{ "; " if not loop.last }}{% endfor %}

{% endif %}
{% endif %}

{% for i in r.inputs %}
{% for q in i.issues %}
- {{ i.name|cell }}, {{ q.severity }}: {{ q.message|cell }}
{% endfor %}
{% endfor %}

## Results

{% if pair %}
{% set rf = r.distances.robinson_foulds %}
{% set w = r.distances.weighted %}
### Distances

| Quantity | Value |
|---|---:|
| RF distance ({{ rf.mode }}) | {{ rf.rf }} |
| Maximum RF for fully resolved trees | {{ rf.max_rf }} |
| Normalized RF distance | {{ rf.normalized|num }} |
| RF relative to groups present | {{ rf.normalized_by_splits|num }} |
{% if r.distances.unrooted_robinson_foulds %}
| Unrooted RF distance, for reference | {{ r.distances.unrooted_robinson_foulds.rf }} of {{ r.distances.unrooted_robinson_foulds.max_rf }} |
{% endif %}
| Weighted RF distance | {{ w.weighted_rf|num(6) }} |
| Weighted RF relative to summed tree lengths | {{ w.relative_weighted_rf|num }} |
| Branch score distance | {{ w.branch_score|num(6) }} |

{% if not w.available %}
Weighted distances are not available: {{ w.reason|cell }}.

{% endif %}
{{ fig("side_by_side") }}
{{ fig("tree_A") }}
{{ fig("tree_B") }}
### Shared, unique and conflicting groups

{{ fig("shared_unique_groups") }}
{% for block in [r.clades, r.bipartitions] if block %}
#### {{ "Clades (rooted)" if block.kind == "clade" else "Bipartitions (unrooted)" }}

{% if block.records %}
| ID | Group | Found in | Relation to the other tree | Support A | Support B | Length A | Length B |
|---|---|---|---|---:|---:|---:|---:|
{% for g in block.records %}
| {{ g.id }} | {{ g.group|short|cell }} | {{ {"shared": "A and B", "unique_to_A": "A only", "unique_to_B": "B only"}[g.status] }} | {{ g.relation|replace("_", " ") }}{{ " with " ~ g.conflicts_with|join(", ")|short if g.conflicts_with }} | {{ g.support_a|num }} | {{ g.support_b|num }} | {{ g.length_a|num }} | {{ g.length_b|num }} |
{% endfor %}
{% else %}
Neither tree contains a non-trivial group.
{% endif %}

{% endfor %}
### Branch lengths

{% set b = r.branches %}
{% if b.n_measured %}
| Quantity | Value |
|---|---:|
| Shared branches measured in both trees | {{ b.n_measured }} |
| Mean difference (A - B) | {{ b.mean_difference|num }} |
| Mean absolute difference | {{ b.mean_absolute_difference|num }} |
| Median absolute difference | {{ b.median_absolute_difference|num }} |
| Largest absolute difference | {{ b.max_absolute_difference|num }} |
| Total length of A / total length of B | {{ b.total_length_ratio|num }} |
| Pearson correlation | {{ b.pearson_r|num }} |
| Spearman correlation | {{ b.spearman_rho|num }} |

{% else %}
No shared branch has a length in both trees.

{% endif %}
{{ fig("branch_lengths") }}
{% else %}
### Distance matrices

{{ fig("rf_heatmap") }}
{{ fig("similarity_matrix") }}
{% if r.tree_names|length > 20 %}
Matrices of more than 20 trees are not printed here. See `tables/matrix_*.csv`.

{% else %}
{% for key, matrix in r.distance_matrices.items() %}
#### {{ {"rf": "RF distance", "nrf": "Normalized RF distance", "wrf": "Weighted RF distance", "bsd": "Branch score distance"}[key] }}

| |{% for n in r.tree_names %} {{ n|cell }} |{% endfor %}

|---|{% for n in r.tree_names %}---:|{% endfor %}

{% for row in matrix %}
| {{ r.tree_names[loop.index0]|cell }} |{% for v in row %} {{ v|num }} |{% endfor %}

{% endfor %}

{% endfor %}
{% endif %}
### Distance summary

| Metric | Mean | Median | Minimum | Maximum |
|---|---:|---:|---:|---:|
{% for key, d in r.distance_summary.items() %}
| {{ key }} | {{ d.mean|num }} | {{ d.median|num }} | {{ d.minimum|num }} | {{ d.maximum|num }} |
{% endfor %}

### Groups of trees

{{ fig("dendrogram") }}
| Tree | Cluster | Mean {{ r.metric_label }} to the others |
|---|---:|---:|
{% for name in r.tree_names %}
| {{ name|cell }} | {{ r.cluster_assignment[name] }} | {{ r.mean_distance_per_tree[name]|num }} |
{% endfor %}

### Frequency of each {{ r.group_kind }}

| Group | Trees | Frequency |
|---|---:|---:|
{% for g in r.group_frequencies[:50] %}
| {{ g.group|short|cell }} | {{ g.n_trees }} | {{ g.frequency|num }} |
{% endfor %}

{{ fig("branch_lengths") }}
{% endif %}
### Tree statistics

| Tree | Taxa | Internal nodes | Branches | Polytomies | Resolution | Total length | Mean length | Colless | Sackin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{% for s in r.tree_statistics %}
| {{ s.name|cell }} | {{ s.n_taxa }} | {{ s.n_internal_nodes }} | {{ s.n_branches }} | {{ s.n_polytomies }} | {{ s.resolution|num }} | {{ s.total_length|num }} | {{ s.mean_branch_length|num }} | {{ s.colless_index|num }} | {{ s.sackin_index|num }} |
{% endfor %}

{{ fig("tree_statistics") }}
## Interpretation

{% for t in r.interpretation %}
- {{ t|cell }}
{% endfor %}

## Limitations

{% for t in r.limitations %}
- {{ t }}
{% endfor %}

## References

{% for t in r.references %}
- {{ t }}
{% endfor %}

## Reproducibility

{% if r.reproducibility.command %}
```
{{ r.reproducibility.command }}
```

{% endif %}
Python {{ r.reproducibility.environment.python }} on {{ r.reproducibility.environment.platform }}{% for k, v in r.reproducibility.environment.dependencies.items() %}, {{ k }} {{ v }}{% endfor %}.
