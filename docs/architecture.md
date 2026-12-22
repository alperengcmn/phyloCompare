# Architecture

Dependencies point in one direction: CLI, then reporting and visualization, then comparison, then
analysis modules, then the tree model.

| Module | Responsibility |
|---|---|
| `tree.py` | Nodes, traversal, pruning, re-rooting, Newick output. No I/O |
| `parser.py` | Newick, NEXUS, phyloXML, compression, format detection |
| `validation.py` | Structural checks |
| `taxa.py` | Taxon policies and pruning report |
| `rooting.py` | Whether and why a tree may be treated as rooted |
| `bipartitions.py` | Splits and clades as bit masks, compatibility |
| `rf_distance.py`, `weighted_distance.py` | Metrics |
| `clade_analysis.py`, `branch_analysis.py`, `statistics.py` | Detailed comparison |
| `comparison.py` | Complete pairwise analysis |
| `clustering.py`, `multiple_comparison.py` | Complete analysis of a collection |
| `interpretation.py`, `method_text.py` | Rule-based sentences, methods, references |
| `visualization.py` | Figures; computes no results |
| `reporting.py`, `templates/` | One result dictionary rendered as JSON, CSV, HTML, Markdown |
| `settings.py`, `config/default.yaml` | Configuration |
| `utils.py`, `errors.py`, `cli.py` | Provenance, exit codes, command line |

## Decisions

**Own Newick/NEXUS parser.** A comparison depends on details that general parsers handle loosely:
truncated files, rooting statements, and numbers that may be labels or support. The parser is
strict about all three. Tests compare it with Biopython on random trees. phyloXML goes through
Biopython.

**Own RF implementation, checked against DendroPy.** Counting splits is little code. Writing it
here gives explicit control over rooting, missing lengths and conflict classification. DendroPy is
a development dependency used for validation, which keeps the check independent.

**No ETE Toolkit, no Seaborn.** The required figures need only Matplotlib. This avoids a second
tree library with its own rooting conventions.

**Templates and configuration inside the package.** The original layout had them at the top level.
Inside `phylocompare/` they are part of the wheel and are found after `pip install`.

**Iterative traversal.** Unbalanced trees with thousands of levels do not reach the recursion limit.

**Immutability.** Parsed trees are never changed. Pruning and rooting return copies with a history
that is written to `results.json`.
