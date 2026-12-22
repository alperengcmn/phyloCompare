<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/banner_dark.svg">
  <img src="docs/images/banner_light.svg" alt="PhyloCompare. See where evolutionary trees agree, and where they do not. Two facing trees with one taxon changing its place." width="100%">
</picture>

<p align="center">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-257de0" alt="License: MIT"></a>
  <img src="https://img.shields.io/badge/python-3.11%20%7C%203.12%20%7C%203.13-257de0" alt="Python 3.11, 3.12, 3.13">
  <img src="https://img.shields.io/badge/input-Newick%20%7C%20NEXUS%20%7C%20phyloXML-566472" alt="Input: Newick, NEXUS, phyloXML">
  <img src="https://img.shields.io/badge/output-HTML%20%7C%20Markdown%20%7C%20JSON%20%7C%20CSV-566472" alt="Output: HTML, Markdown, JSON, CSV">
</p>

<p align="center">
  <a href="#quick-start"><b>Quick start</b></a> ·
  <a href="#installation">Installation</a> ·
  <a href="#visualization-gallery">Gallery</a> ·
  <a href="#the-methods">Methods</a> ·
  <a href="#scientific-interpretation">Interpretation</a> ·
  <a href="docs/validation.md">Validation</a> ·
  <a href="#citation">Citation</a>
</p>

<!-- After publishing, add the live CI badge:
[![tests](https://github.com/<YOUR-GITHUB-USERNAME>/PhyloCompare/actions/workflows/tests.yml/badge.svg)](https://github.com/<YOUR-GITHUB-USERNAME>/PhyloCompare/actions)
-->

# PhyloCompare

A command-line tool and Python library for comparing phylogenetic trees. It measures how far trees are
apart, shows **which groups cause the distance**, and writes a report you can hand to someone else.

## Can you trust your eyes?

Each pair shows two trees. **Which pair disagrees about evolution?**

![Pair 1: two trees of six primates with very different layouts. Pair 2: two trees with the same layout in which Gorilla and Chimpanzee have changed places.](docs/images/puzzle.png)

<details>
<summary><b>Show the answer</b></summary>

<br>

**Pair 2.** Chimpanzee and Gorilla have changed places, so the right tree makes Gorilla the closest relative
of Human. Rooted RF distance: **2 of 8**.

The trees of **pair 1 are identical**. Branches were rotated around their nodes, which changes the drawing
and nothing else. Rooted RF distance: **0**.

Pair 1 and the left tree of pair 2 show the accepted relationships. The right tree of pair 2 was altered for
this example.

</details>

Drawings mislead in both directions. That is why trees are compared by the groups they contain.

## A number is not enough

The Robinson-Foulds distance counts groups that only one of two trees has. Both comparisons below give
**RF = 2**, and they mean opposite things:

![Left: a solid blue and a solid orange branch mark two groups that contradict each other. Right: two dashed blue branches mark groups that the other tree leaves unresolved.](docs/images/same_number.png)

| | Left | Right |
|---|---|---|
| What happened | G and H are sisters in one tree and not in the other | The second tree does not resolve E, F, G and H |
| Biological reading | The trees **contradict** each other | One tree **has less information** |
| PhyloCompare calls it | `conflicting` (solid line) | `compatible_but_absent` (dashed line) |

PhyloCompare makes this distinction for every group, in every report.

## What do you want to know?

| Your question | Command | Where to look |
|---|---|---|
| Do my ML and Bayesian trees agree? | `compare` | Conflicting groups and their support in both trees |
| Did one taxon jump? | `compare` | Side-by-side figure: one long crossing line |
| Do the trees differ, or only their roots? | `compare --mode rooted` | Rooted and unrooted RF next to each other |
| My trees have different taxa. What now? | `compare --taxa intersection` | List of removed taxa |
| Which of my gene trees tell the same story? | `batch` | Clustering and identical topologies |
| Are branch lengths comparable? | `compare --metric wrf` | Branch length section and unit warning |
| Is this tree file even valid? | `validate` | Messages with line and column |

## Quick start

Compare two trees:

```bash
phylocompare compare \
  --tree1 data/example_trees/reference.nwk \
  --tree2 data/example_trees/taxon_moved.nwk \
  --output results/my_first_run \
  --mode unrooted \
  --metric rf \
  --format all
```

```text
A  reference
B  taxon_moved
12 taxa, unrooted comparison

RF distance: 6
  RF                  6 of at most 18
  normalized RF       0.333333
  weighted RF         0.417
  branch score        0.139345
  shared bipartitions 6
  only in A / only in B  3 / 3
  of these in conflict   3 / 3
```

Open `results/my_first_run/report.html` in a browser and you see this:

![Two trees face each other. Coloured branches mark splits found in only one of them, and a crossing line shows that Taxon_J has moved.](docs/images/side_by_side.png)

`Taxon_J` was moved, and that alone replaces 3 of the 9 splits. Grey branches agree, coloured ones do not.

> [!NOTE]
> The trees in `data/` are synthetic and were built to have known differences. They are not biological
> results.

<details>
<summary><b>More examples: rooting, outgroups, different taxa, NEXUS, many trees</b></summary>

<br>

```bash
# Check files before using them
phylocompare validate --input data/example_trees

# Rooted comparison of trees that declare their root
phylocompare compare --tree1 data/example_trees/rooted_position_1.nwk \
  --tree2 data/example_trees/rooted_position_2.nwk --mode rooted --output results/roots

# Root both trees on an outgroup that you choose
phylocompare compare --tree1 data/example_trees/reference.nwk \
  --tree2 data/example_trees/taxon_moved.nwk --mode rooted \
  --outgroup Taxon_H,Taxon_I --output results/outgroup

# Trees with different taxa: compare the shared ones
phylocompare compare --tree1 data/example_trees/reference.nwk \
  --tree2 data/example_trees/fewer_taxa.nwk --taxa intersection --output results/shared_taxa

# Two trees from one NEXUS file
phylocompare compare --tree1 data/example_trees/reference.nex --index1 1 \
  --tree2 data/example_trees/reference.nex --index2 2 --output results/nexus

# Several trees at once
phylocompare batch --input data/example_trees/reference.nwk \
  --input data/example_trees/one_split_changed.nwk \
  --input data/example_trees/distant_topology.nwk --output results/several

# Statistics and drawings of single trees
phylocompare summarize --input data/example_trees/reference.nwk
phylocompare visualize --input data/example_trees/rooted.phyloxml --output results/drawings
```

</details>

## Installation

PhyloCompare needs Python 3.11 or newer. It has no compiled code of its own and its dependencies
provide packages for Linux, Windows and macOS, including Apple Silicon.

Get the source first. Replace the placeholder with the account that hosts the repository:

```text
git clone https://github.com/<YOUR-GITHUB-USERNAME>/PhyloCompare.git
cd PhyloCompare
```

### pip

```text
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
python -m pip install .
```

### Conda

```text
conda env create -f environment.yml
conda activate phylocompare
python -m pip install --no-deps .
```

Check the installation with `phylocompare --version`.

## Features

- **Distances:** Robinson-Foulds (RF), normalized RF, weighted RF, branch score distance.
- **Rooted and unrooted modes** that are never mixed. A tree that is not known to be rooted is not
  silently analysed as rooted.
- **Clades and bipartitions:** shared, conflicting or only unresolved, with support values and branch
  lengths from both trees.
- **Taxon check** before every comparison. Differing taxon sets stop the analysis unless you ask for
  pruning, and removed taxa are listed.
- **Branch lengths:** comparison of corresponding branches, with a warning if scales differ strongly.
- **Collections of trees:** distance and similarity matrices, clustering, identical topologies, group
  frequencies.
- **Strict input checks** with line and column numbers for malformed trees.
- **Figures** as PNG and SVG. Phylograms and cladograms are labelled as such.
- **Validated** with hand-derived cases and against independent libraries ([details](docs/validation.md)).

### Supported formats

| Format | Extensions | Rooting read from |
|---|---|---|
| Newick | `.nwk`, `.newick` | `[&R]`, `[&U]` |
| NEXUS | `.nex`, `.nexus` | `[&R]`, `[&U]`, `UTREE` |
| phyloXML | `.phyloxml` | attribute `rooted` |

Any of these may be compressed as `.gz`, `.bz2` or `.xz`. For other names, such as `.treefile` from
IQ-TREE or `RAxML_bestTree.*`, the format is detected from the content. NEXUS `TRANSLATE` tables and
files with several trees are supported.

## Visualization gallery

| | |
|---|---|
| ![Heatmap of pairwise RF distances between five trees](docs/images/rf_heatmap.png) **RF distance matrix** | ![Heatmap of pairwise similarity between five trees](docs/images/similarity_matrix.png) **Similarity matrix** |
| ![Dendrogram that groups five trees by RF distance](docs/images/dendrogram.png) **Clustering of trees** | ![Phylogram of twelve taxa with support values and scale bar](docs/images/tree.png) **Single tree** |

![Bars comparing internal nodes, polytomies, resolution, total length and mean branch length](docs/images/tree_statistics.png)

All images come from the programs in [`scripts/`](scripts), drawn by PhyloCompare itself. In phylograms, horizontal distance is
proportional to branch length. If lengths are missing or negative, a cladogram is drawn and labelled
"topology only".

### HTML report

![Top of the HTML report with key figures, interpretation and side-by-side trees](docs/images/report_preview.png)

The report is a single file with embedded figures. It loads nothing from the network and also works on
small screens and in print. Complete examples are in [`results/`](results).

## The methods

The essentials are here. Definitions, edge cases and design decisions are in
[docs/methodology.md](docs/methodology.md) and [docs/metrics.md](docs/metrics.md).

### Workflow

```mermaid
flowchart TD
    A[Tree files] --> B[Strict parsing]
    B --> C{Valid tree?}
    C -- no --> X[Stop with explanation]
    C -- yes --> D{Mode}
    D -- unrooted --> F[Ignore root position]
    D -- rooted --> E{Root justified?}
    E -- no --> X
    E -- yes --> F2[Use declared root or outgroup]
    F --> G{Same taxa?}
    F2 --> G
    G -- no, strict --> X
    G -- no, intersection --> H[Prune copies and list removed taxa]
    G -- yes --> I[Extract splits or clades]
    H --> I
    I --> J[RF and normalized RF]
    I --> K[Weighted RF and branch score]
    I --> L[Shared, conflicting, unresolved groups]
    I --> M[Corresponding branch lengths]
    J & K & L & M --> N[HTML, Markdown, JSON, CSV, figures]
```

### Robinson-Foulds distance

Removing a branch from a tree divides its taxa into two sets, a **bipartition** or **split**. In a
rooted tree, each internal node defines a **clade**, the set of its descendants. Splits with a single
taxon on one side, and clades with one or all taxa, occur in every tree. They are trivial and not
counted.

With $S(T)$ as the set of non-trivial splits (unrooted) or clades (rooted) of tree $T$, the
Robinson-Foulds distance [[4]](#references) is

$$RF(A,B) = |S(A) \setminus S(B)| + |S(B) \setminus S(A)|$$

**Example.** `((A,B),C,(D,E))` has the splits AB|CDE and DE|ABC. `((A,C),B,(D,E))` has AC|BDE and
DE|ABC. One split is shared, one is unique to each tree, so $RF = 1 + 1 = 2$.

Two fully resolved trees with the same $n$ taxa have at most this distance:

| Mode | Groups per tree | Maximum RF |
|---|---:|---:|
| Unrooted | $n-3$ | $2(n-3)$ |
| Rooted | $n-2$ | $2(n-2)$ |

Some programs report half the symmetric difference. PhyloCompare reports the full value.

### Normalized RF distance

$$nRF(A,B) = \frac{RF(A,B)}{2(n-3)} \text{ (unrooted)} \qquad nRF(A,B) = \frac{RF(A,B)}{2(n-2)} \text{ (rooted)}$$

It is 0 for equal topologies and 1 if two resolved trees share nothing. With polytomies the maximum
cannot be reached and nRF understates the difference. The report therefore also gives

$$\frac{RF(A,B)}{|S(A)| + |S(B)|}$$

which refers to the groups actually present. Both values are equal for fully resolved trees.

### Weighted comparison

Let $w_T(s)$ be the length of the branch that induces split $s$ in $T$, and 0 if $T$ lacks $s$. The
sums run over all splits of either tree, terminal branches included.

| Metric | Definition | Source |
|---|---|---|
| Weighted RF | $\sum_s \lvert w_A(s) - w_B(s) \rvert$ | Robinson and Foulds 1979 [[3]](#references) |
| Branch score distance | $\sqrt{\sum_s (w_A(s) - w_B(s))^2}$ | Kuhner and Felsenstein 1994 [[2]](#references) |

- **Assumption:** both trees use the same units, for example substitutions per site.
- **Incompatible splits** contribute their full length.
- **Missing lengths** make both metrics unavailable, and the reason is reported. `--missing-lengths
  zero` counts them as 0 at your request.
- **`--length-scaling total`** divides by total tree length first. This is an option of this program and
  not part of the published metrics.


### Rooted and unrooted comparison

The files `rooted_position_1.nwk` and `rooted_position_2.nwk` contain one unrooted tree with two
different roots:

| Mode | RF | Maximum | Reading |
|---|---:|---:|---|
| Unrooted | 0 | 6 | The branching pattern is identical |
| Rooted | 2 | 8 | One clade in each tree is absent from the other, because the root differs |

Both numbers are correct answers to different questions. In rooted mode the unrooted value is shown for
reference.

Many programs write a root into the file without having estimated one. Rooted mode therefore accepts a
tree only if

1. you give an `--outgroup`, or
2. the file declares the tree rooted, or
3. the file says nothing and the top node has two children (accepted with a warning), or
4. you insist with `--assume-rooted`.

> [!IMPORTANT]
> Outgroups are never guessed. One that is not separated from the other taxa by a single branch is refused.

### Taxon compatibility

Taxon sets are compared first. With `--taxa strict`, the default, any difference stops the analysis and
the taxa are named. With `--taxa intersection`, copies of the trees are pruned to the shared taxa:

```text
warning: reference: pruned 4 taxa not shared by all: Taxon_G, Taxon_I, Taxon_J, Taxon_L
warning: fewer_taxa: pruned 1 taxa not shared by all: Taxon_X
```

Path lengths between the remaining taxa are preserved, and input files are never changed. Labels such as
`Mus_musculus` and `Mus musculus` are pointed out as possible variants and not merged. At least 4 shared
taxa are needed in unrooted and 3 in rooted mode, because smaller trees have only one topology.

### Clade and bipartition analysis

![Rows are bipartitions and columns are taxa. Grey rows occur in both trees, blue ones only in A, orange ones only in B.](docs/images/shared_unique_groups.png)

A group found in one tree only is either

- **conflicting:** it cannot occur in the other tree together with that tree's groups, or
- **compatible but absent:** the other tree has a polytomy there and does not contradict it.

RF counts both the same way, but they mean different things: disagreement in the first case, missing
information in the second. Tables list the members, support values, branch lengths and conflicting
partners of each group.

### Branch length analysis

![Left: cumulative distribution of branch lengths in both trees. Right: lengths of corresponding branches plotted against each other.](docs/images/branch_lengths.png)

Lengths are compared only between branches that induce the same split. Reported are absolute, signed and
relative differences, total length ratio, and Pearson and Spearman correlation. Correlations come without
p-values because branches of one tree are not independent. If total lengths differ by more than a factor
of 3, the report asks you to check the units.

### Multiple tree comparison

```bash
phylocompare batch \
  --input data/example_trees/reference.nwk \
  --input data/example_trees/one_split_changed.nwk \
  --input data/example_trees/taxon_moved.nwk \
  --input data/example_trees/partly_unresolved.nwk \
  --input data/example_trees/distant_topology.nwk \
  --output results/my_batch
```

```text
5 trees, 12 taxa, unrooted
5 distinct topologies

metric         mean     median        min        max
rf              9.8          8          2         18
nrf        0.544444   0.444444   0.111111          1
wrf          0.6332      0.556      0.209      1.066
bsd        0.165266   0.160098  0.0673276   0.244961
```

This suits trees of the same taxa from different genes, models or programs. All pairs are compared on one
common taxon set. The result contains distance matrices for every metric, a similarity matrix, trees with
identical topology, clusters, and the frequency of each group.

## Scientific interpretation

> [!WARNING]
> RF = 0 means equal topology. It does not mean that either tree is correct. Trees from the same data can
> share the same error.

- Look at conflicting groups before looking at the number, and check their support in both trees.
- A large RF can be caused by one misplaced taxon. The side-by-side figure shows this as one long crossing
  line.
- If only the rooted distance is above 0, the trees differ in the root and not in the branching pattern.
- Clusters of trees show similar results, not correct ones.

More in [docs/scientific_interpretation.md](docs/scientific_interpretation.md).

## Command line

| Command | Purpose |
|---|---|
| `compare` | Compare two trees and write a report |
| `batch` | Compare all trees in several files, folders or multi-tree files |
| `summarize` | Print statistics of each tree, optionally as JSON |
| `visualize` | Draw trees as PNG and SVG |
| `validate` | Check files and list problems |

`phylocompare --help` and `phylocompare <command> --help` list everything. Main options:

| Option | Commands | Meaning |
|---|---|---|
| `--tree1`, `--tree2` | compare | Trees A and B |
| `--index1`, `--index2` | compare | Tree number if a file holds several |
| `--input`, `-i` | all others | File or folder, repeatable |
| `--output`, `-o` | all but validate | Result folder |
| `--mode` | compare, batch | `unrooted` (default) or `rooted` |
| `--metric` | compare, batch | Headline metric: `rf` (default), `nrf`, `wrf`, `bsd`. The others are reported too |
| `--format` | compare, batch | `all` (default) or a list such as `html,json` |
| `--taxa` | compare, batch | `strict` (default) or `intersection` |
| `--outgroup` | compare, batch | Comma-separated taxa that define the root |
| `--assume-rooted` | compare, batch | Accept the top node as root |
| `--missing-lengths` | compare, batch | `unavailable` (default) or `zero` |
| `--length-scaling` | compare, batch | `none` (default) or `total` |
| `--linkage`, `--cluster-threshold` | batch | Clustering method and cut |
| `--layout` | visualize | `auto`, `phylogram` or `cladogram` |
| `--config` | compare, batch | YAML file with settings |
| `--dpi` | compare, batch, visualize | PNG resolution |

<details>
<summary><b>Exit codes for scripts</b></summary>

<br>

| Code | Meaning |
|---:|---|
| 0 | Success |
| 1 | Unexpected error |
| 2 | Wrong option or configuration |
| 3 | File cannot be read or parsed |
| 4 | Tree is invalid, for example duplicate taxa |
| 5 | Taxon sets do not allow the comparison |
| 6 | Tree cannot be treated as rooted |
| 7 | Requested metric cannot be computed |

</details>

## Configuration

All settings and their explanations are in
[`phylocompare/config/default.yaml`](phylocompare/config/default.yaml). Put the ones you want to change
into your own file:

```yaml
mode: rooted
metric: nrf
taxa: intersection
outgroup: [Taxon_H, Taxon_I]
formats: [html, json]
```

Pass it with `--config my_settings.yaml`. Command-line options take precedence over the file, and the
file over the defaults. Unknown keys are an error.

## Use from Python

```python
from phylocompare.comparison import compare_pair
from phylocompare.parser import read_tree
from phylocompare.settings import load_settings

result = compare_pair(
    read_tree("data/example_trees/reference.nwk"),
    read_tree("data/example_trees/one_split_changed.nwk"),
    load_settings(overrides={"mode": "unrooted"}),
)
print(result.rf.rf, result.rf.max_rf)  # 2 18
for group in result.bipartitions.select(relation="conflicting"):
    print(group.status, group.members)
```

## Output files

```text
results/my_first_run/
├── report.html        complete report
├── report.md          the same content as Markdown
├── results.json       all results, settings and provenance
├── figures/           every figure as PNG and SVG
└── tables/            CSV files: groups, branches, statistics, matrices
```

`results.json` is meant for scripts. An excerpt:

```json
{
  "mode": "unrooted",
  "n_taxa": 12,
  "rf": 6,
  "shared": 6,
  "unique_a": 3,
  "unique_b": 3,
  "max_rf": 18,
  "normalized": 0.3333333333333333
}
```

## Known limitations

- RF does not grade differences, saturates quickly and ignores support. Generalized metrics
  [[6]](#references) address this and are not implemented here.
- Units of branch lengths cannot be verified from tree files.
- Topologies are not tested statistically. That requires the alignment and a likelihood-based test.
- Phylogenetic networks and trees with repeated taxon labels, such as multi-copy gene trees, are not
  supported.
- Only the first support value in phyloXML and plain numeric labels in Newick are used as numbers.
  Composite labels such as `98.1/100` are shown and not evaluated. BEAST-style annotations are not
  interpreted, and the report says so.
- Tip labels are omitted in figures with more than 200 taxa.
- Characters missing from the figure font, such as Chinese or Japanese, appear as boxes in figures. Tables and
  reports show them correctly.
- Images may differ slightly between Matplotlib versions. Numbers do not depend on it.

## Reproducibility

Each report records the command, all settings, SHA-256 checksums of the input files, and the versions of
Python and all dependencies. No step uses random numbers. With `SOURCE_DATE_EPOCH` set, which fixes the
timestamp, repeated runs in the same environment give identical files; the test suite checks this.

`requirements-lock.txt` lists the versions used for the files in `results/`.

## Testing

```text
python -m pip install -e ".[dev]"
pytest --cov=phylocompare --cov-report=term-missing
ruff check .
ruff format --check .
mypy phylocompare
python scripts/cross_validate.py 1000
```

The tests cover hand-derived distances, properties such as the triangle inequality, malformed input,
figures, reports and all commands with their exit codes. The commands and the Python example in this README
are executed as part of the suite.

RF, weighted RF and branch score agree with DendroPy on 4,000 random tree pairs, and RF also with
scikit-bio. [docs/validation.md](docs/validation.md) gives the output and explains where the conventions of
these libraries differ.

## Project structure

```mermaid
flowchart LR
    CLI[cli] --> CMP[comparison<br/>multiple_comparison]
    CLI --> REP[reporting]
    CLI --> VIS[visualization]
    REP --> INT[interpretation<br/>method_text]
    CMP --> CORE[rf_distance<br/>weighted_distance<br/>clade_analysis<br/>branch_analysis<br/>statistics<br/>clustering]
    CMP --> PREP[validation<br/>rooting<br/>taxa]
    CORE --> SPL[bipartitions]
    SPL --> TREE[tree]
    PREP --> TREE
    PAR[parser] --> TREE
    CLI --> PAR
```

```text
PhyloCompare/
├── phylocompare/        package, with templates/ and config/
├── tests/               test suite
├── data/                synthetic example trees and validation cases
├── results/             example output
├── docs/                methodology, metrics, interpretation, validation, architecture
├── scripts/             example generation and cross-validation
└── .github/workflows/   continuous integration
```

[docs/architecture.md](docs/architecture.md) describes each module and the reasons for the design.

## Dependencies

| Package | Used for |
|---|---|
| Biopython | phyloXML |
| NumPy, SciPy | statistics, clustering |
| pandas | tables |
| Matplotlib | figures |
| Jinja2 | reports |
| Typer | command line |
| PyYAML | configuration |

Development only: DendroPy, pytest, pytest-cov, Ruff, mypy, build. scikit-bio is optional for
`scripts/cross_validate.py`.

## Citation

Citation data are in [`CITATION.cff`](CITATION.cff). Please also cite the papers that define the metrics
you report. No DOI has been assigned yet.

## License

[MIT](LICENSE)

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Report security problems as described in
[SECURITY.md](SECURITY.md).

## Roadmap

Ideas for later versions, none of which exist yet:

- Generalized RF metrics
- Quartet distance
- Consensus trees from a collection
- Support threshold below which branches are collapsed before the comparison

## Author

Alperen Göçmen, Department of Molecular Biology and Genetics, Uşak Üniversitesi

## References

1. Colless DH (1982). Review of "Phylogenetics: the theory and practice of phylogenetic systematics".
   *Systematic Zoology* 31(1):100-104. [doi:10.2307/2413420](https://doi.org/10.2307/2413420)
2. Kuhner MK, Felsenstein J (1994). A simulation comparison of phylogeny algorithms under equal and unequal
   evolutionary rates. *Molecular Biology and Evolution* 11(3):459-468.
   [doi:10.1093/oxfordjournals.molbev.a040126](https://doi.org/10.1093/oxfordjournals.molbev.a040126)
3. Robinson DF, Foulds LR (1979). Comparison of weighted labelled trees. In: *Combinatorial Mathematics VI*,
   Lecture Notes in Mathematics 748. Springer. [doi:10.1007/BFb0102690](https://doi.org/10.1007/BFb0102690)
4. Robinson DF, Foulds LR (1981). Comparison of phylogenetic trees. *Mathematical Biosciences*
   53(1-2):131-147. [doi:10.1016/0025-5564(81)90043-2](https://doi.org/10.1016/0025-5564(81)90043-2)
5. Sackin MJ (1972). "Good" and "bad" phenograms. *Systematic Biology* 21(2):225-226.
   [doi:10.1093/sysbio/21.2.225](https://doi.org/10.1093/sysbio/21.2.225)
6. Smith MR (2020). Information theoretic generalized Robinson-Foulds metrics for comparing phylogenetic
   trees. *Bioinformatics* 36(20):5007-5013.
   [doi:10.1093/bioinformatics/btaa614](https://doi.org/10.1093/bioinformatics/btaa614)
