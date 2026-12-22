"""Command-line interface. It parses options, calls the library and prints a summary."""

from __future__ import annotations

import shlex
import sys
from io import TextIOWrapper
from pathlib import Path
from typing import Annotated, Any

import typer

from phylocompare import __version__
from phylocompare.comparison import compare_pair
from phylocompare.errors import ConfigError, PhyloCompareError, TreeParseError
from phylocompare.multiple_comparison import compare_many
from phylocompare.parser import discover, read_tree, read_trees
from phylocompare.reporting import multiple_report, pairwise_report, write_reports
from phylocompare.settings import Settings, load_settings
from phylocompare.statistics import compute_statistics
from phylocompare.utils import write_json
from phylocompare.validation import ensure_valid, validate_tree
from phylocompare.visualization import (
    METRIC_LABELS,
    draw_multiple,
    draw_pairwise,
    draw_single_tree,
)

app = typer.Typer(
    name="phylocompare",
    help="Compare phylogenetic trees: topology, clades and branch lengths.",
    no_args_is_help=True,
    add_completion=False,
    pretty_exceptions_enable=False,
)


def _version(show: bool) -> None:
    if show:
        typer.echo(f"PhyloCompare {__version__}")
        raise typer.Exit()


@app.callback()
def _root(
    version: Annotated[
        bool, typer.Option("--version", callback=_version, is_eager=True, help="Show version.")
    ] = False,
) -> None:
    pass


OutputOpt = Annotated[Path, typer.Option("--output", "-o", help="Folder for the results.")]
InputOpt = Annotated[
    list[Path],
    typer.Option("--input", "-i", help="Tree file or folder. Repeat for several."),
]
ModeOpt = Annotated[
    str | None, typer.Option(help="unrooted (bipartitions) or rooted (clades). Default: unrooted.")
]
MetricOpt = Annotated[
    str | None, typer.Option(help="Headline metric: rf, nrf, wrf or bsd. Default: rf.")
]
FormatOpt = Annotated[
    str | None, typer.Option("--format", help="all, or a list such as html,json. Default: all.")
]
ConfigOpt = Annotated[Path | None, typer.Option("--config", help="YAML configuration file.")]
TaxaOpt = Annotated[
    str | None,
    typer.Option(
        help="strict: stop if taxa differ. intersection: prune to shared taxa. Default: strict."
    ),
]
OutgroupOpt = Annotated[
    str | None, typer.Option(help="Comma-separated outgroup taxa. Never inferred.")
]
AssumeOpt = Annotated[
    bool | None,
    typer.Option("--assume-rooted", help="Accept the top node as the root regardless."),
]
MissingOpt = Annotated[
    str | None,
    typer.Option(
        help="unavailable: no weighted metric if lengths are missing. "
        "zero: count them as 0. Default: unavailable."
    ),
]
ScalingOpt = Annotated[
    str | None, typer.Option(help="none, or total to divide by total tree length first.")
]
DpiOpt = Annotated[int | None, typer.Option(help="PNG resolution. Default: 300.")]


def _prepare_output(folder: Path) -> None:
    if folder.exists() and not folder.is_dir():
        raise ConfigError(f"{folder}: output path exists and is not a folder")
    try:
        folder.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise ConfigError(f"{folder}: cannot create output folder: {exc.strerror}") from exc


def _command() -> str:
    return shlex.join(["phylocompare", *sys.argv[1:]])


def _value(x: float | None) -> str:
    return "n/a" if x is None else f"{x:.6g}"


def _print_paths(output: Path, paths: list[Path]) -> None:
    typer.echo("\nWritten to " + str(output))
    for path in paths:
        typer.echo(f"  {path.name}")
    typer.echo("  figures/ (PNG and SVG), tables/ (CSV)")


def _warn(message: str) -> None:
    typer.secho(f"warning: {message}", fg=typer.colors.YELLOW, err=True)


def _settings(config: Path | None, **options: Any) -> Settings:
    return load_settings(config, options)


@app.command()
def compare(
    tree1: Annotated[Path, typer.Option("--tree1", help="First tree (A).")],
    tree2: Annotated[Path, typer.Option("--tree2", help="Second tree (B).")],
    output: OutputOpt = Path("results"),
    mode: ModeOpt = None,
    metric: MetricOpt = None,
    format_: FormatOpt = None,
    config: ConfigOpt = None,
    taxa: TaxaOpt = None,
    outgroup: OutgroupOpt = None,
    assume_rooted: AssumeOpt = None,
    missing_lengths: MissingOpt = None,
    length_scaling: ScalingOpt = None,
    index1: Annotated[int | None, typer.Option(help="Tree number if file 1 has several.")] = None,
    index2: Annotated[int | None, typer.Option(help="Tree number if file 2 has several.")] = None,
    dpi: DpiOpt = None,
) -> None:
    """Compare two trees and write a report."""
    settings = _settings(
        config, mode=mode, metric=metric, formats=format_, taxa=taxa, outgroup=outgroup,
        assume_rooted=assume_rooted, missing_lengths=missing_lengths,
        length_scaling=length_scaling, dpi=dpi,
    )  # fmt: skip
    result = compare_pair(read_tree(tree1, index1), read_tree(tree2, index2), settings)
    _prepare_output(output)
    figures = draw_pairwise(result, output / "figures")
    data = pairwise_report(result, figures, _command())
    paths = write_reports(data, output, settings.formats)

    rf, w, counts = result.rf, result.weighted, result.primary_groups.counts()
    noun = result.primary_groups.kind
    typer.echo(f"A  {result.analysed[0].name}\nB  {result.analysed[1].name}")
    typer.echo(f"{rf.n_taxa} taxa, {rf.mode} comparison\n")
    typer.secho(f"{METRIC_LABELS[settings.metric]}: {_value(result.headline)}", bold=True)
    typer.echo(f"  RF                  {rf.rf} of at most {rf.max_rf}")
    typer.echo(f"  normalized RF       {_value(rf.normalized)}")
    if result.unrooted_rf is not None:
        u = result.unrooted_rf
        typer.echo(f"  unrooted RF         {u.rf} of at most {u.max_rf} (for reference)")
    typer.echo(f"  weighted RF         {_value(w.weighted_rf)}")
    typer.echo(f"  branch score        {_value(w.branch_score)}")
    typer.echo(f"  shared {noun + 's':<13}{rf.shared}")
    typer.echo(f"  only in A / only in B  {rf.unique_a} / {rf.unique_b}")
    typer.echo(f"  of these in conflict   {counts['conflicting_A']} / {counts['conflicting_B']}")
    if not w.available:
        _warn(f"weighted distances not computed: {w.reason}")
    _report_warnings(data)
    _print_paths(output, paths)


def _report_warnings(data: dict[str, Any]) -> None:
    for name, removed in data["taxa"]["removed_before_comparison"].items():
        if removed:
            _warn(f"{name}: pruned {len(removed)} taxa not shared by all: {', '.join(removed)}")
    for info in data["rooting"]:
        for text in info["warnings"]:
            _warn(f"{info['tree']}: {text}")


@app.command()
def batch(
    input_: InputOpt,
    output: OutputOpt = Path("results"),
    mode: ModeOpt = None,
    metric: MetricOpt = None,
    format_: FormatOpt = None,
    config: ConfigOpt = None,
    taxa: TaxaOpt = None,
    outgroup: OutgroupOpt = None,
    assume_rooted: AssumeOpt = None,
    missing_lengths: MissingOpt = None,
    length_scaling: ScalingOpt = None,
    linkage: Annotated[
        str | None, typer.Option(help="average, complete or single. Default: average.")
    ] = None,
    cluster_threshold: Annotated[
        float | None,
        typer.Option(help="Normalized RF at which to cut the dendrogram. Default: 0.5."),
    ] = None,
    dpi: DpiOpt = None,
) -> None:
    """Compare all trees in several files, folders or multi-tree files."""
    settings = _settings(
        config, mode=mode, metric=metric, formats=format_, taxa=taxa, outgroup=outgroup,
        assume_rooted=assume_rooted, missing_lengths=missing_lengths,
        length_scaling=length_scaling, linkage=linkage, cluster_threshold=cluster_threshold,
        dpi=dpi,
    )  # fmt: skip
    trees = [t for path in discover(input_) for t in read_trees(path)]
    result = compare_many(trees, settings)
    _prepare_output(output)
    figures = draw_multiple(result, output / "figures")
    data = multiple_report(result, figures, _command())
    paths = write_reports(data, output, settings.formats)

    typer.echo(f"{len(result.names)} trees, {len(result.taxa.shared)} taxa, {settings.mode}")
    typer.echo(f"{len(result.topology_groups)} distinct topologies\n")
    typer.echo(f"{'metric':<8}{'mean':>11}{'median':>11}{'min':>11}{'max':>11}")
    for key, s in result.summary().items():
        cells = "".join(f"{_value(v):>11}" for v in (s.mean, s.median, s.minimum, s.maximum))
        typer.echo(f"{key:<8}{cells}")
    if result.unavailable:
        _warn(f"weighted distances not computed: {next(iter(result.unavailable.values()))}")
    _report_warnings(data)
    _print_paths(output, paths)


@app.command()
def summarize(
    input_: InputOpt,
    output: Annotated[
        Path | None, typer.Option("--output", "-o", help="Also write summary.json here.")
    ] = None,
) -> None:
    """Print descriptive statistics of each tree."""
    records = []
    for path in discover(input_):
        for tree in read_trees(path):
            issues = ensure_valid(tree)
            stats = compute_statistics(tree)
            typer.secho(f"{tree.name}  ({path.name})", bold=True)
            typer.echo(f"  format / rooting      {tree.format} / {tree.rooting.value}")
            typer.echo(f"  taxa                  {stats.n_taxa}")
            typer.echo(f"  internal nodes        {stats.n_internal_nodes}")
            typer.echo(f"  branches              {stats.n_branches}")
            typer.echo(f"  polytomies            {stats.n_polytomies}")
            typer.echo(f"  resolution            {_value(stats.resolution)}")
            typer.echo(f"  total length          {_value(stats.total_length)}")
            typer.echo(
                f"  branch mean / median  {_value(stats.mean_branch_length)} / "
                f"{_value(stats.median_branch_length)}"
            )
            typer.echo(
                f"  branch min / max      {_value(stats.min_branch_length)} / "
                f"{_value(stats.max_branch_length)}"
            )
            if stats.root_dependent_valid:
                typer.echo(f"  max root-to-tip       {_value(stats.max_root_to_tip)}")
                typer.echo(
                    f"  Sackin / Colless      {_value(stats.sackin_index)} / "
                    f"{_value(stats.colless_index)}"
                )
            typer.echo("")
            records.append(
                {
                    "file": str(path),
                    "format": tree.format,
                    "declared_rooting": tree.rooting.value,
                    "statistics": stats.to_dict(),
                    "issues": [i.to_dict() for i in issues],
                }
            )
    if output is not None:
        _prepare_output(output)
        write_json({"version": __version__, "trees": records}, output / "summary.json")
        typer.echo(f"Written {output / 'summary.json'}")


@app.command()
def visualize(
    input_: InputOpt,
    output: OutputOpt = Path("results"),
    layout: Annotated[
        str, typer.Option(help="auto, phylogram (lengths to scale) or cladogram (topology).")
    ] = "auto",
    dpi: DpiOpt = None,
) -> None:
    """Draw each tree as PNG and SVG."""
    if layout not in ("auto", "phylogram", "cladogram"):
        raise ConfigError("--layout must be auto, phylogram or cladogram")
    settings = _settings(None, dpi=dpi)
    trees = [t for path in discover(input_) for t in read_trees(path)]
    for tree in trees:
        ensure_valid(tree)
    _prepare_output(output)
    used: set[str] = set()
    for tree in trees:
        stem = "".join(c if c.isalnum() or c in "-_." else "_" for c in tree.name)
        key, k = stem, 2
        while key.casefold() in used:
            key, k = f"{stem}_{k}", k + 1
        used.add(key.casefold())
        record, proportional = draw_single_tree(tree, output, settings.dpi, key, layout)
        kind = "phylogram" if proportional else "cladogram"
        typer.echo(f"{tree.name}: {kind}, {record.png.name}, {record.svg.name}")
        if layout == "phylogram" and not proportional:
            _warn(
                f"{tree.name}: drawn as a cladogram because a phylogram needs a complete set of "
                "non-negative branch lengths"
            )


@app.command()
def validate(input_: InputOpt) -> None:
    """Check tree files. Exit code 4 if any file is unusable, 0 otherwise."""
    failed = 0
    colors = {"error": typer.colors.RED, "warning": typer.colors.YELLOW, "info": None}
    for path in discover(input_):
        try:
            trees = read_trees(path)
        except TreeParseError as exc:
            failed += 1
            typer.secho(f"FAIL  {exc}", fg=typer.colors.RED)
            continue
        for tree in trees:
            issues = validate_tree(tree)
            bad = any(i.severity == "error" for i in issues)
            failed += bad
            typer.secho(
                f"{'FAIL' if bad else 'OK':<6}{path}: {tree.name} "
                f"({tree.format}, {tree.n_taxa} taxa, {tree.rooting.value})",
                bold=True,
            )
            for issue in issues:
                typer.secho(f"      {issue.severity}: {issue.message}", fg=colors[issue.severity])
    if failed:
        raise typer.Exit(4)


def main() -> None:
    """Entry point that turns anticipated errors into one-line messages and exit codes.

    Usage errors (exit code 2) and aborts are handled by Typer itself.
    """
    for stream in (sys.stdout, sys.stderr):
        if isinstance(stream, TextIOWrapper):  # taxon names may not fit a Windows code page
            stream.reconfigure(errors="replace")
    try:
        app()
    except PhyloCompareError as exc:
        typer.secho(f"error: {exc}", fg=typer.colors.RED, err=True)
        sys.exit(exc.exit_code)
