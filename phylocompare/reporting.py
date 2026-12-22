"""Build one result dictionary and render it as JSON, CSV, HTML and Markdown.

All formats are rendered from the same dictionary, so they cannot disagree.
"""

from __future__ import annotations

import base64
import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd
from jinja2 import Environment, PackageLoader, StrictUndefined

from phylocompare import __version__
from phylocompare.comparison import PairwiseResult
from phylocompare.interpretation import interpret_many, interpret_pair
from phylocompare.method_text import LIMITATIONS, REFERENCES, methodology
from phylocompare.multiple_comparison import MultipleResult
from phylocompare.parser import split_suffix
from phylocompare.settings import Settings
from phylocompare.tree import PhyloTree
from phylocompare.utils import environment, jsonable, sha256, timestamp, write_json
from phylocompare.validation import Issue
from phylocompare.visualization import METRIC_LABELS, FigureRecord

SCHEMA_VERSION = "1.0"


def _input_record(tree: PhyloTree, issues: Sequence[Issue]) -> dict[str, Any]:
    path = Path(tree.source)
    on_disk = path.is_file()
    return {
        "name": tree.name,
        "file": path.name,
        "path": tree.source,
        "sha256": sha256(path) if on_disk else None,
        "format": tree.format,
        "compression": split_suffix(path)[2],
        "n_taxa": tree.n_taxa,
        "taxa": sorted(tree.taxa),
        "has_all_branch_lengths": tree.has_all_lengths,
        "declared_rooting": tree.rooting.value,
        "newick": tree.to_newick(),
        "issues": [i.to_dict() for i in issues],
    }


def _common(
    kind: str,
    title: str,
    settings: Settings,
    originals: Sequence[PhyloTree],
    issues: Sequence[Sequence[Issue]],
    figures: Sequence[FigureRecord],
    command: str,
) -> dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "analysis": kind,
        "title": title,
        "software": {"name": "PhyloCompare", "version": __version__},
        "generated_at": timestamp(),
        "configuration": settings.to_dict(),
        "metric_label": METRIC_LABELS[settings.metric],
        "inputs": [_input_record(t, i) for t, i in zip(originals, issues, strict=True)],
        "methodology": methodology(settings, kind == "multiple"),
        "limitations": LIMITATIONS,
        "references": REFERENCES,
        "figures": [f.to_dict() for f in figures],
        "reproducibility": {"command": command, "environment": environment()},
    }


def pairwise_report(
    result: PairwiseResult, figures: Sequence[FigureRecord] = (), command: str = ""
) -> dict[str, Any]:
    a, b = result.analysed
    data = _common(
        "pairwise",
        f"{a.name} versus {b.name}",
        result.settings,
        result.originals,
        result.issues,
        figures,
        command,
    )
    data |= {
        "headline": result.headline,
        "taxa": result.taxa.to_dict(),
        "rooting": [r.to_dict() for r in result.rooting],
        "tree_statistics": [s.to_dict() for s in result.statistics],
        "analysed_trees": [
            {"name": t.name, "newick": t.to_newick(), "changes": t.history} for t in result.analysed
        ],
        "distances": {
            "robinson_foulds": result.rf.to_dict(),
            "unrooted_robinson_foulds": (
                None if result.unrooted_rf is None else result.unrooted_rf.to_dict()
            ),
            "weighted": result.weighted.to_dict(),
        },
        "bipartitions": result.bipartitions.to_dict(),
        "clades": None if result.clades is None else result.clades.to_dict(),
        "branches": result.branches.to_dict(),
        "interpretation": interpret_pair(result),
    }
    plain: dict[str, Any] = jsonable(data)
    return plain


def multiple_report(
    result: MultipleResult, figures: Sequence[FigureRecord] = (), command: str = ""
) -> dict[str, Any]:
    data = _common(
        "multiple",
        f"Comparison of {len(result.names)} trees",
        result.settings,
        result.originals,
        result.issues,
        figures,
        command,
    )
    data |= {
        "taxa": result.taxa.to_dict(),
        "rooting": [r.to_dict() for r in result.rooting],
        "tree_statistics": [s.to_dict() for s in result.statistics],
        "analysed_trees": [
            {"name": t.name, "newick": t.to_newick(), "changes": t.history} for t in result.analysed
        ],
        "tree_names": result.names,
        "max_rf": result.max_rf,
        "distance_matrices": result.matrices,
        "unavailable_matrices": result.unavailable,
        "similarity_matrix": result.similarity,
        "distance_summary": {k: vars(v) for k, v in result.summary().items()},
        "mean_distance_per_tree": result.mean_distance_per_tree(),
        "clustering": result.clustering.to_dict(),
        "topology_groups": result.topology_groups,
        "cluster_assignment": dict(zip(result.names, result.clusters, strict=True)),
        "group_kind": "clade" if result.settings.mode == "rooted" else "bipartition",
        "group_frequencies": result.frequencies,
        "interpretation": interpret_many(result),
    }
    plain: dict[str, Any] = jsonable(data)
    return plain


# ------------------------------------------------------------------------------- tables


def write_tables(data: dict[str, Any], folder: Path) -> list[Path]:
    """Write the main tables as CSV files."""
    folder.mkdir(parents=True, exist_ok=True)
    tables: dict[str, pd.DataFrame] = {
        "tree_statistics": pd.DataFrame(data["tree_statistics"]).set_index("name")
    }
    if data["analysis"] == "pairwise":
        for key in ("bipartitions", "clades"):
            if data[key] is not None:
                frame = pd.DataFrame(data[key]["records"])
                if not frame.empty:
                    frame["members"] = frame["members"].map("; ".join)
                    frame["conflicts_with"] = frame["conflicts_with"].map("; ".join)
                tables[key] = frame
        tables["shared_branches"] = pd.DataFrame(data["branches"]["pairs"])
    else:
        names = data["tree_names"]
        for key, matrix in data["distance_matrices"].items():
            tables[f"matrix_{key}"] = pd.DataFrame(matrix, index=names, columns=names)
        tables["matrix_similarity"] = pd.DataFrame(
            data["similarity_matrix"], index=names, columns=names
        )
        tables["group_frequencies"] = pd.DataFrame(data["group_frequencies"])
    paths = []
    for name, frame in tables.items():
        path = folder / f"{name}.csv"
        frame.to_csv(path, index=name == "tree_statistics" or name.startswith("matrix_"))
        paths.append(path)
    return paths


# ---------------------------------------------------------------------------- templates


def _number(value: Any, digits: int = 4) -> str:
    """Compact number for prose tables; missing values are shown as n/a."""
    if value is None:
        return "n/a"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    return str(value)


def _short(text: str, limit: int = 30) -> str:
    """Shorten a comma-separated list for display; JSON and CSV keep all entries."""
    items = text.split(", ")
    if len(items) <= limit:
        return text
    return ", ".join(items[:limit]) + f" ... (list shortened, {len(items)} entries)"


def _md_cell(value: Any) -> str:
    """Keep user-supplied text from breaking a Markdown table."""
    text = str(value).replace("\\", "\\\\")
    for char in "|*`<[":
        text = text.replace(char, "\\" + char)
    text = re.sub(r"(?<![A-Za-z0-9])_|_(?![A-Za-z0-9])", r"\\_", text)
    return " ".join(text.split())


def _environment(autoescape: bool) -> Environment:
    env = Environment(
        loader=PackageLoader("phylocompare", "templates"),
        autoescape=autoescape,
        undefined=StrictUndefined,
        trim_blocks=True,
        lstrip_blocks=True,
        keep_trailing_newline=True,
    )
    env.filters["num"] = _number
    env.filters["cell"] = _md_cell
    env.filters["short"] = _short
    return env


def render_html(data: dict[str, Any], base: Path) -> str:
    """Self-contained page: figures are embedded, nothing is loaded from the network."""
    embedded = {
        f["key"]: base64.b64encode((base / f["svg"]).read_bytes()).decode("ascii")
        for f in data["figures"]
    }
    return _environment(True).get_template("report.html").render(r=data, embedded=embedded)


def render_markdown(data: dict[str, Any]) -> str:
    text = _environment(False).get_template("report.md").render(r=data)
    return re.sub(r"\n{3,}", "\n\n", text)


def write_reports(data: dict[str, Any], output: Path, formats: Sequence[str]) -> list[Path]:
    """Write the requested formats plus CSV tables; returns the report paths."""
    output.mkdir(parents=True, exist_ok=True)
    write_tables(data, output / "tables")
    paths = []
    if "html" in formats:
        paths.append(output / "report.html")
        paths[-1].write_text(render_html(data, output), encoding="utf-8")
    if "markdown" in formats:
        paths.append(output / "report.md")
        paths[-1].write_text(render_markdown(data), encoding="utf-8")
    if "json" in formats:
        paths.append(output / "results.json")
        # Matrices of many trees would otherwise take one line per number.
        write_json(data, paths[-1], compact=len(data["inputs"]) > 50)
    return paths
