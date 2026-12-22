import csv
import json
from html.parser import HTMLParser

import numpy as np
import pytest
from helpers import EXAMPLES, random_newick, settings, tree

from phylocompare.comparison import compare_pair
from phylocompare.errors import ConfigError
from phylocompare.multiple_comparison import compare_many
from phylocompare.parser import read_tree
from phylocompare.reporting import multiple_report, pairwise_report, write_reports
from phylocompare.utils import jsonable, sha256, timestamp
from phylocompare.visualization import draw_multiple, draw_pairwise

FORMATS = ("html", "markdown", "json")


class Balanced(HTMLParser):
    """Fails on wrongly nested tags."""

    VOID = {"meta", "img", "br", "link", "input", "hr"}  # noqa: RUF012

    def __init__(self):
        super().__init__()
        self.stack, self.ids, self.links = [], set(), set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.ids.add(attrs.get("id"))
        self.links.add(attrs.get("href"))
        if tag not in self.VOID:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag


def check_html(path):
    text = path.read_text("utf-8")
    parser = Balanced()
    parser.feed(text)
    assert parser.stack == []
    anchors = {x[1:] for x in parser.links if x and x.startswith("#")}
    assert anchors <= parser.ids
    assert "http://" not in text.split("<main>")[0]
    return text


@pytest.fixture
def pairwise(tmp_path):
    a, b = (read_tree(EXAMPLES / f"{n}.nwk") for n in ("reference", "fewer_taxa"))
    result = compare_pair(a, b, settings(taxa="intersection"))
    data = pairwise_report(result, draw_pairwise(result, tmp_path / "figures"), "phylocompare x")
    write_reports(data, tmp_path, FORMATS)
    return result, tmp_path


def test_json_content(pairwise):
    result, folder = pairwise
    data = json.loads((folder / "results.json").read_text("utf-8"))
    assert data["distances"]["robinson_foulds"]["rf"] == result.rf.rf
    assert data["taxa"]["removed_before_comparison"]["fewer_taxa"] == ["Taxon_X"]
    assert data["inputs"][0]["sha256"] == sha256(EXAMPLES / "reference.nwk")
    assert data["inputs"][0]["n_taxa"] == 12
    assert data["configuration"]["taxa"] == "intersection"
    assert data["reproducibility"]["environment"]["dependencies"]["numpy"] == np.__version__
    for figure in data["figures"]:
        assert (folder / figure["png"]).is_file()


def test_html_content(pairwise):
    text = check_html(pairwise[1] / "report.html")
    for needle in (
        "Interpretation", "Taxon compatibility", "Taxon_X", "Normalized RF", "Weighted RF",
        "Only in tree A", "Methods", "Limitations", "Reproducibility", "SHA-256",
    ):  # fmt: skip
        assert needle in text
    assert text.count("data:image/svg+xml;base64,") == 6


def test_markdown_content(pairwise):
    text = (pairwise[1] / "report.md").read_text("utf-8")
    for heading in (
        "## Summary", "## Methodology", "## Results", "## Interpretation", "## Limitations",
        "## References", "## Reproducibility",
    ):  # fmt: skip
        assert heading in text
    check_markdown_tables(text)


def check_markdown_tables(text):
    """All rows of a table have the same number of columns."""
    width = None
    for line in text.splitlines():
        if line.startswith("|"):
            cells = line.replace("\\|", "").count("|")
            assert width in (None, cells), line
            width = cells
        else:
            width = None


def test_csv_tables(pairwise):
    result, folder = pairwise
    with (folder / "tables" / "bipartitions.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == len(result.bipartitions.records)
    assert {r["status"] for r in rows} <= {"shared", "unique_to_A", "unique_to_B"}


def test_rooted_report_without_lengths(tmp_path):
    a, b = tree("[&R] (((A,B),C),D);", "a"), tree("[&R] (((A,C),B),D);", "b")
    result = compare_pair(a, b, settings(mode="rooted"))
    data = pairwise_report(result, draw_pairwise(result, tmp_path / "figures"))
    write_reports(data, tmp_path, FORMATS)
    text = check_html(tmp_path / "report.html")
    assert "Clades (rooted)" in text
    assert "Unrooted, for reference" in text
    assert "lengths were not compared" in text
    markdown = (tmp_path / "report.md").read_text("utf-8")
    assert "Weighted distances are not available" in markdown
    check_markdown_tables(markdown)
    assert (tmp_path / "tables" / "clades.csv").is_file()


def test_star_tree_report(tmp_path):
    star = tree("(A,B,C,D);")
    result = compare_pair(star, star, settings())
    write_reports(pairwise_report(result), tmp_path, ("markdown", "json"))
    assert "Neither tree contains a non-trivial group" in (tmp_path / "report.md").read_text(
        "utf-8"
    )


def test_hostile_labels_are_escaped(tmp_path):
    evil = "<script>alert(1)</script>|x"
    a = tree(f"(('{evil}':1,B:1):1,C:1,D:1);", "<b>a</b>")
    result = compare_pair(a, a, settings())
    write_reports(pairwise_report(result), tmp_path, ("html", "markdown"))
    assert "<script>" not in check_html(tmp_path / "report.html")
    check_markdown_tables((tmp_path / "report.md").read_text("utf-8"))


def test_multiple_report(tmp_path):
    names = ("reference", "one_split_changed", "partly_unresolved")
    result = compare_many([read_tree(EXAMPLES / f"{n}.nwk") for n in names], settings())
    data = multiple_report(result, draw_multiple(result, tmp_path / "figures"))
    write_reports(data, tmp_path, FORMATS)
    check_html(tmp_path / "report.html")
    check_markdown_tables((tmp_path / "report.md").read_text("utf-8"))
    stored = json.loads((tmp_path / "results.json").read_text("utf-8"))
    assert stored["distance_matrices"]["rf"] == result.matrices["rf"].tolist()
    assert (tmp_path / "tables" / "matrix_rf.csv").is_file()


def test_many_trees_stay_readable(tmp_path, rng):
    trees = [tree(random_newick(rng, 8, rooted=False), f"t{i}") for i in range(60)]
    write_reports(multiple_report(compare_many(trees, settings())), tmp_path, FORMATS)
    check_html(tmp_path / "report.html")
    assert "not printed here" in (tmp_path / "report.md").read_text("utf-8")
    text = (tmp_path / "results.json").read_text("utf-8")
    assert text.count("\n") == 1
    assert len(json.loads(text)["distance_matrices"]["rf"]) == 60


def test_only_requested_formats(tmp_path):
    star = tree("(A,B,C,D);")
    paths = write_reports(
        pairwise_report(compare_pair(star, star, settings())), tmp_path, ("json",)
    )
    assert [p.name for p in paths] == ["results.json"]
    assert not (tmp_path / "report.html").exists()


def test_large_trees_give_reports_of_moderate_size(tmp_path, rng):
    a, b = (tree(random_newick(rng, 300, rooted=False), n) for n in "ab")
    data = pairwise_report(compare_pair(a, b, settings()))
    write_reports(data, tmp_path, FORMATS)
    assert "list shortened" in (tmp_path / "report.html").read_text("utf-8")
    assert (tmp_path / "report.html").stat().st_size < 2_000_000
    assert (tmp_path / "results.json").stat().st_size < 10_000_000


def test_jsonable():
    assert jsonable({"a": np.float64("nan"), "b": (np.int64(1), np.array([1.5]))}) == {
        "a": None,
        "b": [1, [1.5]],
    }
    with pytest.raises(TypeError):
        jsonable(object())


def test_timestamp(monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "0")
    assert timestamp() == "1970-01-01T00:00:00Z"
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "soon")
    with pytest.raises(ConfigError):
        timestamp()
    monkeypatch.delenv("SOURCE_DATE_EPOCH")
    assert timestamp().endswith("Z")
