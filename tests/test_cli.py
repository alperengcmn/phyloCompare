"""End-to-end tests through the real entry point, including exit codes."""

import json
import subprocess
import sys

import pytest
from helpers import EXAMPLES

from phylocompare import __version__
from phylocompare.cli import main
from phylocompare.utils import sha256

REF, MOVED = str(EXAMPLES / "reference.nwk"), str(EXAMPLES / "taxon_moved.nwk")
FAST = ["--dpi", "50"]


@pytest.fixture
def run(monkeypatch, capsys):
    def call(*args):
        monkeypatch.setattr(sys, "argv", ["phylocompare", *map(str, args)])
        with pytest.raises(SystemExit) as info:
            main()
        captured = capsys.readouterr()
        return info.value.code or 0, captured.out, captured.err

    return call


def test_module_entry_point():
    done = subprocess.run(
        [sys.executable, "-m", "phylocompare", "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert done.stdout.strip() == f"PhyloCompare {__version__}"


def test_help_lists_commands(run):
    code, out, _ = run("--help")
    assert code == 0
    for command in ("compare", "batch", "summarize", "visualize", "validate"):
        assert command in out


def test_compare(run, tmp_path):
    before = sha256(REF)
    code, out, _ = run(
        "compare", "--tree1", REF, "--tree2", MOVED, "--output", tmp_path, "--mode", "unrooted",
        "--metric", "rf", "--format", "all", *FAST,
    )  # fmt: skip
    assert code == 0
    assert "RF distance: 6" in out
    for name in ("report.html", "report.md", "results.json"):
        assert (tmp_path / name).is_file()
    data = json.loads((tmp_path / "results.json").read_text("utf-8"))
    assert data["reproducibility"]["command"].startswith("phylocompare compare --tree1")
    assert sha256(REF) == before


def test_rooted_compare_with_outgroup(run, tmp_path):
    code, out, _ = run(
        "compare", "--tree1", REF, "--tree2", MOVED, "-o", tmp_path, "--mode", "rooted",
        "--outgroup", "Taxon_A,Taxon_B", "--format", "json", *FAST,
    )  # fmt: skip
    assert code == 0
    assert "unrooted RF         6 of at most 18" in out


def test_intersection_warns(run, tmp_path):
    code, _, err = run(
        "compare", "--tree1", REF, "--tree2", EXAMPLES / "fewer_taxa.nwk", "-o", tmp_path,
        "--taxa", "intersection", "--format", "json", *FAST,
    )  # fmt: skip
    assert code == 0
    assert "pruned 1 taxa not shared by all: Taxon_X" in err


def test_missing_lengths_warn(run, tmp_path):
    f = tmp_path / "a.nwk"
    f.write_text("((A,B),(C,D));")
    code, _, err = run(
        "compare", "--tree1", f, "--tree2", f, "-o", tmp_path / "o", "--mode", "rooted", *FAST
    )
    assert code == 0
    assert "weighted distances not computed" in err
    assert "arbitrary roots" in err


def test_batch(run, tmp_path):
    code, out, _ = run(
        "batch", "-i", EXAMPLES / "reference.nex", "-o", tmp_path, "--linkage", "complete", *FAST
    )
    assert code == 0
    assert "2 trees, 5 taxa, unrooted" in out
    assert (tmp_path / "figures" / "rf_heatmap.svg").is_file()


def test_batch_without_lengths(run, tmp_path):
    f = tmp_path / "a.nwk"
    f.write_text("((A,B),C,D);((A,C),B,D);")
    code, _, err = run("batch", "-i", f, "-o", tmp_path / "o", *FAST)
    assert code == 0
    assert "weighted distances not computed" in err


def test_summarize(run, tmp_path):
    code, out, _ = run("summarize", "-i", EXAMPLES, "-o", tmp_path)
    assert code == 0
    assert "Sackin / Colless" in out
    assert len(json.loads((tmp_path / "summary.json").read_text("utf-8"))["trees"]) == 11


def test_visualize(run, tmp_path):
    f = tmp_path / "a b.nwk"
    f.write_text("((A,B),C,D);((A:1,B:1):1,C:1,D:1);")
    code, out, err = run(
        "visualize", "-i", f, "-i", f, "-o", tmp_path / "o", "--layout", "phylogram", *FAST
    )
    assert code == 0
    assert "a b#1: cladogram, a_b_1.png" in out
    assert "a b#2: phylogram, a_b_2.png" in out
    assert "drawn as a cladogram because" in err
    assert len(list((tmp_path / "o").iterdir())) == 8


def test_validate(run, tmp_path):
    assert run("validate", "-i", EXAMPLES)[0] == 0
    (tmp_path / "bad.nwk").write_text("((A,B),C")
    (tmp_path / "dup.nwk").write_text("(A,A,B);")
    code, out, _ = run("validate", "-i", tmp_path)
    assert code == 4
    assert out.count("FAIL") == 2


def test_config_file(run, tmp_path):
    config = tmp_path / "c.yaml"
    config.write_text("formats: json\nmetric: wrf\ndpi: 50\n")
    code, out, _ = run(
        "compare", "--tree1", REF, "--tree2", MOVED, "-o", tmp_path / "o", "--config", config
    )
    assert code == 0
    assert "weighted RF distance: 0.417" in out
    assert not (tmp_path / "o" / "report.html").exists()


@pytest.mark.parametrize(
    ("args", "code", "message"),
    [
        (["compare", "--tree1", REF], 2, "tree2"),
        (["compare", "--tree1", REF, "--tree2", MOVED, "--mode", "x"], 2, "'mode' must be"),
        (["compare", "--tree1", REF, "--tree2", "absent.nwk"], 3, "cannot read"),
        (["compare", "--tree1", REF, "--tree2", str(EXAMPLES / "reference.nex")], 3, "2 trees"),
        (["compare", "--tree1", REF, "--tree2", str(EXAMPLES / "fewer_taxa.nwk")], 5, "differ"),
        (["compare", "--tree1", REF, "--tree2", MOVED, "--mode", "rooted"], 6, "--outgroup"),
        (["visualize", "-i", REF, "--layout", "round"], 2, "--layout"),
        (["batch", "-i", REF], 4, "at least two"),
        (["compare", "--tree1", REF, "--tree2", MOVED, "-o", REF], 2, "not a folder"),
    ],
)
def test_exit_codes(run, args, code, message, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    actual, _, err = run(*args)
    assert actual == code
    assert message in err


def test_metric_unavailable(run, tmp_path):
    f = tmp_path / "a.nwk"
    f.write_text("((A,B),C,D);")
    code, _, err = run(
        "compare", "--tree1", f, "--tree2", f, "--metric", "bsd", "-o", tmp_path / "o"
    )
    assert code == 7
    assert "cannot be computed" in err
    assert not (tmp_path / "o").exists()


def test_reports_are_reproducible(run, tmp_path, monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1767225600")
    monkeypatch.chdir(tmp_path)
    contents = []
    for _ in range(2):
        run("compare", "--tree1", REF, "--tree2", MOVED, "-o", "o", *FAST)
        contents.append(
            {p.name: p.read_bytes() for p in (tmp_path / "o").rglob("*") if p.is_file()}
        )
    assert contents[0] == contents[1]
