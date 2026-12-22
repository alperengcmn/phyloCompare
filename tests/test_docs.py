"""The documentation is part of the product: run its commands and check its links."""

import json
import re
import shlex
import shutil
import sys

import pytest
from helpers import ROOT

from phylocompare.cli import main

README = (ROOT / "README.md").read_text("utf-8")


def blocks(language):
    return re.findall(rf"^```{language}\n(.*?)^```", README, re.MULTILINE | re.DOTALL)


COMMANDS = [
    line
    for block in blocks("bash")
    for line in block.replace("\\\n", " ").splitlines()
    if line.startswith("phylocompare")
]


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    shutil.copytree(ROOT / "data", tmp_path / "data")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_commands_were_found():
    assert len(COMMANDS) >= 9


@pytest.mark.parametrize("command", COMMANDS)
def test_readme_command(command, workdir, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", shlex.split(command))
    with pytest.raises(SystemExit) as info:
        main()
    assert not info.value.code
    output = capsys.readouterr().out
    if "my_first_run" in command or "my_batch" in command:
        shown = output.split("\nWritten to")[0].strip()
        assert shown in README
    if "my_first_run" in command:
        results = json.loads((workdir / "results/my_first_run/results.json").read_text("utf-8"))
        excerpt = json.loads(blocks("json")[0])
        assert excerpt.items() <= results["distances"]["robinson_foulds"].items()


def test_readme_python_example(workdir, capsys):
    exec(blocks("python")[0], {})
    assert capsys.readouterr().out.startswith("2 18\n")


def test_readme_configuration(tmp_path):
    from phylocompare.settings import load_settings

    path = tmp_path / "c.yaml"
    path.write_text(blocks("yaml")[0])
    assert load_settings(path).outgroup == ("Taxon_H", "Taxon_I")


@pytest.mark.parametrize(
    "path", [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))], ids=lambda p: p.name
)
def test_relative_links(path):
    text = path.read_text("utf-8")
    text = re.sub(r"<!--.*?-->", "", text, flags=re.DOTALL)
    targets = re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", text)
    targets += re.findall(r'(?:src|srcset|href)="([^"#]+)"', text)
    for target in targets:
        if not target.startswith("http"):
            assert (path.parent / target).exists(), target


def test_readme_anchors():
    anchors = {
        re.sub(r"[^\w\- ]", "", h).strip().lower().replace(" ", "-")
        for h in re.findall(r"^#+ (.+)$", README, re.MULTILINE)
    }
    used = re.findall(r"\]\(#([^)]+)\)", README) + re.findall(r'href="#([^"]+)"', README)
    assert set(used) <= anchors
