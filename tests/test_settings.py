import pytest

from phylocompare.errors import ConfigError
from phylocompare.settings import FORMATS, load_settings


def test_defaults():
    s = load_settings()
    assert (s.mode, s.metric, s.taxa, s.formats) == ("unrooted", "rf", "strict", FORMATS)
    assert (s.outgroup, s.assume_rooted) == ((), False)


def test_precedence(tmp_path):
    path = tmp_path / "c.yaml"
    path.write_text("mode: rooted\nmetric: nrf\noutgroup: [A, B]\n")
    s = load_settings(path, {"metric": "wrf", "mode": None, "formats": "json, html"})
    assert (s.mode, s.metric, s.outgroup, s.formats) == (
        "rooted",
        "wrf",
        ("A", "B"),
        ("json", "html"),
    )


def test_empty_file(tmp_path):
    path = tmp_path / "c.yaml"
    path.write_text("# nothing\n")
    assert load_settings(path) == load_settings()


@pytest.mark.parametrize(
    ("content", "message"),
    [
        ("mode: sideways", "'mode' must be one of"),
        ("colour: red", "unknown setting"),
        ("- a", "key: value"),
        ("a: [", "invalid YAML"),
        ("formats: pdf", "'formats' accepts"),
        ("formats: []", "'formats' accepts"),
        ("outgroup: 3", "must be a list"),
        ("assume_rooted: maybe", "true or false"),
        ("cluster_threshold: 2", "between 0 and 1"),
        ("cluster_threshold: high", "must be a number"),
        ("dpi: 5", "between 50 and 1200"),
    ],
)
def test_bad_values(tmp_path, content, message):
    path = tmp_path / "c.yaml"
    path.write_text(content)
    with pytest.raises(ConfigError, match=message):
        load_settings(path)


def test_missing_file(tmp_path):
    with pytest.raises(ConfigError, match="cannot read"):
        load_settings(tmp_path / "absent.yaml")
