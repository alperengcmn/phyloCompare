import warnings

import matplotlib as mpl
import pytest
from helpers import random_newick, settings, tree
from matplotlib.figure import Figure

from phylocompare.comparison import compare_pair
from phylocompare.multiple_comparison import compare_many
from phylocompare.visualization import (
    STYLE,
    can_draw_phylogram,
    draw_multiple,
    draw_pairwise,
    draw_single_tree,
    layout,
    order_like,
)

PAIR = {"side_by_side", "shared_unique_groups", "tree_A", "tree_B", "tree_statistics"}
A = "((A:1,B:2)90:3,C:4,(D:5,E:6)80:7);"
B = "((A:2,C:4)50:1,B:2,(D:5,E:8)70:5);"


def check_files(records):
    for r in records:
        assert r.png.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
        assert "<svg" in r.svg.read_text("utf-8")[:1000]
        assert r.caption


def test_phylogram_positions_are_exact_path_lengths():
    t = tree(A)
    xy = layout(t, proportional=True)
    assert {n.name: xy[id(n)][0] for n in t.root.leaves()} == {
        "A": 4,
        "B": 5,
        "C": 4,
        "D": 12,
        "E": 13,
    }


def test_cladogram_aligns_tips():
    t = tree("((A,(B,C)),D);")
    assert {layout(t, False)[id(n)][0] for n in t.root.leaves()} == {3}


@pytest.mark.parametrize(
    ("text", "ok"),
    [
        (A, True),
        ("((A:1,B:1),C:1,D:1);", False),
        ("((A:1,B:-1):1,C:1,D:1);", False),
        ("(A:0,B:0,C:0);", False),
        ("(A,B,C);", False),
    ],
)
def test_phylogram_requirements(text, ok):
    assert can_draw_phylogram(tree(text)) is ok


def test_rotation_keeps_topology():
    t = order_like(tree("((D:1,C:1):1,(B:1,A:1):1);"), list("ABCD"))
    assert t.leaf_names == list("ABCD")


def test_pairwise_figures(tmp_path):
    records = draw_pairwise(compare_pair(tree(A, "a"), tree(B, "b"), settings()), tmp_path)
    assert {r.key for r in records} == PAIR | {"branch_lengths"}
    check_files(records)
    captions = {r.key: r.caption for r in records}
    assert "one common branch-length scale" in captions["side_by_side"]
    assert "for display only" in captions["tree_A"]


def test_topology_only_is_labelled(tmp_path):
    r = compare_pair(
        tree("[&R] ((A,B),(C,D));"), tree("[&R] (A,(B,(C,D)));"), settings(mode="rooted")
    )
    records = draw_pairwise(r, tmp_path)
    assert {x.key for x in records} == PAIR
    captions = {x.key: x.caption for x in records}
    assert "topology only" in captions["side_by_side"]
    assert "Cladogram" in captions["tree_A"]


def test_different_scales_are_disclosed(tmp_path):
    big = "((A:100,B:200):300,C:400,(D:500,E:600):700);"
    records = draw_pairwise(compare_pair(tree(A), tree(big), settings()), tmp_path)
    assert "two different scales" in records[0].caption


def test_star_trees(tmp_path):
    star = tree("(A,B,C,D);")
    check_files(draw_pairwise(compare_pair(star, star, settings()), tmp_path))


def test_large_trees(tmp_path, rng):
    a, b = (tree(random_newick(rng, 60, rooted=False), n) for n in "ab")
    records = draw_pairwise(compare_pair(a, b, settings()), tmp_path)
    assert "listed in the tables only" in records[1].caption
    many = tree(random_newick(rng, 210, rooted=False), "big")
    records = draw_pairwise(compare_pair(many, many, settings()), tmp_path / "big")
    assert "Tip labels are omitted" in next(r for r in records if r.key == "tree_A").caption


def test_multiple_figures(tmp_path):
    trees = [tree(A, "a"), tree(B, "b"), tree(A, "c")]
    records = draw_multiple(compare_many(trees, settings()), tmp_path)
    assert {r.key for r in records} == {
        "rf_heatmap", "similarity_matrix", "dendrogram", "branch_lengths", "tree_statistics",
    }  # fmt: skip
    check_files(records)
    assert "not a phylogeny" in records[2].caption


def test_many_trees(tmp_path, rng):
    trees = [tree(random_newick(rng, 8, rooted=False, lengths=False), f"t{i}") for i in range(45)]
    records = draw_multiple(compare_many(trees, settings()), tmp_path)
    assert {r.key for r in records} == {"rf_heatmap", "similarity_matrix", "dendrogram"}


def test_output_is_deterministic(tmp_path):
    for folder in ("x", "y"):
        draw_single_tree(tree(A), tmp_path / folder, 50)
    for name in ("tree.png", "tree.svg"):
        assert (tmp_path / "x" / name).read_bytes() == (tmp_path / "y" / name).read_bytes()


def test_cladogram_on_request(tmp_path):
    record, proportional = draw_single_tree(tree(A), tmp_path, 50, requested="cladogram")
    assert not proportional
    assert "Cladogram" in record.caption


def test_labels_are_never_read_as_formulas(tmp_path):
    with mpl.rc_context(STYLE):
        assert not Figure().text(0, 0, "a$b$").get_parse_math()
    bad = tree("(('A$b$':1,'$x^':1):1,'C_{$':1,D:1);", "$t")
    check_files(draw_pairwise(compare_pair(bad, bad, settings()), tmp_path))


def test_long_labels_fit(tmp_path):
    name = "A" * 120
    t = tree(f"(({name}:1,B:1):1,C:1,D:1);", "n" * 80)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # Matplotlib warns if a layout collapses
        check_files(draw_pairwise(compare_pair(t, t, settings()), tmp_path / "p"))
        check_files(draw_multiple(compare_many([t, t], settings()), tmp_path / "m"))


def test_image_size_is_limited(tmp_path, rng):
    t = tree(random_newick(rng, 900, rooted=False))
    record, _ = draw_single_tree(t, tmp_path, 1200, requested="cladogram")
    assert "reduced to 500 dpi" in record.caption
