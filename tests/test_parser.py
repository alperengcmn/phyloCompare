import bz2
import gzip
import io
import lzma

import pytest
from Bio import Phylo
from helpers import EXAMPLES, random_newick, tree

from phylocompare.errors import TreeParseError
from phylocompare.parser import (
    discover,
    parse_newick,
    parse_nexus,
    parse_phyloxml,
    read_tree,
    read_trees,
)
from phylocompare.tree import Rooting


def test_newick_names_lengths_and_support():
    t = tree("((A:0.1,B:2e-1)95:0.3,(C,D)0.9/87:1,E)root;")
    ab, cd, e = t.root.children
    assert [c.name for c in ab.children] == ["A", "B"]
    assert [c.length for c in ab.children] == [0.1, 0.2]
    assert (ab.support, ab.length, ab.name) == (95.0, 0.3, None)
    assert (cd.support_label, cd.support) == ("0.9/87", None)
    assert (e.name, e.length) == ("E", None)
    assert t.root.name == "root"


def test_numeric_tip_labels_stay_labels():
    assert tree("((1,2)3,4,5);").taxa == {"1", "2", "4", "5"}


def test_quoted_labels_and_underscores_are_preserved():
    t = tree("('Homo sapiens','it''s (odd):[1]',Mus_musculus);")
    assert t.leaf_names == ["Homo sapiens", "it's (odd):[1]", "Mus_musculus"]


def test_quoted_number_on_internal_node_is_a_name():
    node = tree("((A,B)'95',C);").root.children[0]
    assert (node.name, node.support) == ("95", None)


@pytest.mark.parametrize(
    ("text", "rooting"),
    [
        ("[&R] ((A,B),C);", Rooting.ROOTED),
        ("[&u]((A,B),C);", Rooting.UNROOTED),
        ("((A,B),C);", Rooting.UNSPECIFIED),
    ],
)
def test_rooting_statement(text, rooting):
    assert tree(text).rooting is rooting


def test_comments_are_reported_not_dropped_silently():
    t = tree("((A[&rate=1]:0.1,B:[x]0.1):0.2[88],C:0.1);")
    assert t.root.children[0].support == 88
    assert any("2 bracketed annotation(s)" in n for n in t.notes)
    assert any("read from bracketed comments" in n for n in t.notes)


def test_several_trees_and_lines():
    trees = parse_newick("(A,B,\n C);\n(A,(B,C));", "x")
    assert [t.name for t in trees] == ["x#1", "x#2"]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "empty"),
        ("   \n", "empty"),
        ("[only a comment]", "no tree"),
        (";", "empty tree"),
        ("((A,B),C)", "no terminating ';'"),
        ("((A,B),C;", "unclosed"),
        ("(A,B));", "unbalanced"),
        ("(A,B),C;", "outside parentheses"),
        ("(A,B)(C,D);", "unexpected '('"),
        ("(Homo sapiens,B);", "need quotes"),
        ("(A:x,B);", "invalid branch length 'x'"),
        ("(A:nan,B);", "invalid branch length"),
        ("(A:inf,B);", "invalid branch length"),
        ("(A:1_0,B);", "invalid branch length"),
        ("(A:,B);", "not followed by a branch length"),
        ("(A:1:2,B);", "second branch length"),
        ("(A:1 x,B);", "after a branch length"),
        ("(A=1,B);", "unexpected '='"),
        ("('A,B);", "unterminated quoted"),
        ("([A,B);", "unterminated comment"),
        ("(A],B);", "unexpected ']'"),
        ("#NEXUS\n", "NEXUS, not Newick"),
    ],
)
def test_malformed_newick(text, message):
    with pytest.raises(TreeParseError) as info:
        parse_newick(text)
    assert message in str(info.value)


def test_error_position():
    with pytest.raises(TreeParseError, match="line 2, column 3"):
        parse_newick("(A,\nB:x,C);")


def test_deep_tree_does_not_hit_recursion_limit():
    n = 5000
    text = "(" * n + "t0" + "".join(f",t{i})" for i in range(1, n + 1)) + ";"
    t = tree(text)
    assert t.n_taxa == n + 1
    assert tree(t.to_newick()).n_taxa == n + 1


def test_writer_round_trip():
    text = "((A:0.1,'b c':0.2)95:0.3,(D,E)x,'it''s':1e-07);"
    t = tree(text)
    assert t.to_newick() == text


def test_agrees_with_biopython(rng):
    for n in (4, 9, 30):
        text = random_newick(rng, n, rooted=True, polytomies=0.3)
        ours = tree(text)
        theirs = Phylo.read(io.StringIO(text), "newick")
        assert sorted(ours.taxa) == sorted(c.name for c in theirs.get_terminals())
        total = sum(e.length for e in ours.edges())
        assert total == pytest.approx(theirs.total_branch_length())


NEXUS = """#NEXUS
Begin taxa; Dimensions ntax=4; Taxlabels A B 'C c' D E; end;
begin trees; [comment]
 translate 1 A, 2 B, 3 'C c', 4 D;
 tree * best = [&R] [&lnP=-1] ((1:1,2:1):1,(3:1,4:1):1);
 utree other = ((1,3),2,4);
endblock;
"""


def test_nexus():
    best, other = parse_nexus(NEXUS, "f")
    assert (best.name, other.name) == ("f#best", "f#other")
    assert best.taxa == {"A", "B", "C c", "D"}
    assert best.rooting is Rooting.ROOTED
    assert (other.rooting, other.rooting_evidence) == (Rooting.UNROOTED, "UTREE statement")
    assert "taxa in TAXLABELS but not in the tree: E" in best.notes


def test_nexus_tree_with_undeclared_taxon():
    text = "#NEXUS begin taxa; taxlabels A B; end; begin trees; tree x=(A,B,C); end;"
    assert "taxa in the tree but not in TAXLABELS: C" in parse_nexus(text)[0].notes


def test_nexus_taxon_numbers_without_translate():
    head = "#NEXUS begin taxa; taxlabels {}; end; begin trees; tree x=((1,2),3); end;"
    t = parse_nexus(head.format("A B C"))[0]
    assert t.leaf_names == ["A", "B", "C"]
    assert "replaced by the labels" in t.notes[0]
    assert parse_nexus(head.format("A B 1"))[0].leaf_names == ["1", "2", "3"]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("(A,B);", "must start with"),
        ("#NEXUS begin trees; end;", "no TREE statement"),
        ("#NEXUS begin trees; tree x; end;", "malformed TREE"),
        ("#NEXUS begin trees; translate 1 A B; tree x=(1,2); end;", "malformed TRANSLATE"),
        ("#NEXUS begin trees; translate 1 A, 1 B; tree x=(1,2); end;", "twice"),
    ],
)
def test_malformed_nexus(text, message):
    with pytest.raises(TreeParseError, match=message):
        parse_nexus(text)


def phylo(body, attribute='rooted="true"'):
    return (
        f'<phyloxml xmlns="http://www.phyloxml.org"><phylogeny {attribute}>{body}'
        "</phylogeny></phyloxml>"
    )


def test_phyloxml():
    t = read_tree(EXAMPLES / "rooted.phyloxml")
    assert t.taxa == {"Taxon_A", "Taxon_B", "Taxon_C", "Taxon_D"}
    assert t.rooting is Rooting.ROOTED
    assert sorted(c.support for c in t.root.children) == [75, 90]
    assert t.has_all_lengths


@pytest.mark.parametrize(
    ("attribute", "rooting"),
    [('rooted="false"', Rooting.UNROOTED), ("", Rooting.UNSPECIFIED)],
)
def test_phyloxml_rooting(attribute, rooting):
    body = "<clade><clade><name>A</name></clade><clade><name>B</name></clade></clade>"
    assert parse_phyloxml(phylo(body, attribute))[0].rooting is rooting


def test_phyloxml_taxonomy_name_is_noted():
    body = (
        "<clade><branch_length>1</branch_length><clade><taxonomy><scientific_name>Mus musculus"
        "</scientific_name></taxonomy></clade><clade><name>B</name></clade></clade>"
    )
    t = parse_phyloxml(phylo(body))[0]
    assert t.taxa == {"Mus musculus", "B"}
    assert len(t.notes) == 2


@pytest.mark.parametrize(
    "text",
    [
        "<phyloxml>",
        '<phyloxml xmlns="http://www.phyloxml.org"></phyloxml>',
        '<!DOCTYPE x [<!ENTITY a "b">]><phyloxml/>',
        phylo("<name>empty</name>"),
        phylo('<clade><clade branch_length="nan"><name>A</name></clade></clade>'),
    ],
)
def test_malformed_phyloxml(text):
    with pytest.raises(TreeParseError):
        parse_phyloxml(text)


@pytest.mark.parametrize(
    ("suffix", "compress"),
    [(".gz", gzip.compress), (".bz2", bz2.compress), (".xz", lzma.compress)],
)
def test_compressed_files(tmp_path, suffix, compress):
    path = tmp_path / f"x.nwk{suffix}"
    path.write_bytes(compress(b"((A,B),C,D);"))
    t = read_tree(path)
    assert (t.name, t.n_taxa) == ("x", 4)


@pytest.mark.parametrize("suffix", [".gz", ".bz2", ".xz"])
def test_broken_archive(tmp_path, suffix):
    path = tmp_path / f"x.nwk{suffix}"
    path.write_bytes(b"not an archive")
    with pytest.raises(TreeParseError, match="cannot read"):
        read_tree(path)


@pytest.mark.parametrize(
    ("name", "content", "fmt"),
    [
        ("a.newick", "(A,B,C);", "newick"),
        ("a.treefile", "(A,B,C);", "newick"),
        ("RAxML_bestTree.run1", "(A,B,C);", "newick"),
        ("a.tre", "#nexus begin trees; tree x=(A,B,C); end;", "nexus"),
        ("a.nexus", "#NEXUS begin trees; tree x=(A,B,C); end;", "nexus"),
        ("a.xml", phylo("<clade><name>A</name></clade>"), "phyloxml"),
    ],
)
def test_format_detection(tmp_path, name, content, fmt):
    path = tmp_path / name
    path.write_text(content)
    assert read_tree(path).format == fmt


def test_file_errors(tmp_path):
    with pytest.raises(TreeParseError, match="cannot read"):
        read_trees(tmp_path / "absent.nwk")
    odd = tmp_path / "x.dat"
    odd.write_text("hello")
    with pytest.raises(TreeParseError, match="unrecognised"):
        read_trees(odd)
    odd.write_bytes(b"\xff\xfe\x00")
    with pytest.raises(TreeParseError, match="UTF-8"):
        read_trees(odd)


def test_index_selection():
    path = EXAMPLES / "reference.nex"
    with pytest.raises(TreeParseError, match="contains 2 trees"):
        read_tree(path)
    assert read_tree(path, 2).name == "reference#second"
    with pytest.raises(TreeParseError, match="outside 1-2"):
        read_tree(path, 3)


def test_discover(tmp_path):
    with pytest.raises(TreeParseError, match="no supported"):
        discover([tmp_path])
    for name in ("b.nwk", "a.nex.gz", "notes.txt"):
        (tmp_path / name).touch()
    assert [p.name for p in discover([tmp_path])] == ["a.nex.gz", "b.nwk"]
