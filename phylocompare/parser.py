"""Readers for Newick, NEXUS and phyloXML.

Newick and the NEXUS TREES block are read by a strict tokenizer written for this
project. General-purpose parsers tend to accept truncated input, drop ``[&R]``/``[&U]``
rooting statements or reinterpret numeric labels, and those are precisely the details a
topology comparison depends on. phyloXML is delegated to Biopython.
"""

from __future__ import annotations

import bz2
import gzip
import io
import lzma
import math
import re
import zlib
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree

from Bio.Phylo import PhyloXMLIO

from phylocompare.errors import TreeParseError
from phylocompare.tree import Node, PhyloTree, Rooting, is_support_label

EXTENSIONS = {
    ".nwk": "newick",
    ".newick": "newick",
    ".nex": "nexus",
    ".nexus": "nexus",
    ".phyloxml": "phyloxml",
}
# Extensions that tree programs use for more than one format; content decides.
AMBIGUOUS_EXTENSIONS = {".tre", ".tree", ".trees", ".treefile", ".contree", ".xml", ".txt"}
COMPRESSION = {".gz": "gzip", ".bz2": "bzip2", ".xz": "xz"}

_PUNCT = "(),:;="
_ROOT_TAGS = {"&r": Rooting.ROOTED, "&u": Rooting.UNROOTED}


@dataclass(frozen=True, slots=True)
class Token:
    kind: str  # punct | word | quoted | comment
    text: str
    pos: int


def _where(text: str, pos: int) -> str:
    line = text.count("\n", 0, pos) + 1
    column = pos - (text.rfind("\n", 0, pos) + 1) + 1
    return f"line {line}, column {column}"


def tokenize(text: str) -> Iterator[Token]:
    """Split Newick/NEXUS text into tokens, keeping comments and quoting information."""
    i, n = 0, len(text)
    while i < n:
        ch = text[i]
        if ch.isspace():
            i += 1
        elif ch in _PUNCT:
            yield Token("punct", ch, i)
            i += 1
        elif ch == "[":
            depth, j = 1, i + 1
            while j < n and depth:
                depth += {"[": 1, "]": -1}.get(text[j], 0)
                j += 1
            if depth:
                raise TreeParseError(f"unterminated comment opened at {_where(text, i)}")
            yield Token("comment", text[i + 1 : j - 1], i)
            i = j
        elif ch == "]":
            raise TreeParseError(f"unexpected ']' at {_where(text, i)}")
        elif ch == "'":
            j, parts = i + 1, []
            while True:
                end = text.find("'", j)
                if end < 0:
                    raise TreeParseError(f"unterminated quoted label opened at {_where(text, i)}")
                parts.append(text[j:end])
                if text[end + 1 : end + 2] != "'":
                    break
                parts.append("'")
                j = end + 2
            yield Token("quoted", "".join(parts), i)
            i = end + 1
        else:
            j = i
            while j < n and not text[j].isspace() and text[j] not in _PUNCT + "[]'":
                j += 1
            yield Token("word", text[i:j], i)
            i = j


@dataclass
class _RawTree:
    root: Node
    rooting: Rooting
    evidence: str
    notes: list[str]


def _parse_length(token: Token, text: str) -> float:
    try:
        value = float(token.text)
    except ValueError:
        value = math.nan
    if not math.isfinite(value) or "_" in token.text:
        raise TreeParseError(f"invalid branch length '{token.text}' at {_where(text, token.pos)}")
    return value


def _read_newick(tokens: list[Token], text: str) -> _RawTree:
    """Parse the tokens of exactly one tree, terminator excluded."""
    rooting, evidence = Rooting.UNSPECIFIED, "no rooting statement in the input"
    root = Node()
    node, stack = root, []
    ignored = bracket_support = 0
    has_label: set[int] = set()
    closed: set[int] = set()
    seen_any = False
    i = 0

    def fail(message: str, token: Token) -> TreeParseError:
        return TreeParseError(f"{message} at {_where(text, token.pos)}")

    while i < len(tokens):
        tok = tokens[i]
        if tok.kind == "comment":
            tag = tok.text.strip().lower()
            if tag in _ROOT_TAGS and not seen_any:
                rooting, evidence = _ROOT_TAGS[tag], f"[{tok.text.strip()}] statement"
            elif node.children and node.support_label is None and is_support_label(tag):
                node.support_label = tok.text.strip()
                bracket_support += 1
            else:
                ignored += 1
        elif tok.kind == "punct" and tok.text == "(":
            if node.children or id(node) in has_label or node.length is not None:
                raise fail("unexpected '('", tok)
            child = Node()
            node.children.append(child)
            stack.append(node)
            node = child
        elif tok.kind == "punct" and tok.text == ",":
            if not stack:
                raise fail("',' outside parentheses", tok)
            child = Node()
            stack[-1].children.append(child)
            node = child
        elif tok.kind == "punct" and tok.text == ")":
            if not stack:
                raise fail("unbalanced ')'", tok)
            node = stack.pop()
            closed.add(id(node))
        elif tok.kind == "punct" and tok.text == ":":
            if node.length is not None:
                raise fail("second branch length for one node", tok)
            i += 1
            while i < len(tokens) and tokens[i].kind == "comment":
                ignored += 1
                i += 1
            if i >= len(tokens) or tokens[i].kind != "word":
                raise fail("':' is not followed by a branch length", tok)
            node.length = _parse_length(tokens[i], text)
        elif tok.kind in ("word", "quoted"):
            if node.length is not None:
                raise fail(f"unexpected text '{tok.text}' after a branch length", tok)
            if id(node) in has_label:
                raise fail(f"unexpected text '{tok.text}' (labels with spaces need quotes)", tok)
            has_label.add(id(node))
            if tok.kind == "word" and id(node) in closed and is_support_label(tok.text):
                node.support_label = tok.text
            else:
                node.name = tok.text
        else:
            raise fail(f"unexpected '{tok.text}'", tok)
        seen_any = seen_any or tok.kind != "comment"
        i += 1

    if stack:
        raise TreeParseError(f"{len(stack)} unclosed '(' (truncated file?)")
    if not seen_any:
        raise TreeParseError("empty tree")
    notes = []
    if ignored:
        notes.append(f"{ignored} bracketed annotation(s) were not interpreted")
    if bracket_support:
        notes.append(f"{bracket_support} support value(s) were read from bracketed comments")
    if root.length is not None:
        notes.append("the length on the root itself is ignored in all calculations")
    return _RawTree(root, rooting, evidence, notes)


def _split_statements(text: str) -> list[list[Token]]:
    """Group tokens into ';'-terminated statements; trailing tokens are an error."""
    statements: list[list[Token]] = []
    current: list[Token] = []
    for token in tokenize(text):
        if token.kind == "punct" and token.text == ";":
            statements.append(current)
            current = []
        else:
            current.append(token)
    if any(t.kind != "comment" for t in current):
        first = next(t for t in current if t.kind != "comment")
        raise TreeParseError(
            f"statement starting at {_where(text, first.pos)} has no terminating ';' "
            "(truncated file?)"
        )
    return statements


def parse_newick(text: str, name: str = "tree", source: str = "<memory>") -> list[PhyloTree]:
    """Parse one or more Newick trees."""
    if not text.strip():
        raise TreeParseError("file is empty")
    if text.lstrip()[:6].upper() == "#NEXUS":
        raise TreeParseError("content is NEXUS, not Newick; use a .nex or .nexus extension")
    raws = [_read_newick(tokens, text) for tokens in _split_statements(text)]
    if not raws:
        raise TreeParseError("no tree found")
    return [
        PhyloTree(
            root=raw.root,
            name=name if len(raws) == 1 else f"{name}#{i}",
            source=source,
            format="newick",
            rooting=raw.rooting,
            rooting_evidence=raw.evidence,
            notes=raw.notes,
        )
        for i, raw in enumerate(raws, 1)
    ]


def _parse_translate(tokens: list[Token], text: str) -> dict[str, str]:
    table: dict[str, str] = {}
    entry: list[Token] = []
    for token in [*tokens, Token("punct", ",", -1)]:
        if token.kind == "comment":
            continue
        if token.kind == "punct" and token.text == ",":
            if not entry:
                continue
            if len(entry) != 2 or any(t.kind == "punct" for t in entry):
                raise TreeParseError(f"malformed TRANSLATE entry at {_where(text, entry[0].pos)}")
            if entry[0].text in table:
                raise TreeParseError(f"TRANSLATE defines '{entry[0].text}' twice")
            table[entry[0].text] = entry[1].text
            entry = []
        else:
            entry.append(token)
    return table


def _resolve_taxon_numbers(raw: _RawTree, declared: list[str]) -> None:
    """NEXUS allows tips to be written as positions in TAXLABELS without TRANSLATE.

    Applied only if every tip is such a number and no declared label is a number itself.
    """
    tips = list(raw.root.leaves())
    valid = {str(i): label for i, label in enumerate(declared, 1)}
    if valid and not any(x.isdigit() for x in declared) and all(t.name in valid for t in tips):
        for tip in tips:
            tip.name = valid[tip.name or ""]
        raw.notes.append("taxon numbers were replaced by the labels in TAXLABELS")


def parse_nexus(text: str, name: str = "tree", source: str = "<memory>") -> list[PhyloTree]:
    """Parse every TREE/UTREE statement of a NEXUS file, applying TRANSLATE tables."""
    if text.lstrip()[:6].upper() != "#NEXUS":
        raise TreeParseError("NEXUS files must start with '#NEXUS'")
    body = text.replace("#", " ", 1)  # keep offsets valid for error positions
    block = ""
    translate: dict[str, str] = {}
    declared: list[str] = []
    found: list[tuple[str, _RawTree]] = []
    for index, statement in enumerate(_split_statements(body)):
        words = [t for t in statement if t.kind != "comment"]
        if index == 0 and words and words[0].text.upper() == "NEXUS":
            words = words[1:]
        if not words:
            continue
        command = words[0].text.upper()
        if command == "BEGIN":
            block = words[1].text.upper() if len(words) > 1 else ""
            translate = {}
        elif command in ("END", "ENDBLOCK"):
            block = ""
        elif command == "TAXLABELS":
            declared = [w.text for w in words[1:]]
        elif block == "TREES" and command == "TRANSLATE":
            start = statement.index(words[0]) + 1
            translate = _parse_translate(statement[start:], text)
        elif block == "TREES" and command in ("TREE", "UTREE"):
            split = next(
                (k for k, t in enumerate(statement) if t.kind == "punct" and t.text == "="), None
            )
            labels = [t.text for t in statement[1:split] if t.kind != "comment" and t.text != "*"]
            if split is None or not labels:
                raise TreeParseError(
                    f"malformed TREE statement at {_where(text, statement[0].pos)}"
                )
            raw = _read_newick(statement[split + 1 :], text)
            if command == "UTREE" and raw.rooting is Rooting.UNSPECIFIED:
                raw.rooting, raw.evidence = Rooting.UNROOTED, "UTREE statement"
            for leaf in raw.root.leaves():
                if leaf.name in translate:
                    leaf.name = translate[leaf.name]
            found.append((labels[0].lstrip("*") or labels[0], raw))
    if not found:
        raise TreeParseError("no TREE statement inside a TREES block")
    trees = []
    for label, raw in found:
        _resolve_taxon_numbers(raw, declared)
        tree = PhyloTree(
            root=raw.root,
            name=name if len(found) == 1 else f"{name}#{label}",
            source=source,
            format="nexus",
            rooting=raw.rooting,
            rooting_evidence=raw.evidence,
            notes=raw.notes,
        )
        if declared:
            absent = sorted(set(declared) - tree.taxa)
            extra = sorted(tree.taxa - set(declared))
            if absent:
                tree.notes.append(f"taxa in TAXLABELS but not in the tree: {', '.join(absent)}")
            if extra:
                tree.notes.append(f"taxa in the tree but not in TAXLABELS: {', '.join(extra)}")
        trees.append(tree)
    return trees


def parse_phyloxml(text: str, name: str = "tree", source: str = "<memory>") -> list[PhyloTree]:
    """Parse phyloXML through Biopython, keeping the ``rooted`` attribute."""
    if "<!ENTITY" in text:
        raise TreeParseError("XML entity declarations are not accepted")
    try:
        xml_root = ElementTree.fromstring(text)
        attributes = [
            el.get("rooted") for el in xml_root.iter() if el.tag.split("}")[-1] == "phylogeny"
        ]
        phylogenies = list(PhyloXMLIO.parse(io.BytesIO(text.encode("utf-8"))))  # type: ignore[no-untyped-call]
    except (ElementTree.ParseError, PhyloXMLIO.PhyloXMLError, ValueError) as exc:
        raise TreeParseError(f"invalid phyloXML: {exc}") from exc
    if not phylogenies:
        raise TreeParseError("no <phylogeny> element found")
    trees = []
    for i, (phylogeny, rooted) in enumerate(zip(phylogenies, attributes, strict=True), 1):
        if phylogeny.root is None:
            raise TreeParseError(f"phylogeny {i} contains no clade")
        root = Node()
        from_taxonomy = 0
        stack = [(phylogeny.root, root)]
        while stack:
            clade, node = stack.pop()
            node.name = clade.name or None
            if node.name is None and not clade.clades and clade.taxonomies:
                node.name = clade.taxonomies[0].scientific_name or clade.taxonomies[0].code
                from_taxonomy += node.name is not None
            node.length = None if clade.branch_length is None else float(clade.branch_length)
            if node.length is not None and not math.isfinite(node.length):
                raise TreeParseError(f"invalid branch length '{clade.branch_length}'")
            if clade.clades and clade.confidences:
                node.support_label = f"{clade.confidences[0].value:g}"
            for sub in clade.clades:
                child = Node()
                node.children.append(child)
                stack.append((sub, child))
        flag = (rooted or "").strip().lower()
        rooting = {
            "true": Rooting.ROOTED,
            "1": Rooting.ROOTED,
            "false": Rooting.UNROOTED,
            "0": Rooting.UNROOTED,
        }.get(flag, Rooting.UNSPECIFIED)
        tree = PhyloTree(
            root=root,
            name=name if len(phylogenies) == 1 else f"{name}#{i}",
            source=source,
            format="phyloxml",
            rooting=rooting,
            rooting_evidence=(
                f'rooted="{flag}" attribute' if flag else "no rooting statement in the input"
            ),
        )
        if from_taxonomy:
            tree.notes.append(f"{from_taxonomy} tip label(s) were taken from <taxonomy>")
        if root.length is not None:
            tree.notes.append("the length on the root itself is ignored in all calculations")
        trees.append(tree)
    return trees


_PARSERS = {"newick": parse_newick, "nexus": parse_nexus, "phyloxml": parse_phyloxml}


def split_suffix(path: Path) -> tuple[str, str, str | None]:
    """Return (stem, format extension, compression name)."""
    compression = COMPRESSION.get(path.suffix.lower())
    inner = Path(path.stem) if compression else Path(path.name)
    known = inner.suffix.lower() in EXTENSIONS.keys() | AMBIGUOUS_EXTENSIONS
    stem = inner.stem if known else inner.name
    return stem, inner.suffix.lower(), compression


def detect_format(extension: str, text: str) -> str:
    """Use the extension when it is unambiguous, otherwise inspect the content."""
    if extension in EXTENSIONS:
        return EXTENSIONS[extension]
    head = text.lstrip()[:6]
    if head.upper() == "#NEXUS":
        return "nexus"
    if head.startswith("<"):
        return "phyloxml"
    if head.startswith(("(", "[")):
        return "newick"
    raise TreeParseError(
        "unrecognised tree format; expected Newick (.nwk, .newick), NEXUS (.nex, .nexus) "
        "or phyloXML (.phyloxml)"
    )


def read_text(path: Path) -> str:
    """Read a possibly compressed text file. The file is only ever opened for reading."""
    openers = {"gzip": gzip.decompress, "bzip2": bz2.decompress, "xz": lzma.decompress}
    try:
        data = path.read_bytes()
        compression = COMPRESSION.get(path.suffix.lower())
        if compression:
            data = openers[compression](data)
        return data.decode("utf-8-sig")
    except (OSError, EOFError, lzma.LZMAError, zlib.error) as exc:
        reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
        raise TreeParseError(f"{path}: cannot read file: {reason}") from exc
    except UnicodeDecodeError as exc:
        raise TreeParseError(f"{path}: file is not UTF-8 text") from exc


def read_trees(path: str | Path) -> list[PhyloTree]:
    """Read all trees in a file."""
    path = Path(path)
    text = read_text(path)
    stem, extension, _ = split_suffix(path)
    try:
        return _PARSERS[detect_format(extension, text)](text, stem, str(path))
    except TreeParseError as exc:
        raise TreeParseError(f"{path}: {exc}") from exc


def read_tree(path: str | Path, index: int | None = None) -> PhyloTree:
    """Read a single tree; ``index`` (1-based) is mandatory for multi-tree files."""
    trees = read_trees(path)
    if index is None:
        if len(trees) > 1:
            raise TreeParseError(
                f"{path}: file contains {len(trees)} trees; choose one by its 1-based index "
                "or use the batch command"
            )
        return trees[0]
    if not 1 <= index <= len(trees):
        raise TreeParseError(f"{path}: tree index {index} is outside 1-{len(trees)}")
    return trees[index - 1]


def discover(inputs: list[Path]) -> list[Path]:
    """Expand directories into the tree files they contain, in sorted order."""
    pattern = re.compile(
        "(" + "|".join(re.escape(e) for e in EXTENSIONS) + r")(\.gz|\.bz2|\.xz)?$", re.IGNORECASE
    )
    files: list[Path] = []
    for item in inputs:
        if item.is_dir():
            matches = sorted(p for p in item.iterdir() if p.is_file() and pattern.search(p.name))
            if not matches:
                raise TreeParseError(f"{item}: directory contains no supported tree files")
            files.extend(matches)
        else:
            files.append(item)
    return files
