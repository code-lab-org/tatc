"""
Sphinx extension that links the API reference and the notebooks, and summarizes
the pages of the API reference, from their sources when they are built:

- the documentation of a function or class of TAT-C names the notebooks whose
  code uses it;
- a notebook ends with the functions and classes of TAT-C that its code uses;
- `.. api-summary::` in a page of the API reference is replaced by a table of
  the functions and classes documented in the page or, with the names of other
  pages (`.. api-summary:: coverage latency`), by a table of each.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import functools
import importlib
import inspect
import json
import pathlib
import re

_DOCS = pathlib.Path(__file__).resolve().parents[1]

_PACKAGES = (
    "schemas",
    "catalog",
    "generation",
    "analysis",
    "tradespace",
    "preprocess",
    "export",
    "sizing",
    "visualization",
    "utils",
)
"""The packages whose functions and classes are linked, in the order in which a
notebook lists them."""

_FOLDERS = ("examples", "validation")
"""The folders of notebooks, those first that a function lists first."""

_MAX_NOTEBOOKS = 5
"""The most notebooks that the documentation of a function names."""

_ENTRY = re.compile(r"^\.\. auto(?:function|class|pydantic_model|exception):: (\S+)")
_SUMMARY = re.compile(r"^\.\. api-summary::(.*)$", re.MULTILINE)
_UNDERLINE = re.compile(r"^([=\-~^])\1{2,}$")


@functools.lru_cache(maxsize=None)
def _get_public_names() -> dict[str, set[str]]:
    """Gets the public functions and classes of each package of TAT-C."""
    found = {}
    for package in _PACKAGES:
        module = importlib.import_module(f"tatc.{package}")
        found[package] = {
            name
            for name in module.__all__
            if inspect.isroutine(getattr(module, name))
            or inspect.isclass(getattr(module, name))
        }
    return found


def find_names(code: str) -> set[str]:
    """
    Finds the public functions and classes of TAT-C that code imports from
    their package, or reads as its attributes (such as `utils.compute_limb`).
    """
    lines = [
        "" if line.lstrip().startswith(("%", "!")) else line
        for line in code.split("\n")
    ]
    try:
        tree = ast.parse("\n".join(lines))
    except SyntaxError:
        return set()
    public = _get_public_names()
    packages = {f"tatc.{package}": package for package in public}  # by expression
    found = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "tatc":
            for alias in node.names:
                if alias.name in public:
                    packages[alias.asname or alias.name] = alias.name
        elif isinstance(node, ast.ImportFrom) and node.module:
            package = node.module.split(".")[1:2]
            if node.module.startswith("tatc.") and package[0] in public:
                found.update(
                    f"tatc.{package[0]}.{alias.name}"
                    for alias in node.names
                    if alias.name in public[package[0]]
                )
        elif isinstance(node, ast.Import):
            for alias in node.names:
                package = alias.name.removeprefix("tatc.")
                if alias.asname and alias.name != package and package in public:
                    packages[alias.asname] = package
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute):
            package = packages.get(ast.unparse(node.value))
            if package is not None and node.attr in public[package]:
                found.add(f"tatc.{package}.{node.attr}")
    return found


def _get_code(notebook: dict) -> str:
    return "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )


@functools.lru_cache(maxsize=None)
def get_notebooks() -> dict[str, list[str]]:
    """
    Gets the notebooks that use each function and class of TAT-C (by its full
    name): examples in the order of their pages, or validations if there are
    no examples.
    """
    found: dict[str, list[str]] = {}
    for folder in _FOLDERS:
        uses: dict[str, list[str]] = {}
        for index in _get_indexes(_DOCS / folder / "index.rst"):
            text = index.read_text(encoding="utf-8")
            for stem in re.findall(r"^\s+(\w+)\.ipynb$", text, re.MULTILINE):
                path = index.parent / f"{stem}.ipynb"
                code = _get_code(json.loads(path.read_text(encoding="utf-8")))
                document = path.relative_to(_DOCS).with_suffix("").as_posix()
                for name in find_names(code):
                    uses.setdefault(name, []).append(document)
        for name, documents in uses.items():
            found.setdefault(name, documents)
    return found


def _get_indexes(index: pathlib.Path) -> list[pathlib.Path]:
    """Gets the index of each folder of notebooks, in the order of their index."""
    text = index.read_text(encoding="utf-8")
    return [
        index.parent / f"{page}.rst"
        for page in re.findall(r"^\s+(\w+/index)$", text, re.MULTILINE)
    ]


def _add_notebooks(app, what, name, obj, options, lines):
    """Adds the notebooks that use a function or class to its documentation."""
    documents = get_notebooks().get(name, [])
    if not documents or what in ("attribute", "method", "property"):
        return
    links = ", ".join(f":doc:`/{document}`" for document in documents[:_MAX_NOTEBOOKS])
    more = len(documents) - _MAX_NOTEBOOKS
    kind = "Validated in" if documents[0].startswith("validation") else "Examples"
    if lines and lines[-1].strip():
        lines.append("")
    lines.extend([f"**{kind}:** {links}{f', and {more} more' if more > 0 else ''}", ""])


def _add_names(notebook: dict) -> bool:
    """
    Adds a cell of the functions and classes of TAT-C that a notebook uses at
    its end, and gets whether it uses any.
    """
    names = find_names(_get_code(notebook))
    if not names:
        return False
    text = ["## Functions and Classes Used\n", "\n"]
    for package in _PACKAGES:
        prefix = f"tatc.{package}."
        used = sorted(name for name in names if name.startswith(prefix))
        if used:
            links = ", ".join(f"{{py:obj}}`~{name}`" for name in used)
            text.append(f"* `tatc.{package}`: {links}\n")
    cell = {"cell_type": "markdown", "metadata": {}, "source": text}
    if notebook.get("nbformat_minor", 0) >= 5:
        cell["id"] = "functions-and-classes-used"
    notebook["cells"].append(cell)
    return True


def get_phrase(docstring: str | None) -> str:
    """
    Gets what a function or class does from its docstring: its first sentence,
    without what is in parentheses, or what follows a colon or semicolon.
    """
    text = " ".join((docstring or "").split("\n\n")[0].split())
    previous = None
    while previous != text:
        previous, text = text, re.sub(r"\s*\([^()]*\)", "", text)
    text = re.split(r"(?<=[^.\s]{2})\.(?:\s|$)|[:;]\s", text)[0]
    if len(text) > 110:
        text = max(text, re.split(r",\s", text)[0], key=lambda t: 25 < len(t) <= 110)
    # (what followed the last word may have been in parentheses)
    text = re.sub(r"[\s,]+(?:and|or|as|by|of|see|such as)$", "", text.rstrip())
    # a cut within code would leave it open
    return text.rstrip(" .:;,") if text.count("`") % 2 == 0 else ""


def _get_entries(source: str) -> list[tuple[str, list[str]]]:
    """
    Gets the functions and classes documented in a page, by its sections (of
    the first level below its title).
    """
    sections: list[tuple[str, list[str]]] = [("", [])]
    lines = source.replace("\r\n", "\n").split("\n")
    levels: list[str] = []
    for i, line in enumerate(lines):
        mark = _UNDERLINE.match(line)
        if mark and i and lines[i - 1].strip() and not lines[i - 1].startswith(" "):
            overlined = i > 1 and lines[i - 2] == line
            level = mark[1] * (2 if overlined else 1)
            if level not in levels:
                levels.append(level)
            if levels.index(level) == 1:
                sections.append((lines[i - 1].strip(), []))
        entry = _ENTRY.match(line)
        if entry:
            sections[-1][1].append(entry[1])
    return [section for section in sections if section[1]]


def _get_table(names: list[str]) -> list[str]:
    """Gets the lines of a table of functions and classes."""
    lines = [".. list-table::", "   :widths: 40 60", ""]
    for name in names:
        module, _, attribute = name.rpartition(".")
        value = getattr(importlib.import_module(module), attribute)
        lines.append(f"   * - :py:obj:`~{name}`")
        lines.append(f"     - {get_phrase(value.__doc__)}".rstrip())
    return lines + [""]


def _summarize(source: str, page: pathlib.Path) -> str:
    """Replaces the summaries that a page asks for by their tables."""

    def replace(match: re.Match) -> str:
        others = match[1].split()
        lines = []
        for other in others:
            text = (page.parent / f"{other}.rst").read_text(encoding="utf-8")
            names = [name for _, entries in _get_entries(text) for name in entries]
            lines += [f":doc:`{other}`", ""] + _get_table(names)
        if not others:
            sections = _get_entries(source)
            names = [name for _, entries in sections for name in entries]
            if 1 < len(sections) <= len(names) / 2:
                for title, entries in sections:
                    lines += [f"**{title}**", ""] + _get_table(entries)
            else:
                lines += _get_table(names)
        return "\n".join(lines)

    return _SUMMARY.sub(replace, source)


def _read_source(app, document, source):
    """Changes the source of a page before it is parsed."""
    path = _DOCS / document
    if document.startswith("api_reference/"):
        source[0] = _summarize(source[0], path)
    elif document.startswith(_FOLDERS) and path.with_suffix(".ipynb").exists():
        notebook = json.loads(source[0])
        if _add_names(notebook):
            source[0] = json.dumps(notebook)


def setup(app):
    """Connects the extension."""
    app.connect("source-read", _read_source)
    # (after napoleon, whose priority is the default of 500)
    app.connect("autodoc-process-docstring", _add_notebooks, priority=600)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
