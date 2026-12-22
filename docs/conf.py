# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
# import os
# import sys
# sys.path.insert(0, os.path.abspath('.'))


# -- Project information -----------------------------------------------------

project = "TAT-C"
copyright = "2024-2026, Stevens Institute of Technology, Paul T. Grogan"
author = "Paul T. Grogan"

# The full version, including alpha/beta/rc tags

import importlib.util
import os
import pathlib
import re
import sys

from docutils import nodes, utils
from sphinx.domains.python import PyXRefRole

import tatc

release = tatc.__version__

# write the pages of the catalog's instruments and systems from their entries
# and validation records, loading their scripts by path (docs/validation is not
# put on the import path, whose folders, such as `coverage`, would shadow
# installed packages)
_VALIDATION = pathlib.Path(__file__).parent / "validation"


def _load_page_script(name):
    spec = importlib.util.spec_from_file_location(name, _VALIDATION / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_load_page_script("catalog_page").write_catalog_page(_VALIDATION / "catalog.rst")
_load_page_script("systems_page").write_systems_page(_VALIDATION / "systems.rst")


# the extensions of the links between the API reference and the notebooks, and
# of the links of names in docstrings
sys.path.insert(0, str(pathlib.Path(__file__).parent / "_extensions"))

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    "myst_nb",
    "sphinx.ext.autodoc",
    "sphinx.ext.doctest",
    "sphinx.ext.intersphinx",
    "sphinx.ext.todo",
    "sphinx.ext.coverage",
    "sphinx.ext.mathjax",
    "sphinx.ext.ifconfig",
    "sphinx.ext.viewcode",
    "sphinx.ext.githubpages",
    "sphinx.ext.napoleon",
    "sphinxcontrib.autodoc_pydantic",
    "cross_links",
    "name_links",
]

napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = True
napoleon_include_private_with_doc = True
napoleon_include_special_with_doc = True
napoleon_use_admonition_for_examples = False
napoleon_use_admonition_for_notes = False
napoleon_use_admonition_for_references = False
napoleon_use_ivar = False
napoleon_use_param = True
napoleon_use_rtype = True
# (the JSON schemas of the models were most of the size of their pages; get one
# with `model_json_schema()`)
autodoc_pydantic_model_show_json = False
autodoc_pydantic_model_show_config = False
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "shapely": ("https://shapely.readthedocs.io/en/stable/", None),
    "geopandas": ("https://geopandas.org/en/stable/", None),
    "pandas": ("https://pandas.pydata.org/docs/", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "scipy": ("https://docs.scipy.org/doc/scipy/", None),
    "matplotlib": ("https://matplotlib.org/stable/", None),
    "xarray": ("https://docs.xarray.dev/en/stable/", None),
}
myst_enable_extensions = ["amsmath", "dollarmath", "html_image"]
nb_execution_mode = "off"

# text in single backticks, which docstrings use for names and other code
default_role = "code_or_name"

_NAME = re.compile(r"[A-Za-z_]\w*(\.[A-Za-z_]\w*)*(\(\))?")


def _code_or_name(name, rawtext, text, lineno, inliner, options=None, content=()):
    """
    Links the name of a Python object to its documentation (shown as code if it
    has none), and shows any other text as code, as it is written: the role of
    Python objects would read `gain <actor>` as a link titled "gain".
    """
    text = utils.unescape(text)
    if _NAME.fullmatch(text) and text not in ("None", "True", "False"):
        return PyXRefRole()(
            "py:obj", rawtext, text, lineno, inliner, options or {}, content
        )
    return [nodes.literal(rawtext, text)], []


# Add any paths that contain templates here, relative to this directory.
templates_path = ["_templates"]

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "sphinx_rtd_theme"

# the main site, on GitHub Pages: each page names its address there as the
# original, in builds elsewhere too, so that search engines list that one
html_baseurl = "https://code-lab-org.github.io/tatc/"

# Read the Docs keeps a copy (for the links to it of past releases), each page of
# which directs readers to the main site (see _templates/layout.html)
html_context = {"on_read_the_docs": os.environ.get("READTHEDOCS") == "True"}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]
html_css_files = ["custom.css"]


def _clear_number_docstring(app, what, name, obj, options, lines):
    """
    Leaves out the docstring of a constant, which is that of its type (such as
    `float`): the page of the constants describes them.
    """
    if what == "data" and name.startswith("tatc.constants."):
        lines.clear()


def _align_returns(app, what, name, obj, options, lines):
    """
    Aligns the lines of what a function returns with its first line, before
    napoleon reads them. Napoleon keeps their indentation, from which the first
    line would be shown as a term, and the others as its definition.
    """
    i = 0
    while i < len(lines):
        header = lines[i]
        i += 1
        if header.strip() not in ("Returns:", "Yields:"):
            continue
        margin = len(header) - len(header.lstrip())
        end = i
        while end < len(lines) and (
            not lines[end].strip()
            or len(lines[end]) - len(lines[end].lstrip()) > margin
        ):
            end += 1
        first, *others = lines[i:end] or [""]
        indents = [len(line) - len(line.lstrip()) for line in others if line.strip()]
        excess = min(indents, default=0) - (len(first) - len(first.lstrip()))
        if excess > 0:
            lines[i + 1 : end] = [line[excess:] for line in others]
        i = end


def setup(app):
    """Adds the role of text in single backticks, and the hooks of docstrings."""
    app.add_role("code_or_name", _code_or_name)
    app.connect("autodoc-process-docstring", _clear_number_docstring)
    # (before napoleon, whose priority is the default of 500)
    app.connect("autodoc-process-docstring", _align_returns, priority=400)
