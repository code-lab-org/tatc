"""
Sphinx extension that links the names of TAT-C in docstrings that Sphinx does
not find, as it only looks for a name as it is written, or in the module or
class of the docstring:

- names by the module that defines them (`tatc.utils.geometry.hash_geometry`),
  shown by the name to import (`tatc.utils.hash_geometry`)
- names in other packages (`PointedInstrument`, or `Study.run`)
- members that the reference does not list, linked to their class
- packages and modules, linked to their page

Names that may be another thing (such as a parameter named as a method) are left
as code.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib
import inspect
import re

from sphinx.util.nodes import make_refnode

_PAGES = "api_reference"
_TYPES = {"class", "pydantic_model", "exception", "function", "data"}


def _import(path):
    """Gets the object at a dotted path and its module, or `None` if none is."""
    parts = path.split(".")
    for i in range(len(parts), 0, -1):
        try:
            value = importlib.import_module(".".join(parts[:i]))
        except ImportError:
            continue
        return value, parts[i:]
    return None, parts


def _has_member(value, name):
    """Gets whether a class has a member, including a field without a default."""
    fields = getattr(value, "__pydantic_fields__", {})
    annotations = [getattr(c, "__annotations__", {}) for c in value.__mro__]
    return hasattr(value, name) or name in fields or any(name in a for a in annotations)


class _Names:
    """The functions, classes, and constants that the reference documents."""

    def __init__(self, env):
        self.objects = env.get_domain("py").objects
        self.pages = env.found_docs
        self.by_name = {}
        self.by_object = {}
        for path, entry in self.objects.items():
            if not path.startswith("tatc.") or entry.objtype not in _TYPES:
                continue
            value, rest = _import(path)
            for name in rest:
                value = getattr(value, name, None)
            key = path
            if inspect.isclass(value) or inspect.isfunction(value):
                key = id(value)
                known = self.by_object.get(key)
                # (the name to import is the shortest, listed in its page)
                if known is None or self._rank(path) < self._rank(known):
                    self.by_object[key] = path
            self.by_name.setdefault(path.rsplit(".", 1)[1], {})[key] = path

    def _rank(self, path):
        return self.objects[path].aliased, path.count("."), path

    def _get_member(self, value, path, members):
        """Gets the path of a member of a class, or of the class if not listed."""
        if not members:
            return path
        if not inspect.isclass(value) or not _has_member(value, members[0]):
            return None
        if members[0].startswith("_"):
            return None
        for base in value.__mro__:
            listed = f"{self.by_object.get(id(base))}.{members[0]}"
            if listed in self.objects:
                return listed
        return path

    def find_path(self, target):
        """Gets the documented path of a full path (of `tatc`), if any."""
        value, rest = _import(target)
        if value is None or not rest:
            return None
        value = getattr(value, rest[0], None)
        path = self.by_object.get(id(value))
        if path is not None:
            return self._get_member(value, path, rest[1:])
        # a constant or type, documented in the module that defines it
        package = ".".join(target.split(".")[:2]) + "."
        found = [
            p for p in self.by_name.get(rest[0], {}).values() if p.startswith(package)
        ]
        return found[0] if len(found) == 1 and len(rest) == 1 else None

    def find_name(self, target, package):
        """Gets the documented path of a short name used in a package, if any."""
        first, *members = target.split(".")
        found = {
            key: self.by_object.get(key, path)
            for key, path in self.by_name.get(first, {}).items()
        }
        if len(found) > 1:
            found = {k: p for k, p in found.items() if p.startswith(f"{package}.")}
        if len(found) != 1:
            return None
        (path,) = found.values()
        # a word may be a parameter or a column, but for a function to import
        # from the package itself
        if re.fullmatch(r"[a-z]+", first) and path != f"{package}.{first}":
            return None
        value, rest = _import(path)
        for name in rest:
            value = getattr(value, name, None)
        return self._get_member(value, path, members)

    def find_page(self, target):
        """Gets the page of a public module, or of the package it is in, if any."""
        value, rest = _import(target)
        parts = target.split(".")[1:]
        if value is None or rest or any(part.startswith("_") for part in parts):
            return None
        while parts:
            for page in (
                "/".join([_PAGES, *parts]),
                "/".join([_PAGES, *parts, "index"]),
            ):
                if page in self.pages:
                    return page
            parts.pop()
        return None


def _resolve(app, env, node, contnode):
    """Resolves a reference to a name that Sphinx did not find."""
    if node.get("refdomain") != "py":
        return None
    target = node.get("reftarget", "").removesuffix("()")
    if re.fullmatch(r"shapely\.geometry\.\w+", target):
        # (as its inventory lists them, which is searched next)
        node["reftarget"] = target.replace(".geometry", "", 1)
        return None
    if "." not in target and node.parent is not None:
        # (such as "a TAT-C `Point` or a shapely `Point`")
        before = node.parent.children[: node.parent.index(node)]
        if before and before[-1].astext().split()[-1:] == ["shapely"]:
            node["reftarget"] = f"shapely.{target}"
            return None
    names = getattr(app, "_tatc_names", None)
    if names is None:
        names = app._tatc_names = _Names(env)
    if target.startswith("tatc."):
        path = names.find_path(target)
        page = names.find_page(target) if path is None else None
        if page is not None:
            return make_refnode(
                app.builder, node["refdoc"], page, None, contnode, target
            )
    else:
        package = ".".join((node.get("py:module") or "").split(".")[:2])
        path = names.find_name(target, package)
    if path is None:
        return None
    entry = names.objects[path]
    if target.startswith("tatc.") and contnode.astext().removesuffix("()") == target:
        # the name to import, with the member if its class is linked in its place
        member = target.rsplit(".", 1)[1]
        shown = path if path.endswith(f".{member}") else f"{path}.{member}"
        if shown.count(".") < target.count("."):
            text = contnode.astext().replace(target, shown)
            contnode = contnode.deepcopy()
            contnode.children = [type(contnode.children[0])(text)]
    return make_refnode(
        app.builder, node["refdoc"], entry.docname, entry.node_id, contnode, path
    )


def setup(app):
    """Adds the resolution of names, before that of other projects' names."""
    app.connect("missing-reference", _resolve, priority=400)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
