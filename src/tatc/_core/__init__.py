"""
Internals of TAT-C that its subpackages share: Skyfield times and the Earth's
orientation, the WGS 84 ellipsoid, computations run together, the reference
frames of views, geometry hashes, the times of results, arrays of the parts of
items, and warnings. Not public API: names here may change without
deprecation, and the public functions of TAT-C (such as those of `tatc.utils`)
are documented elsewhere.

The modules of a package whose name starts with an underscore (such as this
one, or `tatc.analysis._platforms`) are internal to TAT-C, and their names
without an underscore may be imported by any of its subpackages, whereas those
with one are private to the module. In any other module, a name that starts
with an underscore is not public API, and is private to its subpackage. The
modules of this package import only `tatc.constants`, `tatc.config`, each
other, and other packages, so that any module of TAT-C may import them (see
`tests/test_structure.py`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""
