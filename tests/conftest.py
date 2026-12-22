"""
Configures the unit tests as run by pytest.

The numerical libraries start a thread for every core by default. When
pytest-xdist also runs a worker for every core, the threads of all workers
compete for the cores, which about doubles the time of the tests. Each process
is therefore limited to one thread of linear algebra, and to two threads of
numba, so that its functions still run in parallel. The limits take effect only
if set before the libraries are imported, and do not replace those already set
in the environment.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import os

for _name, _threads in (
    ("OMP_NUM_THREADS", "1"),
    ("OPENBLAS_NUM_THREADS", "1"),
    ("MKL_NUM_THREADS", "1"),
    ("NUMBA_NUM_THREADS", "2"),
):
    os.environ.setdefault(_name, _threads)
