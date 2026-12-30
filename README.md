# Tradespace Analysis Toolkit for Constellations (TAT-C)

[![PyPI](https://img.shields.io/pypi/v/tatc.svg)](https://pypi.org/project/tatc/)
[![Python Versions](https://img.shields.io/pypi/pyversions/tatc.svg)](https://pypi.org/project/tatc/)
[![Unit Tests](https://github.com/code-lab-org/tatc/actions/workflows/unit-test.yml/badge.svg?branch=main&event=push)](https://github.com/code-lab-org/tatc/actions/workflows/unit-test.yml)
[![Documentation](https://github.com/code-lab-org/tatc/actions/workflows/docs.yml/badge.svg?branch=main&event=push)](https://code-lab-org.github.io/tatc/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue.svg)](https://github.com/code-lab-org/tatc/blob/main/LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17363628.svg)](https://doi.org/10.5281/zenodo.17363628)

The Tradespace Analysis Toolkit for Constellations (TAT-C) provides low-level
data structures and functions for systems engineering analysis and design of
Earth-observing space missions suitable for pre-Phase A concept studies.
It models observing systems, from one satellite to architectures of platforms
of every kind, analyzes what they observe and how quickly their data arrive,
and searches trade spaces of mission designs.

Documentation: [https://code-lab-org.github.io/tatc](https://code-lab-org.github.io/tatc/)

Repository: [https://github.com/code-lab-org/tatc](https://github.com/code-lab-org/tatc)

## Capabilities

 * **Observing systems**: satellites in circular, sun-synchronous, repeat ground track, geosynchronous, Molniya, Tundra, Keplerian, and two-line element orbits, alone or in Walker, train, and other constellations; pointed and conical instruments (such as scanners, pushbrooms, and radars), limb sounders, radio occultation receivers, and GNSS reflectometry receivers; aircraft on trajectories, surface platforms, and ground-based radars; and the ground stations and relay satellites that receive their data.
 * **Coverage and sampling**: observations of points, regions, and moving features; ground tracks and swaths; revisit and coverage metrics; coincident observations across platforms; limb soundings, radio occultations, and satellite-to-satellite views; the dilution of precision of navigation constellations; and the sample sizes and quality of observations.
 * **Latency and data flow**: the latencies of observations through contacts with ground stations and relays, and through inter-satellite links, or through the flow of data with radio link budgets, onboard storage, and shared antennas; responses to events and the tasking of agile spacecraft.
 * **Observing system simulation experiments (OSSEs)**: sampling nature runs on regular, curvilinear, and unstructured grids over the footprints of observations and at vertical levels, simulated observation errors, the features of a nature run, the sufficiency of sampling, and export of observations to CF-netCDF and JEDI IODA files.
 * **Spacecraft sizing**: the density of the thermosphere, orbit lifetime and decay, delta-v and propellant budgets, and spacecraft sized for their orbits and lives.
 * **Trade studies**: design spaces evaluated under uncertainty, with simulated failures and staged deployments, cost and its risk, Pareto fronts, sensitivity and variance attribution, scenarios, utility, and searches with optimizers.
 * **Catalog**: ready-to-use instruments of operational missions and baseline systems (satellite programs, ground and relay networks, radar and surface networks, and navigation constellations) with sourced values, validated against reference data under a published standard.
 * **Visualization**: maps, gridded layers, distributions, and animations of analysis results.

## Installation

TAT-C requires Python 3.10&ndash;3.15. Install the latest release from PyPI:
```shell
pip install tatc
```
or, with maps and what the example notebooks need:
```shell
pip install "tatc[examples]" jupyterlab
```

The [installation page](https://code-lab-org.github.io/tatc/installation.html) gives the steps for Windows, macOS, and conda, and for a class.

## Quickstart

<!-- quickstart -->

How often would a satellite like Landsat see Phoenix, Arizona?

```python
from datetime import datetime, time, timedelta, timezone

from shapely.geometry import Point
from tatc.analysis import (
    aggregate_observations,
    collect_observations,
    reduce_observations,
)
from tatc.schemas import Instrument, Satellite, SunSynchronousOrbit
from tatc.utils import swath_width_to_field_of_regard

start = datetime(2026, 7, 1, tzinfo=timezone.utc)
satellite = Satellite(
    name="Imager",
    orbit=SunSynchronousOrbit(
        mean_altitude=705e3,  # meters
        equator_crossing_time=time(10, 30),
        equator_crossing_ascending=False,
        epoch=start,
    ),
    instruments=[
        Instrument(field_of_regard=swath_width_to_field_of_regard(705e3, 185e3))
    ],
)
phoenix = Point(-112.07, 33.45)  # longitude, latitude

observations = collect_observations(
    phoenix, satellite, start, start + timedelta(days=30)
)
statistics = reduce_observations(aggregate_observations(observations))
print(statistics[["samples", "revisit"]])
```

```text
   samples                   revisit
0        5 6 days 02:48:42.426070575
```

It is in view 5 times in 30 days, by day and night, about 6 days apart on average.

<!-- end quickstart -->

The [user guide](https://code-lab-org.github.io/tatc/guide/index.html) lists the functions for other questions, and the [examples](https://code-lab-org.github.io/tatc/examples/index.html) show complete analyses.

<!-- development -->
## Development Installation

To work with the source code, clone the repository and install the tatc library in "editable" mode:
```shell
pip install -e .
```

Note: the following optional dependencies are available with bracket notation: 
 * `pip install -e ".[dev]"`: for development (unit testing, coverage, and linting)
 * `pip install -e ".[docs]"`: for generating documentation
 * `pip install -e ".[examples]"`: for running optional examples (includes `visualization`, `preprocess`, and `airborne`)
 * `pip install -e ".[visualization]"`: for plotting analysis results with `tatc.visualization` (matplotlib and cartopy)
 * `pip install -e ".[osse]"`: for running optional observing system simulation experiment (OSSE) examples, and for `tatc.export`, `preprocess.find_features`, and sampling fields on curvilinear and unstructured grids
 * `pip install -e ".[preprocess]"`: for preprocessing functions (e.g., terrain masks)
 * `pip install -e ".[airborne]"`: for planning flights and modeling sensors with [HyPlan](https://github.com/ryanpavlick/hyplan), whose outputs the airborne preprocessing functions read (these functions do not require HyPlan)
 * `pip install -e ".[tradespace]"`: for parallel trade studies and searches with optimizers (joblib, Optuna, and pymoo)
 * `pip install -e ".[validation]"`: for running validation notebooks (includes `examples`)

Multiple optional dependencies can be installed with a comma-separated list (e.g., `pip install -e ".[dev,examples]"`)

## Development Tools

Development tools are applicable when working with the source code.

### Unit Tests

Run unit tests with pytest (installed with the `dev` optional dependencies):
```shell
pytest
```

Tests can run in parallel with `pytest-xdist` (e.g., with 8 workers):
```shell
pytest -n 8
```

Run a subset of tests by file, or by a keyword expression with `-k`:
```shell
pytest tests/analysis/test_point_sampling.py -k "geodataframe"
```

The tests are written with `unittest`, so `python -m unittest` also runs them without pytest.

Unit tests run the numba-compiled function (see below) compiled, which coverage cannot trace. To include them in a test coverage report, run the tests with the environment variable `NUMBA_DISABLE_JIT=1` (e.g., in bash):
```shell
NUMBA_DISABLE_JIT=1 coverage run -m pytest
```
including html output:
```shell
coverage html
```

### Compiled Functions

One function, which finds the nearest points of a region's boundary to many directions (`_find_nearest_arc_points` in `tatc/utils/_arcs.py`, for `collect_region_observations`), is compiled with numba (`njit(cache=True, parallel=True)`) and runs in parallel over the directions, on as many threads as processors unless the environment variable `NUMBA_NUM_THREADS` sets fewer (the worker processes of a tradespace study use one). Numba is imported only when the function is first needed, so importing tatc does not import it. Numba caches the compiled machine code in `__pycache__` directories next to the source files (or in the directory set by the `NUMBA_CACHE_DIR` environment variable), and recompiles the function if its source file changes. The other numerical functions of `tatc.utils` are numpy expressions, which accept arrays as well as floats.

### Documentation

Generate documentation from the `docs` directory using the command:
```shell
make html
```

### Code Style

This project uses the black code style, applied from the project root:
```shell
black .
```

Pull requests are also linted with pylint, which must score at least 9.0:
```shell
pylint --rcfile=.pylintrc src/tatc
```

<!-- end development -->
## License

This project is licensed under the BSD 3-Clause License &mdash; see
[LICENSE](https://github.com/code-lab-org/tatc/blob/main/LICENSE) for details.

## Citation

If you use TAT-C in your research, please cite it using the metadata in
[CITATION.cff](https://github.com/code-lab-org/tatc/blob/main/CITATION.cff), or the DOI badge above for the latest release.

## Contact

Paul T. Grogan <paul.grogan@asu.edu>

## Acknowledgements

This project was supported in part by the National Aeronautics and Space
Administration (NASA) Earth Science Division (ESD) Earth Science Technology
Office (ESTO) Advanced Information Systems Technology (AIST) program. 
Financial support is acknowledged under NASA grant numbers: NNX17AE06G, 
80NSSC17K0586, 80NSSC20K1118, 80NSSC21K1515, 80NSSC22K1705, 80NSSC24K0575, 
80NSSC24K0921; NASA Jet Propulsion Laboratory subcontracts: 1689594, 1686623, 
1704657, 1705655, 1725054; Texas A \& M University subaward M2403907.

Current Project Team
 * PI: Paul T. Grogan <paul.grogan@asu.edu>
 * Naeun Kim
 * Negin Esmaeili

Project Alumni
 * I. Josue Tapia-Tamayo
 * Suvan Kumar
 * Isaac Feldman
 * Hayden Daly
 * Lindsay Portelli
 * Matthew Sabatini
 * Evan Abel
 * Sigfried Hache