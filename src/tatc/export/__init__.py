"""
Functions to export the results of TAT-C to other tools: tables of results,
imaging plans, data flows, and energy balances as JSON data (`to_dict`, which
`from_dict` reads again), such as for the response of a service; and the
observations of an observing system simulation experiment (OSSE) as
CF-netCDF point files (`to_cf_netcdf`, requires xarray) and as the IODA files
of the Joint Effort for Data assimilation Integration (JEDI, `to_ioda`,
requires netCDF4), both installed with `pip install "tatc[osse]"` and imported
when an export is made.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from .cf import to_cf_netcdf
from .ioda import to_ioda
from .plain import from_dict, to_dict

__all__ = ["from_dict", "to_cf_netcdf", "to_dict", "to_ioda"]
