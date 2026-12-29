"""
Visualizes the results of TAT-C analyses with matplotlib and cartopy
(optional dependencies, imported when a plot is drawn: `pip install
"tatc[visualization]"`).

Maps (see `tatc.visualization.maps`) draw layers in longitude and latitude
on map axes in a projection (`create_map`): results colored by a value or by
group (`plot_map`), the tracks of platforms (`plot_track`), ground stations
(`plot_stations`), and the azimuths of soundings (`plot_azimuths`); gridded
layers (see `tatc.visualization.fields`) draw fields (`plot_field`) and the
density of samples (`plot_density`).
Statistics (see `tatc.visualization.statistics`) plot a statistic of targets
with its distribution (`plot_statistic_map`), cumulative distributions
(`plot_cdf`), and samples in local time of day (`plot_local_times`).
Animations (see `tatc.visualization.animation`) draw results over a sequence
of times (`animate_results`), or any layers (`animate_map`), which are
shown in notebooks (`show_animation`) or saved (`save_animation`) as compact
animated images.
"""

from ._common import COLORS, GRAY, INK, LAND, MISSING, WATER
from .animation import animate_map, animate_results, save_animation, show_animation
from .fields import plot_density, plot_field
from .maps import (
    create_map,
    get_projection,
    plot_azimuths,
    plot_map,
    plot_stations,
    plot_track,
)
from .statistics import Statistic, plot_cdf, plot_local_times, plot_statistic_map

__all__ = [
    "COLORS",
    "GRAY",
    "INK",
    "LAND",
    "MISSING",
    "WATER",
    "Statistic",
    "animate_map",
    "animate_results",
    "create_map",
    "get_projection",
    "plot_azimuths",
    "plot_cdf",
    "plot_density",
    "plot_field",
    "plot_local_times",
    "plot_map",
    "plot_stations",
    "plot_statistic_map",
    "plot_track",
    "save_animation",
    "show_animation",
]
