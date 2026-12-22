"""
Object schemas for orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
from typing import Any

from pydantic import AwareDatetime, BaseModel, Field, model_validator
from typing_extensions import Self

from ... import constants, utils
from ..._core.angles import wrap_degrees
from ..._core.cache import get_cached
from .gp import GeneralPerturbationsOrbit


class _GeneralPerturbationsConversion:
    """
    Conversion of an orbit to its general perturbations orbit, cached on the
    orbit. Mixed into the orbit's class, which gives `_compute_gp_orbit`.
    """

    # pylint: disable=no-member

    def to_gp_orbit(self) -> GeneralPerturbationsOrbit:
        """
        Converts this orbit to a general perturbations orbit representation.
        Reuses a previously-computed conversion (cached on this orbit), since
        `_compute_gp_orbit()` can be expensive (e.g. requires SGP4 fitting).
        Subclasses must implement `_compute_gp_orbit()` rather than
        overriding this method directly.

        Returns:
            GeneralPerturbationsOrbit: the general perturbations orbit
        """
        # keyed by the orbit's field values, so that a copy with changed
        # fields is converted again
        return get_cached(
            self, "gp_orbit", self.model_dump_json(), self._compute_gp_orbit
        )


class _GeneralPerturbationsGetters(_GeneralPerturbationsConversion):
    """
    Getters of the orbital elements of an orbit that is defined other than by
    its elements (such as by a two-line element set, or by a repeat ground
    track), read from its general perturbations orbit at its first element.
    """

    # pylint: disable=no-member

    def get_epoch(self) -> datetime:
        """
        Gets the epoch of the element.

        Returns:
            datetime: the epoch
        """
        return self.to_gp_orbit().get_epoch()

    def get_semimajor_axis(self) -> float:
        """
        Gets the semimajor axis (meters).

        Returns:
            float: the semimajor axis
        """
        return self.to_gp_orbit().get_semimajor_axis()

    def get_mean_altitude(self) -> float:
        """
        Gets the mean altitude (meters) above the WGS 84 mean radius.

        Returns:
            float: the mean altitude
        """
        return self.to_gp_orbit().get_mean_altitude()

    def get_mean_motion(self) -> float:
        """
        Gets the mean motion (degrees per second).

        Returns:
            float: the mean motion
        """
        return self.to_gp_orbit().get_mean_motion()

    def get_orbit_period(self) -> timedelta:
        """
        Gets the orbit period (of the mean motion).

        Returns:
            timedelta: the orbit period
        """
        return self.to_gp_orbit().get_orbit_period()

    def get_inclination(self) -> float:
        """
        Gets the inclination (degrees).

        Returns:
            float: the inclination
        """
        return self.to_gp_orbit().get_inclination()

    def get_eccentricity(self) -> float:
        """
        Gets the eccentricity (float between 0 and 1).

        Returns:
            float: the eccentricity
        """
        return self.to_gp_orbit().get_eccentricity()

    def get_right_ascension_ascending_node(self) -> float:
        """
        Gets the right ascension of ascending node (degrees) of the element.

        Returns:
            float: the right ascension of ascending node
        """
        return self.to_gp_orbit().get_right_ascension_ascending_node()

    def get_perigee_argument(self) -> float:
        """
        Gets the argument of perigee (degrees) of the element.

        Returns:
            float: the argument of perigee
        """
        return self.to_gp_orbit().get_perigee_argument()

    def get_mean_anomaly(self) -> float:
        """
        Gets the mean anomaly (degrees) of the element.

        Returns:
            float: the mean anomaly
        """
        return self.to_gp_orbit().get_mean_anomaly()

    def get_true_anomaly(self) -> float:
        """
        Gets the true anomaly (degrees) of the element.

        Returns:
            float: the true anomaly
        """
        return self.to_gp_orbit().get_true_anomaly()


class OrbitBase(_GeneralPerturbationsConversion, BaseModel):
    """
    Base class for orbits.
    """

    true_anomaly: float = Field(
        default=0, description="True anomaly (degrees).", ge=0, lt=360
    )
    epoch: AwareDatetime = Field(
        default=datetime(2020, 1, 1, tzinfo=timezone.utc),
        description="Timestamp (epoch) of the initial orbital state.",
    )

    @model_validator(mode="after")
    def _validate_perigee(self) -> OrbitBase:
        """
        Validates that the perigee is above the Earth's (mean) surface, as
        it would not be for a semimajor axis specified in kilometers rather
        than meters (which would otherwise silently give invalid results;
        see `analysis._inputs.warn_low_perigees` for altitudes in
        kilometers). A no-op on classes that cannot derive their perigee.
        """
        try:
            perigee = (
                self.get_semimajor_axis() * (1 - self.get_eccentricity())
                - constants.EARTH_MEAN_RADIUS
            )
        except NotImplementedError:
            return self
        if perigee < 0:
            raise ValueError(
                f"perigee altitude ({perigee / 1e3:.0f} km) is below the Earth's "
                "surface: check that altitudes and semimajor axes are in meters"
            )
        return self

    def get_true_anomaly(self) -> float:
        """
        Gets the true anomaly (decimal degrees).

        Returns:
            float: the true anomaly
        """
        return self.true_anomaly

    def get_epoch(self) -> datetime:
        """
        Gets the timestamp (epoch) of the initial orbital state.

        Returns:
            datetime: the epoch
        """
        return self.epoch

    def get_mean_anomaly(self) -> float:
        """
        Gets the mean anomaly (decimal degrees).

        Returns:
            float: the mean anomaly
        """
        return utils.orbital.true_anomaly_to_mean_anomaly(self.true_anomaly)

    def get_semimajor_axis(self) -> float:
        """
        Gets the semimajor axis (meters). Must be implemented by
        subclasses, since OrbitBase has no universal way to derive it.

        Returns:
            float: the semimajor axis
        """
        raise NotImplementedError(
            "get_semimajor_axis() must be implemented in subclasses."
        )

    def get_mean_altitude(self) -> float:
        """
        Gets the mean altitude (meters) above the WGS 84 mean radius.
        Derived from the semimajor axis by default; subclasses that store
        altitude directly (e.g. circular orbits) may override this for
        efficiency.

        Returns:
            float: the mean altitude
        """
        return self.get_semimajor_axis() - constants.EARTH_MEAN_RADIUS

    def get_mean_motion(self) -> float:
        """
        Gets the mean motion (degrees per second). Derived from the
        semimajor axis by default.

        Returns:
            float: the mean motion
        """
        return utils.orbital.semimajor_axis_to_mean_motion(self.get_semimajor_axis())

    def get_orbit_period(self) -> timedelta:
        """
        Gets the approximate orbit period. Derived from the semimajor axis
        by default. Subclasses for which the orbit period is instead the
        defining (independent) quantity -- with semimajor axis derived
        from it, rather than the other way around -- must override this
        method (and cannot rely on this default, which would be
        circular).

        Returns:
            timedelta: the orbit period
        """
        return timedelta(
            seconds=utils.orbital.semimajor_axis_to_orbit_period(
                self.get_semimajor_axis()
            )
        )

    def get_inclination(self) -> float:
        """
        Gets the inclination (degrees). Must be implemented by subclasses,
        since OrbitBase has no universal way to derive it.

        Returns:
            float: the inclination
        """
        raise NotImplementedError(
            "get_inclination() must be implemented in subclasses."
        )

    def get_right_ascension_ascending_node(self) -> float:
        """
        Gets the right ascension of ascending node (degrees). Must be
        implemented by subclasses, since OrbitBase has no universal way to
        derive it.

        Returns:
            float: the right ascension of ascending node
        """
        raise NotImplementedError(
            "get_right_ascension_ascending_node() must be implemented in subclasses."
        )

    def get_eccentricity(self) -> float:
        """
        Gets the eccentricity (float between 0 and 1). Must be
        implemented by subclasses, since OrbitBase has no universal way to
        derive it.

        Returns:
            float: the eccentricity
        """
        raise NotImplementedError(
            "get_eccentricity() must be implemented in subclasses."
        )

    def get_perigee_argument(self) -> float:
        """
        Gets the perigee argument (degrees). Must be implemented by
        subclasses, since OrbitBase has no universal way to derive it.

        Returns:
            float: the perigee argument
        """
        raise NotImplementedError(
            "get_perigee_argument() must be implemented in subclasses."
        )

    def _compute_gp_orbit(self) -> GeneralPerturbationsOrbit:
        """
        Computes a general perturbations orbit representation of this
        orbit, without caching, by constructing an intermediate
        KeplerianOrbit from this orbit's getter methods. Subclasses for
        which this generic Keplerian-element construction does not apply
        (e.g. KeplerianOrbit itself, which would otherwise recurse
        infinitely) must override this method.

        Returns:
            GeneralPerturbationsOrbit: the general perturbations orbit
        """
        # deferred import to avoid a circular import (keplerian.py imports
        # OrbitBase from this module); the cycle is real but harmless since
        # this import only runs after both modules have finished loading
        # pylint: disable-next=import-outside-toplevel,cyclic-import
        from .keplerian import KeplerianOrbit

        return KeplerianOrbit(
            semimajor_axis=self.get_semimajor_axis(),
            inclination=self.get_inclination(),
            right_ascension_ascending_node=self.get_right_ascension_ascending_node(),
            eccentricity=self.get_eccentricity(),
            perigee_argument=self.get_perigee_argument(),
            true_anomaly=self.get_true_anomaly(),
            epoch=self.get_epoch(),
        ).to_gp_orbit()

    def get_derived_orbit(self, delta_mean_anomaly: float, delta_raan: float) -> Self:
        """
        Gets a derived orbit (of the same kind) with perturbations to the
        mean anomaly and right ascension of ascending node.

        Args:
            delta_mean_anomaly (float):  Delta mean anomaly (degrees).
            delta_raan (float):  Delta right ascension of ascending node (degrees).

        Returns:
            Self: the derived orbit
        """
        true_anomaly = utils.orbital.mean_anomaly_to_true_anomaly(
            wrap_degrees(self.get_mean_anomaly() + delta_mean_anomaly),
            self.get_eccentricity(),
        )
        return self.model_copy(
            update={
                "true_anomaly": wrap_degrees(true_anomaly),
                **self._get_shifted_node(delta_raan),
            }
        )

    def _get_shifted_node(self, delta_raan: float) -> dict[str, Any]:
        """
        Gets the field that places the ascending node (by default, its right
        ascension), shifted by a change in the right ascension of ascending
        node.

        Args:
            delta_raan (float): The change (degrees).

        Returns:
            dict[str, Any]: the field's name and value
        """
        return {
            "right_ascension_ascending_node": wrap_degrees(
                self.get_right_ascension_ascending_node() + delta_raan
            )
        }
