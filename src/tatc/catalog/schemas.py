"""
Object schemas for catalog entries of validated instruments, and the payloads
built from them, gathered from the modules that define them: entries and their
configurations (`tatc.catalog.entries`), the specifications of their values
(`tatc.catalog.specifications`), soundings (`tatc.catalog.soundings`), and tilt
schedules (`tatc.catalog.tilt_schedules`). The schemas of their validation
records are in `tatc.catalog.records`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from .entries import Configuration, DataProduct, InstrumentEntry, InstrumentPayload
from .soundings import AllSoundings, LimbScan, Occultation, Reflection, ScanStart
from .specifications import (
    InstrumentSpecification,
    PerformanceSpecification,
    Provenance,
    ReceiverSpecification,
    RelayServiceSpecification,
    ResourceSpecification,
    SpacecraftCommunicationsSpecification,
    SpacecraftResourceSpecification,
    StationCommunicationsSpecification,
    TransmitterSpecification,
)
from .tilt_schedules import TiltSchedule

__all__ = [
    "AllSoundings",
    "Configuration",
    "DataProduct",
    "InstrumentEntry",
    "InstrumentPayload",
    "InstrumentSpecification",
    "LimbScan",
    "Occultation",
    "PerformanceSpecification",
    "Provenance",
    "ReceiverSpecification",
    "Reflection",
    "RelayServiceSpecification",
    "ResourceSpecification",
    "ScanStart",
    "SpacecraftCommunicationsSpecification",
    "SpacecraftResourceSpecification",
    "StationCommunicationsSpecification",
    "TiltSchedule",
    "TransmitterSpecification",
]
