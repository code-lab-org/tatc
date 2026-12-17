"""
Defines object schemas.
"""

from .air import Aircraft, Trajectory
from .architecture import ActiveWindow, Architecture, Relay
from .agility import Agility
from .attitude import (
    Attitude,
    AttitudeSchedule,
    AttitudeSegment,
    GlintAttitude,
    TargetAttitude,
)
from .communication import (
    AllReceivers,
    AllTransmitters,
    Band,
    DataFlow,
    DataGeneration,
    LinkMode,
    MultibeamPayload,
    Receiver,
    RelayCommunications,
    ShannonModem,
    SpacecraftCommunications,
    StationCommunications,
    Transmitter,
    get_link_modes,
)
from .instrument import (
    AllInstruments,
    ConicalInstrument,
    InSituInstrument,
    Instrument,
    LimbSounder,
    OccultationReceiver,
    PixelShape,
    PointedInstrument,
    RecordingYield,
    ScanDirection,
    ScanStart,
)
from .orbit import (
    AllOrbits,
    CircularOrbit,
    GeneralPerturbationsOrbit,
    GeosynchronousOrbit,
    KeplerianOrbit,
    MolniyaOrbit,
    RepeatGroundTrackOrbit,
    SunSynchronousOrbit,
    TundraOrbit,
    TwoLineElements,
)
from .resources import InstrumentPerformance, InstrumentResources, SpacecraftResources
from .space import (
    AllSpaceObjects,
    CommonGroundTrackConstellation,
    MOGConstellation,
    Satellite,
    SOCConstellation,
    TrainConstellation,
    WalkerConfiguration,
    WalkerConstellation,
)
from .surface import (
    AllSurfaceObjects,
    GroundStation,
    Point,
    RadarBand,
    RadarStation,
    SurfacePlatform,
    TerrainMask,
)

AllPlatforms = Satellite | Aircraft | SurfacePlatform | RadarStation
"""
Observing platforms: satellites, aircraft, fixed surface platforms, and
radar stations (see `tatc.analysis.collect_footprints`).
"""

__all__ = [
    "AllReceivers",
    "AllTransmitters",
    "Band",
    "DataFlow",
    "DataGeneration",
    "LinkMode",
    "MultibeamPayload",
    "Receiver",
    "RelayCommunications",
    "ShannonModem",
    "SpacecraftCommunications",
    "StationCommunications",
    "Transmitter",
    "get_link_modes",
    "ActiveWindow",
    "Aircraft",
    "AllInstruments",
    "AllOrbits",
    "AllPlatforms",
    "AllSpaceObjects",
    "AllSurfaceObjects",
    "Architecture",
    "Attitude",
    "AttitudeSchedule",
    "AttitudeSegment",
    "Agility",
    "CircularOrbit",
    "CommonGroundTrackConstellation",
    "ConicalInstrument",
    "GeneralPerturbationsOrbit",
    "GeosynchronousOrbit",
    "GroundStation",
    "InSituInstrument",
    "Instrument",
    "InstrumentPerformance",
    "InstrumentResources",
    "KeplerianOrbit",
    "LimbSounder",
    "MOGConstellation",
    "MolniyaOrbit",
    "OccultationReceiver",
    "RepeatGroundTrackOrbit",
    "PixelShape",
    "Point",
    "PointedInstrument",
    "RadarBand",
    "RecordingYield",
    "RadarStation",
    "Relay",
    "SOCConstellation",
    "Satellite",
    "ScanDirection",
    "ScanStart",
    "SpacecraftResources",
    "SunSynchronousOrbit",
    "SurfacePlatform",
    "TargetAttitude",
    "GlintAttitude",
    "TerrainMask",
    "Trajectory",
    "TrainConstellation",
    "TundraOrbit",
    "TwoLineElements",
    "WalkerConfiguration",
    "WalkerConstellation",
]
