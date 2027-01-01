"""
Trade space analysis of constellations.

A trade study declares a design space (`DesignSpace`), evaluates its designs
in replicates that draw its uncertain parameters (`Study`, or
`ObservationStudy` for the observations, deployment, costs, and failures of
constellations) into results (a row per replicate), judges designs by
criteria (`Criteria`) on summaries of the results (`summarize`, a row per
design) and their Pareto efficiency (`pareto_front`), and settles the
uncertainty of its replicates (`refine`, `confirm`), or finds efficient
designs of spaces too large to enumerate (`screen`, `optimize_optuna`,
`optimize_pymoo`).

This package exports the functions and classes of trade studies, and the
outcomes of their steps (such as `Refinement`), for type hints. The parts
from which they are made are in its modules: the general modules of trade
studies (such as fingerprints), and, in the subpackage `missions`, those of
constellations and their missions (such as the layouts of constellations and
the simulation of missions). The former paths of the modules of missions
(such as `tatc.tradespace.cost`) are deprecated.

The distributions of lives `Exponential`, `Weibull`, `Bathtub`, and
`Piecewise` are renamed `ExponentialLifetime`, `WeibullLifetime`,
`BathtubLifetime`, and `PiecewiseLifetime`; the former names are deprecated.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from typing import Any

from .._core.moved import MOVED as _MOVED
from .._core.moved import get_moved_module as _get_moved_module
from .attribution import Attribution, attribute_variance
from .benefits import (
    Application,
    PowerLawTransfer,
    UsefulRange,
    compare_cost_effectiveness,
    efficient_frontier,
    evaluate_portfolios,
)
from .missions.cache import SatelliteCache
from .missions.cashflows import (
    CashFlows,
    Economics,
    Payment,
    Periods,
    Revenue,
    integrate,
)
from .comparison import exceedance, target_curves, value_of_flexibility
from .confirmation import Confirmation, confirm
from .missions.constellations import (
    build_constellation,
    count_planes,
    count_satellites,
    layout_of,
    mog_space,
    planes_space,
    repeat_track_space,
    soc_space,
    sso_planes_space,
    walker_space,
)
from .missions.cost import (
    Component,
    CostModel,
    GroundCost,
    GroundServicePrices,
    LaunchCost,
    OperationsCost,
    SatelliteCost,
    Triangular,
    lease_rate,
    price_ground_services,
    risk_space,
)
from .criteria import Across, Criteria, Requirement
from .missions.deployment import DeploymentSchedule, Stage
from .games import (
    Game,
    GameStatistic,
    Payoffs,
    deviation_loss,
    risk_dominance,
    strategic_outcomes,
)
from .missions.delays import (
    Delay,
    ExponentialDelay,
    RecordedDelay,
    TriangularDelay,
)
from .missions.failures import (
    BathtubLifetime,
    ExponentialLifetime,
    FailureModel,
    PiecewiseLifetime,
    RestorationPolicy,
    WeibullLifetime,
    _renamed,
    policy_space,
)
from .missions.joint import (
    JointSparesMetrics,
    JointSupplyChain,
    evaluate_joint_spares,
    simulate_joint_spares,
)
from .missions.resupply import JointResupply, JointSparesPolicy
from .missions.staging import (
    PassageDiscounts,
    StagedPath,
    ThresholdStaging,
    expected_discounts,
    optimal_path,
    threshold_stages,
)
from .nodes import (
    Categorical,
    Choice,
    Derived,
    Fixed,
    Infeasible,
    Integer,
    Real,
    Repeat,
    Subset,
    Uncertain,
)
from .missions.observations import ObservationStudy, Observations, Targets
from .missions.responses import ResponseMetrics
from .optimization import Search, optimize_optuna, optimize_pymoo
from .operators import make_pymoo_operators
from .processes import (
    GeometricBrownianMotion,
    LogisticGrowth,
    OrnsteinUhlenbeck,
    Paths,
    PoissonProcess,
    Threshold,
)
from .pareto import hypervolume, hypervolume_progress, pareto_front, pareto_ranks
from .missions.event_options import (
    LaunchOnDemand,
    ManeuverOnDemand,
    ResponseComparison,
    ResponseOption,
    compare_responses,
)
from .missions.histories import summarize_scenarios
from .missions.maneuvers import ManeuverPlan, ManeuverPlanner
from .missions.plans import Failures, MissionPlan
from .missions.ordering import OrderPolicy, OrderState, PlaneOrder, ReorderRule
from .missions.propellant import DeltaVUse, PropellantSupply
from .missions.replenishment import OrderPlan, OrderTable, ReplenishmentModel
from .missions.stocking import StockTable
from .missions.servicing import ServicingPolicy
from .missions.sharing import SharedPlan, SharedStockModel, SharedTable
from .missions.transfers import MissionTransfers
from .plotting import (
    COLORS,
    GRAY,
    INK,
    plot_designs,
    plot_exceedance,
    plot_means,
    plot_progress,
    plot_shares,
    style_axes,
    use_style,
)
from .record import StudyRecord, record_study
from .references import configure, value_of
from .refinement import Refinement, refine
from .relationships import CostRelationship, escalate
from .scenarios import robustness
from .screening import Screening, screen
from .sensitivity import main_effects, sensitivity
from .space import Design, DesignSpace
from .missions.spares import (
    ParkingTransfers,
    SparesCost,
    SparesMetrics,
    SparesPolicy,
    SupplyChain,
    evaluate_spares,
    get_parking_transfers,
    simulate_spares,
    spares_space,
)
from .missions.stations import StationSelection, select_ground_stations
from .statistics import (
    Maximum,
    Mean,
    Minimum,
    Probability,
    Quantile,
    StandardDeviation,
    Statistic,
)
from .store import ResultStore
from .study import Study
from .summary import pareto_probability, summarize
from .utility import ExponentialUtility, LinearUtility, PiecewiseUtility, Utility

__all__ = [
    # design spaces
    "Categorical",
    "Choice",
    "Derived",
    "Design",
    "DesignSpace",
    "Fixed",
    "Infeasible",
    "Integer",
    "Real",
    "Repeat",
    "Subset",
    "Uncertain",
    "build_constellation",
    "compare_responses",
    "configure",
    "count_planes",
    "count_satellites",
    "layout_of",
    "mog_space",
    "repeat_track_space",
    "planes_space",
    "policy_space",
    "soc_space",
    "spares_space",
    "sso_planes_space",
    "value_of",
    "walker_space",
    # studies
    "BathtubLifetime",
    "CashFlows",
    "Component",
    "CostModel",
    "Delay",
    "DeltaVUse",
    "DeploymentSchedule",
    "Economics",
    "ExponentialDelay",
    "ExponentialLifetime",
    "FailureModel",
    "Failures",
    "GeometricBrownianMotion",
    "LaunchCost",
    "LogisticGrowth",
    "LaunchOnDemand",
    "ManeuverOnDemand",
    "ManeuverPlan",
    "ManeuverPlanner",
    "ResponseComparison",
    "ResponseOption",
    "MissionPlan",
    "MissionTransfers",
    "ObservationStudy",
    "Observations",
    "OperationsCost",
    "GroundCost",
    "GroundServicePrices",
    "CostRelationship",
    "OrnsteinUhlenbeck",
    "Paths",
    "Payment",
    "Periods",
    "PiecewiseLifetime",
    "PoissonProcess",
    "PropellantSupply",
    "RecordedDelay",
    "ResponseMetrics",
    "RestorationPolicy",
    "OrderPolicy",
    "OrderState",
    "OrderPlan",
    "OrderTable",
    "PlaneOrder",
    "StockTable",
    "ReorderRule",
    "ReplenishmentModel",
    "ResultStore",
    "Revenue",
    "SatelliteCache",
    "SatelliteCost",
    "ServicingPolicy",
    "SharedPlan",
    "SharedStockModel",
    "SharedTable",
    "PassageDiscounts",
    "Stage",
    "StagedPath",
    "Study",
    "Targets",
    "Threshold",
    "ThresholdStaging",
    "Triangular",
    "TriangularDelay",
    "WeibullLifetime",
    "expected_discounts",
    "integrate",
    "optimal_path",
    "risk_space",
    "lease_rate",
    "price_ground_services",
    "StationSelection",
    "select_ground_stations",
    "ParkingTransfers",
    "SparesCost",
    "SparesMetrics",
    "SparesPolicy",
    "SupplyChain",
    "evaluate_spares",
    "JointSparesMetrics",
    "JointSparesPolicy",
    "JointResupply",
    "JointSupplyChain",
    "evaluate_joint_spares",
    "simulate_joint_spares",
    "get_parking_transfers",
    "simulate_spares",
    "escalate",
    "threshold_stages",
    # criteria and summaries
    "Across",
    "Application",
    "Criteria",
    "ExponentialUtility",
    "Game",
    "GameStatistic",
    "LinearUtility",
    "Maximum",
    "Mean",
    "Minimum",
    "Payoffs",
    "PiecewiseUtility",
    "PowerLawTransfer",
    "Probability",
    "Quantile",
    "Requirement",
    "StandardDeviation",
    "Statistic",
    "UsefulRange",
    "Utility",
    "compare_cost_effectiveness",
    "deviation_loss",
    "efficient_frontier",
    "evaluate_portfolios",
    "exceedance",
    "hypervolume",
    "hypervolume_progress",
    "main_effects",
    "pareto_front",
    "pareto_probability",
    "pareto_ranks",
    "risk_dominance",
    "robustness",
    "sensitivity",
    "strategic_outcomes",
    "summarize",
    "summarize_scenarios",
    "target_curves",
    "value_of_flexibility",
    # records
    "StudyRecord",
    "record_study",
    # refinement and searches
    "Attribution",
    "Confirmation",
    "Refinement",
    "Screening",
    "Search",
    "attribute_variance",
    "confirm",
    "make_pymoo_operators",
    "optimize_optuna",
    "optimize_pymoo",
    "refine",
    "screen",
    # plots
    "COLORS",
    "GRAY",
    "INK",
    "plot_designs",
    "plot_exceedance",
    "plot_means",
    "plot_progress",
    "plot_shares",
    "style_axes",
    "use_style",
]


def __getattr__(name: str) -> Any:
    # the former modules of missions (deprecated)
    if f"{__name__}.{name}" in _MOVED:
        return _get_moved_module(__name__, name)
    # the former names of the distributions of lives (deprecated)
    return _renamed(name, __name__)
