=======================
Criteria and Summaries
=======================

.. api-summary::

Criteria, Statistics, and Requirements
======================================

.. automodule:: tatc.tradespace.criteria
   :no-members:

.. autoclass:: tatc.tradespace.Criteria
   :members: names, metrics

.. autoclass:: tatc.tradespace.Requirement
   :members: met, violation

.. autoclass:: tatc.tradespace.Across

.. autodata:: tatc.tradespace.criteria.Objectives

.. autodata:: tatc.tradespace.criteria.Direction

.. autodata:: tatc.tradespace.criteria.Rule

.. automodule:: tatc.tradespace.statistics
   :no-members:

.. autodata:: tatc.tradespace.statistics.Operator

.. autoclass:: tatc.tradespace.Mean

.. autoclass:: tatc.tradespace.StandardDeviation

.. autoclass:: tatc.tradespace.Minimum

.. autoclass:: tatc.tradespace.Maximum

.. autoclass:: tatc.tradespace.Quantile

.. autoclass:: tatc.tradespace.Probability

.. autoclass:: tatc.tradespace.Statistic
   :members: name, metric, reduce

Summaries
=========

.. automodule:: tatc.tradespace.summary
   :no-members:

.. autofunction:: tatc.tradespace.summarize

.. autofunction:: tatc.tradespace.pareto_probability

Pareto Efficiency
=================

.. automodule:: tatc.tradespace.pareto
   :no-members:

.. autofunction:: tatc.tradespace.pareto_front

.. autofunction:: tatc.tradespace.pareto_ranks

.. autofunction:: tatc.tradespace.hypervolume

.. autofunction:: tatc.tradespace.hypervolume_progress

Comparisons
===========

.. automodule:: tatc.tradespace.comparison
   :no-members:

.. autofunction:: tatc.tradespace.exceedance

.. autofunction:: tatc.tradespace.value_of_flexibility

.. autofunction:: tatc.tradespace.target_curves

Scenarios
=========

.. automodule:: tatc.tradespace.scenarios
   :no-members:

.. autofunction:: tatc.tradespace.robustness

Games
=====

.. automodule:: tatc.tradespace.games
   :no-members:

.. autoclass:: tatc.tradespace.Game
   :members: actors, influence, risk_dominance, deviation_loss, gain, viability, evaluate

.. autoclass:: tatc.tradespace.Payoffs
   :members: of

.. autofunction:: tatc.tradespace.strategic_outcomes

.. autoclass:: tatc.tradespace.GameStatistic
   :members: values_of

.. autofunction:: tatc.tradespace.deviation_loss

.. autofunction:: tatc.tradespace.risk_dominance

Sensitivity
===========

.. autofunction:: tatc.tradespace.sensitivity

.. autofunction:: tatc.tradespace.main_effects

Utility
=======

.. automodule:: tatc.tradespace.utility
   :no-members:

.. autoclass:: tatc.tradespace.Utility
   :members: columns, scaling, evaluate, __call__

.. autoclass:: tatc.tradespace.LinearUtility

.. autoclass:: tatc.tradespace.ExponentialUtility

.. autoclass:: tatc.tradespace.PiecewiseUtility

Benefits of Observing Systems
=============================

.. automodule:: tatc.tradespace.benefits
   :no-members:

.. autoclass:: tatc.tradespace.Application
   :members: variables, attributes, scores, contributions, variable_benefits, benefit, best_by_variable

.. autoclass:: tatc.tradespace.UsefulRange

.. autofunction:: tatc.tradespace.evaluate_portfolios

.. autofunction:: tatc.tradespace.efficient_frontier

.. autoclass:: tatc.tradespace.PowerLawTransfer
   :members: slope, linearized

.. autofunction:: tatc.tradespace.compare_cost_effectiveness

.. autodata:: tatc.tradespace.benefits.Table

Plots
=====

.. automodule:: tatc.tradespace.plotting
   :no-members:

.. autofunction:: tatc.tradespace.plot_designs

.. autofunction:: tatc.tradespace.plot_means

.. autofunction:: tatc.tradespace.plot_exceedance

.. autofunction:: tatc.tradespace.plot_progress

.. autofunction:: tatc.tradespace.plot_shares

.. autofunction:: tatc.tradespace.style_axes

.. autofunction:: tatc.tradespace.use_style

.. autodata:: tatc.tradespace.plotting.STYLE
   :annotation:

The plots share the colors of maps: :data:`tatc.visualization.COLORS` (of
groups), :data:`tatc.visualization.INK` (of text and the rings of efficient
designs), and :data:`tatc.visualization.GRAY` (of references).
