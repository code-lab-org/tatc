===========
Trade Space
===========

.. automodule:: tatc.tradespace
   :no-members:

The :doc:`../../examples/tradespace/index` shows each step on a study of the
observations of constellations, one step at a time.

Steps of a Trade Study
======================

A trade study takes a few steps, each of which takes the outcome of the one
before::

    from tatc.tradespace import (
        Criteria, DesignSpace, Integer, ResultStore, Study, Uncertain,
        confirm, refine, summarize,
    )

    space = DesignSpace(planes=Integer(1, 4), per_plane=Integer(1, 4), seed=Uncertain.seed())
    study = Study(space, build, evaluate, replicates=5, store=ResultStore("results.sqlite"))
    results = study.run()  # a row per design and replicate

    criteria = Criteria({"satellites": "min", "coverage": "max"})
    summary = summarize(results, criteria)  # a row per design, with `pareto`
    front = summary[summary.pareto]

    refinement = refine(study, criteria, results)  # replicates where efficiency is uncertain
    confirmation = confirm(study, criteria, refinement.results, refinement.designs)  # with new replicates

1. **Define** a design space (:doc:`define`): design variables, choices and
   repetitions, constraints, and uncertain parameters, which each replicate
   of a design draws.
2. **Evaluate** designs with a study (:doc:`evaluate`): a function builds
   each realized design and another evaluates it, in parallel, with a store
   of the evaluations. An `ObservationStudy` evaluates the observations of
   constellations, and their deployment, costs, and failures
   (:doc:`missions`).
3. **Judge** designs by criteria (:doc:`judge`): objectives and
   requirements on statistics of their replicates, summarized with a row per
   design, and their Pareto efficiency.
4. **Settle** the uncertainty of the replicates, or **search** spaces too
   large to enumerate (:doc:`search`). Each of these steps takes a study and
   criteria, and returns its `results`, the `summary` of its designs, the
   `designs` themselves, for the next step, and its `criteria` (as an outcome,
   such as a `Refinement`, see :doc:`search`).
5. **Record** the study (:doc:`record`), to review and to keep: its
   decisions, assumptions, requirements, and results, with their units and
   sources, in a file that opens without its code.

Results and Summaries
=====================

A study gives **results**: a row per evaluation (a design in a replicate,
and a scenario), with the key of the design (`design`), the `replicate`, the
values of the design by path (see `Design.flat`), whether it is `feasible`,
and its metrics. A **summary** has a row per design (and per group of the
criteria's `by`): statistics over its feasible replicates, the number of
them (`replicates`), the share of its replicates that are `feasible` (which
requirements may name), and the values of the design, and, of criteria, the
`violation` of their requirements, whether the design meets them
(`meets_requirements`), and whether it is efficient (`pareto`). Functions
take one or the other:

.. list-table::
   :header-rows: 1

   * - Take results (a row per replicate)
     - Take summaries (a row per design)
   * - `summarize`, `pareto_probability`, `hypervolume_progress`,
       `robustness`, `strategic_outcomes`, `exceedance`,
       `value_of_flexibility`, `target_curves`, `refine`, `confirm`,
       `plot_means`
     - `pareto_front`, `pareto_ranks`, `hypervolume`, `sensitivity`,
       `main_effects`, `plot_designs`

The functions of summaries raise an error if a design has several rows, as
in the results of a study: summarize them first. The steps that evaluate
designs (such as `confirm` and `attribute_variance`) take designs, their
keys, or rows of either (see `DesignSpace.designs_of`).

Columns
-------

Columns named after a metric or a statistic take a suffix after a space,
and columns that TAT-C defines are named in snake case:

* statistics over the replicates of a design: named by the criteria, or by
  convention if given without names (see `Statistic.name`, such as
  `"cost p70"` for `Quantile("cost", 0.7)`), the means of metrics by
  their names, each mean followed by its spread, `<metric> std` and
  `<metric> se` (by `summarize`, and by `pareto_probability`, which gives
  the standard error of an objective that is not a mean by its bootstrap,
  left out where they are zero for every design), and of confirmed designs,
  `<statistic> selected` (by the replicates that selected them) and
  `<objective> optimism`. A statistic other than the mean of a metric must not have the
  name of a column of the results.
* statistics within a replicate, over the mission of a design (see
  `ObservationStudy`): `<metric> mission` (the mean over the phases of the
  mission), `<metric> time` (when the phases first meet a requirement), and,
  over the histories of its failures, `<column> histories p<percent>`,
  `<column> histories std`, and `P(<requirement>) histories`, and over the
  scenarios of uncertain processes (see `Economics.scenarios`),
  `<column> scenarios se`, `<column> scenarios p<percent>`,
  `<column> scenarios std`, and `P(<requirement>) scenarios`.
* measures of a game between actors (see `Game`): `risk dominance`,
  `deviation loss <actor>`, and `gain <actor>`, and the payoffs of strategic
  outcomes (see `strategic_outcomes`): `<metric> <outcome>` and
  `feasible <outcome>`.
* cash flows of a mission (see `CashFlows.metrics`): `npv`, `income
  present`, and `<income> present` of each item of income, beside the costs
  (`cost present` and others).
* columns of judgments: `violation`, `meets_requirements`, `pareto`,
  `pareto_rank`, `pareto_probability`, `requirements_probability`,
  `pareto_trace`, `max_regret`, and the `<scenario> regret` of each scenario.

Designs and Their Variants
==========================

Results keep the values of designs, from which `DesignSpace.designs_of`
rebuilds them, so that the steps of a study take designs as `Design`
objects, their keys, or rows of a summary or of results. A design gives its
values by attribute (`d.layout.planes`) or by the path of a column of the
results (`d["layout.walker.planes"]`, see `Values`), and a study realizes
it as it evaluates it (`Study.realize`, and, of an `ObservationStudy`,
`satellites_of`, `observations_of`, and `mission_of`, whose `Mission` gives
its deployment, phases, cost estimate, and histories)::

    confirmation = confirm(study, criteria, results, summary[summary.pareto])

A variant of a design space adds or replaces children
(`DesignSpace.extend`), and its designs take the decisions of a design of
the other (`DesignSpace.design`). A variant of a study replaces some of its
arguments (`Study.replace`)::

    policies = space.extend(policy=policy_space(orbit_spares=Integer(0, 1)))
    designs = [policies.design(d, policy=p) for d in front_designs for p in policy_designs]
    results = study.replace(space=policies, replicates=20).run(designs)

The parts of an `ObservationStudy` (such as its targets and mission plan)
refer to values of designs by a `Reference` (see
:py:data:`tatc.tradespace.references.Reference`): a name or path of a
value, or a function of the realized design. A study checks that its names
and paths name values of its designs when it is defined, suggesting the name
meant by a misspelled one.

Stores of Results
=================

A `ResultStore` keeps the evaluations of studies, keyed by the fingerprint
of each study's definition (see `Study.fingerprint`), so that a study that is
run again takes its evaluations from the store, and variants of a study
(other settings, design spaces, or scenarios) share a store without mixing
their evaluations. A namespace of the store identifies only what
fingerprints cannot see (such as data that the functions read from files). A
study whose functions change an object as it runs, such as a cache of their
own, is warned that the store does not reuse its evaluations in the session. A
study also warns if the store has evaluations of the same study with other code
(of its functions, of TAT-C, or of Python), which it does not reuse
(`Study.prune` removes them, and not the evaluations of other studies that
share the store). A store is to reuse evaluations on the computers of a study:
to keep a study for years, or to give it to others, record it (see
:doc:`record`).

The parts of a large study may run on several computers, each with a store of
its own. `ResultStore.merge` adds their evaluations to one store, with which
the study evaluates only what no part did:

.. code-block:: python

    # on each computer (of number `part`, of `parts`)
    study.run(designs[part::parts])

    # then, with the stores of all parts
    study.store.merge(*Path("parts").glob("*.sqlite"))
    results = study.run(designs)

.. toctree::
  :maxdepth: 1

  define
  evaluate
  judge
  search
  record
  missions
