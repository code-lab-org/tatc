=============
Trade Studies
=============

These notebooks test correlated cost risk, production blocks, and study periods against a published cost analysis of NSOSA constellations, and perform a published trade study of a federated Earth-observation and broadband satellite system, whose designs are judged by their net present value and the risk dominance of the game between their owners, a published trade study of staged deployment of multi-layer broadband mega-constellations under demand uncertainty, whose strategies are judged by their value of flexibility, a published technical comparison of three broadband constellations in low Earth orbit, from their link budgets to the throughput their demand, ground stations, and inter-satellite links allow, a published observing system simulation study of radio occultation constellations for the ionosphere, whose designs are judged by their daily profile counts by latitude region, compared with the profiles that COSMIC and COSMIC-2 recorded, and with COSMIC-2's recording yields, two published studies of the selection of commercial ground stations for satellites and constellations in low Earth orbit, whose networks are judged by the data they downlink, their longest gap between contacts, and their cost, the radio occultation architectures of NOAA's analysis of alternatives, whose baseline's daily profile counts by latitude band are compared with each mission's geometry and demonstrated counts, and a published study of the altitudes of very low Earth orbit satellites, whose payloads are sized for their resolution and whose drag is compensated by electric thrusters, sized with the solar arrays and batteries that power them, and a published study of the capture latency of nanosatellite constellations for fires and landslides, whose visits are judged by latitude, inclination, swath, and orbital planes, and whose captures are scheduled within a budget by seasonal densities of past events, and a published study of the time Sentinel-2 needs for a cloud-free image, whose passes are compared with its archive's acquisitions and whose chances of a clear sky are taken from climatologies of MODIS and ERA5 cloud fraction, and a published trade of the latency of Earth observation data against the cost of ground station networks, with and without inter-satellite links, and an audit of a published benchmark of agile satellite scheduling, whose access windows, computed by Orekit, cross-check TAT-C's orbits and viewing geometry, and whose published schedules are checked against its stated model of agility, and a published study of the collision risk of optical satellites sized for their resolution and of constellations of them sized for coverage, in the flux of debris of ESA's MASTER model, and a published method of designing constellation patterns for regional coverage on a common repeat ground track, whose patterns of the fewest satellites are a binary integer linear program, and a published multi-echelon spares strategy of a mega-constellation, whose spares in each plane are resupplied from parking orbits that drift under the planes, and NOAA's assessment of the benefit of observing systems as the satisfaction of applications' requirements, whose constellations are judged by their incremental cost effectiveness and efficient frontier, with the performance of a microwave sounder derived from TAT-C's simulation, and the GPS constellation from 1989 to 2026, whose satellites launched on need, late launches, and stand-downs after launch failures are compared with an exact formula, with recorded launches, and with the U.S. Government Accountability Office's prediction of the effect of late satellites, and two published spares policies of a mega-constellation, whose missing satellites and costs are compared with those of simulated missions, and the coverage of a smaller constellation against the cost of its spares, and the propellant that the Tropical Rainfall Measuring Mission used and when it ran out, and the instruments that eight NOAA and MetOp satellites lost before they stopped, and two published models of the repair of satellites in orbit, whose costs and waits for a servicer are compared with those of simulated missions, and the optimal orders of 24 published inventory problems and of a published study of satellite constellations, whose method finds when a constellation should replace its satellites, given how many are left and how long its mission lasts. Their headline results are collected in the :doc:`../summary`.

.. toctree::
  :maxdepth: 1

  ValidateCostVarianceNSOSA.ipynb
  ValidateRiskDominanceFSS.ipynb
  ValidateStagedDeploymentMLSD.ipynb
  ValidateStationSelectionGSaaS.ipynb
  ValidateThroughputMegaConstellations.ipynb
  ValidateProfileCountsRO.ipynb
  ValidateArchitectureRO.ipynb
  ValidateAltitudeSizingVLEO.ipynb
  ValidateCaptureLatencyNanosatellites.ipynb
  ValidateCloudFreeRevisitSentinel2.ipynb
  ValidateLatencyCrosslinks.ipynb
  ValidateGeometryEOSBench.ipynb
  ValidateCollisionRiskMASTER.ipynb
  ValidateConstellationPatternsAPC.ipynb
  ValidateSparesMultiEchelon.ipynb
  ValidateSparesCoverage.ipynb
  ValidateBenefitASPEN.ipynb
  ValidateLaunchOnNeedGPS.ipynb
  ValidateSatelliteLives.ipynb
  ValidateServicing.ipynb
  ValidateAdaptiveOrders.ipynb
  ValidateSharedSpares.ipynb
  ValidateJointSpares.ipynb
