==================
Validation Summary
==================

The validation notebooks compare TAT-C's analyses with data from operational
missions: recorded orbits, geolocated samples, acquisition catalogs, and
archives of observations, mostly from 2025 and 2026, and four compare its
trade study capabilities with published studies. This page summarizes
their headline results by capability, the modeling choices they found to
matter, and the limits of what TAT-C models. Each result links to the notebook
with its full method, data, and figures. Results marked as held out come from the
:doc:`catalog`, whose instruments were tested, under the :doc:`standard`, on data
at least 30 days from the data their values were fitted to.

Unless noted, orbits are propagated with SGP4 from public two-line element
(TLE) sets near the analysis period, and percentiles are of the absolute
differences from the reference data.

Orbits and Propagation
======================

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - TLE propagation (`GeneralPerturbationsOrbit`)
     - Recorded or precise orbits of NOAA-20, Sentinel-1C, Sentinel-2, NISAR, Terra, GCOM-W, Aura, PACE, GRACE-FO
     - 0.5 to 1.8 km along track (95th percentile) within days of the TLE epoch, under 0.5 km across track and radially
       (:doc:`instruments/ValidateImagerATMS`, :doc:`instruments/ValidatePushbroomMSI`, :doc:`limb_and_space/ValidateSpaceGRACEFO`); errors grow with drag:
       29 km after 20 days for Sentinel-2A (:doc:`coverage/ValidateRevisitSentinel2`), 300 km after 26 days for GPM
       (:doc:`instruments/ValidateYawFlipGPM`), and about 250 km per day before the ISS's last reboost (:doc:`orbits/ValidateOrbitISS`)
   * - Maintained orbits (`remove_drag`, `repeat_cycle`)
     - Landsat 9 element set history, 19 months
     - Repeating the first 16-day cycle keeps the ground track within 3 km and the timing within 50 s, and predicts
       99.6% of 10,049 observations; direct propagation diverges within months (:doc:`orbits/ValidateMaintainedOrbitLandsat9`)
   * - Repeat ground track orbits (`RepeatGroundTrackOrbit`, the catalog's `ground_track` configurations)
     - Landsat 8 scenes and Sentinel-2 products of 2016 and 2019 at 168 land sites
     - Ascending nodes fitted to element sets of 2026 predict 99.4% of Landsat 8 scenes of 2016, ten years earlier
       (99.4% of those of 2019), within 48 s, and every Sentinel-2 product within the swath
       (:doc:`coverage/ValidateRevisitLandsatSentinel2`)
   * - Repeat cycles (`get_repeat_cycle`)
     - SWOT, OCO-2, ICESat-2
     - SWOT's 20.86-day cycle within 3.1 s (:doc:`instruments/ValidateSwathSWOT`); OCO-2's 16 days (:doc:`instruments/ValidatePointingOCO2`);
       ICESat-2's 91 days not detected, but refined to within 25 s when declared (:doc:`instruments/ValidateLidarICESat2`)
   * - Orbit decay and lifetimes (`compute_orbit_decay`, `compute_orbit_lifetime`, `SolarActivityHistory`,
       `compute_activity_index`, `SolarCycle`)
     - Element set histories of eight drag spheres (Starshine, ANDE, SpinSat), ROSAT, UARS, Tiangong-1, Phobos-Grunt,
       and GOCE to their reentries;
       NRLMSIS 2.1 at measured solar and geomagnetic indices, 1999 to 2024
     - One index gives NRLMSIS's seasonal-mean density within 1.3% (200 km) to 7.4% (500 km) rms (Jacchia's
       temperature: biased by up to -9.6%); with published masses and diameters, a drag coefficient of 2.2, and measured
       activity, the spheres' lifetimes are predicted within 13% in the median (1.2% to 37%; fitted drag coefficients
       2.18 ± 0.32, low in the deep minimum of 2007 to 2010), and those of four large satellites (21 days to 12.7 years,
       Phobos-Grunt's eccentric) within 3.5% to 9.4% from ballistic coefficients fitted to the start of their records,
       but Tiangong-1's within -28% as its coefficient doubled; median errors 5% to 23% from 7 days to a year before
       reentry, and 7% to 30% fully predictive under a mean solar cycle, whose default maximum overstates cycles 23 and 24 (errors to
       -75%, to -65% with the last cycle's strength, `SolarCycle.strength`) (:doc:`orbits/ValidateLifetimeDecay`)
   * - Orbit transfers (`plan_transfer`, `OrbitTransfer`)
     - The published design of a 24-CubeSat deployment; precise orbits of COSMIC-1's six satellites, 2006 to 2008
     - Published times of low-thrust deployments (940 to 2,816 days) within 0.3%; the drift of waiting satellites'
       planes within 0.25% over 144 to 432 days; COSMIC-1's planes reached 4 to 9 days after the design predicts, over
       203 to 491 days (60 days for the one whose raise was paused, and 18 for one to the separation it achieved); and
       planes within 0.9 to 2.6 deg rms over 700 days given the dates of the raises
       (:doc:`orbits/ValidateDeploymentCOSMIC`)
   * - Missions with transfers (`MissionTransfers`)
     - The recorded orbits of COSMIC-1's six satellites as their planes spread, 2006 to 2008
     - The hours of local time that a nominal instrument covers in a day: 6% above that of the recorded orbits on
       average over two years (0.8 hours rms), against 48% if satellites are taken to be in place from their launch
       (:doc:`orbits/ValidateDeploymentCOSMIC`)
   * - Phasing by differential drag (`compute_drag_phasing_time`)
     - Planet's daily orbits of two flocks without propulsion, of 44 and 36 satellites, as they spread in 2022 and 2023
     - Losses of altitude 1.01 and 1.11 times those predicted (medians) from Planet's ballistic coefficients; the 36
       satellites spread in 55 days, against 57 predicted, and the 44 in 113 days (147 evenly), against a least time of
       94 (:doc:`orbits/ValidatePhasingFlock`)
   * - Flyovers and launches on demand (`find_flyovers`, `plan_launch`, `compute_launch_orbit`)
     - Published maneuvers of one satellite over Los Angeles and of four over two national parks (computed, not flown);
       25 launches from 12 sites in the last weeks of 2026
     - Soonest flyovers within 0.01 hours of those published for 43 to 63 m/s, and over both parks within 0.0003 days;
       the nodes of launched orbits within 0.9 deg (median) and 4.1 deg (most) of those predicted from their liftoffs
       (:doc:`orbits/ValidateFlyoversLaunches`)
   * - Drifting orbits
     - Terra, since its inclination adjustments ended
     - A single TLE reproduces the local time drift (39.5 vs. 37.3 minutes per year) within 0.3 minutes over three
       months, but departs by 4.4 minutes after a year (:doc:`instruments/ValidateDriftMODIS`)
   * - Orbit generators (`SunSynchronousOrbit`, `WalkerConstellation`, `TrainConstellation`, `MolniyaOrbit`,
       `TundraOrbit`, `GeosynchronousOrbit`)
     - 13 sun-synchronous missions; Galileo, BeiDou-3, GLONASS, OneWeb; Sentinel-2, Landsat, NOAA-20/21; Meridian,
       EKS, QZSS, GOES
     - Ascending node within 0.02 minutes of local time; Walker slots within 1 to 3 deg; trains within 29 to 45 km;
       Molniya apogee drift under 0.07 deg per day; Tundra apogee latitudes within 0.03 deg; geosynchronous longitudes
       held within 0.004 deg over 30 days (:doc:`orbits/ValidateOrbitGeneration`)
   * - Repeat ground tracks (`find_repeat_ground_tracks`)
     - 22 satellites on 12 published cycles of 8 to 91 days, among them Landsat, Sentinel-2, Sentinel-6, SWOT, and
       ICESat-2
     - 19 fly within 75 m of the mean semimajor axis given for their cycles; the other three, by their own element
       sets, are not on them (:doc:`orbits/ValidateOrbitGeneration`)
   * - Streets of coverage (`SOCConstellation`)
     - Iridium
     - Classical theory reproduces Iridium's 6 planes of 11 satellites; the polar pattern, designed for the footprint over
       the equator, gives 6 planes of 12, which cover continuously (Iridium: 96% of points continuously, gaps of at most
       15 s) (:doc:`orbits/ValidateConstellationIridium`)
   * - Streets of coverage of broadband shells (`SOCConstellation`)
     - Anderson, Cardin, and Grogan (2022): shells at 97.6 deg, from altitude and minimum elevation angle (eqs. 18-28)
     - The paper's planes and satellites reproduced in all 366 formations (`polar=False`); the traditional
       shell covers continuously except poleward of about 86 deg, which its planes and footprints do not reach; the
       polar pattern covers continuously at 90 deg with half the satellites, and is chosen by default at 97.6 deg for
       the 214 formations whose footprints cover its seam (:doc:`trade_studies/ValidateStagedDeploymentMLSD`)

Instruments and Pointing
========================

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - Cross-track scanners (`PointedInstrument`, `ViewGeometry.SCAN`)
     - NOAA-20 ATMS, CrIS, and VIIRS; Terra and Aqua MODIS; Metop-B IASI; GPM DPR; Metop-C MHS and AVHRR; Aqua
       AIRS and AMSU-A; PACE OCI; NOAA-20 CERES; ISS ECOSTRESS; TRMM PR and VIRS
     - On held-out data, 99.8 to 100% of passes predicted (ATMS, CrIS, VIIRS, MODIS, IASI, DPR); epochs within 0.25 s
       (ATMS), 0.40 s (CrIS), 0.44 s (MODIS), 0.60 s (DPR), and 2.0 s (VIIRS) at the 95th percentile; swath width
       within 0.20 to 3.3 km (median) with measured fields of regard; pixel centers within 1.4 to 2.9 km (median;
       ATMS, VIIRS, MODIS, DPR). MHS, with its published scan, observed 99.97% of passes predicted, with epochs within
       1.7 s, swath width within 0.8 km, and pixel centers within 5.7 km (median), along track of where MHS samples
       them. AIRS and AMSU-A, with their published scans, observed 99.9% of passes predicted, with epochs within
       0.45 s (AIRS) and 2.2 s (AMSU-A), swath width within 0.7 and 1.5 km, and pixel centers within 3.6 and 4.6 km
       (median). AVHRR, with fitted angles and yaw on held-out data, observed 99.4% of passes predicted, with epochs
       within 0.16 s (95th percentile), swath width within 1.3 km, and pixel centers within 0.5 km (median); without
       its yaw of 0.29 deg, epochs were within 1.1 s. OCI, whose tilt fore or aft follows a daily schedule set by
       the subsolar latitude and which is blind while the tilt changes, predicted 99.9% of the passes observed on
       held-out data, with 97.4% of its predicted passes observed, epochs within 0.55 s (95th percentile), swath
       width within 0.9 km (median), and swath IoU 0.997.
       On sibling satellites, as transfers, MHS and AVHRR on Metop-B passed every swath test, while NOAA-20's angles
       on NOAA-21 placed ATMS's pixels within 10.5 km and VIIRS's swath width within 21 km (median); fitted on
       NOAA-21, with ATMS's scan rotated 0.93 deg, ATMS's pixels were within 3.2 km and the swath widths of ATMS and
       VIIRS within 1.2 and 2.8 km (median) on held-out data (:doc:`catalog`; :doc:`instruments/ValidateImagerATMS`, :doc:`instruments/ValidateImagerVIIRS`, :doc:`instruments/ValidateDriftMODIS`). CrIS's
       footprint centers within 0.7 km (95th percentile) only
       with a computation per field of regard written in the notebook, and within 19 km (central field of view) and
       43 km (all) at the 95th percentile with public methods, which observe a scan at one instant and do not rotate
       the array of fields of view (:doc:`instruments/ValidateImagerCrIS`). On held-out data, CERES (first sweep of each
       record) predicted 99.6% of observed passes, with 99.4% of predicted passes observed, epochs within 0.29 s (95th
       percentile), and swath IoU 0.999, but swath width within 7.9 km (median), its edges 60 deg from nadir; ECOSTRESS,
       with fitted yaw and pitch and its view centered in TAT-C's frame, had 98.4% of predicted passes observed,
       epochs within 0.72 s, swath width within 0.62 km, and swath IoU 0.988, but predicted 98.9% of observed passes
       (:doc:`catalog`). On data of TRMM held out 39 days from the fit, PR and VIRS predicted 99.89 and 99.81% of
       passes, with epochs within 0.48 and 0.59 s (95th percentile), swath width within 0.07 and 0.24 km, swath IoU
       0.997 and 0.994, and pixel centers within 1.4 and 2.2 km (median); PR's published footprint of 5.0 km at the
       scan's edge lies 7.9% below the size its beam width gives (:doc:`catalog`)
   * - Pushbroom imagers (`PointedInstrument`)
     - Sentinel-2 MSI, Landsat 9 OLI, Sentinel-5P TROPOMI, Sentinel-3A OLCI, PACE HARP2 and SPEXone, NOAA-20 and
       NOAA-21 OMPS Nadir Mapper, OCO-2, ISS EMIT, EarthCARE MSI and BBR
     - On held-out data, 99.8% or more of passes predicted; swath width within 0.1 to 2.0 km and swath IoU 0.99 or
       more (median); epochs within 1.3 s (OLI), 2.1 s (TROPOMI), and 2.6 s (MSI, one view) at the 95th percentile
       (:doc:`catalog`). MSI's epochs within
       0.26 s (95th percentile) with a view per detector module and a geocentric nadir (:doc:`instruments/ValidatePushbroomMSI`).
       OLCI, a single view rolled 12.7 deg away from the sun, on held-out tie points: 99.8% of passes predicted,
       epochs within 0.13 s (95th percentile), and swath IoU 0.990, but swath width within 9.9 km (:doc:`catalog`).
       On held-out data, HARP2 (near-nadir view) and SPEXone predicted 99.99 and 99.86% of passes, with epochs within
       0.44 and 0.22 s (95th percentile), swath width within 0.6 km, and swath IoU 0.9996 and 0.979. The OMPS Nadir
       Mapper predicted 99.3 to 99.4% of passes, with swath IoU 0.99 or more, but epochs within 19 to 20 s and swath
       width within 5.9 to 7.1 km, as its swath bows along track. OCO-2's narrow slit (about 10 km) observed 90.4%
       (nadir) and 89.4% (glint) of sampled soundings, with epochs within 0.88 and 1.24 s, and swath IoU 0.45 and 0.41
       (:doc:`catalog`). EMIT, with fitted yaw and pitch and its view centered in TAT-C's frame, observed 94.6%
       of sampled pixels on held-out data, with epochs within 0.25 s and swath width within 0.05 km, but missed pixels
       within about 1.5 km of one edge of its 75 km swath, and swath IoU was 0.925; with its roll measured from
       the geodetic nadir instead, its view had lain 4.0 to 4.5 km to one side (:doc:`catalog`). On EarthCARE data
       held out 41 days from the fit, MSI (rolled 5.6 deg away from the sun) predicted 99.55% of passes, with epochs
       within 0.50 s (95th percentile), swath width within 0.22 km, and swath IoU 0.989. BBR's three views (about
       50 deg aft, nadir, and 50 deg fore), with breaks in its data over 1 s as periods without data, predicted 95.5
       to 97.9% of passes, with epochs within 0.52 s (95th percentile), swath width within 0.04 km, and swath IoU
       0.921 to 0.954, against 99.2 to 99.5% and 0.983 to 0.990 on the day of the fit, with the element set nearest
       the day's middle that put ATLID's and CPR's profiles 0.72 km from their track; with the day's other element
       set, swath IoU 0.963 to 0.978, but still 97.5 to 98.6% of passes predicted (:doc:`catalog`)
   * - Conical scanners (`ConicalInstrument`)
     - GCOM-W AMSR2, GPM GMI, SMAP radiometer, DMSP F18 SSMIS, TRMM TMI
     - AMSR2: 99.98% of passes, epochs within 0.28 s (95th percentile) (:doc:`instruments/ValidateConicalAMSR2`); GMI: swath
       width within 0.4 km (95th percentile) (:doc:`instruments/ValidateConicalGMI`); SMAP's forward and aft looks within 0.2 s
       (median) (:doc:`coverage/ValidateGridSMAP`). On held-out AMSR2 data, 99.98% of passes predicted,
       epochs within 0.79 s (95th percentile), swath width within 2.8 km, and swath IoU 0.998; on held-out GMI data,
       99.93 to 100% of passes predicted with both feeds, epochs within 0.63 s (95th percentile), swath width within
       0.25 km, and swath IoU 0.999; on held-out SMAP Level
       1B footprints, 100% of passes predicted with both looks, epochs within 0.14 s (95th percentile), swath width
       within 2.1 km, and swath IoU 0.998; on held-out SSMIS data, 99.7% of passes predicted, epochs within 0.51 s
       (95th percentile), swath width within 2.6 km, and swath IoU 0.992 (:doc:`catalog`). TMI's three feeds, on
       held-out data: 99.66 to 99.80% of passes predicted, epochs within 0.75 s (95th percentile), swath width within
       2.9 km, and swath IoU 0.995 or more (:doc:`catalog`)
   * - Side-looking SAR (`PointedInstrument` with roll, `roll_angle_profile`, `range_resolution`,
       `azimuth_resolution`)
     - NISAR, Sentinel-1C
     - NISAR's swath edges within 5 to 7 km across track (95th percentile) (:doc:`instruments/ValidateSARNISAR`); roll
       steering profiles bring Sentinel-1C's within 6 to 7 km (:doc:`instruments/ValidateSARSentinel1`).
       On held-out Sentinel-1C data, IW's swath edges within 6.7 to 6.9 km (95th percentile), epochs within 0.43 s
       of zero-Doppler times, and swath IoU 0.974, but 98.98% of its passes predicted, the misses at the swath edges;
       EW, on a later held-out day, predicted 99.16% of passes, with edges within 7.6 to 9.5 km, epochs within
       0.34 s, and swath IoU 0.989 (:doc:`catalog`). On held-out NISAR data of its modes with a 20 or 40 MHz band,
       99.27% of passes predicted, epochs within 0.92 s, and far-range edges within 6.8 km, but near-range edges
       within 12.1 km (95th percentile) with a fixed field of view, and swath IoU 0.974 (:doc:`catalog`). NISAR's 77 MHz mode, on four held-out days with an element set of each day:
       99.01% of passes predicted, edges within 3.1 km and epochs within 0.13 s (95th percentile); with an element set
       3 to 7 days later, edges within 8.9 km and epochs within 1.28 s, as it lay 1.7 to 9.2 km ahead of the products'
       orbits along track (:doc:`catalog`). Sentinel-1's IW resolutions, derived from the look bandwidths and windows
       of its ground range detected product, within 0.4% of its Product Definition's in each sub-swath (:doc:`catalog`)
   * - Wide-swath interferometer (two rolled instruments)
     - SWOT KaRIn
     - Every pixel 11 to 59 km from the ground track observed by the instrument on its side, none in the nadir gap;
       epochs within 0.04 s after removing the orbit offset (:doc:`instruments/ValidateSwathSWOT`). On held-out data, with the
       edges of good-quality heights (about 7.5 to 61 km from the ground track), 99.05% of passes predicted, edges
       within 3.0 km and epochs within 0.52 s (95th percentile), and swath IoU 0.993 (:doc:`catalog`)
   * - Scatterometer (two rolled instruments)
     - Metop-C ASCAT
     - On held-out data, with row times recovered from the product's rounded times, 99.83% of passes predicted,
       edges of the wind vector cells within 7.2 km (95th percentile), swath IoU 0.983 (median), and epochs within 1.9 s (95th percentile) of the cells' rows (:doc:`catalog`)
   * - Narrow-beam lidar
     - ICESat-2 ATLAS, GEDI
     - Beams located within about 2 km with a TLE, so a view about 4 km wide predicts 95% of their observations
       (:doc:`instruments/ValidateLidarICESat2`). With views about 4.9 km wide fitted over Antarctica, held-out data a month
       later had every sampled segment within its pair's view and the pairs' spacing within 0.02 km, but epochs 5.5 s
       early (median) with an element set 4 days from the data, consistent with its along-track error; with an
       element set of the day, within 0.37 s (95th percentile) (:doc:`catalog`).
       GEDI's eight beams, as views fitted where GEDI points within 1 deg of nadir: on held-out data, 99.9% of
       sampled shots within their views and the beams' spacing within 0.026 km, but epochs 2.4 s early (median),
       consistent with beams pointing behind the plane across track; with a pitch fitted on the fitting day, 99.55%
       within their views on another held-out day, but epochs 1.1 s late (median; 1.5 s at the 95th percentile), as
       the offset along track varies between days (:doc:`catalog`)
   * - Nadir altimeter
     - Sentinel-6 Poseidon-4
     - With a view 0.43 deg wide, every sampled segment of the ground track observed, the track within 0.14 km
       (median) and epochs within 0.12 s (95th percentile); on Sentinel-6B, as a transfer, the track within 0.11 km
       and epochs within 0.11 s (:doc:`catalog`)
   * - Profilers
     - EarthCARE ATLID and CPR
     - With views about 10 km wide (ATLID's pitched 3.05 deg behind nadir), on held-out data every sampled profile
       within its view, and epochs within 0.46 and 0.48 s (95th percentile), but profiles 0.72 km (median) from the
       predicted track with the element set nearest the day's middle, whose inclination differed by 0.01 deg from
       those of the sets around it; with the day's other element set, 0.33 km (:doc:`catalog`)
   * - Geostationary imagers
     - GOES-19 ABI, Himawari-9 AHI, Meteosat-12 FCI, TEMPO
     - A 17.4 deg field of regard observes the full disk; elevation angles within 0.0004 deg; product coverage limits
       within 0.36 deg of local zenith angle; on held-out AHI cloud top heights, the product's limit within 0.70 deg
       (:doc:`catalog`). TEMPO's region, as a rectangular view fitted
       to the edges of a full scan: field of regard IoU 0.994 with the area a held-out scan imaged; the hourly
       east-west sweep is not modeled (:doc:`catalog`). Fixed grids of scan angles (`ViewGeometry.SCAN`, sweeping
       about the x axis as ABI's; `ViewGeometry.SCAN_ALONG_FIRST`, about the y axis as AHI's and FCI's) projected
       from the grid's nominal position: pixels within 0.43 (ABI), 0.51 (AHI), and 0.92 km (FCI) of the products' grids
       (median), most of it from the latitude to which SGP4's lunar and solar terms move the nominal orbit (0.004 to
       0.006 deg), and spacing within 0.1% (:doc:`catalog`)
   * - Tilted scanners (`pitch_angle_profile`), sun glint (`compute_glint_angle`)
     - PACE OCI
     - Pixels within 0.8 km near nadir and 9 km at the edges (median); epochs within 0.15 s (median) with a daily tilt
       profile; glint angles within 0.23 deg (:doc:`instruments/ValidateTiltPACE`)
   * - Attitudes (`Attitude`, `AttitudeSchedule`, `TargetAttitude`, `GlintAttitude`)
     - OCO-2 modes, GPM yaw flips, ISS attitude (EMIT)
     - OCO-2 views within 1.5 km (glint), 2.1 km (nadir), and 5.5 km (target) median under one schedule
       (:doc:`instruments/ValidatePointingOCO2`); GMI times relative to the radar within 0.6 s (median) across a yaw flip
       (:doc:`instruments/ValidateYawFlipGPM`); EMIT epochs within 1.1 s (median) with the recorded ISS attitude
       (:doc:`orbits/ValidateOrbitISS`)
   * - Sample sizes (`compute_sample_sizes`)
     - ATMS, CrIS, VIIRS, MODIS, AMSR2, GMI
     - Sample spacing within 1% across track and 0.2 to 0.8% along track; 55 of 58 published footprint dimensions
       within 3% (:doc:`instruments/ValidateSampleSizes`)

Coverage Analyses
=================

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - Revisit (`collect_observations`, `aggregate_observations`, `reduce_observations`)
     - Sentinel-2A, 2B, and 2C acquisitions over 20 days
     - Every observed pass of 2A, 2B, and 2C predicted; median 4 samples and 5.0-day mean revisit, observed and predicted;
       samples equal at 91% of points (:doc:`coverage/ValidateRevisitSentinel2`)
   * - Global revisit statistics (`compute_revisit_statistics`)
     - Li and Roy (2017): Landsat 8 and Sentinel-2 over 2016, Tables 1 to 4; acquisitions of 2019 at land sites
     - Mean counts within 0.2 observations and mean average revisit intervals within 0.04 days of the paper's, medians
       equal or nearly, and the shares of points at all but 2 of the 36 modes of Landsat 8, Sentinel-2A, and the two
       combined within 5.2 points, with local times (daylight saving); the paper's
       Sentinel-2B was near 44 deg behind Sentinel-2A, not 180 deg as stated; mean maximum revisit intervals 5 days
       longer (Antarctic polar night); 82 to 86% of sunlit passes acquired in 2019
       (:doc:`coverage/ValidateRevisitLandsatSentinel2`)
   * - Regions (`collect_region_observations`)
     - Sentinel-2 over six countries; Sentinel-1C over polar regions
     - All 114 and all 210 acquired passes predicted, including regions around both poles and across the
       anti-meridian; sample counts and mean revisit equal to observed for five of six countries; swaths reach 87.58 deg
       north (products: 87.57 deg) (:doc:`coverage/ValidateRegionSentinel2`, :doc:`coverage/ValidateRegionPolarSentinel1`)
   * - Features (`collect_feature_observations`)
     - TC PRIMED tropical cyclone overpasses, 2025 Atlantic season, 10 satellites
     - All 1,433 archived overpasses predicted; viewed fraction within 0.2 percentage points (median)
       (:doc:`coverage/ValidateFeaturesTCPRIMED`)
   * - Maneuvers for events (`ManeuverPlanner`, `plan_plane_change`)
     - Published studies of the reconfiguration of constellations for Hurricane Harvey and 100 tropical cyclones, by
       moves at once; tracks of 100 other storms (IBTrACS)
     - Changes of plane need the published delta-v, within 1 m/s; the plan for Harvey is worth 1,737 with one stage
       (published optimum: 1,736) and 1,869 with eight (published: 1,963); mean gains over the storms in six cases are 3%
       to 8% above those published, each within a standard error. By moves that take time, 200 m/s for each satellite
       gives a mean gain of 331% in the time in view, given the whole track in advance (not compared with flight data)
       (:doc:`coverage/ValidateManeuversStorms`)
   * - Gridded statistics (`grid_observations`)
     - SMAP radiometer, one day
     - Same number of passes at 89% of points; gridded samples within 2.1% and revisit equal (median)
       (:doc:`coverage/ValidateGridSMAP`)
   * - Illumination (`min_target_solar_elevation`, `omit_solar=False`)
     - Landsat 8 and 9 scenes
     - Solar elevation and azimuth within 0.025 and 0.06 deg, epochs within 0.7 s; a 5 deg minimum solar elevation
       predicts 94 to 95% of acquisitions, 92 to 93% of predictions acquired (:doc:`coverage/ValidateSolarLandsat`)
   * - Coincidences (`find_coincident_observations`, `find_coincident_ground_track`, `pair_observations`)
     - GMI and AMSR2 within 15 minutes
     - With `instantaneous=True`, 97.9% of true coincidences found and 99.95% of those found true, within 2.4 s (95th
       percentile); 98.4% of coincident points within coincident footprints; angles between directions of view within
       0.6 deg (95th percentile) (:doc:`coverage/ValidateCoincidenceGMIAMSR2`)
   * - Sampling error (`estimate_sampling_error`)
     - IMERG half-hourly precipitation, Maritime Continent, July 2025; four constellation designs
     - With the statistics of June, errors of July's monthly means at 1,600 points as predicted (RMS standardized
       errors 1.02 to 1.05; 94 to 95% within 2 predicted standard deviations); designs ranked by an order of magnitude,
       as predicted; independent samples (`sigma / sqrt(n)`) overpredict dense sampling by up to 1.8 times
       (:doc:`coverage/ValidateSamplingErrorIMERG`)
   * - Global means of wide-field radiometers (`sample_field` radiometer, `PrecessingOrbit`, `compare_binned_means`)
     - Hocking et al. (2024): 48 radiometers in polar, sun-synchronous, and precessing orbits, hourly CERES SYN1deg,
       2001-2003
     - Precessing inclinations within 0.04 deg, drifting 6 and 4 times a year; kernel within 0.002 of the view factor;
       errors of 12 constellations within 0.05 W/m² of the study's tables with the shortwave correction (0.09 without);
       single satellites match its figures (correlations 0.996 to 1.000) once sampled with its half-hour lag of the
       hourly fields (:doc:`coverage/ValidateGlobalMeanSamplingCERES`)

Limb, Occultation, Reflectometry, and Satellite-to-Satellite Analyses
=====================================================================

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - Limb sounding (`collect_limb_observations`)
     - Aura MLS, TIMED SABER
     - MLS tangent points within 1.8 km (median) at matched times and altitudes; SABER scan sample times within
       0.05 s (median); daily latitude ranges within 0.2 deg and equator local times within 0.02 h
       (:doc:`limb_and_space/ValidateLimbMLS`, :doc:`limb_and_space/ValidateLimbSABER`)
   * - Radio occultation (`collect_ro_observations`)
     - COSMIC-2 and PlanetiQ, GPS, GLONASS, and Galileo
     - All 5,699 and 3,838 recorded occultations predicted with the correct direction; times within 0.23 to 0.30 s
       (95th percentile); tangent points 0.30 to 0.38 km (median) from truth (:doc:`limb_and_space/ValidateROCOSMIC2`,
       :doc:`limb_and_space/ValidateROPlanetiQ`)
   * - Refracted signals (`refract_occultations`)
     - 200 COSMIC-2 occultations of GPS
     - Through the refractivity retrieved for each: median bending angle within 0.01% at 8 and 12 km; rate of excess
       phase within 1% of that recorded for half of the occultations from 3 to 12 km; tangent points 0.4 to 0.6 km
       (median) from UCAR's from 12 to 30 km (:doc:`limb_and_space/ValidateROCOSMIC2`)
   * - Earth occlusion (`collect_space_observations`)
     - COSMIC-2 occultations; GRACE-FO precise orbits
     - Window edges within 0.23 to 0.30 s (95th percentile) of recorded occultations and within 2 ms of
       `collect_ro_observations`; all GRACE-FO occlusion edges predicted (:doc:`limb_and_space/ValidateSpaceCOSMIC2`,
       :doc:`limb_and_space/ValidateSpaceGRACEFO`)
   * - Slant range (`collect_space_observations`)
     - GRACE-FO precise orbits; SOCRATES close approaches
     - Range between formation satellites within 21 m (standard deviation); closest approaches within 1 m and 0.3 ms
       (median) of SOCRATES; every window at least `min_duration` long found, down to 0.1 s
       (:doc:`limb_and_space/ValidateSpaceGRACEFO`, :doc:`limb_and_space/ValidateSpaceSOCRATES`)
   * - GNSS reflectometry (`collect_reflections`, `ReflectometryReceiver`, `compute_reflection_point`)
     - CYGNSS Level 1 (version 3.2), 13 December 2026, six spacecraft and GPS
     - Specular points within 12 to 26 m (median) of CYGNSS's over the sea given the same positions (120 to 740 m
       over land, where CYGNSS uses terrain); from element sets, 99.8% of the recorded reflections seen, incidence
       within 0.01 deg and directions in the body within 0.08 to 0.38 deg (median); 86.5% of the recorded
       reflections tracked with tabulated antenna patterns (83.0% with parabolic beams), 92.0% of those with a
       figure of merit above zero among TAT-C's top four; specular points by latitude within 2.5% (6% more from 30
       to 45 N); shares of 0.25 deg cells sampled in a day within 0.06 points and their 6-hour periods within 0.01
       (:doc:`limb_and_space/ValidateReflectionsCYGNSS`)

Ground Systems and Navigation
=============================

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - Ground radar (`RadarStation`, `compute_terrain_mask`)
     - Four NEXRAD radars in Arizona, Level II volume scans
     - DEM terrain masks agree with observed blockage at 90 to 92% of azimuths; observable area IoU 0.77 to 0.92 per
       station and 0.84 to 0.93 for the network (:doc:`ground_systems/ValidateRadarNEXRAD`); siting and scan strategies
       are tested across the network by the catalog's NEXRAD system (:doc:`systems`)
   * - Downlink latency (`collect_downlinks`, `compute_latencies`)
     - NOAA-20 product granules
     - Mean latency 21 vs. 23 minutes, within 9 minutes per granule (95th percentile), the difference being processing
       time (:doc:`ground_systems/ValidateLatencyNOAA20`)
   * - Latency definitions (`compute_latencies`, `schedule_contacts`)
     - ATMS raw, calibrated, BUFR, and NUCAPS granules of Suomi NPP, NOAA-20, and NOAA-21
     - Contact midpoint within 0.1 minutes of the mean ground receipt of NOAA-20 and NOAA-21 (4.6 minutes per granule,
       95th percentile), better than the contact start; Suomi NPP needs `during_contact="next"` and one contact per
       orbit; every contact of the catalog's JPSS stations makes latency 18 to 55% too short; processing to BUFR adds
       about 4 minutes, its median (`processing`) within about a minute for NOAA-20 and NOAA-21; ASPEN's 1.5 h for
       ATMS is four times the ground receipt of NOAA-20
       (:doc:`ground_systems/ValidateLatencyStagesJPSS`)
   * - Dilution of precision (`compute_dop`)
     - GPS, Galileo, BeiDou, and GLONASS broadcast ephemerides at six IGS stations
     - Within 0.01% (median) of an independent computation for the same satellites, including a clock per system
       (:doc:`ground_systems/ValidateDopGNSS`)

Trade Studies
=============

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Capability
     - Reference
     - Result
   * - Correlated cost risk (`Triangular`, `Component`, `CostModel.draw`, `risk_space`, `exceedance`)
     - Maier, Yeakel, and Wendoloski (2023): two NSOSA constellations that share a geostationary configuration
     - With the published numbers of blocks and units, replicates with common random numbers reproduce the
       expected costs, standard deviations, and covariance of the constellations within their sampling error, and
       the probability that one costs more than the other (97.8%; 94.8% with independent draws); Table I's growth
       factors reproduced (:doc:`trade_studies/ValidateCostVarianceNSOSA`)
   * - Production blocks and study periods (`DeploymentSchedule`, `SatelliteCost.block_size`)
     - Launch schedules and production blocks of the same study
     - Launches, production of later units, and developments of both blocks of the geostationary configuration
       reproduced to the month; over the study period (a sustained constellation, with a design life of each
       configuration), the published numbers of developments and units of two of three configurations
       reproduced, and one constellation's expected cost; the third configuration's published numbers cannot be
       derived from its schedule, which costs the constellation that flies it 4% more than published and raises
       the probability above to 99.9% (:doc:`trade_studies/ValidateCostVarianceNSOSA`)
   * - Broadband link budgets and capacity (`compute_link_rate`, `get_link_modes`, `compute_satellite_capacity`,
       `SOCConstellation`)
     - Stern and Grogan (2022): example link budget and SATCOM design 1 (3,280 satellites)
     - Example link budget within 0.05 dB (power-limited rate 758 vs. 752 Mb/s); 12.7 vs. 12.8 Gb/s per satellite
       with DVB-S2 8PSK 2/3; continuous coverage, with 1,749 satellites needed for coverage alone; an EO satellite
       at 400 km always within 500 km of a relay satellite (:doc:`trade_studies/ValidateRiskDominanceFSS`)
   * - Federated trade study (`Study`, `CostModel`, `GroundCost`, `CostRelationship`, `Economics`, `Revenue`,
       `Game`, `strategic_outcomes`, `compute_event_responses`, `pareto_front`, `robustness`, `optimize_pymoo`)
     - Same study: EO designs of highest NPV, Pareto-efficient designs by risk dominance, and economic terms
     - The paper's best independent EO design and collaborative designs without stations found, over 16,416 designs;
       with a weak contingency (one leased site), the front of NPV and risk dominance runs to the paper's robust
       design (3 x 3 with 3 stations), and the terms that most favor collaboration are a fee of 13.75 vs. 13.49
       million USD a month and a cost share of 0.95 vs. 0.99; NPVs higher than published (unpublished latencies)
       (:doc:`trade_studies/ValidateRiskDominanceFSS`)
   * - Staged deployment under demand uncertainty (`DesignSpace`, `Uncertain.process`, `Study`, `SatelliteCost`,
       `CostModel`, `pareto_front`, `expected_discounts`, `ThresholdStaging`)
     - Anderson, Cardin, and Grogan (2022): single-layer (SLSD) and multi-layer (MLSD) staged deployment of broadband
       shells, 63,000 strategies in 10,000 demand scenarios (Table 5, Fig. 6)
     - With capacity and costs (SSCM and MF-TDMA parameters unpublished) calibrated to the traditional optimum
       (520 km, 50 deg, 1088 $M), the paper's satellite design is optimal for every approach, and the optimal MLSD path
       adds layers without reconfiguring, as published; value of flexibility 30.0% (SLSD) and 34.9% (MLSD) with the
       paper's `decodePath`, against 22.9% and 42.8%; exact searches of paths (dynamic programming) find 37.0% and
       42.8%; `decodePath` is 7.3% above a full search on average, against 0.41%; Fig. 6's trends in discount rate,
       reconfiguration cost, and volatility reproduced, with narrower ranges; exact single-layer search by
       `ThresholdStaging` and `optimal_path`; capacity of eq. (5), decoded paths, and the multi-layer exhaustive
       search written in the notebook (:doc:`trade_studies/ValidateStagedDeploymentMLSD`)
   * - Staged deployment rules (`Stage` with `reconfigure`, `Threshold`, `threshold_stages`, `DeploymentSchedule`
       with `planes_per_launch`, `Economics`, `integrate`, `value_of_flexibility`)
     - Same study: the optimal MLSD strategy, deployed when demand exceeds capacity, and the optimal SLSD strategy,
       reconfiguring shells, in all 10,000 scenarios
     - Life-cycle cost within 0.03% of the paper's process in every scenario, decided at once (7,897 distinct
       deployments in about 160 s, launched by mass across the planes of each shell), and of the SLSD strategy by
       reconfiguration (684.9 vs. 685.0 $M); with production of 2,400 satellites a year, deploying at capacity leaves 8.7% of
       demand unserved (5.1% at once), and deciding at 60% of capacity 5.2%, for 5% more cost (VoF 40.1% ± 0.1)
       (:doc:`trade_studies/ValidateStagedDeploymentMLSD`)
   * - Ground station selection (`satellites_from_element_sets`, `collect_downlinks`, `summarize_contacts`,
       `select_ground_stations`, solved with SciPy's HiGHS; the catalog's `commercial_ground_stations`)
     - Kim, Eddy, Srinivas, and Kochenderfer (2026): Walker-Star constellations with KSAT and Atlas (Figs. 2 and 4,
       Table IV), and Capella, ICEYE, and Flock with five providers' 86 stations (Tables VI and VII)
     - Walker-Star optima equal to Figs. 2 and 4 in 99 of 100 gaps (to 0.01 h) and 89 of 100 data (to 0.1 PB), with
       eccentricity 0.001; Table IV's six stations are the optimum (0.910 vs. 0.9 h); optimal data a year within 1.5 to
       4% (5.44, 43.85, and 97.90 vs. 5.23, 43.04, and 96.45 PB, with 10 stations, which the paper does not state);
       every program solved exactly, Flock's data in 5.5 minutes, and the least maximum gaps of ICEYE and Flock,
       for which the paper's program did not converge; least maximum gaps with 10 stations of 1.20, 1.44, and 1.20 h,
       against the paper's "optimal" 1.42 h for Capella (1.40 h with 9 stations, which the paper's data also allows)
       and heuristic gaps 1.2 to 1.9 times the optima
       (:doc:`trade_studies/ValidateStationSelectionGSaaS`)
   * - Provider networks, surrogate windows, and searches of station sets (`select_ground_stations`,
       `GroundServicePrices`, `price_ground_services`, `summarize_contacts`, `schedule_contacts`, `DesignSpace`, `Subset`,
       `Repeat`, `Study`, `optimize_pymoo`, `make_pymoo_operators`)
     - Eddy, Ho, and Kochenderfer (2025): random satellites and Table I's costs, optimal networks against those of one
       or two providers (Section III), and the length of the surrogate window (Appendix B)
     - The optimum downlinks 93 to 134% more than the average one-provider network (the paper: over 300%); 187 to 222%
       more with the minutes of contacts priced as seconds, as the paper's code does; the paper's cost increases (5 to
       25%) not reproduced, also as its code reports costs (1.2 to 3.2 times); the cheapest network is one provider's,
       as cheap as the best one-provider network, and downlinks more than the restricted networks only with the code's
       objective; contact statistics of 100 satellites steady from 1 to 180 days, but a week's min-max-gap stations
       give 8% longer gaps in later weeks; genetic searches of a `Subset` with operators of sets find the Walker-Star
       least maximum gap with every seed (its most data with four of five), Capella's data within 2.8% and its gaps 17
       to 23% longer, better than with operators of real variables or a `Repeat` of distinct stations
       (:doc:`trade_studies/ValidateStationSelectionGSaaS`)
   * - Broadband link budgets with interference and DVB-S2X (`compute_free_space_path_loss`, `compute_antenna_gain`,
       `combine_carrier_ratios`, `get_link_modes("dvb-s2x")`, `compute_mode_rate`, `MultibeamPayload` with
       `carrier_to_interference`, `compute_satellite_capacity`)
     - del Portillo, Cameron, and Crawley (2019): gateway uplinks and user downlinks of Telesat, OneWeb, and SpaceX
       (Tables 5, 6, and 8)
     - From the published C/N, with the interference combined and each MODCOD identified by its rate, every link
       reproduced: Eb/(N0+I0) within 0.09 dB, the modes' required Eb/N0 within 0.03 dB; the published C/N does not
       follow from its EIRP, losses, and G/T (-6.0 to +2.6 dB; Telesat's gateway is the C/N of a quarter of its
       bandwidth), and two gateway MODCODs are mislabeled; the published modes are the fastest that close at margins
       of about 0.6-0.8 dB; peak rates a satellite within 0.5-3.8%, though Table 8's maxima are not the modes of
       Table 5 (Telesat's is 256APSK 29/45-L, OneWeb's about 16APSK 25/36); SpaceX's user payload 26.9-33.7 Gb/s with the published interference and fade, 30.6-38.2 Gb/s without
       (paper's rate: 21.6-27.0; filing: 17-23); Anderson et al.'s Starlink budget combines SpaceX's gateway and user
       links (:doc:`trade_studies/ValidateThroughputMegaConstellations`)
   * - Constellation throughput (`compute_earth_fixed_positions`, `count_satellites_in_view`,
       `compute_satellite_demand`, `select_covering_sites`, `compute_station_link_rates`, `get_grid_links`,
       `compute_network_throughput`, `AttenuationTable`, `sample_exceedances`)
     - Same study: satellites in line of sight (Fig. 4), demand from GPWv4 population (eq. 1), ground stations
       (Fig. 10), and total system throughput over ISLs and gateways (Tables 7 and 9)
     - Satellites in line of sight reproduced (SpaceX 24 at the equator, 56-57 near 50 deg); Telesat within 6-15%
       of Table 7 (2-5% at 30 stations with its uplinks at Table 8's maximum), saturating at 40 stations (paper:
       42); OneWeb at its ceiling of demand (1.88 vs. 1.56 Tb/s), lowered from 2.43 Tb/s by its fixed beams (on 15
       arc-minute cells), and within 2-3% of Table 7 at 30-40 stations with its stations' antennas assigned to their
       best links regardless of demand and its rate at Table 8's average; SpaceX 46-130% higher (35.7 vs. 23.7 Tb/s
       at its ceiling of demand, 29.2 Tb/s with its steerable beams capped), limited by the stations' antennas with
       ISLs, and 42-92% higher with antennas assigned by link; antennas assigned one to one for the most demand
       change the throughputs by at most 2.3%; weather sampled from ITU-Rpy's attenuations (correlated as P.1853's
       rain) lowers the throughputs by 1% or less (2% with other earth stations' C/ASI fading), and every station at
       once at its attenuation exceeded 5% or 0.5% of the time by 0-5% and 0-7% with interference held (Telesat
       18-33% at 99.5% with 30-40 stations), up to 14% and 26% with C/ASI fading (Telesat 39-51%); the gateways'
       7 dB fade margin holds only with all interference fading with them (about 1 dB with C/ASI unfaded); coverage
       at 99% availability (eq. 2) within 0.3 points of a clear sky; the published attenuations are ITU-R's at
       Boston (at the paper's versions of the recommendations) exceeded 5-8% of the time, not the captions' 0.5-1%
       (:doc:`trade_studies/ValidateThroughputMegaConstellations`)
   * - Observation counts of radio occultation constellations (`collect_occultations`, `WalkerConstellation`,
       `get_transmitters`, `DesignSpace`, `Study`, `Criteria`, `pareto_front`)
     - Dietrich et al. (2024): 10 designs of one or two constellations of 6 satellites at 520 or 800 km and 24 or
       72 deg, their daily ionospheric profiles from GPS and GLONASS by latitude region (Table 1, Fig. 6b)
     - Shares of profiles by latitude region within 3.1 points; 1.9 times the profiles at 520 km (setting
       occultations alone within 6%); 6.9% and 6.3% fewer at 800 km, from the orbital period, against the paper's 27% and
       24% (a fifth to a quarter of them); best designs at low (OSSE 7) and high latitudes (OSSE 9) and worst at middle
       latitudes (OSSEs 1, 3, and 7) as published, ranks correlated 0.93 to 1.00; the paper's best design overall
       (OSSE 6, from its assimilation's global ranking) within 2% of OSSEs 7 and 9 by TAT-C's counts, without the
       reduction at 800 km (:doc:`trade_studies/ValidateProfileCountsRO`)
   * - Ionospheric profiles of real receivers (`collect_occultations`, `SatelliteSystem.build` with `element_sets`)
     - COSMIC-2 (14 May 2026) and COSMIC (13 March 2015, and 44 days of its orbit raising in 2006 and 2007): profiles
       of CDAAC
     - Shares by latitude region within 3.4 points; 30% to 71% of TAT-C's occultations recorded, by transmitter and
       direction (COSMIC-2: GPS setting 58%, rising 30%, GLONASS 47 to 49%; COSMIC: setting 71%); the same receivers
       recorded 9.7% fewer profiles at 814 km than at 530 km (95% interval -0.1% to 18.6%; 16.7% with days of few
       profiles), against TAT-C's 6.6% and the paper's 24 to 27% (:doc:`trade_studies/ValidateProfileCountsRO`)
   * - Recording yields of occultation receivers (`OccultationReceiver.recording_yield`, `RecordingYield`)
     - Dietrich et al. (2024), Fig. 6b, with COSMIC-2's recording yields of ionospheric profiles (14 May 2026)
     - 0.86 to 0.87 times the paper's profiles at 520 km and 1.05 to 1.12 times at 800 km (1.9 to 2.5 times without
       yields); shares by latitude region within 2.4 points; the reduction at 800 km unchanged (7.0% and 6.3%)
       (:doc:`trade_studies/ValidateProfileCountsRO`)
   * - Profile counts of a multi-mission radio occultation flyout (`collect_occultations`, `get_system`,
       `build_payload`, `get_transmitters`, `RecordingYield`)
     - NOAA NESDIS RO analysis of alternatives, Phase 1 (2025): daily profiles by latitude band of COSMIC-2 and
       partner missions, 2024 to 2036 (Figure 1, digitized)
     - COSMIC-2's catalog yields give its 2024 profiles (1,007 vs. 1,017 a satellite and day); Figure 1 implies
       COSMIC-2 at about 8,700 profiles a day, 1.6 to 1.7 times delivered; with the missions' counts fitted to the
       global counts, the bands TAT-C's geometry gives are within 3.6% (tropics) and 4.6% (mid-latitudes), and 4 to
       15% low at polar latitudes; the criteria fail in 2035, as published
       (:doc:`trade_studies/ValidateArchitectureRO`)
   * - Six-hour refresh of an equal-area grid (`generate_cells_equal_area`, `collect_occultations`)
     - Same study: refresh of 500 km cells with 4,000 commercial profiles a day (Figure 3), and with six satellites
       at 30 deg and two sun-synchronous ones from 2029 (Figure 4)
     - TAT-C's random draws at each satellite's count refresh as many cells as the partners' recorded profiles
       of 7 July 2024 (within 2 points in every band); the baseline alone within 2.7 points globally (polar 7 to
       16 points high, on a cylindrical equal-area grid as well, unexplained); with the eight satellites' count fitted in 2029 (2,173 a day), Figure 4 within 2.7 points
       to 2036 except at polar latitudes, and global refresh above 90% from 2029, as published, if the six are in
       different planes; the study's commercial profiles add refresh midway between an evenly spread fleet and
       Spire's 2024 profiles (:doc:`trade_studies/ValidateArchitectureRO`)
   * - Altitude sizing of very low orbits (`compute_atmospheric_density`, `compute_drag_acceleration`,
       `size_spacecraft`, `compute_budget_propellant_mass`, `PowerSystem`, `compute_orientation_factor`,
       `compute_beta_angle_range`, `InstrumentPerformance`)
     - Crisp et al. (2021): optical and SAR satellites from 150 to 800 km with electric propulsion (Tables 4 and 6,
       Figs. 4 to 6, digitized from the paper's vector paths)
     - The paper's drag is TAT-C's thermosphere at high solar activity (within 0.65% at an index of 0.9, with the drag
       areas of its body and arrays); its propellant is eq. (9)'s, which the rocket equation overstated by 10% at 330
       km; eq. (4)'s factor of arrays along the flow is their mean over the whole orbit, eclipse included (their mean
       in daylight at the paper's beta angle of 0 enlarges VHR-2's arrays by 15%, to 6.8 vs. 7.1 m², and over its
       orbit's beta angles of 19° to 32°, its horizontal arrays need 7.9 m²); Fig. 5's power system is TAT-C's
       arrays and battery with a fixed mass of 30.6 kg and a depth of discharge of 1 (within 1.2 kg rms); calibrated
       at 800 km, with ADBSat's Maxwell drag coefficients and no drag factor, TAT-C predicts VHR-2's Fig. 4 within
       4.0% rms, its least mass (300 kg at 320 km vs. 296 kg at 330 km), lowest altitude (166 vs. 160 km), and
       propulsion power (within 3%), but VHR-1 only within 45% rms; Table 6's arrays identify the SAR's power (one
       scale of eq. 3 for both cases, SAR-1's arrays within 2%), with which SAR-2 is fit within 3.3% rms with its
       frontal area (219 kg at 350 km vs. 217 kg at 370 km) and SAR-1 predicted within 10.8% rms; fitted drag factors
       are not identified for VHR-2 (0.93) or SAR-1 (1.37), which other inputs fit as well, and VHR-1's (3.64, 3.9
       times VHR-2's) fits its masses alone but not its arrays, and exceeds what accommodation gives for one geometry
       (:doc:`trade_studies/ValidateAltitudeSizingVLEO`)
   * - Visits of nanosatellite constellations (`collect_observations`, `swath_width_to_field_of_regard`,
       `WalkerConstellation`)
     - Cheng and Lucia (2025): Planet's Dove constellation and synthetic constellations of 160 satellites
       (Figs. 5 to 8, digitized from the paper's vector paths)
     - The 152 Doves imaging on 1 July 2024 give Fig. 5's visits a day within 6% from the equator to 69 deg, and
       Fig. 6's median and 95th-percentile intervals between visits within 0.2 and 0.6 h (with Flock 1C, drifted 4 to
       7 h in local time from the other Doves, the medians move by 3 to 5 h); toward the Doves' highest latitude,
       TAT-C's visits follow the swath geometry within 2%, twice Fig. 5's at 81 deg; evenly spaced planes reproduce
       Fig. 7's intervals within 0.13 h, and Fig. 8's visits a day by inclination, swath, and footprint within 7%
       (:doc:`trade_studies/ValidateCaptureLatencyNanosatellites`)
   * - Capture latency within a budget (`select_captures`, `compute_response_statistics` with `onset_density`)
     - Cheng and Lucia (2025): the Geoduck scheduler and its baselines for fires (NASA FIRMS) and landslides (NASA's
       Global Landslide Catalog) (Figs. 11 to 14 and 16)
     - Latencies by number of planes within 0.2 h of Fig. 16's medians from two captures a day; Fig. 14's plateaus are
       those of synthetic constellations of several planes, not of the Doves (7.2 vs. 4.0 h at the equator); with
       smoothed seasonal densities, Geoduck reduces the median latency by 1.38 to 2.58 times against Random (Fig. 11:
       1.43 to 2.53) and the tail by 1.66 to 3.40 times (1.78 to 3.08), with medians within 2.7 h of Fig. 11's;
       the reductions fall to 1 by three captures a day (Fig. 12), and Geoduck needs 2.2 to 2.5 times fewer captures
       than Random for median latencies of 8 to 30 h (Fig. 13: 1.8 to 2.2); Random's medians follow a Poisson process (16.6 h), 6 to 29% above
       Fig. 11's; the exact statistics fall within the spread of the paper's 1000 sampled onsets (about ±6%)
       (:doc:`trade_studies/ValidateCaptureLatencyNanosatellites`)
   * - Passes of Sentinel-2 (`collect_observations`, `GeneralPerturbationsOrbit.from_tle` with `repeat_cycle`)
     - McGrath et al. (2023): Sentinel-2A and 2B over four sites, 2018 to 2022 (Tables 2 to 4), and the archive's
       Level 2A acquisitions (Microsoft Planetary Computer)
     - Passes predicted from element sets of 2026 include all 2,126 acquisitions of the sites, of which the archive
       holds 96 to 99% of the passes, with no drift over the five years; 146 and 73 passes a year match Table 3
       (151 and 73) within 4%; the paper's analytical images a year (reproduced within 3%) overstate Madrid's passes
       by 36%, as a site sees a fixed set of relative orbits
       (:doc:`trade_studies/ValidateCloudFreeRevisitSentinel2`)
   * - Chances of a clear site (`build_climatology`, `sample_climatology`, `sample_field`)
     - McGrath et al. (2023): the archive's scene classification of each acquisition (1 km square), with MODIS
       Terra and Aqua (monthly and daily) and ERA5 cloud fraction
     - Climatologies' mean chances within 0.06 of the archive's clear shares (ERA5 within 0.01) at three sites and
       0.09 low at Bobo-Dioulasso (Terra on the day as well); Terra's cloud fraction on the day lowers Brier scores
       by 25 to 56% at every site, and ERA5 at the pass by 25 to 42% at three sites; tiles under X%
       cloud within 4 points of Table 4 at Madrid and Bobo-Dioulasso, while ERA5's cell shares under X% are 10 to
       40% low
       (:doc:`trade_studies/ValidateCloudFreeRevisitSentinel2`)
   * - Time to a clear image (`compute_response_statistics` with `probability_column`, `simulate_clear_sky`)
     - McGrath et al. (2023): days needed for a 60 to 90% chance of a cloud-free image (Table 2) and mean days
       between images under X% cloud (Tables 5 to 8)
     - Exact days for a 90% chance with ERA5's climatology within 15% of the archive's (22.8, 19.5, 26.1, 24.1 vs.
       19.9, 22.6, 30.1, 22.8 days), against Table 2's 15 to 60% short (17, 9, 17, 14); persistent weather (0.9 to
       1.7 day correlation) adds up to 3.1 days; mean days between clear acquisitions within 4% at three sites
       (:doc:`trade_studies/ValidateCloudFreeRevisitSentinel2`)
   * - Sampling of GNSS reflectometry constellations (`collect_reflections`, `ReflectometryReceiver`)
     - Winkelried, Ruf, and Gleason (2023): four designs of 24 receivers at 800 km with GPS, Galileo, and SBAS
       (Table 1)
     - With CYGNSS's fitted beams at the gain of the paper's larger arrays (the paper gives no patterns), spatial
       coverage of a 25 km grid in a day within 1 point globally and in every zone except for 30-30-30 (57.5% vs.
       63.0% globally, 20.5% vs. 35.5% at middle latitudes); temporal coverage lower in every zone, by 0.02 to 0.55
       of the four 6-hour periods, with 10 to 11 reflections tracked a second of 16 channels; beams narrowed for the
       arrays, or a lower minimum range-corrected gain, bracket the paper's results
       (:doc:`limb_and_space/ValidateReflectionsCYGNSS`)
   * - Latency through inter-satellite links and the cost of ground networks (`collect_crosslinks`,
       `compute_latencies` with `crosslinks`, `onboard_processing`, and `processing`, `price_ground_services`)
     - Kling, Moser, Hiebl, and Ziegler (2023): Walker constellations at 600 and 700 km, 11 ground stations, six areas
       of interest, and every network's latency (PM2AOS) and OPEX (Figs. 7 to 13, Table 4)
     - Mean latencies of Fig. 7's networks 74.1, 53.0, and 20.7 vs. ~77, ~53, and 20 min (waiting for the next
       acquisition of signal; 13.4 for the last if downlinked during a contact), OPEX within 1.5 M EUR except one network
       (12.2 vs. 9); fronts of the 90th percentile from 40.2 (contacts of 8 min or more; paper: above 40) and 30.6 (all
       contacts) to 313 min (~320); lower OPEX at 600 km and higher with five planes at the same latency, but a gap at
       600 km between 40 and 60 min, not 20 and 40; 60 min of processing 136.8 min onboard vs. 100.2 on the ground (~140,
       ~100); with ISLs (downlinked once in view, as the paper's algorithm stops) least 20.3 min (~20), 19.3 with five
       planes, 8.0 with shorter link times (~10), 25.0 within planes only, fronts ending at 67 min (~50); Table 4's
       points within 2 min of latency, the star at 6.7 vs. 5 M EUR and the triangle's network not found
       (:doc:`trade_studies/ValidateLatencyCrosslinks`)
   * - Orbits and viewing geometry against Orekit, and an audit of a scheduling benchmark (`schedule_tasks` with
       given opportunities, `Agility.slew_times`, `order`, `max_images_per_orbit`, `compute_tasking_metrics`)
     - Yin et al. (2026), EOS-Bench: 20 agile satellites imaging 500 targets over 12 hours, with access windows
       computed by Orekit and the schedules of 8 solvers
     - Cross-check: with one two-body phase a satellite, at one epoch (27 April 2026 17:29:55 UTC, to 0.1 s for 12 of 14
       satellites), the windows' edges are at Orekit's 5° horizon (within 0.05°), and their attitude angles are the
       inertial angles of Orekit's target-pointing attitude on the same orbits (within 0.001°, median). Audit: the
       instance's orbits are not at their stated epoch (its format falls back to the time of generation; 3% of windows
       above the horizon from it), its envelope bounds inertial angles (median 61° off nadir), every published schedule
       slews faster than the paper's transition times (its angles are never read, so slews take a constant 11.66 s,
       which likely makes the paper's agility analysis compare identical problems), and the exact MIP's candidates reach
       21% of the windows. The benchmark's code has since been fixed (epoch, an envelope in the local orbital frame
       holding a 45° cone and reaching 60°, and slew angles) and the MIP's candidates documented, but the published
       instance and schedules are not regenerated. The instance is not a reference for scheduling quality: on the same
       windows and rules, TAT-C's greedy insertion compares like for like with the published solvers (TP 2838 within the
       benchmark's count of images by orbit, vs. SA's 2833)
       (:doc:`trade_studies/ValidateGeometryEOSBench`)
   * - Collision risk of sized satellites and constellations (`DebrisFlux`, `compute_collision_probability`,
       `compute_fragment_count`, `size_spacecraft` with `debris_flux`)
     - Mackintosh et al. (2026): optical satellites sized for 0.5 m from 300 to 1000 km, and constellations of them
       for coverage above 40 deg within an hour, in the flux of MASTER-2009 (2019) and MASTER-8.0.5 (2024)
       (Tables 1, 4, and 5, Figs. 4 to 11)
     - Table 4's probabilities, fragments, and emission potentials to its precision, in the cells below each altitude
       its probabilities identify; one solar activity of TAT-C's thermosphere (an index of 0.75) gives its nine wet
       masses within 1.5%, but its propellant (eq. 6, and the delta-v of drag of the wet mass) understates its 300 km
       design (107 vs. 356 kg by `size_spacecraft`, with 1.9 to 2.2 times the probability); the probability peaks
       50 km above the flux, as published; eqs. 14 to 23 give Table 5's counts, but TAT-C's coverage of the counted
       Walker constellations observes 49 to 54% of 40 deg N in the worst hour, as eq. 21 doubles the swath (88 to 93%
       with half of it, and nearly twice the probability); two values of its tables and eqs. 17 and 19 misprinted
       (the counts unchanged) (:doc:`trade_studies/ValidateCollisionRiskMASTER`)
   * - Regional coverage patterns on a common ground track (`CommonGroundTrackConstellation`,
       `compute_access_profiles`, `compute_coverage_timeline`, `design_constellation_pattern`)
     - Lee et al. (2020): five examples of satellites trailing a seed on one repeat ground track (APC
       decomposition, quasi-symmetric baseline, and BILP with Gurobi)
     - With the J2000 epoch in TT (noon UTC leaves two printed patterns 13 steps short), every member of the
       printed patterns of Examples 1 and 5, propagated on its own orbit, sees its points as the seed does shifted by
       its steps (Example 3's, of a period above SGP4's deep-space 225 minutes, at all but 0.01% of points and steps); the
       baseline's numbers of satellites (22, 33, 6, 96) and patterns reproduced; the printed BILP patterns keep
       their requirements, and Example 5's coverage shares reproduced to 0.1%; with HiGHS in 20 minutes, the
       paper's 18 and 10 satellites without proof of optimality, 25 against 24, and on a grid of Antarctica
       other than the paper's, 7 (bound 5) against the baseline's 6; Example 4 is optimal at 32 against 29, a gap
       no change of points, epoch, inclination, or vertical explains, but within the access a degree of
       elevation adds (:doc:`trade_studies/ValidateConstellationPatternsAPC`)
   * - Multi-echelon spares (`SupplyChain`, `SparesPolicy`, `SparesCost`, `evaluate_spares`, `simulate_spares`,
       `spares_space`, `Study`, `optimize_pymoo`)
     - Jakob et al. (2019): spares of 40 planes of 40 satellites at 1,200 km in each plane and in parking orbits that
       drift under the planes (Table 6), 25 random problems (Tables 3 and 4), and savings by failure rate (Fig. 6)
     - Both published costs reproduced (503.2 and 319.2 vs. 319.1 million USD a year; 319.15 with altitudes above the
       equatorial radius, the rest from the paper's 365-day year), a saving of 36.6%; the parking altitude (792.3 km)
       within 3 to 5 km of the highest that meets the required fill rate, where the optimum of the paper's other
       variables lies; the model, as the paper's, does not hold the spares drifting to their planes by default (8.8 a
       year at 792.3 km, holding which reduces the saving to 34.8%); analytic model within 0.3% of simulations on average (paper:
       4.1%); cheaper policies than both published optima (484.2 in-plane, Q = 21 and s = 3; 309.0 with three parking
       orbits at 723 km, 308.7 simulated), found by genetic searches that end at 309.0 to 345.1 by seed; the paper's
       bound of 10 on the parking order limits these optima: within bounds widened to the launch capacity, one spare
       at a time in the planes from parking orbits that receive full launches costs 279.7 (12.4% less than 319.1, 279.6
       simulated, where it just misses the fill rate); Fig. 6's peak saving at 0.01 failures a year and single parking orbit at 0.001 reproduced, savings
       within 6.4 points, and larger at every failure rate within the wider bounds (13.2% to 52.0%)
       (:doc:`trade_studies/ValidateSparesMultiEchelon`)
   * - Spares policies in missions (`RestorationPolicy` with `resupply`, `SparesPolicy`, `evaluate_spares`,
       `simulate_spares`)
     - Han et al. (2025, 2026): 40 planes of 40 satellites at 1,200 km, with two spares launched to a plane once one
       fails without a spare, or 92 to a parking orbit at 735 km (Tables 6 and 5); SGP4 for the drift of parking orbits
     - In simulated missions, 0.058 satellites missing from each plane with direct launches (published: 0.0591) and
       0.244 with the parking orbit (0.2387); 0.058 to 0.059 and 0.249 by the analytic model and `simulate_spares`, in
       which planes fail as often when satellites are missing; costs of satellites, holding, and launches within 1.4%
       simulated, and a saving of 53% as published with the study's cost of transfers, which TAT-C does not model; about
       15% fewer missing if parking orbits reserve the spares ordered (TAT-C's default); parking orbits in line with
       planes within 0.15 degrees of SGP4 over 15 years; for 96 satellites at 1,000 km, without a reference, parking
       orbits save only if some satellites may be missing, each of which costs 0.41 to 0.44 points of coverage; with
       spares that fail in orbit, also without a reference, stocks of the formula, of `simulate_spares`, and of
       missions within about 1%, and a saving of parking orbits of 58% rather than 60% if they fail as often as
       satellites
       (:doc:`trade_studies/ValidateSparesCoverage`)
   * - Late launches and launch on need (`FailureModel`, `ExponentialDelay`, `TriangularDelay`, `RecordedDelay`)
     - An exact formula of the availability of one satellite; GCAT: the 70 GPS satellites of Blocks II and III in
       orbit from 1989 to 2026, and 60 launch failures of 22 launchers since 2000; GAO (2010, GAO-10-636): the GPS
       satellites guaranteed at 95% to 2024, with GPS III on time and 1 and 2 years late (Figs. 3, 5, and 6)
     - Availability within 0.0005 in five cases of delays, launch failures, and stand-downs; the GPS satellites
       operating within 1.6 (rms) of the record if launched on their recorded dates, with lives fitted to each
       generation, but 21 rather than 32 in 2025 with the lives known in 2010; 71.4 launches to keep 29.9 satellites
       operating, where GPS flew 71 for 30.9 (a check of consistency, as the lives are from the same record);
       launchers flew 8.3 times in the year after a failure, from 9.1 in the year before, between 7.8 simulated
       without catching up and 8.8 with; with lives fitted to GAO's curve without a delay only, a least number of 21
       or 22 satellites with a delay of 1 year (GAO: 21) and 18 or 19 with 2 years (GAO: 18), from a decline that
       begins up to about a year early (0.8 to 0.9 and 1.2 to 1.3 satellites rms over all months); delays of production and stages decided on failures are not validated
       (:doc:`trade_studies/ValidateLaunchOnNeedGPS`)
   * - Propellant and instruments as limits of satellite life (`PropellantSupply`, `instruments` of `FailureModel`,
       `critical_instruments` and `anticipation_years` of `RestorationPolicy`)
     - TRMM: the propellant left from 2001 to 2009 (Kakar, 2010), and its end on July 8, 2014; the solar activity
       recorded since 1957; WMO OSCAR: four instruments of NOAA-15 to -19 and MetOp-A, -B, and -C, from 1998 to 2026
     - Propellant used at 350 km 5% below the record, with the drag fitted at 402.5 km, but the end of
       the propellant had TRMM stayed there 6 to 8 months after NASA's estimate; the end of the propellant
       91 days late, predicted from 2005 with the recorded solar activity (3% of 8.6 years); delta-v against drag
       that differs from a plan with an average solar cycle by a spread of 0.30 to 0.44 over 10 years and 0.48 to
       0.67 over 5 (standard deviation of the logarithm); the share of satellites with each instrument that works
       within 0.04 over 20 years on average, but up to 0.36 off at single ages, as sounders wear out and constant rates
       do not; 0.60 with both microwave sounders (recorded: 0.65), from lives fitted to each alone; the policies, and
       the propellant of moves, are not validated (:doc:`trade_studies/ValidateSatelliteLives`)
   * - Repair and refueling in orbit (`ServicingPolicy`, `servicing` of `RestorationPolicy`, `evaluate_spares`, and
       `simulate_spares`)
     - Kim et al. (2026): 40 planes of 40 satellites, of which none, a quarter, or half of those that fail can be
       repaired (Tables 11, 12, and 14); Ho et al. (2019): the wait for one servicer of 50 modules in geostationary
       orbit
     - Yearly costs within 0.1% of the published 925.1, 790.6, and 661.9 million USD, less the repaired spares beyond
       those ordered, which the study leaves out and which add 0.9% and 2.9%; the same designs in missions within
       about 2% of the formulas, with holding 1 to 9% above the published values; the formulas overstate the spares
       of planes by 3% if half of the failures are repaired, and by a third if 80% are (use `simulate_spares`); waits
       of 30.4, 35.4, and 65.2 hours in missions (published: 30.5, 35.5, and 65.8). Both references are models;
       refueling, and servicers that travel between planes in the time computed from a delta-v, are not validated
       (:doc:`trade_studies/ValidateServicing`)
   * - Orders that adapt to the state of a constellation (`ReplenishmentModel`, `solve_orders`, `solve_stocks`,
       `OrderPolicy`)
     - Zheng and Federgruen (1991): 24 ordering problems with their optimal policies and costs (Table I); Sumter
       (2003): optimal replacement of the satellites of a constellation; She and Pecht (1992): the reliability of a
       system with warm standby
     - All 24 policies the same, and their costs to three decimals; the costs of Sumter to three decimals, with
       spares on the ground (those of one satellite with other inputs than its text states); expected results within
       1.2 standard errors of simulated missions; in an example over 12 years, adapting saves 6.9% of the cost of a
       fixed reorder point, of which stopping orders in time saves 6.2%, and spares on the ground save 1.1% at most
       if planes have enough in orbit, but 7% to 54% if they have none. Spares that fail in orbit
       (`FailureModel.spare_aging`): planes without orders within 1.3 standard errors of the formula. How fast they
       age is from generic data of dormant parts (Reistle, 2014), not of satellites. The references are models, not
       records of constellations
       (:doc:`trade_studies/ValidateAdaptiveOrders`)
   * - Spares on the ground that orbit planes share (`SharedStockModel`, `OrderPolicy.shared_ground`)
     - Queueing theory: machines that share spares and are repaired without waiting for each other; an exact solution
       for two planes, written for the test
     - Missions within 0.8 standard errors of the formula; policies that cost 0.5% to 4.4% more than the best for two
       planes, and for eight planes 1% to 7% more than a bound that no policy can beat; expected results within 0.9
       standard errors of simulated missions. In an example with eight planes, sharing saves 1% to 14% over spares on
       the ground for each plane, most for planes of few satellites. No published case of planes that share spares on
       the ground was found, nor a record of one
       (:doc:`trade_studies/ValidateSharedSpares`)
   * - Spares of several constellations that share launches and parking orbits (`JointSupplyChain`,
       `JointSparesPolicy`, `evaluate_joint_spares`, `simulate_joint_spares`, and `RestorationPolicy` with
       `resupply`, `JointResupply`)
     - Kim et al. (2025): three constellations of 480 to 572 satellites at 1,100 to 1,300 km, whose spares share the
       launches of a large launcher
     - Yearly costs of the published separate policies within 0.2%, if spares take ten times as long to rise as the
       printed mass flow rates give (1.2% otherwise). For the published shared policy, fill rates of planes within
       0.1 points, and a cost of 700 million USD rather than 718: the published cost of launches is 10% more than its
       rule allows, as an independent count confirms. The formula is within 1% of simulated costs, or 2% if parking
       orbits often run out, with fill rates of parking orbits up to 2 points too low for shared launches. Sharing
       saves 8% between the cheapest policies found, or 3% with the published limit on parked spares (published:
       3.6%). Missions that follow three of these policies agree with the simulations on launches (within 0.5%),
       spares in parking orbits (1.5%), and satellites missing (2.5 standard errors). Without a reference, two
       constellations of 96 satellites keep the same coverage for 16% to 17% less than with parking orbits of their
       own, if some satellites may be missing. No record of constellations that share launches of spares was found
       (:doc:`trade_studies/ValidateJointSpares`)
   * - Benefit of observing systems (`Application`, `evaluate_portfolios`, `PowerLawTransfer`,
       `compare_cost_effectiveness`, `efficient_frontier`)
     - Boukabara and Hoffman (2022): ATMS's benefit to global NWP (Figs. 2 and 3); Hoffman et al. (2025, WCAS): eight
       constellations' lives saved from CAT events and cost effectiveness (Figs. 4, 8, and 12); Hoffman et al. (2025,
       JTECH): sensor costs, design ensembles, and the refresh of copies of a sensor
     - Fig. 3b's scores reproduced except the refresh of the temperature and humidity profiles (0 in Fig. 3b, 0.67
       from Fig. 2's tables): benefit 0.454 from the tables, 0.429 from Fig. 3b's scores (paper 0.43); lives saved
       within 4 a year for an event and 2 in total in six cases (1279 vs. 1278 in the standard case); INB within
       $0.01B; the paper's efficient frontier (BL-EC, GEO-EC, ALL-EC, ALL-MC) with extended dominance (BL-MC
       is not dominated); in the MC Costs case, GEO-MC joins it and BL-MC lies $0.014B below it (the paper adds
       both); JTECH's design ensembles (1023 and 1,151,999 constellations, $56M to $6.84B and $14.96B). TAT-C's
       simulation of one ATMS refreshes every 11.5 h (ASPEN 12 h), with latencies of 0.33 to 0.81 h by network (1.5 h)
       and a benefit of 0.452 to 0.455 (0.454); constellations of two to four refresh 4 to 15% faster than ASPEN's rule
       of 12 h over the number of satellites, depending on their planes, and agree with it that two satisfy the refresh
       of global NWP (:doc:`trade_studies/ValidateBenefitASPEN`)

.. _modeling-guidance:

Modeling Guidance
=================

The validations found that a few modeling choices matter more than any
numerical error in TAT-C:

* **Velocity frame.** Scanners on spacecraft without yaw steering (NOAA-20,
  Terra, GCOM-W, GPM) scan perpendicular to the *inertial* velocity, which
  `Attitude(velocity_frame=VelocityFrame.INERTIAL)` models; TAT-C's default
  Earth-fixed frame misplaces ATMS's swath edges by up to 90 km along track.
  SAR images (zero-Doppler) and yaw-steered spacecraft (Sentinel-2, Metop)
  follow the default Earth-fixed frame.
* **Measured instrument parameters.** Nominal fields of regard gave swaths 11 km
  too narrow (ATMS) and 47 km too wide (VIIRS); parameters fitted to geolocated
  samples close the gap.
* **Instrument and body angles.** A fit to one instrument's samples measures
  that instrument's line of sight, not the spacecraft's attitude: on NOAA-20,
  the OMPS Nadir Mapper's scan line is rotated by 0.29 deg and ATMS's by
  0.06 deg, and CrIS's scan plane tilts 0.22 deg forward. The catalog gives
  such angles to the instrument (`yaw_angle`, `roll_angle`, and `pitch_angle`
  of a `PointedInstrument`), so that the instruments of one satellite share
  its body's attitude and can be carried together. Only the ISS's
  configurations (EMIT, ECOSTRESS, GEDI), PACE's tilt (OCI), and OCO-2's glint
  mode give the body an attitude.
* **Time step.** A view tailored to the analysis time step stretches along
  track, and its rigid footprint departs from the swath as the time step grows,
  most for views far from nadir, tilted, or yawed. Swept instruments
  (`is_swept`), as in every pointed configuration of the catalog, take as their
  swath the strip their cross-track line sweeps, which does not depend on the
  time step. All results above are with swept swaths, at time steps of 10, 30,
  and 120 s. Before they were added, the catalog's swath IoU at 120 s had been
  0.72 to 0.82 (Sentinel-1C), 0.73 to 0.76 (NISAR), 0.73 (EMIT), 0.90 (ECOSTRESS), 0.93 to 0.95
  (OCI, MSI, TROPOMI, DPR), and 0.17 (OCO-2 glint). Records were rescored on
  the same held-out data, with every other result unchanged; MSI, TROPOMI,
  DPR, OCI, and Sentinel-1's EW mode, whose tiers changed, were tested again on
  a later held-out day, which their records hold.
* **Element set age.** Use element sets near the analysis period, especially
  for low orbits with strong drag or frequent maneuvers (ISS, GPM), a
  multi-element `GeneralPerturbationsOrbit` for past periods, and a maintained
  orbit (`remove_drag=True` with a `repeat_cycle`) for analyses of months or
  more. Align the element set switches of formations with
  `align_element_switches`.
* **Predicted versus acquired.** TAT-C predicts what a system *can* observe.
  Acquisition plans, tracking limits, and archive gaps make the recorded
  observations a subset: Sentinel-2A's reduced plan, Landsat's low-Sun and
  night requests, 37 to 81% of predicted COSMIC-2 occultations recorded, and
  missing SSMIS data in TC PRIMED. A minimum target solar elevation of about
  5 deg reproduces the acquisitions of sun-synchronous land imagers. Over a
  year, Landsat 8 and Sentinel-2 acquired 84 to 88% of their sunlit passes over
  land; the medians of counts and average revisit intervals hardly change, but
  missed passes lengthen maximum revisit intervals (doubling the median of
  Sentinel-2A and 2B together, from 5 to 10 days).
* **Coincidences of samples.** Observation periods of scanning instruments last
  minutes; compare their epochs with `instantaneous=True`.
* **Statistics of sampled fields.** A single month's standard deviation of
  precipitation at a point predicts the next month's poorly (a correlation of
  0.16); smoothed or regional standard deviations, from climatology or another
  period, give calibrated sampling errors, and one regional decorrelation time
  suffices.
* **Times of hourly fields.** Give `sample_field` the times of hourly means at
  the middles of their hours, so that nearest values take the hour that
  contains each sample. Taking the last time stamp at or before each sample
  of means stamped at their middles (as Hocking et al.'s code does) lags the
  fields by half an hour, which moves the biases of single satellites by half
  an hour of local time, though not the errors of their ensembles.
* **Correlation of cost growth.** `CostModel.correlation` correlates the normal
  scores from which the growths of components are drawn; the growths of skewed
  distributions are correlated slightly less (0.486 for 0.5, with the cost
  growth factors of formal risk assessments). Use about 0.514 to correlate the
  costs of components by 0.5.
* **Costs within a study period.** A mission that is not sustained costs the
  satellites it launches by its end. To compare operational constellations
  over a fixed study period, as architecture studies do, use
  `DeploymentSchedule(sustained=True)`, which counts the share of the units
  (and later blocks' developments) in production at the end; the two differ by
  2 to 7% of the cost of a constellation over 30 years, unevenly between
  alternatives.
* **Contingencies of federations.** The payoff of a collaborative design whose
  partner defects decides which designs are strategically robust: an Earth
  observation system without stations that can lease six mid-latitude
  antennas loses little (3.8 h latency, against 3.6 h with three polar
  stations), and one that can lease one loses heavily. Design or vary the
  contingency rather than assume it (such as stations built if a partner
  defects, `GroundCost(staged=...)` at the decision of a `Stage`).
* **Staged deployment.** Search deployment paths exactly rather than decode
  them from a fixed jump in capacity: the best single-layer path starts with a
  large stage and then jumps unevenly, and saves 37% of the traditional cost
  against 30% for the best decoded path. Decide each stage ahead of the demand
  it serves, by its production and launch time: a stage decided when demand
  reaches capacity leaves demand unserved while it is produced (8.7% against
  5.1% deployed at once).
* **Late launches.** Draw the stand-down after a launch failure from records
  (`RecordedDelay`) rather than use one number: half of the launchers since
  2000 flew again within 134 days, but the mean is 185 and a tenth took more
  than 422. Set `launch_interval` to the least time between launches, not
  their average, or a mission never catches up after a delay, which launchers
  do in part. Try longer and shorter lives of satellites: those known in 2010
  put the GPS satellites operating in 2025 a third too low.
* **Near-polar streets of coverage.** The seam of near-polar planes opens by
  at least twice their inclination's difference from 90 deg, so that
  `SOCConstellation` chooses its polar pattern only where the footprints can
  cover it (not for 3.5 deg footprints at 97.6 deg). It designs for the
  footprints over the equator, where a circular orbit is lowest above the
  ellipsoid: designs for the footprints at the mean radius (such as Iridium's)
  leave gaps of seconds there.
* **Interference-limited links.** Broadband gateway and user links are often
  limited by interference (C/I of 18 to 21 dB): give it
  (`Transmitter.carrier_to_interference`,
  `MultibeamPayload.carrier_to_interference`), or the capacity of a satellite
  is overstated (by 9% for SpaceX's user payload). Interference that shares
  the carrier's path (or is under uplink power control) is held under a
  fade, and such a link's margin understates its fade margin (7 dB beyond
  the published attenuation for a margin of 1 dB). Interference from other
  earth stations does not fade with an uplink: give it as
  `Transmitter.carrier_to_external_interference`, which falls with the
  attenuation (the margin is then about 1 dB).
* **Rain fades.** Links are at a clear sky unless an attenuation is given
  (the `attenuation` of `compute_link_rate` and
  `compute_station_link_rates`), such as one exceeded a percentage of the time
  from ITU-R P.618 by ITU-Rpy (`pip install itur`, not a dependency of
  TAT-C), tabulated at stations by `AttenuationTable`. A ground receiver
  with a `Receiver.medium_temperature` also takes the atmosphere's noise
  (0.8 dB more loss for a 363 K terminal at 1.3 dB). Throughputs at every
  station's attenuation at an availability are pessimistic scenarios, since
  rain does not fall at every station at once; sample weather instead
  (`sample_exceedances`) for typical throughputs. Ka-band links at low
  elevations are the most affected.
* **Broadband demand and gateway antennas.** A constellation's throughput
  depends more on its demand and on how its stations' antennas are assigned
  to satellites than on whether the antennas share their capacity:
  `compute_network_throughput`'s maximum flow is within 2.3% of a
  one-to-one assignment for the most demand. Antennas assigned to each
  station's best links regardless of demand carry up to 30% less with 30
  stations (OneWeb and SpaceX without ISLs). Steerable beams, each at most
  its share of a satellite's rate, lower SpaceX's demand by 18% from its
  whole field of regard. State both choices, and compare them.
* **Navigation constellations.** Model the operational satellites (those with
  healthy broadcast ephemerides); public TLE groups include others, which make
  DOP 4 to 16% optimistic.
* **Solar activity in lifetimes and drag.** The default `SolarCycle` is a
  mean cycle, not a forecast: its strength of 1 exceeds every cycle since
  1964 (whose largest 81-day mean indices were 0.57 to 0.89), and its cosine
  falls later than real cycles (0.83 in December 2026, when the measured
  index was 0.33). Its lifetimes err short, which is safe for propellant and
  for outlasting a life but not for disposal: for a mission from 2027, its
  altitude window without propulsion lies 40 to 90 km above that of sampled
  forecasts. State today's activity and the expected next minimum as a
  `SolarActivityHistory` followed by a `SolarCycle`, sample the next cycle's
  timing, length, and strength (`SolarCycle.strength`), and the drag
  coefficient (2.2 ± 0.3 for spheres, more for a spacecraft in design), and
  check each requirement at its own end: the shortest lifetimes for an orbit
  that must outlast its life, the longest for the disposal rule, and the
  most drag for propellant (:doc:`../examples/sizing/PlanForSolarActivity`).
  Under measured activity, lifetimes are within about 15% in the median, and
  up to about 40%, as for operations.
* **Drag compensation.** Size the power of drag compensation at high solar
  activity (`SpacecraftSizing(activity="high")`), the conservative density
  of conceptual design, which is 2.7 times TAT-C's default moderate density
  at 330 km; held over a life, it overstates the propellant by 1.7 times
  even for a life that spans a solar maximum, and by 7 times for one in a
  declining phase (:doc:`../examples/sizing/PlanForSolarActivity`). Below about 300 km, the electric thrusters of the
  published optical design use more power than its 400 W payload, so size
  their power (`thruster_efficiency`) and the arrays that supply it (`PowerSystem`, whose `drag_coefficient` adds the
  arrays' drag) rather than a power fraction of the payload's alone.
* **Priors of capture schedules.** An optimal schedule trusts its density of
  onsets: with the prior year's daily events as Geoduck's prior
  (`select_captures` with `onset_density`), places of tens to hundreds of
  events a year wait 43 to 157 h at the median (9 to 12 h with a smoothed
  density), as days without events in the prior year get no captures. Smooth
  a prior of past events (`estimate_onset_density`, a kernel density of their
  days of the year) or mix it with a uniform density (its
  `uniform_fraction`) before scheduling with it.
* **Retired satellites of a fleet.** A catalog's group of a fleet includes
  satellites no longer operating, whose orbits may have drifted from the
  others': Planet's Flock 1C, 4 to 7 h from the other Doves in local time,
  fills the gap between the modes of their intervals between visits and moves
  their medians by 3 to 5 h. Model the operating satellites.
* **Clouds at a point and over an area.** A mean cloud fraction is the chance
  that a point (such as a site's 1 km square) is cloudy: sample a
  climatology's mean (`sample_climatology`) at the month and local time of
  each pass. The chance that an area (such as a 110 km tile) is nearly clear
  is far smaller; the share of times a reanalysis's cell is nearly clear
  (`at_most` of `build_climatology`) underestimates it by 10 to 40%.
* **Time to a clear image.** Take the quantiles of the waits with each pass's
  chance (`compute_response_statistics` with `probability_column`) rather than
  ln(1 - p) / ln f images at an analytical rate, which with an annual
  cloud fraction and a longitude-averaged count of images needed 15 to 60%
  fewer days than Sentinel-2's archive. Add persistent weather
  (`simulate_clear_sky`, correlation times of 1 to 2 days from
  `estimate_correlation_time` of a reanalysis) where clear images in a row
  matter: the longest waits grow by up to 12%. A single year of
  archive varies by tens of percent about the five-year value.
* **Reflectometry antennas.** The number of reflections a receiver tracks,
  and so its temporal coverage, depends on its antennas' field of view and
  its least range-corrected gain more than on its orbit: beams narrowed for
  larger arrays halve the reflections tracked and lower the revisits of 24
  receivers by a third. State both, and check the mean number tracked against
  the receiver's channels. A tabulated `GainPattern` reproduces CYGNSS's
  choice of reflections better than a parabolic beam.
* **Downlink during a contact.** Whether data observed while its satellite
  is in contact is downlinked at once (`during_contact="immediate"`) or waits
  for the next contact (`"next"`) changes a network's mean latency by a third
  (13.4 against 20.7 minutes for Kling et al.'s three polar and southern
  stations), and the advantage of inter-satellite links by 6 minutes. State
  the rule, and use the same one with and without crosslinks.
* **Scheduling benchmarks.** Check a benchmark's access windows against its
  stated orbits and attitude envelope, and its published schedules against
  its stated rules, before comparing schedulers on them; then compare them on
  the same windows and rules (`schedule_tasks(opportunities=...)` with the
  benchmark's angles, durations, slew times, and per-orbit limits). The
  published EOS-Bench instance follows neither its stated epoch nor its
  stated envelope, and its published schedules do not follow its transition
  times, so it cross-checks geometry but not the quality of schedules (its
  code has since been fixed, but the instance and schedules are not
  regenerated).
* **Counts of satellites for coverage.** Check an analytic count of the
  satellites that cover a region in a time against TAT-C's coverage of the
  constellation it counts: the published count of `ValidateCollisionRiskMASTER`
  covers about half the latitude band it intends, as it doubles the swath of
  each pass, and with the swath corrected remains a lower bound (88 to 93% of
  the band in the worst hour), as passes overlap.
* **Constellation patterns.** Give `design_constellation_pattern` a time
  limit: SciPy's HiGHS finds published patterns of the fewest satellites but
  may not prove them optimal in hours, and on large problems its
  time-limited pattern can need more satellites than the quasi-symmetric
  baseline (`method="symmetric"`), so compare the two, and report the lower
  bound. A pattern found within a time limit depends on the machine and its
  load. Elements "in J2000" are at noon TT, 64 s before noon UTC, which moves
  a ground track enough to break a published pattern. In SGP4, members of
  orbits whose periods are 225 minutes or more stray from the seed's ground
  track by kilometers (the Moon's and Sun's perturbations depend on the
  time), so check their own access near the edges of passes.
* **Benefits of constellations.** ASPEN's refresh of *n* copies of a LEO
  sensor (its refresh divided by *n*) is 4 to 15% slower than simulated, and
  does not depend on their planes. The maximum benefit by variable combines
  sensors of different types without combining their sampling: it suits
  applications that view each variable from its best source, but is a lower
  bound for those that assimilate every observation, such as global NWP. Score
  the performance of the constellation as a whole (its simulated refresh and
  coverage) for those. Judge alternatives by the efficient frontier with
  extended dominance, as cost-effectiveness analysis does; without it,
  alternatives that a mix of two others beats stay on the frontier.

.. _not-modeled:

Not Modeled
===========

* Refraction in the collection of occultations and in limb views, which use
  straight lines of sight. `refract_occultations` traces the refracted signals
  of occultations, through an atmosphere that varies only with height in each,
  and without the ionosphere.
* Terrain and surface type in reflectometry: specular points are on the
  ellipsoid raised by one elevation (hundreds of meters to kilometers from
  CYGNSS's over land), and a receiver ranks reflections by range-corrected
  gain alone, without a receiver's own rules for weak reflections or its
  preferences among transmitters.
* Scan duration: every pixel of a view is observed at one instant, which moves
  the pixels at the edges of a sweep by 1.5 to 4.5 km along track (MODIS, ATMS).
* Non-uniform scan rates: limb scans are at a constant angular rate, so MLS's
  two-speed scan differs by several seconds (tens of kilometers).
* Pointing limits in `collect_space_observations`, such as an antenna's field
  of view, and slews between attitudes, which are instantaneous in attitude
  schedules (only `schedule_tasks` times slews, by an agility, between the
  images it plans).
* Partial failures other than of whole instruments, such as channels lost, noise,
  or power that degrades: `FailureModel` gives each instrument one life, after
  which its observations are lost. Instruments fail independently of each other.
* Spares in orbit that use propellant as they wait: they only age
  (`FailureModel.spare_aging`).
* The supplies and failures of servicers in orbit: `ServicingPolicy` limits the
  delta-v of each visit, but not what a servicer carries or uses in all. Repairs
  and refueling always succeed, and servicers that stay attached to a satellite,
  to hold its orbit, are not modeled.
* Orders optimized for several planes together, other than for the satellites on
  the ground that they share: `ReplenishmentModel` plans each plane alone, and
  `SharedStockModel` planes alike, for satellites that fail at a constant rate.
  Planes that lose more coverage as others do may have better policies.
* Launches of spares shared by several planes without a parking orbit, whose
  satellites drift to their planes, and parking orbits shared by only some of the
  types of satellite of a mission: a `JointResupply` is of all of them, at one
  inclination.
* Forecast errors in the choice of maneuvers: `ManeuverPlanner` knows every
  event from the first decision. To count what a forecast misses, plan for the
  events forecast, and analyze those that take place with the plan's satellites.
* Events that compete for the same satellites in `compare_responses`, which
  takes each event alone, from the nominal places of the satellites, and moves
  one satellite at most. Its launches never fail or slip, and the whole
  comparison is tested only on constructed cases, as no published one was found.
* Acquisition plans, downlink processing time, and data gaps.
* The Sun's interference with optical crosslinks: `collect_crosslinks` takes
  lines of sight regardless of the Sun's direction (Kling et al. find its
  interference negligible).
* Synergies of observing systems in benefits: an `Application` scores one
  performance table, so combining systems needs a table of their joint
  performance, or the maximum benefit by variable; the benefit of
  redundancy, and of performance past an application's most useful values,
  is not valued.
* Drag in transfers, whose satellites are taken to hold their altitudes as they
  drift, and what satellites observe as they move later in a mission (into the
  planes of a stage, or from the place of a spare), which takes a computed time
  in which they do not operate. Those that spread along their plane after others
  fail are taken to be in their former places until they all arrive, and the
  policy that spreads them is not compared with flight data. The failures and
  capability phases of a mission are not summarized over the scenarios of an
  uncertain process (only its cash flows), and interference between the beams
  of a communications satellite is not modeled (beyond frequency reuse).
* Rain and cloud fades (ITU-R P.618) within TAT-C: links are at a clear sky
  (beyond their losses and margin) unless attenuations computed elsewhere
  are given. Sampled weather moves every component of the attenuation
  (gases, clouds, rain, scintillation) with one process, at the time and
  spatial correlations of rain, rather than synthesizing each as P.1853
  does.
  Interference is a given carrier to interference ratio, not computed from
  beam patterns, and network flows share antennas rather than assigning them.
* Drag coefficients from geometry: `size_spacecraft` takes drag coefficients
  as given, so the drag of very low orbits depends on a study's own
  coefficients (flat-plate coefficients of free-molecular flow reproduce
  published designs of novel materials without a drag factor, but not an
  optical design of current materials, which needs 3.6).
* Evolution of debris: a flux of debris (`DebrisFlux`) is that of one
  reference year, given by a study (TAT-C bundles none), over a satellite's
  whole life, without the debris that its own constellation and later
  launches add, and without its time in orbit before and after its life.
* Daily cycles of sampled fields: sampling errors model a stationary field, so
  sun-synchronous sampling of a field with a strong daily cycle has errors up
  to 25% larger than predicted, and a small bias (2 to 3% for IMERG
  precipitation over the Maritime Continent).

Changes to TAT-C from Validation
================================

Several validations found errors or missing capabilities, which were corrected
or added before the results above, including:

* the velocity frame and nadir reference options, scan view geometry (the bow
  tie of cross-track scanners), and `ConicalInstrument`;
* roll and pitch angle profiles, attitudes and attitude schedules, and target
  and glint pointing;
* maintained orbits, declared repeat cycles, and element set switch alignment;
* sun-synchronous ascending nodes (from the apparent Sun to sidereal time),
  train spacing, Molniya and Tundra periods and inclinations, and the polar
  streets-of-coverage pattern (and its seam and phasing at near-polar
  inclinations, and its footprints over the equator);
* refined access periods (rise and set times to a millisecond, grazing passes,
  and fields of regard on the ellipsoid);
* `split_polygon` for regions around the poles, `grid_observations` for points
  with a single sample, and the direction of grazing occultations;
* minimum and maximum target solar elevations, instantaneous coincidences,
  closest approaches, the `during_contact` option of `compute_latencies`, and a
  clock per navigation system in `compute_dop`;
* worker processes of parallel studies apart from those of `joblib.Parallel`,
  which failed after a parallel `Study`;
* uncertain processes in time, stage rules decided in every scenario at once,
  cash flows and net present values, values of flexibility, the capacity
  of multibeam communications satellites, the risk dominance and viability
  of games between actors, exact searches of staged deployment paths,
  command uplinks before tasked observations, production in lots with
  cumulative-average learning, ground segment costs and leases,
  cost-estimating relationships of a study's own, summaries of contacts by
  station, launches shared by planes, stages that reconfigure shells, and
  ground stations built at the decisions of stages,
  which the trade studies of
  `ValidateStagedDeploymentMLSD` and `ValidateRiskDominanceFSS` had written
  themselves;
* the propellant of drag compensation, an impulse over the exhaust velocity
  rather than the rocket equation (which overstated it by 10% at 330 km and
  40% at 200 km), the power of electric thrusters at the largest drag of a
  life, and solar arrays, batteries, and propulsion hardware sized with them,
  which `ValidateAltitudeSizingVLEO` found missing, with the daylight factor
  of arrays along the flow and the fixed mass of power systems, which it
  found eq. (4) and a payload's fraction of the dry mass to miss, and arrays
  sized at the worst beta angle of their orientation over the life rather
  than at a beta angle of 0;
* crosslinks between satellites, the routing of data through them to the
  earliest downlink, and the time to process data onboard before it is sent,
  which `ValidateLatencyCrosslinks` needed;
* tables of slew times by angle, slew angles summed by axes, task orders by
  profit and flexibility, durations by task, limits of images per orbit,
  given opportunities with their attitude angles, and schedule metrics in
  `schedule_tasks`, which `ValidateGeometryEOSBench` needed to compare it
  with published schedulers on the same windows and rules, and an image's
  move to the next orbit when its earliest orbit holds as many images as a
  limit;
* orbits whose planes drift through local time (`PrecessingOrbit`), a
  wide-field radiometer in `sample_field`, global means of samples binned by
  cell (`compare_binned_means`, `summarize_binned_means`), and the local-time
  trajectories of satellites, which `ValidateGlobalMeanSamplingCERES` needed;
* the risk of collision with orbital debris of sized satellites and
  constellations (a table of the flux of debris, the probability of a
  collision over the life, the fragments of a catastrophic collision, and
  their emission potential), with columns of the evaluations of sized
  designs, which `ValidateCollisionRiskMASTER` replicates;
* constellations of satellites trailing a seed on a common ground track by
  any delays, and the access profiles, coverage timelines, and patterns of
  the fewest satellites of Lee et al. (2020), which
  `ValidateConstellationPatternsAPC` found missing.
