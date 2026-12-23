# Use of this repository in the Northern Forest multi-model evaluation

This code supplied one or more engines to the six state evaluation (Maine, New Hampshire, Vermont, Michigan, Wisconsin, Minnesota) documented at https://github.com/holoros/northern-forest-mpi. The full documentation of data, scoring and assumptions is docs/MODEL_DOCUMENTATION.md in that repository. This page records how the engine was set up there and how to run the matching no harvest scenario with the original code. Items marked "not recorded" should be supplied by the model expert.

## Setup as evaluated

### FVS default
Setup: fvs-modern pinned binaries, no calibration keywords. The Northeast build matches the pinned binary to 1e-16 on 40 Maine pairs; the Lake States build matches on 38 of 40 Michigan pairs and differs by up to 4.1% on two. Fitting data behind the variant equations: not recorded. Known behavior: overpredicts net growth on cut plots; triples six state standing volume in 100 years with no harvest.

### FVS recalibrated
Cross-fitted arm: one gross growth scalar per fold applied in post-processing (12 fold scalars, 0.846 to 0.915), net growth recomputed as gross minus mortality. Registered arm: SDIMAX x 1.3 (Northeast) or 1.1 (Lake States) with FIXMORT 0.01, fitted on the fit half of the pairs and scored on holdout for C2 and P2 only. Fitting grid, loss and FIXMORT units: not recorded. MPI lift over default: 2.7 (Minnesota) to 15.8 (Maine) points.

## Common data and scoring

Observations are US Forest Service FIA remeasurement pairs from the public FIADB tables. Statewide targets are aboveground live dry biomass (no foliage, live trees 1 in and larger, forest land), gross growth, mortality, net growth and removals. Scores use the five pillar Model Performance Index described in the linked documentation. No restricted plot data are in either repository.

## No harvest scenario protocol

Purpose: each expert runs no harvest in the core model with the original code, for comparison with the ensemble runs here.

- Extent: one or more of the six states, all forest land.
- Start: state the start year and the inventory used. Ensemble runs here start in 2000 (FVS), 2006 (Gompertz CBM) or 2025 (yield curves); CBM, CEM and LANDIS-II run 50 years.
- Harvest: none. Say whether natural disturbance and regeneration are on.
- Climate: none or baseline. Say which.
- Return per state and year (5 or 10 yr steps, at least 50 years): aboveground live biomass (Tg dry mass, live trees 1 in and larger, no foliage) or carbon with the fraction stated, forest area (ha), and gross growth and mortality if available.
- Reference values, no harvest, 50 years unless noted: FVS stem volume 2000 to 2100 +193% (default) and +107% (recalibrated), six state total; CBM with FVS curves +59% to +70%; Gompertz CBM +17% (MI), +31% (MN), +26% (WI); CEM +16% (NH) to +59% (WI); LANDIS-II Maine +91%; FIA yield curves +28% (NH) to +51% (MI). These are demonstration or sensitivity results, not projections.
