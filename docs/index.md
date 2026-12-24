# ALMaSS *Folsomia candida* (Collembola) model and soil-water balance: implementation documentation

**Xiaodong Duan**, Social-Ecological Systems Simulation Centre, Department of Agroecology, Aarhus University

This site documents the C++ implementation of the cohort-based population model of the springtail *Folsomia
candida* in ALMaSS (Animal, Landscape and Man Simulation System), and the daily soil-water balance that supplies its
main driver. It is the online part of the MIDox paper "Implementation documentation of the ALMaSS *Folsomia candida*
(Collembola) model and its soil-water balance" (in preparation). The paper gives the narrative; this site gives the
classes, methods, configuration keys and source code.

The source code is the authority for implemented behaviour. The [Formal Model](https://doi.org/10.3897/aem.8.184962)
(Xie et al. 2026) states the intended biology; the departures are listed in @ref appendix_f "Appendix F". Calibration and
field tests are reported in the companion paper; calibrated values appear here as the defaults of the configuration
keys.

@anchor midox_navigation
## Documentation map

| Topic | Technical reference |
|:---|:---|
| Parameters, laboratory functions, food model, development, delivery of dispersers | @ref Collembola_Population_Manager "Collembola_Population_Manager" |
| One 10 × 10 m cell: food, mortality, reproduction, emigration | @ref Collembola "Collembola" |
| Life stages | @ref Collembola_Object "Collembola_Object" |
| Cohort storage | @ref CohortList "CohortList", @ref Cohort "Cohort" |
| Shared sub-population framework (schedule, locks, totals, output) | @ref SubPopulation_Population_Manager "SubPopulation_Population_Manager", @ref SubPopulation "SubPopulation" |
| Two-store soil-water bucket | @ref SoilWaterBalance "SoilWaterBalance" |
| Downhill routing of runoff | @ref SoilWaterRouting "SoilWaterRouting" |
| Water content to water potential | @ref SoilWaterPotential "SoilWaterPotential" |
| Daily soil-water update, evapotranspiration, soil temperature (landscape excerpts) | SoilWater_excerpts.cpp |

Appendices: @ref appendix_a "A, parameter table" · @ref appendix_b "B, software dependencies" · @ref appendix_c "C, compilation" · @ref appendix_d "D, input files" · @ref appendix_e "E, output files" · @ref appendix_f "F, departures from the Formal Model".

@image html Collembola_MIDox_Architecture.svg "Classes of the Collembola model, the sub-population framework and the landscape inputs" width=100%

@anchor midox_schedule
## Daily schedule in brief

1. The landscape advances the weather, simulates farm events and vegetation, and updates the soil water
   (Landscape::UpdateSoilWaterPotentialMap()).
2. @ref SubPopulation_Population_Manager::DoFirst "DoFirst()": the day's soil temperature and the temperature
   mortality of each stage are cached; every cell's suitability is recomputed
   (@ref Collembola::calSuitability "calSuitability()": 1 for soil habitat).
3. For every cell, in parallel: @ref Collembola::BeginStep "BeginStep()" (soil water, management counters, food
   availability), then @ref SubPopulation::Step "Step()": @ref Collembola::doMortality "doMortality()",
   @ref Collembola::doMovement "doMovement()" (emigrants into the cell's outbox),
   @ref Collembola::doReproduction "doReproduction()".
4. @ref Collembola_Population_Manager::DoLast "DoLast()": @ref Collembola_Population_Manager::deliverDispersers "deliverDispersers()"
   (arrivals, cohort merge), then @ref Collembola_Population_Manager::doDevelopment "doDevelopment()" for all cells,
   the totals and the daily output line.

@anchor midox_notes
## Implementation notes a user must know

- **Deterministic biology.** The Collembola classes draw no random numbers, and no cell writes into another during
  the parallel loop; the output does not depend on the number of threads. Differences between runs come from the
  landscape (farm management).
- **Populated habitats.** Every soil-habitat cell (food availability above 0) starts with 100 adults
  (@ref Collembola_Population_Manager::initialisePopulation "initialisePopulation()"); permanent crops hold none.
- **Temperature** is the daily mean soil temperature of the 0–7 cm layer from the weather file, the same in every
  cell (COLLEMBOLA_SOIL_TEMPERATURE).
- **Soil water** is the water potential of the 0–7 cm layer of the 10 m soil cell under the centre of the
  Collembola cell (SOIL_WATER_MODE 3).
- **Dispersal.** 0.001 of a crowded or food-poor cell's adults leave per day, split among its soil-habitat
  neighbours. A daily log (COLLEMBOLA_DISPERSAL_LOG_FILE) records triggers and movement.
- **Configuration.** A key set in the run configuration overrides its default in the source; the last occurrence
  wins.
