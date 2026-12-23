---
title: "Implementation documentation of the ALMaSS *Folsomia candida* (Collembola) model and its soil-water balance: a MIDox paper"
author: "Xiaodong Duan"
bibliography: refs.bib
link-citations: true
---

**Xiaodong Duan**

Social-Ecological Systems Simulation Centre, Department of Agroecology, Aarhus University, Denmark ⟨CHECK: affiliation⟩

Corresponding author: Xiaodong Duan, xd\@agro.au.dk

Article type: Model Implementation Documentation with Doxygen (MIDox), *Agricultural and Environmental Modelling*

## Abstract

The Formal Model of *Folsomia candida* for the Animal, Landscape and Man Simulation System (ALMaSS) states how
temperature, soil water and food govern the development, reproduction, mortality and dispersal of this springtail
[@Xie2026]. This MIDox paper documents the C++ code that implements it, together with the daily soil-water balance
that supplies its main driver. The model is cohort based. The landscape is covered by 10 × 10 m cells, each holding
cohorts of eggs, juveniles and adults. Their development, egg laying and mortality respond every day to the soil
temperature and the soil water potential of the 0–7 cm layer and to the food availability of the cell. Food
availability follows the habitat, cultivation, the growing crop, crop residues and, under grain cereals, a cereal
food factor. It also sets a carrying capacity, above which juveniles and adults suffer competition mortality. The
soil water comes from a two-store bucket for every 10 m cell of the landscape, driven by rain, Makkink reference
evapotranspiration and the leaf area of the vegetation, and converted to water potential with each soil's retention
curve. All rates act as deterministic fractions of cohorts; the Collembola code draws no random numbers, and in the
tested runs the output was identical at 1 and 16 threads. Every difference from the Formal Model (19 in all) is
listed with its reason. The main ones are an egg drought curve refitted to its source data, juveniles moved to the
adult drought curve, a replaced moisture response of egg laying, density regulation, an implicit drought refuge and
a computed soil-water balance. The annotated source, the Doxygen HTML documentation and a parameter table generated
from the source are archived together. The calibration and the tests against field data are reported in a companion
paper.

**Keywords:** ALMaSS; cohort model; Collembola; Doxygen; *Folsomia candida*; implementation documentation;
reproducibility; soil water balance

## 1. Introduction

*F. candida* is the springtail of the standard soil reproduction test, ISO 11267. @Xie2026 presented its Formal
Model for ALMaSS: laboratory responses of development, reproduction and mortality to temperature and soil water, food
availability, predation and dispersal, placed in a farmed landscape where soil water, crops and cultivation differ
between fields and from day to day. This paper documents how that model is implemented. It is the second of the three
documents proposed for ALMaSS models: the Formal Model states and justifies the intended biology [@ToppingFM2022],
the Model Implementation Documentation with Doxygen (MIDox) records the code that runs, and a testing and
calibration paper reports how the code behaves against data [MIDox editorial, *Agricultural and Environmental
Modelling* ⟨CHECK: citation of the editorial⟩]. The calibration and the field tests of this model are reported in the
companion paper [@DuanP1]; they are not repeated here.

The model is written in C++17 with OpenMP and is part of the ALMaSS code base [@ToppingALMaSS2022]. It is a cohort
model: animals are numbers held in cohorts that share a development state, not individuals. Springtails reach tens of
thousands per square metre, so a 10 × 10 km landscape holds in the order of 10¹² animals, far more than an
individual-based model can carry. The cohort machinery comes from the ALMaSS sub-population framework, which is shared
with the aphid models; the Collembola classes derive from it and add the biology. The soil water potential that drives
most of the biology is computed by the landscape, in a two-store soil-water balance written for this model and
documented here with it.

Three principles run through the implementation. Every rate is a deterministic fraction of a cohort, so differences
between runs come only from the landscape. Every parameter is a configuration key declared in the source with its
default, and the defaults are the final values of the companion paper. Where the code departs from the Formal Model,
the source says so and gives the evidence; this paper collects those departures (Appendix F). A 30-year run on a
10 × 10 km landscape (about 10⁶ cells) takes 2 h 44 min and 23.6 GiB of memory on 16
cores. Table 1 links the main components to the online documentation.

**Table 1.** Main components and their online documentation (Doxygen HTML at https://thealmass.github.io/collembola-midox).

| Component | Role | Online documentation |
|:---|:---|:---|
| `Collembola_Population_Manager` | parameters, laboratory functions, food model, development, dispersal delivery | `https://thealmass.github.io/collembola-midox/classCollembola__Population__Manager.html` |
| `Collembola` | one 10 × 10 m cell: food, mortality, reproduction, emigration | `https://thealmass.github.io/collembola-midox/classCollembola.html` |
| `SubPopulation_Population_Manager` | daily schedule, grid, locks, totals, output | `https://thealmass.github.io/collembola-midox/classSubPopulation__Population__Manager.html` |
| `SubPopulation`, `CohortList`, `Cohort` | cohort storage and bookkeeping | `https://thealmass.github.io/collembola-midox/classSubPopulation.html` |
| `SoilWaterBalance` | daily two-store soil-water bucket | `https://thealmass.github.io/collembola-midox/structSoilWaterBalance.html` |
| `SoilWaterRouting` | downhill routing of runoff | `https://thealmass.github.io/collembola-midox/structSoilWaterRouting.html` |
| `SoilWaterPotential` | water content to water potential | `https://thealmass.github.io/collembola-midox/structSoilWaterPotential.html` |
| `Landscape::UpdateSoilWaterPotentialMap()` | daily soil-water update of the landscape | `https://thealmass.github.io/collembola-midox/SoilWater__excerpts_8cpp.html` |

## 2. Model overview

### 2.1 Purpose and scope

The model predicts the density of *F. candida*, and after calibration of arable springtails as a group, on farmland
and the adjoining habitat, day by day, under realistic weather, soils and farm management. It is meant for relative
comparisons of scenarios, such as management or exposure scenarios against a baseline. Outside its scope are food
types (the Formal Model's food-quality weights are not used, because ALMaSS carries no food-type pools), the vertical
position of animals in the soil (represented only implicitly by the drought refuge, Section 4.5), individual variation
and genetics.

### 2.2 System architecture

Figure 1 shows the classes and the flow of data between them.

![**Figure 1.** Classes of the Collembola model, the shared sub-population framework and the landscape inputs. Open arrows: inheritance. Filled arrows: data flow.](Collembola_MIDox_Architecture.png){width=16cm}

- **Collembola_Population_Manager** (derived from SubPopulation_Population_Manager) declares all configuration keys,
  holds the laboratory functions of the Formal Model, the food model and the development step, and delivers the day's
  dispersers. It caches the day's temperature and the temperature part of mortality, which are the same in every cell.
- **Collembola** (derived from SubPopulation) is one grid cell. It holds one cohort list per stage, its food
  availability, its farm-management counters and its outbox of dispersers, and runs mortality, reproduction and
  emigration.
- **CohortList** and **Cohort** store the animals. A cohort has a number of animals (a real number), a development
  progress in [0, 1) and a development threshold (1 for Collembola).
- **Landscape** supplies the environment: the day's soil water potential of the 10 m soil cell under the Collembola
  cell (`Landscape::SupplySoilWaterPotential()`), the soil and air temperature, the element type, the crop and its
  green biomass, and the day's farm events. The soil water is computed by `Landscape::UpdateSoilWaterPotentialMap()`
  with `SoilWaterBalance`, `SoilWaterRouting` and `SoilWaterPotential` (Section 4.1).

Data flow one way: the landscape updates weather, farm events, vegetation and soil water; the Collembola cells read
them. The model does not feed back on the landscape. The soil water is also used by the landscape itself: the
vegetation growth modifiers of ALMaSS read the water content of each 10 m soil cell (`VEG_MODIFIERS_ON`), so the
soil-water balance runs in every simulation, whichever species is modelled.

### 2.3 Emergence and adaptation

Population density emerges from births, development and five mortality terms. Two feedbacks shape it. Competition
mortality acts when the density of juveniles and adults exceeds a carrying capacity set by food availability, so the
capacity of a cell follows its habitat and its farm calendar rather than being prescribed. Drought acts through the
soil water: dry spells kill eggs and, more slowly, juveniles and adults, and dry soil stops egg laying and, past
0.56 MPa, adult ageing (drought quiescence). Recolonisation of cells that have lost their animals emerges from adult
dispersal between neighbouring cells. There is no individual decision making and no adaptation in the sense of
individual behavioural choice: dispersal is a rule applied to a fixed fraction of the adults of a triggered cell
(Section 4.7).

### 2.4 Spatial and temporal implementation

**Space.** The landscape is a 1 m raster of polygons, each with an element type (habitat), a soil type and, for
fields, a farm. The Collembola grid divides it into cells of `COLLEMBOLA_GRID_WIDTH` × `COLLEMBOLA_GRID_HEIGHT` m
(default 10 × 10 m, 100 m²). Each cell is placed at the centre of its square and takes the element type found there.
The soil-water balance runs on its own 10 m raster; each soil cell takes the soil, slope and vegetation of the polygon
under its centre pixel, and a Collembola cell reads the soil cell that contains its centre. Densities per m² are cell
totals divided by the cell area. The grid is bounded by the landscape edge; neighbours outside it are skipped.

**Time.** The step is one day. The weather input is hourly (ERA5-Land in the companion paper; @MunozSabater2021). The
soil-water balance uses the day's rain, mean air temperature and global radiation; the Collembola processes use the
day's mean soil temperature of the 0–7 cm layer, as the Formal Model specifies (`COLLEMBOLA_SOIL_TEMPERATURE`,
default true; false switches to air temperature). Before the first population step the landscape runs one hidden year
on its own (Section 3.1).

## 3. Scheduling and control flow

### 3.1 Initialisation

The command-line driver builds the landscape (polygons, soils, farms, weather) and then creates
Collembola_Population_Manager. Its constructor calls `initialisePopulation()`, which builds the grid. Every cell whose
centre lies on soil habitat, that is an element type with food availability above 0 (Section 4.6), receives 100
adults (1 m⁻²) in one cohort and suitability 1. All other cells are created empty with suitability 0. Fields are
flagged as farm cells. The landscape then runs one hidden year alone (`Landscape::RunHiddenYear()`), which starts the
farm management, the vegetation and the soil water. During the hidden year the soil water is driven by a reference
evapotranspiration (crop coefficient at a reference leaf area index of 1), because the crops are not yet growing; from
the first population year on it uses the vegetation of each polygon. The soil stores start at half of the water
available between their minimum and field capacity.

### 3.2 Daily sequence

Each day the landscape first advances the date and the weather, simulates the farm events and the vegetation, and
updates the soil water (`Landscape::UpdateSoilWaterPotentialMap()`). Then the Collembola manager runs one step
(`SubPopulation_Population_Manager::Run()`):

1. **DoFirst()** (serial, then a parallel loop over rows):
   - `updateDevelopmentSeason()` caches the day's temperature (soil temperature by default);
   - `updateMortalityRates()` caches the temperature mortality of each stage, clamped to [0, 0.99];
   - the framework's landscape-wide development cache is filled with zeros (unused by Collembola, Section 4.3);
   - every cell's suitability is recomputed by `Collembola::calSuitability()`: 1 for soil habitat, 0 otherwise;
   - wind-borne movement is skipped (Collembola have no flying stage).
2. **Cell loop** (OpenMP, rows handed out dynamically). For each cell, under its lock, `Collembola::BeginStep()` reads
   the day's soil water potential once, updates the farm-management counters and computes food availability and the
   food score. Then `SubPopulation::Step()` returns at once for an empty cell and otherwise, under the cell lock,
   recomputes suitability and runs `Collembola::doMortality()`, `Collembola::doMovement()` (emigration into the
   cell's own outbox), the base `doDevelopment()` (a no-op) and `Collembola::doReproduction()`.
3. **DoLast()** (`Collembola_Population_Manager::DoLast()`): first `deliverDispersers()` (arrivals, Section 4.7) and,
   if set, one line of the dispersal log; then the framework's end of day: `Collembola_Population_Manager::doDevelopment()`
   advances development in all cells, `doSpeciesLastThing()` writes the optional predator-link table, the totals are
   summed and the daily output line is written.

Within a cell the order is fixed: mortality acts on the morning's animals, then emigrants leave, then reproduction
adds the day's eggs. Arrivals and development follow after every cell has stepped. Eggs laid today are therefore not
exposed to today's mortality, and arriving adults develop the same evening as residents. Development runs from the
last stage to the first, so a cohort that moves on today enters the next stage after that stage has been advanced and
receives one day of development, not two.

### 3.3 Parallelism, determinism and random numbers

The Collembola processes draw no random numbers: every rate is deterministic and acts as a fraction of a cohort.
Differences between runs come only from the landscape, whose farm-management decisions and dates are drawn with the
run seed (`G_FIXEDRANDOMSEED`). With the default keyed random-number mode (`G_RNG_MODE` 1) each landscape draw is keyed
to its entity, day and purpose, so it does not depend on which thread makes it.

Cells are processed in parallel, and a cell's state is changed only by the thread that holds its lock. No cell writes
into another during the cell loop: emigrants wait in the source cell's outbox, and in the delivery pass each cell
reads its neighbours' outboxes and writes only to itself, visiting the neighbours in a fixed order. Development is
parallel over rows, and each row belongs to one thread. The output therefore does not depend on thread timing or on
the order in which cells are visited. For the documented build, the daily output of four calibration sites was
byte-identical between runs on 1 and on 16 threads over all days compared (3 488–7 300 days per site;
`evidence/thread_check.txt`).

## 4. Implementation details

Each subsection gives the purpose, the implementation, the biological basis, the key methods and the departures from
the Formal Model. Parameter values are the defaults; every key, its default and its source line are listed in
Appendix A. Water potential ψ is in MPa and positive (drier soil has a larger ψ).

### 4.1 Soil water and evapotranspiration (landscape)

**Purpose.** A daily soil water potential of the surface layer (0–7 cm) for every 10 m cell of the landscape.

**Implementation.** `Landscape::UpdateSoilWaterPotentialMap()` (default `SOIL_WATER_MODE` 3) runs, for each 10 m
soil cell, the two-store bucket `SoilWaterBalance::StepTwoLayerPrepared()` with the parameters of the cell's soil.
The surface store is 0.07 m deep; the root store below it is an effective storage depth of 0.40 m
(`SOIL_WATER_BUCKET_ROOT_DEPTH_M`). The limits of both stores come from the soil's own retention curve
(`SOIL_WATER_SOIL_SPECIFIC`, default true): saturation at pF 0, field capacity at pF 2, the minimum (wilting point)
at pF 4.2, and a lower surface floor at pF 5 that only evaporation can reach. Each day, in this order:

1. rain, less a slope-dependent runoff fraction (2 % per degree of slope, at most 100 %), enters the surface store;
   water above saturation overflows into the root store, and what the root store cannot hold becomes runoff;
2. the surface store loses the fraction e^(−0.7 LAI) of the day's evapotranspiration demand as soil evaporation;
3. the rest of the demand is transpiration, taken from the root store down to its minimum and then from the surface
   store down to its minimum;
4. half of the surface water above field capacity drains into the root store, and 5 % of the root-store water above
   field capacity drains below the profile;
5. half of the locally generated runoff is routed downhill along static, strictly downhill D8 links
   (`SoilWaterRouting::Redistribute()`); a downhill cell absorbs it into its surface and then its root store up to
   saturation and passes the rest on, and water that reaches a sink, the raster edge or a water body leaves the grid.

Soil evaporation follows the two-stage scheme of FAO-56 [@Allen1998]: the full rate until the surface has lost a
readily evaporable depth of water below field capacity (`SOIL_WATER_REW_MM`, 4.5–10 mm by texture), then a rate falling
linearly with the remaining water to zero at the surface floor. `SoilWaterBalance::SurfaceEvaporation()` integrates
this exactly within the day, because a daily explicit step would empty a sandy soil's few millimetres of stage-2 water
in one day.

The evapotranspiration demand is K~c~ × ET~0~. ET~0~ follows the Makkink equation [@Makkink1957; @deBruin1998] from
the day's mean temperature and global radiation (`ET0_METHOD` 1, coefficient 0.7). The crop coefficient is
K~c~ = 1.1 − 1.1 e^(−1.5 LAI) with a floor of 0.3 for bare soil (`CropCoefficient()`). Grass-covered non-crop
elements evaporate as turf (LAI 1.3, K~c~ 0.94), unsealed elements without plant cover at the bare-soil rate, and
sealed surfaces and water not at all.

The surface water content θ is converted to ψ with the van Genuchten curve of the polygon's soil (`SWRC_PARAMS`: four
parameters for each of 15 soil classes, from @Norouzi2025 for mineral soils and the HYPRES organic class of
@Wosten1999 for organic soils),

$$\theta(\mathrm{pF}) = \theta_r + \frac{\theta_s - \theta_r}{\left[1 + \alpha\, 10^{\,n\,\mathrm{pF}}\right]^{1 - 1/n}},
\qquad \psi = 10^{\,\mathrm{pF} - 4}\ \mathrm{MPa},$$

inverted by bisection on pF in `SoilWaterPotential::Exact()`. The conversion is made when a Collembola cell asks for
its potential, once per cell and day (`Collembola::BeginStep()`).

**Basis.** Springtails respond to the water potential of the upper few centimetres of soil, which dries and rewets
within days. A single store of 7 cm emptied every spring, because transpiration then had only the surface layer to
draw on; the root store below it carries the crop through spring as a real profile does. The root-store depth is not
calibrated; the companion paper brackets it [@DuanP1].

**Key methods.** `Landscape::UpdateSoilWaterPotentialMap()`, `Landscape::SupplySoilWaterPotential()`,
`Landscape::SoilCellPolygon()`, `SoilWaterBalance::StepTwoLayerPrepared()`, `SoilWaterBalance::SurfaceEvaporation()`,
`SoilWaterRouting::Build()`, `SoilWaterRouting::Redistribute()`, `SoilWaterPotential::Exact()`, `CropCoefficient()`,
`ReferenceET0mm()` (`src/Landscape/`; the landscape functions are reproduced in `SoilWater_excerpts.cpp`).

**Departure from the Formal Model.** The Formal Model takes the ERA5-Land soil moisture of the 0–7 cm layer, removes
the local evapotranspiration and redistributes it over the landscape by elevation and slope (its Eqs. 1–5). The
computed balance produces the field-to-field differences and the short dry spells that a reanalysis cell smooths
away. The Formal Model's form remains available (`SOIL_WATER_MODE` 0 or 1).

### 4.2 Temperature

All temperature responses read one value per day, cached by `updateDevelopmentSeason()`: the daily mean soil
temperature of the 0–7 cm layer from the weather input (`Landscape::SupplySoilTemp()`), as the Formal Model specifies.
The same value applies in every cell; the soil-water balance uses the air temperature.

### 4.3 Development

**Purpose.** Advance each cohort from egg to juvenile to adult, and age adults until they die.

**Implementation.** `Collembola_Population_Manager::doDevelopment()` adds the day's increment to the development
progress of every cohort in every cell. The increment of a stage is the minimum of a temperature rate and a
soil-water rate (`getDailyDevIncrementCell()`):

- temperature: the cardinal-temperature model of Lobry, Rosso and Flandrois (`calculate_lrf()`), with the optimum
  rate and the minimum, optimum and maximum temperatures of Formal Model Table 1;
- soil water: for eggs and juveniles the plateau–linear–zero functions of Formal Model Eqs. 8–9; for adults a
  constant 0.052 d⁻¹ up to 0.56 MPa and zero beyond (`calculate_growth_rate_adults_soil_water()`).

Only the juvenile rate is multiplied by the cell's food availability A
(`calculate_weighted_growth_rate_juveniles()`). A cohort whose progress reaches 1 moves, with all its animals and zero
progress, to the next stage; an adult cohort that completes its stage is removed, so the adult rate is the senescence
clock. When a stage list holds more than 300 cohorts, cohorts within 0.02 of each other in progress are merged
(population-weighted progress; `CohortList::mergeSimilar()`). This bounds the number of cohorts in winter and in
drought, when development is slow and a new egg cohort is laid every day.

**Basis.** Formal Model Table 1 and Eqs. 6, 8 and 9. Eggs develop on yolk, so food cannot slow them.

**Key methods.** `doDevelopment()`, `getDailyDevIncrementCell()`, `calculate_weighted_growth_rate_eggs()`,
`calculate_weighted_growth_rate_juveniles()`, `calculate_weighted_growth_rate_adults()`, `calNextStage()`.

**Departures from the Formal Model.**
1. Food scales the juvenile transition only. The Formal Model (Eq. 6) scales all three; for adults this would make
   starving animals age more slowly and live longer.
2. Food *availability* scales development, not the full food score: the score's temperature and soil-moisture terms
   would apply those drivers a second time.
3. Adult development stops at 0.56 MPa, not 0.096 MPa, so that adults never stop ageing while they still lay eggs
   (Section 4.4).

### 4.4 Reproduction

**Purpose.** Adults lay eggs.

**Implementation.** `Collembola::doReproduction()` adds adults × eggs per adult per day as one new egg cohort with zero
progress. The daily egg number (`calculate_daily_egg_number()`) is the minimum of two responses (Formal Model Eq. 14):

- temperature: the cardinal-temperature curve of Formal Model Table 2, peaking at 5.58 eggs adult⁻¹ d⁻¹ at 18.8 °C
  (zero below 1.51 °C and above 29.3 °C);
- soil water: the product of a wet and a dry logistic shoulder in log~10~ ψ
  (`calculate_daily_egg_number_soil_water()`),

$$E(\psi) = E_{\max}\,\left[1 + e^{-k_w(\log_{10}\psi - \log_{10}\psi_f)}\right]^{-1}
\left[1 + e^{\,k_d(\log_{10}\psi - \log_{10}\psi_d)}\right]^{-1},$$

with E~max~ = 8.542, wet-shoulder EC~50~ ψ~f~ = 0.00112 MPa and slope k~w~ = 13.79 per decade, dry-shoulder EC~50~
ψ~d~ = 0.00257 MPa and slope k~d~ = 4.443 per decade. Because the shoulders overlap, the curve peaks at 5.47 eggs
adult⁻¹ d⁻¹ at 1.6 kPa and falls below 1 % of its maximum at 35 kPa. Water cells, which report ψ = 0, give no eggs.
Food does not limit egg laying; the food score is passed to the function but not used.

**Basis.** The dry shoulder is fitted to the juveniles produced by adults at 15 measured water potentials in a loamy
sand from Foulum [@Wang2022], where reproduction stopped by about 31 kPa while the adults survived and grew. The
wet-shoulder slope comes from the flooding EC~10/50/90~ of @Bicho2025, and the wet EC~50~ places the peak at the
wettest treatment of @Wang2022.

**Departure from the Formal Model.** Eq. 15 of the Formal Model is a three-phase function that peaks at saturation,
where flooding in fact halves reproduction, reaches zero at 0.096 MPa, although half of the maximum is still observed
at 0.229 MPa, and goes negative just below its cutoff. The replacement is positive everywhere and declines on both
sides. Because it never reaches exactly zero, drought quiescence is marked by the adult development cutoff (0.56 MPa,
Section 4.3), well past the end of egg laying.

### 4.5 Mortality

**Purpose.** The daily losses of each stage.

**Implementation.** `Collembola::doMortality()` sums, per stage, up to five rates and applies the sum as one fraction
of every cohort of the stage:

- *temperature*, cached by `updateMortalityRates()`: log-logistic for eggs and adults, quadratic below 20 °C and
  log-logistic above for juveniles (Formal Model Table 3), clamped to [0, 0.99];
- *soil water* of the cell, with the drought refuge (below);
- *predation*, a constant per stage: eggs 0.00026, juveniles 0.0071 and adults 0.0151 d⁻¹;
- *competition*, for juveniles and adults only (`calCellRelatedMortalityWeight()`):

$$K = K_{\max}\,A, \qquad m_{\mathrm{comp}} = \min\left\{1,\; s\,\max\left(0,\; \frac{N}{K} - 1\right)\right\},$$

  where N is the density of juveniles and adults in the cell (m⁻²), A its food availability (Section 4.6),
  K~max~ = 17 494 m⁻² (`COLLEMBOLA_COMPETITION_CAPACITY`) and s = 0.429 (`COLLEMBOLA_COMPETITION_STRENGTH`); a cell
  with no food (K = 0) receives the full strength s;
- *insecticide*, on the day an insecticide or biocide spray reaches a field cell, a fraction
  `COLLEMBOLA_INSECTICIDE_MORTALITY` of the juveniles and adults (default 0, off; for sensitivity runs).

The summed rate of juveniles and adults is capped at 0.95 (`SUBPOPU_MAX_MORTALITY_RATE`) in soil-habitat cells; the egg
rate is not capped. A stage with fewer than one animal in the cell (`SUBPOPU_MIN_CELL_POPULATION`, 0.01 m⁻²) is
removed before its mortality is applied, except adults that arrived by dispersal since the last mortality step, so
that a few arrivals can found a population in an empty cell.

*Soil-water mortality.* Eggs and adults follow log-logistic curves in ψ,
m(ψ) = c + (1 − c) / [1 + e^(b (ln ψ − ln e))]: for adults c = 0.00016, b = −1.62 and LD~50~ e = 16.07 MPa (Formal
Model Table 4); for eggs c = 0, b = −3.11 and e = 1.68 MPa (refitted, below). Juveniles suffer no drought mortality
up to 0.0147 MPa and take the adult curve beyond it (`COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE` 1).

*Drought refuge.* All animals of a cell read the same 0–7 cm potential, whereas real springtails sit at different
depths and in microsites that dry at different rates. A fraction r = 0.141 (`COLLEMBOLA_DROUGHT_REFUGE_FRACTION`) of
each stage takes the drought response at a potential capped at ψ~cap~ = 0.1 MPa (`COLLEMBOLA_DROUGHT_REFUGE_CAP`):

$$m_{d,i}(\psi) = (1 - r)\, f_i(\psi) + r\, f_i\left(\min(\psi,\ \psi_{\mathrm{cap}})\right),$$

where f~i~ is the drought curve of stage i. The responses are mixed rather than the potentials, because the mean
response to a nonlinear curve differs from the response to the mean potential [@Ruel1999; @Melbourne2006]. Egg laying
and predation use the bulk potential. With r = 0 the refuge is off.

**Basis.** *Egg curve:* the Formal Model's egg drought curve is a step at 1.34 MPa (slope −51.3) on a floor of
0.044 d⁻¹. In its source [@Holmstrup2019] seven-day hatching declines gradually from 0.27 MPa, and the floor is the
handling loss of the controls (63 % hatching), whereas undisturbed eggs hatch at 95–99 % [@Snider1973; @Hutson1978].
The implementation uses the drought part refitted to those data, without the floor. *Juvenile curve:* there is no
juvenile dose–response curve. The Formal Model borrows the egg curve outside the observed safe range
(0.00262–0.0147 MPa), but every comparison of life stages places juveniles with adults: juvenile and adult cuticles
are equally permeable [@Kaersgaard2004], newly hatched juveniles are as drought tolerant as adults [@Hilligsoe2003],
and eggs, not adults, fail at 1.5 MPa [@Holmstrup2019]. *Refuge:* arable springtails are spread through the upper
horizons [@vandeBund1970; @Petersen2000], and under rain exclusion their share in the top 5 cm fell in organic but not
in conventional plots [@Meyer2021]. The cap is a moderate potential, about where juvenile and adult activity stops
[@Wang2022], because deep layers under cereals also dry in long dry spells [@Gregory1978]. *Predation:* a
pseudoscorpion offered every stage of *F. candida* ate no eggs [@Johnson1980]; juvenile and adult rates lie within
the range measured in microcosms [@Santonja2018]. *Competition:* the Formal Model has no density regulation and lists
it as an extension. Eggs are exempt because they do not feed. Temperate arable, grassland and woodland sites hold
about 15 000–25 000 springtails m⁻² [@Potapov2023], and laboratory populations stopped growing at
23 000–54 000 m⁻² [@Noel2006]. The predation rates, K~max~, s and r are calibrated [@DuanP1].

**Key methods.** `Collembola::doMortality()`, `Collembola::calCellRelatedMortalityWeight()`,
`Collembola::supplyCarryingCapacity()`, `updateMortalityRates()`, `calculate_daily_*_mortality_temperature()`,
`calculate_daily_*_mortality_soil_water()`, `calculate_log_logistic_mortality()`.

**Implementation notes.**
- The adult temperature curve has a negative lower asymptote (c = −0.000747); the clamp to [0, 0.99] sets adult
  temperature mortality to zero below about 30 °C, and adult lifespan comes from the senescence clock (Section 4.3).
- The combined helpers `calculate_daily_*_mortality()` are not used in the daily loop; the cell sums the components
  itself.
- Background egg loss comes from the floor of the egg temperature curve, 0.0131 d⁻¹.

### 4.6 Food availability

**Purpose.** A daily food availability A for each cell, which scales juvenile development, sets the carrying capacity
and enters the food score of the dispersal trigger.

**Implementation.** `Collembola::BeginStep()` sets A from the habitat (`calculate_habitat_availability()`) and, on
fields, the farm-management modifier M(t) (`calculate_field_availability()`), with a cereal food factor c under grain
cereals:

$$A = \begin{cases} a_h & \text{non-field habitat } h,\\ a_F\, M(t) & \text{arable field, other crops},\\
\min\left\{c\, a_F\, M(t),\ \max[a_F\, M(t),\ a_W]\right\} & \text{arable field under a grain cereal}, \end{cases}$$

$$M(t) = \min\left\{1.6,\ D(t) + b_{\mathrm{root}}\, G(t) + R(t)\right\}.$$

*Habitat levels* (`COLLEMBOLA_FOOD_AVAILABILITY_*`): a~W~ = 1.0 for woodland (deciduous, coniferous, mixed, young and
swamp forest, farm forest), copses, woodland margins, riverside trees, hedges, hedge banks and scrub; a~G~ = 0.95 for
permanent pasture of all kinds, natural grassland, permanent set-aside, field boundaries, beetle banks, flower strips,
unsprayed margins, buffer zones, mown grass strips, farm feeding grounds, game-cover strips, green fallow, heath, marsh
and riverside plants; a~F~ = 0.5 for arable fields; a~V~ = 0.4 for road verges and slopes, tracks, amenity grass,
unclassified grass, gardens, parks, urban green, churchyards and wasteland;
0 for every other element type, including sealed surfaces, water and permanent crops (orchards, energy crops,
Christmas trees, nurseries).

*Cultivation term D.* On the day of a ploughing (autumn, spring, winter, summer, stubble and deep ploughing and the
heavy cultivator aggregate) D drops to D~min~ = 0.114 (`COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION`) and the root-food
term restarts from zero. On a shallow cultivation (stubble cultivator, harrows, preseeding cultivator, bed forming,
hilling up) D drops to 0.7, but only if this leaves less food than the field has at the time. D then recovers linearly
to 1 over T~rec~ = 69 days (`COLLEMBOLA_FOOD_CULTIVATION_RECOVERY_DAYS`). Row cultivation and tine weeding are not
counted.

*Root term G.* G follows the crop's green biomass relative to 800 g m⁻² (capped at 1) with a first-order lag of 30
days (rate 1/30 per day) and is weighted by b~root~ = 0.587 (`COLLEMBOLA_FOOD_ROOT_BONUS`). After a cut, mowing,
swathing, topping or a grazing day on a crop that is not a grain cereal, G is held for 30 days instead of following
the fall in green biomass, because cutting and grazing remove shoots but leave the roots alive.

*Residue term R.* After a harvest or straw chopping R stays at 0 for 21 days, then jumps to 0.15 and declines linearly
to 0 over 90 days.

*Cereal factor.* Under a grain cereal (wheat, barley, rye, oats and cereal–legume mixtures, including undersown and
whole-crop forms, as classified by `Landscape::SupplyIsCereal2()`; not oilseed rape, maize or sorghum) A is
multiplied by c = 2.27 (`COLLEMBOLA_FOOD_CEREAL_FACTOR`) and capped at the woodland level a~W~, unless it was already
above it. A cereal field reaches the cap once M ≥ 1/(c a~F~) = 0.88.

The farm events are read from `Landscape::SupplyLastTreatment()`, which reports only the current day's events; the
cell therefore keeps its own counters of days since cultivation and since harvest
(`Collembola::updateManagementCounters()`).

*Food score.* The cell also stores the food score, A times step responses to temperature and soil water (Formal Model
Eqs. 11–12; `calculate_food_score()`): 0.2 below 5 °C or above 30 °C, 0.6 from 5 to 20 °C and 1.0 from 20 to 30 °C;
0.2 at ψ ≥ 0.72 MPa, 0.6 from 0.005 to 0.72 MPa and 1.0 below 0.005 MPa. It is used only by the food-shortage
dispersal trigger (Section 4.7).

**Basis.** Springtails are detritivores and microbivores, so their food follows the standing stock of litter,
decomposing organic matter and fungi, which is larger under woodland and permanent grassland than on disturbed arable
land. Springtail numbers fell from more than 100 000 to about 31 000 m⁻² a week after ploughing [@Petersen2002] but
recover within the season [@Petersen2000; @Dittmer2000]. Roots, not shoot residues, feed the arable soil food web
[@Albers2006; @Scheunemann2015; @Shahbaz2020], and adding residues often does not raise springtail numbers
[@Coulibaly2017]. Without a cereal factor the root term gives maize, green until autumn, more food than a cereal
harvested in mid-summer, whereas Danish spring barley held 32 900–58 500 springtails m⁻² [@Petersen2003] and wheat
fields held more springtails than maize fields in a within-study comparison [@Gergocs2022]. The cap at the woodland
level keeps A within the range over which the laboratory development curves were fitted. The grassland level, at the
top of its stated range, keeps grassland above arable fields, as unpaired surveys find [@Mittmannsgruber2025;
@Joimel2021]. D~min~, T~rec~, b~root~ and c are calibrated [@DuanP1]; the habitat levels are fixed contrasts,
because they cannot be separated from K~max~.

**Key methods.** `Collembola::BeginStep()`, `Collembola::updateManagementCounters()`,
`calculate_habitat_availability()`, `calculate_field_availability()`, `calculate_disturbance()`,
`calculate_root_food_target()`, `calculate_food_score()`.

**Departure from the Formal Model.** The Formal Model assumes that food is always present (A = 1) and weights food
types (its Eq. 13). The implementation links food to habitat, crop and management, and does not model food types. The
habitat levels also decide which cells are soil habitat: every element type with A > 0 is populated at the start and
can receive dispersers.

### 4.7 Adult dispersal

**Purpose.** Let adults leave crowded or food-poor cells and refill cells that have lost their animals.

**Implementation.** Dispersal runs in two phases, so that no cell writes into another during the parallel cell loop.

- *Phase 1, emigration* (`Collembola::doMovement()`, in each cell's `Step()`). A cell is triggered when the density of
  its juveniles and adults exceeds 0.8 K (`COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION`) or its food score is below 0.008
  (`COLLEMBOLA_FOOD_SCORE_DISPERSAL_THRESHOLD`). It counts its suitable neighbours n (of the eight, those of
  suitability above 0) and moves the fraction f = 0.001 (`COLLEMBOLA_ADULT_DISPERSAL_FRACTION`) of every adult cohort
  into its own outbox, keeping each cohort's development progress. Only adults disperse.
- *Phase 2, delivery* (`Collembola_Population_Manager::deliverDispersers()`, first in `DoLast()`). Every suitable cell
  adds 1/n of each neighbour's outbox to its adults (`Collembola::receiveDispersersFrom()`), visiting the neighbours in
  the same fixed order. A cell that received animals then merges its adult cohorts whose progress differs by no more
  than 0.01 of the stage (`COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE`; population-weighted progress;
  `Collembola::mergeAdultCohorts()`), so it holds at most about 101 adult cohorts. All outboxes are then emptied.
- *Suitability* (`Collembola::calSuitability()`, overriding the framework's host-plant rule for aphids): 1 for soil
  habitat (A > 0 by habitat), 0 otherwise. Only suitable cells receive dispersers.
- *Dispersal log* (`COLLEMBOLA_DISPERSAL_LOG_FILE`, default `CollembolaDispersal.txt`; an empty string switches it
  off): per day the number of cells triggered by crowding, by food shortage or by both, the adults moved, and the
  field density by distance from the nearest non-field soil habitat.

**Basis.** Each 10 m cell is well mixed, so an animal that leaves moves on average one cell length, and a daily
fraction f spreads the population with an effective diffusion coefficient D = f × 1.5 L² / 4 = 37.5 f m² d⁻¹ (L = 10 m).
Measured spread of springtails is 0.5–8 cm² d⁻¹ in soil [@Bengtsson1994; @Bengtsson2002] and about 400 cm² d⁻¹ on
surfaces [@Nilsson2004; @Johnson1983], which corresponds to f = 10⁻⁶–2 × 10⁻⁵ in soil and about 10⁻³ at the surface.
The default takes the upper value; f is not calibrated.

**Behaviour.** In the documented build almost all emigration is triggered by crowding. The food trigger can fire only in
recently ploughed fields whose surface soil is dry (ψ ≥ 0.72 MPa) and below 20 °C. Over 30 years on DK_ID300 it was
involved on 5.2 % of days and in 0.08 % of triggered cell-days (`evidence/dispersal_triggers.txt`). Adults leaving equal adults arriving every
day, and no animal arrives in a non-habitat cell.

**Departures from the Formal Model.** The Formal Model triggers crowding dispersal at a fixed 10⁵ m⁻², which
competition mortality makes unreachable, and moves animals at random into the eight neighbouring cells without giving
a fraction. The implementation triggers relative to the cell's own carrying capacity, splits the emigrants equally
among the suitable neighbours and sets the fraction from measured spread.

### 4.8 Outputs

`SubPopulation_Population_Manager::subpopuBaseOutputProbe()` writes one line per day to the file named by
`SUBPOPU_BASE_OUTPUT_FILENAME` (`CollembolaPopu.txt` in the companion paper): the day since the population started,
the landscape totals of eggs, juveniles and adults, the same totals on field cells, the day length and the
temperature. The dispersal log is described in Section 4.7. Optional diagnostics are the daily soil-water fluxes
(`SOIL_WATER_DAILY_OUTPUT_FILE`), the daily soil water by element type (`SOIL_WATER_TYPE_OUTPUT_FILE`), maps of mean
soil water (`SOIL_WATER_MEAN_MAP_FILE`) and the normal-density table for the predator food link of the sewage-sludge
study (`COLLEMBOLA_NREF_OUTPUT_FILE`). Appendix E gives the formats.

## 5. Discussion

### 5.1 Implementation approach

A cohort model on a fine grid was the only way to cover a landscape at springtail densities. It keeps the laboratory
functions of the Formal Model intact as rate functions, one per process and stage, so each can be checked against its
source and replaced on its own; the egg drought curve, the juvenile drought curve and the moisture response of egg
laying were replaced in exactly this way. Making every process a deterministic fraction of a cohort means that runs
differ only through the landscape, and that two parameter sets can be compared on the same farm-event sequence. The
cost is that individual variation and demographic stochasticity are absent, and that small numbers are handled by a
removal threshold of one animal per cell rather than by chance.

The soil-water balance is the largest addition to the Formal Model. It was written because the model's strongest
responses, egg survival, egg laying and adult quiescence, change over a few kPa to a few MPa, a range that the surface
layer crosses within days and that differs between neighbouring fields with different crops, soils and cultivation.
A reanalysis grid cell of about 9 km cannot supply this. The balance is deliberately simple, two stores per 10 m cell
and the FAO-56 schemes for crop evapotranspiration and soil evaporation, so that it runs every day on 10⁶ cells and
depends on inputs available for every Danish landscape: soil class, slope, weather and the vegetation already
simulated by ALMaSS.

### 5.2 Computational performance

A 30-year run on DK_ID300 (10 × 10 km, about 10⁶ Collembola cells) took 2 h 44 min on 16 cores of a
GenomeDK node (AMD, 192 cores), with a peak memory of 23.6 GiB (`evidence/performance.txt`). The soil-water update, the cell loop, the delivery
of dispersers and development are parallel with OpenMP. Three implementation choices keep the cost down. The soil
water potential is computed once per cell and day, when the cell asks for it, rather than for the whole raster or at
every use. Adult cohorts are merged after arrivals by merging the already sorted runs of residents and arrivals,
rather than by a full sort. The spare capacity of the cohort vectors is released after merging, which matters with 10⁶
cells.

### 5.3 Software engineering

**Configuration.** Every parameter is a configuration key declared in the source with its default (Appendix A). A key
in the run configuration overrides the default, and the last occurrence of a key wins. The run configuration of the
companion paper sets every Collembola, sub-population and soil-water key to its code default (76 keys checked);
only the output file name differs.

**Test switches.** The companion paper's test runs (a ceiling on the cereal factor, a cereal-food multiplier, a one-off
local depletion and its log) are configuration keys that are off by default and change nothing when off: no extra
arithmetic on the population and no random numbers (Appendix A, group A14).

**Regression.** Changes to the model are checked against the daily output of the previous build on the calibration
sites and on a landscape, at 1 and at 16 threads, before they are merged. The documented build was compared in this way
with the build used for the companion paper's runs (`evidence/regression_13a3522af.txt`). In the Collembola, sub-population and soil-water code, the
public source documented here differs from that build only in comments and log output (`evidence/public_source_check.txt`).

**Optional module.** A sewage-sludge exposure module is compiled only with `-D__SEWAGE_SLUDGE`; it is not part of the
documented build and is documented with the study that uses it.

### 5.4 Comparison with alternative approaches

An individual-based model would give individual variation, demographic stochasticity and explicit movement, but at
springtail densities it would have to represent a sample of super-individuals, which reintroduces the averaging that
the cohort model makes explicit. Coarser cells would run faster but would mix fields and margins and lose the
field-to-field differences in soil water and management that the model is meant to resolve; 10 m matches the soil-water
raster. Representing the vertical distribution of animals explicitly would need a multi-layer soil-water and
soil-temperature model and data on vertical movement that are not available; the implicit refuge is a one-parameter
substitute whose value is calibrated. Density regulation through food-linked competition, rather than a fixed carrying
capacity per habitat, lets capacity follow the farm calendar without a new parameter for every habitat and crop.

### 5.5 Limitations recorded by this documentation

- Dispersal is a nearest-neighbour exchange between well-mixed 10 m cells. Its fraction is set from measured spread,
  but soil and surface values differ by two to three orders of magnitude. Movement does not depend on age, season or
  soil moisture.
- Permanent crops (orchards, energy crops, Christmas trees, nurseries) have no food and hold no animals.
- Temperature is the same in every cell; the soil buffers temperature differently under different crops and soils.
- The food score's responses are the coarse steps of the Formal Model.
- Background egg loss from the floor of the temperature curve (0.0131 d⁻¹) exceeds the natural loss implied by
  95–99 % hatching.
- The root store is an effective storage depth, not a measured rooting depth, and the soil-water balance has no
  capillary rise, frost or snow.

## Data availability

**Source code.** The model is part of ALMaSS, distributed under the BSD 3-Clause licence. The documented code is commit
`01d367652` of the public ALMaSS 1.0 source, https://github.com/TheALMaSS/ALMaSS_pub (file `src/SOURCE_COMMIT.txt` of this release).

**Online documentation.** The Doxygen HTML documentation of this release is at https://thealmass.github.io/collembola-midox/, built from the repository
https://github.com/TheALMaSS/collembola-midox.

**Archived version.** The annotated source, the Doxygen configuration and HTML, this paper, Appendices A–F and the
verification scripts are archived at Zenodo, ⟨CHECK: Zenodo DOI⟩.

**Inputs.** The landscape, weather and farm inputs used in the companion paper are described there and in Appendix D.

## Acknowledgements

⟨CHECK: acknowledgements and funding⟩. Computation was carried out on GenomeDK (Aarhus University) and UCloud.

## References

::: {#refs}
:::

## Appendices

- **Appendix A.** Source-verified parameter table (`supplement/Collembola_MIDox_Appendix_A.md`), generated from the
  source by `tools/make_parameter_appendix.py`.
- **Appendix B.** Software dependencies (`supplement/Collembola_MIDox_Appendix_B.md`).
- **Appendix C.** Compilation instructions (`supplement/Collembola_MIDox_Appendix_C.md`).
- **Appendix D.** Input files (`supplement/Collembola_MIDox_Appendix_D.md`).
- **Appendix E.** Output files (`supplement/Collembola_MIDox_Appendix_E.md`).
- **Appendix F.** Departures of the implementation from the Formal Model (`supplement/Collembola_MIDox_Appendix_F.md`).
