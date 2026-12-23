// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2003-2026, Aarhus University. See LICENSE for the full licence text.
#include <string>
#include <cstring>
#include <iostream>
#include <fstream>
#include <vector>
#include "math.h"
#include "../BatchALMaSS/ALMaSS_Setup.h"
#include "../ALMaSSDefines.h"
#include "../Landscape/ls.h"
#include "../BatchALMaSS/PopulationManager.h"
#include "../SubPopulation/SubPopulation.h"
#include "../SubPopulation/SubPopulation_Population_Manager.h"
#include "../Collembola/Collembola.h"
#include "../Collembola/Collembola_Population_Manager.h"
#include "../Collembola/CollembolaPreyLink.h"

/** \file Collembola_Population_Manager.cpp
\brief <B>Configuration parameters, laboratory functions, food model and development of the Collembola model.</B>

Every configuration key of the model is declared here with its default; a key set in the run configuration
overrides the default, and the last occurrence of a key in the configuration wins. The defaults are the
calibrated values of the companion testing and calibration paper (Duan et al., in preparation). Formal Model = Xie et
al. (2026), Agricultural and Environmental Modelling 8: e184962. The departures from the Formal Model are listed in the
MIDox documentation of this model (Appendix F).
*/

extern Landscape* g_landscape_ptr;
extern FarmManager* g_farmmanager;

/***************************** Parameters for subpopulation settings  *****************************/
/** \brief Width (m) of a Collembola grid cell. With the default 10 x 10 m a cell is 100 m2; densities per m2 divide the cell totals by this area. */
CfgInt cfg_CollembolaGridWidth("COLLEMBOLA_GRID_WIDTH", CFG_CUSTOM, 10);
/** \brief How full a cell must be, as a fraction of the carrying capacity its food supports, before
    adults start to leave.

    The formal model uses a fixed 1e5 adults per m2, but that assumed a population with nothing to
    bound it. Competition mortality holds the whole population near the capacity
    (COLLEMBOLA_COMPETITION_CAPACITY at full food), so a fixed threshold at 1e5 could never be reached and crowding-driven dispersal would
    never fire. Measuring crowding against the cell's own capacity keeps the trigger alive and makes
    it habitat-aware: a ploughed field crowds at a far lower density than woodland. Both this and the
    starvation mortality read the same food model. */
CfgFloat cfg_CollembolaDispersalCapacityFraction("COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION", CFG_CUSTOM, 0.8);
/** \brief The food score threshold below which dispersal is triggered. */
CfgFloat cfg_CollembolaFoodScoreDispersalThreshold("COLLEMBOLA_FOOD_SCORE_DISPERSAL_THRESHOLD", CFG_CUSTOM, 0.008);
/** \brief Largest difference in development progress (fraction of the adult stage) at which adult cohorts of a
    cell that received dispersers are merged (population-weighted progress). Bounds the number of adult cohorts at
    about 1/tolerance + 1 once dispersal runs; 0.01 is about a day of adult development at typical rates. Numerical
    setting, not biology. */
CfgFloat cfg_CollembolaDispersalMergeTolerance("COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE", CFG_CUSTOM, 0.01);
/** \brief Daily dispersal log: per day the number of cells whose dispersal was triggered by crowding, by food shortage
    or by both, the adults that moved, and the field density of juveniles + adults by distance to the nearest
    non-field soil habitat (1, 2, 3-5, 6-10, >10 cells). Default "CollembolaDispersal.txt"; an empty string switches
    the log off. */
CfgStr cfg_CollembolaDispersalLogFile("COLLEMBOLA_DISPERSAL_LOG_FILE", CFG_CUSTOM, "CollembolaDispersal.txt");

// ---- Test settings for the sensitivity analyses of the calibration paper. All off by default; when off they change
// ---- nothing (no extra random numbers, no extra arithmetic on the population).
/** \brief Test only (cereal-food bracket): multiplier on the food availability of field cells whose current
    crop is a grain cereal or cereal mixture (Landscape::ClassificationVegCereal() without winter rape). The result is
    capped at the woodland level (the fitted maximum of the laboratory curves) unless the cell was already above it.
    1 = off. */
CfgFloat cfg_CollembolaTestCerealFoodMult("COLLEMBOLA_TEST_CEREAL_FOOD_MULT", CFG_CUSTOM, 1.0);
/** \brief Food availability multiplier for field cells under a grain cereal or cereal mixture
    (Landscape::ClassificationVegCereal() without winter rape), capped at the woodland food level unless the cell was
    already above it. Calibrated (prior 1-2.5) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). Evidence: Danish spring barley held 32 900-58 500 m-2 (Petersen et
    al. 2003, Soil Tillage Res. 72:139), about 3-5 times the maize density at Askov (ECOGEN), and field comparisons find
    springtails as abundant or more abundant under cereals than under maize (Gergocs et al. 2022; Scheunemann et al. 2015,
    Soil Biol. Biochem. 81:81 and Oecologia 179:1135) and under root crops (Kanal 2004; Akkerhuis et al. 1988), whereas the
    model with factor 1 gave maize 4-18 times the cereal density. The effective multiplier is this factor times
    COLLEMBOLA_TEST_CEREAL_FOOD_MULT. 1 = no cereal factor. */
CfgFloat cfg_CollembolaFoodCerealFactor("COLLEMBOLA_FOOD_CEREAL_FACTOR", CFG_CUSTOM, 2.2732732, 0.0, 100.0);
/** \brief Test only (sensitivity): food ceiling for the cereal food factor. Below 0 (default) the ceiling is the
    woodland food level. A value of 0 or more replaces it, e.g. the grassland level, so that cereal fields cannot get
    more food than permanent grassland. A cell already above the ceiling keeps its value. */
CfgFloat cfg_CollembolaFoodCerealCeiling("COLLEMBOLA_FOOD_CEREAL_CEILING", CFG_CUSTOM, -1.0);
/** \brief Test only (recovery after local loss): simulation year (Landscape::SupplyYearNumber(), 0 = the first,
    hidden year) of a one-off removal of animals from the field cells inside the test rectangle. -1 = no removal. */
CfgInt   cfg_CollembolaTestDepletionYear("COLLEMBOLA_TEST_DEPLETION_YEAR", CFG_CUSTOM, -1);
/** \brief Test only: day in year (Landscape::SupplyDayInYear(), 0-based) of the removal. */
CfgInt   cfg_CollembolaTestDepletionDay("COLLEMBOLA_TEST_DEPLETION_DAY", CFG_CUSTOM, 95);
/** \brief Test only: fraction of all stages removed from each field cell in the rectangle. */
CfgFloat cfg_CollembolaTestDepletionFraction("COLLEMBOLA_TEST_DEPLETION_FRACTION", CFG_CUSTOM, 0.99);
/** \brief Test only: rectangle in landscape coordinates (m), [X0, X1) x [Y0, Y1), cell centres. X1 <= X0 = none. */
CfgInt   cfg_CollembolaTestRectX0("COLLEMBOLA_TEST_RECT_X0", CFG_CUSTOM, 0);
CfgInt   cfg_CollembolaTestRectX1("COLLEMBOLA_TEST_RECT_X1", CFG_CUSTOM, 0);
CfgInt   cfg_CollembolaTestRectY0("COLLEMBOLA_TEST_RECT_Y0", CFG_CUSTOM, 0);
CfgInt   cfg_CollembolaTestRectY1("COLLEMBOLA_TEST_RECT_Y1", CFG_CUSTOM, 0);
/** \brief Test only: daily log of juvenile + adult density (per m2) in the field and in the other soil-habitat cells of
    the rectangle, written at the end of the day (after development, like CollembolaPopu.txt) when this is set and the
    rectangle is not empty; also in runs without removal, which serve as paired controls. */
CfgStr   cfg_CollembolaTestRectLogFile("COLLEMBOLA_TEST_RECT_LOG_FILE", CFG_CUSTOM, "");
/** \brief Temperature driver of development, reproduction, mortality and the food score. true (default): daily
    mean soil temperature of the top 7 cm (the weather file's soiltemp column, ERA5-Land soil layer 1), the input the
    Formal Model specifies (Xie et al. 2026); false: daily mean air temperature. */
CfgBool cfg_CollembolaSoilTemperature("COLLEMBOLA_SOIL_TEMPERATURE", CFG_CUSTOM, true);
/** \brief Fraction of the adults of a triggered cell that leave per day, split equally among its suitable neighbours.

    Each cell is well mixed, so an animal that leaves moves
    on average one cell length (10 m) and the grid spreads the population with a diffusion coefficient
    D = fraction x 1.5 L^2 / 4 = fraction x 37.5 m2 per day; the fraction is matched to D on that basis.
    Soil-dwelling springtails move centimetres a day, D = 0.5-8 cm2/day in soil (Bengtsson et al. 1994, J. Anim.
    Ecol. 63:513; 2002, Theor. Popul. Biol. 61:97), i.e. 1e-6 to 2e-5 per day, and crowding or poor food raises
    movement two to four times. Laboratory surfaces and surface-active species reach D ~400 cm2/day (Nilsson &
    Bengtsson 2004), i.e. 0.001 per day; that upper value is the default. Prior 1e-5 to 0.004, log-uniform. The
    share of animals crossing a cell edge (0.2-1 % per day) is not the right match, because those animals are within
    a few centimetres of the edge, whereas the model moves them 10 m. */
CfgFloat cfg_CollembolaAdultDispersalFraction("COLLEMBOLA_ADULT_DISPERSAL_FRACTION", CFG_CUSTOM, 0.001);
/** \brief Height (m) of a Collembola grid cell. */
CfgInt cfg_CollembolaGridHeight("COLLEMBOLA_GRID_HEIGHT", CFG_CUSTOM, 10);
/** \brief Number of life stages (egg, juvenile, adult). Structural; must stay 3. */
CfgInt cfg_CollembolaLifeStageNum("COLLEMBOLA_LIFE_STAGE_NUM", CFG_CUSTOM, 3);

/***************************** Development related parameters  *****************************/
/** \brief The maximum development rate of the Collembola eggs based on temperature.*/
CfgFloat cfg_CollembolaEggMaxDevelopmentRate("COLLEMBOLA_EGG_MAX_DEVELOPMENT_RATE", CFG_CUSTOM, 0.127);
/** \brief The minimum development temperature for the Collembola eggs */
CfgFloat cfg_CollembolaEggMinDevelopmentTemperature("COLLEMBOLA_EGG_MIN_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, -5.15);
/** \brief The maximum development temperature for the Collembola eggs */
CfgFloat cfg_CollembolaEggMaxDevelopmentTemperature("COLLEMBOLA_EGG_MAX_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 28.0);
/** \brief The optimum development temperature for the Collembola eggs */
CfgFloat cfg_CollembolaEggOptimumDevelopmentTemperature("COLLEMBOLA_EGG_OPTIMUM_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 26.8);
/** \brief The maximum development rate of the Collembola juveniles based on temperature.*/
CfgFloat cfg_CollembolaJuvenileMaxDevelopmentRate("COLLEMBOLA_JUVENILE_MAX_DEVELOPMENT_RATE", CFG_CUSTOM, 0.0561);
/** \brief The minimum development temperature for the Collembola juveniles */
CfgFloat cfg_CollembolaJuvenileMinDevelopmentTemperature("COLLEMBOLA_JUVENILE_MIN_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, -5.53);
/** \brief The maximum development temperature for the Collembola juveniles */
CfgFloat cfg_CollembolaJuvenileMaxDevelopmentTemperature("COLLEMBOLA_JUVENILE_MAX_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 30.0);
/** \brief The optimum development temperature for the Collembola juveniles */
CfgFloat cfg_CollembolaJuvenileOptimumDevelopmentTemperature("COLLEMBOLA_JUVENILE_OPTIMUM_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 21.7);
/** \brief The maximum development rate of the Collembola adults based on temperature.*/
CfgFloat cfg_CollembolaAdultMaxDevelopmentRate("COLLEMBOLA_ADULT_MAX_DEVELOPMENT_RATE", CFG_CUSTOM, 0.0109);
/** \brief The minimum development temperature for the Collembola adults */
CfgFloat cfg_CollembolaAdultMinDevelopmentTemperature("COLLEMBOLA_ADULT_MIN_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, -0.661);
/** \brief The maximum development temperature for the Collembola adults */
CfgFloat cfg_CollembolaAdultMaxDevelopmentTemperature("COLLEMBOLA_ADULT_MAX_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 30.0);
/** \brief The optimum development temperature for the Collembola adults */
CfgFloat cfg_CollembolaAdultOptimumDevelopmentTemperature("COLLEMBOLA_ADULT_OPTIMUM_DEVELOPMENT_TEMPERATURE", CFG_CUSTOM, 30.0);

/** \brief The optimum development rate for the Collembola eggs based on soil water potential. */
CfgFloat cfg_CollembolaEggOptimumDevelopmentRateSoilWater("COLLEMBOLA_EGG_OPTIMUM_DEVELOPMENT_RATE_SOIL_WATER", CFG_CUSTOM, 0.084);
/** \brief The optimum soil water potential value for the Collembola eggs. */
CfgFloat cfg_CollembolaEggOptimumSoilWaterPotential("COLLEMBOLA_EGG_OPTIMUM_SOIL_WATER_POTENTIAL", CFG_CUSTOM, 0.11);
/** \brief The maximum soil water potential value for the Collembola eggs. */
CfgFloat cfg_CollembolaEggMaxSoilWaterPotential("COLLEMBOLA_EGG_MAX_SOIL_WATER_POTENTIAL", CFG_CUSTOM, 1.88);
/** \brief The slope for calculating the development rate based on soil water potential value for the Collembola eggs. */
CfgFloat cfg_CollembolaEggDevelopmentSlopeSoilWater("COLLEMBOLA_EGG_DEVELOPMENT_SLOPE_SOIL_WATER", CFG_CUSTOM, -0.0153);
/** \brief The intercept for calculating the development rate based on soil water potential value for the Collembola eggs. */
CfgFloat cfg_CollembolaEggDevelopmentInterceptSoilWater("COLLEMBOLA_EGG_DEVELOPMENT_INTERCEPT_SOIL_WATER", CFG_CUSTOM, 0.0873);

/** \brief The optimum development rate for the Collembola juveniles based on soil water potential. */
CfgFloat cfg_CollembolaJuvenileOptimumDevelopmentRateSoilWater("COLLEMBOLA_JUVENILE_OPTIMUM_DEVELOPMENT_RATE_SOIL_WATER", CFG_CUSTOM, 0.052);
/** \brief The optimum soil water potential value for the Collembola juveniles. */
CfgFloat cfg_CollembolaJuvenileOptimumSoilWaterPotential("COLLEMBOLA_JUVENILE_OPTIMUM_SOIL_WATER_POTENTIAL", CFG_CUSTOM, 0.00262);
/** \brief The maximum soil water potential value for the Collembola juveniles. */
CfgFloat cfg_CollembolaJuvenileMaxSoilWaterPotential("COLLEMBOLA_JUVENILE_MAX_SOIL_WATER_POTENTIAL", CFG_CUSTOM, 0.096);
/** \brief The slope for calculating the development rate based on soil water potential value for the Collembola juveniles. */
CfgFloat cfg_CollembolaJuvenileDevelopmentSlopeSoilWater("COLLEMBOLA_JUVENILE_DEVELOPMENT_SLOPE_SOIL_WATER", CFG_CUSTOM, -0.427);
/** \brief The intercept for calculating the development rate based on soil water potential value for the Collembola juveniles. */
CfgFloat cfg_CollembolaJuvenileDevelopmentInterceptSoilWater("COLLEMBOLA_JUVENILE_DEVELOPMENT_INTERCEPT_SOIL_WATER", CFG_CUSTOM, 0.0531);

/** \brief Food score responses to temperature and soil water (Formal Model Eqs. 11-12), as three-level steps:
    temperature below MIN or above MAX gives MIN_SCORE, MIN to OPTIMUM gives MIDDLE_SCORE, OPTIMUM to MAX gives
    MAX_SCORE; soil water potential (MPa) of MAX_SOIL_MOISTURE or drier gives MIN_SCORE, MIN to MAX gives
    MIDDLE_SCORE, wetter than MIN gives MAX_SCORE. The food score only drives the food-shortage dispersal
    trigger (see calculate_food_score()). */
CfgFloat cfg_CollembolaFoodTemperatureResponseMinTemperature("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_MIN_TEMPERATURE", CFG_CUSTOM, 5.0);
CfgFloat cfg_CollembolaFoodTemperatureResponseMaxTemperature("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_MAX_TEMPERATURE", CFG_CUSTOM, 30.0);
CfgFloat cfg_CollembolaFoodTemperatureResponseOptimumTemperature("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_OPTIMUM_TEMPERATURE", CFG_CUSTOM, 20.0);
CfgFloat cfg_CollembolaFoodTemperatureResponseMinScore("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_MIN_SCORE", CFG_CUSTOM, 0.2);
CfgFloat cfg_CollembolaFoodTemperatureResponseMaxScore("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_MAX_SCORE", CFG_CUSTOM, 1.0);
CfgFloat cfg_CollembolaFoodTemperatureResponseMiddleScore("COLLEMBOLA_FOOD_TEMPERATURE_RESPONSE_MIDDLE_SCORE", CFG_CUSTOM, 0.6);
CfgFloat cfg_CollembolaFoodSoilMoistureResponseMinSoilMoisture("COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_MIN_SOIL_MOISTURE", CFG_CUSTOM, 0.005);
CfgFloat cfg_CollembolaFoodSoilMoistureResponseMaxSoilMoisture("COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_MAX_SOIL_MOISTURE", CFG_CUSTOM, 0.72);
CfgFloat cfg_CollembolaFoodSoilMoistureResponseMaxScore("COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_MAX_SCORE", CFG_CUSTOM, 1.0);
CfgFloat cfg_CollembolaFoodSoilMoistureResponseMinScore("COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_MIN_SCORE", CFG_CUSTOM, 0.2);
CfgFloat cfg_CollembolaFoodSoilMoistureResponseMiddleScore("COLLEMBOLA_FOOD_SOIL_MOISTURE_RESPONSE_MIDDLE_SCORE", CFG_CUSTOM, 0.6);

/***************************** Food availability (A) parameters *****************************/
/** \brief Base food availability by habitat group. Collembola are detritivores/microbivores, so
    availability tracks the standing stock of litter, decomposing organic matter and fungi, which
    is greater under woodland and permanent grassland than on regularly disturbed arable land. The
    levels are fixed relative contrasts anchored at woodland = 1; they are not calibrated because they
    cannot be separated from COLLEMBOLA_COMPETITION_CAPACITY. Every element type with a level above 0 is
    seeded at the start and can receive dispersers.

    Scale. The formal model's availability term is the product of the temperature and soil-moisture
    responses, which bottom out at 0.2 x 0.2 = 0.04; the dispersal threshold of 0.008 is that floor
    times the food-quality weight of plant litter (0.04 x 0.2). The habitat factor therefore takes
    the place of that quality weight. The base levels run from 0.4 (verges) to 1.0 (woodland), and a freshly
    ploughed field falls to 0.5 x 0.114 = 0.057 (COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION), so in the coldest, driest
    weather such a field (0.057 x 0.04 = 0.0023) is below the dispersal threshold and adults leave it. */
CfgFloat cfg_CollembolaFoodAvailabilityWoodland("COLLEMBOLA_FOOD_AVAILABILITY_WOODLAND", CFG_CUSTOM, 1.0);
/** \brief Base food availability for permanent grassland and uncropped field margins (all grassland-type elements,
    including field boundaries, beetle banks, flower strips and buffer zones; see calculate_habitat_availability()).
    0.95, the top of the stated range 0.6-0.95. With the cereal food factor, cereal fields reach the woodland level
    (1.0), so at 0.8 grassland held only 1.1-1.2 times the field density, whereas unpaired multi-site comparisons find
    2.7-3.7 (Mittmannsgruber et al. 2025, Pedobiologia 151073; Joimel et al. 2021, Front. Ecol. Evol. 9:630919). At
    0.95 the ratio is 1.3-1.6, with field densities and all calibration targets unchanged (the calibration sites are
    fields). A larger contrast is not reachable while every habitat stays below capacity x food 1.0 and the Danish
    spring-barley densities hold fields near that ceiling. */
CfgFloat cfg_CollembolaFoodAvailabilityGrassland("COLLEMBOLA_FOOD_AVAILABILITY_GRASSLAND", CFG_CUSTOM, 0.95);
/** \brief Base food availability for arable fields, before the farm-management modifier. */
CfgFloat cfg_CollembolaFoodAvailabilityField("COLLEMBOLA_FOOD_AVAILABILITY_FIELD", CFG_CUSTOM, 0.5);
/** \brief Base food availability for verges, tracks and other low-organic-matter habitat. */
CfgFloat cfg_CollembolaFoodAvailabilityVerge("COLLEMBOLA_FOOD_AVAILABILITY_VERGE", CFG_CUSTOM, 0.4);

/** \brief Food availability remaining immediately after ploughing (an inverting cultivation), as a
    fraction of the undisturbed field value. Tillage buries surface food and disrupts fungal
    networks; springtail numbers fell from more than 100,000 to 31,000-32,000 per m2 one week after
    ploughing in a Danish organic wheat field (Petersen 2002, Eur. J. Soil Biol. 38:177). With the
    default field value this puts a freshly ploughed field at 0.5 x 0.114 = 0.057, the lowest habitat state in
    the model. Calibrated (prior 0.1-0.7) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaFoodCultivationMinFraction("COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION", CFG_CUSTOM, 0.11432222);
/** \brief Food availability remaining immediately after a shallow, non-inverting cultivation
    (harrowing, rotary or stubble cultivator), as a fraction of the undisturbed field value.
    Shallow tillage removes fewer animals from the top soil than ploughing, and reduced-tillage
    fields carry 3-4 times the Collembola of ploughed ones after four years (Petersen 2002;
    Coulibaly et al. 2017, Appl. Soil Ecol. 119:354). Prior 0.5-0.9. Set it equal to
    COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION to treat every cultivation as ploughing. */
CfgFloat cfg_CollembolaFoodShallowMinFraction("COLLEMBOLA_FOOD_SHALLOW_MIN_FRACTION", CFG_CUSTOM, 0.7);
/** \brief Days for food availability to recover linearly to the undisturbed field value after a
    cultivation event. Arable Collembola reach their minimum after spring cultivation and recover
    within the same growing season (Petersen 2000, Pedobiologia 44:502, Foulum; Dittmer & Schrader
    2000, Pedobiologia 44:527), so the recovery is months, not a year. Prior 60-240 days. Calibrated by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgInt   cfg_CollembolaFoodCultivationRecoveryDays("COLLEMBOLA_FOOD_CULTIVATION_RECOVERY_DAYS", CFG_CUSTOM, 69);

/** \brief Peak size of the crop-residue food pulse, added to the field availability. Shoot residues
    supply less than 12 % of arable soil-arthropod carbon (Scheunemann et al. 2015, Oecologia
    179:1135), and adding residues often does not raise Collembola (Coulibaly et al. 2017), so the
    pulse is small. Prior 0-0.3. */
CfgFloat cfg_CollembolaFoodResiduePulse("COLLEMBOLA_FOOD_RESIDUE_PULSE", CFG_CUSTOM, 0.15);
/** \brief Days after harvest before crop residue becomes edible. Freshly senesced plant material is
    not Collembola food: it must first be colonised by fungi and microbes, a succession that takes
    weeks, with fungi rising only at the later stages of residue degradation. */
CfgInt   cfg_CollembolaFoodResidueLagDays("COLLEMBOLA_FOOD_RESIDUE_LAG_DAYS", CFG_CUSTOM, 21);
/** \brief Days over which the residue pulse decays away once it has become available. */
CfgInt   cfg_CollembolaFoodResidueDecayDays("COLLEMBOLA_FOOD_RESIDUE_DECAY_DAYS", CFG_CUSTOM, 90);

/** \brief Food supplied by the growing crop, added to the field availability modifier at full crop.
    Roots, not shoot residues, feed the arable soil food web: in a maize field root-derived carbon
    made up about a quarter of soil-arthropod body carbon two months after the crop change and a
    third after a year (Scheunemann et al. 2015; Albers et al. 2006, Ecology 87:235), and fungal
    biomass in maize rose by 10-131 % from late June to late September while it fell under bare
    fallow (Shahbaz et al. 2020, Biol. Fertil. Soils 56:759). The crop's share is scaled by its green
    biomass relative to COLLEMBOLA_FOOD_ROOT_REF_BIOMASS. Prior 0.2-1.0; 0 switches it off. Calibrated by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaFoodRootBonus("COLLEMBOLA_FOOD_ROOT_BONUS", CFG_CUSTOM, 0.58671782);
/** \brief Time constant (days) by which root-derived food follows the crop: microbes and fungi grow
    on rhizodeposits with a delay, and root carbon appears in Collembola over weeks to months
    (Scheunemann et al. 2015; Shahbaz et al. 2020). First-order lag. Prior 15-60 days. */
CfgInt   cfg_CollembolaFoodRootLagDays("COLLEMBOLA_FOOD_ROOT_LAG_DAYS", CFG_CUSTOM, 30);
/** \brief Crop green biomass (g dry weight per m2) at which root-derived food reaches its maximum,
    about the peak of a cereal or maize crop in the DK_ID300 vegetation model (field median in June
    600-700 g/m2). */
CfgFloat cfg_CollembolaFoodRootRefBiomass("COLLEMBOLA_FOOD_ROOT_REF_BIOMASS", CFG_CUSTOM, 800.0);
/** \brief Upper limit of the field availability modifier. 1.0 caps a field at its bare base level;
    1.6 lets a field under a full crop, not recently cultivated,
    reach the grassland level (0.5 x 1.6 = 0.8). Structural; vary 1.2-2.0 in the uncertainty
    analysis. */
CfgFloat cfg_CollembolaFoodFieldMax("COLLEMBOLA_FOOD_FIELD_MAX", CFG_CUSTOM, 1.6);

/***************************** Competition (density regulation) parameters ******************/
/** \brief Density (individuals per m2) that a cell of the richest habitat can support.

    The formal model has no carrying capacity: reproduction is strictly per capita, mortality does
    not respond to crowding, and the density threshold only triggers dispersal, which relocates
    animals rather than removing them. Nothing therefore bounds the population, and the paper lists
    explicit competition among the extensions it does not implement. This is that extension.

    A cell's capacity is this figure scaled by its food availability, so carrying capacity follows
    from the food model rather than being set per habitat: woodland in autumn supports far more
    springtails than a field just cultivated, without either number being written down. The default
    (17,494 per m2) is calibrated by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). The field data constrain it only weakly
    (plausible 5-95 % 12,300-81,900, prior 10,000-100,000); persistence in dry landscapes selects the low end.
    The capacity applies to the richest habitat and is scaled down by food availability. For comparison, it is close to the densities of temperate arable, grassland and woodland sites in the \#GlobalCollembola
    synthesis (about 15,000-25,000 per m2; global median 21,016; Potapov et al. 2023, Nat. Commun. 14:674)
    and within the equilibrium densities of laboratory microcosms on a fixed weekly yeast ration (zero growth
    between about 25 and 58 animals per 10.75 cm2, i.e. 23,000-54,000 per m2; Noel et al. 2006, Ecol. Appl.
    16:656). */
CfgFloat cfg_CollembolaCompetitionCapacity("COLLEMBOLA_COMPETITION_CAPACITY", CFG_CUSTOM, 17494.468);
/** \brief Daily mortality added per unit of crowding beyond capacity. Zero at or below capacity;
    at twice capacity the whole of this rate is applied. Calibrated (prior 0.01-0.5) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaCompetitionStrength("COLLEMBOLA_COMPETITION_STRENGTH", CFG_CUSTOM, 0.4292434);

#ifdef __SEWAGE_SLUDGE
/***************************** Sewage sludge exposure parameters  *****************************/
/** \brief Fraction of the element's areal load taken up by the animals in a cell per day.

    A placeholder. No Folsomia candida internal concentration data exists to fit this against, which
    is the reason this module is a threshold model rather than a toxicokinetic one, and it means the
    absolute body burdens are not calibrated. It sets the scale of the burden and so, with the slope
    below, the scale of any mortality. */
CfgFloat cfg_CollembolaSludgeUptakeRate("COLLEMBOLA_SLUDGE_UPTAKE", CFG_CUSTOM, 0.1);
/** \brief Daily retention of the existing body burden, i.e. one minus the depuration fraction. This
    is the animal's own elimination and is independent of the chemical's half life in soil. Also a
    placeholder, for the same reason as the uptake rate. */
CfgFloat cfg_CollembolaSludgeElimRate("COLLEMBOLA_SLUDGE_ELIM", CFG_CUSTOM, 0.9);
/** \brief Toxic units above which sludge starts to add mortality. One is the definition of the
    mixture threshold: at that point the summed contaminant load reaches the concentration predicted
    to have no effect, so harm begins by construction rather than by choice of a fitted value. */
CfgFloat cfg_CollembolaSludgeThreshold("COLLEMBOLA_SLUDGE_THRESHOLD", CFG_CUSTOM, 1.0);
/** \brief Daily mortality added per toxic unit above the threshold. This is the free parameter of
    the effect model and the one to calibrate: the threshold is fixed by definition and the uptake
    and elimination rates are unfitted, so this is what sets how hard the effect bites. */
CfgFloat cfg_CollembolaSludgeSlope("COLLEMBOLA_SLUDGE_SLOPE", CFG_CUSTOM, 0.01);
/** \brief Whether the egg stage is exposed. Eggs lie in the soil, so exposure is plausible, but
    whether an egg takes up a soil contaminant through its chorion is not established for this
    species. Made explicit rather than inherited from the crowding exemption, which eggs are excluded
    from for an unrelated reason: an egg does not feed. */
CfgBool cfg_CollembolaSludgeEggsExposed("COLLEMBOLA_SLUDGE_EGGS_EXPOSED", CFG_CUSTOM, true);
#endif



/***************************** Reproduction related parameters  *****************************/
/** \brief The maximum laid egg number per day based on temperature. */
CfgFloat cfg_CollembolaEggMaxLaidNumberDaily("COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY", CFG_CUSTOM, 5.58);
/** \brief The minimum temperature for the Collembola eggs to be laid. */
CfgFloat cfg_CollembolaEggMinLaidTemperature("COLLEMBOLA_EGG_MIN_LAID_TEMPERATURE", CFG_CUSTOM, 1.51);
/** \brief The maximum temperature for the Collembola eggs to be laid. */
CfgFloat cfg_CollembolaEggMaxLaidTemperature("COLLEMBOLA_EGG_MAX_LAID_TEMPERATURE", CFG_CUSTOM, 29.3);
/** \brief The optimum temperature for the Collembola eggs to be laid. */
CfgFloat cfg_CollembolaEggOptimumLaidTemperature("COLLEMBOLA_EGG_OPTIMUM_LAID_TEMPERATURE", CFG_CUSTOM, 18.8);
/** \brief Scale of the soil-water reproduction curve (eggs per adult per day). The two shoulders overlap, so the
    curve peaks below this value: 8.542 gives a peak of 5.47 eggs adult-1 day-1 at 1.6 kPa, about 2 % below the
    temperature peak (5.58). Fitted together with the shoulders below; the formal model's scale is
    12.16 x correction factor a = 0.46 (paper p.10). */
CfgFloat cfg_CollembolaEggMaxLaidNumberDailySoilWater("COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY_SOIL_WATER", CFG_CUSTOM, 8.542);

/** Reproduction against soil water potential is a humped curve: the product of a wet shoulder that
    rises as waterlogged soil drains and a dry shoulder that falls as the soil dries out. The formal
    model's Eq. 15 is a three-phase plateau-then-linear function, which is wrong in three ways that
    this replaces. It peaked at saturation, where flooding in fact halves reproduction; it reached
    zero at 0.096 MPa, although half of maximum reproduction is still observed at 0.229 MPa; and its
    linear branch went negative just below the cutoff. Both shoulders are logistic, so the result is
    strictly positive and cannot go negative.

    Both shoulders are logistic in log10 of the potential, because potential spans orders of magnitude
    across the range that matters (0.001 to 1 MPa). The dry shoulder is fitted to Wang, Slotsbo &
    Holmstrup (2022, Geoderma 421:115913): juveniles produced in 28 days by F. candida adults at 15
    measured soil water potentials in loamy sand from Foulum, relative to the wettest treatment (2 kPa).
    Reproduction fell steeply from 2 kPa and stopped by 15 kPa, while adults survived and grew. Fitted
    drought EC50 2.57 kPa (log10 SE 0.070), log slope 4.44 (SE 0.55); the curve is within 0.08 of all
    15 points and falls below 1 % of its maximum at 35 kPa. The wet-shoulder slope (13.79) comes from
    the flooding EC10/50/90 of Bicho et al. (2025, Table 1, LUFA 2.2 soil); the flood EC50 (1.12 kPa)
    places the peak at Wang et al.'s wettest treatment.

    A fit to Bicho et al.'s % water-holding-capacity values alone, converted with the model's loamy-sand retention
    curve, still gave 87 % of maximum reproduction at 15 kPa, where Wang et al. found none. */
/** \brief Soil water potential at which flooding halves reproduction (wet-side EC50, MPa). */
CfgFloat cfg_CollembolaEggLaidFloodEC50("COLLEMBOLA_EGG_LAID_FLOOD_EC50", CFG_CUSTOM, 0.001119);
/** \brief Steepness of the wet shoulder, per tenfold change in potential. */
CfgFloat cfg_CollembolaEggLaidFloodLogSlope("COLLEMBOLA_EGG_LAID_FLOOD_LOG_SLOPE", CFG_CUSTOM, 13.79);
/** \brief Soil water potential at which drought halves reproduction (dry-side EC50, MPa). */
CfgFloat cfg_CollembolaEggLaidDroughtEC50("COLLEMBOLA_EGG_LAID_DROUGHT_EC50", CFG_CUSTOM, 0.002574);
/** \brief Steepness of the dry shoulder, per tenfold change in potential. */
CfgFloat cfg_CollembolaEggLaidDroughtLogSlope("COLLEMBOLA_EGG_LAID_DROUGHT_LOG_SLOPE", CFG_CUSTOM, 4.443);


/***************************** Mortality related parameters  *****************************/
/** \brief The first parameter for egg mortality based on temperature. */
CfgFloat cfg_CollembolaEggTemperatureMortalityFirstPara("COLLEMBOLA_EGG_TEMPERATURE_MORTALITY_FIRST_PARA", CFG_CUSTOM, 0.0131);
/** \brief The second parameter for egg mortality based on temperature. */
CfgFloat cfg_CollembolaEggTemperatureMortalitySecondPara("COLLEMBOLA_EGG_TEMPERATURE_MORTALITY_SECOND_PARA", CFG_CUSTOM, -131.25);
/** \brief The third parameter for egg mortality based on temperature. */
CfgFloat cfg_CollembolaEggTemperatureMortalityThirdPara("COLLEMBOLA_EGG_TEMPERATURE_MORTALITY_THIRD_PARA", CFG_CUSTOM, 26.76);

/** \brief The first parameter for juvenile mortality based on temperature. */
CfgFloat cfg_CollembolaJuvenileTemperatureMortalityFirstPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_FIRST_PARA", CFG_CUSTOM, -7.98e-6);
/** \brief The second parameter for juvenile mortality based on temperature. */
CfgFloat cfg_CollembolaJuvenileTemperatureMortalitySecondPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_SECOND_PARA", CFG_CUSTOM, 1.36e-5);
/** \brief The third parameter for juvenile mortality based on temperature. */
CfgFloat cfg_CollembolaJuvenileTemperatureMortalityThirdPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_THIRD_PARA", CFG_CUSTOM, 2.99e-3);
/** \brief The inflation temperature for juvenile mortality calculation based on temperature. */
CfgFloat cfg_CollembolaJuvenileTemperatureMortalityInflationTemperature("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_INFLATION_TEMPERATURE", CFG_CUSTOM, 20.0);
/** \brief The fourth parameter for juvenile mortality based on temperature. */
CfgFloat cfg_CollembolaJuvenileTemperatureMortalityFourthPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_FOURTH_PARA", CFG_CUSTOM, 0.0047);
CfgFloat cfg_CollembolaJuvenileTemperatureMortalityFifthPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_FIFTH_PARA", CFG_CUSTOM, -232.0);
CfgFloat cfg_CollembolaJuvenileTemperatureMortalitySixthPara("COLLEMBOLA_JUVENILE_TEMPERATURE_MORTALITY_SIXTH_PARA", CFG_CUSTOM, 31.52);
/** \brief The first parameter for adult mortality based on temperature (c, lower asymptote, Table 3). */
CfgFloat cfg_CollembolaAdultTemperatureMortalityFirstPara("COLLEMBOLA_ADULT_TEMPERATURE_MORTALITY_FIRST_PARA", CFG_CUSTOM, -0.000747);
/** \brief The second parameter for adult mortality based on temperature (b, slope, Table 3). */
CfgFloat cfg_CollembolaAdultTemperatureMortalitySecondPara("COLLEMBOLA_ADULT_TEMPERATURE_MORTALITY_SECOND_PARA", CFG_CUSTOM, -237.83);
/** \brief The third parameter for adult mortality based on temperature (e, median, Table 3). */
CfgFloat cfg_CollembolaAdultTemperatureMortalityThirdPara("COLLEMBOLA_ADULT_TEMPERATURE_MORTALITY_THIRD_PARA", CFG_CUSTOM, 31.40);

/*  Egg mortality against soil water potential: log-logistic, c + (1 - c) / (1 + exp(b (ln psi - ln e))).
    Refitted to the drought part of Holmstrup (2019, Eur. J. Entomol. 116: 229-234, Fig. 3), the data the
    formal model (Xie et al. 2026, Table 4) fitted: 7-day hatching relative to the control fell gradually from
    -0.27 MPa (86, 51, 43, 11 and 0 % at -0.27, -0.59, -0.91, -1.24 and -1.88 MPa), so the extra daily mortality
    was fitted with slope -3.11 and median 1.68 MPa (the formal model has a step at 1.34 MPa, slope -51.3).
    The formal model's floor c of 0.044/day is the egg loss of Holmstrup's controls (63 % hatching), which the author
    attributes to handling. Undisturbed eggs hatch at 95-98 % (Snider & Butcher 1973) and > 97 % (Hutson 1978), about
    0.003/day, so c is 0; background egg loss comes from the temperature mortality floor. */
/** \brief Moisture-independent floor of egg mortality (per day). */
CfgFloat cfg_CollembolaEggSoilWaterMortalityFirstPara("COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_FIRST_PARA", CFG_CUSTOM, 0.0);
/** \brief Slope of egg mortality against log soil water potential. */
CfgFloat cfg_CollembolaEggSoilWaterMortalitySecondPara("COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_SECOND_PARA", CFG_CUSTOM, -3.11);
/** \brief Soil water potential (MPa, positive = drier) at which egg mortality is half way between floor and one. */
CfgFloat cfg_CollembolaEggSoilWaterMortalityThirdPara("COLLEMBOLA_EGG_SOIL_WATER_MORTALITY_THIRD_PARA", CFG_CUSTOM, 1.68);
/** \brief The wet edge of the observed range of complete juvenile survival (MPa). Retained for
    reference; mortality is zero anywhere wetter than the dry edge below, so this value is not used
    as a cutoff -- see calculate_daily_juvenile_mortality_soil_water(). */
CfgFloat cfg_CollembolaJuvenileSoilWaterMortalityFirstPara("COLLEMBOLA_JUVENILE_SOIL_WATER_MORTALITY_FIRST_PARA", CFG_CUSTOM, 0.00262);
/** \brief The dry edge of the observed range of complete juvenile survival (MPa). Juvenile drought
    mortality is zero at or below this potential; drier, juveniles take the curve chosen by
    COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE (default: the adult curve). */
CfgFloat cfg_CollembolaJuvenileSoilWaterMortalitySecondPara("COLLEMBOLA_JUVENILE_SOIL_WATER_MORTALITY_SECOND_PARA", CFG_CUSTOM, 0.0147);
/** \brief Which drought curve juveniles take drier than the safe range: 1 = the adult curve (default),
    0 = the drought part of the egg curve (close to the formal model's reading). There is no juvenile dose-response
    curve, but every study comparing life stages puts juveniles with adults, not with eggs: eggs do not
    survive -1.5 MPa while adults do, by water-vapour absorption (Holmstrup 2019, Eur. J. Entomol.);
    juvenile and adult cuticles are equally permeable and both stages can move to moister microsites
    (Kaersgaard et al. 2004, J. Insect Physiol. 50:5); newly hatched juveniles are as drought tolerant as
    adults down to about 97.3 % RH (Hilligsoe & Holmstrup 2003, J. Insect Physiol. 49:99). */
CfgInt   cfg_CollembolaJuvenileSoilWaterCurve("COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE", CFG_CUSTOM, 1, 0, 1);
/** \brief Implicit drought refuge: the fraction of each stage that sits in moister microsites or deeper soil than the
    0-7 cm layer whose potential drives the model. Drought mortality of eggs, juveniles and adults is the mix
    (1 - r) m(psi) + r m(min(psi, cap)) of the responses in the bulk layer and in the refuge; egg laying and predation are
    not changed (no evidence of refuges wet enough for reproduction through long dry spells, and drought strengthens
    predator control in microcosms). Calibrated (prior 0-0.6: no shift to 5-10 cm under rain exclusion in conventional
    plots, about 60 % shift in organic plots, Meyer et al. 2021, Ecol. Evol. 11:10369). Mixing the responses rather than
    the potential follows Jensen's inequality (Ruel & Ayres 1999; Melbourne & Chesson 2006). Arable Collembola are partly
    below 7 cm anyway (van de Bund 1970; Petersen 2000), juveniles and adults survive severe drought (Wang et al. 2022,
    Geoderma 424:115913), and the Formal Model names unresolved moist microsites as a limitation (Xie et al. 2026).
    0.141 is calibrated by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). 0 = no refuge. */
CfgFloat cfg_CollembolaDroughtRefugeFraction("COLLEMBOLA_DROUGHT_REFUGE_FRACTION", CFG_CUSTOM, 0.14077571, 0.0, 1.0);
/** \brief Soil water potential (MPa, positive = drier) that the refuge never exceeds: a moderate cap, not field
    capacity, because deep layers under cereals also dry (Gregory et al. 1978, J. Agric. Sci. 91:103); 0.1 MPa is about
    where juvenile and adult activity stops (Wang et al. 2022). Fixed, not calibrated; 0.5 MPa is a sensitivity bracket. Used only
    when the refuge fraction is above 0. */
CfgFloat cfg_CollembolaDroughtRefugeCap("COLLEMBOLA_DROUGHT_REFUGE_CAP", CFG_CUSTOM, 0.1, 0.0, 100.0);
/** \brief The first parameter for adult mortality based on soil water potential (c, lower asymptote, Table 4). */
CfgFloat cfg_CollembolaAdultSoilWaterMortalityFirstPara("COLLEMBOLA_ADULT_SOIL_WATER_MORTALITY_FIRST_PARA", CFG_CUSTOM, 0.00016);
/** \brief The second parameter for adult mortality based on soil water potential (b, slope, Table 4). */
CfgFloat cfg_CollembolaAdultSoilWaterMortalitySecondPara("COLLEMBOLA_ADULT_SOIL_WATER_MORTALITY_SECOND_PARA", CFG_CUSTOM, -1.62);
/** \brief The third parameter for adult mortality based on soil water potential (e, median, Table 4). */
CfgFloat cfg_CollembolaAdultSoilWaterMortalityThirdPara("COLLEMBOLA_ADULT_SOIL_WATER_MORTALITY_THIRD_PARA", CFG_CUSTOM, 16.07);

/** \brief Constant adult development rate under optimal soil moisture (rate_adult→post-reproduction = 0.052/day). */
CfgFloat cfg_CollembolaAdultOptimumDevelopmentRateSoilWater("COLLEMBOLA_ADULT_OPTIMUM_DEVELOPMENT_RATE_SOIL_WATER", CFG_CUSTOM, 0.052);
/** \brief Soil water potential above which adult development stops, putting the adult into drought
    quiescence: it neither ages nor breeds until the soil rewets.

    The formal model puts this at 0.096 MPa, the same value at which its Eq. 15 reproduction curve
    reached zero. The cutoff was moved to 0.56 MPa, where the earlier, Bicho-based reproduction curve
    fell below one per cent of maximum, so that adults could not stop ageing while still laying eggs
    (immortal breeders). With the current curve (Wang et al. 2022) laying already stops by 35 kPa, well
    before the cutoff, so the condition holds with margin; moving the cutoff to 0.035 MPa changed
    outputs by less than 2e-5, because adults rarely reach senescence before predation removes them.
    See calculate_growth_rate_adults_soil_water(). */
CfgFloat cfg_CollembolaAdultMaxSoilWaterPotential("COLLEMBOLA_ADULT_MAX_SOIL_WATER_POTENTIAL", CFG_CUSTOM, 0.56);

/** \brief Daily predation rate of eggs. Low: a pseudoscorpion offered every stage of F. candida ate no eggs
    (Johnson & Wellington 1980, Res. Popul. Ecol. 22:339). Calibrated (prior 0-0.01) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaEggPredationRate("COLLEMBOLA_EGG_PREDATION_RATE", CFG_CUSTOM, 0.00025850626);
/** \brief Daily predation rate of juveniles, within the 1-3 %/day measured in microcosms (Santonja et al. 2018,
    Eur. J. Soil Biol. 89:9). Calibrated (prior 0.005-0.03) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaJuvenilePredationRate("COLLEMBOLA_JUVENILE_PREDATION_RATE", CFG_CUSTOM, 0.0070692739);
/** \brief Daily predation rate of adults (as juveniles). Calibrated (prior 0.005-0.03) by history matching against field densities (Meyer et al. 2021; ECOGEN Foulum; Petersen et al. 2003; Duan et al., in preparation). */
CfgFloat cfg_CollembolaAdultPredationRate("COLLEMBOLA_ADULT_PREDATION_RATE", CFG_CUSTOM, 0.015091791);
/** \brief Fraction of the juveniles and adults of a field cell killed on the day an insecticide or biocide spray
    reaches it (added to that day's mortality rate in Collembola::doMortality(); eggs are not affected). Deterministic,
    once per spray day. Default 0.0 = off. Pyrethroids, the main insecticides in Danish arable crops, had no direct
    effect on field Collembola, while the organophosphate chlorpyrifos reduced them for weeks (Frampton & van den
    Brink 2007, Environ. Pollut. 147:14); 0.5 is that organophosphate-type worst case, for the sensitivity runs. */
CfgFloat cfg_CollembolaInsecticideMortality("COLLEMBOLA_INSECTICIDE_MORTALITY", CFG_CUSTOM, 0.0);
// ============================================================================
// Constructor
// ============================================================================
Collembola_Population_Manager::Collembola_Population_Manager(Landscape* L)
    : SubPopulation_Population_Manager(L, "",
        cfg_CollembolaGridWidth.value(), cfg_CollembolaGridHeight.value(),
        cfg_CollembolaLifeStageNum.value(),
        0, 0,              // no flying (max_long_dist, peak_long_dist)
        1.0f, 0.0f,        // scale_wind_speed, max_flying_wind_speed=0 (no flying)
        4, 2)              // wind_direction_num, wind_speed_step_size
{
    m_daily_temp       = 10.0;
    initialisePopulation();
}

// ============================================================================
// getDailyDevIncrement — LRF-based weighted growth rate for this stage
// ============================================================================
double Collembola_Population_Manager::getDailyDevIncrement(int stage)
{
    // Called by the base DoFirst() to fill its landscape-wide cache. Collembola development depends on each
    // cell's soil water and food, so it is computed per cell in doDevelopment() and this cache is unused.
    return 0.0;
}

double Collembola_Population_Manager::getDailyDevIncrementCell(int stage, double soil_water, double a_food_availability)
{
    const double temp = m_daily_temp;
    switch (stage) {
        case toc_Egg:      return calculate_weighted_growth_rate_eggs(temp, soil_water, a_food_availability);
        case toc_Juvenile: return calculate_weighted_growth_rate_juveniles(temp, soil_water, a_food_availability);
        case toc_Adult:    return calculate_weighted_growth_rate_adults(temp, soil_water, a_food_availability);
        default:           return 0.0;
    }
}

// ============================================================================
// getDailyEggNumber — forwarded from Collembola cell's doReproduction()
// ============================================================================
double Collembola_Population_Manager::getDailyEggNumber(double a_temperature, double a_soil_moisture, double a_food_score)
{
    return calculate_daily_egg_number(a_temperature, a_soil_moisture, a_food_score);
}

// ============================================================================
// updateDevelopmentSeason — cache daily landscape values
// ============================================================================
void Collembola_Population_Manager::updateDevelopmentSeason()
{
    m_daily_temp = cfg_CollembolaSoilTemperature.value() ? g_landscape_ptr->SupplySoilTemp()
                                                          : g_landscape_ptr->SupplyTemp();
}

// ============================================================================
// doDevelopment — per-cell override: each cell reads its own soil water
// ============================================================================
void Collembola_Population_Manager::doDevelopment()
{
    // Stages from last to first: a cohort that moves on today enters the next stage's list after that list
    // has been advanced, so it gets one day of development, not two (eggs hatching today are not also aged as
    // juveniles the same day).
    for (int stage = m_num_life_stage - 1; stage >= 0; stage--) {
        #pragma omp parallel for schedule(dynamic)
        for (int iy = 0; iy < m_num_y_range; iy++) {
            for (int ix = 0; ix < m_num_x_range; ix++) {
                SubPopulation* cell = m_the_subpopulation_array[iy][ix];
                if (!cell) continue;
                CohortList& cl = cell->getCohortList(stage);
                if (cl.empty()) continue;

                const double sw           = cell->getSoilWater();
                // Development is limited by food availability, not by the full food score: the
                // temperature and soil-moisture terms of the score would otherwise re-apply drivers
                // that the fitted development curves already account for.
                const double availability = static_cast<Collembola*>(cell)->supplyFoodAvailability();
                const double increment    = getDailyDevIncrementCell(stage, sw, availability);
                if (increment <= 0.0) continue;

                double density = (m_cell_popu_density(iy, ix) >= 0.0)
                                 ? m_cell_popu_density(iy, ix) : 0.0;
                auto& cohorts = cl.getCohorts();
                for (auto& c : cohorts) {
                    c.accumulated_dd += increment;
                    c.dev_progress   += (c.dev_threshold > 0.0)
                                        ? increment / c.dev_threshold
                                        : increment;
                    if (c.dev_progress >= 1.0) {
                        int next_stage = calNextStage(stage, density);
                        if (next_stage >= 0) {
                            double new_threshold = getDevThreshold(next_stage);
                            // No lock needed: each row iy belongs to one thread, and development runs
                            // in DoLast(), after every cell's Step(), so no other thread writes this cell.
                            cell->addToCohort(next_stage, c.population,
                                              0.0, c.accumulated_dd, new_threshold);
                        }
                        c.population = 0.0;
                    }
                }
                cell->getCohortList(stage).purgeEmpty();
                // As the base class: merge similar cohorts once a list grows long (a new egg cohort is laid in
                // every cell every day, and slow development in winter or drought keeps hundreds alive).
                if (static_cast<int>(cell->getCohortList(stage).size()) > getMaxCohortsPerList())
                    cell->getCohortList(stage).mergeSimilar();
                cell->recomputeTotals();
            }
        }
    }
}

// ============================================================================
// DoLast: phase 2 of adult dispersal, then the framework's end of day
// ============================================================================
void Collembola_Population_Manager::DoLast()
{
    deliverDispersers();
    SubPopulation_Population_Manager::DoLast();
    if (m_test_rect_log.is_open()) writeTestRectLog();
}

void Collembola_Population_Manager::deliverDispersers()
{
    if (m_dispersal_log.is_open()) writeDispersalLog();
    #pragma omp parallel for schedule(dynamic)
    for (int iy = 0; iy < m_num_y_range; iy++) {
        for (int ix = 0; ix < m_num_x_range; ix++) {
            Collembola* dst = static_cast<Collembola*>(m_the_subpopulation_array[iy][ix]);
            if (!dst || m_cell_suitability(iy, ix) <= 0.0) continue;
            // Same neighbour order as Collembola::doMovement(), so delivery is deterministic.
            bool received = false;
            for (int ni = ix - 1; ni <= ix + 1; ni++) {
                if (ni < 0 || ni >= m_num_x_range) continue;
                for (int nj = iy - 1; nj <= iy + 1; nj++) {
                    if (nj == iy && ni == ix) continue;
                    if (nj < 0 || nj >= m_num_y_range) continue;
                    const Collembola* src = static_cast<const Collembola*>(m_the_subpopulation_array[nj][ni]);
                    if (src && src->hasDispersers()) { dst->receiveDispersersFrom(*src); received = true; }
                }
            }
            if (received) dst->mergeAdultCohorts();
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for (int iy = 0; iy < m_num_y_range; iy++)
        for (int ix = 0; ix < m_num_x_range; ix++)
            if (m_the_subpopulation_array[iy][ix])
                static_cast<Collembola*>(m_the_subpopulation_array[iy][ix])->clearDispersers();
}

// ============================================================================
// updateMortalityRates — compute and store base rates for each stage
// ============================================================================
void Collembola_Population_Manager::updateMortalityRates()
{
    // Mortality is per-cell (soil water varies spatially); m_base_mortality_rate
    // is set to temperature-only component here and soil water component is added
    // in Collembola::doMortality() using the cell's own getSoilWater().
    m_base_mortality_rate[toc_Egg]      = calculate_daily_egg_mortality_temperature(m_daily_temp);
    m_base_mortality_rate[toc_Juvenile] = calculate_daily_juvenile_mortality_temperature(m_daily_temp);
    m_base_mortality_rate[toc_Adult]    = calculate_daily_adult_mortality_temperature(m_daily_temp);
    for (auto& r : m_base_mortality_rate) {
        if (r < 0.0) r = 0.0;
        if (r > 0.99) r = 0.99;
    }
}

// ============================================================================
// initialisePopulation — set up grid with Collembola cells
// ============================================================================
void Collembola_Population_Manager::initialisePopulation()
{
    m_ListNames[0] = "Egg";
    m_ListNames[1] = "Juvenile";
    m_ListNames[2] = "Adult";
    m_SimulationName = "Collembola Simulation";
    m_ListNameLength = 3;

    // No flying stages for Collembola
    m_flying_life_stage_array.clear();
    m_landing_life_stage_array.clear();
    m_local_moving_life_stage_array.clear();

    struct_Collembola* sp = new struct_Collembola;
    sp->NPM = this;
    sp->L   = m_TheLandscape;
    sp->species = 0;

    // Loop over the grid's cells (m_num_x_range = SimW / m_sub_w, rounded down), not over the landscape width: a
    // landscape that is not a multiple of the cell size would otherwise write one column/row past the arrays.
    int index_x = 0;
    for (int i = 0; index_x < m_num_x_range; i += m_sub_w) {
        int index_y = 0;
        for (int j = 0; index_y < m_num_y_range; j += m_sub_h) {
            sp->x          = i + m_sub_w / 2;
            sp->y          = j + m_sub_h / 2;
            sp->w          = m_sub_w;
            sp->h          = m_sub_h;
            sp->index_x    = index_x;
            sp->index_y    = index_y;
            sp->L          = m_TheLandscape;
            sp->starting_popu_density = &m_cell_popu_density(index_y, index_x);
            sp->starting_suitability  = &m_cell_suitability(index_y, index_x);

            TTypesOfLandscapeElement lt = m_TheLandscape->SupplyElementType(sp->x, sp->y);
            // Soil habitat is every element type that carries food, the same rule as Collembola::calSuitability().
            const bool soil_habitat = calculate_habitat_availability(lt) > 0.0;
            sp->empty_flag = !soil_habitat;
            sp->farm_flag  = (lt == tole_Field);

            m_the_subpopulation_array[index_y][index_x] = CreateObjects(sp, soil_habitat ? 100 : 0);
            m_cell_suitability(index_y, index_x) = soil_habitat ? 1.0 : 0.0;

            int poly_id = m_TheLandscape->SupplyPolyRefIndex(sp->x, sp->y);
            m_vec_subpopulation_pointers_polygon[poly_id].push_back(
                m_the_subpopulation_array[index_y][index_x]);
            index_y++;
        }
        index_x++;
    }
    delete sp;
    openDispersalLog();
    openTestRectLog();
}

void Collembola_Population_Manager::openTestRectLog()
{
    const std::string file = cfg_CollembolaTestRectLogFile.value();
    if (file.empty() || cfg_CollembolaTestRectX1.value() <= cfg_CollembolaTestRectX0.value()
        || cfg_CollembolaTestRectY1.value() <= cfg_CollembolaTestRectY0.value()) return;
    m_test_rect_log.open(file);
    m_test_rect_log << "Year\tDay\tFieldCells\tFieldDensity\tOtherSoilCells\tOtherSoilDensity\n";
}

void Collembola_Population_Manager::writeTestRectLog()
{
    const int x0 = cfg_CollembolaTestRectX0.value(), x1 = cfg_CollembolaTestRectX1.value();
    const int y0 = cfg_CollembolaTestRectY0.value(), y1 = cfg_CollembolaTestRectY1.value();
    double field = 0.0, other = 0.0;
    long nfield = 0, nother = 0;
    for (int iy = 0; iy < m_num_y_range; iy++) for (int ix = 0; ix < m_num_x_range; ix++) {
        const Collembola* c = static_cast<const Collembola*>(m_the_subpopulation_array[iy][ix]);
        if (!c || m_cell_suitability(iy, ix) <= 0.0) continue;
        const int x = c->Supply_m_Location_x(), y = c->Supply_m_Location_y();
        if (x < x0 || x >= x1 || y < y0 || y >= y1) continue;
        const double n = c->getNumforOneLifeStage(toc_Juvenile) + c->getNumforOneLifeStage(toc_Adult);
        if (c->isFarm()) { field += n; nfield++; } else { other += n; nother++; }
    }
    const double a = supplySizeSubpopulationCell();
    m_test_rect_log << m_TheLandscape->SupplyYearNumber() << '\t' << m_TheLandscape->SupplyDayInYear() << '\t'
                    << nfield << '\t' << (nfield ? field / (nfield * a) : 0.0) << '\t'
                    << nother << '\t' << (nother ? other / (nother * a) : 0.0) << '\n';
}

void Collembola_Population_Manager::openDispersalLog()
{
    const std::string file = cfg_CollembolaDispersalLogFile.value();
    if (file.empty()) return;
    m_dispersal_log.open(file);
    m_dispersal_log << "Day\tCellsCrowding\tCellsFood\tCellsBoth\tAdultsMoved"
                       "\tFieldDensity_d1\tFieldDensity_d2\tFieldDensity_d3to5\tFieldDensity_d6to10\tFieldDensity_dGT10\n";
    // Multi-source breadth-first search over the grid (8 neighbours) from every non-field soil-habitat cell.
    const int nx = m_num_x_range, ny = m_num_y_range;
    m_edge_distance.assign(static_cast<size_t>(nx) * ny, -1);
    std::vector<int> queue;
    queue.reserve(static_cast<size_t>(nx) * ny);
    for (int iy = 0; iy < ny; iy++) for (int ix = 0; ix < nx; ix++) {
        SubPopulation* c = m_the_subpopulation_array[iy][ix];
        if (c && m_cell_suitability(iy, ix) > 0.0 && !c->isFarm()) {
            m_edge_distance[static_cast<size_t>(iy) * nx + ix] = 0;
            queue.push_back(iy * nx + ix);
        }
    }
    for (size_t q = 0; q < queue.size(); ++q) {
        const int iy = queue[q] / nx, ix = queue[q] % nx;
        const int d = m_edge_distance[queue[q]];
        for (int jy = iy - 1; jy <= iy + 1; jy++) for (int jx = ix - 1; jx <= ix + 1; jx++) {
            if (jy < 0 || jy >= ny || jx < 0 || jx >= nx) continue;
            const size_t j = static_cast<size_t>(jy) * nx + jx;
            if (m_edge_distance[j] >= 0) continue;
            m_edge_distance[j] = d + 1;
            queue.push_back(static_cast<int>(j));
        }
    }
}

void Collembola_Population_Manager::writeDispersalLog()
{
    long crowd = 0, food = 0, both = 0;
    double moved = 0.0;
    double sum[5] = {0, 0, 0, 0, 0};
    long cells[5] = {0, 0, 0, 0, 0};
    const int nx = m_num_x_range;
    for (int iy = 0; iy < m_num_y_range; iy++) for (int ix = 0; ix < nx; ix++) {
        const Collembola* c = static_cast<const Collembola*>(m_the_subpopulation_array[iy][ix]);
        if (!c) continue;
        if (c->hasDispersers()) {
            const int t = c->supplyDispersalTrigger();
            if (t == 1) crowd++; else if (t == 2) food++; else if (t == 3) both++;
            moved += c->supplyDisperserTotal();
        }
        if (!c->isFarm()) continue;
        const int d = m_edge_distance[static_cast<size_t>(iy) * nx + ix];
        if (d <= 0) continue;
        const int b = d == 1 ? 0 : d == 2 ? 1 : d <= 5 ? 2 : d <= 10 ? 3 : 4;
        sum[b] += c->getNumforOneLifeStage(toc_Juvenile) + c->getNumforOneLifeStage(toc_Adult);
        cells[b]++;
    }
    m_dispersal_log << m_TheLandscape->SupplyGlobalDate() << '\t' << crowd << '\t' << food << '\t' << both << '\t' << moved;
    for (int b = 0; b < 5; b++)
        m_dispersal_log << '\t' << (cells[b] ? sum[b] / (cells[b] * supplySizeSubpopulationCell()) : 0.0);
    m_dispersal_log << '\n';
}

Collembola* Collembola_Population_Manager::CreateObjects(struct_Collembola* data, int number)
{
    Collembola* obj = new Collembola(
        data->x, data->y, m_TheLandscape, this,
        data->empty_flag, data->index_x, data->index_y,
        data->starting_suitability, data->starting_popu_density,
        data->farm_flag);

    if (number > 0)
        obj->addToCohort(toc_Adult, (double)number, 0.0, 0.0, 1.0);

    return obj;
}

/**
Food availability by habitat. The formal model assumes food is always present (A = 1); here A is
resolved by landscape element type, because a detritivore's food -- litter, decomposing organic
matter and the fungi growing on it -- is far more abundant under woodland and permanent grassland
than on regularly disturbed arable land. Element types that are not soil habitat return 0.

Permanent crops (orchards, Christmas trees, energy crops, nurseries, bush fruit) stay at 0, a limitation of the
model. Every element type with a level above 0 is soil habitat: its cells are seeded at the start
(initialisePopulation()) and are dispersal destinations (Collembola::calSuitability()).
*/
double Collembola_Population_Manager :: calculate_habitat_availability(TTypesOfLandscapeElement a_tole)
{
    switch (a_tole) {
        // Woodland and woody edge habitat: deep, stable litter layer and high fungal biomass.
        case tole_DeciduousForest:
        case tole_ConiferousForest:
        case tole_MixedForest:
        case tole_YoungForest:
        case tole_Copse:
        case tole_WoodlandMargin:
        case tole_RiversideTrees:
        case tole_Hedges:
        case tole_HedgeBank:
        case tole_Scrub:
        // Farm and swamp forest are forest.
        case tole_FarmForest:
        case tole_OFarmForest:
        case tole_FarmYoungForest:
        case tole_OFarmYoungForest:
        case tole_SwampForest:
            return cfg_CollembolaFoodAvailabilityWoodland.value();

        // Permanent grassland and uncropped margins: continuous root turnover, undisturbed soil.
        case tole_PermPasture:
        case tole_PermPastureLowYield:
        case tole_PermPastureTussocky:
        case tole_NaturalGrassDry:
        case tole_NaturalGrassWet:
        case tole_PermanentSetaside:
        case tole_FieldBoundary:
        case tole_BeetleBank:
        case tole_FlowerStrip:
        case tole_UnsprayedFieldMargin:
        // Organic, pig and wet permanent pasture, farm grassland types, and the semi-natural open habitats. Danish heath holds 17 000-30 000 springtails per m2
        // in 0-10 cm (VULCAN Mols, CLIMAITE Brandbjerg; GlobalCollembola), more than arable land.
        case tole_OPermPasture:
        case tole_OPermPastureLowYield:
        case tole_PermPasturePigs:
        case tole_OPermPasturePigs:
        case tole_PermPastureTussockyWet:
        case tole_NaturalFarmGrass:
        case tole_GreenFallow:
        case tole_FarmBufferZone:
        case tole_FarmFeedingGround:
        case tole_Vildtager:
        case tole_MownGrassStrip:
        case tole_FlowerStripWithRotation:
        case tole_Heath:
        case tole_Marsh:
        case tole_RiversidePlants:
            return cfg_CollembolaFoodAvailabilityGrassland.value();

        // Arable land: the base level, further modified by farm management.
        case tole_Field:
            return cfg_CollembolaFoodAvailabilityField.value();

        // Sparse, compacted, low-organic-matter habitat.
        case tole_RoadsideVerge:
        case tole_RoadsideSlope:
        case tole_Track:
        case tole_AmenityGrass:
        case tole_UnknownGrass:
        // Urban green and gardens, at the level of amenity grass.
        case tole_Garden:
        case tole_UrbanPark:
        case tole_Parkland:
        case tole_UrbanVeg:
        case tole_Churchyard:
        case tole_Wasteland:
            return cfg_CollembolaFoodAvailabilityVerge.value();

        default:
            return 0.0;
    }
}

#ifdef __SEWAGE_SLUDGE
/**
The food subsidy from sludge organic matter, as an addition to field food availability.

Saturating rather than linear: doubling the substrate does not double the microbial and fungal
biomass growing on it, and a saturating form bounds the result when a field receives two
applications in quick succession.

It is added to food availability, the same quantity the crop-residue pulse modifies, so it
reaches development, carrying capacity and the food score together. The caller caps the result
at 1.0, the availability at which the fitted development curves reach their maximum, so the
subsidy can never push development past the literature-fitted ceiling.
*/
double Collembola_Population_Manager :: calculate_field_om_bonus(double a_om_kg_m2)
{
    if (!cfg_SludgeOMEnable.value() || a_om_kg_m2 <= 0.0) return 0.0;
    const double half_sat = cfg_SludgeOMHalfSat.value();
    if (half_sat <= 0.0) return 0.0;
    return cfg_SludgeOMMaxBonus.value() * a_om_kg_m2 / (a_om_kg_m2 + half_sat);
}
#endif

double Collembola_Population_Manager :: supplyCultivationFloor(bool a_shallow) const
{
    return a_shallow ? cfg_CollembolaFoodShallowMinFraction.value()
                     : cfg_CollembolaFoodCultivationMinFraction.value();
}

double Collembola_Population_Manager :: calculate_disturbance(int a_days_since_cultivation,
                                                             double a_floor) const
{
    // Linear recovery from the floor set by the last cultivation back to the undisturbed value.
    const int recovery_days = cfg_CollembolaFoodCultivationRecoveryDays.value();
    if (a_days_since_cultivation < recovery_days && recovery_days > 0) {
        const double recovery = (double)a_days_since_cultivation / (double)recovery_days;
        return a_floor + (1.0 - a_floor) * recovery;
    }
    return 1.0;
}

double Collembola_Population_Manager :: calculate_root_food_target(double a_green_biomass) const
{
    const double ref = cfg_CollembolaFoodRootRefBiomass.value();
    if (ref <= 0.0 || a_green_biomass <= 0.0) return 0.0;
    return a_green_biomass >= ref ? 1.0 : a_green_biomass / ref;
}

int Collembola_Population_Manager :: supplyRootLagDays() const
{
    return cfg_CollembolaFoodRootLagDays.value();
}

double Collembola_Population_Manager :: supplyRootFoodRate() const
{
    const int lag = cfg_CollembolaFoodRootLagDays.value();
    return lag > 1 ? 1.0 / (double)lag : 1.0;
}

/**
Farm management modifier for arable fields. Three effects are combined:
- cultivation buries surface food and breaks up fungal networks, cutting availability to a floor
  (lower for ploughing than for shallow cultivation) from which it recovers within the season;
- the growing crop feeds the soil food web through its roots, following the crop's green biomass
  with a lag (a_root_food, 0-1, kept by the cell);
- crop residue returns food to the soil, but only after it has been colonised by fungi and
  microbes, so the pulse is delayed rather than immediate.

a_days_since_cultivation and a_days_since_harvest are large when no such event has occurred. With
COLLEMBOLA_FOOD_ROOT_BONUS 0, COLLEMBOLA_FOOD_FIELD_MAX 1 and the shallow floor equal to the plough
floor, every cultivation acts as ploughing and the growing crop adds no food.
*/
double Collembola_Population_Manager :: calculate_field_availability(int a_days_since_cultivation,
                                                                    double a_cultivation_floor,
                                                                    int a_days_since_harvest,
                                                                    double a_root_food)
{
    const double disturbance = calculate_disturbance(a_days_since_cultivation, a_cultivation_floor);

    // Crop-residue pulse: nothing until the residue has been colonised, then a decaying bump.
    double residue = 0.0;
    const int lag_days   = cfg_CollembolaFoodResidueLagDays.value();
    const int decay_days = cfg_CollembolaFoodResidueDecayDays.value();
    if (a_days_since_harvest >= lag_days && decay_days > 0) {
        const int days_available = a_days_since_harvest - lag_days;
        if (days_available < decay_days) {
            const double decay = 1.0 - (double)days_available / (double)decay_days;
            residue = cfg_CollembolaFoodResiduePulse.value() * decay;
        }
    }

    // Root-derived food from the growing crop.
    const double roots = cfg_CollembolaFoodRootBonus.value() * a_root_food;

    double availability = disturbance + roots + residue;
    const double field_max = cfg_CollembolaFoodFieldMax.value();
    if (availability < 0.0) availability = 0.0;
    if (availability > field_max) availability = field_max;
    return availability;
}

/** \note Food quality by food type (Baker's yeast, fungus spores, organic matter, plant litter) is
    not modelled: ALMaSS carries no per-food-type pools to weight. */
double Collembola_Population_Manager :: calculate_food_score(double a_temperature, double a_soil_moisture,
                                                            double a_availability)
{
    double food_score = a_availability;
    //weighted by temperature
    if (a_temperature < cfg_CollembolaFoodTemperatureResponseMinTemperature.value() || a_temperature > cfg_CollembolaFoodTemperatureResponseMaxTemperature.value())
    {
        food_score *= cfg_CollembolaFoodTemperatureResponseMinScore.value();
    }
    else if (a_temperature >= cfg_CollembolaFoodTemperatureResponseMinTemperature.value() && a_temperature < cfg_CollembolaFoodTemperatureResponseOptimumTemperature.value())
    {
        food_score *= cfg_CollembolaFoodTemperatureResponseMiddleScore.value();
    }
    else
    {
        food_score *= cfg_CollembolaFoodTemperatureResponseMaxScore.value();
    }

    //weighted by soil moisture
    if(a_soil_moisture >= cfg_CollembolaFoodSoilMoistureResponseMaxSoilMoisture.value() )
    {
        food_score *= cfg_CollembolaFoodSoilMoistureResponseMinScore.value();
    }
    else if (a_soil_moisture < cfg_CollembolaFoodSoilMoistureResponseMaxSoilMoisture.value() && a_soil_moisture >= cfg_CollembolaFoodSoilMoistureResponseMinSoilMoisture.value())
    {
        food_score *= cfg_CollembolaFoodSoilMoistureResponseMiddleScore.value();
    }
    else
    {
        food_score *= cfg_CollembolaFoodSoilMoistureResponseMaxScore.value();
    }

    //food type can be added in the future when data is available
    return food_score;
}

double Collembola_Population_Manager :: calculate_lrf (double a_optimum_rate, double a_optimum_temperature, double a_max_temperature, double a_min_temperature, double a_temperature)
{
    if (a_temperature <= a_min_temperature || a_temperature >= a_max_temperature) return 0.0;
    double numerator = (a_temperature - a_max_temperature) * (a_temperature - a_min_temperature) * (a_temperature - a_min_temperature);
    double denominator = (a_optimum_temperature - a_min_temperature) * ((a_temperature - a_optimum_temperature) * (a_optimum_temperature - a_min_temperature) - (a_optimum_temperature - a_max_temperature)*(a_optimum_temperature + a_min_temperature - 2 * a_temperature));
    if (denominator == 0.0) return 0.0;
    return a_optimum_rate * (numerator / denominator);
}

double Collembola_Population_Manager :: calculate_growth_rate_eggs_temperature(double a_temperature) {
    return calculate_lrf(cfg_CollembolaEggMaxDevelopmentRate.value(), cfg_CollembolaEggOptimumDevelopmentTemperature.value(), cfg_CollembolaEggMaxDevelopmentTemperature.value(), cfg_CollembolaEggMinDevelopmentTemperature.value(), a_temperature);
}

double Collembola_Population_Manager :: calculate_growth_rate_juveniles_temperature(double a_temperature) {
    return calculate_lrf(cfg_CollembolaJuvenileMaxDevelopmentRate.value(), cfg_CollembolaJuvenileOptimumDevelopmentTemperature.value(), cfg_CollembolaJuvenileMaxDevelopmentTemperature.value(), cfg_CollembolaJuvenileMinDevelopmentTemperature.value(), a_temperature);
}

double Collembola_Population_Manager :: calculate_growth_rate_adults_temperature(double a_temperature) {
    return calculate_lrf(cfg_CollembolaAdultMaxDevelopmentRate.value(), cfg_CollembolaAdultOptimumDevelopmentTemperature.value(), cfg_CollembolaAdultMaxDevelopmentTemperature.value(), cfg_CollembolaAdultMinDevelopmentTemperature.value(), a_temperature);
}

double Collembola_Population_Manager ::calculate_growth_rate_eggs_soil_water(double a_soil_moisture)
{
    double return_growth_rate = 0.0;
    if (a_soil_moisture < cfg_CollembolaEggOptimumSoilWaterPotential.value())
    {
        return_growth_rate = cfg_CollembolaEggOptimumDevelopmentRateSoilWater.value();
    }

    else if (a_soil_moisture >= cfg_CollembolaEggOptimumSoilWaterPotential.value() && a_soil_moisture <= cfg_CollembolaEggMaxSoilWaterPotential.value())
    {
        return_growth_rate =  cfg_CollembolaEggDevelopmentSlopeSoilWater.value() * a_soil_moisture + cfg_CollembolaEggDevelopmentInterceptSoilWater.value();
    }
    else
    {
        return_growth_rate = 0.0;
    }

    return return_growth_rate;
}

double Collembola_Population_Manager :: calculate_growth_rate_juveniles_soil_water(double a_soil_moisture)
{
    double return_growth_rate = 0.0;
    if (a_soil_moisture < cfg_CollembolaJuvenileOptimumSoilWaterPotential.value())
    {
        return_growth_rate = cfg_CollembolaJuvenileOptimumDevelopmentRateSoilWater.value();
    }
    else if (a_soil_moisture >= cfg_CollembolaJuvenileOptimumSoilWaterPotential.value() && a_soil_moisture <= cfg_CollembolaJuvenileMaxSoilWaterPotential.value())
    {
        return_growth_rate =  cfg_CollembolaJuvenileDevelopmentSlopeSoilWater.value() * a_soil_moisture + cfg_CollembolaJuvenileDevelopmentInterceptSoilWater.value();
    }
    else
    {
        return_growth_rate = 0.0;
    }

    return return_growth_rate;
}

/**
The embryo develops on the yolk reserves of the egg and does not feed, so hatching is governed by
temperature and soil moisture alone. The formal model scales every stage transition by the food
score (Eq. 6); the food term is dropped here because a hungry environment cannot slow an embryo
that is not eating.
*/
double Collembola_Population_Manager :: calculate_weighted_growth_rate_eggs(double a_temperature, double a_soil_moisture, double /*a_food_availability*/)
{
    double temp_rate  = calculate_growth_rate_eggs_temperature(a_temperature);
    double soil_rate  = calculate_growth_rate_eggs_soil_water(a_soil_moisture);
    double growth_rate = (soil_rate < temp_rate) ? soil_rate : temp_rate;
    if (growth_rate < 0.0) growth_rate = 0.0;
    return growth_rate;
}

/**
Juveniles feed, moult and grow to sexual maturity, so this is the one transition that food genuinely
limits: poor food means slower growth and delayed maturity.

The rate is scaled by food AVAILABILITY, not by the full food score. The score also carries a
temperature and a soil-moisture term, and those two drivers already shape the rate through the
fitted thermal-performance and soil-water curves below; multiplying by them again would apply the
same environment twice and, at ordinary mild and moist conditions, hold development to about a
third of its literature-consistent speed.
*/
double Collembola_Population_Manager :: calculate_weighted_growth_rate_juveniles(double a_temperature, double a_soil_moisture, double a_food_availability)
{
    double temp_rate  = calculate_growth_rate_juveniles_temperature(a_temperature);
    double soil_rate  = calculate_growth_rate_juveniles_soil_water(a_soil_moisture);
    double growth_rate = (soil_rate < temp_rate) ? soil_rate : temp_rate;
    if (growth_rate < 0.0) growth_rate = 0.0;
    return a_food_availability * growth_rate;
}

/**
Constant rate_adult->post-reproduction of 0.052/day while the soil is moist enough, zero once it is
drier than the cutoff (formal model p.8, but see below on where the cutoff sits).

Drought quiescence. This transition is the senescence clock, so a rate of zero means adults stop
ageing rather than dying: past the cutoff they persist, neither developing nor -- because
calculate_daily_egg_number_soil_water() has by then collapsed to under one per cent of its maximum --
breeding, until the soil rewets. That is the quiescent state F. candida is known for.

The cutoff must sit where reproduction has actually ceased; sited earlier, adults would stop ageing
while still laying eggs, and the cell would fill with immortal breeders. The formal model could put
both at 0.096 MPa because its Eq. 15 reproduction curve reached zero there. The cutoff sits at 0.56 MPa,
where the earlier Bicho-based curve fell below one per cent of maximum; the current curve (Wang et al.
2022) falls below one per cent at 35 kPa, so laying stops well before ageing does.
*/
double Collembola_Population_Manager :: calculate_growth_rate_adults_soil_water(double a_soil_moisture)
{
    if (a_soil_moisture <= cfg_CollembolaAdultMaxSoilWaterPotential.value())
        return cfg_CollembolaAdultOptimumDevelopmentRateSoilWater.value();
    return 0.0;
}

/**
The adult transition is the senescence clock: a cohort reaching the end of it is removed, so this
rate sets adult lifespan. Scaling it by the food score, as the formal model's Eq. 6 does, makes
starving adults age more slowly and therefore live longer, which inverts the biology and, now that
food no longer limits egg-laying, would let poorly fed adults out-reproduce well fed ones. Food
affects adult survival through mortality, not through the ageing rate, so the food term is dropped.
*/
double Collembola_Population_Manager :: calculate_weighted_growth_rate_adults(double a_temperature, double a_soil_moisture, double /*a_food_availability*/)
{
    double temp_rate  = calculate_growth_rate_adults_temperature(a_temperature);
    double soil_rate  = calculate_growth_rate_adults_soil_water(a_soil_moisture);
    double growth_rate = (soil_rate < temp_rate) ? soil_rate : temp_rate;
    if (growth_rate < 0.0) growth_rate = 0.0;
    return growth_rate;
}


double Collembola_Population_Manager :: calculate_daily_egg_number_temperature(double a_temperature)
{
    return calculate_lrf(cfg_CollembolaEggMaxLaidNumberDaily.value(), cfg_CollembolaEggOptimumLaidTemperature.value(), cfg_CollembolaEggMaxLaidTemperature.value(), cfg_CollembolaEggMinLaidTemperature.value(), a_temperature);
}

/**
Egg production against soil water potential: a humped curve, the product of a wet shoulder that
rises as waterlogged soil drains and a dry shoulder that falls as the soil dries out. Peak
reproduction is at moist soil, not at saturation, and it tails off gently into drought.

This replaces the three-phase function of the formal model's Eq. 15, which was maximal at
saturation, although flooding halves reproduction, and whose linear branch returned negative egg
numbers just below its cutoff. Both shoulders here are logistic in log10(potential), so the result is
strictly positive; with the default shoulders the product peaks at 0.64 of
COLLEMBOLA_EGG_MAX_LAID_NUMBER_DAILY_SOIL_WATER (5.47 eggs adult-1 day-1) at 1.6 kPa.

Reproduction never reaches exactly zero, so it no longer marks the onset of drought quiescence on its
own. That role passes to the adult development cutoff (0.56 MPa), well past the potential at which
this curve falls below one per cent of maximum (35 kPa) -- see calculate_growth_rate_adults_soil_water().
*/
double Collembola_Population_Manager :: calculate_daily_egg_number_soil_water(double a_soil_moisture)
{
    // Water cells report 0; the floor keeps the logarithm finite and gives no reproduction there.
    const double log_psi = log10(a_soil_moisture > 1e-6 ? a_soil_moisture : 1e-6);

    const double wet_shoulder = 1.0 / (1.0 + exp(-cfg_CollembolaEggLaidFloodLogSlope.value()
                                     * (log_psi - log10(cfg_CollembolaEggLaidFloodEC50.value()))));
    const double dry_shoulder = 1.0 / (1.0 + exp( cfg_CollembolaEggLaidDroughtLogSlope.value()
                                     * (log_psi - log10(cfg_CollembolaEggLaidDroughtEC50.value()))));

    return cfg_CollembolaEggMaxLaidNumberDailySoilWater.value() * wet_shoulder * dry_shoulder;
}

double Collembola_Population_Manager :: calculate_daily_egg_number(double a_temperature, double a_soil_moisture, double /*a_food_availability*/)
{
    // Formal model Eq. 14: reproduction rate = min(temperature-driven, moisture-driven).
    // Food is NOT a factor in reproduction (it enters development via Eq. 6 only).
    double temp_egg_num  = calculate_daily_egg_number_temperature(a_temperature);
    double water_egg_num = calculate_daily_egg_number_soil_water(a_soil_moisture);
    double egg_num = (temp_egg_num < water_egg_num) ? temp_egg_num : water_egg_num;
    if (egg_num < 0.0) egg_num = 0.0; // a rate is never negative, whatever the component curves do
    return egg_num;
}

double Collembola_Population_Manager :: calculate_log_logistic_mortality(double a_variable, double a_para1, double a_para2, double a_para3)
{
    // Guard against log(0): return the lower asymptote (para1) when variable <= 0
    if (a_variable <= 0.0) return a_para1;
    return a_para1 + (1.0-a_para1) / (1.0 + exp(a_para2 * (log(a_variable) - log(a_para3))));
}

double Collembola_Population_Manager :: calculate_quadratic_mortality(double a_variable, double a_para1, double a_para2, double a_para3)
{
    return a_para1 * a_variable * a_variable + a_para2 * a_variable + a_para3;
}

double Collembola_Population_Manager :: calculate_daily_egg_mortality_temperature(double a_temperature)
{
    return calculate_log_logistic_mortality(a_temperature, cfg_CollembolaEggTemperatureMortalityFirstPara.value(), cfg_CollembolaEggTemperatureMortalitySecondPara.value(), cfg_CollembolaEggTemperatureMortalityThirdPara.value());
}

double Collembola_Population_Manager :: calculate_daily_juvenile_mortality_temperature(double a_temperature)
{
    if (a_temperature < cfg_CollembolaJuvenileTemperatureMortalityInflationTemperature.value()){
        return calculate_quadratic_mortality(a_temperature, cfg_CollembolaJuvenileTemperatureMortalityFirstPara.value(), cfg_CollembolaJuvenileTemperatureMortalitySecondPara.value(), cfg_CollembolaJuvenileTemperatureMortalityThirdPara.value());
    }

    else {
        return calculate_log_logistic_mortality(a_temperature, cfg_CollembolaJuvenileTemperatureMortalityFourthPara.value(), cfg_CollembolaJuvenileTemperatureMortalityFifthPara.value(), cfg_CollembolaJuvenileTemperatureMortalitySixthPara.value());
    }
}

double Collembola_Population_Manager :: calculate_daily_adult_mortality_temperature(double a_temperature)
{
    return calculate_log_logistic_mortality(a_temperature, cfg_CollembolaAdultTemperatureMortalityFirstPara.value(), cfg_CollembolaAdultTemperatureMortalitySecondPara.value(), cfg_CollembolaAdultTemperatureMortalityThirdPara.value());
}

double Collembola_Population_Manager :: calculate_daily_egg_mortality_soil_water(double a_soil_moisture)
{
    return calculate_log_logistic_mortality(a_soil_moisture, cfg_CollembolaEggSoilWaterMortalityFirstPara.value(), cfg_CollembolaEggSoilWaterMortalitySecondPara.value(), cfg_CollembolaEggSoilWaterMortalityThirdPara.value());
}

/**
Juvenile mortality from soil moisture. The only life-cycle experiment available (Formal Model Table 4)
showed complete survival between 0.00262 and 0.0147 MPa, and the formal model borrows the egg curve
"for drier conditions" as a conservative estimate.

Default (COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE 1): drier than 0.0147 MPa juveniles take
the adult curve. The studies that compare life stages put juveniles with adults, not with eggs (Holmstrup
2019; Kaersgaard et al. 2004; Hilligsoe & Holmstrup 2003). With the formal model's egg curve (a step at
1.34 MPa, just below the wilting plateau of about 1.58 MPa that the surface layer reaches in a dry summer)
the egg reading killed every juvenile on dry sites.

Setting 0 gives a reading close to the formal model's: drier than the safe range only, and only the drought part of the
egg curve (the curve minus its floor c, which is not a drought response). With the refitted egg curve (floor 0,
median 1.68 MPa) this is simply the egg curve.

On the wet side (at or below 0.0147 MPa) juvenile drought mortality is zero under both readings: a drought
curve does not describe waterlogging.
*/
double Collembola_Population_Manager :: calculate_daily_juvenile_mortality_soil_water(double a_soil_moisture)
{
    if (a_soil_moisture <= cfg_CollembolaJuvenileSoilWaterMortalitySecondPara.value()) return 0.0;
    if (cfg_CollembolaJuvenileSoilWaterCurve.value() == 1)
        return calculate_daily_adult_mortality_soil_water(a_soil_moisture);
    return calculate_daily_egg_mortality_soil_water(a_soil_moisture) - cfg_CollembolaEggSoilWaterMortalityFirstPara.value();
}

double Collembola_Population_Manager :: calculate_daily_adult_mortality_soil_water(double a_soil_moisture)
{
    return calculate_log_logistic_mortality(a_soil_moisture, cfg_CollembolaAdultSoilWaterMortalityFirstPara.value(), cfg_CollembolaAdultSoilWaterMortalitySecondPara.value(), cfg_CollembolaAdultSoilWaterMortalityThirdPara.value());
}

double Collembola_Population_Manager :: calculate_daily_egg_mortality(double a_temperature, double a_soil_moisture)
{
    double temp_mort  = calculate_daily_egg_mortality_temperature(a_temperature);
    double water_mort = calculate_daily_egg_mortality_soil_water(a_soil_moisture);
    return temp_mort + water_mort + cfg_CollembolaEggPredationRate.value();
}

double Collembola_Population_Manager :: calculate_daily_juvenile_mortality(double a_temperature, double a_soil_moisture)
{
    double temp_mort  = calculate_daily_juvenile_mortality_temperature(a_temperature);
    double water_mort = calculate_daily_juvenile_mortality_soil_water(a_soil_moisture);
    return temp_mort + water_mort + cfg_CollembolaJuvenilePredationRate.value();
}

double Collembola_Population_Manager :: calculate_daily_adult_mortality(double a_temperature, double a_soil_moisture)
{
    double temp_mort  = calculate_daily_adult_mortality_temperature(a_temperature);
    double water_mort = calculate_daily_adult_mortality_soil_water(a_soil_moisture);
    return temp_mort + water_mort + cfg_CollembolaAdultPredationRate.value();
}

// ============================================================================
// calNextStage — egg→juvenile→adult pipeline; adults return -1 so they die
// when dev_progress reaches 1.0 (lifespan set by adult development rate).
// ============================================================================
int Collembola_Population_Manager::calNextStage(int current_stage, double /*density*/)
{
    if (current_stage == toc_Egg)      return toc_Juvenile;
    if (current_stage == toc_Juvenile) return toc_Adult;
    return -1;
}

// Old DoFirst/DoLast replaced — logic now in updateDevelopmentSeason() + base Run().
// ============================================================================
// doSpeciesLastThing — N_ref table and the predators' prey-link output
// ============================================================================
/** \brief Normal-density table for the predator food link: written by a no-sludge Collembola run
    and read back by CollembolaPreyLink (COLLEMBOLA_PREY_NREF_FILE). Empty = not written. */
static CfgStr cfg_CollembolaNrefOutputFile("COLLEMBOLA_NREF_OUTPUT_FILE", CFG_CUSTOM, "");
/** \brief First simulation year written to the N_ref table. */
static CfgInt cfg_CollembolaNrefFirstYear("COLLEMBOLA_NREF_FIRSTYEAR", CFG_CUSTOM, 3, 0, 1000);

void Collembola_Population_Manager::doSpeciesLastThing()
{
    const std::string nref_file = cfg_CollembolaNrefOutputFile.value();
    const int year = m_TheLandscape->SupplyYearNumber();
    if (!nref_file.empty() && year >= cfg_CollembolaNrefFirstYear.value()) {
        const int nx = supplyCellNumX(), ny = supplyCellNumY();
        if (m_cell_tole.empty()) {
            // The reference is per habitat type: a single field/non-field mean would mix woodland with
            // roads and water and hand every woodland predator a permanent food bonus.
            m_cell_tole.assign(static_cast<size_t>(nx) * ny, -1);
            for (int iy = 0; iy < ny; iy++)
                for (int ix = 0; ix < nx; ix++) {
                    const SubPopulation* cell = supplySubPopulationPointer(ix, iy);
                    if (cell != nullptr)
                        m_cell_tole[static_cast<size_t>(iy) * nx + ix] = static_cast<int>(
                            m_TheLandscape->SupplyElementType(cell->Supply_m_Location_x(), cell->Supply_m_Location_y()));
                }
            std::ofstream out(nref_file);  // start the table
            out << "# Year\tDay\tTole\tDensity   (Collembola juveniles + adults per m2 by element type)\n";
        }
        std::map<int, std::pair<double, long>> today;  // type -> (sum of prey, cells)
        for (int iy = 0; iy < ny; iy++)
            for (int ix = 0; ix < nx; ix++) {
                const int t = m_cell_tole[static_cast<size_t>(iy) * nx + ix];
                if (t < 0) continue;
                const SubPopulation* cell = supplySubPopulationPointer(ix, iy);
                auto& acc = today[t];
                acc.first += cell->getNumforOneLifeStage(toc_Juvenile) + cell->getNumforOneLifeStage(toc_Adult);
                acc.second++;
            }
        const double area = supplyCellWidth() * supplyCellHeight();
        int day = m_TheLandscape->SupplyDayInYear();
        if (day > 364) day = 364;
        for (const auto& kv : today) {
            auto& v = m_nref_sum[kv.first];
            if (v.empty()) v.assign(365, 0.0);
            v[day] = kv.second.first / kv.second.second / area;
        }
        // One block per simulation year: the predators compare with the same year of the no-sludge
        // baseline, because Collembola follow the weather (in the 10-year DK_ID300 weather some years
        // carry four times the prey of others) and an all-year mean would be wrong in every year.
        if (day == 364) {
            std::ofstream out(nref_file, std::ios::app);
            for (const auto& kv : m_nref_sum)
                for (int d = 0; d < 365; d++)
                    out << year << '\t' << d << '\t' << kv.first << '\t' << kv.second[d] << '\n';
            for (auto& kv : m_nref_sum) std::fill(kv.second.begin(), kv.second.end(), 0.0);
        }
    }
    CollembolaPreyLink::FlushDaily(m_TheLandscape);
}
