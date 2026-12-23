/*
*******************************************************************************************************
Copyright (c) 2026, Xiaodong Duan, Aarhus University
All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted provided
that the following conditions are met:

Redistributions of source code must retain the above copyright notice, this list of conditions and the
following disclaimer.
Redistributions in binary form must reproduce the above copyright notice, this list of conditions and
the following disclaimer in the documentation and/or other materials provided with the distribution.
Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote
products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
********************************************************************************************************
*/
/** \file Collembola.cpp
\brief <B>Collembola cell class: daily food, mortality, reproduction and adult dispersal of one grid cell.</B>

Version of Jun. 2026, revised Oct. 2026 \n
By Xiaodong Duan \n \n
*/

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "../BatchALMaSS/ALMaSS_Setup.h"
#include "../ALMaSSDefines.h"
#include "../Landscape/ls.h"
#include "../BatchALMaSS/ALMaSS_Random.h"
#include "../BatchALMaSS/PopulationManager.h"
#include "../SubPopulation/SubPopulation.h"
#include "../SubPopulation/SubPopulation_Population_Manager.h"
#include "../Collembola/Collembola.h"
#include "../Collembola/Collembola_Population_Manager.h"
#ifdef __SEWAGE_SLUDGE
#include "../Landscape/SludgeChemTable.h"
extern CfgBool cfg_SludgeEnable;
extern CfgBool cfg_SludgeOMEnable;
#endif
// Test settings of the sensitivity analyses (Collembola_Population_Manager.cpp); all off by default.
extern CfgFloat cfg_CollembolaTestCerealFoodMult;
extern CfgFloat cfg_CollembolaFoodCerealFactor;
extern CfgFloat cfg_CollembolaFoodCerealCeiling;
extern CfgInt   cfg_CollembolaTestDepletionYear;
extern CfgInt   cfg_CollembolaTestDepletionDay;
extern CfgFloat cfg_CollembolaTestDepletionFraction;
extern CfgInt   cfg_CollembolaTestRectX0;
extern CfgInt   cfg_CollembolaTestRectX1;
extern CfgInt   cfg_CollembolaTestRectY0;
extern CfgInt   cfg_CollembolaTestRectY1;

using namespace std;

/** \brief True for the crops that get the cereal food factor: the grain cereals of
    Landscape::ClassificationVegCereal, without oilseed rape and without maize and sorghum.
    The general cereal list also holds the rape types and the generic and non-Danish maize types; the evidence
    for the factor contrasts small-grain cereals with maize (Petersen et al. 2003; Gergocs et al. 2022;
    Scheunemann et al. 2015), so maize must not get it. The Danish maize types are not in the list, so Danish
    runs are unchanged by this exclusion. */
static bool CollembolaCerealFoodCrop(Landscape* a_land, TTypesOfVegetation a_tov) {
    switch (a_tov) {
    case tov_DKWinterRape: case tov_DKOWinterRape:
    case tov_Maize: case tov_MaizeSilage: case tov_MaizeStrigling:
    case tov_PLMaize: case tov_PLMaizeSilage: case tov_NLMaize: case tov_NLMaizeSpring: case tov_UKMaize:
    case tov_DEMaize: case tov_DEMaizeSilage: case tov_DEOMaize: case tov_DEOMaizeSilage:
    case tov_PTMaize: case tov_PTMaize_Hort: case tov_PTSorghum:
        return false;
    default:
        return a_land->SupplyIsCereal2(a_tov);
    }
}

// ============================================================================
// Soil water and farm-management counters
// ============================================================================
/** Today's soil water potential of the cell, cached by BeginStep(): the landscape updates the soil water once a day,
    before the population step, and the value is read by the food score, mortality, reproduction and development. */
double Collembola::getSoilWater() const
{
    return m_soil_water;
}

/**
A cell is soil habitat, and so a dispersal destination, if its element type carries Collembola food
(Collembola_Population_Manager::calculate_habitat_availability() > 0): woodland and woody edges, permanent
grassland and margins, fields, verges and tracks. Sealed surfaces, water and other types are not.

The base class SubPopulation::calSuitability() keeps a cell suitable only if its element or crop is in the
host-plant lists read by SubPopulation_Population_Manager::readHosts(), a rule written for the aphid models.
The Collembola manager reads no host file, so under that rule every cell was unsuitable from the first morning and
Collembola::doMovement() never found a neighbour. The element type of a cell does not change during a run, so the
value is the same every day; it is written only if it differs, because neighbouring threads read it.
*/
void Collembola::calSuitability()
{
    Collembola_Population_Manager* mgr = static_cast<Collembola_Population_Manager*>(m_OurPopulationManager);
    const double suitable = mgr->calculate_habitat_availability(
        m_OurLandscape->SupplyElementType(m_Location_x, m_Location_y)) > 0.0 ? 1.0 : 0.0;
    if (*m_suitability != suitable) *m_suitability = suitable;
}

/**
Ages the days-since-cultivation and days-since-harvest counters by one and resets them on today's farm events
(the landscape reports only the current day's events). Ploughing types (autumn, spring, winter, summer, stubble,
deep plough and the heavy cultivator aggregate) reset the cultivation floor to COLLEMBOLA_FOOD_CULTIVATION_MIN_FRACTION;
shallow cultivation (stubble cultivator, harrows, preseeding cultivator, bed forming, hilling up) to
COLLEMBOLA_FOOD_SHALLOW_MIN_FRACTION, but only if that leaves less food than the field has at the time;
harvest and straw chopping start the residue pulse. Other farm events have no effect on food. An insecticide or
biocide spray sets the cell's spray flag for today's mortality (COLLEMBOLA_INSECTICIDE_MORTALITY, doMortality()).
*/
void Collembola::updateManagementCounters()
{
    const Collembola_Population_Manager* mgr =
        static_cast<const Collembola_Population_Manager*>(m_OurPopulationManager);
    if (m_days_since_cultivation < 9999) m_days_since_cultivation++;
    if (m_days_since_harvest     < 9999) m_days_since_harvest++;
    m_insecticide_today = false;

    // SupplyLastTreatment only reports the events of the current day: the landscape clears the
    // list on every Tick. Walk today's events and reset the relevant counter when one is seen.
    int index = 0;
    FarmToDo event;
    while ((event = static_cast<FarmToDo>(
                m_OurLandscape->SupplyLastTreatment(m_Location_x, m_Location_y, &index)))
           != sleep_all_day)
    {
        switch (event) {
            // Ploughing inverts the soil: the full knock-down.
            case autumn_plough:
            case spring_plough:
            case autumn_or_spring_plough:
            case deep_ploughing:
            case stubble_plough:
            case winter_plough:
            case summer_plough:
            case heavy_cultivator_aggregate: // deep tine, about as a plough over 0-32 cm (Petersen 2002)
                m_days_since_cultivation = 0;
                m_cultivation_floor = mgr->supplyCultivationFloor(false);
                // Inversion (or deep tine loosening) breaks up the living roots: root-derived food starts again
                // from the new crop.
                m_root_food = 0.0;
                m_root_hold_days = 0;
                break;
            // Shallow, non-inverting cultivation: a milder knock-down, and only if it leaves less food
            // than the field has now (a harrowing soon after ploughing does not undo the plough).
            case stubble_cultivator_heavy:
            case autumn_harrow:
            case spring_harrow:
            case stubble_harrowing:
            case shallow_harrow:
            case preseeding_cultivator:
            case preseeding_cultivator_sow:
            case summer_harrow:
            // Bed forming and hilling up rework the topsoil of row crops like a harrow. Row cultivation
            // (inter-row hoeing) and strigling (tine weeding) move only the top centimetres or the inter-rows; with no
            // measurement of their effect on springtail food they are not counted.
            case bed_forming:
            case hilling_up: {
                const double floor = mgr->supplyCultivationFloor(true);
                if (floor < mgr->calculate_disturbance(m_days_since_cultivation, m_cultivation_floor)) {
                    m_days_since_cultivation = 0;
                    m_cultivation_floor = floor;
                }
                break;
            }
            case harvest:
            case straw_chopping:
                m_days_since_harvest = 0;
                break;
            // Cutting, mowing and grazing remove shoots, not roots: root food is held for one root-food lag
            // (COLLEMBOLA_FOOD_ROOT_LAG_DAYS) instead of following the drop in green biomass. Not for a
            // grain cereal, where a cut (whole-crop silage) ends the crop.
            // Swathing and topping cut the shoots like a mowing. cattle_out/pigs_out are recorded on every grazing
            // day, so on a grazed field the hold lasts the whole grazing season plus one lag: grazing keeps the
            // sward short but the roots alive.
            case cut_to_hay:
            case cut_to_silage:
            case mow:
            case swathing:
            case topping:
            case cattle_out:
            case cattle_out_low:
            case pigs_out:
                if (!m_OurLandscape->SupplyIsCereal2(m_OurLandscape->SupplyVegType(m_Location_x, m_Location_y)))
                    m_root_hold_days = mgr->supplyRootLagDays();
                break;
            // An insecticide spray: today's kill of juveniles and adults (COLLEMBOLA_INSECTICIDE_MORTALITY).
            case insecticide_treat:
            case syninsecticide_treat:
            case biocide:
                m_insecticide_today = true;
                break;
            default:
                break;
        }
    }
}

/**
Food availability A for today: the habitat level (Collembola_Population_Manager::calculate_habitat_availability()),
times, on arable fields, the farm-management modifier M = D + b_root G + R capped at COLLEMBOLA_FOOD_FIELD_MAX
(cultivation recovery D, lagged root food G, residue pulse R; Collembola_Population_Manager::calculate_field_availability()).
G follows the crop's green biomass relative to COLLEMBOLA_FOOD_ROOT_REF_BIOMASS with a first-order lag of
COLLEMBOLA_FOOD_ROOT_LAG_DAYS. The food score (A x temperature and soil-moisture steps) is stored for the
dispersal trigger.
*/
void Collembola::BeginStep()
{
    Collembola_Population_Manager* mgr =
        static_cast<Collembola_Population_Manager*>(m_OurPopulationManager);

    // One lookup per day (the van Genuchten inversion is about a tenth of the run time when repeated per use).
    m_soil_water = m_OurLandscape->SupplySoilWaterPotential(m_Location_x, m_Location_y);

    // Test only (recovery after local loss): one-off removal from the field cells of the test rectangle.
    if (m_farm_flag && cfg_CollembolaTestDepletionYear.value() >= 0
        && m_OurLandscape->SupplyYearNumber() == cfg_CollembolaTestDepletionYear.value()
        && m_OurLandscape->SupplyDayInYear() == cfg_CollembolaTestDepletionDay.value()
        && m_Location_x >= cfg_CollembolaTestRectX0.value() && m_Location_x < cfg_CollembolaTestRectX1.value()
        && m_Location_y >= cfg_CollembolaTestRectY0.value() && m_Location_y < cfg_CollembolaTestRectY1.value())
        scaleBySurvival(1.0 - cfg_CollembolaTestDepletionFraction.value());

    // Food availability: a habitat base level, reduced on fields by recent farm management.
    const TTypesOfLandscapeElement tole =
        m_OurLandscape->SupplyElementType(m_Location_x, m_Location_y);
    double availability = mgr->calculate_habitat_availability(tole);

    if (m_farm_flag) {
        updateManagementCounters();
        // Root-derived food follows the crop's green biomass with a first-order lag.
        const double target = mgr->calculate_root_food_target(
            m_OurLandscape->SupplyGreenBiomass(m_Location_x, m_Location_y));
        if (!(m_root_hold_days > 0 && target < m_root_food))
            m_root_food += mgr->supplyRootFoodRate() * (target - m_root_food);
        if (m_root_hold_days > 0) --m_root_hold_days;
        availability *= mgr->calculate_field_availability(m_days_since_cultivation, m_cultivation_floor,
                                                          m_days_since_harvest, m_root_food);
        // Cereal food factor (times the test multiplier, 1 by default): food under grain cereals (not rape, not maize or
        // sorghum; CollembolaCerealFoodCrop), at most the woodland level.
        const double cereal_mult = cfg_CollembolaFoodCerealFactor.value() * cfg_CollembolaTestCerealFoodMult.value();
        if (cereal_mult != 1.0) {
            const TTypesOfVegetation tov = m_OurLandscape->SupplyVegType(m_Location_x, m_Location_y);
            if (CollembolaCerealFoodCrop(m_OurLandscape, tov)) {
                const double cap = cfg_CollembolaFoodCerealCeiling.value() >= 0.0 ? cfg_CollembolaFoodCerealCeiling.value()
                                       : mgr->calculate_habitat_availability(tole_DeciduousForest);
                const double ceiling = std::max(availability, cap);
                availability = std::min(availability * cereal_mult, ceiling);
            }
        }
    }

#ifdef __SEWAGE_SLUDGE
    // Sludge organic matter is a food subsidy, and it enters exactly where the crop-residue pulse
    // does: through food availability, and so into development, carrying capacity and the food
    // score alike. An earlier version routed it into carrying capacity only, to keep development
    // from exceeding the fitted curves. That fear did not hold: the fitted maximum corresponds to
    // availability 1.0 (woodland), a field starts at 0.5, and the bonus adds at most
    // SLUDGE_OM_MAX_BONUS (0.3), so a sludged field stays below the ceiling. The cap at 1.0 below
    // keeps that true if the bonus is ever calibrated above 0.5.
    //
    // It also mattered for the result. Field data (Petersen et al. 2003, Askov) show sludge
    // raising Collembola within three years, while a capacity-only route acts only when a cell
    // is near its ceiling, which in the model is late summer at most.
    if (m_farm_flag && cfg_SludgeOMEnable.value()) {
        const double om = m_OurLandscape->SupplySludgeOM(m_Location_x, m_Location_y);
        if (om > 0.0) {
            availability += mgr->calculate_field_om_bonus(om);
            if (availability > 1.0) availability = 1.0;
        }
    }
#endif

    m_food_availability = availability;
    m_food_score       = mgr->calculate_food_score(mgr->supplyDailyTemperature(), getSoilWater(),
                                                    availability);

#ifdef __SEWAGE_SLUDGE
    // Take up contaminant from the element under this cell and let what is already carried
    // depurate. Two rates, deliberately distinct: uptake is the fraction of the environmental load
    // transferred per day, elimination is the animal's own depuration, which has nothing to do with
    // the chemical's half life in soil.
    //
    // Both rates are placeholders. There is no Folsomia candida internal concentration data to fit
    // them against, which is exactly why this is a threshold model and not a TKTD one; treat any
    // resulting mortality as plumbing until they are calibrated.
    //
    // The whole vector is fetched in one call rather than asking per chemical, so this costs one
    // polygon lookup per cell per day instead of one per chemical, and the common case of a cell
    // that has never been exposed costs a single test on an empty vector.
    if (cfg_SludgeEnable.value()) {
        const std::vector<double>& env =
            m_OurLandscape->SupplySludgeAll(m_Location_x, m_Location_y);
        // Retention every day the cell carries a burden, uptake only where the soil carries sludge, so that a
        // burden brought in by dispersers, or left after the soil load has decayed, clears.
        const double elim = cfg_CollembolaSludgeElimRate.value();
        if (!m_sludge_burden.empty()) {
            double largest = 0.0;
            for (double& b : m_sludge_burden) { b *= elim; largest = std::max(largest, b); }
            if (largest < 1e-15) m_sludge_burden.clear();   // cleared: the cell counts as unexposed again
        }
        if (!env.empty()) {
            if (m_sludge_burden.size() < env.size()) m_sludge_burden.resize(env.size(), 0.0);
            const double uptake = cfg_CollembolaSludgeUptakeRate.value();
            for (size_t c = 0; c < env.size(); ++c) m_sludge_burden[c] += env[c] * uptake;
        }
        // Species-specific toxic units: the burden as a soil-equivalent
        // concentration divided by Collembola's own EC50 (reproduction) and LC50 (survival).
        if (SludgeSpeciesTox::IsSpeciesMode() && !m_sludge_burden.empty()) {
            const double per_kg = 1.0 / SludgeChemTable::SoilKgPerM2();
            double tuR = 0.0, tuS = 0.0;
            for (size_t c = 0; c < m_sludge_burden.size(); ++c) {
                const double conc = m_sludge_burden[c] * per_kg;
                tuR += conc * SludgeSpeciesTox::InvR(stox_Collembola, (int)c);
                tuS += conc * SludgeSpeciesTox::InvS(stox_Collembola, (int)c);
            }
            m_tuR = tuR;
            m_tuS = tuS;
        }
        else if (SludgeSpeciesTox::IsSpeciesMode()) {
            m_tuR = 0.0;   // no burden (never exposed, or cleared): no toxic units
            m_tuS = 0.0;
        }
    }
#endif
}

Collembola::Collembola(int p_x, int p_y, Landscape* p_L,
                       SubPopulation_Population_Manager* p_NPM,
                       bool a_empty_flag, int a_index_x, int a_index_y,
                       double* p_suitability, double* p_weight_density,
                       bool a_farm_flag)
    : SubPopulation(p_x, p_y, p_L, p_NPM,
                    a_empty_flag, a_index_x, a_index_y,
                    p_suitability, p_weight_density,
                    -1, 999, tole_Foobar, tole_Foobar, a_farm_flag)
{}

// ============================================================================
// Mortality: replaces the base-class doMortality(); temperature, soil water, predation and competition
// ============================================================================
/**
Carrying capacity K = COLLEMBOLA_COMPETITION_CAPACITY x food availability (animals per m2). Carrying capacity
is therefore never written down per habitat; it follows from the food model, so a woodland-edge cell carries
twice what an undisturbed bare field can and several times a freshly ploughed one.
*/
double Collembola::supplyCarryingCapacity() const
{
    return cfg_CollembolaCompetitionCapacity.value() * m_food_availability;
}

#ifdef __SEWAGE_SLUDGE
/**
Collapse the per chemical body burden to a single dimensionless number by dividing each chemical by
its own soil PNEC and summing. This is the one place the chemicals are combined, and it is done with
an explicit weighting for a reason: the loads span five orders of magnitude, from hundreds of mg/m2
of LAS down to thousandths for PFOS, so no single absolute threshold could be meaningful across
them, whereas a toxic unit sum is commensurable and directly comparable to the Danish assessment.

This is also where the areal load becomes a soil concentration, and therefore where the mixing depth
and bulk density assumption is made. Storage deliberately keeps mg/m2 all the way to this point so
the assumption appears once, visibly, where it is used, instead of being baked into every stored
number. The scaler folds depth, density and PNEC together at table load, so this loop is one
multiply and add per chemical. A chemical with no published PNEC has a scaler of zero and so drops
out of the sum rather than contributing a meaningless term.
*/
double Collembola::supplySludgeToxicUnits() const
{
    if (m_sludge_burden.empty()) return 0.0;
    double TU = 0.0;
    const int n = (int)m_sludge_burden.size();
    for (int c = 0; c < n; ++c) TU += m_sludge_burden[c] * SludgeChemTable::ToxicUnitPerLoad(c);
    return TU;
}
#endif

/**
Competition (starvation) mortality from crowding: m = s (N/K - 1) for N > K, 0 otherwise, capped at 1, with
N the density of juveniles and adults in the cell (animals per m2; eggs excluded, so that K is a density of the
animals that feed and that extraction recovers), K from supplyCarryingCapacity() and
s = COLLEMBOLA_COMPETITION_STRENGTH. A cell with no food (K = 0) gets the full strength s. Applied to
juveniles and adults only (Collembola::doMortality()): an egg does not feed and so does not compete.
*/
double Collembola::calCellRelatedMortalityWeight()
{
    const double capacity = supplyCarryingCapacity();
    if (capacity <= 0.0) return cfg_CollembolaCompetitionStrength.value();

    const double density = (m_stage_population[toc_Juvenile] + m_stage_population[toc_Adult]) / m_cell_size;
    const double overshoot = density / capacity - 1.0;
    if (overshoot <= 0.0) return 0.0;

    double mort = cfg_CollembolaCompetitionStrength.value() * overshoot;
    if (mort > 1.0) mort = 1.0;
    return mort;
}

/**
Daily mortality of each stage, the sum of four rates applied as one fraction of every cohort:
- temperature (cached for the landscape by Collembola_Population_Manager::updateMortalityRates());
- soil water of this cell (stage-specific curves);
- predation (constant per stage);
- competition (juveniles and adults; calCellRelatedMortalityWeight()).
On the day an insecticide or biocide spray reaches a field cell, COLLEMBOLA_INSECTICIDE_MORTALITY is added to the
juvenile and adult rates (default 0: off).

The summed rate is clamped to [0, max_rate] for juveniles and adults, where max_rate is
SUBPOPU_MAX_MORTALITY_RATE (0.95) in a cell of suitability 1 and 1 - suitability otherwise (so 1.0 at
suitability 0); egg rates are not capped. A stage with fewer than SUBPOPU_MIN_CELL_POPULATION animals in the
cell (1 per 100 m2) is removed before its mortality is applied, except adults that arrived by dispersal today
(they would otherwise be removed on arrival in an empty cell).
*/
void Collembola::doMortality()
{
    Collembola_Population_Manager* mgr =
        static_cast<Collembola_Population_Manager*>(m_OurPopulationManager);

    const double sw = getSoilWater();
    const double temp_rates[toc_count] = {
        mgr->supplyBaseMortalityRate(toc_Egg),
        mgr->supplyBaseMortalityRate(toc_Juvenile),
        mgr->supplyBaseMortalityRate(toc_Adult)
    };
    double sw_rates[toc_count] = {
        mgr->calculate_daily_egg_mortality_soil_water(sw)      + cfg_CollembolaEggPredationRate.value(),
        mgr->calculate_daily_juvenile_mortality_soil_water(sw)  + cfg_CollembolaJuvenilePredationRate.value(),
        mgr->calculate_daily_adult_mortality_soil_water(sw)     + cfg_CollembolaAdultPredationRate.value()
    };
    // Implicit drought refuge (off at fraction 0): a fraction r of each stage takes the drought response at the
    // refuge potential min(sw, cap) instead of the bulk potential. Predation is unchanged.
    const double refuge = cfg_CollembolaDroughtRefugeFraction.value();
    if (refuge > 0.0 && sw > cfg_CollembolaDroughtRefugeCap.value()) {
        const double sw_ref = cfg_CollembolaDroughtRefugeCap.value();
        sw_rates[toc_Egg]      = (1.0 - refuge) * mgr->calculate_daily_egg_mortality_soil_water(sw)
                                 + refuge * mgr->calculate_daily_egg_mortality_soil_water(sw_ref) + cfg_CollembolaEggPredationRate.value();
        sw_rates[toc_Juvenile] = (1.0 - refuge) * mgr->calculate_daily_juvenile_mortality_soil_water(sw)
                                 + refuge * mgr->calculate_daily_juvenile_mortality_soil_water(sw_ref) + cfg_CollembolaJuvenilePredationRate.value();
        sw_rates[toc_Adult]    = (1.0 - refuge) * mgr->calculate_daily_adult_mortality_soil_water(sw)
                                 + refuge * mgr->calculate_daily_adult_mortality_soil_water(sw_ref) + cfg_CollembolaAdultPredationRate.value();
    }

    // Crowding beyond what the cell's food can support. Computed once: it does not vary by stage.
    const double competition = calCellRelatedMortalityWeight();

    const double current_suitability = *m_suitability;
    const double max_rate = (current_suitability >= 1.0)
        ? cfg_SubPopuMaxMortalityRate.value()
        : std::max(cfg_SubPopuMaxMortalityRate.value(), 1.0 - current_suitability);

#ifdef __SEWAGE_SLUDGE
    // Sludge joins the additive stack as one more mortality term. Above the threshold the rate
    // climbs in proportion to the excess, which is the simple threshold response this module was
    // asked for rather than a damage or hazard model.
    double sludge_rate = 0.0;
    if (cfg_SludgeEnable.value()) {
        if (SludgeSpeciesTox::IsSpeciesMode()) {
            // Survival effect of the mixture, log-logistic in TU_S, as a daily hazard
            sludge_rate = SludgeSpeciesTox::DailyHazard(stox_Collembola, m_tuS);
        }
        else {
            const double TU = supplySludgeToxicUnits();
            const double threshold = cfg_CollembolaSludgeThreshold.value();
            if (TU > threshold) sludge_rate = cfg_CollembolaSludgeSlope.value() * (TU - threshold);
        }
    }
#endif

    // An insecticide spray today: one more additive term, the fraction killed (eggs unaffected).
    const double insecticide_rate = m_insecticide_today ? cfg_CollembolaInsecticideMortality.value() : 0.0;

    const bool arrivals = m_received_dispersers;
    m_received_dispersers = false;
    for (int s = 0; s < toc_count; s++) {
        if (m_stage_population[s] <= 0.0) continue;
        // Below one animal a stage is removed, except adults that arrived since the last mortality step:
        // otherwise every arrival of less than one animal per cell would be deleted next morning and emptied cells
        // could only be recolonised from neighbours holding more than 8 000 adults per cell.
        if (m_stage_population[s] < cfg_SubPopuMinCellPopulation.value()
            && !(s == toc_Adult && arrivals)) {
            removeLifeStage(s);
            continue;
        }
        double rate = temp_rates[s] + sw_rates[s];
        if (s != toc_Egg) rate += competition; // eggs neither feed nor compete
        if (s != toc_Egg && insecticide_rate > 0.0) rate += insecticide_rate;
#ifdef __SEWAGE_SLUDGE
        // Eggs lie in the soil and so are exposed on the face of it, but whether a chorionated egg
        // actually takes up a soil contaminant is a biological question nobody has answered for
        // this species, so it is a config rather than an assumption buried in the code. Note the
        // stage rates are clamped to max_rate below for everything but eggs, which means a large
        // burden can saturate silently; the debug counter records when that happens.
        if (s != toc_Egg || cfg_CollembolaSludgeEggsExposed.value()) rate += sludge_rate;
#endif
        if (rate < 0.0) rate = 0.0;
        if (s != 0 && rate > max_rate) rate = max_rate;
        if (rate <= 0.0) continue;
        applyMortality(s, rate);
    }
}

// ============================================================================
// Reproduction: adults produce eggs based on the daily egg number from the manager
// ============================================================================
/**
New eggs = adults in the cell x eggs per adult per day, the minimum of the temperature (CTMI) and soil-water
(two-shoulder) responses. All of today's eggs form one new egg cohort with zero development progress. The
food score is passed but not used: food does not limit egg laying.
*/
void Collembola::doReproduction()
{
    Collembola_Population_Manager* mgr =
        static_cast<Collembola_Population_Manager*>(m_OurPopulationManager);

    const double adult_num = m_stage_population[toc_Adult];
    if (adult_num <= 0.0) return;

    const double temp       = mgr->supplyDailyTemperature();
    const double soil_water = getSoilWater();
    const double eggs_per_adult = mgr->getDailyEggNumber(temp, soil_water, m_food_score);
    if (eggs_per_adult <= 0.0) return;

    double new_eggs = adult_num * eggs_per_adult;
#ifdef __SEWAGE_SLUDGE
    // Reproduction effect of the mixture, log-logistic in TU_R
    if (SludgeSpeciesTox::IsSpeciesMode() && m_tuR > 0.0)
        new_eggs *= SludgeSpeciesTox::ReproFactor(stox_Collembola, m_tuR);
#endif
    addToCohort(toc_Egg, new_eggs, 0.0, 0.0, 1.0);
}

// ============================================================================
// Movement: adults leave a cell that is too crowded for its food or too poor to feed them.
// ============================================================================
/**
Adult dispersal, phase 1. Only adults disperse; juveniles are sedentary. Triggered when the cell's density exceeds
COLLEMBOLA_DISPERSAL_CAPACITY_FRACTION x K (crowding) or its food score is below
COLLEMBOLA_FOOD_SCORE_DISPERSAL_THRESHOLD (food shortage). COLLEMBOLA_ADULT_DISPERSAL_FRACTION of every adult cohort
is then removed into this cell's outbox, to be split equally among the neighbouring cells (of the eight) that are
soil habitat. Delivery happens after every cell has stepped (Collembola_Population_Manager::deliverDispersers()),
so the result does not depend on the order of cells or on threads.

The formal model triggers crowding-driven dispersal at a fixed 1e5 adults per m2, a figure that assumed an
unbounded population. Competition mortality holds the population near its capacity (COLLEMBOLA_COMPETITION_CAPACITY
at full food), so a fixed 1e5 could never be reached; the trigger is therefore a fraction of the cell's own capacity, which comes
from the same food model as the competition mortality.
*/
void Collembola::doMovement()
{
    const double adult_num = m_stage_population[toc_Adult];
    if (adult_num <= 0.0) return;

    Collembola_Population_Manager* mgr =
        static_cast<Collembola_Population_Manager*>(m_OurPopulationManager);

    // Juveniles and adults per m2, as in the competition mortality (eggs excluded).
    const double density_per_m2 = (m_stage_population[toc_Juvenile] + m_stage_population[toc_Adult]) / m_cell_size;
    const double capacity       = supplyCarryingCapacity();
    const bool density_trigger  = (capacity > 0.0)
        && (density_per_m2 > cfg_CollembolaDispersalCapacityFraction.value() * capacity);
    const bool food_trigger     = m_food_score < cfg_CollembolaFoodScoreDispersalThreshold.value();

    if (!density_trigger && !food_trigger) return;
    m_dispersal_trigger = (density_trigger ? 1 : 0) + (food_trigger ? 2 : 0);

    // Count the suitable neighbours; the same test, in the same order, is used on delivery.
    const int ix = m_index_x;
    const int iy = m_index_y;
    int targets = 0;
    for (int ni = ix - 1; ni <= ix + 1; ni++) {
        if (ni < 0 || ni >= mgr->supplyCellNumX()) continue;
        for (int nj = iy - 1; nj <= iy + 1; nj++) {
            if (nj == iy && ni == ix) continue;
            if (nj < 0 || nj >= mgr->supplyCellNumY()) continue;
            if (mgr->getSuitabilityInCell(ni, nj) <= 0.0) continue;
            targets++;
        }
    }
    if (targets == 0) return;

    // extractFraction() updates this cell's totals; the animals wait in the outbox until delivery.
    m_dispersers = extractFraction(toc_Adult, cfg_CollembolaAdultDispersalFraction.value());
    if (m_dispersers.empty()) return;
    m_disperser_targets = targets;
#ifdef __SEWAGE_SLUDGE
    m_disperser_burden = m_sludge_burden;
#endif
}

/**
Adds this cell's share of a neighbour's dispersers: each of the source's outbox cohorts, scaled by 1/n (n = number
of suitable neighbours the source counted). With the sewage-sludge build, the arrivals carry the source's body
burden at departure; the cell's burden becomes the abundance-weighted mean of its own and the arrivals'.
*/
void Collembola::receiveDispersersFrom(const Collembola& a_source)
{
    if (a_source.m_disperser_targets <= 0) return;
    m_received_dispersers = true;
    const double share = 1.0 / static_cast<double>(a_source.m_disperser_targets);
#ifdef __SEWAGE_SLUDGE
    double incoming = 0.0;
    for (const Cohort& c : a_source.m_dispersers) incoming += c.population * share;
    const double resident = m_whole_population_in_cell;
    if (incoming > 0.0 && (!m_sludge_burden.empty() || !a_source.m_disperser_burden.empty())) {
        const size_t n = std::max(m_sludge_burden.size(), a_source.m_disperser_burden.size());
        if (m_sludge_burden.size() < n) m_sludge_burden.resize(n, 0.0);
        for (size_t c = 0; c < n; ++c) {
            const double carried = c < a_source.m_disperser_burden.size() ? a_source.m_disperser_burden[c] : 0.0;
            m_sludge_burden[c] = (resident * m_sludge_burden[c] + incoming * carried) / (resident + incoming);
        }
    }
#endif
    addCohortsFromCell(toc_Adult, a_source.m_dispersers, share);
}

/**
Merges the adult cohorts of this cell whose development progress lies within COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE of
each other (the rule of CohortList::mergeSimilar(), with a run merge instead of a full sort). Called once per receiving cell
after all of the day's arrivals, so kept cohorts are more than the tolerance apart and a cell holds at most about
1/tolerance + 1 adult cohorts. Without it, arrivals from up to eight neighbours add new cohorts every day.
*/
void Collembola::mergeAdultCohorts()
{
    std::vector<Cohort>& v = getCohortList(toc_Adult).getCohorts();
    const size_t n = v.size();
    if (n > 1) {
        // The list is a few ascending runs: the residents (kept sorted by the last merge; development adds the same
        // increment to every cohort of the cell), each neighbour's arrivals, and new adults appended at progress 0.
        // Merging the runs is linear per pass, where a full sort of the whole list was a third of the run time.
        const auto by_progress = [](const Cohort& a, const Cohort& b) { return a.dev_progress < b.dev_progress; };
        std::vector<size_t> runs{0};
        for (size_t i = 1; i < n; ++i)
            if (v[i].dev_progress < v[i - 1].dev_progress) runs.push_back(i);
        runs.push_back(n);
        while (runs.size() > 2) {
            std::vector<size_t> next{0};
            size_t k = 0;
            for (; k + 2 < runs.size(); k += 2) {
                std::inplace_merge(v.begin() + runs[k], v.begin() + runs[k + 1], v.begin() + runs[k + 2], by_progress);
                next.push_back(runs[k + 2]);
            }
            if (k + 1 < runs.size()) next.push_back(runs[k + 1]);
            runs.swap(next);
        }
        // Then the same sequential merge as CohortList::mergeSimilar(): a cohort within the tolerance of the last kept
        // one is merged into it (population-weighted progress), in place.
        const double tol = cfg_CollembolaDispersalMergeTolerance.value();
        size_t w = 0;
        for (size_t i = 1; i < n; ++i) {
            Cohort& last = v[w];
            const Cohort& cur = v[i];
            if (cur.dev_progress - last.dev_progress <= tol) {
                const double combined = last.population + cur.population;
                if (combined > 0.0) {
                    last.dev_progress   = (last.dev_progress * last.population + cur.dev_progress * cur.population) / combined;
                    last.accumulated_dd = (last.accumulated_dd * last.population + cur.accumulated_dd * cur.population) / combined;
                }
                last.population = combined;
            } else {
                v[++w] = cur;
            }
        }
        v.erase(v.begin() + (w + 1), v.end());
        // erase() keeps the capacity of the pre-merge list (residents plus up to eight neighbours' arrivals); with about a
        // million cells that held 20 GB, so the spare capacity is released.
        if (v.capacity() > 2 * v.size() + 16) v.shrink_to_fit();
    }
    getCohortList(toc_Adult).purgeEmpty();   // refresh the list's cached total
    recomputeTotals();
}

void Collembola::clearDispersers()
{
    std::vector<Cohort>().swap(m_dispersers);   // release the memory, not only the contents
    m_disperser_targets = 0;
    m_dispersal_trigger = 0;
#ifdef __SEWAGE_SLUDGE
    std::vector<double>().swap(m_disperser_burden);
#endif
}
