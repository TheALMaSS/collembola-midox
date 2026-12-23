/*
*******************************************************************************************************
Copyright (c) 2021, Xiaodong Duan, Aarhus University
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
/** \file SubPopulation.cpp
\brief <B>The main source code for subpopulation base class (cohort-based)</B>

Version of Jun. 2026 \n
By Xiaodong Duan \n \n
*/

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include "../BatchALMaSS/ALMaSS_Setup.h"
#include "../ALMaSSDefines.h"
#include "../Landscape/ls.h"
#include "../BatchALMaSS/PopulationManager.h"
#include "../SubPopulation/SubPopulation.h"
#include "../SubPopulation/SubPopulation_Population_Manager.h"
#include "../BatchALMaSS/ALMaSS_Random.h"

extern MapErrorMsg* g_msg;
using namespace std;

// ============================================================================
// Config variables
// ============================================================================
CfgFloat cfg_SubPopuMaxMortalityRate      ("SUBPOPU_MAX_MORTALITY_RATE",       CFG_CUSTOM, 0.95);
CfgFloat cfg_SubPopuMinPopulationThreshold("SUBPOPU_MIN_POPULATION_THRESHOLD", CFG_CUSTOM, 1e-6);
CfgFloat cfg_SubPopuMinCellPopulation     ("SUBPOPU_MIN_CELL_POPULATION",      CFG_CUSTOM, 1.0);
CfgInt   cfg_SubPopuNumWindDirections     ("SUBPOPU_NUM_WIND_DIRECTIONS",       CFG_CUSTOM, 8);
CfgInt   cfg_SubPopuLocalMoveKernelSize   ("SUBPOPU_LOCAL_MOVE_KERNEL_SIZE",    CFG_CUSTOM, 3);

double SubPopulation::m_cell_size = 1.0;

// ============================================================================
// Constructor
// ============================================================================
SubPopulation::SubPopulation(int p_x, int p_y, Landscape* p_L,
                             SubPopulation_Population_Manager* p_NPM,
                             bool a_empty_flag, int a_index_x, int a_index_y,
                             double* p_suitability, double* p_weight_density,
                             int number, int a_SpeciesID,
                             TTypesOfLandscapeElement p_winter_landscape_host,
                             TTypesOfLandscapeElement p_summer_landscape_host,
                             bool p_farm_flag)
    : TAnimal(p_x, p_y)
{
    m_OurPopulationManager = p_NPM;
    m_SpeciesID            = a_SpeciesID;
    m_empty_cell           = a_empty_flag;
    m_popu_density         = p_weight_density;
    m_suitability          = p_suitability;
    m_index_x              = a_index_x;
    m_index_y              = a_index_y;
    // G_RNG_MODE 1: identity of this cell for keyed random numbers, from the manager's species code and the cell, so the
    // cell's draws do not depend on threads or on other cells. Unused in mode 0.
    SetRngIdFounder(p_NPM->m_rng_cell_species,
                    (static_cast<uint64_t>(static_cast<uint32_t>(a_index_y)) << 32) | static_cast<uint32_t>(a_index_x));
    m_Location_x           = p_x;
    m_Location_y           = p_y;
    m_winter_landscape_host = p_winter_landscape_host;
    m_summer_landscape_host = p_summer_landscape_host;
    m_farm_flag             = p_farm_flag;
    m_landing_local_move_flag = false;
    m_weight_biomass        = 1.0;

    const int num_stages = m_OurPopulationManager->supplyLifeStageNum();
    m_cohort_lists.resize(num_stages);
    m_stage_population.assign(num_stages, 0.0);
    m_whole_population_in_cell = 0.0;
}

// ============================================================================
// Population management
// ============================================================================
void SubPopulation::addToCohort(int stage, double population, double dev_progress,
                                double accumulated_dd, double dev_threshold, int calendar_age, int tag)
{
    if (population <= 0.0) return;
    m_cohort_lists[stage].add(population, dev_progress, accumulated_dd, dev_threshold, calendar_age,
                              m_OurPopulationManager->mergeIdenticalCohorts(), tag);
    m_stage_population[stage]  += population;
    m_whole_population_in_cell += population;
}

void SubPopulation::removeLifeStage(int stage)
{
    const double removed = m_stage_population[stage];
    m_cohort_lists[stage].clear();
    m_stage_population[stage] = 0.0;
    m_whole_population_in_cell -= removed;
    if (m_whole_population_in_cell < 0.0) m_whole_population_in_cell = 0.0;
}

void SubPopulation::applyMortality(int stage, double mortality_rate)
{
    const double before = m_stage_population[stage];
    m_cohort_lists[stage].applyMortality(mortality_rate);
    const double after = m_cohort_lists[stage].getTotalPopulation();
    const double delta = before - after;
    m_stage_population[stage] = after;
    m_whole_population_in_cell -= delta;
    if (m_whole_population_in_cell < 0.0) m_whole_population_in_cell = 0.0;
}

void SubPopulation::scaleBySurvival(double survival_rate)
{
    if (survival_rate <= 0.0) {
        for (int s = 0; s < (int)m_cohort_lists.size(); s++) {
            m_cohort_lists[s].clear();
            m_stage_population[s] = 0.0;
        }
        m_whole_population_in_cell = 0.0;
        return;
    }
    if (survival_rate >= 1.0) return;
    for (int s = 0; s < (int)m_cohort_lists.size(); s++) {
        m_cohort_lists[s].scaleBySurvival(survival_rate);
        m_stage_population[s] = m_cohort_lists[s].getTotalPopulation();
    }
    m_whole_population_in_cell *= survival_rate;
    if (m_whole_population_in_cell < 0.0) m_whole_population_in_cell = 0.0;
}

std::vector<Cohort> SubPopulation::extractFraction(int stage, double fraction)
{
    std::vector<Cohort> extracted;
    if (fraction <= 0.0 || m_cohort_lists[stage].empty()) return extracted;

    auto& cohorts = m_cohort_lists[stage].getCohorts();
    extracted.reserve(cohorts.size());
    double total_removed = 0.0;

    for (auto& c : cohorts) {
        double moved = c.population * fraction;
        c.population -= moved;
        total_removed += moved;
        extracted.emplace_back(moved, c.dev_progress, c.accumulated_dd, c.dev_threshold, c.calendar_age, c.tag);
    }
    m_cohort_lists[stage].purgeEmpty();  // refresh the list's cached total after changing cohorts directly

    m_stage_population[stage]  -= total_removed;
    m_whole_population_in_cell -= total_removed;
    if (m_whole_population_in_cell < 0.0) m_whole_population_in_cell = 0.0;
    return extracted;
}

void SubPopulation::addCohortsFromCell(int stage, const std::vector<Cohort>& cohorts)
{
    for (const auto& c : cohorts) {
        addToCohort(stage, c.population, c.dev_progress, c.accumulated_dd, c.dev_threshold, c.calendar_age, c.tag);
    }
}

void SubPopulation::addCohortsFromCell(int stage, const std::vector<Cohort>& cohorts, double scale)
{
    for (const auto& c : cohorts) {
        addToCohort(stage, c.population * scale, c.dev_progress, c.accumulated_dd, c.dev_threshold, c.calendar_age, c.tag);
    }
}

void SubPopulation::recomputeTotals()
{
    m_whole_population_in_cell = 0.0;
    for (int s = 0; s < (int)m_cohort_lists.size(); s++) {
        m_stage_population[s] = m_cohort_lists[s].getTotalPopulation();
        m_whole_population_in_cell += m_stage_population[s];
    }
}

// ============================================================================
// Step
// ============================================================================
void SubPopulation::Step()
{
    // Skip the lock entirely for empty cells; m_whole_population_in_cell is only
    // written inside a locked recomputeTotals(), so this read is safe pre-lock.
    if (m_whole_population_in_cell <= 0.0) return;

    m_OurPopulationManager->lockCell(m_index_x, m_index_y);
    calPopuDensity();
    calSuitability();
    if (m_whole_population_in_cell > 0.0) {
        doMortality();
        doMovement();
        doDevelopment();
        doReproduction();
    }
    m_OurPopulationManager->unlockCell(m_index_x, m_index_y);
}

// ============================================================================
// Biology — base implementations (override in derived classes)
// ============================================================================

void SubPopulation::doDevelopment()
{
    // Base: no-op. Development is driven by SubPopulation_Population_Manager::doDevelopment()
    // which iterates cohorts across all cells. Species-specific logic goes in the derived class.
}

void SubPopulation::doMortality()
{
    const int num_stages = m_OurPopulationManager->supplyLifeStageNum();
    const double current_suitability = *m_suitability;

    for (int s = 0; s < num_stages; s++) {
        if (m_stage_population[s] <= 0.0) continue;

        // Base landscape mortality rate from manager (temperature-based)
        double base_rate = m_OurPopulationManager->supplyBaseMortalityRate(s);

        // Cell-related weight (e.g. density-dependent) — zero in base class
        const double cell_weight = calCellRelatedMortalityWeight();
        if (s != 0) base_rate += cell_weight;  // eggs exempt from cell-related mortality

        // Biotic mortality
        base_rate += calBioticMortalityRate(s);

        // Cap and floor
        if (base_rate < 0.0) base_rate = 0.0;
        const double max_rate = (current_suitability >= 1.0)
            ? cfg_SubPopuMaxMortalityRate.value()
            : std::max(cfg_SubPopuMaxMortalityRate.value(), 1.0 - current_suitability);
        if (s != 0 && base_rate > max_rate) base_rate = max_rate;

        if (base_rate <= 0.0) continue;

        // Remove tiny populations
        if (m_stage_population[s] < getMinCellPopulation()) {
            removeLifeStage(s);
            continue;
        }

        applyMortality(s, base_rate);
    }
}

void SubPopulation::doReproduction()
{
    // Base: no-op. Override in derived classes.
}

void SubPopulation::doMovement()
{
    // Base: no-op. Override in derived classes.
}

// ============================================================================
// Suitability / density
// ============================================================================
void SubPopulation::calSuitability()
{
    *m_suitability = 1.0;
    if (m_OurPopulationManager->isSummerHostTole(m_OurLandscape->SupplyElementType(m_Location_x, m_Location_y))) return;
    if (m_OurPopulationManager->isSummerHostToc(m_OurLandscape->SupplyCropType(m_Location_x, m_Location_y))) return;
    *m_suitability = 0.0;
}

void SubPopulation::calPopuDensity()
{
    *m_popu_density = -1.0;
    double current_biomass = m_OurLandscape->SupplyGreenBiomass(m_Location_x, m_Location_y);
    if (current_biomass > 0.0)
        *m_popu_density = m_whole_population_in_cell / current_biomass / m_OurPopulationManager->supplySizeSubpopulationCell();
}
