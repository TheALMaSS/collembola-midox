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
/** \file SubPopulation.h
\brief <B>The main header code for base class of animal using sub-population method.</B>

Version of Jun. 2026 \n
By Xiaodong \n \n
*/

#ifndef SubPopulationAnimalH
#define SubPopulationAnimalH

#include "Cohort.h"
#include "../Landscape/Configurator.h"

class SubPopulation;
class SubPopulation_Population_Manager;

enum SubPopulation_Object : int {
    tos_Egg = 0,
    tos_Larva,
    tos_Pupa,
    tos_Adult,
    tos_Adult_no_wing,
    count
};

// ============================================================================
// SubPopulation Configuration Variables
// ============================================================================
extern CfgFloat cfg_SubPopuMaxMortalityRate;
extern CfgFloat cfg_SubPopuMinPopulationThreshold;
extern CfgFloat cfg_SubPopuMinCellPopulation;
extern CfgInt   cfg_SubPopuNumWindDirections;
extern CfgInt   cfg_SubPopuLocalMoveKernelSize;

// ============================================================================
// SubPopulation
// ============================================================================

/**
\brief Base cell class for subpopulation modelling.

Stores population as a vector of CohortList, one per life stage.
Each CohortList holds Cohort objects tracking population, development
progress, and (for aphid adults) accumulated degree-days.
*/
class SubPopulation : public TAnimal
{
private:
    bool     m_empty_cell;
    unsigned m_SpeciesID;

protected:
    static double m_cell_size;

    int m_index_x;
    int m_index_y;
    SubPopulation_Population_Manager* m_OurPopulationManager;

    double* m_popu_density;
    double  m_raw_popu_density{0.0};
    double* m_suitability;

    /** \brief Total population across all life stages in this cell. */
    double m_whole_population_in_cell{0.0};

    /** \brief Cached total per life stage (index = stage). */
    std::vector<double> m_stage_population;

    /** \brief Cohort storage: one CohortList per life stage. */
    std::vector<CohortList> m_cohort_lists;

    double m_weight_biomass{1.0};

    TTypesOfLandscapeElement m_winter_landscape_host;
    TTypesOfLandscapeElement m_summer_landscape_host;
    std::vector<int> m_winter_landscape_host_period;
    std::vector<int> m_summer_landscape_host_period;
    bool m_farm_flag;
    bool m_landing_local_move_flag;

public:
    SubPopulation(int p_x, int p_y, Landscape* p_L,
                  SubPopulation_Population_Manager* p_NPM,
                  bool a_empty_flag, int a_index_x, int a_index_y,
                  double* p_suitability = nullptr, double* p_weight_density = nullptr,
                  int number = -1, int a_SpeciesID = 999,
                  TTypesOfLandscapeElement p_winter_landscape_host = tole_Foobar,
                  TTypesOfLandscapeElement p_summer_landscape_host = tole_Foobar,
                  bool p_farm_flag = false);

    virtual ~SubPopulation() = default;

    // ---- Identity ----
    unsigned getSpeciesID() const { return m_SpeciesID; }
    void     setSpeciesID(unsigned a_spID) { m_SpeciesID = a_spID; }

    // ---- Population queries ----
    double getNumforOneLifeStage(int stage) const { return m_stage_population[stage]; }
    double getTotalSubpopulation() const { return m_whole_population_in_cell; }
    double getRawPopuDensity() const { return m_whole_population_in_cell / m_cell_size; }

    // ---- Cohort access ----
    CohortList&       getCohortList(int stage)       { return m_cohort_lists[stage]; }
    const CohortList& getCohortList(int stage) const { return m_cohort_lists[stage]; }

    /** \brief Add individuals to a stage as a new cohort (or append). */
    void addToCohort(int stage, double population, double dev_progress = 0.0,
                     double accumulated_dd = 0.0, double dev_threshold = 1.0, int calendar_age = 0, int tag = 0);

    /** \brief Remove all individuals from a stage. */
    void removeLifeStage(int stage);

    /** \brief Apply a uniform mortality rate to one stage. */
    void applyMortality(int stage, double mortality_rate);

    /** \brief Scale entire cell population by survival_rate (predation, pesticide). */
    void scaleBySurvival(double survival_rate);

    // ---- Legacy compatibility helpers (used by manager flying/local movement) ----
    /** \brief Move a fraction of each cohort in a stage to a neighbouring cell.
     *  Returns the vector of cohorts that were moved (caller adds them to destination). */
    std::vector<Cohort> extractFraction(int stage, double fraction);

    /** \brief Add cohorts arriving from another cell into a stage. */
    void addCohortsFromCell(int stage, const std::vector<Cohort>& cohorts);
    /** \brief Add cohorts scaled by a fraction (avoids a copy-per-neighbour allocation). */
    void addCohortsFromCell(int stage, const std::vector<Cohort>& cohorts, double scale);

    // ---- Suitability / density ----
    virtual void calPopuDensity();
    virtual void calSuitability();
    double getSuitability() const { return *m_suitability; }

    // ---- Host flags ----
    bool isFarm() const { return m_farm_flag; }
    /** \brief True if the cell's habitat is one of the species' winter-host habitats. */
    bool onWinterHostHabitat() const { return m_winter_landscape_host != tole_Foobar; }
    bool isNewlyLanded() const { return m_landing_local_move_flag; }
    void setFlyLocalMovFlag(bool a_flag) { m_landing_local_move_flag = a_flag; }
    void setWinterHostPeriod(int start_month, int end_month) {
        m_winter_landscape_host_period[0] = start_month;
        m_winter_landscape_host_period[1] = end_month;
    }
    void setSummerHostPeriod(int start_month, int end_month) {
        m_summer_landscape_host_period[0] = start_month;
        m_summer_landscape_host_period[1] = end_month;
    }

    // ---- Biomass weight ----
    double getWeightBiomass() const { return m_weight_biomass; }
    void   setWeightBiomass(double a_weight) { m_weight_biomass = a_weight; }

    // ---- Static configuration ----
    static void setCellSize(double a_cell_size) { m_cell_size = a_cell_size; }
    static double getCellSize() { return m_cell_size; }

    // ---- Step ----
    virtual void BeginStep() {}
    virtual void Step();
    virtual void doDevelopment();
    virtual void doMovement();
    virtual void doReproduction();
    virtual void doMortality();

    // ---- Virtual hooks for species-specific behaviour ----
    virtual double calCellRelatedMortalityWeight() { return 0.0; }
    virtual double calBioticMortalityRate(int /*a_life_stage*/) { return 0.0; }
    /** \brief A life stage with fewer individuals than this in a cell is removed in doMortality.
     *  Default SUBPOPU_MIN_CELL_POPULATION; a model can use its own value. */
    virtual double getMinCellPopulation() const { return cfg_SubPopuMinCellPopulation.value(); }
    virtual void   killByPredator(double) {}
    /** \brief Return local soil water potential (MPa) for this cell. Default 0 (wet). */
    virtual double getSoilWater() const { return 0.0; }

public:
    /** \brief Recompute m_stage_population and m_whole_population_in_cell from cohort lists. */
    void recomputeTotals();
    int getIndexX() const { return m_index_x; }
    int getIndexY() const { return m_index_y; }
};

#endif
