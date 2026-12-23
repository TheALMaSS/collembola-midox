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
/** \file SubPopulation_Population_Manager.h
\brief <B>The main header code for base population manager class using cohort-based subpopulation method</B>

Version of Jun. 2026 \n
By Xiaodong Duan \n \n
*/

#ifndef SubPopulation_Population_ManagerH
#define SubPopulation_Population_ManagerH

#include <Eigen/Eigen/Dense>
#include <omp.h>
#include <vector>
#include "SubPopulation.h"

class SubPopulation;
class SubPopulation_Population_Manager;

// ============================================================================
// struct_SubPopulation — creation data passed to CreateObjects()
// ============================================================================
class struct_SubPopulation
{
public:
    int x, y, w, h, species;
    Landscape*                        L;
    SubPopulation_Population_Manager* NPM;
    bool    empty_flag;
    double* starting_suitability;
    double* starting_popu_density;
    int     index_x;
    int     index_y;
};

// ============================================================================
// SubPopulation_Population_Manager
// ============================================================================
/**
\brief Base population manager for cohort-based subpopulation modelling.

Manages the spatial grid, wind dispersal masks, host lists, and the daily
development loop. Species-specific development rates are provided by derived
classes via the pure virtual getDailyDevIncrement().
*/
class SubPopulation_Population_Manager : public Population_Manager_Base
{
private:
    double m_size_cell;

    friend class SubPopulation;

protected:
    // ---- Grid ----
    int m_num_x_range;
    int m_num_y_range;
    int m_sub_w;
    int m_sub_h;
    int m_num_life_stage;

    /** \brief Per-cell suitability [y][x] */
    Eigen::MatrixXd m_cell_suitability;
    /** \brief Per-cell weighted population density [y][x] */
    Eigen::MatrixXd m_cell_popu_density;
    /** \brief 2-D array of cell objects [y][x] */
    std::vector<std::vector<SubPopulation*>> m_the_subpopulation_array;
    /** \brief Per-polygon list of cell pointers (for probe output) */
    std::vector<std::vector<SubPopulation*>> m_vec_subpopulation_pointers_polygon;

    // ---- Population totals ----
    Eigen::VectorXd m_total_num_each_stage;
    Eigen::VectorXd m_total_num_each_stage_field;

    // ---- Daily development increments (computed once per day per stage) ----
    /** \brief getDailyDevIncrement(s) result cached here each day. */
    std::vector<double> m_daily_dev_increment;

    // ---- Base mortality rates (landscape-wide, updated daily) ----
    /** \brief One rate per stage, used by SubPopulation::doMortality(). */
    std::vector<double> m_base_mortality_rate;

    // ---- Flying / dispersal ----
    int   m_max_long_distance;
    int   m_peak_long_distance;
    float m_scale_wind_speed;
    float m_max_flying_wind_speed;
    int   m_wind_speed_step_size;
    int   m_wind_direction_num;
    int   m_wind_speed_num;
    double m_current_wind_speed;
    int    m_current_wind_direction;
    int    m_current_wind_speed_index;
    double m_max_short_distance;
    double m_landing_survival_rate;

    int m_long_move_mask_x_num;
    int m_long_move_mask_y_num;
    int m_long_move_mask_x_num_half;
    int m_long_move_mask_y_num_half;
    Eigen::VectorXi m_long_move_mask_x_num_half_array;
    Eigen::VectorXi m_long_move_mask_y_num_half_array;
    Eigen::VectorXi m_long_move_mask_x_num_quarter_array;
    Eigen::VectorXi m_long_move_mask_y_num_quarter_array;

    int m_short_move_mask_x_num;
    int m_short_move_mask_y_num;
    Eigen::MatrixXd m_short_move_mask;

    Eigen::MatrixXd m_wind_direction_array;
    std::vector<std::vector<Eigen::MatrixXd>> m_landing_masks;

    std::vector<int> m_flying_life_stage_array;
    std::vector<int> m_landing_life_stage_array;
    std::vector<int> m_local_moving_life_stage_array;

    // ---- Hosts ----
    bool m_mul_hosts_flag;
    bool m_summer_host_on;
    bool m_winter_host_on;
    std::vector<TTypesOfLandscapeElement> m_winter_hosts_tole;
    std::vector<std::vector<int>>         m_winter_hosts_tole_period;
    std::map<int, int>                    m_winter_hosts_tole_period_map;
    std::vector<TTypesOfCrops>            m_winter_hosts_toc;
    std::vector<TTypesOfLandscapeElement> m_summer_hosts_tole;
    std::vector<std::vector<int>>         m_summer_hosts_tole_period;
    std::map<int, int>                    m_summer_hosts_tole_period_map;
    std::vector<TTypesOfCrops>            m_summer_hosts_toc;

    // ---- Output ----
    std::ofstream m_subpopulation_base_prb_file;
    /** \brief Whether the probe file's column header has been written. The header names each life
        stage, and the stage names are set by the derived class in initialisePopulation(), after the
        base constructor has opened the file, so it cannot be written at open time. */
    bool m_subpopulation_base_prb_header_written{false};
    /** \brief The landscape's global date on the first day the population was output. The landscape
        runs on its own for a burn-in year before the population starts, so the global date is not 1
        on that first day; subtracting this makes the output's day column count from 1. */
    long m_subpopulation_base_prb_first_date{0};
    /** \brief Yearly area-of-occupancy output (SUBPOPU_AOR_USED), in the format of AOR_Probe.txt. */
    std::ofstream m_subpopulation_aor_file;

public:
    /** \brief Public species number used by Aphid multi-species dispatch. */
    int m_running_species_number;

    SubPopulation_Population_Manager(Landscape* L,
                                     std::string DevReproFile = "",
                                     int a_sub_w = 10, int a_sub_h = 10,
                                     int a_num_life_stage = 5,
                                     int a_max_long_dist = 1000,
                                     int a_peak_long_dist = 100,
                                     float a_scale_wind_speed = 1.1f,
                                     float a_max_wind_speed = 16.0f,
                                     int a_wind_direc_num = 8,
                                     int a_wind_speed_step_size = 2);

    virtual ~SubPopulation_Population_Manager();

    // ---- Pure virtual: species provides daily development increment ----
    /** \brief Return the fraction of development completed today for the given stage.
     *  Aphid: daily_dd / dd_threshold. Collembola: weighted_growth_rate.
     *  Called once per stage per day; result cached in m_daily_dev_increment. */
    virtual double getDailyDevIncrement(int stage) = 0;

    /** \brief Return the development threshold for a new cohort in the given stage.
     *  Default 1.0. Aphid overrides for nymph stages to draw from N(mean, sd). */
    virtual double getDevThreshold(int stage) { return 1.0; }
    /** \brief getDevThreshold(stage) for a cohort in a_cell. G_RNG_MODE 1: its random part comes from the cell's own keyed
     *  stream (cell, day), so it does not depend on the thread that handles the cell. Mode 0: the same call as before. */
    double getDevThresholdCell(int stage, SubPopulation* a_cell);
    /** \brief getDevThreshold(stage) for a cohort shared by the whole grid (e.g. all of today's landings). G_RNG_MODE 1: its
     *  random part comes from this manager's keyed stream (m_rng_grid). Serial callers only. Mode 0: the same call. */
    double getDevThresholdGrid(int stage);
    /** \brief G_RNG_MODE 1: species code in the keyed-random identity of each grid cell, (code, cell). A species manager
     *  sets it before its cells are made (Aphid: domain and species); 0 otherwise. */
    uint32_t m_rng_cell_species{0};

    /** \brief True if some cells get extra development today in this stage (cellDevIncrementBonus). Default false:
     *  every cell gets m_daily_dev_increment and cellDevIncrementBonus() is never called. */
    virtual bool hasDevIncrementBonus(int stage) const { return false; }
    /** \brief Extra development today for this cell and stage, added to m_daily_dev_increment (e.g. a warmer
     *  microclimate). Called only when hasDevIncrementBonus(stage) is true. */
    virtual double cellDevIncrementBonus(const SubPopulation* cell, int stage) const { return 0.0; }

    // ---- Grid queries ----
    int    supplyCellNumX()              const { return m_num_x_range; }
    int    supplyCellNumY()              const { return m_num_y_range; }
    double supplyCellWidth()             const { return m_sub_w; }
    double supplyCellHeight()            const { return m_sub_h; }
    double supplySizeSubpopulationCell() const { return m_size_cell; }
    int    supplyLifeStageNum()          const { return m_num_life_stage; }

    double supplyAllPopulationGivenStage(int index) const;
    double getTotalSubpopulationInCell(int x_indx, int y_indx) const;
    double getSubpopulationInCellLifeStage(int x_indx, int y_indx, int stage) const;
    double getSuitabilityInCell(int x_indx, int y_indx) const { return m_cell_suitability(y_indx, x_indx); }

    SubPopulation* supplySubPopulationPointer(int indx, int indy) { return m_the_subpopulation_array[indy][indx]; }

    // ---- Mortality ----
    /** \brief Supply the base (landscape-wide) mortality rate for one stage. */
    double supplyBaseMortalityRate(int stage) const { return m_base_mortality_rate[stage]; }

    // ---- Flying stages ----
    std::vector<int> supplyVecFlyingLifeStages()    const { return m_flying_life_stage_array; }
    int              supplyNumFlyingLifeStages()     const { return (int)m_flying_life_stage_array.size(); }
    std::vector<int> supplyVecLocMoveLifeStages()   const { return m_local_moving_life_stage_array; }
    int              supplyNumLocMovLifeStages()     const { return (int)m_local_moving_life_stage_array.size(); }

    // ---- Hosts ----
    bool isWinterHostTole(TTypesOfLandscapeElement a_ele) const;
    bool isSummerHostTole(TTypesOfLandscapeElement a_ele) const;
    bool isWinterHostToc(TTypesOfCrops a_ele)             const;
    bool isSummerHostToc(TTypesOfCrops a_ele)             const;
    bool supplySummerHostOn() const { return m_summer_host_on; }
    bool supplyWinterHostOn() const { return m_winter_host_on; }
    std::vector<int> supplyWinterTolePeriod(TTypesOfLandscapeElement a_tole) const {
        return m_winter_hosts_tole_period[m_winter_hosts_tole_period_map.at(a_tole)];
    }
    std::vector<int> supplySummerTolePeriod(TTypesOfLandscapeElement a_tole) const {
        return m_summer_hosts_tole_period[m_summer_hosts_tole_period_map.at(a_tole)];
    }

    // ---- Population totals ----
    void   updateWholePopulation();
    double supplyTotalPopulationInCell(int x_indx, int y_indx) const;

    // ---- Output ----
    bool openSubpopulationBaseProbeFile(std::string a_file_name);
    virtual void subpopuBaseOutputProbe();
    /** \brief Writes one line of SUBPOPU_AOR_FILENAME: the number counted and, for 50, 100, 200 and 400 m squares,
        the number of squares and how many reach a mean density of SUBPOPU_AOR_DENSITY per m2. */
    void subpopuAOROutputProbe();

    // ---- Population_Manager_Base interface ----
    virtual unsigned GetLiveArraySize(int a_listindex) override;
    virtual unsigned GetPopulationSize(int a_listindex) override {
        return (unsigned)supplyAllPopulationGivenStage(a_listindex);
    }
    virtual void SupplyLocXY(unsigned index_x, unsigned index_y, int& x, int& y) override {
        x = m_the_subpopulation_array[index_y][index_x]->Supply_m_Location_x();
        y = m_the_subpopulation_array[index_y][index_x]->Supply_m_Location_y();
    }
    virtual void SetNoProbesAndSpeciesSpecificFunctions(int a_pn) override;

    // ---- Override hooks ----
    virtual void DoFirst();
    virtual void DoLast();
    virtual void initialisePopulation();
    virtual void updateDevelopmentSeason() {}
    virtual void updateMortalityRates();        ///< Updates m_base_mortality_rate; override for species-specific rates
    virtual void doSpeciesLastThing() {}
    virtual void writeCalibrationFiles() {}
    virtual double calHatchChance() { return 1.0; }
    virtual void readHosts(std::string a_file_name);

    SubPopulation* CreateObjects(TAnimal* pvo, struct_SubPopulation* data, int number);

    // ---- Next-stage and offspring logic ----
    virtual int    calNextStage(int current_stage, double density = 1.0);
    virtual int    calOffspringStage(int current_stage, double* offspring_num = nullptr,
                                     double a_age = 1.0, double a_density = -1.0,
                                     double a_growth_stage = 0.0, double* a_proportion = nullptr,
                                     bool winter_host_flag = false);
    virtual bool   isEnoughNextLifeStage(int /*a_life_stage*/) { return false; }

    // ---- Cell locking (protects neighbour writes in doMovement) ----
    void lockCell(int ix, int iy)      { omp_set_lock(&m_cell_locks[iy][ix]); }
    void unlockCell(int ix, int iy)    { omp_unset_lock(&m_cell_locks[iy][ix]); }
    bool tryLockCell(int ix, int iy)   { return omp_test_lock(&m_cell_locks[iy][ix]) != 0; }

    // ---- Dispersal ----
    virtual void calLongMovementMask();
    void relocatePopulation();
    void doFlyingConvolution(int ind);
    /** \brief DD offset applied to landed cohorts (flying_stage → landing_stage).
     *  Override in derived class when flying and landing stages have different
     *  DD thresholds and the age difference should be preserved on landing. */
    virtual double getFlyingDdOffset(int /*flying_stage*/, int /*landing_stage*/) { return 0.0; }
    /** \brief Whether long-distance flight runs today (aphid virtual lab turns it off). */
    virtual bool flightAllowed() const { return true; }
    /** \brief Share of the flying stage that takes off today (the rest stays in its cell and may fly on a later day).
     *  Default: all of it. Override for a weather-dependent take-off (aphids: daily maximum temperature). */
    virtual double getTakeOffFraction(int /*flying_stage*/) { return 1.0; }
    /** \brief A cohort list longer than this is merged (cohorts within 0.02 of development progress combined). */
    virtual int getMaxCohortsPerList() const { return 300; }
    /** \brief Temperature written to the base output file (SubpopuBaseOutput/CollembolaPopu): air temperature unless a
        species overrides it with the temperature that drives it. */
    virtual double getOutputTemperature() const { return g_landscape_ptr->SupplyTemp(); }
    /** \brief New cohorts identical to the last one in a list are added to it (off in the base class). */
    virtual bool mergeIdenticalCohorts() const { return false; }
    /** \brief Individuals that took off today (all flying stages); reset at the start of DoFirst. */
    double m_daily_takeoff{0.0};
    /** \brief Individuals that landed on a suitable cell today (after landing survival). */
    double m_daily_landed{0.0};
    /** \brief Accumulated development a cohort takes into its next stage (from_stage -> to_stage).
     *  Default: all of it. Override when the next stage counts its age from 0 (aphid adults). */
    virtual double getCarriedDd(int /*from_stage*/, int /*to_stage*/, double a_accumulated_dd) { return a_accumulated_dd; }

    // ---- Development (main loop called from DoLast) ----
    virtual void doDevelopment();

protected:
    virtual void Run(int NoTSteps) override;
    /** \brief G_RNG_MODE 1: keyed stream for this manager's serial whole-grid draws (identity set by the species manager,
     *  e.g. g_rng_manager_state(RngDomain::Aphid, ...)); it restarts from (identity, day) each day. Unused in mode 0. */
    RngAgentState m_rng_grid;

private:
    double calLandingCurve(double a_dis, double a_peak, double a_furthest);
    std::vector<std::vector<omp_lock_t>> m_cell_locks;
};

#endif
