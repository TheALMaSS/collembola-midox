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
/** \file SubPopulation_Population_Manager.cpp
\brief <B>Source for cohort-based subpopulation population manager</B>

Version of Jun. 2026 \n
By Xiaodong Duan \n \n
*/

#include <string>
#include <cstring>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include "../BatchALMaSS/ALMaSS_Setup.h"
#include "../ALMaSSDefines.h"
#include "../Landscape/ls.h"
#include "../BatchALMaSS/PopulationManager.h"
#include "../SubPopulation/SubPopulation.h"
#include "../SubPopulation/SubPopulation_Population_Manager.h"

using namespace std;

CfgBool   cfg_Subpopu_Base_Output_Used    ("SUBPOPU_BASE_OUTPUT_USED",     CFG_CUSTOM, true);
CfgStr    cfg_Subpopu_Base_Output_Filename("SUBPOPU_BASE_OUTPUT_FILENAME",  CFG_CUSTOM, "SubpopuBaseOutput.txt");
CfgFloat  cfg_Subpopu_Density_Threshold   ("SUBPOPU_DENSITY_THRESHOLD",    CFG_CUSTOM, 1000.0);
/** \brief Area of occupancy for sub-population species, the counterpart of the AOR_Probe output of the
 * individual-based species: once a year, on day SUBPOPU_AOR_DAY (day in year, as G_AOROUTPUT_DAY), the cells
 * are summed into 50, 100, 200 and 400 m squares and a square counts as occupied when its mean density of the life
 * stage SUBPOPU_AOR_STAGE (-1 = all stages) is at least SUBPOPU_AOR_DENSITY individuals per m2. A density rather
 * than a count, so the threshold means the same at every square size. Off by default. */
CfgBool   cfg_Subpopu_AOR_Used            ("SUBPOPU_AOR_USED",             CFG_CUSTOM, false);
CfgStr    cfg_Subpopu_AOR_Filename        ("SUBPOPU_AOR_FILENAME",         CFG_CUSTOM, "AOR_SubPopulation.txt");
CfgInt    cfg_Subpopu_AOR_Day             ("SUBPOPU_AOR_DAY",              CFG_CUSTOM, 60);
CfgInt    cfg_Subpopu_AOR_Stage           ("SUBPOPU_AOR_STAGE",            CFG_CUSTOM, -1);
CfgFloat  cfg_Subpopu_AOR_Density         ("SUBPOPU_AOR_DENSITY",          CFG_CUSTOM, 1.0);

extern Landscape*   g_landscape_ptr;
extern TTypesOfPopulation g_Species;
extern FarmManager* g_farmmanager;

// ============================================================================
// Constructor
// ============================================================================
SubPopulation_Population_Manager::SubPopulation_Population_Manager(
        Landscape* L,
        string DevReproFile,
        int a_sub_w, int a_sub_h,
        int a_num_life_stage,
        int a_max_long_dist,
        int a_peak_long_dist,
        float a_scale_wind_speed,
        float a_max_wind_speed,
        int a_wind_direc_num,
        int a_wind_speed_step_size)
    : Population_Manager_Base(L)
{
    m_num_life_stage  = a_num_life_stage;
    m_ListNameLength  = m_num_life_stage;
    m_sub_w           = a_sub_w;
    m_sub_h           = a_sub_h;
    m_size_cell       = m_sub_w * m_sub_h;
    m_running_species_number = 0;

    SubPopulation::setCellSize(m_size_cell);

    // Daily increments and mortality rates (one per stage)
    m_daily_dev_increment.assign(m_num_life_stage, 0.0);
    m_base_mortality_rate.assign(m_num_life_stage, 0.01);

    // Grid dimensions
    m_num_x_range = SimW / m_sub_w;
    m_num_y_range = SimH / m_sub_h;

    m_cell_suitability.resize(m_num_y_range, m_num_x_range);
    m_cell_suitability.fill(0.0);
    m_cell_popu_density.resize(m_num_y_range, m_num_x_range);
    m_cell_popu_density.fill(0.0);

    m_the_subpopulation_array.resize(m_num_y_range);
    for (int i = 0; i < m_num_y_range; i++) {
        m_the_subpopulation_array[i].resize(m_num_x_range, nullptr);
    }

    m_vec_subpopulation_pointers_polygon.resize(m_TheLandscape->SupplyNumberOfPolygons());

    // Population totals
    m_total_num_each_stage.resize(m_num_life_stage);
    m_total_num_each_stage.setZero();
    m_total_num_each_stage_field.resize(m_num_life_stage);
    m_total_num_each_stage_field.setZero();

    // Wind / flying
    m_max_long_distance   = a_max_long_dist;
    m_peak_long_distance  = a_peak_long_dist;
    m_scale_wind_speed    = a_scale_wind_speed;
    m_max_flying_wind_speed = a_max_wind_speed;
    m_wind_direction_num  = a_wind_direc_num;
    m_wind_speed_step_size = a_wind_speed_step_size;
    m_wind_speed_num      = (int)std::ceil((double)m_max_flying_wind_speed / m_wind_speed_step_size);
    m_landing_survival_rate = 1.0;

    // Landing masks
    m_landing_masks.resize(m_wind_speed_num);
    for (int i = 0; i < m_wind_speed_num; i++)
        m_landing_masks[i].resize(m_wind_direction_num);

    // Wind direction unit vectors (clockwise from North)
    m_wind_direction_array.resize(m_wind_direction_num, 2);
    double temp_degree = 2 * M_PI / m_wind_direction_num;
    for (int i = 0; i < m_wind_direction_num; i++) {
        m_wind_direction_array(i, 0) = std::cos(temp_degree * (m_wind_direction_num - 1 - i));
        m_wind_direction_array(i, 1) = std::sin(temp_degree * (m_wind_direction_num - 1 - i));
    }

    // Distance arrays
    m_long_move_mask_x_num_half_array.resize(m_wind_speed_num);
    m_long_move_mask_x_num_quarter_array.resize(m_wind_speed_num);
    m_long_move_mask_y_num_half_array.resize(m_wind_speed_num);
    m_long_move_mask_y_num_quarter_array.resize(m_wind_speed_num);
    for (int i = 0; i < m_wind_speed_num; i++) {
        m_long_move_mask_x_num_half_array(i)    = (int)(m_max_long_distance  * std::pow(a_scale_wind_speed, i) / m_sub_w);
        m_long_move_mask_x_num_quarter_array(i) = m_long_move_mask_x_num_half_array(i) / 4;
        m_long_move_mask_y_num_half_array(i)    = (int)(m_max_long_distance  * std::pow(a_scale_wind_speed, i) / m_sub_h);
        m_long_move_mask_y_num_quarter_array(i) = m_long_move_mask_y_num_half_array(i) / 4;
    }

    // Initialise landing mask sizes
    for (int i = 0; i < m_wind_speed_num; i++) {
        m_landing_masks[i][0].resize(m_long_move_mask_y_num_half_array(i),   2 * m_long_move_mask_x_num_quarter_array(i) + 1);
        m_landing_masks[i][2].resize(m_long_move_mask_y_num_half_array(i),   2 * m_long_move_mask_x_num_quarter_array(i) + 1);
        m_landing_masks[i][1].resize(2 * m_long_move_mask_y_num_quarter_array(i) + 1, m_long_move_mask_x_num_half_array(i));
        m_landing_masks[i][3].resize(2 * m_long_move_mask_y_num_quarter_array(i) + 1, m_long_move_mask_x_num_half_array(i));
        for (int j = 0; j < m_wind_direction_num; j++)
            m_landing_masks[i][j].fill(0.0);
    }

    double temp_longest = m_max_long_distance * std::pow(a_scale_wind_speed, m_wind_speed_num - 1);
    m_long_move_mask_x_num_half = (int)(temp_longest / m_sub_w);
    m_long_move_mask_x_num     = 2 * m_long_move_mask_x_num_half + 1;
    m_long_move_mask_y_num_half = (int)(temp_longest / m_sub_h);
    m_long_move_mask_y_num     = 2 * m_long_move_mask_y_num_half + 1;

    calLongMovementMask();

    // Short-distance mask
    m_short_move_mask_x_num = 3;
    m_short_move_mask_y_num = 3;
    m_short_move_mask.resize(m_short_move_mask_y_num, m_short_move_mask_x_num);
    m_short_move_mask.fill(0.0);

    // Hosts — derived class calls readHosts() in initialisePopulation()
    m_mul_hosts_flag  = false;
    m_summer_host_on  = true;
    m_winter_host_on  = false;

    if (cfg_Subpopu_Base_Output_Used.value())
        openSubpopulationBaseProbeFile(cfg_Subpopu_Base_Output_Filename.value());
    if (cfg_Subpopu_AOR_Used.value()) {
        m_subpopulation_aor_file.open(cfg_Subpopu_AOR_Filename.value(), ios::out);
        if (!m_subpopulation_aor_file) {
            g_msg->Warn(WARN_FILE, "SubPopulation_Population_Manager: unable to open AOR file ", cfg_Subpopu_AOR_Filename.value());
            exit(1);
        }
        m_subpopulation_aor_file << "Year\tDay\tTotal_no\tCells50\tOccupied50\tCells100\tOccupied100"
                                    "\tCells200\tOccupied200\tCells400\tOccupied400\n";
    }

    // Initialise per-cell OMP locks (protect neighbour writes in doMovement)
    m_cell_locks.resize(m_num_y_range, std::vector<omp_lock_t>(m_num_x_range));
    for (int iy = 0; iy < m_num_y_range; iy++)
        for (int ix = 0; ix < m_num_x_range; ix++)
            omp_init_lock(&m_cell_locks[iy][ix]);
}

// ============================================================================
// Destructor
// ============================================================================
SubPopulation_Population_Manager::~SubPopulation_Population_Manager()
{
    for (int i = 0; i < m_num_y_range; i++)
        for (int j = 0; j < m_num_x_range; j++)
            delete m_the_subpopulation_array[i][j];

    for (int iy = 0; iy < m_num_y_range; iy++)
        for (int ix = 0; ix < m_num_x_range; ix++)
            omp_destroy_lock(&m_cell_locks[iy][ix]);

    if (m_subpopulation_base_prb_file)
        m_subpopulation_base_prb_file.close();
    if (m_subpopulation_aor_file.is_open())
        m_subpopulation_aor_file.close();
}

// ============================================================================
// Development thresholds with keyed random numbers (G_RNG_MODE 1)
// ============================================================================
double SubPopulation_Population_Manager::getDevThresholdCell(int stage, SubPopulation* a_cell)
{
    RngAgentScope scope(a_cell->RngState()); // mode 0: no effect
    return getDevThreshold(stage);
}

double SubPopulation_Population_Manager::getDevThresholdGrid(int stage)
{
    RngAgentScope scope(&m_rng_grid); // mode 0: no effect
    return getDevThreshold(stage);
}

// ============================================================================
// Run loop
// ============================================================================
void SubPopulation_Population_Manager::Run(int NoTSteps)
{
    // G_RNG_MODE 1: each cell is marked while it is stepped, so its draws come from its own keyed stream (cell, day) and
    // not from the thread that happens to take its row (dynamic schedule). Mode 0: no marking, draws as before.
    const bool rng_cells = (g_get_rng_mode_fnc() == 1);
    for (int t = 0; t < NoTSteps; t++) {
        cout << "Day " << m_TheLandscape->SupplyDayInYear() + 1 << endl;
        DoFirst();

        // BeginStep and Step share one parallel region to avoid an extra thread-team barrier. No collapse(2):
        // the outer loop gives enough parallelism with lower scheduling overhead.
        // BeginStep (farm events, food availability) holds the cell lock like Step does: a neighbour's Step may
        // move individuals into this cell at the same time (it try-locks the destination), and without the lock
        // both threads changed the same cohort lists (heap corruption in multi-threaded aphid runs).
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < m_num_y_range; i++)
            for (int j = 0; j < m_num_x_range; j++)
                if (m_the_subpopulation_array[i][j]) {
                    if (rng_cells) g_rng_set_agent_fnc(m_the_subpopulation_array[i][j]->RngState());
                    lockCell(j, i);
                    m_the_subpopulation_array[i][j]->BeginStep();
                    unlockCell(j, i);
                    m_the_subpopulation_array[i][j]->Step();
                    if (rng_cells) g_rng_set_agent_fnc(nullptr);
                }

        DoLast();

        #ifdef __APHID_CALIBRATION
            writeCalibrationFiles();
        #endif
    }
}

// ============================================================================
// DoFirst / DoLast
// ============================================================================
void SubPopulation_Population_Manager::DoFirst()
{
    m_daily_takeoff = 0.0;
    m_daily_landed  = 0.0;
    updateDevelopmentSeason();
    updateMortalityRates();

    // Cache daily development increments for all stages
    for (int s = 0; s < m_num_life_stage; s++)
        m_daily_dev_increment[s] = getDailyDevIncrement(s);

    // Update suitability for all cells before flying so that empty farm cells
    // with suitable crops are reachable landing targets.
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < m_num_y_range; i++)
        for (int j = 0; j < m_num_x_range; j++)
            if (m_the_subpopulation_array[i][j])
                m_the_subpopulation_array[i][j]->calSuitability();

    // Flying — only when wind is not too strong
    if (flightAllowed() && g_landscape_ptr->SupplyWind() < m_max_flying_wind_speed)
        relocatePopulation();
}

void SubPopulation_Population_Manager::DoLast()
{
    doDevelopment();
    doSpeciesLastThing();
    updateWholePopulation();
    if (m_subpopulation_base_prb_file)
        subpopuBaseOutputProbe();
    if (m_subpopulation_aor_file.is_open() && m_TheLandscape->SupplyDayInYear() == cfg_Subpopu_AOR_Day.value())
        subpopuAOROutputProbe();
}

// ============================================================================
// Development — cohort-based
// ============================================================================
void SubPopulation_Population_Manager::doDevelopment()
{
    for (int stage = 0; stage < m_num_life_stage; stage++) {
        const double increment = m_daily_dev_increment[stage];
        const bool bonus_today = hasDevIncrementBonus(stage);
        if (increment <= 0.0 && !bonus_today) continue;

        #pragma omp parallel for schedule(dynamic)
        for (int iy = 0; iy < m_num_y_range; iy++) {
            for (int ix = 0; ix < m_num_x_range; ix++) {
                SubPopulation* cell = m_the_subpopulation_array[iy][ix];
                if (!cell) continue;

                CohortList& cl = cell->getCohortList(stage);
                if (cl.empty()) continue;
                const double cell_increment = bonus_today ? increment + cellDevIncrementBonus(cell, stage) : increment;
                if (cell_increment <= 0.0) continue;

                auto& cohorts = cl.getCohorts();
                double density = (m_cell_popu_density(iy, ix) >= 0.0)
                                 ? m_cell_popu_density(iy, ix) : 0.0;

                // Iterate cohorts; advance development
                // - dev_progress advances by increment / cohort.dev_threshold so that it
                //   reaches 1.0 when accumulated raw increment == dev_threshold
                // - accumulated_dd tracks raw increment (degree-days for aphids, rate*day for Collembola)
                for (auto& c : cohorts) {
                    c.accumulated_dd += cell_increment;
                    c.dev_progress   += (c.dev_threshold > 0.0)
                                        ? cell_increment / c.dev_threshold
                                        : cell_increment;

                    if (c.dev_progress >= 1.0) {
                        int next_stage = calNextStage(stage, density);
                        if (next_stage >= 0) {
                            double new_threshold = getDevThresholdCell(next_stage, cell); // mode 1: the cell's stream
                            // No lock needed: the outer-loop parallel-for gives each thread whole
                            // rows, so every (iy,ix) cell is owned by a single thread
                            // The tag stays with the cohort into its next stage (aphids: a stem-mother nymph
                            // becomes a stem mother)
                            cell->addToCohort(next_stage, c.population,
                                              0.0,
                                              getCarriedDd(stage, next_stage, c.accumulated_dd),
                                              new_threshold, 0, c.tag);
                        }
                        c.population = 0.0; // mark for removal
                    }
                }

                // Remove emptied cohorts and recompute — single thread owns this cell. purgeEmpty also
                // refreshes the list's cached total; erasing directly left it stale, so the cell still
                // counted cohorts that had moved on (or died of age) until the next mortality step.
                cl.purgeEmpty();
                if (static_cast<int>(cl.size()) > getMaxCohortsPerList())
                    cl.mergeSimilar();
                cell->recomputeTotals();
            }
        }
    }
}

// ============================================================================
// Mortality rate update — base implementation (constant low rate)
// Derived classes override for species-specific temperature/age-based rates
// ============================================================================
void SubPopulation_Population_Manager::updateMortalityRates()
{
    double current_temp = g_landscape_ptr->SupplyTemp();
    for (int s = 0; s < m_num_life_stage; s++) {
        if (current_temp < 2.0 || current_temp > 40.0)
            m_base_mortality_rate[s] = (s == 0) ? 0.01 : 1.0;
        else
            m_base_mortality_rate[s] = 0.01;
    }
}

// ============================================================================
// Flying — cohort-aware
// ============================================================================
void SubPopulation_Population_Manager::relocatePopulation()
{
    m_current_wind_speed     = g_landscape_ptr->SupplyWind();
    m_current_wind_direction = g_landscape_ptr->SupplyWindDirection();
    m_current_wind_speed_index = (int)(m_current_wind_speed / m_wind_speed_step_size);
    if (m_current_wind_speed_index >= m_wind_speed_num)
        m_current_wind_speed_index = m_wind_speed_num - 1;

    for (int ind = 0; ind < (int)m_flying_life_stage_array.size(); ind++)
        doFlyingConvolution(ind);
}

void SubPopulation_Population_Manager::doFlyingConvolution(int ind)
{
    const int flying_stage  = m_flying_life_stage_array[ind];
    const int landing_stage = m_landing_life_stage_array[ind];

    const Eigen::MatrixXd& mask = m_landing_masks[m_current_wind_speed_index][m_current_wind_direction];
    const int mask_rows = (int)mask.rows();
    const int mask_cols = (int)mask.cols();
    const int wind_dir  = m_current_wind_direction;
    const int ws_idx    = m_current_wind_speed_index;

    // Step 1: build source grid — sum all cohorts per cell, clear flying stage (or the share taking off today)
    const double takeoff = std::min(1.0, std::max(0.0, getTakeOffFraction(flying_stage)));
    if (takeoff <= 0.0) return;
    Eigen::MatrixXd source(m_num_y_range, m_num_x_range);
    source.setZero();
    for (int iy = 0; iy < m_num_y_range; iy++) {
        for (int ix = 0; ix < m_num_x_range; ix++) {
            SubPopulation* cell = m_the_subpopulation_array[iy][ix];
            if (!cell) continue;
            double n = cell->getNumforOneLifeStage(flying_stage);
            if (n <= 0.0) continue;
            if (takeoff < 1.0) {
                n *= takeoff;
                cell->extractFraction(flying_stage, takeoff);  // the rest stays as it is
            } else {
                cell->removeLifeStage(flying_stage);
            }
            source(iy, ix) = n;
            m_daily_takeoff += n;
        }
    }

    // Step 2: 2D circular convolution — for each source cell spread its population
    // across destination cells according to the mask (wrap-around boundary).
    // Each thread accumulates into its own private landing array; results are
    // summed at the end, eliminating all atomic contention.
    const int x_offset = (wind_dir == 0 || wind_dir == 2)
                         ? -m_long_move_mask_x_num_quarter_array(ws_idx) : 0;
    const int y_offset = (wind_dir == 1 || wind_dir == 3)
                         ? -m_long_move_mask_y_num_quarter_array(ws_idx) : 0;

    const int nthreads = omp_get_max_threads();
    std::vector<std::vector<std::vector<double>>> landing_private(
        nthreads,
        std::vector<std::vector<double>>(m_num_y_range,
                                         std::vector<double>(m_num_x_range, 0.0)));

    #pragma omp parallel for schedule(dynamic)
    for (int iy = 0; iy < m_num_y_range; iy++) {
        const int tid = omp_get_thread_num();
        auto& my_landing = landing_private[tid];
        for (int ix = 0; ix < m_num_x_range; ix++) {
            if (source(iy, ix) <= 0.0) continue;
            const double src_pop = source(iy, ix);

            for (int my = 0; my < mask_rows; my++) {
                for (int mx = 0; mx < mask_cols; mx++) {
                    const double proportion = mask(my, mx);
                    if (proportion <= 0.0) continue;

                    int land_x, land_y;
                    if (wind_dir == 0 || wind_dir == 2) {
                        land_x = ix + x_offset + mx;
                    } else if (wind_dir == 1) {
                        land_x = ix - mx - 1;
                    } else {
                        land_x = ix + mx + 1;
                    }

                    if (wind_dir == 0) {
                        land_y = iy + my + 1;
                    } else if (wind_dir == 2) {
                        land_y = iy - my - 1;
                    } else {
                        land_y = iy + y_offset + my;
                    }

                    land_x = ((land_x % m_num_x_range) + m_num_x_range) % m_num_x_range;
                    land_y = ((land_y % m_num_y_range) + m_num_y_range) % m_num_y_range;

                    my_landing[land_y][land_x] += src_pop * proportion;
                }
            }
        }
    }

    // Reduce per-thread landing arrays into one
    std::vector<std::vector<double>> landing(m_num_y_range,
                                             std::vector<double>(m_num_x_range, 0.0));
    for (int t = 0; t < nthreads; t++)
        for (int iy = 0; iy < m_num_y_range; iy++)
            for (int ix = 0; ix < m_num_x_range; ix++)
                landing[iy][ix] += landing_private[t][iy][ix];

    // Step 3: distribute landings — add to destination cells as new cohorts
    const double dd_offset     = getFlyingDdOffset(flying_stage, landing_stage);
    const double new_threshold = getDevThresholdGrid(landing_stage); // mode 1: the manager's keyed stream
    const double dev_prog      = (new_threshold > 0.0) ? dd_offset / new_threshold : 0.0;

    for (int iy = 0; iy < m_num_y_range; iy++) {
        for (int ix = 0; ix < m_num_x_range; ix++) {
            if (landing[iy][ix] <= 0.0) continue;
            if (m_cell_suitability(iy, ix) <= 0.0) continue;
            SubPopulation* dest = m_the_subpopulation_array[iy][ix];
            if (!dest) continue;
            const double landing_num = landing[iy][ix] * m_landing_survival_rate;
            if (landing_num <= 0.0) continue;
            dest->addToCohort(landing_stage, landing_num, dev_prog, dd_offset, new_threshold);
            m_daily_landed += landing_num;
        }
    }
}

// ============================================================================
// Local movement
// ============================================================================
// ============================================================================
// Population totals
// ============================================================================
void SubPopulation_Population_Manager::updateWholePopulation()
{
    m_total_num_each_stage.setZero();
    m_total_num_each_stage_field.setZero();

    const int nstages = m_num_life_stage;
    std::vector<double> total_stage_vec(nstages, 0.0);
    std::vector<double> total_field_vec(nstages, 0.0);

    // One parallel region over the whole grid (visited once, not once per stage),
    // accumulating every life stage per cell. The outer-loop parallel-for gives each
    // thread whole rows, so removeLifeStage only ever touches a cell owned by this thread.
    #pragma omp parallel
    {
        std::vector<double> local_stage(nstages, 0.0);
        std::vector<double> local_field(nstages, 0.0);

        #pragma omp for schedule(dynamic)
        for (int i = 0; i < m_num_y_range; i++) {
            for (int j = 0; j < m_num_x_range; j++) {
                SubPopulation* cell = m_the_subpopulation_array[i][j];
                if (!cell) continue;
                const bool is_farm = cell->isFarm();
                for (int k = 0; k < nstages; k++) {
                    double n = cell->getNumforOneLifeStage(k);
                    if (n > 1e-8) {
                        local_stage[k] += n;
                        if (is_farm) local_field[k] += n;
                    } else if (n > 0.0) {
                        cell->removeLifeStage(k);
                    }
                }
            }
        }

        #pragma omp critical
        {
            for (int k = 0; k < nstages; k++) {
                total_stage_vec[k] += local_stage[k];
                total_field_vec[k] += local_field[k];
            }
        }
    }

    for (int k = 0; k < nstages; k++) {
        m_total_num_each_stage(k)       = total_stage_vec[k];
        m_total_num_each_stage_field(k) = total_field_vec[k];
    }
}

double SubPopulation_Population_Manager::supplyAllPopulationGivenStage(int index) const
{
    if (index < m_num_life_stage) return m_total_num_each_stage(index);
    return 0.0;
}

double SubPopulation_Population_Manager::getTotalSubpopulationInCell(int x_indx, int y_indx) const
{
    SubPopulation* cell = m_the_subpopulation_array[y_indx][x_indx];
    return cell ? cell->getTotalSubpopulation() : 0.0;
}

double SubPopulation_Population_Manager::getSubpopulationInCellLifeStage(int x_indx, int y_indx, int stage) const
{
    SubPopulation* cell = m_the_subpopulation_array[y_indx][x_indx];
    return cell ? cell->getNumforOneLifeStage(stage) : 0.0;
}

unsigned SubPopulation_Population_Manager::GetLiveArraySize(int a_listindex)
{
    return (unsigned)supplyAllPopulationGivenStage(a_listindex);
}

// ============================================================================
// Output
// ============================================================================
bool SubPopulation_Population_Manager::openSubpopulationBaseProbeFile(string a_file_name)
{
    m_subpopulation_base_prb_file.open(a_file_name, ios::out);
    if (!m_subpopulation_base_prb_file) {
        g_msg->Warn(WARN_FILE, "SubPopulation_Population_Manager::openSubpopulationBaseProbeFile(): "
                               "Unable to open probe file", a_file_name);
        exit(1);
    }
    return true;
}

void SubPopulation_Population_Manager::subpopuBaseOutputProbe()
{
    // Written on the first row rather than when the file is opened: the base constructor opens it,
    // but the life-stage names come from the derived class's initialisePopulation(), which runs after.
    if (!m_subpopulation_base_prb_header_written) {
        m_subpopulation_base_prb_file << "Day";
        for (int i = 0; i < m_num_life_stage; i++)
            m_subpopulation_base_prb_file << "\tTotal" << m_ListNames[i];
        for (int i = 0; i < m_num_life_stage; i++)
            m_subpopulation_base_prb_file << "\tField" << m_ListNames[i];
        m_subpopulation_base_prb_file << "\tDaylength\tTemperature\n";
        m_subpopulation_base_prb_first_date  = g_landscape_ptr->SupplyGlobalDate();
        m_subpopulation_base_prb_header_written = true;
    }

    // Days since the population started, counting from 1, so a ten-year run ends at 3650. Measured
    // against the first day of output rather than the landscape's global date, because the landscape
    // runs alone for a burn-in year before the population exists.
    m_subpopulation_base_prb_file
        << g_landscape_ptr->SupplyGlobalDate() - m_subpopulation_base_prb_first_date + 1;
    for (int i = 0; i < m_num_life_stage; i++)
        m_subpopulation_base_prb_file << "\t" << m_total_num_each_stage(i);
    for (int i = 0; i < m_num_life_stage; i++)
        m_subpopulation_base_prb_file << "\t" << m_total_num_each_stage_field(i);
    m_subpopulation_base_prb_file << "\t" << g_landscape_ptr->SupplyDaylength()
                                  << "\t" << getOutputTemperature() << "\n";
    m_subpopulation_base_prb_file.flush();
}

void SubPopulation_Population_Manager::subpopuAOROutputProbe()
{
    const int sizes[4] = {50, 100, 200, 400};
    const int stage = cfg_Subpopu_AOR_Stage.value();
    const double density = cfg_Subpopu_AOR_Density.value();
    int width[4], height[4];
    std::vector<std::vector<double>> sums(4);
    for (int g = 0; g < 4; g++) {
        width[g] = (SimW + sizes[g] - 1) / sizes[g];
        height[g] = (SimH + sizes[g] - 1) / sizes[g];
        sums[g].assign(static_cast<size_t>(width[g]) * height[g], 0.0);
    }
    double total = 0.0;
    for (int iy = 0; iy < m_num_y_range; iy++)
        for (int ix = 0; ix < m_num_x_range; ix++) {
            SubPopulation* cell = m_the_subpopulation_array[iy][ix];
            if (!cell) continue;
            const double n = stage < 0 ? cell->getTotalSubpopulation() : cell->getNumforOneLifeStage(stage);
            if (n <= 0.0) continue;
            total += n;
            const int x = ix * m_sub_w, y = iy * m_sub_h;
            for (int g = 0; g < 4; g++)
                sums[g][static_cast<size_t>(x / sizes[g]) + static_cast<size_t>(y / sizes[g]) * width[g]] += n;
        }
    m_subpopulation_aor_file << m_TheLandscape->SupplyYearNumber() << '\t' << m_TheLandscape->SupplyDayInYear()
                             << '\t' << std::llround(total);
    for (int g = 0; g < 4; g++) {
        int occupied = 0;
        const double threshold = density * sizes[g] * sizes[g];
        for (double s : sums[g])
            if (s >= threshold) occupied++;
        m_subpopulation_aor_file << '\t' << width[g] * height[g] << '\t' << occupied;
    }
    m_subpopulation_aor_file << '\n';
    m_subpopulation_aor_file.flush();
}

// ============================================================================
// Dispersal mask calculation
// ============================================================================
void SubPopulation_Population_Manager::calLongMovementMask()
{
    for (int i = 0; i < m_wind_speed_num; i++) {
        for (int x = -m_long_move_mask_x_num_quarter_array(i);
                 x <= m_long_move_mask_x_num_quarter_array(i); x++) {
            for (int y = -1; y > -m_long_move_mask_y_num_half_array(i) - 1; y--) {
                double dist = std::sqrt((double)(x * m_sub_w) * (x * m_sub_w) +
                                        (double)(y * m_sub_h) * (y * m_sub_h));
                double val = calLandingCurve(dist,
                    m_peak_long_distance  * std::pow(m_scale_wind_speed, i),
                    m_max_long_distance   * std::pow(m_scale_wind_speed, i));

                int j = 0; // North wind base
                double cx = (double)x, cy = (double)y;
                double mag = std::sqrt(cx * cx + cy * cy);
                double cos_val = (mag > 0.0)
                    ? (cy * m_wind_direction_array(j, 1) + cx * m_wind_direction_array(j, 0))
                      / (mag * std::sqrt(m_wind_direction_array(j, 0) * m_wind_direction_array(j, 0)
                                       + m_wind_direction_array(j, 1) * m_wind_direction_array(j, 1)))
                    : 0.0;

                m_landing_masks[i][j](-y - 1,
                    m_long_move_mask_x_num_quarter_array(i) + x) = val * cos_val;
            }
        }

        double min_val = m_landing_masks[i][0](m_long_move_mask_y_num_half_array(i) - 1,
                                               m_long_move_mask_x_num_quarter_array(i));
        m_landing_masks[i][0] = (m_landing_masks[i][0].array() < min_val)
                                  .select(0.0, m_landing_masks[i][0]);
        double sum = m_landing_masks[i][0].sum();
        if (sum > 0.0) m_landing_masks[i][0].array() /= sum;

        m_landing_masks[i][3] = m_landing_masks[i][0].transpose();
        m_landing_masks[i][2] = m_landing_masks[i][0].rowwise().reverse();
        m_landing_masks[i][1] = m_landing_masks[i][3].colwise().reverse();
    }
}

double SubPopulation_Population_Manager::calLandingCurve(double a_dis, double a_peak, double a_furthest)
{
    if (a_dis <= a_peak && a_dis > 0.0)
        return -a_dis * a_dis + 2.0 * a_peak * a_dis;
    if (a_dis > a_peak && a_dis <= a_furthest)
        return a_peak * a_peak * std::pow(a_furthest + 1.0 - a_dis, 2.0)
               / std::pow(a_furthest + 1.0 - a_peak, 2.0);
    return 0.0;
}

// ============================================================================
// Next-stage / offspring — base implementations
// ============================================================================
int SubPopulation_Population_Manager::calNextStage(int current_stage, double density)
{
    if (current_stage == 3 || current_stage == 4) return -1;
    if (current_stage < 2) return current_stage + 1;
    if (density >= 0.0)
        return (density < cfg_Subpopu_Density_Threshold.value()) ? 4 : 3;
    return -1;
}

int SubPopulation_Population_Manager::calOffspringStage(int current_stage, double* offspring_num,
    double /*a_age*/, double /*a_density*/, double /*a_growth_stage*/,
    double* /*a_proportion*/, bool /*winter_host_flag*/)
{
    if (current_stage == 3 || current_stage == 4) { *offspring_num = 1; return 0; }
    *offspring_num = 0;
    return -1;
}

// ============================================================================
// Host logic
// ============================================================================
bool SubPopulation_Population_Manager::isWinterHostTole(TTypesOfLandscapeElement a_ele) const
{
    return std::count(m_winter_hosts_tole.begin(), m_winter_hosts_tole.end(), a_ele) > 0;
}
bool SubPopulation_Population_Manager::isSummerHostTole(TTypesOfLandscapeElement a_ele) const
{
    return std::count(m_summer_hosts_tole.begin(), m_summer_hosts_tole.end(), a_ele) > 0;
}
bool SubPopulation_Population_Manager::isWinterHostToc(TTypesOfCrops a_ele) const
{
    return std::count(m_winter_hosts_toc.begin(), m_winter_hosts_toc.end(), a_ele) > 0;
}
bool SubPopulation_Population_Manager::isSummerHostToc(TTypesOfCrops a_ele) const
{
    return std::count(m_summer_hosts_toc.begin(), m_summer_hosts_toc.end(), a_ele) > 0;
}

void SubPopulation_Population_Manager::readHosts(string a_file_name)
{
    m_winter_hosts_tole.clear(); m_winter_hosts_tole_period.clear(); m_winter_hosts_tole_period_map.clear();
    m_winter_hosts_toc.clear();
    m_summer_hosts_tole.clear(); m_summer_hosts_tole_period.clear(); m_summer_hosts_tole_period_map.clear();
    m_summer_hosts_toc.clear();

    ifstream ist(a_file_name, ios::in);
    if (!ist.is_open()) {
        // Without the host file no cell is suitable and the run would silently contain no individuals.
        g_msg->Warn(WARN_FILE, "SubPopulation_Population_Manager::readHosts(): cannot open host file ", a_file_name);
        cerr << "Cannot open host file " << a_file_name << endl;
        exit(1);
    }
    string one_line; string host_id; int month_id;

    getline(ist, one_line);
    istringstream iss(one_line);
    int summer_winter; iss >> summer_winter;
    if (summer_winter == 1) { m_mul_hosts_flag = false; m_summer_host_on = true;  m_winter_host_on = false; }
    if (summer_winter == 2) { m_mul_hosts_flag = true;  m_winter_host_on = true;  m_summer_host_on = false; }

    // Summer tole
    getline(ist, one_line); iss = istringstream(one_line);
    int temp_index = -1;
    while (iss >> host_id) {
        temp_index++;
        if (host_id != "NONE") {
            TTypesOfLandscapeElement tole = m_TheLandscape->TranslateEleTypesFromString(host_id);
            m_summer_hosts_tole.push_back(tole);
            m_summer_hosts_tole_period_map.insert({tole, temp_index});
        }
    }

    // Summer tole period
    getline(ist, one_line); iss = istringstream(one_line);
    while (iss >> month_id) {
        if (month_id < 0) break;
        vector<int> period(2);
        period[0] = month_id; iss >> month_id; period[1] = month_id;
        m_summer_hosts_tole_period.push_back(period);
    }

    // Summer toc
    getline(ist, one_line); iss = istringstream(one_line);
    string veg_str;
    while (iss >> veg_str)
        if (veg_str != "NONE")
            m_summer_hosts_toc.push_back(g_farmmanager->TranslateCropCodes(veg_str));

    // Winter tole
    getline(ist, one_line); iss = istringstream(one_line);
    temp_index = -1;
    while (iss >> host_id) {
        temp_index++;
        if (host_id != "NONE") {
            TTypesOfLandscapeElement tole = m_TheLandscape->TranslateEleTypesFromString(host_id);
            m_winter_hosts_tole.push_back(tole);
            m_winter_hosts_tole_period_map.insert({tole, temp_index});
        }
    }

    // Winter tole period
    getline(ist, one_line); iss = istringstream(one_line);
    while (iss >> month_id) {
        if (month_id < 0) break;
        vector<int> period(2);
        period[0] = month_id; iss >> month_id; period[1] = month_id;
        m_winter_hosts_tole_period.push_back(period);
    }

    // Winter toc
    getline(ist, one_line); iss = istringstream(one_line);
    while (iss >> veg_str)
        if (veg_str != "NONE")
            m_winter_hosts_toc.push_back(g_farmmanager->TranslateCropCodes(veg_str));
}

// ============================================================================
// Population initialisation — base (generic, not used directly)
// ============================================================================
void SubPopulation_Population_Manager::initialisePopulation()
{
    m_ListNames[0] = "Egg";
    m_ListNames[1] = "Larva";
    m_ListNames[2] = "Pupa";
    m_ListNames[3] = "Adult";
    m_ListNames[4] = "Adult wingless";
    m_SimulationName = "General Subpopulation Simulation";

    readHosts("Subpopulation/subpopulation_default_host.txt");
    m_flying_life_stage_array.push_back(3);
    m_landing_life_stage_array.push_back(4);
    m_local_moving_life_stage_array.push_back(3);

    int index_cell_i = 0;
    struct_SubPopulation* sp = new struct_SubPopulation;
    sp->NPM = this;
    sp->L   = g_landscape_ptr;

    for (int i = 0; i < SimW; i += m_sub_w) {
        int index_cell_j = 0;
        for (int j = 0; j < SimH; j += m_sub_h) {
            sp->x          = i + m_sub_w / 2;
            sp->y          = j + m_sub_h / 2;
            sp->w          = m_sub_w;
            sp->h          = m_sub_h;
            sp->NPM        = this;
            sp->index_x    = index_cell_i;
            sp->index_y    = index_cell_j;
            sp->starting_popu_density = &m_cell_popu_density(index_cell_j, index_cell_i);
            sp->starting_suitability  = &m_cell_suitability(index_cell_j, index_cell_i);

            TTypesOfLandscapeElement lt = g_landscape_ptr->SupplyElementType(i, j);
            if (isSummerHostTole(lt)) {
                sp->empty_flag = false;
                m_the_subpopulation_array[index_cell_j][index_cell_i] = CreateObjects(nullptr, sp, 1000);
                m_cell_suitability(index_cell_j, index_cell_i) = 1.0;
            } else {
                sp->empty_flag = true;
                m_the_subpopulation_array[index_cell_j][index_cell_i] = CreateObjects(nullptr, sp, 0);
                m_cell_suitability(index_cell_j, index_cell_i) = 0.0;
            }

            int poly_id = m_TheLandscape->SupplyPolyRefIndex(sp->x, sp->y);
            m_vec_subpopulation_pointers_polygon[poly_id].push_back(
                m_the_subpopulation_array[index_cell_j][index_cell_i]);
            index_cell_j++;
        }
        index_cell_i++;
    }
    delete sp;
}

SubPopulation* SubPopulation_Population_Manager::CreateObjects(TAnimal* /*pvo*/,
                                                               struct_SubPopulation* data,
                                                               int number)
{
    SubPopulation* obj = new SubPopulation(
        data->x, data->y, data->L, data->NPM,
        data->empty_flag, data->index_x, data->index_y,
        data->starting_suitability, data->starting_popu_density,
        number);

    if (number > 0)
        obj->addToCohort(tos_Egg, (double)number, 0.0, 0.0, getDevThreshold(tos_Egg));

    return obj;
}

void SubPopulation_Population_Manager::SetNoProbesAndSpeciesSpecificFunctions(int /*a_pn*/)
{
    m_TheLandscape->SetSpeciesFunctions(g_Species);
}
