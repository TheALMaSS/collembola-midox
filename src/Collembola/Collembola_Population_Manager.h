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
/** \file Collembola_Population_Manager.h
\brief <B>Collembola population manager: the grid of cells, the daily schedule and the laboratory functions.</B>

Version of Jun. 2026, revised Oct. 2026 \n
By Xiaodong Duan \n \n

Holds every configuration parameter of the model (declared in Collembola_Population_Manager.cpp), the
functions fitted to laboratory data in the Formal Model (Xie et al. 2026), the food availability model
and the development step applied to all cells each day.
*/

#ifndef Collembola_Population_ManagerH
#define Collembola_Population_ManagerH

#include <Landscape/ls.h>
#include "../SubPopulation/SubPopulation_Population_Manager.h"
#include "../SubPopulation/SubPopulation.h"
#include <vector>
#include <map>
#include <fstream>

class Collembola;
class Landscape;
class Collembola_Population_Manager;

extern CfgFloat cfg_CollembolaDispersalCapacityFraction;
extern CfgFloat cfg_CollembolaFoodScoreDispersalThreshold;
extern CfgFloat cfg_CollembolaAdultDispersalFraction;
extern CfgFloat cfg_CollembolaDispersalMergeTolerance;
extern CfgFloat cfg_CollembolaEggPredationRate;
extern CfgFloat cfg_CollembolaDroughtRefugeFraction;
extern CfgFloat cfg_CollembolaDroughtRefugeCap;
extern CfgFloat cfg_CollembolaJuvenilePredationRate;
extern CfgFloat cfg_CollembolaAdultPredationRate;
extern CfgFloat cfg_CollembolaCompetitionCapacity;
extern CfgFloat cfg_CollembolaCompetitionStrength;
extern CfgFloat cfg_CollembolaInsecticideMortality;
#ifdef __SEWAGE_SLUDGE
extern CfgBool  cfg_SludgeOMEnable;
extern CfgFloat cfg_SludgeOMMaxBonus;
extern CfgFloat cfg_SludgeOMHalfSat;
extern CfgFloat cfg_CollembolaSludgeUptakeRate;
extern CfgFloat cfg_CollembolaSludgeElimRate;
extern CfgFloat cfg_CollembolaSludgeThreshold;
extern CfgFloat cfg_CollembolaSludgeSlope;
extern CfgBool  cfg_CollembolaSludgeEggsExposed;
#endif

/** \brief Creation data for a Collembola cell object (position, size, grid index, habitat flags). */
class struct_Collembola
{
public:
    int x, y, w, h, species;
    Landscape*                     L;
    Collembola_Population_Manager* NPM;
    double* starting_popu_density;
    double* starting_suitability;
    int index_x;
    int index_y;
    bool empty_flag;   ///< true for cells that start without animals (not soil habitat).
    bool farm_flag;    ///< true for arable fields, which carry the farm-management food modifier.
};

/**
\brief Population manager of the cohort-based Collembola (*Folsomia candida*) model.

Creates the grid of Collembola cells, caches the landscape-wide daily temperature and the
temperature-dependent mortality rates, and advances development in every cell. Development rates are the
minimum of a temperature rate (Lobry-Rosso-Flandrois cardinal-temperature model, calculate_lrf()) and a
soil-water rate (piecewise functions of the Formal Model); the juvenile rate is further scaled by the
cell's food availability. The rate is a daily fraction of the stage: a cohort moves to the next stage
when its development progress reaches 1, and adults that complete their stage die (senescence).
*/
class Collembola_Population_Manager : public SubPopulation_Population_Manager
{
private:
    /** \brief Landscape-wide daily temperature driver (deg C): soil temperature 0-7 cm, or air temperature with
        COLLEMBOLA_SOIL_TEMPERATURE false; cached in updateDevelopmentSeason(). */
    double m_daily_temp;
    /** \brief Dispersal log (COLLEMBOLA_DISPERSAL_LOG_FILE); not open when the key is empty. */
    std::ofstream m_dispersal_log;
    /** \brief For field cells: grid distance (Chebyshev, cells) to the nearest soil-habitat cell that is not a field;
        -1 for other cells. Computed once for the dispersal log. */
    std::vector<int> m_edge_distance;
    /** \brief Opens the dispersal log and computes m_edge_distance; called at the end of initialisePopulation(). */
    void openDispersalLog();
    /** \brief Writes one line of the dispersal log; called by deliverDispersers() before the outboxes are emptied. */
    void writeDispersalLog();
    /** \brief Test log of the recovery analysis (COLLEMBOLA_TEST_RECT_LOG_FILE); not open when unset. */
    std::ofstream m_test_rect_log;
    /** \brief Opens the test log; called at the end of initialisePopulation(). */
    void openTestRectLog();
    /** \brief Writes one line of the test log; called at the end of DoLast(). */
    void writeTestRectLog();

public:
    /** \brief Builds the manager and the cell grid (initialisePopulation()). No flying stages. */
    Collembola_Population_Manager(Landscape* L);
    virtual ~Collembola_Population_Manager() = default;

    /** \brief Required by the base class; returns 0 because development is computed per cell in
        doDevelopment() from each cell's soil water and food availability. */
    virtual double getDailyDevIncrement(int stage) override;
    /** \brief Daily development increment of a stage in one cell, from today's temperature, the cell's
        soil water potential and (juveniles only) its food availability. */
    double getDailyDevIncrementCell(int stage, double soil_water, double a_food_availability);

    /** \brief Advances development of every cohort in every cell and moves completed cohorts to the
        next stage (adults completing their stage are removed). Runs in DoLast(), after all cells' Step(). */
    virtual void doDevelopment() override;
    /** \brief Caches the temperature part of each stage's daily mortality (same for all cells). */
    virtual void updateMortalityRates() override;
    /** \brief Stage sequence egg -> juvenile -> adult; returns -1 for adults (death at the end of the stage). */
    virtual int calNextStage(int current_stage, double density) override;

    /** \brief Delivers today's dispersers (phase 2 of adult dispersal), then runs the base DoLast()
        (development, totals, output). */
    virtual void DoLast() override;
    /** \brief Phase 2 of adult dispersal: every soil-habitat cell collects its share of each neighbour's
        outbox, neighbours visited in a fixed order; then all outboxes are emptied. Parallel over rows; a cell
        writes only to itself, so no locks are needed and the result does not depend on threads. */
    void deliverDispersers();

    /** \brief Caches today's landscape-wide temperature driver (soil 0-7 cm, or air if COLLEMBOLA_SOIL_TEMPERATURE is false). Called first in DoFirst(). */
    virtual void updateDevelopmentSeason() override;

    /** \brief Builds the grid: one cell per COLLEMBOLA_GRID_WIDTH x COLLEMBOLA_GRID_HEIGHT square; soil
        habitat cells (element types with food availability > 0) start with 100 adults. */
    virtual void initialisePopulation() override;
    /** \brief Creates one cell and, if number > 0, gives it that many adults as one cohort. */
    Collembola* CreateObjects(struct_Collembola* data, int number);

    /** \brief Lobry-Rosso-Flandrois cardinal-temperature model (CTMI): rate at a_temperature from the
        optimum rate and the minimum, optimum and maximum temperatures; zero outside (Tmin, Tmax).
        Used for development and egg laying against temperature (Formal Model Tables 1-2). */
    double calculate_lrf(double a_optimum_rate, double a_optimum_temperature,
                         double a_max_temperature, double a_min_temperature,
                         double a_temperature);

    // ---- Development rate functions (temperature, soil water) ----
    /** \brief Egg development rate (per day) against temperature: CTMI, Formal Model Table 1. */
    double calculate_growth_rate_eggs_temperature(double a_temperature);
    /** \brief Juvenile-to-adult development rate (per day) against temperature: CTMI, Formal Model Table 1. */
    double calculate_growth_rate_juveniles_temperature(double a_temperature);
    /** \brief Adult (senescence) rate (per day) against temperature: CTMI, Formal Model Table 1. */
    double calculate_growth_rate_adults_temperature(double a_temperature);
    /** \brief Egg development rate against soil water potential: plateau, linear decline, zero (Formal Model Eq. 8). */
    double calculate_growth_rate_eggs_soil_water(double a_soil_moisture);
    /** \brief Juvenile development rate against soil water potential: plateau, linear decline, zero (Eq. 9). */
    double calculate_growth_rate_juveniles_soil_water(double a_soil_moisture);
    /** \brief Adult rate against soil water potential: constant 0.052/day up to the drought-quiescence
        cutoff (COLLEMBOLA_ADULT_MAX_SOIL_WATER_POTENTIAL, 0.56 MPa), zero beyond it. */
    double calculate_growth_rate_adults_soil_water(double a_soil_moisture);

    /** \brief Egg and adult development take no food term: the embryo lives on yolk, and the adult
        transition is the senescence clock. Only the juvenile rate is scaled, by food availability. */
    double calculate_weighted_growth_rate_eggs(double a_temperature, double a_soil_moisture, double a_food_availability);
    double calculate_weighted_growth_rate_juveniles(double a_temperature, double a_soil_moisture, double a_food_availability);
    double calculate_weighted_growth_rate_adults(double a_temperature, double a_soil_moisture, double a_food_availability);

    // ---- Reproduction rate ----
    /** \brief Eggs per adult per day (forwards to calculate_daily_egg_number()). */
    double getDailyEggNumber(double a_temperature, double a_soil_moisture, double a_food_score);
    /** \brief Eggs per adult per day against temperature: CTMI, Formal Model Table 2 (peak 5.58 at 18.8 deg C). */
    double calculate_daily_egg_number_temperature(double a_temperature);
    /** \brief Eggs per adult per day against soil water potential: product of a wet and a dry logistic
        shoulder in log10(psi): dry side fitted to juveniles produced in soil (Wang et al. 2022), wet side from
        Bicho et al. (2025); replaces Formal Model Eq. 15. */
    double calculate_daily_egg_number_soil_water(double a_soil_moisture);
    /** \brief Eggs per adult per day: minimum of the temperature and soil water responses (Eq. 14).
        The food argument is not used: food does not limit egg laying in this implementation. */
    double calculate_daily_egg_number(double a_temperature, double a_soil_moisture, double a_food_score);

    // ---- Mortality rate functions ----
    /** \brief Log-logistic mortality c + (1 - c) / (1 + exp(b (ln x - ln e))), with c = a_para1,
        b = a_para2, e = a_para3; returns c for x <= 0. Formal Model Tables 3-4. */
    double calculate_log_logistic_mortality(double a_variable, double a_para1, double a_para2, double a_para3);
    /** \brief Quadratic mortality a x^2 + b x + c (juvenile temperature mortality below 20 deg C). */
    double calculate_quadratic_mortality(double a_variable, double a_para1, double a_para2, double a_para3);
    /** \brief Daily egg mortality against temperature (log-logistic, Formal Model Table 3). */
    double calculate_daily_egg_mortality_temperature(double a_temperature);
    /** \brief Daily juvenile mortality against temperature: quadratic below 20 deg C, log-logistic above (Table 3). */
    double calculate_daily_juvenile_mortality_temperature(double a_temperature);
    /** \brief Daily adult mortality against temperature (log-logistic, Table 3). */
    double calculate_daily_adult_mortality_temperature(double a_temperature);
    /** \brief Daily egg mortality against soil water potential: log-logistic refit to Holmstrup (2019),
        floor 0, slope -3.11, median 1.68 MPa (Formal Model Table 4 had 0.044 / -51.3 / 1.34). */
    double calculate_daily_egg_mortality_soil_water(double a_soil_moisture);
    /** \brief Daily juvenile mortality against soil water potential: zero up to 0.0147 MPa, then the adult
        curve (COLLEMBOLA_JUVENILE_SOIL_WATER_CURVE 1, default) or the drought part of the egg curve (0). */
    double calculate_daily_juvenile_mortality_soil_water(double a_soil_moisture);
    /** \brief Daily adult mortality against soil water potential (log-logistic, Formal Model Table 4; LD50 16.07 MPa). */
    double calculate_daily_adult_mortality_soil_water(double a_soil_moisture);
    /** \brief Temperature + soil water + predation for eggs. Not used in the daily loop (the cell sums the
        components itself, Collembola::doMortality()); kept for analysis and tests. */
    double calculate_daily_egg_mortality(double a_temperature, double a_soil_moisture);
    /** \brief As calculate_daily_egg_mortality(), for juveniles. Not used in the daily loop. */
    double calculate_daily_juvenile_mortality(double a_temperature, double a_soil_moisture);
    /** \brief As calculate_daily_egg_mortality(), for adults. Not used in the daily loop. */
    double calculate_daily_adult_mortality(double a_temperature, double a_soil_moisture);

    // ---- Food score ----
    /** \brief Food score = availability (A) x temperature response x soil moisture response, each response
        a three-level step (Formal Model Eqs. 11-12; scores 0.2 / 0.6 / 1.0). A is supplied by the cell
        (habitat- and management-dependent); pass 1.0 to recover the formal model, where food is always
        present. Since food availability alone limits juvenile development, the score is used only by the
        food-shortage dispersal trigger. */
    double calculate_food_score(double a_temperature, double a_soil_moisture,
                                double a_availability = 1.0);

    // ---- Food availability (A) ----
    /** \brief Base food availability for a landscape element type. Non-habitat returns 0. */
    double calculate_habitat_availability(TTypesOfLandscapeElement a_tole);
    /** \brief Arable-field availability modifier: a cultivation knock-down with linear recovery,
        root-derived food from the growing crop (a_root_food, 0-1), and a lagged crop-residue pulse,
        capped at COLLEMBOLA_FOOD_FIELD_MAX. */
    double calculate_field_availability(int a_days_since_cultivation, double a_cultivation_floor,
                                        int a_days_since_harvest, double a_root_food);
    /** \brief Floor that a cultivation event sets: ploughing, or shallow (non-inverting) cultivation. */
    double supplyCultivationFloor(bool a_shallow) const;
    /** \brief Cultivation part of the field modifier: linear recovery from a_floor to 1. */
    double calculate_disturbance(int a_days_since_cultivation, double a_floor) const;
    /** \brief Root-food level the crop is driving towards, 0-1, from its green biomass (g/m2). */
    double calculate_root_food_target(double a_green_biomass) const;
    /** \brief Daily first-order rate at which the cell's root food follows its target. */
    double supplyRootFoodRate() const;
    /** \brief COLLEMBOLA_FOOD_ROOT_LAG_DAYS: also the time root food is held after a cut or grazing. */
    int supplyRootLagDays() const;
    /** \brief Today's temperature driver (deg C): soil (0-7 cm) or air temperature, see COLLEMBOLA_SOIL_TEMPERATURE.
        Cached in updateDevelopmentSeason(), which runs before any cell's BeginStep(). */
    double supplyDailyTemperature() const { return m_daily_temp; }
    /** \brief The temperature written to the population output: the driver actually used. */
    virtual double getOutputTemperature() const override { return m_daily_temp; }
#ifdef __SEWAGE_SLUDGE
    /** \brief Saturating food bonus from sludge organic matter, added to food availability
     * (capped at 1.0 by the caller) exactly as the crop-residue pulse is. */
    double calculate_field_om_bonus(double a_om_kg_m2);
#endif

    /** \brief End of the Collembola day: accumulate and write the normal-density table (N_ref) if
        COLLEMBOLA_NREF_OUTPUT_FILE is set, and flush the predators' daily prey-link output. Runs
        after the predators, which step earlier in species order. */
    virtual void doSpeciesLastThing() override;

private:
    /** \brief N_ref for the current year: per landscape-element type (of the element under the
        cell's location), that type's mean prey density (juveniles + adults per m2) by day of year.
        Written out as one block per year on 31 December. */
    std::map<int, std::vector<double>> m_nref_sum;
    /** \brief Element type under each cell's location, cached on first use (-1 = no cell). */
    std::vector<int> m_cell_tole;
};

#endif
