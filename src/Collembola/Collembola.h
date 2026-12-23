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
/** \file Collembola.h
\brief <B>Collembola cell class: the springtails of one 10 x 10 m grid cell, held as cohorts.</B>

The ALMaSS implementation of the *Folsomia candida* Formal Model (Xie et al. 2026) is cohort based, not
individual based. The landscape is covered by a grid of Collembola cells (COLLEMBOLA_GRID_WIDTH x
COLLEMBOLA_GRID_HEIGHT m). Each cell holds one CohortList per life stage (egg, juvenile, adult), inherited
from SubPopulation; a cohort carries a number of animals and their shared development progress. The cell
carries the processes that depend on where it is: food availability, mortality, reproduction and adult
dispersal. Development is advanced centrally by Collembola_Population_Manager::doDevelopment(), which
reads each cell's soil water and food availability.
*/

#ifndef CollembolaH
#define CollembolaH

/** \brief Life stages of the Collembola model, used as indices into the per-stage cohort lists. Juveniles
    and adults are the stages counted in field samples (extraction does not recover eggs). */
enum Collembola_Object : int
{
    toc_Egg = 0,      ///< Egg: develops on yolk; exempt from competition mortality; own drought curve.
    toc_Juvenile,     ///< Juvenile: the only stage whose development is limited by food availability.
    toc_Adult,        ///< Adult: lays eggs; its development is the senescence clock; the only dispersing stage.
    toc_count         ///< Number of life stages.
};

/**
\brief The springtails of one grid cell, held as cohorts of eggs, juveniles and adults.

Inherits the cohort storage, locking and bookkeeping from SubPopulation. Each day the population manager
calls, for every cell, BeginStep() (food availability from habitat, farm events and crop) and then
SubPopulation::Step(), which runs doMortality(), doMovement() and doReproduction() under the cell lock;
development is applied afterwards for all cells by Collembola_Population_Manager::doDevelopment().

The soil water potential of the cell is read from the landscape's daily soil-water balance
(Landscape::SupplySoilWaterPotential(), surface layer 0-7 cm) at the cell centre; temperature is the
landscape-wide daily soil temperature of the top 7 cm (COLLEMBOLA_SOIL_TEMPERATURE; air temperature if false). All process rates are per day and act on cohort numbers, so
mortality removes the fraction rate x N from each cohort (no demographic stochasticity).
*/
class Collembola : public SubPopulation
{
public:
    /** \brief Creates an empty cell at landscape coordinates (p_x, p_y) and grid index (a_index_x, a_index_y).
        a_farm_flag marks arable fields, the only cells with the farm-management food modifier. The
        starting adults are added by Collembola_Population_Manager::CreateObjects(). */
    Collembola(int p_x, int p_y, Landscape* p_L,
               SubPopulation_Population_Manager* p_NPM,
               bool a_empty_flag, int a_index_x, int a_index_y,
               double* p_suitability = nullptr, double* p_weight_density = nullptr,
               bool a_farm_flag = false);

    virtual ~Collembola() = default;

    /** \brief Daily update of the cell's food: habitat level, cultivation and harvest counters, lagged
        root food from the crop's green biomass, and the food score used by the dispersal trigger. Runs
        for every cell, occupied or not, before any cell's Step(). */
    virtual void BeginStep()      override;
    /** \brief Daily mortality per stage: temperature + soil water + predation (+ competition for
        juveniles and adults), summed and applied as a fraction of each cohort. */
    virtual void doMortality()    override;
    /** \brief Adults lay eggs: number of adults x daily egg number (minimum of the temperature and soil
        water responses). New eggs form one new cohort. */
    virtual void doReproduction() override;
    /** \brief Adult dispersal, phase 1 (during Step()): when the cell is crowded relative to its capacity
        or its food score is low, a fraction of the adults leaves into this cell's own outbox. Nothing is
        written into other cells; arrivals are made by receiveDispersersFrom() in phase 2. */
    virtual void doMovement()     override;

    /** \brief true if adults left this cell today (phase 1) and await delivery. */
    bool hasDispersers() const { return m_disperser_targets > 0; }
    /** \brief Which trigger fired in today's doMovement(): 0 none, 1 crowding, 2 food shortage, 3 both (for the
        dispersal log). */
    int supplyDispersalTrigger() const { return m_dispersal_trigger; }
    /** \brief Adults in this cell's outbox today. */
    double supplyDisperserTotal() const { double t = 0.0; for (const Cohort& c : m_dispersers) t += c.population; return t; }
    /** \brief Adult dispersal, phase 2: adds this cell's share (1/n of the source's outbox, n = the
        source's suitable neighbours) of a neighbour's dispersers. Called for every suitable cell from
        Collembola_Population_Manager::deliverDispersers(); the cell writes only to itself. */
    void receiveDispersersFrom(const Collembola& a_source);
    /** \brief Merges adult cohorts closer than COLLEMBOLA_DISPERSAL_MERGE_TOLERANCE in development progress;
        called once per cell that received dispersers. */
    void mergeAdultCohorts();
    /** \brief Empties the outbox after all arrivals of the day are delivered. */
    void clearDispersers();
    /** \brief Soil water potential (MPa, positive = drier) of the surface layer at the cell centre, as read from the
        landscape at the start of today's BeginStep(). */
    virtual double getSoilWater() const override;
    /** \brief Suitability 1 for soil habitat (an element type with food availability > 0), else 0.
        Replaces the framework's host-plant rule, which was written for the aphid models and left every
        Collembola cell unsuitable, so that no adult could disperse. */
    virtual void calSuitability() override;

    /** \brief Starvation mortality from crowding, added to the additive per-stage mortality for
        juveniles and adults. The cell's carrying capacity is the configured maximum scaled by its
        food availability, so a cell that has lost its food to the plough supports proportionately
        fewer animals. Returns zero at or below capacity. */
    virtual double calCellRelatedMortalityWeight() override;

    /** \brief How many animals per m2 this cell's food can support: the configured maximum scaled by
        food availability. Both the starvation mortality and the crowding trigger for dispersal are
        measured against it, so the two read the same food model. */
    double supplyCarryingCapacity() const;

    /** \brief Food score (availability x temperature x soil moisture). Used for the food-shortage
        dispersal trigger, whose threshold is calibrated against the full product. */
    double supplyFoodScore() const { return m_food_score; }
    /** \brief Food availability alone (habitat x farm management), without the temperature and
        soil-moisture terms. This is what limits juvenile development: the animal's own response to
        temperature and soil moisture is already carried by the fitted development curves, so
        scaling development by the full food score would count both drivers twice. */
    double supplyFoodAvailability() const { return m_food_availability; }

#ifdef __SEWAGE_SLUDGE
    /** \brief Toxic units carried by the animals in this cell: the per chemical body burden divided
        by each chemical's soil PNEC and summed, so the chemicals are commensurable. Dimensionless,
        and above 1 by definition means the mixture is expected to cause harm. Zero if this cell has
        never been exposed. */
    double supplySludgeToxicUnits() const;
    /** \brief The per-chemical body burden of this cell's cohort (empty if never exposed), read by
        the predators that eat it (CollembolaPreyLink). */
    const std::vector<double>& supplySludgeBurden() const { return m_sludge_burden; }
#endif

private:
    /** \brief Poll today's farm events and age the management counters. Only meaningful on fields. */
    void updateManagementCounters();

#ifdef __SEWAGE_SLUDGE
    /** \brief Body burden of the cohort occupying this cell, one entry per chemical, in the same
        mg/m2 units as the element load it is taken up from.

        Carried by the cell rather than by individuals, because a cohort model has no individuals:
        the burden is a property of the cell's exposure history, and neither reproduction nor
        mortality redistributes it. Left empty until this cell is first exposed, which is the common
        case across a landscape where only a small share of field years are ever treated. */
    std::vector<double> m_sludge_burden;
    /** \brief Species-specific toxic units of this cell's burden (SLUDGE_TOX_MODE species), reproduction
        (Σ C/EC50) and survival (Σ C/LC50), C = burden / soil mass per m2 = soil-equivalent mg/kg.
        Updated once per day with the burden. */
    double m_tuR = 0.0;
    double m_tuS = 0.0;
#endif

    /** \brief Today's soil water potential (MPa) at the cell centre, cached by BeginStep(). */
    double m_soil_water        = 0.0;
    /** \brief Today's food score: availability x step responses to temperature and soil moisture
        (Collembola_Population_Manager::calculate_food_score()). Used only by the food-shortage dispersal
        trigger. */
    double m_food_score        = 0.0;
    /** \brief Today's food availability A (habitat level x field modifier on fields). Scales juvenile
        development and sets the carrying capacity K = COLLEMBOLA_COMPETITION_CAPACITY x A. */
    double m_food_availability = 0.0;

    /** \brief Days since the last cultivation and the last harvest on this cell. The landscape only
        reports the events of the current day, so the counters are maintained here. Initialised
        large so that a cell starts undisturbed. */
    int m_days_since_cultivation = 9999;
    int m_days_since_harvest     = 9999;
    /** \brief Floor set by the last cultivation (ploughing or shallow), from which food recovers. */
    double m_cultivation_floor = 1.0;
    /** \brief Root-derived food from the growing crop, 0-1, following the crop's green biomass with a
        lag (COLLEMBOLA_FOOD_ROOT_LAG_DAYS). */
    double m_root_food = 0.0;
    /** \brief Days left during which root food may not fall: set by cutting, mowing and grazing (the roots stay
        when the shoots are removed), cleared by ploughing. */
    int m_root_hold_days = 0;
    /** \brief True on the day an insecticide or biocide spray reached this cell: set by updateManagementCounters(),
        read by doMortality() (COLLEMBOLA_INSECTICIDE_MORTALITY). */
    bool m_insecticide_today = false;
    /** \brief True when dispersers arrived since the last mortality step: the adult stage is then exempt from the
        SUBPOPU_MIN_CELL_POPULATION removal for one day, so that a trickle of arrivals can recolonise an empty cell. */
    bool m_received_dispersers = false;

    /** \brief Adults that left this cell today (phase 1 of dispersal), held until delivery in DoLast(). */
    std::vector<Cohort> m_dispersers;
    /** \brief Number of suitable neighbours the dispersers are split among (0 = none left today). */
    int m_disperser_targets = 0;
    /** \brief Today's dispersal trigger (0 none, 1 crowding, 2 food, 3 both); reset with the outbox. */
    int m_dispersal_trigger = 0;
#ifdef __SEWAGE_SLUDGE
    /** \brief Body burden of the cell at departure, carried by its dispersers (a snapshot, because the
        cell's own burden may change through arrivals in the same delivery pass). */
    std::vector<double> m_disperser_burden;
#endif
};

#endif
