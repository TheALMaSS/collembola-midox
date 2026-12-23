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
/** \file CollembolaPreyLink.h
\brief <B>One-way link from the Collembola grid to two of its predators, Bembidion and Erigone.</B>

When COLLEMBOLA_PREY_ON is set, a Collembola population runs in the same simulation as the
predator(s), and each predator individual reads the Collembola cell it stands in:

- **Food.** Prey density relative to its normal (no-sludge) level for the same simulation year, day
  and habitat type, F = N / N_ref (capped; scaled on fields so the no-sludge mean is 1), gives a food
  factor 1 - w + w * min(F, cap), where w is the Collembola share of the predator's diet. It scales
  Erigone's daily development steps and eggs per sac, and Bembidion's eggs. With the link off, or
  for any other species, the factor is exactly 1 and no random number is drawn, so runs without the
  link are unchanged.
- **Dose** (sludge build only). The predator eats the toxic units its prey carry; Bembidion larvae
  and pupae also take them up from the soil. Burdens are kept as two numbers, metals (chemicals that
  do not degrade) and organics, because uptake and loss differ between the two classes but not
  within them in the data we have, and the toxic-unit sum is linear in the chemicals.

Nothing flows back: predators do not deplete Collembola. Predators step before Collembola each day
(species order), so they read yesterday's prey.
*/

#ifndef CollembolaPreyLinkH
#define CollembolaPreyLinkH

#ifdef __SEWAGE_SLUDGE
#include "../Landscape/SludgeChemTable.h"
#endif

class Collembola_Population_Manager;
class Landscape;

namespace CollembolaPreyLink
{
	/** \brief The predators that can read the link. Any other species passes pred_none. */
	enum Predator : int { pred_none = -1, pred_Bembidion = 0, pred_Erigone = 1, pred_count = 2 };

	/** \brief Connect the link to the Collembola population of this run and load N_ref. */
	void SetSource(Collembola_Population_Manager* a_coll);
	/** \brief True once a Collembola population is connected (COLLEMBOLA_PREY_ON). */
	bool IsOn();
	/** \brief Food factor at (x,y): 1 - w + w * min(N / N_ref, cap). Exactly 1 when the link is off,
		for pred_none, or where no N_ref value exists. */
	double FoodFactor(int a_pred, int a_x, int a_y);
	/** \brief Collembola juveniles + adults per m2 in the cell at (x,y); eggs are not prey. */
	double PreyDensity(int a_x, int a_y);
	/** \brief Whether the Collembola cell at (x,y) is a farm (field) cell. */
	bool IsFieldCell(int a_x, int a_y);
	/** \brief Round to an integer up or down at random, keeping the mean (rounds up with
		probability equal to the fractional part). */
	int StochasticRound(double a_value);

	/** \brief A predator's sludge exposure.
		metal / organic: the earlier accumulation index in soil-equivalent toxic units (PNEC basis), kept
		as an output and used for effects only in SLUDGE_TOX_MODE pnec.
		tuR / tuS: species-specific toxic units (SLUDGE_TOX_MODE species), reproduction and survival:
		for adults on the diet route a running mean of the dietary concentration over its EC50 / LC50
		for Bembidion larvae and pupae the soil burden over theirs. */
	struct Dose
	{
		double metal{ 0.0 };
		double organic{ 0.0 };
		double tuR{ 0.0 };
		double tuS{ 0.0 };
		void Reset() { metal = 0.0; organic = 0.0; tuR = 0.0; tuS = 0.0; }
		double Total() const { return metal + organic; }
	};

#ifdef __SEWAGE_SLUDGE
	/** \brief Add today's dietary intake to a predator's burden after one day of loss:
		B <- e * B + w * min(F, cap) * a * TU_prey, per chemical class. */
	void UpdateDietDose(int a_pred, Dose& a_dose, int a_x, int a_y);
	/** \brief Soil contact for Bembidion larvae and pupae: B <- e * B + u * TU_soil, with the soil
		toxic units taken from the element's sludge load, as Collembola take theirs. */
	void UpdateSoilDose(Dose& a_dose, Landscape* a_land, int a_x, int a_y);
	/** \brief Daily death test. SLUDGE_TOX_MODE pnec: probability slope * (TU - threshold) above the
		threshold (slope default 0). species: probability 1 - exp(-h), h the daily hazard from tuS for
		the toxicity key a_tox (a SludgeToxSpecies). Draws a random number only when the probability is
		positive. */
	bool DoseKills(int a_pred, int a_tox, const Dose& a_dose);
	/** \brief Remaining reproduction from tuR, 1 - E (species mode); exactly 1 otherwise. */
	double ReproFactor(int a_tox, const Dose& a_dose);
#endif

	/** \brief Add one live predator to today's output (thread safe). a_stage is the species'
		own stage index (0-3). */
	void Record(int a_pred, int a_stage, Landscape* a_land, int a_x, int a_y, double a_factor, const Dose& a_dose);
	/** \brief Write today's records and clear them. Called by the Collembola manager at the end of
		its day, which is after both predators have stepped. */
	void FlushDaily(Landscape* a_land);
}

#endif
