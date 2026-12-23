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
/** \file CollembolaPreyLink.cpp
\brief One-way Collembola -> predator link: food factor, dose and daily output. See the header.
*/

#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <map>
#include "../BatchALMaSS/ALMaSS_Setup.h"
#include "../ALMaSSDefines.h"
#include "../Landscape/ls.h"
#include "../BatchALMaSS/PopulationManager.h"
#include "../SubPopulation/SubPopulation.h"
#include "../SubPopulation/SubPopulation_Population_Manager.h"
#include "../Collembola/Collembola.h"
#include "../Collembola/Collembola_Population_Manager.h"
#include "../Collembola/CollembolaPreyLink.h"
#ifdef __SEWAGE_SLUDGE
#include "../Landscape/SludgeChemTable.h"
#endif

extern double g_rand_uni_fnc();

/** \brief Run a Collembola population in the same simulation as the predator and let the predator
	read it. Only Erigone and Bembidion runs honour it. */
CfgBool cfg_CollembolaPreyOn("COLLEMBOLA_PREY_ON", CFG_CUSTOM, false);
/** \brief In an Erigone run with the prey link, also run Bembidion: the joint three-species run. */
CfgBool cfg_CollembolaPreyWithBembidion("COLLEMBOLA_PREY_WITH_BEMBIDION", CFG_CUSTOM, false);
/** \brief Normal (no-sludge) Collembola density by day of year and landscape-element type, written
	by a Collembola run with COLLEMBOLA_NREF_OUTPUT_FILE. Without it the food factor stays 1. */
static CfgStr cfg_CollembolaPreyNrefFile("COLLEMBOLA_PREY_NREF_FILE", CFG_CUSTOM, "");
/** \brief Upper limit of F = N / N_ref. Intake rises with hunger at a decreasing rate (Bilde & Toft
	1998), so a cell with many times its normal prey does not give many times the benefit. */
static CfgFloat cfg_CollembolaPreyFCap("COLLEMBOLA_PREY_F_CAP", CFG_CUSTOM, 2.0, 1.0, 100.0);
/** \brief Field-cell scale on the relative prey, per predator: makes the mean food factor on fields 1
	in the no-sludge joint run. Needed because cells of one type differ a lot (a ploughed cell is near
	empty, an undisturbed one well above the type mean), predators are not spread evenly over them, and
	the cap trims the high side. Estimated from the no-sludge joint run (R2). Non-field cells average
	1 already and are not scaled. */
static CfgFloat cfg_ErigonePreyFieldScale("ERIGONE_PREY_FIELD_SCALE", CFG_CUSTOM, 1.0, 0.0, 100.0);
static CfgFloat cfg_BembidionPreyFieldScale("BEMBIDION_PREY_FIELD_SCALE", CFG_CUSTOM, 1.0, 0.0, 100.0);
/** \brief Collembola share of the Erigone diet: 37.8 % of prey items in Swiss winter wheat,
	45.5 % in hay meadows (Nyffeler & Benz 1988), by number. */
static CfgFloat cfg_ErigoneCollembolaDietShare("ERIGONE_COLLEMBOLA_DIET_SHARE", CFG_CUSTOM, 0.38, 0.0, 1.0);
/** \brief Collembola share of the Bembidion lampros diet. No field estimate exists; Collembola
	support both its egg production and larval development (Bilde et al. 2000). */
static CfgFloat cfg_BembidionCollembolaDietShare("BEMBIDION_COLLEMBOLA_DIET_SHARE", CFG_CUSTOM, 0.25, 0.0, 1.0);
#ifdef __SEWAGE_SLUDGE
/** \brief Running-mean window for the predators' dietary exposure, days: one rich cell is not
	treated as chronic exposure. */
static CfgFloat cfg_PreyDietTau("COLLEMBOLA_PREY_DIET_TAU", CFG_CUSTOM, 7.0, 1.0, 365.0);
/** \brief Soil-to-Collembola bioaccumulation factor applied to every chemical (no data, so 1). */
static CfgFloat cfg_PreyBAF("COLLEMBOLA_PREY_BAF", CFG_CUSTOM, 1.0, 0.0, 1000.0);
#endif
/** \brief Daily output of the predators by stage and stratum (non-field, unsludged field, sludged field). */
static CfgStr cfg_CollembolaPreyOutputFile("COLLEMBOLA_PREY_OUTPUT_FILE", CFG_CUSTOM, "CollembolaPreyLink.txt");
#ifdef __SEWAGE_SLUDGE
/** \brief Spillover output: daily Collembola juveniles + adults per m2 and predator numbers on sludged
	field cells, and on unsludged field and non-field cells by distance band from the nearest sludged field cell.
	Empty (default) = no output. Output only: draws no random numbers and changes nothing in the run. */
static CfgStr cfg_SludgeSpatialOutputFile("SLUDGE_SPATIAL_OUTPUT_FILE", CFG_CUSTOM, "");
#endif

#ifdef __SEWAGE_SLUDGE
/** \brief Bembidion larvae and pupae, soil contact: daily uptake fraction of the soil toxic units (0.093; Collembola use
    COLLEMBOLA_SLUDGE_UPTAKE 0.1). Not calibrated against Bembidion data. */
static CfgFloat cfg_BembidionSludgeSoilUptake("BEMBIDION_SLUDGE_SOIL_UPTAKE", CFG_CUSTOM, 0.093, 0.0, 1.0);
static CfgFloat cfg_BembidionSludgeSoilElim("BEMBIDION_SLUDGE_SOIL_ELIM", CFG_CUSTOM, 0.9, 0.0, 1.0);
/** \brief Dietary assimilation and daily retention by chemical class. Metals: a carabid takes up
	about 1-2 % of dietary Cd and inorganic Hg and keeps it (Lindqvist et al. 1995, one meal, so a
	lower bound); a spider takes up about 70 % and excretes none (Hendrickx et al. 2003). Organics:
	no predator data; placeholders for the sensitivity analysis. */
static CfgFloat cfg_BembidionSludgeAssimMetal("BEMBIDION_SLUDGE_ASSIM_METAL", CFG_CUSTOM, 0.015, 0.0, 1.0);
static CfgFloat cfg_BembidionSludgeElimMetal("BEMBIDION_SLUDGE_ELIM_METAL", CFG_CUSTOM, 1.0, 0.0, 1.0);
static CfgFloat cfg_BembidionSludgeAssimOrganic("BEMBIDION_SLUDGE_ASSIM_ORGANIC", CFG_CUSTOM, 0.5, 0.0, 1.0);
static CfgFloat cfg_BembidionSludgeElimOrganic("BEMBIDION_SLUDGE_ELIM_ORGANIC", CFG_CUSTOM, 0.9, 0.0, 1.0);
static CfgFloat cfg_ErigoneSludgeAssimMetal("ERIGONE_SLUDGE_ASSIM_METAL", CFG_CUSTOM, 0.7, 0.0, 1.0);
static CfgFloat cfg_ErigoneSludgeElimMetal("ERIGONE_SLUDGE_ELIM_METAL", CFG_CUSTOM, 1.0, 0.0, 1.0);
static CfgFloat cfg_ErigoneSludgeAssimOrganic("ERIGONE_SLUDGE_ASSIM_ORGANIC", CFG_CUSTOM, 0.5, 0.0, 1.0);
static CfgFloat cfg_ErigoneSludgeElimOrganic("ERIGONE_SLUDGE_ELIM_ORGANIC", CFG_CUSTOM, 0.9, 0.0, 1.0);
/** \brief Daily death probability slope * (TU - threshold) above the threshold. Slope 0 = burden
	tracked but harmless (default); toxicity is a sensitivity arm, read across from soil data. */
static CfgFloat cfg_BembidionSludgeThreshold("BEMBIDION_SLUDGE_THRESHOLD", CFG_CUSTOM, 1.0, 0.0, 1e9);
static CfgFloat cfg_BembidionSludgeSlope("BEMBIDION_SLUDGE_SLOPE", CFG_CUSTOM, 0.0, 0.0, 1.0);
static CfgFloat cfg_ErigoneSludgeThreshold("ERIGONE_SLUDGE_THRESHOLD", CFG_CUSTOM, 1.0, 0.0, 1e9);
static CfgFloat cfg_ErigoneSludgeSlope("ERIGONE_SLUDGE_SLOPE", CFG_CUSTOM, 0.0, 0.0, 1.0);
#endif

namespace CollembolaPreyLink
{
	namespace
	{
		Collembola_Population_Manager* g_coll = nullptr;
		/** N_ref by (simulation year, element type), then day of year (0-364); 0 = no value. Year -1
			holds the mean over the years in the table, used for years the table does not cover. */
		std::map<std::pair<int, int>, std::vector<double>> g_nref;
		bool g_have_nref = false;
		/** First simulation year in a per-year table; before it the link is inactive (factor 1),
			because Collembola start a run far below their later levels and any later-year reference
			would starve the predators during that start-up. -1 = table without years. */
		int g_nref_first_year = -1;

		const int kStages = 4;
		const int kStrata = 3;  ///< 0 non-field, 1 field never sludged, 2 field with sludge
		const int kVals = 6;    ///< n, sum factor, sum TU metal, sum TU organic, sum TU_R, sum TU_S
		double g_acc[pred_count][kStages][kStrata][kVals] = {};
		std::ofstream g_out;

#ifdef __SEWAGE_SLUDGE
		/** Spillover output (SLUDGE_SPATIAL_OUTPUT_FILE). Distance is in 10 m cells (8 neighbours) to the nearest
			sludged field cell; bands 1, 2, 3-5, 6-10, 11-50, > 50 (also used while nothing is sludged yet). */
		const int kBands = 6;
		const int kClasses = 1 + 2 * kBands;  ///< 0 sludged field; 1-6 unsludged field by band; 7-12 non-field by band
		const char* kClassName[kClasses] = { "sludged", "field_d1", "field_d2", "field_d3to5", "field_d6to10", "field_d11to50",
			"field_dGT50", "nonfield_d1", "nonfield_d2", "nonfield_d3to5", "nonfield_d6to10", "nonfield_d11to50", "nonfield_dGT50" };
		bool g_sp_on = false;
		std::ofstream g_sp_out;
		std::vector<signed char> g_sp_class;  ///< class of each Collembola cell (iy * nx + ix); -1 = no soil habitat
		std::vector<char> g_sp_sludged;       ///< sludged field cells when the classes were last computed
		double g_sp_pred[pred_count][kClasses] = {};

		int Band(int a_d)
		{
			if (a_d < 0) return kBands - 1;
			return a_d <= 1 ? 0 : a_d == 2 ? 1 : a_d <= 5 ? 2 : a_d <= 10 ? 3 : a_d <= 50 ? 4 : 5;
		}

		int SpatialClass(int a_x, int a_y)
		{
			if (g_sp_class.empty()) return -1;
			const int ix = static_cast<int>(a_x / g_coll->supplyCellWidth());
			const int iy = static_cast<int>(a_y / g_coll->supplyCellHeight());
			const int nx = g_coll->supplyCellNumX();
			if (ix < 0 || iy < 0 || ix >= nx || iy >= g_coll->supplyCellNumY()) return -1;
			return g_sp_class[static_cast<size_t>(iy) * nx + ix];
		}

		/** Recomputes the cell classes when the set of sludged field cells has changed since the last call. */
		void UpdateSpatialClasses(Landscape* a_land)
		{
			const int nx = g_coll->supplyCellNumX(), ny = g_coll->supplyCellNumY();
			const size_t n = static_cast<size_t>(nx) * ny;
			std::vector<char> sludged(n, 0);
			for (int iy = 0; iy < ny; iy++) for (int ix = 0; ix < nx; ix++) {
				const Collembola* c = static_cast<const Collembola*>(g_coll->supplySubPopulationPointer(ix, iy));
				if (c && c->isFarm() && a_land->SupplySludgeApplications(c->Supply_m_Location_x(), c->Supply_m_Location_y()) > 0)
					sludged[static_cast<size_t>(iy) * nx + ix] = 1;
			}
			if (!g_sp_class.empty() && sludged == g_sp_sludged) return;
			g_sp_sludged.swap(sludged);
			// multi-source breadth-first search from every sludged field cell
			std::vector<int> dist(n, -1), queue;
			queue.reserve(n);
			for (size_t i = 0; i < n; i++) if (g_sp_sludged[i]) { dist[i] = 0; queue.push_back(static_cast<int>(i)); }
			for (size_t q = 0; q < queue.size(); ++q) {
				const int iy = queue[q] / nx, ix = queue[q] % nx;
				for (int jy = iy - 1; jy <= iy + 1; jy++) for (int jx = ix - 1; jx <= ix + 1; jx++) {
					if (jy < 0 || jy >= ny || jx < 0 || jx >= nx) continue;
					const size_t j = static_cast<size_t>(jy) * nx + jx;
					if (dist[j] >= 0) continue;
					dist[j] = dist[queue[q]] + 1;
					queue.push_back(static_cast<int>(j));
				}
			}
			g_sp_class.assign(n, -1);
			for (int iy = 0; iy < ny; iy++) for (int ix = 0; ix < nx; ix++) {
				const size_t i = static_cast<size_t>(iy) * nx + ix;
				const SubPopulation* c = g_coll->supplySubPopulationPointer(ix, iy);
				if (!c || g_coll->getSuitabilityInCell(ix, iy) <= 0.0) continue;
				if (g_sp_sludged[i]) g_sp_class[i] = 0;
				else g_sp_class[i] = static_cast<signed char>((c->isFarm() ? 1 : 1 + kBands) + Band(dist[i]));
			}
		}

		/** Writes today's line per class (predators recorded today, Collembola now) and updates the classes. */
		void FlushSpatial(Landscape* a_land)
		{
			if (g_sp_class.empty()) UpdateSpatialClasses(a_land);
			const int nx = g_coll->supplyCellNumX(), ny = g_coll->supplyCellNumY();
			double coll[kClasses] = {};
			long cells[kClasses] = {};
			for (int iy = 0; iy < ny; iy++) for (int ix = 0; ix < nx; ix++) {
				const int k = g_sp_class[static_cast<size_t>(iy) * nx + ix];
				if (k < 0) continue;
				const Collembola* c = static_cast<const Collembola*>(g_coll->supplySubPopulationPointer(ix, iy));
				coll[k] += c->getNumforOneLifeStage(toc_Juvenile) + c->getNumforOneLifeStage(toc_Adult);
				cells[k]++;
			}
			const double area = g_coll->supplyCellWidth() * g_coll->supplyCellHeight();
			const int year = a_land->SupplyYearNumber(), day = a_land->SupplyDayInYear();
			for (int k = 0; k < kClasses; k++) {
				if (cells[k] > 0)
					g_sp_out << year << '\t' << day << '\t' << kClassName[k] << '\t' << cells[k] << '\t' << coll[k] / (cells[k] * area)
						<< '\t' << g_sp_pred[pred_Bembidion][k] << '\t' << g_sp_pred[pred_Erigone][k] << '\n';
				for (int p = 0; p < pred_count; p++) g_sp_pred[p][k] = 0.0;
			}
			UpdateSpatialClasses(a_land);
		}
#endif

		double DietShare(int a_pred)
		{
			if (a_pred == pred_Erigone) return cfg_ErigoneCollembolaDietShare.value();
			if (a_pred == pred_Bembidion) return cfg_BembidionCollembolaDietShare.value();
			return 0.0;
		}

		Collembola* CellAt(int a_x, int a_y)
		{
			if (g_coll == nullptr) return nullptr;
			const int ix = static_cast<int>(a_x / g_coll->supplyCellWidth());
			const int iy = static_cast<int>(a_y / g_coll->supplyCellHeight());
			if (ix < 0 || iy < 0 || ix >= g_coll->supplyCellNumX() || iy >= g_coll->supplyCellNumY()) return nullptr;
			return static_cast<Collembola*>(g_coll->supplySubPopulationPointer(ix, iy));
		}

		/** Prey density relative to the same year, day and habitat type of the no-sludge baseline, scaled on field
			cells, then capped; 1 where no reference value exists (no Collembola there in the baseline either). */
		double RelativePrey(int a_pred, int a_x, int a_y)
		{
			if (!g_have_nref) return 1.0;
			// The predators step before Collembola (TOP_Erigone and TOP_Bembidion come before TOP_Collembola), so on
			// day d they see the Collembola of the end of day d - 1, and the reference table records the end of each
			// day: compare with the reference of day d - 1.
			int year = g_landscape_ptr->SupplyYearNumber();
			int day = g_landscape_ptr->SupplyDayInYear() - 1;
			if (day < 0) { --year; day = 364; }
			if (day > 364) day = 364;
			if (year < g_nref_first_year) return 1.0;
			const Collembola* cell = CellAt(a_x, a_y);
			if (cell == nullptr) return 1.0;
			// Same key as the table writer: the element type under the cell's location
			const int tole = static_cast<int>(g_landscape_ptr->SupplyElementType(cell->Supply_m_Location_x(), cell->Supply_m_Location_y()));
			auto it = g_nref.find({ year, tole });
			if (it == g_nref.end()) it = g_nref.find({ -1, tole });
			if (it == g_nref.end()) return 1.0;
			const double ref = it->second[day];
			if (ref <= 0.0) return 1.0;
			const double area = g_coll->supplyCellWidth() * g_coll->supplyCellHeight();
			const double n = (cell->getNumforOneLifeStage(toc_Juvenile) + cell->getNumforOneLifeStage(toc_Adult)) / area;
			double rel = n / ref;
			if (cell->isFarm())
				rel *= (a_pred == pred_Erigone) ? cfg_ErigonePreyFieldScale.value() : cfg_BembidionPreyFieldScale.value();
			return std::min(rel, cfg_CollembolaPreyFCap.value());   // cap after the field scale
		}

		bool LoadNref(const std::string& a_file)
		{
			std::ifstream in(a_file);
			if (!in.is_open()) return false;
			g_nref.clear();
			g_nref_first_year = -1;
			std::string line;
			int rows = 0;
			// Rows are "Year Day Tole Density" (one block per simulation year) or, for a table that is
			// already a mean over years, "Day Tole Density".
			std::map<std::pair<int, int>, std::vector<int>> nyears;
			while (std::getline(in, line)) {
				if (line.empty() || line[0] == '#' || !isdigit(static_cast<unsigned char>(line[0]))) continue;
				std::istringstream ss(line);
				std::vector<double> f; double v;
				while (ss >> v) f.push_back(v);
				int year = -1, day, tole; double density;
				if (f.size() >= 4) { year = static_cast<int>(f[0]); day = static_cast<int>(f[1]); tole = static_cast<int>(f[2]); density = f[3]; }
				else if (f.size() == 3) { day = static_cast<int>(f[0]); tole = static_cast<int>(f[1]); density = f[2]; }
				else continue;
				if (day < 0 || day > 364) continue;
				auto& vec = g_nref[{ year, tole }];
				if (vec.empty()) vec.assign(365, 0.0);
				vec[day] = density;
				if (year >= 0) {  // also build the all-year mean for years after the table
					if (g_nref_first_year < 0 || year < g_nref_first_year) g_nref_first_year = year;
					auto& m = g_nref[{ -1, tole }];
					auto& n = nyears[{ -1, tole }];
					if (m.empty()) { m.assign(365, 0.0); n.assign(365, 0); }
					m[day] += density; n[day]++;
				}
				++rows;
			}
			for (auto& kv : nyears)
				for (int d = 0; d < 365; d++)
					if (kv.second[d] > 0) g_nref[kv.first][d] /= kv.second[d];
			return rows > 0;
		}
	}

	void SetSource(Collembola_Population_Manager* a_coll)
	{
		g_coll = a_coll;
		const std::string file = cfg_CollembolaPreyNrefFile.value();
		g_have_nref = !file.empty() && LoadNref(file);
		if (!g_have_nref)
			g_msg->Warn(WARN_FILE, "CollembolaPreyLink: no N_ref table (COLLEMBOLA_PREY_NREF_FILE), food factor stays 1: ", file);
		else
			std::cout << "CollembolaPreyLink: N_ref read from " << file << std::endl;
#ifdef __SEWAGE_SLUDGE
		const std::string sp_file = cfg_SludgeSpatialOutputFile.value();
		if (!sp_file.empty()) {
			g_sp_out.open(sp_file);
			g_sp_on = g_sp_out.is_open();
			if (!g_sp_on) g_msg->Warn(WARN_FILE, "CollembolaPreyLink: cannot open ", sp_file);
			else g_sp_out << "Year\tDay\tClass\tCells\tCollembolaPerM2\tBembidionN\tErigoneN\n";
		}
#endif
	}

	bool IsOn() { return g_coll != nullptr; }

	double PreyDensity(int a_x, int a_y)
	{
		const Collembola* cell = CellAt(a_x, a_y);
		if (cell == nullptr) return 0.0;
		const double area = g_coll->supplyCellWidth() * g_coll->supplyCellHeight();
		return (cell->getNumforOneLifeStage(toc_Juvenile) + cell->getNumforOneLifeStage(toc_Adult)) / area;
	}

	bool IsFieldCell(int a_x, int a_y)
	{
		const Collembola* cell = CellAt(a_x, a_y);
		return cell != nullptr && cell->isFarm();
	}

	double FoodFactor(int a_pred, int a_x, int a_y)
	{
		if (g_coll == nullptr || a_pred < 0 || a_pred >= pred_count) return 1.0;
		const double w = DietShare(a_pred);
		return 1.0 - w + w * RelativePrey(a_pred, a_x, a_y);
	}

	int StochasticRound(double a_value)
	{
		if (a_value <= 0.0) return 0;
		const double whole = std::floor(a_value);
		const double frac = a_value - whole;
		int n = static_cast<int>(whole);
		if (frac > 0.0 && g_rand_uni_fnc() < frac) ++n;
		return n;
	}

#ifdef __SEWAGE_SLUDGE
	void UpdateDietDose(int a_pred, Dose& a_dose, int a_x, int a_y)
	{
		double am, em, ao, eo;
		if (a_pred == pred_Erigone) {
			am = cfg_ErigoneSludgeAssimMetal.value(); em = cfg_ErigoneSludgeElimMetal.value();
			ao = cfg_ErigoneSludgeAssimOrganic.value(); eo = cfg_ErigoneSludgeElimOrganic.value();
		}
		else if (a_pred == pred_Bembidion) {
			am = cfg_BembidionSludgeAssimMetal.value(); em = cfg_BembidionSludgeElimMetal.value();
			ao = cfg_BembidionSludgeAssimOrganic.value(); eo = cfg_BembidionSludgeElimOrganic.value();
		}
		else return;
		a_dose.metal *= em;
		a_dose.organic *= eo;
		const Collembola* cell = CellAt(a_x, a_y);
		const std::vector<double>* bp = cell ? &cell->supplySludgeBurden() : nullptr;
		if (bp == nullptr || bp->empty()) {
			// clean food today: the running mean of the dietary exposure decays
			const double f = 1.0 / cfg_PreyDietTau.value();
			a_dose.tuR *= (1.0 - f);
			a_dose.tuS *= (1.0 - f);
			return;
		}
		const std::vector<double>& b = *bp;
		double tu_m = 0.0, tu_o = 0.0;
		for (size_t c = 0; c < b.size(); ++c) {
			const double tu = b[c] * SludgeChemTable::ToxicUnitPerLoad(static_cast<int>(c));
			if (SludgeChemTable::DecayFactor(static_cast<int>(c)) >= 1.0) tu_m += tu; else tu_o += tu;
		}
		const double eaten = DietShare(a_pred) * RelativePrey(a_pred, a_x, a_y);
		a_dose.metal += eaten * am * tu_m;
		a_dose.organic += eaten * ao * tu_o;
		if (SludgeSpeciesTox::IsSpeciesMode()) {
			// Dietary concentration = w x BAF x Collembola soil-equivalent concentration, over the
			// predator's own EC50 / LC50; running mean over tau days.
			const int tox = (a_pred == pred_Erigone) ? stox_Erigone : stox_BembidionAdult;
			double dR = 0.0, dS = 0.0, k;
			if (!SludgeSpeciesTox::HasPreyFactors()) {
				k = DietShare(a_pred) * cfg_PreyBAF.value() / SludgeChemTable::SoilKgPerM2();
				for (size_t c = 0; c < b.size(); ++c) {
					dR += b[c] * SludgeSpeciesTox::InvR(tox, static_cast<int>(c));
					dS += b[c] * SludgeSpeciesTox::InvS(tox, static_cast<int>(c));
				}
			}
			else {
				// Per-chemical Collembola body concentration: min(BAF_c x soil-equivalent concentration,
				// cap_c), the cap standing for the internal regulation of Zn and Cu; COLLEMBOLA_PREY_BAF scales all.
				k = DietShare(a_pred) * cfg_PreyBAF.value();
				const double per_kg = 1.0 / SludgeChemTable::SoilKgPerM2();
				for (size_t c = 0; c < b.size(); ++c) {
					const int ci = static_cast<int>(c);
					const double body = std::min(SludgeSpeciesTox::PreyBAF(ci) * b[c] * per_kg, SludgeSpeciesTox::PreyCap(ci));
					dR += body * SludgeSpeciesTox::InvR(tox, ci);
					dS += body * SludgeSpeciesTox::InvS(tox, ci);
				}
			}
			const double f = 1.0 / cfg_PreyDietTau.value();
			a_dose.tuR = (1.0 - f) * a_dose.tuR + f * k * dR;
			a_dose.tuS = (1.0 - f) * a_dose.tuS + f * k * dS;
		}
	}

	void UpdateSoilDose(Dose& a_dose, Landscape* a_land, int a_x, int a_y)
	{
		const double e = cfg_BembidionSludgeSoilElim.value();
		const double u = cfg_BembidionSludgeSoilUptake.value();
		a_dose.metal *= e;
		a_dose.organic *= e;
		a_dose.tuR *= e;
		a_dose.tuS *= e;
		const std::vector<double>& load = a_land->SupplySludgeAll(a_x, a_y);
		const double per_kg = 1.0 / SludgeChemTable::SoilKgPerM2();
		const bool species = SludgeSpeciesTox::IsSpeciesMode();
		for (size_t c = 0; c < load.size(); ++c) {
			const int ci = static_cast<int>(c);
			const double tu = u * load[c] * SludgeChemTable::ToxicUnitPerLoad(ci);
			if (SludgeChemTable::DecayFactor(ci) >= 1.0) a_dose.metal += tu; else a_dose.organic += tu;
			if (species) {
				// larval soil burden as a soil-equivalent concentration over the larval EC50 / LC50
				a_dose.tuR += u * load[c] * per_kg * SludgeSpeciesTox::InvR(stox_BembidionLarva, ci);
				a_dose.tuS += u * load[c] * per_kg * SludgeSpeciesTox::InvS(stox_BembidionLarva, ci);
			}
		}
	}

	double ReproFactor(int a_tox, const Dose& a_dose)
	{
		if (!SludgeSpeciesTox::IsSpeciesMode() || a_dose.tuR <= 0.0) return 1.0;
		return SludgeSpeciesTox::ReproFactor(a_tox, a_dose.tuR);
	}

	bool DoseKills(int a_pred, int a_tox, const Dose& a_dose)
	{
		if (SludgeSpeciesTox::IsSpeciesMode()) {
			if (a_dose.tuS <= 0.0) return false;
			const double p = 1.0 - std::exp(-SludgeSpeciesTox::DailyHazard(a_tox, a_dose.tuS));
			return p > 0.0 && g_rand_uni_fnc() < p;
		}
		double thr, slope;
		if (a_pred == pred_Erigone) { thr = cfg_ErigoneSludgeThreshold.value(); slope = cfg_ErigoneSludgeSlope.value(); }
		else if (a_pred == pred_Bembidion) { thr = cfg_BembidionSludgeThreshold.value(); slope = cfg_BembidionSludgeSlope.value(); }
		else return false;
		const double p = slope * (a_dose.Total() - thr);
		return p > 0.0 && g_rand_uni_fnc() < p;
	}
#endif

	void Record(int a_pred, int a_stage, Landscape* a_land, int a_x, int a_y, double a_factor, const Dose& a_dose)
	{
		if (g_coll == nullptr || a_pred < 0 || a_pred >= pred_count || a_stage < 0 || a_stage >= kStages) return;
		int stratum = IsFieldCell(a_x, a_y) ? 1 : 0;
#ifdef __SEWAGE_SLUDGE
		if (stratum == 1 && a_land->SupplySludgeApplications(a_x, a_y) > 0) stratum = 2;
#else
		(void)a_land;
#endif
		double* acc = g_acc[a_pred][a_stage][stratum];
#ifdef __SEWAGE_SLUDGE
		if (g_sp_on) {
			const int k = SpatialClass(a_x, a_y);
			if (k >= 0) {
				#pragma omp atomic
				g_sp_pred[a_pred][k] += 1.0;
			}
		}
#endif
		#pragma omp atomic
		acc[0] += 1.0;
		#pragma omp atomic
		acc[1] += a_factor;
		#pragma omp atomic
		acc[2] += a_dose.metal;
		#pragma omp atomic
		acc[3] += a_dose.organic;
		#pragma omp atomic
		acc[4] += a_dose.tuR;
		#pragma omp atomic
		acc[5] += a_dose.tuS;
	}

	void FlushDaily(Landscape* a_land)
	{
		if (g_coll == nullptr) return;
		if (!g_out.is_open()) {
			g_out.open(cfg_CollembolaPreyOutputFile.value());
			if (!g_out.is_open()) {
				g_msg->Warn(WARN_FILE, "CollembolaPreyLink: cannot open ", cfg_CollembolaPreyOutputFile.value());
				return;
			}
			g_out << "Year\tDay\tPredator\tStage\tStratum\tN\tMeanFoodFactor\tMeanTUmetal\tMeanTUorganic\tMeanTU_R\tMeanTU_S\n";
		}
		const char* pname[pred_count] = { "Bembidion", "Erigone" };
		const char* sname[kStrata] = { "nonfield", "field_unsludged", "field_sludged" };
		const int year = a_land->SupplyYearNumber();
		const int day = a_land->SupplyDayInYear();
		for (int p = 0; p < pred_count; ++p)
			for (int s = 0; s < kStages; ++s)
				for (int k = 0; k < kStrata; ++k) {
					double* acc = g_acc[p][s][k];
					if (acc[0] > 0.0)
						g_out << year << '\t' << day << '\t' << pname[p] << '\t' << s << '\t' << sname[k] << '\t'
							<< acc[0] << '\t' << acc[1] / acc[0] << '\t' << acc[2] / acc[0] << '\t' << acc[3] / acc[0]
							<< '\t' << acc[4] / acc[0] << '\t' << acc[5] / acc[0] << '\n';
					for (int v = 0; v < kVals; ++v) acc[v] = 0.0;
				}
#ifdef __SEWAGE_SLUDGE
		if (g_sp_on) FlushSpatial(a_land);
#endif
	}
}
