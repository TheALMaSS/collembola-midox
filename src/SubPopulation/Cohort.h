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
/** \file Cohort.h
\brief <B>Cohort struct and CohortList class for cohort-based subpopulation modelling.</B>

Each Cohort represents a group of individuals sharing the same developmental state.
CohortList manages a dynamic collection of cohorts for one life stage in one cell.

Development is tracked via dev_progress [0,1). When dev_progress >= 1.0 the cohort
advances to the next life stage. The daily increment is species-specific and provided
by the population manager via getDailyDevIncrement().

For aphid adult stages, accumulated_dd tracks degree-days for age-dependent reproduction
and mortality lookups. For aphid nymph stages, dev_threshold holds an individual
development threshold drawn from N(mean, sd) at cohort creation. These fields are
unused (zero) for Collembola.
*/

#ifndef CohortH
#define CohortH

#include <vector>
#include <functional>
#include <algorithm>

// ============================================================================
// Cohort
// ============================================================================

/** \brief A group of individuals sharing the same developmental state in one life stage. */
struct Cohort
{
    double population;      ///< Number of individuals
    double dev_progress;    ///< Fraction of development completed toward next stage [0, 1)
    double accumulated_dd;  ///< Accumulated degree-days (aphid adults/nymphs only)
    double dev_threshold;   ///< Development threshold in progress units (default 1.0; nymph stages draw from N(mean,sd))
    int    calendar_age;    ///< Days since entering current stage (used by Female egg-laying lookup)
    int    tag;             ///< Species-specific marker kept through stage changes (aphids: 1 = stem mother); 0 otherwise

    Cohort(double pop, double progress = 0.0, double acc_dd = 0.0, double threshold = 1.0, int cal_age = 0, int a_tag = 0)
        : population(pop), dev_progress(progress), accumulated_dd(acc_dd), dev_threshold(threshold), calendar_age(cal_age),
          tag(a_tag)
    {}
};

// ============================================================================
// CohortList
// ============================================================================

/** \brief Manages a collection of Cohort objects for one life stage in one cell. */
class CohortList
{
public:
    CohortList() { m_cohorts.reserve(16); }

    /** \brief Add a new cohort. With merge_identical, a cohort identical in progress, day-degrees, threshold, calendar
     *  age and tag to the last one in the list is added to it instead (cohorts arrive in sequence, e.g. a cell's offspring
     *  of the day, or eggs, which carry no state of their own), which keeps lists short. */
    void add(double population, double dev_progress, double accumulated_dd = 0.0, double dev_threshold = 1.0, int calendar_age = 0,
             bool merge_identical = false, int tag = 0)
    {
        if (population <= 0.0) return;
        if (merge_identical && !m_cohorts.empty()) {
            Cohort& last = m_cohorts.back();
            if (last.dev_progress == dev_progress && last.accumulated_dd == accumulated_dd
                && last.dev_threshold == dev_threshold && last.calendar_age == calendar_age && last.tag == tag) {
                last.population += population;
                m_total_population += population;
                return;
            }
        }
        m_cohorts.emplace_back(population, dev_progress, accumulated_dd, dev_threshold, calendar_age, tag);
        m_total_population += population;
    }

    /** \brief Apply a uniform daily mortality rate to all cohorts. */
    void applyMortality(double mortality_rate)
    {
        if (mortality_rate <= 0.0) return;
        if (mortality_rate >= 1.0) {
            clear();
            return;
        }
        const double survival = 1.0 - mortality_rate;
        m_total_population = 0.0;
        for (auto& c : m_cohorts) {
            c.population *= survival;
            m_total_population += c.population;
        }
        removeEmpty();
    }

    /** \brief Apply a per-cohort mortality rate determined by a caller-supplied function.
     *  Used for aphid adult age-dependent (DD-based) mortality. */
    void applyMortalityPerCohort(const std::function<double(const Cohort&)>& rate_fn)
    {
        m_total_population = 0.0;
        for (auto& c : m_cohorts) {
            double rate = rate_fn(c);
            if (rate < 0.0) rate = 0.0;
            if (rate >= 1.0) { c.population = 0.0; continue; }
            c.population *= (1.0 - rate);
            m_total_population += c.population;
        }
        removeEmpty();
    }

    /** \brief Merge cohorts whose dev_progress values are within merge_threshold of each other and whose tags match.
     *  Populations are combined; progress and accumulated_dd are weighted-averaged.
     *  Bounds memory growth during long simulations. */
    void mergeSimilar(double merge_threshold = 0.02)
    {
        if (m_cohorts.size() <= 1) return;

        // Sort by tag, then dev_progress, so nearby cohorts with the same tag are adjacent
        std::sort(m_cohorts.begin(), m_cohorts.end(),
            [](const Cohort& a, const Cohort& b) { return (a.tag != b.tag) ? a.tag < b.tag : a.dev_progress < b.dev_progress; });

        std::vector<Cohort> merged;
        merged.reserve(m_cohorts.size());
        merged.push_back(m_cohorts[0]);

        for (size_t i = 1; i < m_cohorts.size(); i++) {
            Cohort& last = merged.back();
            const Cohort& cur = m_cohorts[i];
            if ((cur.dev_progress - last.dev_progress) <= merge_threshold && cur.tag == last.tag) {
                // Weighted merge
                double combined = last.population + cur.population;
                if (combined > 0.0) {
                    last.dev_progress   = (last.dev_progress   * last.population + cur.dev_progress   * cur.population) / combined;
                    last.accumulated_dd = (last.accumulated_dd * last.population + cur.accumulated_dd * cur.population) / combined;
                    // dev_threshold: keep the existing one (conservative)
                }
                last.population = combined;
            } else {
                merged.push_back(cur);
            }
        }

        merged.shrink_to_fit();  // release the spare capacity, otherwise every merged list keeps its peak size
        m_cohorts = std::move(merged);
        // Recompute total
        m_total_population = 0.0;
        for (const auto& c : m_cohorts) m_total_population += c.population;
    }

    /** \brief Scale all cohort populations by a survival rate (e.g. for predation or pesticide). */
    void scaleBySurvival(double survival_rate)
    {
        if (survival_rate <= 0.0) { clear(); return; }
        if (survival_rate >= 1.0) return;
        for (auto& c : m_cohorts) c.population *= survival_rate;
        m_total_population *= survival_rate;
        removeEmpty();
    }

    void clear()
    {
        m_cohorts.clear();
        m_total_population = 0.0;
    }

    double getTotalPopulation() const { return m_total_population; }
    bool empty() const { return m_cohorts.empty(); }
    size_t size() const { return m_cohorts.size(); }

    std::vector<Cohort>& getCohorts() { return m_cohorts; }
    const std::vector<Cohort>& getCohorts() const { return m_cohorts; }

    /** \brief Remove cohorts whose population has dropped to zero (e.g. after stage promotion). */
    void purgeEmpty()
    {
        removeEmpty();
        m_total_population = 0.0;
        for (const auto& c : m_cohorts) m_total_population += c.population;
    }

private:
    std::vector<Cohort> m_cohorts;
    double m_total_population{0.0};

    static constexpr double MIN_POPULATION = 1e-6;

    void removeEmpty()
    {
        m_cohorts.erase(
            std::remove_if(m_cohorts.begin(), m_cohorts.end(),
                [](const Cohort& c) { return c.population < MIN_POPULATION; }),
            m_cohorts.end());
    }
};

#endif
