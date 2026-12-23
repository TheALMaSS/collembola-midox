// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2003-2026, Aarhus University. See LICENSE for the full licence text.
#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

/** Daily one- or two-layer soil-water store. All fluxes are depths in mm/day. */
struct SoilWaterBalance {
    struct Parameters {
        double depth_m = 0.07;
        double theta_min = 0.06;
        double theta_field_capacity = 0.28;
        double theta_saturation = 0.40;
        double initial_available_fraction = 0.5;
        double drainage_fraction = 0.5;
        double runoff_per_slope_degree = 0.02;
        double root_depth_m = 0.07;
        double root_drainage_fraction = 0.05;
        double surface_et_lai_extinction = 0.7;
        /** Lowest water content the surface layer can reach by evaporation; negative = theta_min.
         * Evaporation dries topsoil past the wilting point that limits root uptake. */
        double surface_theta_min = -1.0;
        /** Readily evaporable water (mm): the depletion below field capacity the surface layer loses
         * by evaporation at the full rate (stage 1). Beyond it the rate falls linearly with the
         * remaining water, reaching zero at the surface floor (stage 2; FAO-56 Eq. 74 with TEW =
         * field capacity minus the surface floor over the layer depth). Negative = stage 1 to the floor. */
        double readily_evaporable_mm = -1.0;
    };

    struct Result {
        double theta;
        double rain_mm;
        double evapotranspiration_mm;
        double drainage_mm;
        double runoff_mm;
    };

    struct TwoLayerResult {
        double surface_theta;
        double root_theta;
        double rain_mm;
        double surface_evaporation_mm;
        double root_transpiration_mm;
        double deep_drainage_mm;
        double runoff_mm;
        double surface_to_root_mm;
    };

    static void Validate(const Parameters& p) {
        const double values[] = {p.depth_m, p.theta_min, p.theta_field_capacity,
            p.theta_saturation, p.initial_available_fraction, p.drainage_fraction,
            p.runoff_per_slope_degree, p.root_depth_m, p.root_drainage_fraction,
            p.surface_et_lai_extinction, p.readily_evaporable_mm};
        for (double value : values)
            if (!std::isfinite(value)) throw std::invalid_argument("Non-finite soil-water parameter");
        if (p.depth_m <= 0 || p.theta_min < 0 || p.theta_min >= p.theta_field_capacity
            || p.theta_field_capacity >= p.theta_saturation || p.theta_saturation > 1
            || p.initial_available_fraction < 0 || p.initial_available_fraction > 1
            || p.drainage_fraction < 0 || p.drainage_fraction > 1
            || p.runoff_per_slope_degree < 0 || p.root_depth_m <= 0
            || p.root_drainage_fraction < 0 || p.root_drainage_fraction > 1
            || p.surface_et_lai_extinction < 0
            || (p.surface_theta_min >= 0 && p.surface_theta_min > p.theta_min))
            throw std::invalid_argument("Invalid soil-water bucket parameters");
    }

    static double SurfaceThetaMin(const Parameters& p) {
        return p.surface_theta_min >= 0 ? p.surface_theta_min : p.theta_min;
    }

    /** Evaporation (mm) from surface water `water_mm` over `depth_mm` at potential rate `demand_mm`.
     * With readily_evaporable_mm >= 0 the day is integrated exactly: full rate down to REW below field
     * capacity, then the stage-2 rate demand * Kr, Kr linear in the remaining water (FAO-56 Eq. 74),
     * which decays the water above the floor exponentially. A daily explicit Kr would empty a sand's
     * few mm of stage-2 water in one day whenever demand exceeds TEW - REW. */
    static double SurfaceEvaporation(double water_mm, double depth_mm, double demand_mm, const Parameters& p) {
        const double floor_mm = SurfaceThetaMin(p) * depth_mm;
        const double available = std::max(0.0, water_mm - floor_mm);
        if (p.readily_evaporable_mm < 0) return std::min(demand_mm, available);
        const double stage2_mm = (p.theta_field_capacity - SurfaceThetaMin(p)) * depth_mm
            - p.readily_evaporable_mm;                       // TEW - REW: water evaporated in stage 2
        if (stage2_mm <= 0 || demand_mm <= 0) return std::min(demand_mm, available);
        const double stage1 = std::max(0.0, available - stage2_mm);
        if (demand_mm <= stage1) return demand_mm;
        const double remaining_day = 1.0 - stage1 / demand_mm;
        return stage1 + (available - stage1) * (1.0 - std::exp(-demand_mm * remaining_day / stage2_mm));
    }

    static double InitialTheta(const Parameters& p) {
        return p.theta_min + p.initial_available_fraction
            * (p.theta_field_capacity - p.theta_min);
    }

    static Result Step(double previous_theta, double rain_mm, double et_demand_mm,
                       double slope_degrees, const Parameters& p) {
        if (!std::isfinite(previous_theta) || !std::isfinite(rain_mm)
            || !std::isfinite(et_demand_mm) || !std::isfinite(slope_degrees)
            || previous_theta < p.theta_min - 1e-6 || previous_theta > p.theta_saturation + 1e-6
            || rain_mm < 0 || et_demand_mm < 0)
            throw std::invalid_argument("Invalid daily soil-water input");

        const double depth_mm = 1000.0 * p.depth_m;
        const double old_water = std::clamp(previous_theta, p.theta_min, p.theta_saturation) * depth_mm;
        const double slope_runoff_fraction = std::clamp(
            p.runoff_per_slope_degree * std::max(0.0, slope_degrees), 0.0, 1.0);
        double runoff = rain_mm * slope_runoff_fraction;
        double water = old_water + rain_mm - runoff;
        const double overflow = std::max(0.0, water - p.theta_saturation * depth_mm);
        runoff += overflow;
        water -= overflow;
        const double et = std::min(et_demand_mm,
            std::max(0.0, water - p.theta_min * depth_mm));
        water -= et;
        const double drainage = p.drainage_fraction
            * std::max(0.0, water - p.theta_field_capacity * depth_mm);
        water -= drainage;
        return {water / depth_mm, rain_mm, et, drainage, runoff};
    }

    /** Two stores: excess and drainage from the surface enter the root store first. */
    static TwoLayerResult StepTwoLayer(double previous_surface_theta, double previous_root_theta,
                                      double rain_mm, double et_demand_mm, double slope_degrees,
                                      double lai, const Parameters& p) {
        if (!std::isfinite(slope_degrees) || !std::isfinite(lai) || lai < 0)
            throw std::invalid_argument("Invalid two-layer soil-water input");
        return StepTwoLayerPrepared(previous_surface_theta, previous_root_theta, rain_mm, et_demand_mm,
            std::clamp(p.runoff_per_slope_degree * std::max(0.0, slope_degrees), 0.0, 1.0),
            std::exp(-p.surface_et_lai_extinction * lai), p);
    }

    /** Identical balance with static slope and polygon-level ET fractions prepared once. */
    static TwoLayerResult StepTwoLayerPrepared(double previous_surface_theta, double previous_root_theta,
                                      double rain_mm, double et_demand_mm, double slope_fraction,
                                      double surface_et_fraction, const Parameters& p) {
        if (!std::isfinite(previous_surface_theta) || !std::isfinite(previous_root_theta)
            || !std::isfinite(rain_mm) || !std::isfinite(et_demand_mm)
            || !std::isfinite(slope_fraction) || !std::isfinite(surface_et_fraction)
            || slope_fraction < 0 || slope_fraction > 1
            || surface_et_fraction < 0 || surface_et_fraction > 1
            || previous_surface_theta < SurfaceThetaMin(p) - 1e-6
            || previous_surface_theta > p.theta_saturation + 1e-6
            || previous_root_theta < p.theta_min - 1e-6
            || previous_root_theta > p.theta_saturation + 1e-6
            || rain_mm < 0 || et_demand_mm < 0)
            throw std::invalid_argument("Invalid two-layer soil-water input");
        const double surface_depth_mm = 1000.0 * p.depth_m;
        const double root_depth_mm = 1000.0 * p.root_depth_m;
        const double surface_min = SurfaceThetaMin(p);
        double surface = std::clamp(previous_surface_theta, surface_min, p.theta_saturation)
            * surface_depth_mm;
        double root = std::clamp(previous_root_theta, p.theta_min, p.theta_saturation)
            * root_depth_mm;
        double runoff = rain_mm * slope_fraction;
        surface += rain_mm - runoff;
        double overflow = std::max(0.0, surface - p.theta_saturation * surface_depth_mm);
        surface -= overflow;
        const double overflow_to_root = std::min(overflow,
            std::max(0.0, p.theta_saturation * root_depth_mm - root));
        root += overflow_to_root;
        runoff += overflow - overflow_to_root;

        // From the store after today's rain: a wetted surface evaporates at the full rate again.
        const double surface_et = SurfaceEvaporation(surface, surface_depth_mm,
            et_demand_mm * surface_et_fraction, p);
        surface -= surface_et;
        const double root_et_demand = et_demand_mm * (1.0 - surface_et_fraction);
        const double root_et = std::min(root_et_demand,
            std::max(0.0, root - p.theta_min * root_depth_mm));
        root -= root_et;
        const double surface_transpiration = std::min(root_et_demand - root_et,
            std::max(0.0, surface - p.theta_min * surface_depth_mm));
        surface -= surface_transpiration;

        const double surface_drainage = p.drainage_fraction
            * std::max(0.0, surface - p.theta_field_capacity * surface_depth_mm);
        surface -= surface_drainage;
        const double drainage_to_root = std::min(surface_drainage,
            std::max(0.0, p.theta_saturation * root_depth_mm - root));
        root += drainage_to_root;
        double deep_drainage = surface_drainage - drainage_to_root;
        const double root_drainage = p.root_drainage_fraction
            * std::max(0.0, root - p.theta_field_capacity * root_depth_mm);
        root -= root_drainage;
        deep_drainage += root_drainage;
        return {surface / surface_depth_mm, root / root_depth_mm, rain_mm,
            surface_et, root_et + surface_transpiration, deep_drainage, runoff,
            overflow_to_root + drainage_to_root};
    }
};
