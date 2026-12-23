// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2003-2026, Aarhus University. See LICENSE for the full licence text.
#pragma once

#include "SoilWaterBalance.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

/** Static, strictly downhill D8 links. A cell with no lower neighbour is an outlet. */
struct SoilWaterRouting {
    struct Network {
        std::vector<int> downstream;
        std::vector<int> high_to_low;
    };

    static Network Build(const float* elevation, int width, int height) {
        if (!elevation || width <= 0 || height <= 0)
            throw std::invalid_argument("Invalid soil-water routing raster");
        const int count = width * height;
        Network network;
        network.downstream.assign(count, -1);
        network.high_to_low.resize(count);
        std::iota(network.high_to_low.begin(), network.high_to_low.end(), 0);
        for (int y = 0; y < height; ++y) for (int x = 0; x < width; ++x) {
            const int i = y * width + x;
            const double z = elevation[i];
            if (!std::isfinite(z)) throw std::invalid_argument("Non-finite routing elevation");
            double best_gradient = 0;
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                if ((!dx && !dy) || x + dx < 0 || x + dx >= width
                    || y + dy < 0 || y + dy >= height) continue;
                const int j = (y + dy) * width + x + dx;
                const double neighbour = elevation[j];
                if (!std::isfinite(neighbour)) throw std::invalid_argument("Non-finite routing elevation");
                const double gradient = (z - neighbour) / ((dx && dy) ? 1.4142135623730951 : 1.0);
                if (gradient > best_gradient) {
                    best_gradient = gradient;
                    network.downstream[i] = j;
                }
            }
        }
        std::sort(network.high_to_low.begin(), network.high_to_low.end(),
            [elevation](int a, int b) {
                return elevation[a] == elevation[b] ? a < b : elevation[a] > elevation[b];
            });
        return network;
    }

    struct RunonResult {
        double surface_theta;
        double root_theta;
        double absorbed_mm;
        double overflow_mm;
    };

    /** Runon enters surface storage, then the root store; excess continues downhill. */
    static RunonResult Absorb(double surface_theta, double root_theta, double runon_mm,
                             const SoilWaterBalance::Parameters& p) {
        if (!std::isfinite(runon_mm) || runon_mm < 0)
            throw std::invalid_argument("Invalid runon");
        const double surface_capacity = std::max(0.0,
            (p.theta_saturation - surface_theta) * p.depth_m * 1000.0);
        const double to_surface = std::min(runon_mm, surface_capacity);
        const double root_capacity = std::max(0.0,
            (p.theta_saturation - root_theta) * p.root_depth_m * 1000.0);
        const double to_root = std::min(runon_mm - to_surface, root_capacity);
        return {surface_theta + to_surface / (p.depth_m * 1000.0),
            root_theta + to_root / (p.root_depth_m * 1000.0),
            to_surface + to_root, runon_mm - to_surface - to_root};
    }

    struct DailyTotals {
        double generated_mm = 0.0;
        double absorbed_mm = 0.0;
        double exported_mm = 0.0;
    };

    /** Offer each cell's generated runoff downhill once, then pass excess on. With cell_params,
     * each cell absorbs up to its own soil's saturation instead of the shared one. */
    static DailyTotals Redistribute(const std::vector<int>& downstream,
                                    const std::vector<int>& high_to_low,
                                    const std::vector<unsigned char>& land_cell,
                                    const std::vector<float>& generated_runoff,
                                    std::vector<double>& runon,
                                    float* surface_theta, float* root_theta,
                                    double fraction, const SoilWaterBalance::Parameters& p,
                                    const SoilWaterBalance::Parameters* const* cell_params = nullptr) {
        const size_t count = downstream.size();
        if (high_to_low.size() != count || land_cell.size() != count
            || generated_runoff.size() != count || runon.size() != count
            || !surface_theta || !root_theta || !std::isfinite(fraction)
            || fraction < 0 || fraction > 1)
            throw std::invalid_argument("Invalid soil-water routing inputs");
        std::fill(runon.begin(), runon.end(), 0.0);
        DailyTotals totals;
        for (const int i : high_to_low) {
            const double generated = generated_runoff[i];
            const double incoming = runon[i];
            totals.generated_mm += generated;
            if (!land_cell[i]) {
                totals.exported_mm += generated + incoming;
                continue;
            }
            double overflow = 0.0;
            if (incoming > 0.0) {
                const auto stored = Absorb(surface_theta[i], root_theta[i], incoming,
                    cell_params ? *cell_params[i] : p);
                surface_theta[i] = static_cast<float>(stored.surface_theta);
                root_theta[i] = static_cast<float>(stored.root_theta);
                totals.absorbed_mm += stored.absorbed_mm;
                overflow = stored.overflow_mm;
            }
            totals.exported_mm += generated * (1.0 - fraction);
            const double onward = generated * fraction + overflow;
            const int next = downstream[i];
            if (next < 0) totals.exported_mm += onward;
            else runon[next] += onward;
        }
        return totals;
    }
};
