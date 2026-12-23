// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2003-2026, Aarhus University. See LICENSE for the full licence text.
#pragma once

#include <algorithm>
#include <cmath>

/** Conversion of percent volumetric water content to positive MPa. */
struct SoilWaterPotential {
    // Same float result as the original 40-iteration converter. Once the
    // midpoint cannot move, additional iterations cannot change the answer.
    static float Exact(float theta, const float* p) {
        if (p[1] == 0.0f) return 0.0f;
        float lo = 0.0f, hi = 7.0f;
        for (int iter = 0; iter < 40; ++iter) {
            const float mid = 0.5f * (lo + hi);
            if (mid == lo || mid == hi) break;
            const float th = p[0] + (p[1] - p[0]) / powf(
                1.0f + p[2] * powf(10.0f, mid * p[3]), 1.0f - 1.0f / p[3]);
            if (th > theta) lo = mid; else hi = mid;
        }
        return powf(10.0f, 0.5f * (lo + hi) - 4.0f);
    }

    // Optional numerical approximation to Exact, using the algebraic inverse
    // of the same equation. Default runtime queries retain Exact compatibility.
    static float Algebraic(float theta, const float* p) {
        if (p[1] == 0.0f) return 0.0f;
        if (!std::isfinite(theta) || !std::isfinite(p[0]) || !std::isfinite(p[1])
            || !std::isfinite(p[2]) || !std::isfinite(p[3])
            || p[1] <= p[0] || p[2] <= 0 || p[3] <= 1)
            return Exact(theta, p);
        if (theta <= p[0]) return 1000.0f;
        if (theta >= p[1]) return 0.0001f;
        const double d = p[3];
        const double ratio = (double(p[1]) - p[0]) / (double(theta) - p[0]);
        const double inner = std::expm1(std::log(ratio) / (1.0 - 1.0 / d)) / p[2];
        const double pf = std::clamp(std::log10(inner) / d, 0.0, 7.0);
        return static_cast<float>(std::pow(10.0, pf - 4.0));
    }
};
