/***************************************************************************
 *            benchmark_floatmp_mixed_compare.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Numeric.
 *
 *  Ariadne Numeric is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Numeric is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Numeric. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file benchmark_floatmp_mixed_compare.cpp
 *  @brief Class-separated exact FloatMP/FloatDP comparison measurements.
 */

#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "numeric/builtin.hpp"
#include "numeric/floatdp.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/rational.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 32u;
constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;

void measure_comparisons(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                         const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const MultiplePrecision binary_precision(53u);
    const auto binary = [](unsigned field, std::uint64_t fraction) {
        return FloatDP(ExactDouble(std::bit_cast<double>(
                           (static_cast<std::uint64_t>(field) << 52u) | fraction)),
                       dp);
    };
    for (bool negative: {false, true}) {
        // The class generator creates positive operands; apply signs once
        // during setup. Neither source creation nor reference is timed.
        const auto measure = [&](const char* name, auto make_pair, bool controls = false,
                                 bool opposite = false) {
            std::vector<FloatMP> left, native;
            std::vector<FloatDP> right;
            std::vector<Rational> rational;
            for (unsigned i = 0u; i < pool_size; ++i) {
                auto pair = make_pair(i);
                left.push_back(negative ? -pair.first : pair.first);
                right.push_back((negative != opposite) ? -pair.second : pair.second);
                if (controls) {
                    native.emplace_back(right.back(), binary_precision);
                    rational.emplace_back(right.back());
                }
            }
            const auto record = [&](const char* source, const char* direction, auto operation) {
                std::vector<AriadneBenchmark::AbsoluteDatum> rows;
                AriadneBenchmark::record_absolute(rows, runner, name, bits,
                                                  selection.iterations, selection.samples, [&](unsigned i) {
                                                      return operation(i % pool_size);
                                                  });
                const auto& s = rows.front().statistics;
                std::cout << bits << ',' << (negative ? "negative" : "positive")
                          << ',' << name << ',' << source << ',' << direction << ','
                          << selection.iterations << ',' << s.count << ','
                          << runner.warmups() << ',' << s.median << ',' << s.mad
                          << ',' << s.minimum << ',' << s.maximum << '\n';
            };
            record("binary64", "mp_first", [&](unsigned i) { return cmp(left[i], right[i]); });
            record("binary64", "dp_first", [&](unsigned i) { return cmp(right[i], left[i]); });
            if (controls) {
                record("mp53", "mp_first", [&](unsigned i) { return cmp(left[i], native[i]); });
                record("rational", "mp_first", [&](unsigned i) { return cmp(left[i], rational[i]); });
            }
        };
        const auto one = binary(1023u, 0u);
        const auto zero_dp = binary(0u, 0u);
        const auto dp_infinity_value = binary(2047u, 0u);
        const auto dp_nan_value = binary(2047u, hidden >> 1u);
        const FloatMP mp_one(1, pr);
        const FloatMP mp_zero(0, pr);
        measure("zero_equal", [&](unsigned) { return std::pair{mp_zero, zero_dp}; }, false, true);
        measure("mp_zero", [&](unsigned) { return std::pair{mp_zero, one}; });
        measure("dp_zero", [&](unsigned) { return std::pair{mp_one, zero_dp}; });
        measure("infinity_equal", [&](unsigned) { return std::pair{FloatMP(dp_infinity_value, pr), dp_infinity_value}; });
        measure("infinity_opposite", [&](unsigned) { return std::pair{FloatMP(dp_infinity_value, pr), dp_infinity_value}; }, false, true);
        measure("mp_infinity", [&](unsigned) { return std::pair{FloatMP(dp_infinity_value, pr), one}; });
        measure("dp_infinity", [&](unsigned) { return std::pair{mp_one, dp_infinity_value}; });
        measure("mp_nan", [&](unsigned) { return std::pair{FloatMP(dp_nan_value, pr), one}; });
        measure("dp_nan", [&](unsigned) { return std::pair{mp_one, dp_nan_value}; });
        measure("opposite_sign", [&](unsigned i) {
            const auto v = binary(1023u, i);
            return std::pair{FloatMP(v, pr), v}; }, false, true);
        measure("equal_power_two", [&](unsigned i) {
            const auto v = binary(1u + 65u * i, 0u);
            return std::pair{FloatMP(v, pr), v}; }, true);
        const auto dense = [&](unsigned field, unsigned i) {
            return binary(field, hidden - 1u - 2u * i);
        };
        for (unsigned field: {1u, 1023u, 2046u}) {
            const char* label = field == 1u ? "dense_low" : field == 1023u ? "dense_middle"
                                                                           : "dense_high";
            measure(label, [&](unsigned i) {
                const auto v = dense(field, i);
                return std::pair{FloatMP(v, FloatMP::ROUND_DOWNWARD, pr), v}; }, true);
        }
        measure("sparse_normal", [&](unsigned i) {
            const auto v = binary(1u + 65u * i, std::uint64_t{1} << i);
            return std::pair{FloatMP(v, FloatMP::ROUND_UPWARD, pr), v};
        });
        measure("sparse_subnormal", [&](unsigned i) {
            const auto v = binary(0u, std::uint64_t{1} << ((i * 13u) % 52u));
            return std::pair{FloatMP(v, pr), v}; }, true);
        measure("dense_subnormal", [&](unsigned i) {
            const auto v = dense(0u, i);
            return std::pair{FloatMP(v, FloatMP::ROUND_DOWNWARD, pr), v}; }, true);
        measure("mp_neighbor_below", [&](unsigned i) {
            const auto v = binary(1008u + i, 0u);
            return std::pair{next(down, FloatMP(v, pr)), v}; }, true);
        measure("mp_neighbor_above", [&](unsigned i) {
            const auto v = binary(1008u + i, 0u);
            return std::pair{next(up, FloatMP(v, pr)), v}; }, true);
        measure("dp_neighbor_below", [&](unsigned i) {
            const auto v = binary(1008u + i, 0u);
            return std::pair{FloatMP(v, pr), binary(1007u + i, hidden - 1u)};
        });
        measure("dp_neighbor_above", [&](unsigned i) {
            const auto v = binary(1008u + i, 0u);
            return std::pair{FloatMP(v, pr), binary(1008u + i, 1u)};
        });
        measure("different_binades", [&](unsigned i) {
            return std::pair{FloatMP(binary(1u + i, 1u), pr), binary(2046u - i, 1u)};
        });
        measure("native_exponent_min", [&](unsigned) {
            return std::pair{FloatMP::min(pr), binary(0u, 1u)};
        });
        measure("native_exponent_max", [&](unsigned) {
            return std::pair{FloatMP::max(pr), dense(2046u, 0u)};
        });
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {2u, 24u, 52u, 53u, 54u, 64u, 65u, 128u, 256u, 257u, 512u};
        selection.iterations = 2000u;
        selection.samples = 11u;
        Bench::CommandLine cli;
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-mixed-compare", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,sign,input_class,source,direction,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_comparisons(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_mixed_compare: " << error.what() << '\n';
        return 1;
    }
}
