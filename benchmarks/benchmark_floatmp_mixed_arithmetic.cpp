/***************************************************************************
 *            benchmark_floatmp_mixed_arithmetic.cpp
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

/** @file benchmark_floatmp_mixed_arithmetic.cpp
 *  @brief Class-separated rounded FloatMP/binary64 arithmetic timings.
 */

#include <array>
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

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 16u;
constexpr std::uint64_t hidden_bit = std::uint64_t{1} << 52u;

ExactDouble exact_binary(unsigned field, std::uint64_t fraction, bool negative = false) {
    return ExactDouble(std::bit_cast<double>(
        (static_cast<std::uint64_t>(negative) << 63u) |
        (static_cast<std::uint64_t>(field) << 52u) | fraction));
}

void measure_arithmetic(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                        const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const std::array<FloatMP::RoundingModeType, 4u> modes{
        FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
        FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    const std::array<const char*, 4u> names{"nearest", "down", "up", "zero"};
    RoundingSession<FloatMP> session;
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        FloatMP::set_rounding_mode(mode);
        const auto measure = [&](const std::string& input_class, auto generator,
                                 bool control = false, bool multiplicative_only = false,
                                 bool include_reverse_division = true) {
            std::vector<FloatMP> left, native_right;
            std::vector<ExactDouble> exact_right;
            std::vector<FloatDP> dp_right;
            for (unsigned i = 0u; i < pool_size; ++i) {
                auto pair = generator(i);
                left.push_back(std::move(pair.first));
                exact_right.push_back(pair.second);
                dp_right.emplace_back(pair.second, dp);
                if (control)
                    native_right.emplace_back(pair.second, pr);
            }
            const auto record = [&](const char* source, const char* operation,
                                    const char* direction, auto evaluate) {
                std::vector<AriadneBenchmark::AbsoluteDatum> rows;
                AriadneBenchmark::record_absolute(rows, runner, input_class.c_str(), bits,
                    selection.iterations, selection.samples, [&](unsigned i) {
                        return evaluate(i % pool_size);
                    });
                const auto& stats = rows.front().statistics;
                std::cout << bits << ',' << names[m] << ',' << input_class << ','
                          << source << ',' << operation << ',' << direction << ','
                          << selection.iterations << ',' << stats.count << ',' << runner.warmups()
                          << ',' << stats.median << ',' << stats.mad << ','
                          << stats.minimum << ',' << stats.maximum << '\n';
            };
            const auto measure_source = [&](const char* source, const auto& right) {
                if (!multiplicative_only) {
                    record(source, "add", "mp_first", [&](unsigned i) { return add(mode, left[i], right[i]); });
                    record(source, "add", "other_first", [&](unsigned i) { return add(mode, right[i], left[i]); });
                    record(source, "sub", "mp_first", [&](unsigned i) { return sub(mode, left[i], right[i]); });
                    record(source, "sub", "other_first", [&](unsigned i) { return sub(mode, right[i], left[i]); });
                }
                record(source, "mul", "mp_first", [&](unsigned i) { return mul(mode, left[i], right[i]); });
                record(source, "mul", "other_first", [&](unsigned i) { return mul(mode, right[i], left[i]); });
                record(source, "div", "mp_first", [&](unsigned i) { return div(mode, left[i], right[i]); });
                if (include_reverse_division)
                    record(source, "div", "other_first", [&](unsigned i) { return div(mode, right[i], left[i]); });
            };
            measure_source("exact_double", exact_right);
            measure_source("floatdp", dp_right);
            if (control)
                measure_source("mp_control", native_right);
        };
        const FloatMP one_mp(1, pr);
        const FloatMP zero_mp(0, pr);
        const ExactDouble exact_one(1.0);
        const ExactDouble exact_zero(0.0);
        measure("unit", [&](unsigned i) {
            return std::pair{FloatMP(i + 1u, pr), exact_one};
        }, true);
        measure("cancellation", [&](unsigned) { return std::pair{one_mp, exact_one}; }, true);
        measure("opposite_sign", [&](unsigned) { return std::pair{-one_mp, exact_one}; }, true);
        measure("binary_zero", [&](unsigned) { return std::pair{one_mp, exact_zero}; });
        measure("binary_negative_zero", [&](unsigned) {
            return std::pair{-one_mp, ExactDouble(-0.0)};
        });
        measure("mp_zero", [&](unsigned) { return std::pair{zero_mp, ExactDouble(1.5)}; });
        measure("both_zero", [&](unsigned) { return std::pair{-zero_mp, ExactDouble(-0.0)}; });
        measure("binary_negative_zero_positive_mp", [&](unsigned) {
            return std::pair{one_mp, ExactDouble(-0.0)};
        });
        measure("mp_negative_zero", [&](unsigned) {
            return std::pair{-zero_mp, ExactDouble(1.5)};
        });
        measure("mp_negative_zero_negative_binary", [&](unsigned) {
            return std::pair{-zero_mp, ExactDouble(-1.5)};
        });
        measure("mp_infinity_binary_negative_zero", [&](unsigned) {
            return std::pair{-FloatMP::inf(pr), ExactDouble(-0.0)};
        });
        measure("mp_negative_zero_binary_infinity", [&](unsigned) {
            return std::pair{-zero_mp, exact_binary(2047u, 0u, true)};
        });
        measure("mp_nan", [&](unsigned) { return std::pair{FloatMP::nan(pr), exact_one}; });
        measure("binary_nan", [&](unsigned) { return std::pair{one_mp, exact_binary(2047u, hidden_bit >> 1u)}; });
        measure("mp_infinity", [&](unsigned) { return std::pair{-FloatMP::inf(pr), exact_one}; });
        measure("binary_infinity", [&](unsigned) { return std::pair{one_mp, exact_binary(2047u, 0u)}; });
        measure("both_infinite", [&](unsigned) {
            return std::pair{FloatMP::inf(pr), exact_binary(2047u, 0u, true)};
        });
        for (unsigned field: {0u, 1u, 1023u, 2046u}) {
            for (bool dense: {false, true}) {
                for (bool negative: {false, true}) {
                    const std::string name = "field_" + std::to_string(field)
                        + (dense ? "_dense" : "_sparse")
                        + (negative ? "_negative" : "_positive");
                    measure(name + "_aligned", [&](unsigned i) {
                        const auto fraction = dense ? hidden_bit - 1u - 2u * i
                            : std::uint64_t{1} << ((i * 13u) % 52u);
                        const auto y = exact_binary(field, fraction, negative);
                        return std::pair{FloatMP(y, FloatMP::ROUND_DOWNWARD, pr), y};
                    });
                }
            }
        }
        measure("binary_much_smaller", [&](unsigned i) {
            return std::pair{one_mp, exact_binary(0u, std::uint64_t{1} << i)};
        });
        measure("binary_much_larger", [&](unsigned i) {
            return std::pair{one_mp, exact_binary(2046u, hidden_bit - 1u - i, true)};
        });
        measure("mp_neighbor_above", [&](unsigned) {
            return std::pair{next(up, one_mp), exact_one};
        }, true);
        measure("mp_neighbor_below", [&](unsigned) {
            return std::pair{next(down, one_mp), exact_one};
        }, true);
        // Only exact multiplicative identities at the native exponent
        // limits. Other operations can legitimately overflow there.
        measure("native_exponent_min", [&](unsigned) {
            return std::pair{FloatMP::min(pr), exact_one};
        }, false, true, false);
        measure("native_exponent_max", [&](unsigned) {
            return std::pair{FloatMP::max(pr), exact_one};
        }, false, true, false);
        // Probe both sides of the sufficient native-scale guard.
        // The distances leave room for every product/quotient of 1.5
        // in either order; additive paths are not part of this probe.
        const Int margin = static_cast<Int>(2u * bits + 2048u);
        for (bool upper_limit: {false, true}) {
            for (bool inside_guard: {false, true}) {
                const auto distance = inside_guard ? margin : margin - 1;
                const auto value = upper_limit ? shft(FloatMP::max(pr), -distance)
                                               : shft(FloatMP::min(pr), distance);
                const std::string label = std::string(upper_limit ? "upper" : "lower") +
                    (inside_guard ? "_scale_guard_inside" : "_scale_guard_outside");
                measure(label, [&](unsigned i) {
                    return std::pair{(i & 1u) != 0u ? -value : value, ExactDouble(1.5)};
                }, false, true);
            }
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u};
        selection.iterations = 2000u;
        selection.samples = 11u;
        Bench::CommandLine cli;
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-mixed-arithmetic", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,rounding,input_class,source,operation,direction,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_arithmetic(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_mixed_arithmetic: " << error.what() << '\n';
        return 1;
    }
}
