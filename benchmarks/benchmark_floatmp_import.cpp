/***************************************************************************
 *            benchmark_floatmp_import.cpp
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

/** @file benchmark_floatmp_import.cpp
 *  @brief Class-separated native FloatMP import measurements.
 */

#include <array>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "numeric/builtin.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/rational.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
constexpr unsigned pool_size = 32u;

/** @brief Measure binary64 inputs by their actual encoded class. */
void measure_imports(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                     const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const std::array<FloatMP::RoundingModeType, 4u> modes{
        FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
        FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    const std::array<const char*, 4u> mode_names{"nearest", "down", "up", "zero"};
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        for (bool negative: {false, true}) {
            const std::uint64_t sign_bit = negative ? std::uint64_t{1} << 63u : 0u;
            const auto measure = [&](const char* name, auto raw_at, bool control = false) {
                std::vector<ExactDouble> values;
                std::vector<Rational> rationals;
                for (unsigned i = 0u; i < pool_size; ++i) {
                    values.emplace_back(std::bit_cast<double>(static_cast<std::uint64_t>(sign_bit | raw_at(i))));
                    if (control)
                        rationals.emplace_back(values.back());
                }
                std::vector<AriadneBenchmark::AbsoluteDatum> rows;
                AriadneBenchmark::record_absolute(rows, runner, name, bits,
                                                  selection.iterations, selection.samples, [&](unsigned i) {
                                                      return FloatMP(values[i % pool_size], mode, pr);
                                                  });
                if (control) {
                    AriadneBenchmark::record_absolute(rows, runner, "rational_control", bits,
                                                      selection.iterations, selection.samples, [&](unsigned i) {
                                                          return FloatMP(rationals[i % pool_size], mode, pr);
                                                      });
                }
                for (const auto& row: rows) {
                    const auto& s = row.statistics;
                    std::cout << bits << ',' << mode_names[m] << ','
                              << (negative ? "negative" : "positive") << ','
                              << name << ',' << (row.operation == "rational_control" ? "rational" : "binary64")
                              << ',' << selection.iterations << ',' << s.count << ','
                              << runner.warmups() << ',' << s.median << ',' << s.mad
                              << ',' << s.minimum << ',' << s.maximum << '\n';
                }
            };
            const auto normal = [](unsigned field, std::uint64_t fraction) {
                return (static_cast<std::uint64_t>(field) << 52u) | fraction;
            };
            measure("zero", [](unsigned) { return std::uint64_t{0}; });
            measure("infinity", [&](unsigned) { return normal(2047u, 0u); });
            measure("quiet_nan", [&](unsigned i) { return normal(2047u, (hidden >> 1u) | i); });
            measure("normal_power_two", [&](unsigned i) { return normal(1u + 65u * i, 0u); });
            measure("normal_sparse", [&](unsigned i) {
                return normal(1u + 65u * i, std::uint64_t{1} << (i % 52u));
            });
            measure("normal_low", [&](unsigned i) { return normal(1u + i, 0x5555555555555ULL + 2u * i); }, true);
            measure("normal_middle", [&](unsigned i) { return normal(1008u + i, 0xaaaaaaaaaaaaaULL + 2u * i); }, true);
            measure("normal_high", [&](unsigned i) { return normal(2046u - i, hidden - 1u - 2u * i); }, true);
            measure("subnormal_sparse", [](unsigned i) { return std::uint64_t{1} << i; });
            measure("subnormal_dense", [](unsigned i) { return hidden - 1u - 2u * i; }, true);
            if (bits < 53u) {
                const auto half = std::uint64_t{1} << (52u - bits);
                measure("tie_even", [&](unsigned i) { return normal(1008u + i, half); });
                measure("tie_odd", [&](unsigned i) { return normal(1008u + i, 3u * half); });
                measure("tie_below", [&](unsigned i) { return normal(1008u + i, half - 1u); });
                measure("tie_above", [&](unsigned i) { return normal(1008u + i, half + 1u); });
                measure("tie_carry", [&](unsigned i) { return normal(1008u + i, hidden - half); });
            }
        }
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
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-import", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,rounding,sign,input_class,source,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_imports(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_import: " << error.what() << '\n';
        return 1;
    }
}
