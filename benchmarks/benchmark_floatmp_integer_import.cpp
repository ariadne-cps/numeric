/***************************************************************************
 *            benchmark_floatmp_integer_import.cpp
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

/** @file benchmark_floatmp_integer_import.cpp
 *  @brief Class-separated measurements of native FloatMP integer imports.
 */

#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "numeric/builtin.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/integer.hpp"
#include "numeric/rational.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 32u;

/** @brief Measure preconstructed integer inputs by source type and width. */
void measure_imports(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                     const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const std::array<FloatMP::RoundingModeType, 4u> modes{
        FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
        FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    const std::array<const char*, 4u> mode_names{"nearest", "down", "up", "zero"};
    RoundingSession<FloatMP> session;
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        FloatMP::set_rounding_mode(mode);
        const auto measure = [&](const std::string& input_class, const char* source, auto&& values) {
            std::vector<AriadneBenchmark::AbsoluteDatum> rows;
            AriadneBenchmark::record_absolute(rows, runner, input_class.c_str(), bits,
                                              selection.iterations, selection.samples, [&](unsigned i) {
                                                  return FloatMP(values[i % values.size()], mode, pr);
                                              });
            const auto emit = [&](const char* operation, const Bench::Statistics& stats) {
                std::cout << bits << ',' << mode_names[m] << ',' << input_class << ',' << source
                          << ',' << operation << ',' << selection.iterations << ',' << stats.count << ','
                          << runner.warmups() << ',' << stats.median << ',' << stats.mad
                          << ',' << stats.minimum << ',' << stats.maximum << '\n';
            };
            emit("construct", rows.front().statistics);
            using Source = std::decay_t<decltype(values[0u])>;
            if constexpr (std::is_integral_v<Source> || std::is_same_v<Source, Integer>) {
                // Keep one persistent destination to measure the public
                // assignment path, including the existing replacement/swap.
                FloatMP destination(pr);
                rows.clear();
                AriadneBenchmark::record_absolute(rows, runner, input_class.c_str(), bits,
                                                  selection.iterations, selection.samples, [&](unsigned i) {
                                                      destination = values[i % values.size()];
                                                      Bench::keep_alive(destination);
                                                      return &destination;
                                                  });
                emit("assign", rows.front().statistics);
            }
        };
        measure("zero", "signed", std::array<std::int64_t, 1u>{0});
        measure("zero", "unsigned", std::array<std::uint64_t, 1u>{0u});
        measure("zero", "integer", std::array<Integer, 1u>{Integer(0)});
        measure("minimum_signed", "signed",
                std::array<std::int64_t, 1u>{std::numeric_limits<std::int64_t>::min()});
        measure("maximum_unsigned", "unsigned",
                std::array<std::uint64_t, 1u>{std::numeric_limits<std::uint64_t>::max()});
        for (unsigned width: {7u, 31u, 32u, 53u, 63u, 64u}) {
            const auto leading = std::uint64_t{1} << (width - 1u);
            const auto mask = leading - 1u;
            for (bool dense: {false, true}) {
                std::vector<std::uint64_t> words;
                std::vector<std::int64_t> signed_positive, signed_negative;
                std::vector<Integer> integer_positive, integer_negative;
                for (unsigned i = 0u; i < pool_size; ++i) {
                    const auto word = dense
                                        ? leading | (mask - static_cast<std::uint64_t>(i))
                                        : leading | (std::uint64_t{1} << (i % (width - 1u)));
                    words.push_back(word);
                    integer_positive.emplace_back(word);
                    integer_negative.push_back(-Integer(word));
                    if (width <= 63u) {
                        signed_positive.push_back(static_cast<std::int64_t>(word));
                        signed_negative.push_back(-static_cast<std::int64_t>(word));
                    }
                }
                const std::string name = std::to_string(width) + (dense ? "_dense" : "_sparse");
                measure(name + "_positive", "unsigned", words);
                measure(name + "_positive", "integer", integer_positive);
                measure(name + "_negative", "integer", integer_negative);
                if (width <= 63u) {
                    measure(name + "_positive", "signed", signed_positive);
                    measure(name + "_negative", "signed", signed_negative);
                }
            }
        }
        for (unsigned width: {65u, 128u, 256u, 257u, 512u, 1024u}) {
            const auto leading = shift_left(BigUnsigned(1u), width - 1u);
            const auto top = sub(shift_left(BigUnsigned(1u), width), BigUnsigned(1u));
            for (bool dense: {false, true}) {
                std::vector<Integer> positive, negative;
                for (unsigned i = 0u; i < pool_size; ++i) {
                    const auto magnitude = dense
                                             ? sub(top, BigUnsigned(i))
                                             : add(leading, shift_left(BigUnsigned(1u), (i * 13u) % (width - 1u)));
                    positive.push_back(Integer::from_magnitude(magnitude, false));
                    negative.push_back(Integer::from_magnitude(magnitude, true));
                }
                const std::string name = std::to_string(width) + (dense ? "_dense" : "_sparse");
                measure(name + "_positive", "integer", positive);
                measure(name + "_negative", "integer", negative);
            }
        }
        // Separate exact halfway/neighbor/carry paths at each destination
        // precision, including inputs with more than one limb.
        const auto half = shift_left(BigUnsigned(1u), 6u);
        const auto leading = shift_left(BigUnsigned(1u), static_cast<std::size_t>(bits) + 6u);
        const auto tie = add(leading, half);
        const auto odd_tie = add(tie, shift_left(BigUnsigned(1u), 7u));
        const auto carry = sub(shift_left(BigUnsigned(1u), static_cast<std::size_t>(bits) + 7u), half);
        const auto measure_boundary = [&](const char* name, const BigUnsigned& magnitude) {
            for (bool negative: {false, true}) {
                const std::string label = std::string(name) + (negative ? "_negative" : "_positive");
                measure(label, "integer", std::array<Integer, 1u>{Integer::from_magnitude(magnitude, negative)});
                if (magnitude.size() == 1u) {
                    const auto word = magnitude.limb(0u);
                    if (!negative)
                        measure(label, "unsigned", std::array<std::uint64_t, 1u>{word});
                    if (word <= static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
                        const auto value = static_cast<std::int64_t>(word);
                        measure(label, "signed", std::array<std::int64_t, 1u>{negative ? -value : value});
                    }
                }
            }
        };
        measure_boundary("tie_even", tie);
        measure_boundary("tie_odd", odd_tie);
        measure_boundary("tie_below", sub(tie, BigUnsigned(1u)));
        measure_boundary("tie_above", add(tie, BigUnsigned(1u)));
        measure_boundary("tie_carry", carry);
        // Unaffected genuine ratio and binary64 import controls.
        std::vector<Rational> ratios;
        std::vector<ExactDouble> doubles;
        for (unsigned i = 0u; i < pool_size; ++i) {
            ratios.emplace_back(Integer(3u * i + 1u), Integer(3u));
            doubles.emplace_back(static_cast<double>(i) / 32.0);
        }
        measure("control", "rational", ratios);
        measure("control", "binary64", doubles);
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {2u, 24u, 32u, 53u, 63u, 64u, 65u, 128u, 256u, 257u, 512u};
        selection.iterations = 2000u;
        selection.samples = 11u;
        Bench::CommandLine cli;
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-integer-import", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,rounding,input_class,source,operation,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_imports(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_integer_import: " << error.what() << '\n';
        return 1;
    }
}
