/***************************************************************************
 *            benchmark_floatmp_trigonometric.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Numeric.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file benchmark_floatmp_trigonometric.cpp
 *  @brief Per-class timings of certified trigonometric reconstruction.
 */

#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "numeric/floatmp.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

void measure_width(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                   const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const FloatMP one(1, pr);
    const auto near_half = shft(one, Int(-1));
    const auto ordinary_small = FloatMP(Rational(3, 4), FloatMP::ROUND_TO_NEAREST, pr);
    struct Input {
        const char* label;
        FloatMP value;
    };
    const std::array<Input, 7u> inputs{
        {{"half_center", near_half},
         {"small_general", ordinary_small},
         {"one_halving", FloatMP(2, pr)},
         {"medium_355", FloatMP(355, pr)},
         {"large_1024", shft(one, Int(10))},
         {"large_2p20", shft(one, Int(20))},
         {"large_2p128", shft(one, Int(128))}}
    };
    const std::array<FloatMP::RoundingModeType, 4u> modes{
        FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
        FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    const std::array<const char*, 4u> mode_names{"nearest", "down", "up", "zero"};
    const auto record = [&](const char* op, const char* label, std::size_t m, auto evaluate) {
        std::vector<AriadneBenchmark::AbsoluteDatum> rows;
        AriadneBenchmark::record_absolute(rows, runner, op, bits,
                                          selection.iterations, selection.samples, evaluate);
        const auto& stats = rows.front().statistics;
        std::cout << bits << ',' << op << ',' << label << ',' << mode_names[m] << ','
                  << selection.iterations << ',' << stats.count << ',' << runner.warmups()
                  << ',' << stats.median << ',' << stats.mad << ','
                  << stats.minimum << ',' << stats.maximum << '\n';
    };
    for (const auto& input: inputs) {
        // Both signs are prepared outside timing. At very short widths,
        // 355 may round to another integer, so use only the requested
        // campaign widths (>=53 bits) for comparisons.
        const std::array<FloatMP, 2u> values{input.value, -input.value};
        for (std::size_t m = 0u; m < modes.size(); ++m) {
            const auto mode = modes[m];
            record("sin", input.label, m, [&](unsigned i) { return sin(mode, values[i & 1u]); });
            record("cos", input.label, m, [&](unsigned i) { return cos(mode, values[i & 1u]); });
            record("tan", input.label, m, [&](unsigned i) { return tan(mode, values[i & 1u]); });
        }
    }
    // Unchanged general certified kernels as controls, at a noncenter.
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        record("exp", "general_control", m, [&](unsigned) { return exp(mode, ordinary_small); });
        record("log", "general_control", m, [&](unsigned) { return log(mode, ordinary_small); });
        record("atan", "general_control", m, [&](unsigned) { return atan(mode, ordinary_small); });
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {53u, 65u, 128u, 256u, 1024u};
        selection.iterations = 10u;
        selection.samples = 7u;
        Bench::CommandLine cli;
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-trigonometric", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,operation,input_class,mode,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_width(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_trigonometric: " << error.what() << '\n';
        return 1;
    }
}
