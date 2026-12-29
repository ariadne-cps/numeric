/***************************************************************************
 *            benchmark_floatmp_exact_compare.cpp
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

/** @file benchmark_floatmp_exact_compare.cpp
 *  @brief Exact mixed integer and binary64 comparisons by operand class.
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
#include "numeric/integer.hpp"
#include "numeric/rational.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 16u;

void measure_exact(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                   const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    const auto measure = [&](const std::string& label, const char* source, auto generator,
                             bool controls = false) {
        using Source = decltype(generator(0u).second);
        std::vector<FloatMP> left;
        std::vector<Source> right;
        std::vector<Rational> rational;
        for (unsigned i = 0u; i < pool_size; ++i) {
            auto values = generator(i);
            left.push_back(std::move(values.first));
            right.push_back(std::move(values.second));
            if (controls)
                rational.emplace_back(right.back());
        }
        const auto record = [&](const char* type, const char* direction, auto operation) {
            std::vector<AriadneBenchmark::AbsoluteDatum> rows;
            AriadneBenchmark::record_absolute(rows, runner, label.c_str(), bits,
                                              selection.iterations, selection.samples, [&](unsigned i) {
                                                  return operation(i % pool_size);
                                              });
            const auto& stats = rows.front().statistics;
            std::cout << bits << ',' << label << ',' << type << ',' << direction << ','
                      << selection.iterations << ',' << stats.count << ',' << runner.warmups()
                      << ',' << stats.median << ',' << stats.mad << ',' << stats.minimum
                      << ',' << stats.maximum << '\n';
        };
        record(source, "cmp_mp_first", [&](unsigned i) { return cmp(left[i], right[i]); });
        record(source, "cmp_exact_first", [&](unsigned i) { return cmp(right[i], left[i]); });
        record(source, "lt_mp_first", [&](unsigned i) { return left[i] < right[i]; });
        if (controls) {
            // Different exact source types may share the same operand class.
            const auto control_source = std::string("rational_control_") + source;
            record(control_source.c_str(), "cmp_mp_first", [&](unsigned i) { return cmp(left[i], rational[i]); });
        }
    };
    const FloatMP mp_zero(0, pr);
    const FloatMP mp_one(1, pr);
    const auto measure_integer_classes = [&](const char* source, auto generator, const std::string& name) {
        measure(name + "_aligned", source, [&](unsigned i) {
            const auto value = generator(i);
            return std::pair{FloatMP(value, FloatMP::ROUND_DOWNWARD, pr), value}; }, true);
        measure(name + "_opposite_sign", source, [&](unsigned i) {
            const auto value = generator(i);
            return std::pair{-FloatMP(value, FloatMP::ROUND_DOWNWARD, pr), value};
        });
        measure(name + "_neighbor", source, [&](unsigned i) {
            const auto value = generator(i);
            return std::pair{next(up, FloatMP(value, FloatMP::ROUND_UPWARD, pr)), value};
        });
        measure(name + "_different_exponent", source, [&](unsigned i) {
            const auto value = generator(i);
            return std::pair{FloatMP::max(pr), value};
        });
    };
    measure("zero_equal", "signed", [&](unsigned) { return std::pair{mp_zero, std::int64_t{0}}; }, true);
    measure("zero_equal", "unsigned", [&](unsigned) { return std::pair{mp_zero, std::uint64_t{0}}; });
    measure("zero_equal", "integer", [&](unsigned) { return std::pair{mp_zero, Integer(0)}; });
    measure("zero_rhs", "signed", [&](unsigned) { return std::pair{mp_one, std::int64_t{0}}; });
    measure("zero_lhs", "signed", [&](unsigned) { return std::pair{mp_zero, std::int64_t{1}}; });
    measure("zero_rhs", "integer", [&](unsigned) { return std::pair{mp_one, Integer(0)}; });
    measure("minimum_exponent", "integer", [&](unsigned) { return std::pair{FloatMP::min(pr), Integer(1)}; });
    measure("mp_nan", "integer", [&](unsigned) { return std::pair{FloatMP::nan(pr), Integer(1)}; });
    measure("mp_infinity", "integer", [&](unsigned) {
        return std::pair{FloatMP(ExactDouble(std::numeric_limits<double>::infinity()), pr), Integer(1)};
    });
    measure_integer_classes("signed", [](unsigned) { return std::numeric_limits<std::int64_t>::min(); }, "signed_min");
    measure_integer_classes("unsigned", [](unsigned) { return std::numeric_limits<std::uint64_t>::max(); }, "unsigned_max");
    for (unsigned width: {7u, 32u, 53u, 63u, 64u}) {
        const auto leading = std::uint64_t{1} << (width - 1u);
        for (bool dense: {false, true}) {
            const auto word = [&](unsigned i) {
                return dense ? leading | (leading - 1u - static_cast<std::uint64_t>(i))
                             : leading | (std::uint64_t{1} << (i % (width - 1u)));
            };
            const std::string name = std::to_string(width) + (dense ? "_dense" : "_sparse");
            measure_integer_classes("unsigned", word, name + "_positive");
            if (width <= 63u) {
                for (bool negative: {false, true}) {
                    measure_integer_classes("signed", [&](unsigned i) {
                        const auto value = static_cast<std::int64_t>(word(i));
                        return negative ? -value : value; }, name + (negative ? "_negative" : "_positive"));
                }
            }
        }
    }
    for (unsigned width: {7u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
        const auto leading = shift_left(BigUnsigned(1u), width - 1u);
        const auto top = sub(shift_left(BigUnsigned(1u), width), BigUnsigned(1u));
        for (bool dense: {false, true}) {
            for (bool negative: {false, true}) {
                const auto generator = [&](unsigned i) {
                    const auto magnitude = dense
                                             ? sub(top, BigUnsigned(i))
                                             : add(leading, shift_left(BigUnsigned(1u), (i * 13u) % (width - 1u)));
                    return Integer::from_magnitude(magnitude, negative);
                };
                const std::string name = std::to_string(width) + (dense ? "_dense" : "_sparse") + (negative ? "_negative" : "_positive");
                measure_integer_classes("integer", generator, name);
            }
        }
    }
    constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
    for (bool negative: {false, true}) {
        const auto binary = [&](unsigned field, std::uint64_t fraction) {
            const auto raw = (static_cast<std::uint64_t>(negative) << 63u) | (static_cast<std::uint64_t>(field) << 52u) | fraction;
            return ExactDouble(std::bit_cast<double>(raw));
        };
        const std::string suffix = negative ? "_negative" : "_positive";
        for (unsigned field: {0u, 1u, 1023u, 2046u}) {
            for (bool dense: {false, true}) {
                const auto generator = [&](unsigned i) {
                    return binary(field, dense ? hidden - 1u - i : std::uint64_t{1} << (i % 52u));
                };
                const std::string name = "binary_field_" + std::to_string(field) + (dense ? "_dense" : "_sparse") + suffix;
                measure_integer_classes("exact_double", generator, name);
            }
        }
        measure("binary_zero" + suffix, "exact_double", [&](unsigned) { return std::pair{mp_zero, binary(0u, 0u)}; });
        measure("binary_infinity" + suffix, "exact_double", [&](unsigned) { return std::pair{mp_one, binary(2047u, 0u)}; });
        measure("binary_nan" + suffix, "exact_double", [&](unsigned) { return std::pair{mp_one, binary(2047u, hidden >> 1u)}; });
        measure("binary_minimum_exponent" + suffix, "exact_double", [&](unsigned) {
            return std::pair{negative ? -FloatMP::min(pr) : FloatMP::min(pr), binary(0u, 1u)};
        });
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
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-exact-compare", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,input_class,source,direction,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_exact(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_exact_compare: " << error.what() << '\n';
        return 1;
    }
}
