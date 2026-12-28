/***************************************************************************
 *            benchmark_floatmp_integration_workload.cpp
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

/** @file benchmark_floatmp_integration_workload.cpp
 *  @brief Numeric-level DP/MP baseline for validated integration workloads.
 */

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "benchmark_backend_workload.hpp"
#include "numeric/builtin.hpp"
#include "numeric/float_bounds.hpp"
#include "numeric/floatdp.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/rational.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 32u;
constexpr unsigned horner_steps = 8u;

/** @brief Check an enclosure against a rational point outside the timer. */
template<class F>
void check_contains(const Bounds<F>& enclosure, const Rational& reference) {
    if (cmp(Rational(enclosure.lower_raw()), reference) == Comparison::GREATER ||
        cmp(Rational(enclosure.upper_raw()), reference) == Comparison::LESS)
        throw std::runtime_error("integration workload enclosure check failed");
}

/** @brief Run identical operations with precision selected by the caller. */
template<class F>
void run_workloads(const char* backend, unsigned bits,
                   const AriadneBenchmark::AbsoluteSelection& selection,
                   const Bench::Runner& runner, const std::string& filter) {
    using B = Bounds<F>;
    const auto pr = AriadneBenchmark::BackendPool<F>::precision_at(bits);
    const typename F::RoundingModeType nearest_mode = F::ROUND_TO_NEAREST;
    const typename F::RoundingModeType downward_mode = F::ROUND_DOWNWARD;
    const typename F::RoundingModeType upward_mode = F::ROUND_UPWARD;
    std::vector<ExactDouble> sources;
    std::vector<F> a, b, close, tiny, points;
    std::vector<B> boxes, other, positive, point_boxes;
    const F zero_value(0u, pr);
    for (unsigned j = 0u; j < pool_size; ++j) {
        const int signed_index = static_cast<int>(j);
        const double magnitude = std::ldexp(0x1.123456789abcdp0 +
                                               std::ldexp(static_cast<double>(j), -48),
                                           signed_index % 17 - 8);
        const double source = j % 2u == 0u ? magnitude : -magnitude;
        sources.emplace_back(source);
        a.emplace_back(sources.back(), nearest_mode, pr);
        close.emplace_back(ExactDouble(std::nextafter(source, 0.0)), nearest_mode, pr);
        tiny.emplace_back(ExactDouble(std::ldexp(source, -160)), nearest_mode, pr);
        // Non-dyadic exact sources populate the full MP significand at
        // every precision. Both backends round the same exact input once.
        b.emplace_back(Rational(ExactDouble(source)) / Rational(3), nearest_mode, pr);
        const double center = static_cast<double>(signed_index % 17 - 8) / 64.0;
        points.emplace_back(ExactDouble(center), nearest_mode, pr);
        point_boxes.emplace_back(F(ExactDouble(center - 0x1p-6), pr),
                                 F(ExactDouble(center + 0x1p-6), pr));
        // Include positive, negative and zero-crossing combinations;
        // the division denominator is always strictly positive.
        const double left = static_cast<double>(signed_index % 3 - 1);
        const double right = static_cast<double>((signed_index / 3) % 3 - 1);
        boxes.emplace_back(F(ExactDouble(left - 0.25), pr),
                           F(ExactDouble(left + 0.25), pr));
        other.emplace_back(F(ExactDouble(right - 0.375), pr),
                           F(ExactDouble(right + 0.375), pr));
        positive.emplace_back(F(ExactDouble(magnitude), pr),
                              F(ExactDouble(2.0 * magnitude), pr));
    }
    const auto index = [](unsigned i) { return i % pool_size; };
    const auto scalar_horner = [&](unsigned i) {
        F value = b[index(i)];
        for (unsigned k = 1u; k <= horner_steps; ++k)
            value = fma(nearest_mode, value, points[index(i)], b[index(i + k)]);
        return value;
    };
    const auto interval_horner = [&](unsigned i) {
        B value(b[index(i)]);
        for (unsigned k = 1u; k <= horner_steps; ++k)
            value = fma(value, point_boxes[index(i)], B(b[index(i + k)]));
        return value;
    };
    // These are preflight semantic checks on actual stored operands, not
    // timing and not a substitute for the exhaustive Numeric regression.
    for (unsigned j = 0u; j < pool_size; ++j) {
        const Rational exact_a(a[j]), exact_b(b[j]);
        if (cmp(exact_a, Rational(sources[j])) != Comparison::EQUAL)
            throw std::runtime_error("exact binary64 import changed");
        check_contains(B(add(downward_mode, a[j], tiny[j]),
                         add(upward_mode, a[j], tiny[j])),
                       exact_a + Rational(tiny[j]));
        check_contains(B(sub(downward_mode, a[j], close[j]),
                         sub(upward_mode, a[j], close[j])),
                       exact_a - Rational(close[j]));
        check_contains(B(fma(downward_mode, a[j], b[j], close[j]),
                         fma(upward_mode, a[j], b[j], close[j])),
                       exact_a * exact_b + Rational(close[j]));
        check_contains(B(div(downward_mode, a[j], b[j]),
                         div(upward_mode, a[j], b[j])),
                       exact_a / exact_b);
        const B interval_product = mul(boxes[j], other[j]);
        const B interval_fused = fma(boxes[j], other[j], point_boxes[j]);
        const B interval_quotient = div(boxes[j], positive[j]);
        for (const F* u : {&boxes[j].lower_raw(), &boxes[j].upper_raw()}) {
            for (const F* v : {&other[j].lower_raw(), &other[j].upper_raw()}) {
                const Rational product = Rational(*u) * Rational(*v);
                check_contains(interval_product, product);
                check_contains(interval_fused, product + Rational(point_boxes[j].lower_raw()));
                check_contains(interval_fused, product + Rational(point_boxes[j].upper_raw()));
            }
            check_contains(interval_quotient, Rational(*u) / Rational(positive[j].lower_raw()));
            check_contains(interval_quotient, Rational(*u) / Rational(positive[j].upper_raw()));
        }
        const B result = interval_horner(j);
        const F* center_point = &points[j];
        for (const F* point : {&point_boxes[j].lower_raw(), center_point,
                              &point_boxes[j].upper_raw()}) {
            Rational reference(b[j]);
            for (unsigned k = 1u; k <= horner_steps; ++k)
                reference = reference * Rational(*point) + Rational(b[index(j + k)]);
            check_contains(result, reference);
        }
    }

    std::vector<AriadneBenchmark::AbsoluteDatum> rows;
    const auto measure = [&](const char* name, auto&& operation) {
        if (filter.empty() || filter == name)
            AriadneBenchmark::record_absolute(rows, runner, name, bits,
                                              selection.iterations, selection.samples, operation);
    };
    measure("construct_binary64", [&](unsigned i) { return F(sources[index(i)], nearest_mode, pr); });
    measure("construct_integer", [&](unsigned i) { return F(static_cast<int>(index(i)) - 16, pr); });
    measure("copy", [&](unsigned i) { return F(b[index(i)]); });
    F destination(pr);
    measure("copy_assign", [&](unsigned i) {
        destination = b[index(i)];
        Bench::keep_alive(destination);
        return &destination;
    });
    measure("compare_zero", [&](unsigned i) { return cmp(a[index(i)], zero_value); });
    measure("compare_integer_zero", [&](unsigned i) { return a[index(i)] >= 0; });
    measure("compare_close", [&](unsigned i) { return cmp(a[index(i)], close[index(i)]); });
    measure("add_down", [&](unsigned i) { return add(downward_mode, a[index(i)], b[index(i)]); });
    measure("add_up", [&](unsigned i) { return add(upward_mode, a[index(i)], b[index(i)]); });
    measure("add_gap_up", [&](unsigned i) { return add(upward_mode, a[index(i)], tiny[index(i)]); });
    measure("sub_cancel_down", [&](unsigned i) { return sub(downward_mode, a[index(i)], close[index(i)]); });
    measure("mul_down", [&](unsigned i) { return mul(downward_mode, a[index(i)], b[index(i)]); });
    measure("mul_up", [&](unsigned i) { return mul(upward_mode, a[index(i)], b[index(i)]); });
    measure("div_down", [&](unsigned i) { return div(downward_mode, a[index(i)], b[index(i)]); });
    measure("div_up", [&](unsigned i) { return div(upward_mode, a[index(i)], b[index(i)]); });
    measure("fma_near", [&](unsigned i) { return fma(nearest_mode, a[index(i)], b[index(i)], close[index(i)]); });
    measure("fma_up", [&](unsigned i) { return fma(upward_mode, a[index(i)], b[index(i)], close[index(i)]); });
    measure("point_bounds_mul", [&](unsigned i) { return mul(a[index(i)], b[index(i)]); });
    measure("point_bounds_div", [&](unsigned i) { return div(a[index(i)], b[index(i)]); });
    measure("bounds_add", [&](unsigned i) { return add(boxes[index(i)], other[index(i)]); });
    measure("bounds_mul", [&](unsigned i) { return mul(boxes[index(i)], other[index(i)]); });
    measure("bounds_div", [&](unsigned i) { return div(boxes[index(i)], positive[index(i)]); });
    measure("bounds_fma", [&](unsigned i) { return fma(boxes[index(i)], other[index(i)], point_boxes[index(i)]); });
    measure("horner_scalar_8", scalar_horner);
    measure("horner_bounds_8", interval_horner);
    if (rows.empty())
        throw std::invalid_argument("unknown operation filter");
    if (selection.summary_only) {
        double total = 0.0;
        for (const auto& row : rows)
            total += row.statistics.median;
        std::cout << backend << ',' << bits << ",sum_of_medians," << sizeof(F) << ','
                  << sizeof(B) << ',' << selection.iterations << ',' << selection.samples
                  << ',' << runner.warmups() << ',' << total << ",,,\n";
    } else {
        for (const auto& row : rows) {
            const auto& stats = row.statistics;
            std::cout << backend << ',' << bits << ',' << row.operation << ',' << sizeof(F) << ','
                      << sizeof(B) << ',' << selection.iterations << ',' << stats.count
                      << ',' << runner.warmups() << ',' << stats.median << ',' << stats.mad
                      << ',' << stats.minimum << ',' << stats.maximum << '\n';
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {53u, 64u, 65u, 128u, 256u, 257u, 512u};
        std::string backend = "both";
        std::string filter;
        auto parsers = AriadneBenchmark::absolute_parsers(selection);
        parsers.append(make_valued_argument_parser(
            "", "backend", "dp, mp or both (DP always uses 53 bits)",
            [&backend](const String& input) -> VoidFunction {
                const std::string value(input);
                if (value != "dp" && value != "mp" && value != "both")
                    throw std::invalid_argument("unknown backend");
                return [&backend, value] { backend = value; };
            }));
        parsers.append(make_valued_argument_parser(
            "", "operation", "Measure only the named workload",
            [&filter](const String& input) -> VoidFunction {
                const std::string value(input);
                return [&filter, value] { filter = value; };
            }));
        Bench::CommandLine cli;
        cli.add(CommandLineContribution("numeric-floatmp-integration-workload",
                                        parsers));
        if (!cli.acquire(argc, argv))
            return 0;
        for (unsigned bits : selection.bits) {
            if (bits < 53u)
                throw std::invalid_argument("this workload requires at least 53 bits");
        }
        const Bench::Runner runner(cli, (backend == "mp" ? 0u : 1u) +
                                           (backend == "dp" ? 0u : selection.bits.size()));
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "backend,bits,operation,sizeof_float,sizeof_bounds,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        if (backend != "mp")
            run_workloads<FloatDP>("dp", 53u, selection, runner, filter);
        if (backend != "dp") {
            for (unsigned bits : selection.bits)
                run_workloads<FloatMP>("mp", bits, selection, runner, filter);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_integration_workload: " << error.what() << '\n';
        return 1;
    }
}
