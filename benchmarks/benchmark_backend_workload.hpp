/***************************************************************************
 *            benchmarks/benchmark_backend_workload.hpp
 *
 *  Copyright  2026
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

/** @file benchmarks/benchmark_backend_workload.hpp
 *  @brief Shared benchmark workloads for single- and multiple-precision numeric backends.
 */

#ifndef ARIADNE_NUMERIC_BENCHMARK_BACKEND_WORKLOAD_HPP
#define ARIADNE_NUMERIC_BENCHMARK_BACKEND_WORKLOAD_HPP

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "numeric/floatdp.hpp"
#include "numeric/rational.hpp"

#include "ariadne-benchmarking.hpp"

namespace AriadneBenchmark {
using namespace Ariadne;

inline constexpr unsigned backend_operation_count = 62u;

// Keep both comparison executables on the same operation battery
// and identical, deterministic 32-element exact-rational input pool.
// Changing the workload here deliberately changes all backend benchmarks.
/** @brief Keep the referenced object alive for the lifetime of the dependent Python object. */
template<class T>
inline void keep_alive(const T& value) {
    Ariadne::Benchmarking::keep_alive(value);
}

/** @brief Measure one operation under the selected benchmark configuration. */
template<class Operation>
Ariadne::Benchmarking::Statistics measure_operation(
    const Ariadne::Benchmarking::Runner& runner,
    const char* name, Operation&& operation,
    unsigned iterations, unsigned samples) {
    // Preserve the original loop and its 32-entry deterministic operand pool.
    // The runner now owns warm-ups, timing boundaries, and normalized samples.
    auto values = runner.run(name, samples, [] {}, [&] {
            for (unsigned i=0u; i<iterations; ++i) {
                auto result = operation(i);
                Ariadne::Benchmarking::keep_alive(result);
            } }, [] {}, static_cast<double>(iterations));
    return Ariadne::Benchmarking::summarize(values);
}

/** @brief Recorded timing data for one benchmark workload. */
struct BenchmarkDatum {
    std::string backend;
    std::string operation;
    unsigned bits;
    double nanoseconds;
    Ariadne::Benchmarking::Statistics statistics;
};

// The same deterministic input construction and operation callables are
// used by the standalone FloatMP and paired FloatDP/FloatMP drivers.
// The benchmark clock is owned by Runner, not by this workload header.
/** @brief Collection of reusable arithmetic backend instances. */
template<class Float>
struct BackendPool {
    using Precision = typename Float::PrecisionType;
    static constexpr unsigned pool_size = 32u;

    /** @brief Return the precision selected at the supplied workload index. */
    static Precision precision_at(unsigned bits) {
        if constexpr (std::is_same_v<Precision, DoublePrecision>) {
            if (bits != 53u) {
                throw std::invalid_argument("FloatDP is fixed to 53 bits");
            }
            return Precision{};
        } else {
            // Construct precisely the requested bit count: the comparison
            // CLI accepts every integer precision >=2, not a fixed preset list.
            return Precision(bits);
        }
    }

    Precision precision;
    std::vector<Rational> exact_a, exact_b;
    std::vector<Float> a, b;

    /** @brief Construct a \c BackendPool from bits. */
    explicit BackendPool(unsigned bits) : precision(precision_at(bits)) {
        exact_a.reserve(pool_size);
        exact_b.reserve(pool_size);
        a.reserve(pool_size);
        b.reserve(pool_size);
        const Integer base = pow(Integer(2), Nat(bits));
        // emplace_back perfectly forwards arguments as references.
        // Passing FloatDP::ROUND_TO_NEAREST directly would ODR-use its
        // static const integral member (no separate linked definition).
        // Pass a locally materialized mode value instead.
        const typename Float::RoundingModeType nearest_mode =
            Float::ROUND_TO_NEAREST;
        for (unsigned i = 0; i < pool_size; ++i) {
            exact_a.emplace_back(base + Integer(13u + 2u * i),
                                 2 * base + Integer(17u + 3u * i));
            exact_b.emplace_back(base + Integer(31u + 5u * i),
                                 3 * base + Integer(19u + 7u * i));
            a.emplace_back(exact_a.back(), nearest_mode, precision);
            b.emplace_back(exact_b.back(), nearest_mode, precision);
        }
    }
};

/** @brief Shared exp/log control operations, with a positive log input pool. */
template<class Float, class Visit>
void for_each_exp_log_operation(const std::vector<Float>& a,
                                const std::vector<Float>& positive, Visit&& report) {
    auto index = [](unsigned i) { return i % BackendPool<Float>::pool_size; };
    report("exp_nearest", [&](unsigned i) {
        return exp(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("exp_down", [&](unsigned i) {
        return exp(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("exp_up", [&](unsigned i) {
        return exp(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("log_nearest", [&](unsigned i) {
        return log(Float::ROUND_TO_NEAREST, positive[index(i)]);
    });
    report("log_down", [&](unsigned i) {
        return log(Float::ROUND_DOWNWARD, positive[index(i)]);
    });
    report("log_up", [&](unsigned i) {
        return log(Float::ROUND_UPWARD, positive[index(i)]);
    });
}

/** @brief Shared activation operations, one scalar per rounding mode. */
template<class Float, class Visit>
void for_each_activation_operation(const std::vector<Float>& a, Visit&& report) {
    auto index = [](unsigned i) { return i % BackendPool<Float>::pool_size; };
    // Like tanh, each activation is one scalar operation per rounding mode.
    // Any sign-specific numerical algorithm belongs inside the implementation.
    report("sigmoid_nearest", [&](unsigned i) {
        return sigmoid(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("sigmoid_down", [&](unsigned i) {
        return sigmoid(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("sigmoid_up", [&](unsigned i) {
        return sigmoid(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("softplus_nearest", [&](unsigned i) {
        return softplus(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("softplus_down", [&](unsigned i) {
        return softplus(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("softplus_up", [&](unsigned i) {
        return softplus(Float::ROUND_UPWARD, a[index(i)]);
    });
}

/** @brief Diagnostic activation battery using identical exact dyadic inputs in DP and MP53.
 *  @details Negative and positive groups are kept separate to expose the
 *  cost of general certification, including the moderate scaled differences
 *  used by smooth monitoring. Zero and moderate saturation/tail arguments
 *  are included. Log uses 1+abs(x), so the controls always have valid inputs.
 *  The historical near-half battery is unchanged and remains the default.
 */
template<class Float, class Visit>
void for_each_general_activation_operation(unsigned bits, Visit&& report) {
    constexpr int numerators[] = {
        0, 1, 2, 3, 5, 7, 9, 11,
        13, 15, 17, 19, 21, 23, 25, 27,
        29, 31, 33, 37, 43, 49, 57, 65,
        79, 97, 127, 159, 191, 255, 640, 1024
    };
    static_assert(sizeof(numerators) / sizeof(numerators[0]) == BackendPool<Float>::pool_size);
    const auto precision = BackendPool<Float>::precision_at(bits);
    const typename Float::RoundingModeType nearest_mode = Float::ROUND_TO_NEAREST;
    std::vector<Float> positive;
    positive.reserve(BackendPool<Float>::pool_size);
    for (int numerator: numerators) {
        positive.emplace_back(Rational(Integer(16 + numerator), Integer(16)), nearest_mode, precision);
    }
    for (int sign: {-1, 1}) {
        std::vector<Float> a;
        a.reserve(BackendPool<Float>::pool_size);
        for (int numerator: numerators) {
            a.emplace_back(Rational(Integer(sign * numerator), Integer(16)), nearest_mode, precision);
        }
        const std::string prefix = sign < 0 ? "negative_" : "positive_";
        auto named_report = [&](const char* name, auto&& operation) {
            const std::string qualified = prefix + name;
            report(qualified.c_str(), operation);
        };
        for_each_exp_log_operation<Float>(a, positive, named_report);
        for_each_activation_operation<Float>(a, named_report);
    }
}

/** @brief Invoke the callback for every configured arithmetic backend operation. */
template<class Float, class Visit>
void for_each_backend_operation(const BackendPool<Float>& pool, Visit&& report) {
    constexpr unsigned pool_size = BackendPool<Float>::pool_size;
    const auto& precision = pool.precision;
    const auto& exact_a = pool.exact_a;
    const auto& a = pool.a;
    const auto& b = pool.b;
    auto index = [](unsigned i) { return i % pool_size; };
    report("construct_rational", [&](unsigned i) {
        return Float(exact_a[index(i)], Float::ROUND_TO_NEAREST, precision);
    });
    report("copy", [&](unsigned i) {
        return Float(a[index(i)]);
    });
    report("compare", [&](unsigned i) {
        return cmp(a[index(i)], b[index(i)]);
    });
    report("add_nearest", [&](unsigned i) {
        return add(Float::ROUND_TO_NEAREST, a[index(i)], b[index(i)]);
    });
    report("add_down", [&](unsigned i) {
        return add(Float::ROUND_DOWNWARD, a[index(i)], b[index(i)]);
    });
    report("add_up", [&](unsigned i) {
        return add(Float::ROUND_UPWARD, a[index(i)], b[index(i)]);
    });
    report("sub_nearest", [&](unsigned i) {
        return sub(Float::ROUND_TO_NEAREST, a[index(i)], b[index(i)]);
    });
    report("sub_down", [&](unsigned i) {
        return sub(Float::ROUND_DOWNWARD, a[index(i)], b[index(i)]);
    });
    report("sub_up", [&](unsigned i) {
        return sub(Float::ROUND_UPWARD, a[index(i)], b[index(i)]);
    });
    report("mul_nearest", [&](unsigned i) {
        return mul(Float::ROUND_TO_NEAREST, a[index(i)], b[index(i)]);
    });
    report("mul_down", [&](unsigned i) {
        return mul(Float::ROUND_DOWNWARD, a[index(i)], b[index(i)]);
    });
    report("mul_up", [&](unsigned i) {
        return mul(Float::ROUND_UPWARD, a[index(i)], b[index(i)]);
    });
    report("div_nearest", [&](unsigned i) {
        return div(Float::ROUND_TO_NEAREST, a[index(i)], b[index(i)]);
    });
    report("div_down", [&](unsigned i) {
        return div(Float::ROUND_DOWNWARD, a[index(i)], b[index(i)]);
    });
    report("div_up", [&](unsigned i) {
        return div(Float::ROUND_UPWARD, a[index(i)], b[index(i)]);
    });
    report("fma_nearest", [&](unsigned i) {
        return fma(Float::ROUND_TO_NEAREST, a[index(i)], b[index(i)], a[index(i)]);
    });
    report("fma_down", [&](unsigned i) {
        return fma(Float::ROUND_DOWNWARD, a[index(i)], b[index(i)], a[index(i)]);
    });
    report("fma_up", [&](unsigned i) {
        return fma(Float::ROUND_UPWARD, a[index(i)], b[index(i)], a[index(i)]);
    });
    // Operations shared by both concrete backends are timed identically.
    report("sqrt_nearest", [&](unsigned i) {
        return sqrt(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("sqrt_down", [&](unsigned i) {
        return sqrt(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("sqrt_up", [&](unsigned i) {
        return sqrt(Float::ROUND_UPWARD, a[index(i)]);
    });
    for_each_exp_log_operation<Float>(a, a, report);
    report("sin_nearest", [&](unsigned i) {
        return sin(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("sin_down", [&](unsigned i) {
        return sin(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("sin_up", [&](unsigned i) {
        return sin(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("cos_nearest", [&](unsigned i) {
        return cos(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("cos_down", [&](unsigned i) {
        return cos(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("cos_up", [&](unsigned i) {
        return cos(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("tan_nearest", [&](unsigned i) {
        return tan(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("tan_down", [&](unsigned i) {
        return tan(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("tan_up", [&](unsigned i) {
        return tan(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("tanh_nearest", [&](unsigned i) {
        return tanh(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("tanh_down", [&](unsigned i) {
        return tanh(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("tanh_up", [&](unsigned i) {
        return tanh(Float::ROUND_UPWARD, a[index(i)]);
    });
    for_each_activation_operation<Float>(a, report);
    report("atan_nearest", [&](unsigned i) {
        return atan(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("atan_down", [&](unsigned i) {
        return atan(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("atan_up", [&](unsigned i) {
        return atan(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("asin_nearest", [&](unsigned i) {
        return asin(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("asin_down", [&](unsigned i) {
        return asin(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("asin_up", [&](unsigned i) {
        return asin(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("acos_nearest", [&](unsigned i) {
        return acos(Float::ROUND_TO_NEAREST, a[index(i)]);
    });
    report("acos_down", [&](unsigned i) {
        return acos(Float::ROUND_DOWNWARD, a[index(i)]);
    });
    report("acos_up", [&](unsigned i) {
        return acos(Float::ROUND_UPWARD, a[index(i)]);
    });
    report("pi_nearest", [&](unsigned) {
        return Float::pi(Float::ROUND_TO_NEAREST, precision);
    });
    report("pi_down", [&](unsigned) {
        return Float::pi(Float::ROUND_DOWNWARD, precision);
    });
    report("pi_up", [&](unsigned) {
        return Float::pi(Float::ROUND_UPWARD, precision);
    });
    report("pow7_nearest", [&](unsigned i) {
        return pow(Float::ROUND_TO_NEAREST, a[index(i)], Nat(7u));
    });
    report("pow7_down", [&](unsigned i) {
        return pow(Float::ROUND_DOWNWARD, a[index(i)], Nat(7u));
    });
    report("pow7_up", [&](unsigned i) {
        return pow(Float::ROUND_UPWARD, a[index(i)], Nat(7u));
    });
    report("to_double", [&](unsigned i) {
        return a[index(i)].get_d();
    });
    report("to_rational", [&](unsigned i) {
        return static_cast<Rational>(a[index(i)]);
    });
}

/** @brief Run the selected arithmetic backend workload. */
template<class Float>
void run_backend(const char* backend, unsigned bits, unsigned iterations,
                 unsigned samples, const Ariadne::Benchmarking::Runner& runner,
                 std::vector<BenchmarkDatum>& data) {
    const BackendPool<Float> pool(bits);
    auto report = [&](const char* name, auto&& operation) {
        auto stats = measure_operation(runner, name, operation, iterations, samples);
        data.push_back({backend, name, bits, stats.median, stats});
    };
    for_each_backend_operation(pool, report);
}

} // namespace AriadneBenchmark
#endif // ARIADNE_NUMERIC_BENCHMARK_BACKEND_WORKLOAD_HPP
