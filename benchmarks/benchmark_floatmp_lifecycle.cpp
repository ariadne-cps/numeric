/***************************************************************************
 *            benchmark_floatmp_lifecycle.cpp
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

/** @file benchmark_floatmp_lifecycle.cpp
 *  @brief Copy/assignment timings separated by source and destination storage.
 */

#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "benchmark_absolute_workload.hpp"
#include "numeric/big_unsigned.hpp"
#include "numeric/float_ball.hpp"
#include "numeric/float_bounds.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/rounded_float.hpp"

using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

namespace {

constexpr unsigned pool_size = 16u;

template<class Operation>
void record(const AriadneBenchmark::AbsoluteSelection& selection,
            const Bench::Runner& runner, unsigned bits, const char* type,
            const char* operation, const char* input_class, Operation evaluate) {
    std::vector<AriadneBenchmark::AbsoluteDatum> rows;
    AriadneBenchmark::record_absolute(rows, runner, operation, bits,
                                      selection.iterations, selection.samples, evaluate);
    const auto& stats = rows.front().statistics;
    std::cout << bits << ',' << type << ',' << operation << ',' << input_class << ','
              << selection.iterations << ',' << stats.count << ',' << runner.warmups()
              << ',' << stats.median << ',' << stats.mad << ','
              << stats.minimum << ',' << stats.maximum << '\n';
}

template<class T>
void measure_values(const AriadneBenchmark::AbsoluteSelection& selection,
                    const Bench::Runner& runner, unsigned bits, const char* type,
                    const std::vector<T>& finite, const std::vector<T>& alternate,
                    const T& small, const T& large, const T& zero_value) {
    const auto measure = [&](const char* op, const char* label, auto evaluate) {
        record(selection, runner, bits, type, op, label, evaluate);
    };
    measure("copy_construct", "finite", [&](unsigned i) { return T(finite[i % pool_size]); });
    T destination(finite.front());
    measure("copy_assign", "same_width", [&](unsigned i) {
        destination = finite[i % pool_size];
        Bench::keep_alive(destination);
        return &destination;
    });
    // Both alternating transitions are timed; do not time the creation
    // of source values or a reset of the destination per iteration.
    measure("copy_assign", "alternate_zero", [&](unsigned i) {
        destination = (i & 1u) != 0u ? finite[(i / 2u) % pool_size] : zero_value;
        Bench::keep_alive(destination);
        return &destination;
    });
    destination = large;
    measure("copy_assign", "alternate_small", [&](unsigned i) {
        destination = (i & 1u) != 0u ? finite[(i / 2u) % pool_size] : small;
        Bench::keep_alive(destination);
        return &destination;
    });
    destination = small;
    measure("copy_assign", "alternate_large", [&](unsigned i) {
        destination = (i & 1u) != 0u ? finite[(i / 2u) % pool_size] : large;
        Bench::keep_alive(destination);
        return &destination;
    });
    measure("copy_assign", "alternate_pattern", [&](unsigned i) {
        destination = (i & 1u) != 0u ? finite[(i / 2u) % pool_size]
                                     : alternate[(i / 2u) % pool_size];
        Bench::keep_alive(destination);
        return &destination;
    });
    measure("self_assign", "finite", [&](unsigned) {
        const T* alias = &destination;
        destination = *alias;
        Bench::keep_alive(destination);
        return &destination;
    });
    // Unchanged swap control; a swap pair is explicitly
    // reported as one measured iteration.
    T peer(alternate.front());
    measure("swap_pair", "finite", [&](unsigned) {
        destination.swap(peer);
        destination.swap(peer);
        Bench::keep_alive(destination);
        Bench::keep_alive(peer);
        return &destination;
    });
}

void measure_width(unsigned bits, const AriadneBenchmark::AbsoluteSelection& selection,
                   const Bench::Runner& runner) {
    const MultiplePrecision pr(bits);
    std::vector<FloatMP> mp_values, mp_alternate;
    std::vector<BigUnsigned> big_values, big_alternate;
    for (unsigned i = 0u; i < pool_size; ++i) {
        // Both dense and sparse normalized significands, varied signs.
        auto dense = FloatMP::max(pr);
        // Use bounded finite exponents for later arithmetic controls.
        dense = FloatMP(Integer::from_magnitude(dense.significand(), (i & 1u) != 0u), pr);
        const auto sparse = FloatMP(i + 1u, pr);
        mp_values.push_back((i & 1u) != 0u ? -sparse : sparse);
        mp_alternate.push_back(dense);
        big_values.push_back(mp_values.back().significand());
        big_alternate.push_back(dense.significand());
    }
    const FloatMP mp_small(7, MultiplePrecision(53u));
    const FloatMP mp_large(3, MultiplePrecision(1024u));
    const FloatMP mp_zero(0, pr);
    measure_values(selection, runner, bits, "floatmp", mp_values, mp_alternate,
                   mp_small, mp_large, mp_zero);
    measure_values(selection, runner, bits, "big_unsigned", big_values, big_alternate,
                   mp_small.significand(), mp_large.significand(), BigUnsigned{});

    // Swap and FloatMP move assignment are paired exchanges: each
    // iteration restores the initial two owned values without allocating
    // or recreating a source in the timed loop.
    const auto measure_exchange = [&](const char* label, const FloatMP& left,
                                      const FloatMP& right) {
        FloatMP a(left);
        FloatMP b(right);
        record(selection, runner, bits, "floatmp", "swap_pair", label, [&](unsigned) {
            a.swap(b);
            Bench::keep_alive(a);
            Bench::keep_alive(b);
            a.swap(b);
            Bench::keep_alive(a);
            Bench::keep_alive(b);
            return &a;
        });
        record(selection, runner, bits, "floatmp", "move_assign_pair", label, [&](unsigned) {
            a = std::move(b);
            Bench::keep_alive(a);
            Bench::keep_alive(b);
            b = std::move(a);
            Bench::keep_alive(a);
            Bench::keep_alive(b);
            return &a;
        });
        // Move construction followed by move assignment restores a.
        // Include the lifetime of the moved-from temporary.
        record(selection, runner, bits, "floatmp", "move_roundtrip", label, [&](unsigned) {
            FloatMP temporary(std::move(a));
            Bench::keep_alive(temporary);
            a = std::move(temporary);
            Bench::keep_alive(a);
            return &a;
        });
    };
    measure_exchange("same_width", mp_values.front(), mp_alternate.front());
    measure_exchange("zero", mp_values.front(), mp_zero);
    measure_exchange("small", mp_values.front(), mp_small);
    measure_exchange("large", mp_values.front(), mp_large);
    measure_exchange("infinity", mp_values.front(), FloatMP::inf(pr));
    // Keep the existing member-swap timing; separately measure the
    // generic ADL idiom (std::swap fallback on the baseline revision).
    BigUnsigned first(big_values.front()), second(big_alternate.front());
    record(selection, runner, bits, "big_unsigned", "adl_swap_pair", "same_width", [&](unsigned) {
        using std::swap;
        swap(first, second);
        Bench::keep_alive(first);
        Bench::keep_alive(second);
        swap(first, second);
        Bench::keep_alive(first);
        Bench::keep_alive(second);
        return &first;
    });

    FloatMP destination(pr);
    const FloatMP negative_zero = -mp_zero;
    const FloatMP positive_inf = FloatMP::inf(pr);
    const FloatMP nan_value = FloatMP::nan(pr);
    for (const auto& special: {negative_zero, positive_inf, nan_value}) {
        const char* label = special.is_nan() ? "alternate_nan" : special.is_inf() ? "alternate_infinity"
                                                                                  : "alternate_negative_zero";
        record(selection, runner, bits, "floatmp", "copy_assign", label, [&](unsigned i) {
            destination = (i & 1u) != 0u ? mp_values[(i / 2u) % pool_size] : special;
            Bench::keep_alive(destination);
            return &destination;
        });
    }
    record(selection, runner, bits, "floatmp", "construct_same_precision", "finite",
           [&](unsigned i) { return FloatMP(mp_values[i % pool_size], pr); });
    record(selection, runner, bits, "floatmp", "construct_same_precision", "dense",
           [&](unsigned i) { return FloatMP(mp_alternate[i % pool_size], pr); });
    for (const auto& special: {mp_zero, negative_zero, positive_inf, -positive_inf, nan_value}) {
        const char* label = special.is_nan() ? "not_a_number" : special.is_inf() ? (special.negative() ? "negative_infinity" : "positive_infinity")
                                                                                 : (special.negative() ? "negative_zero" : "positive_zero");
        record(selection, runner, bits, "floatmp", "construct_same_precision", label,
               [&](unsigned) { return FloatMP(special, pr); });
    }
    // Same-width conversions in each explicitly supplied rounding mode.
    // Also cover both directions of precision changes at the limb and
    // inline/heap boundaries, without timing construction of operands.
    const std::array<FloatMP::RoundingModeType, 4u> modes{
        FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
        FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    const std::array<const char*, 4u> mode_names{"nearest", "down", "up", "zero"};
    const MultiplePrecision smaller(bits > 2u ? bits - 1u : bits);
    const MultiplePrecision larger(bits + 1u);
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        const std::string same_label = std::string("dense_") + mode_names[m];
        record(selection, runner, bits, "floatmp", "construct_same_precision", same_label.c_str(),
               [&](unsigned i) { return FloatMP(mp_alternate[i % pool_size], mode, pr); });
        if (bits > 2u)
            record(selection, runner, bits, "floatmp", "construct_narrow", mode_names[m],
                   [&](unsigned i) { return FloatMP(mp_alternate[i % pool_size], mode, smaller); });
        record(selection, runner, bits, "floatmp", "construct_widen", mode_names[m],
               [&](unsigned i) { return FloatMP(mp_alternate[i % pool_size], mode, larger); });
    }
    // Borrowed exact integer inputs at fixed distances from the
    // target precision. Include an exact copy, widening, a word
    // boundary, sticky bits in a much wider source and rounding carry.
    const BigUnsigned import_unit(1u);
    const auto import_first = shift_left(import_unit, bits - 1u);
    const auto import_last = sub(shift_left(import_unit, bits), import_unit);
    const auto import_half = shift_left(import_unit, 63u);
    const auto import_far_half = shift_left(import_unit, 256u);
    const std::array<std::pair<const char*, BigUnsigned>, 7u> import_magnitudes{
        {{"same_width", import_first},
         {"widen", import_unit},
         {"discard_exact", shift_left(import_first, 64u)},
         {"tie_even", add(shift_left(import_first, 64u), import_half)},
         {"tie_odd_carry", add(shift_left(import_last, 64u), import_half)},
         {"far_sticky", add(add(shift_left(import_first, 257u), import_far_half), import_unit)},
         {"far_below_half", add(shift_left(import_first, 257u), import_unit)}}
    };
    for (const auto& [label, magnitude]: import_magnitudes) {
        const std::array<Integer, 2u> inputs{
            Integer::from_magnitude(magnitude, false),
            Integer::from_magnitude(magnitude, true)};
        for (std::size_t m = 0u; m < modes.size(); ++m) {
            const auto name = std::string(label) + "_" + mode_names[m];
            const auto mode = modes[m];
            record(selection, runner, bits, "floatmp", "borrowed_integer_import", name.c_str(),
                   [&](unsigned i) { return FloatMP(inputs[i & 1u], mode, pr); });
        }
    }
    // Preconstructed wrapper operands isolate wrapper copying from input
    // conversion. The raw controls perform the identical numerical work.
    using R = Rounded<FloatMP>;
    std::vector<R> rounded_sparse, rounded_dense;
    for (unsigned i = 0u; i < pool_size; ++i) {
        rounded_sparse.emplace_back(mp_values[i]);
        rounded_dense.emplace_back(mp_alternate[i]);
    }
    const auto saved_mode = R::get_rounding_mode();
    record(selection, runner, bits, "rounded", "construct", "dense_lvalue",
           [&](unsigned i) { return R(mp_alternate[i % pool_size]); });
    record(selection, runner, bits, "rounded", "construct", "dense_temporary",
           [&](unsigned i) { return R(FloatMP(mp_alternate[i % pool_size])); });
    record(selection, runner, bits, "rounded", "construct", "same_precision",
           [&](unsigned i) { return R(rounded_dense[i % pool_size], pr); });
    record(selection, runner, bits, "rounded", "compare", "dense_sparse",
           [&](unsigned i) { return decide(rounded_dense[i % pool_size] < rounded_sparse[i % pool_size]); });
    record(selection, runner, bits, "floatmp", "compare_control", "dense_sparse",
           [&](unsigned i) { return mp_alternate[i % pool_size] < mp_values[i % pool_size]; });
    const auto measure_rounded_pair = [&](const char* label, const std::vector<FloatMP>& lhs,
                                          const std::vector<FloatMP>& rhs, const std::vector<R>& a,
                                          const std::vector<R>& b) {
        for (std::size_t m = 0u; m < modes.size(); ++m) {
            const auto mode = modes[m];
            R::set_rounding_mode(mode);
            const std::string input = std::string(label) + "_" + mode_names[m];
            record(selection, runner, bits, "rounded", "add", input.c_str(),
                   [&](unsigned i) { return a[i % pool_size] + b[(i + 1u) % pool_size]; });
            record(selection, runner, bits, "floatmp", "add_control", input.c_str(),
                   [&](unsigned i) { return add(mode, lhs[i % pool_size], rhs[(i + 1u) % pool_size]); });
            record(selection, runner, bits, "rounded", "mul", input.c_str(),
                   [&](unsigned i) { return mul(a[i % pool_size], b[(i + 1u) % pool_size]); });
            record(selection, runner, bits, "floatmp", "mul_control", input.c_str(),
                   [&](unsigned i) { return mul(mode, lhs[i % pool_size], rhs[(i + 1u) % pool_size]); });
            record(selection, runner, bits, "rounded", "fma", input.c_str(),
                   [&](unsigned i) { return fma(a[i % pool_size], b[(i + 1u) % pool_size], a[(i + 2u) % pool_size]); });
            record(selection, runner, bits, "floatmp", "fma_control", input.c_str(),
                   [&](unsigned i) { return fma(mode, lhs[i % pool_size], rhs[(i + 1u) % pool_size], lhs[(i + 2u) % pool_size]); });
        }
    };
    measure_rounded_pair("sparse", mp_values, mp_values, rounded_sparse, rounded_sparse);
    measure_rounded_pair("dense", mp_alternate, mp_alternate, rounded_dense, rounded_dense);
    const std::vector<FloatMP> special_values{mp_zero, negative_zero, positive_inf, -positive_inf,
                                              nan_value, mp_values[0], mp_values[1], mp_values[2],
                                              mp_zero, negative_zero, positive_inf, -positive_inf,
                                              nan_value, mp_values[3], mp_values[4], mp_values[5]};
    std::vector<R> rounded_special;
    for (const auto& value: special_values)
        rounded_special.emplace_back(value);
    measure_rounded_pair("special", mp_values, special_values, rounded_sparse, rounded_special);
    R::set_rounding_mode(saved_mode);

    // Exact exponent-gap classes. Use preconstructed normalized inputs;
    // add and sub exercise both same-sign carry and opposite-sign borrow.
    // Preserve all existing lifecycle/interval controls.
    std::vector<FloatMP> gap_high, gap_low;
    const FloatMP leading = shft(FloatMP(1, pr), static_cast<Int>(bits - 1u));
    for (unsigned i = 0u; i < pool_size; ++i) {
        const FloatMP magnitude = (i & 2u) == 0u ? abs(mp_alternate[i]) : leading;
        gap_high.emplace_back((i & 1u) == 0u ? magnitude : -magnitude);
        gap_low.emplace_back((i & 1u) == 0u ? leading : -leading);
    }
    for (unsigned gap: {0u, 1u, 63u, 64u, 128u, 129u, 160u, 1024u}) {
        std::vector<FloatMP> shifted;
        for (const auto& value: gap_low)
            shifted.emplace_back(shft(value, -static_cast<Int>(gap)));
        for (std::size_t m = 0u; m < modes.size(); ++m) {
            const auto mode = modes[m];
            const std::string label = "gap_" + std::to_string(gap) + "_" + mode_names[m];
            record(selection, runner, bits, "floatmp", "add_window", label.c_str(),
                   [&](unsigned i) { return add(mode, gap_high[i % pool_size], shifted[i % pool_size]); });
            record(selection, runner, bits, "floatmp", "sub_window", label.c_str(),
                   [&](unsigned i) { return sub(mode, gap_high[i % pool_size], shifted[i % pool_size]); });
        }
    }

    // Fused short products with exact gap in either scale direction.
    // Distinguish cancellation/opposite signs from same-sign addition.
    // Inputs and exact cancellation cases are prepared outside timing.
    std::vector<FloatMP> fma_a, fma_b;
    for (unsigned i = 0u; i < pool_size; ++i) {
        fma_a.emplace_back(gap_high[i]);
        fma_b.emplace_back((i & 1u) == 0u ? leading : -leading);
    }
    for (Int gap: {Int(-1024), Int(-128), Int(-64), Int(-1), Int(0),
                   Int(1), Int(64), Int(128), Int(1024)}) {
        const FloatMP positive = shft(leading, gap);
        const FloatMP negative = -positive;
        for (std::size_t m = 0u; m < modes.size(); ++m) {
            const auto mode = modes[m];
            const std::string label = "scale_" + std::to_string(gap) + "_" + mode_names[m];
            record(selection, runner, bits, "floatmp", "fma_window", ("same_" + label).c_str(),
                   [&](unsigned i) { return fma(mode, fma_a[i % pool_size], fma_b[i % pool_size], positive); });
            record(selection, runner, bits, "floatmp", "fma_window", ("opposite_" + label).c_str(),
                   [&](unsigned i) { return fma(mode, fma_a[i % pool_size], fma_b[i % pool_size], negative); });
        }
    }
    const FloatMP cancel = -shft(leading, static_cast<Int>(bits - 1u));
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        const std::string label = std::string("cancellation_") + mode_names[m];
        record(selection, runner, bits, "floatmp", "fma_window", label.c_str(),
               [&](unsigned i) { return fma(mode, fma_a[i % pool_size], fma_b[i % pool_size], cancel); });
    }

    // Independent endpoint ownership and complete interval operations.
    // The preconstructed operands are the same in both revisions.
    using B = Bounds<FloatMP>;
    std::vector<B> positive_sparse, positive_dense, negative_dense, crossing_dense;
    for (unsigned i = 0u; i < pool_size; ++i) {
        const FloatMP magnitude = abs(mp_values[i]);
        const FloatMP dense_magnitude = abs(mp_alternate[i]);
        const FloatMP sparse_high = add(up, magnitude, magnitude);
        const FloatMP dense_high = add(up, dense_magnitude, magnitude);
        positive_sparse.emplace_back(magnitude, sparse_high);
        positive_dense.emplace_back(dense_magnitude, dense_high);
        negative_dense.emplace_back(-dense_high, -dense_magnitude);
        crossing_dense.emplace_back(-dense_high, dense_magnitude);
    }
    record(selection, runner, bits, "bounds", "construct", "dense_lvalues_control",
           [&](unsigned i) {
               const auto& x = positive_dense[i % pool_size];
               return B(x.lower_raw(), x.upper_raw());
           });
    record(selection, runner, bits, "bounds", "construct", "dense_temporaries",
           [&](unsigned i) {
               const auto& x = positive_dense[i % pool_size];
               return B(FloatMP(x.lower_raw()), FloatMP(x.upper_raw()));
           });
    record(selection, runner, bits, "bounds", "construct", "sparse_temporaries",
           [&](unsigned i) {
               const auto& x = positive_sparse[i % pool_size];
               return B(FloatMP(x.lower_raw()), FloatMP(x.upper_raw()));
           });
    record(selection, runner, bits, "bounds", "construct", "nonfinite_temporaries",
           [&](unsigned i) {
               return B(FloatMP(special_values[i % pool_size]),
                        FloatMP(special_values[(i + 1u) % pool_size]));
           });
    record(selection, runner, bits, "bounds", "construct", "aliased_rvalues",
           [&](unsigned i) {
               FloatMP endpoint(positive_dense[i % pool_size].upper_raw());
               return B(std::move(endpoint), std::move(endpoint));
           });
    // Distinguish the actual endpoint representations even at MP257+:
    // a signed zero or infinity has no active heap limbs at any precision.
    record(selection, runner, bits, "bounds", "construct", "zero_lower_finite_upper",
           [&](unsigned i) {
               return B(FloatMP(mp_zero), FloatMP(positive_dense[i % pool_size].upper_raw()));
           });
    record(selection, runner, bits, "bounds", "construct", "finite_lower_zero_upper",
           [&](unsigned i) {
               return B(FloatMP(negative_dense[i % pool_size].lower_raw()), FloatMP(negative_zero));
           });
    record(selection, runner, bits, "bounds", "construct", "signed_zero_temporaries",
           [&](unsigned) { return B(FloatMP(negative_zero), FloatMP(mp_zero)); });
    record(selection, runner, bits, "bounds", "construct", "aliased_zero_rvalues",
           [&](unsigned) {
               FloatMP endpoint(negative_zero);
               return B(std::move(endpoint), std::move(endpoint));
           });
    record(selection, runner, bits, "positive_bounds", "construct", "dense_temporaries",
           [&](unsigned i) {
               const auto& x = positive_dense[i % pool_size];
               return PositiveBounds<FloatMP>(FloatMP(x.lower_raw()), FloatMP(x.upper_raw()));
           });
    // Coupled roundings of the same exact product, not products of
    // distinct interval endpoints. Prepare all inputs outside timing.
    using V = Ball<FloatMP, FloatMP>;
    std::vector<V> ball_sparse, ball_dense;
    for (unsigned i = 0u; i < pool_size; ++i) {
        ball_sparse.emplace_back(mp_values[i]);
        ball_dense.emplace_back(mp_alternate[i]);
    }
    const auto point_products = [&](const char* label, const std::vector<FloatMP>& a,
                                    const std::vector<V>& balls) {
        record(selection, runner, bits, "point_bounds", "mul", label,
               [&](unsigned i) { return mul(a[i % pool_size], a[(i + 1u) % pool_size]); });
        record(selection, runner, bits, "point_bounds", "sqr", label,
               [&](unsigned i) { return sqr(a[i % pool_size]); });
        record(selection, runner, bits, "ball", "mul", label,
               [&](unsigned i) { return mul(balls[i % pool_size], balls[(i + 1u) % pool_size]); });
    };
    point_products("sparse", mp_values, ball_sparse);
    point_products("dense", mp_alternate, ball_dense);

    // Nonidentical denominators, including binary scalings and genuine
    // quotient/remainder rounding. Prepare inputs outside timing.
    std::vector<FloatMP> ratio_divisors;
    for (unsigned i = 0u; i < pool_size; ++i)
        ratio_divisors.emplace_back(Rational(Integer(i + 7u), Integer(i + 11u)),
                                    FloatMP::ROUND_TO_NEAREST, pr);
    const FloatMP binary_divisor(1, pr);
    // Direct scalar controls distinguish the new bounded producer,
    // power-of-two and one-limb paths, and the general fallback.
    const FloatMP small_divisor(3, MultiplePrecision(3u));
    const FloatMP wide_divisor(7, MultiplePrecision(129u));
    std::vector<FloatMP> near_dense_divisors;
    for (const auto& value: mp_alternate)
        near_dense_divisors.emplace_back(sub(near, abs(value), FloatMP(1, pr)));
    for (std::size_t m = 0u; m < modes.size(); ++m) {
        const auto mode = modes[m];
        const auto measure_division = [&](const char* name, auto&& operation) {
            const auto label = std::string(name) + "_" + mode_names[m];
            record(selection, runner, bits, "floatmp", "div_control", label.c_str(), operation);
        };
        measure_division("sparse", [&](unsigned i) {
            return div(mode, mp_values[i % pool_size], ratio_divisors[i % pool_size]);
        });
        measure_division("dense", [&](unsigned i) {
            return div(mode, mp_alternate[i % pool_size], ratio_divisors[i % pool_size]);
        });
        measure_division("near_equal", [&](unsigned i) {
            return div(mode, mp_alternate[i % pool_size], near_dense_divisors[i % pool_size]);
        });
        measure_division("exact", [&](unsigned i) {
            const auto& value = mp_alternate[i % pool_size];
            return div(mode, value, value);
        });
        measure_division("binary_scaling", [&](unsigned i) {
            return div(mode, mp_alternate[i % pool_size], binary_divisor);
        });
        measure_division("mixed_narrow", [&](unsigned i) {
            return div(mode, mp_alternate[i % pool_size], small_divisor);
        });
        measure_division("mixed_wide", [&](unsigned i) {
            return div(mode, mp_alternate[i % pool_size], wide_divisor);
        });
        const auto sparse_label = std::string("sparse_") + mode_names[m];
        const auto dense_label = std::string("dense_") + mode_names[m];
        record(selection, runner, bits, "floatmp", "rec_control", sparse_label.c_str(),
               [&](unsigned i) { return rec(mode, mp_values[i % pool_size]); });
        record(selection, runner, bits, "floatmp", "rec_control", dense_label.c_str(),
               [&](unsigned i) { return rec(mode, mp_alternate[i % pool_size]); });
    }
    // Direct shared-kernel controls. Distinguish a provably zero
    // leading estimate from a corrected zero and an exact nonzero.
    // Verify the actual normalized predicate outside the timed closure.
    // The single-limb rows are controls, not long-division cases.
    using Limb = BigUnsigned::Limb;
    enum class LeadingDigit { EstimateZero,
                              CorrectedZero,
                              Nonzero };
    const auto measure_kernel_division = [&](const char* label,
                                             const BigUnsigned& denominator,
                                             LeadingDigit leading_digit) {
        std::vector<BigUnsigned> dividends;
        for (unsigned i = 0u; i < pool_size; ++i) {
            const BigUnsigned expected_quotient =
                leading_digit == LeadingDigit::EstimateZero
                    ? BigUnsigned(Limb{0xc000000000000000ULL})
                : leading_digit == LeadingDigit::CorrectedZero
                    ? BigUnsigned(std::numeric_limits<Limb>::max())
                    : BigUnsigned(std::array<Limb, 2>{0u, 1u});
            const BigUnsigned offset(bits >= 5u ? i + 1u : 1u);
            const BigUnsigned expected_remainder =
                leading_digit == LeadingDigit::CorrectedZero
                    ? sub(denominator, offset)
                    : offset;
            dividends.push_back(add(mul(expected_quotient, denominator), expected_remainder));
            const auto actual = divrem(dividends.back(), denominator);
            if (dividends.back().size() != denominator.size() + 1u ||
                compare(actual.first, expected_quotient) != 0 ||
                compare(actual.second, expected_remainder) != 0)
                throw std::runtime_error("direct division benchmark invariant failed");
            if (denominator.size() > 1u) {
                const auto normalization = 64u * denominator.size() - denominator.bit_length();
                const auto normalized_a = shift_left(dividends.back(), normalization);
                const auto normalized_b = shift_left(denominator, normalization);
                const bool estimate_zero =
                    normalized_a.size() == dividends.back().size() &&
                    normalized_a.limb(normalized_a.size() - 1u) < normalized_b.limb(normalized_b.size() - 1u);
                if (estimate_zero != (leading_digit == LeadingDigit::EstimateZero))
                    throw std::runtime_error("direct division benchmark estimate class mismatch");
            }
        }
        std::vector<Limb> quotient_words(denominator.size() + 2u);
        std::vector<Limb> remainder_words(denominator.size());
        std::vector<Limb> scratch_words(BigUnsigned::divrem_scratch_limbs(
            quotient_words.size(), denominator.size()));
        record(selection, runner, bits, "big_unsigned", "divrem_into", label,
               [&](unsigned i) {
                   const auto& dividend_value = dividends[i % pool_size];
                   BigUnsigned::divrem_into(
                       dividend_value.limbs(), denominator.limbs(),
                       BigUnsigned::MutableLimbView(quotient_words).first(dividend_value.size()),
                       remainder_words, scratch_words);
                   return quotient_words.front() ^ remainder_words.front();
               });
    };
    const BigUnsigned sparse_denominator = add(
        shift_left(BigUnsigned(1u), bits - 1u), BigUnsigned(1u));
    const BigUnsigned dense_denominator = sub(
        shift_left(BigUnsigned(1u), bits), BigUnsigned(1u));
    // Preserve the original four operand pools, correcting their labels.
    measure_kernel_division("sparse_top_corrected_zero", sparse_denominator, LeadingDigit::CorrectedZero);
    measure_kernel_division("sparse_top_nonzero", sparse_denominator, LeadingDigit::Nonzero);
    measure_kernel_division("dense_top_corrected_zero", dense_denominator, LeadingDigit::CorrectedZero);
    measure_kernel_division("dense_top_nonzero", dense_denominator, LeadingDigit::Nonzero);
    // Set the second highest bit so that q=3*B/4 gives an (m+1)-limb
    // dividend even at widths 65, 129, etc.; keep the low bit nonzero.
    const BigUnsigned sparse_estimate_denominator = add(
        add(shift_left(BigUnsigned(1u), bits - 1u),
            shift_left(BigUnsigned(1u), bits - 2u)),
        BigUnsigned(bits > 2u ? 1u : 0u));
    measure_kernel_division("sparse_top_estimate_zero", sparse_estimate_denominator, LeadingDigit::EstimateZero);
    measure_kernel_division("dense_top_estimate_zero", dense_denominator, LeadingDigit::EstimateZero);

    const auto point_quotients = [&](const char* label, const std::vector<FloatMP>& a) {
        record(selection, runner, bits, "point_bounds", "div", label,
               [&](unsigned i) { return div(a[i % pool_size], ratio_divisors[i % pool_size]); });
        record(selection, runner, bits, "point_bounds", "rec", label,
               [&](unsigned i) { return rec(a[i % pool_size]); });
        record(selection, runner, bits, "point_ball", "div", label,
               [&](unsigned i) { return Operations<V>::_div(a[i % pool_size], ratio_divisors[i % pool_size], pr); });
    };
    point_quotients("sparse", mp_values);
    point_quotients("dense", mp_alternate);
    record(selection, runner, bits, "point_bounds", "div", "binary_scaling",
           [&](unsigned i) { return div(mp_alternate[i % pool_size], binary_divisor); });
    record(selection, runner, bits, "point_ball", "div", "binary_scaling",
           [&](unsigned i) { return Operations<V>::_div(mp_alternate[i % pool_size], binary_divisor, pr); });
    // Coupled signed sums: ordinary distinct operands and controlled
    // alignment gaps, including cancellation and signed-sticky paths.
    std::vector<V> ball_divisors;
    for (const auto& divisor: ratio_divisors)
        ball_divisors.emplace_back(divisor);
    const auto point_sums = [&](const char* label, const std::vector<FloatMP>& a,
                                const std::vector<V>& balls) {
        record(selection, runner, bits, "point_bounds", "add", label,
               [&](unsigned i) { return add(a[i % pool_size], ratio_divisors[i % pool_size]); });
        record(selection, runner, bits, "point_bounds", "sub", label,
               [&](unsigned i) { return sub(a[i % pool_size], ratio_divisors[i % pool_size]); });
        record(selection, runner, bits, "ball", "add", label,
               [&](unsigned i) { return add(balls[i % pool_size], ball_divisors[i % pool_size]); });
        record(selection, runner, bits, "ball", "sub", label,
               [&](unsigned i) { return sub(balls[i % pool_size], ball_divisors[i % pool_size]); });
    };
    point_sums("sparse", mp_values, ball_sparse);
    point_sums("dense", mp_alternate, ball_dense);
    for (unsigned gap: {0u, 1u, 64u, 1024u}) {
        std::vector<FloatMP> shifted;
        for (const auto& value: gap_low)
            shifted.emplace_back(shft(value, -static_cast<Int>(gap)));
        const auto label = "gap_" + std::to_string(gap);
        record(selection, runner, bits, "point_bounds", "add", label.c_str(),
               [&](unsigned i) { return add(gap_high[i % pool_size], shifted[i % pool_size]); });
        record(selection, runner, bits, "point_bounds", "sub", label.c_str(),
               [&](unsigned i) { return sub(gap_high[i % pool_size], shifted[i % pool_size]); });
    }
    const auto measure_bounds = [&](const char* label, const std::vector<B>& a,
                                    const std::vector<B>& b) {
        record(selection, runner, bits, "bounds", "add", label,
               [&](unsigned i) { return add(a[i % pool_size], b[(i + 1u) % pool_size]); });
        record(selection, runner, bits, "bounds", "sub", label,
               [&](unsigned i) { return sub(a[i % pool_size], b[(i + 1u) % pool_size]); });
        record(selection, runner, bits, "bounds", "mul", label,
               [&](unsigned i) { return mul(a[i % pool_size], b[(i + 1u) % pool_size]); });
        record(selection, runner, bits, "bounds", "div", label,
               [&](unsigned i) { return div(a[i % pool_size], b[(i + 1u) % pool_size]); });
        record(selection, runner, bits, "bounds", "fma", label,
               [&](unsigned i) { return fma(a[i % pool_size], b[(i + 1u) % pool_size], a[(i + 2u) % pool_size]); });
    };
    measure_bounds("positive_sparse", positive_sparse, positive_sparse);
    measure_bounds("positive_dense", positive_dense, positive_dense);
    measure_bounds("negative_dense", negative_dense, negative_dense);
    measure_bounds("opposite_signs", positive_dense, negative_dense);
    measure_bounds("crossing_positive", crossing_dense, positive_dense);
    measure_bounds("positive_crossing", positive_dense, crossing_dense);
    measure_bounds("crossing_negative", crossing_dense, negative_dense);
    measure_bounds("negative_crossing", negative_dense, crossing_dense);
    measure_bounds("negative_positive", negative_dense, positive_dense);
    measure_bounds("crossing_crossing", crossing_dense, crossing_dense);
    // Cancellation exercises the quality gain of one rounding rather
    // than two. The timed operation is unchanged on OLD and NEW.
    std::vector<B> cancellation_a, cancellation_b, cancellation_c;
    for (unsigned i = 0u; i < pool_size; ++i) {
        const auto& a = mp_alternate[i];
        const auto& b = ratio_divisors[i];
        cancellation_a.emplace_back(a);
        cancellation_b.emplace_back(b);
        cancellation_c.emplace_back(-mul(near, a, b));
    }
    record(selection, runner, bits, "bounds", "fma", "point_cancellation",
           [&](unsigned i) { return fma(cancellation_a[i % pool_size], cancellation_b[i % pool_size],
                                        cancellation_c[i % pool_size]); });
    record(selection, runner, bits, "bounds", "fma", "crossing_cancellation",
           [&](unsigned i) { return fma(crossing_dense[i % pool_size], positive_dense[i % pool_size],
                                        cancellation_c[i % pool_size]); });
    const B zero_touch(mp_zero, positive_dense.front().upper_raw());
    record(selection, runner, bits, "bounds", "fma", "zero_touch",
           [&](unsigned i) { return fma(zero_touch, negative_dense[i % pool_size], positive_sparse[i % pool_size]); });
    record(selection, runner, bits, "bounds", "sqr", "crossing",
           [&](unsigned i) { return sqr(crossing_dense[i % pool_size]); });
    record(selection, runner, bits, "bounds", "sqr", "positive",
           [&](unsigned i) { return sqr(positive_dense[i % pool_size]); });
    record(selection, runner, bits, "bounds", "sqr", "negative",
           [&](unsigned i) { return sqr(negative_dense[i % pool_size]); });
    const B whole_line(-positive_inf, positive_inf);
    const B zero_bounds(negative_zero, mp_zero);
    record(selection, runner, bits, "bounds", "add", "whole_line",
           [&](unsigned i) { return add(positive_dense[i % pool_size], whole_line); });
    record(selection, runner, bits, "bounds", "div", "zero_divisor",
           [&](unsigned i) { return div(positive_dense[i % pool_size], zero_bounds); });
    record(selection, runner, bits, "bounds", "rec", "zero",
           [&](unsigned) { return rec(zero_bounds); });
    record(selection, runner, bits, "bounds", "rec", "crossing",
           [&](unsigned i) { return rec(crossing_dense[i % pool_size]); });

    record(selection, runner, bits, "floatmp", "add_control", "finite",
           [&](unsigned i) { return add(FloatMP::ROUND_TO_NEAREST,
                                        mp_values[i % pool_size], mp_values[(i + 1u) % pool_size]); });
    record(selection, runner, bits, "floatmp", "mul_control", "finite",
           [&](unsigned i) { return mul(FloatMP::ROUND_TO_NEAREST,
                                        mp_values[i % pool_size], mp_values[(i + 1u) % pool_size]); });
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        AriadneBenchmark::AbsoluteSelection selection;
        selection.bits = {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u};
        selection.iterations = 20000u;
        selection.samples = 15u;
        Bench::CommandLine cli;
        if (!AriadneBenchmark::acquire_absolute(selection, cli, "numeric-floatmp-lifecycle", argc, argv))
            return 0;
        if (selection.summary_only)
            throw std::invalid_argument("per-class measurements cannot be summarized");
        const Bench::Runner runner(cli, selection.bits.size());
        std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << "bits,type,operation,input_class,iterations,samples,warmups,"
                     "median_ns,mad_ns,min_ns,max_ns\n";
        for (unsigned bits: selection.bits)
            measure_width(bits, selection, runner);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "benchmark_floatmp_lifecycle: " << error.what() << '\n';
        return 1;
    }
}
