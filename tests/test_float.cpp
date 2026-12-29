/***************************************************************************
 *            test_float.cpp
 *
 *  Copyright  2006-20  Alberto Casagrande, Pieter Collins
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

#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

#include "numeric/builtin.hpp"
#include "numeric/casts.hpp"
#include "numeric/decimal.hpp"
#include "numeric/detail/checked_arithmetic.hpp"
#include "numeric/double.hpp"
#include "numeric/float.decl.hpp"
#include "numeric/float_ball.hpp"
#include "numeric/float_bounds.hpp"
#include "numeric/float_error.hpp"
#include "numeric/float_literals.hpp"
#include "numeric/float_lower_bound.hpp"
#include "numeric/float_upper_bound.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/lower_number.hpp"
#include "numeric/number.hpp"
#include "numeric/positive.hpp"
#include "numeric/rational.hpp"
#include "numeric/rounded_float.hpp"
#include "numeric/upper_number.hpp"
#include "test_floats.hpp"
#include "utility/uniform_array.hpp"

#include "ariadne-testing.hpp"

namespace Ariadne {
int abslog10floor(double);
}

using namespace Ariadne;
using namespace std;

#ifndef ARIADNE_TEST_DATA_DIR
#error "Provide the absolute test data directory from CMake"
#endif

namespace {

class TestFloatStandalone : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
    static void add_cases_before_precision(Ariadne::Testing::Suite& suite);
    static void add_cases_after_precision(Ariadne::Testing::Suite& suite);

  public:
    void test_floatmp_directed_bound_oracles();
    void test_float_literals();
    void test_builtin_runtime();
    void test_double_runtime();
    void test_floatmp_exact_dyadic_export();
    void test_floatmp_native_ratio_rounding();
    void test_native_decimal_format();
    void test_floatmp_native_significand_storage();
    void test_floatdp_rounding_exception_safety();
    void test_floatdp_rounding_mode_contract();
    void test_floatdp_rounding_fallbacks();
    void test_floatdp_certificate_boundaries();
    void test_floatmp_certificate_boundaries();
    void test_floatdp_sine_outside_certificate();
    void test_floatdp_displaced_trigonometric_enclosures();
    void test_floatdp_unary_wrappers();
    void test_floatmp_minmax_oracle();
    void test_floatmp_construction_oracle();
    void test_floatmp_precision_contracts();
    void test_floatmp_exponent_limit_oracle();
    void test_floatmp_special_arithmetic();
    void test_floatmp_mixed_precision_arithmetic();
    void test_floatmp_mixed_exact_comparisons();
    void test_floatmp_mixed_binary_arithmetic();
    void test_floatmp_native_exact_conversions();
    void test_floatmp_neighbor_limits();
    void test_floatmp_ratio_ties_and_carry();
    void test_floatmp_negative_power_specials();
    void test_floatmp_native_negative_powers();
    void test_floatmp_native_positive_powers();
    void test_floatmp_decimal_extreme_scales();
    void test_checked_precision_arithmetic();
    void test_floatmp_transcendental_specials();
    void test_floatmp_tiny_transcendentals();
    void test_floatmp_native_tiny_transcendentals();
    void test_floatmp_native_half_pi_limits();
    void test_floatmp_scaled_exponential();
    void test_floatmp_scaled_activations();
    void test_floatmp_large_trigonometric_oracle();
    void test_floatmp_exponential_exponent_boundaries();
    void test_floatmp_scaled_rounding_carry();
    void test_floatmp_ieee_conversion_boundaries();
    void test_floatmp_scalar_ratio_limits();
    void test_floatmp_computational_limits();
    void test_floatmp_exact_series_thresholds();
    void test_floatmp_public_edge_paths();
    void test_floatmp_log_native_exponents();
    void test_floatmp_elementary_specials();
};

// These exact directed-rounding fixtures are generated offline using signed
// integer division only. The test must never use another float implementation
// as an oracle for FloatMP.
Void TestFloatStandalone::test_floatmp_directed_bound_oracles() {
    constexpr char filename[] = ARIADNE_TEST_DATA_DIR "/floatmp_directed_bounds.tsv";
    std::ifstream data(filename);
    if (!data)
        throw std::runtime_error(std::string("Missing FloatMP oracle: ") + filename);
    std::set<std::string> unique_keys;
    std::string line;
    Nat rows = 0u;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        std::size_t bits = 0;
        std::string n, d, lo_n, lo_d, hi_n, hi_d, extra;
        if (!(fields >> bits >> n >> d >> lo_n >> lo_d >> hi_n >> hi_d) || (fields >> extra))
            throw std::runtime_error("Malformed FloatMP directed-bound oracle row");
        if (!unique_keys.emplace(std::to_string(bits) + ":" + n + "/" + d).second)
            throw std::runtime_error("Duplicate FloatMP directed-bound oracle input");
        const MultiplePrecision prec(bits);
        const Rational input{Integer(String(n)), Integer(String(d))};
        const Rational lower_expected{Integer(String(lo_n)), Integer(String(lo_d))};
        const Rational upper_expected{Integer(String(hi_n)), Integer(String(hi_d))};
        ARIADNE_TESTING_PROVE(lower_expected <= input && input <= upper_expected);
        const LowerBound<FloatMP> direct_lower(input, prec);
        const UpperBound<FloatMP> direct_upper(input, prec);
        const ValidatedLowerNumber exact_generic_lower(input);
        const ValidatedUpperNumber exact_generic_upper(input);
        const LowerBound<FloatMP> generic_lower(exact_generic_lower, prec);
        const UpperBound<FloatMP> generic_upper(exact_generic_upper, prec);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(direct_lower.raw()), lower_expected);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(direct_upper.raw()), upper_expected);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(generic_lower.raw()), lower_expected);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(generic_upper.raw()), upper_expected);
        ARIADNE_TESTING_EXPECT_EQUAL(direct_lower.precision(), prec);
        ARIADNE_TESTING_EXPECT_EQUAL(direct_upper.precision(), prec);
        ++rows;
    }
    if (rows != 90u)
        throw std::runtime_error("Unexpected FloatMP directed-bound oracle row count");
}

template<class PR>
constexpr bool check_float_concept() {
    using PRE = DoublePrecision;
    using RawFloatType = RawFloat<PR>;
    using FloatType = Float<PR>;
    using FloatBoundsType = FloatBounds<PR>;
    return requires(PR pr, PRE pre, Boolean b, Nat m, Int n, Integer z, Dyadic w, ExactDouble d, TwoExp t,
                    RawFloatType f, FloatType vx, FloatType rx, FloatBoundsType rbx, FloatBall<PR, PRE> rmx) {
        FloatType(m, pr);
        FloatType(n, pr);
        FloatType(z, pr);
        FloatType(w, pr);
        FloatType(d, pr);
        FloatType(t, pr);
        FloatType(pr);
        FloatType(f);
        rx = m;
        rx = n;
        rx = z;
        rx = w;
        rx = d;
        rx = t;
        rx = operator+(vx);
        rx = operator-(vx);
        rx = t * vx;
        rx = vx * t;
        rx = vx / t;
        rbx = operator+(vx, vx);
        rbx = operator-(vx, vx);
        rbx = operator*(vx, vx);
        rbx = operator/(vx, vx);
        rx = nul(vx);
        rx = pos(vx);
        rx = neg(vx);
        rx = hlf(vx);
        rx = mul(vx, t);
        rx = div(vx, t);
        rmx = add(vx, vx, pre);
        rmx = sub(vx, vx, pre);
        rmx = mul(vx, vx, pre);
        rmx = div(vx, vx, pre);
        rbx = add(vx, vx);
        rbx = sub(vx, vx);
        rbx = mul(vx, vx);
        rbx = div(vx, vx);
        rbx = sqr(vx);
        rbx = rec(vx);
        rbx = pow(vx, m);
        rbx = pow(vx, n);
        rx = max(vx, vx);
        rx = min(vx, vx);
        rx = abs(vx);
        b = (vx == vx);
        b = (vx != vx);
        b = (vx <= vx);
        b = (vx >= vx);
        b = (vx < vx);
        b = (vx > vx);
    };
}

static_assert(check_float_concept<DoublePrecision>());
static_assert(check_float_concept<MultiplePrecision>());

} // namespace

Void TestFloatStandalone::test_float_literals() {
    FloatDP half(ExactDouble(0.5), dp);

    auto error = 0.5_error;
    auto exact = 0.5_exact;
    auto near_value = 0.5_near;
    auto upper = 0.5_upper;
    auto lower = 0.5_lower;
    auto approximation = 0.5_approx;

    ARIADNE_TESTING_EXPECT_EQUAL(error.raw(), half);
    ARIADNE_TESTING_EXPECT_EQUAL(exact, half);
    ARIADNE_TESTING_EXPECT_EQUAL(near_value.value_raw(), half);
    ARIADNE_TESTING_EXPECT_EQUAL(near_value.error_raw(), FloatDP(0, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(upper.raw(), half);
    ARIADNE_TESTING_EXPECT_EQUAL(lower.raw(), half);
    ARIADNE_TESTING_EXPECT_EQUAL(approximation.raw(), half);

    DecimalPlaces places(3u);
    DecimalPrecision precision(5u);
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<unsigned int>(places), 3u);
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<unsigned int>(precision), 5u);

    if constexpr (std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits) {
        ARIADNE_TESTING_EXPECT_EXCEPTION(operator""_error(0.1L));
        ARIADNE_TESTING_EXPECT_EXCEPTION(operator""_exact(0.1L));

        long double near_input = 0.1L;
        auto near_inexact = operator""_near(near_input);
        long double near_value_raw = static_cast<long double>(near_inexact.value_raw().get_d());
        long double near_error_raw = static_cast<long double>(near_inexact.error_raw().get_d());
        ARIADNE_TESTING_PROVE(std::abs(near_value_raw - near_input) <= near_error_raw);

        long double upper_input = 0.3L;
        auto upper_inexact = operator""_upper(upper_input);
        ARIADNE_TESTING_PROVE(static_cast<long double>(upper_inexact.raw().get_d()) >= upper_input);

        long double lower_input = 0.1L;
        auto lower_inexact = operator""_lower(lower_input);
        ARIADNE_TESTING_PROVE(static_cast<long double>(lower_inexact.raw().get_d()) <= lower_input);
    }
}

template<class PR>
class TestFloat : public Ariadne::Testing::ContextFixture {
    using PRE = DoublePrecision;
    typedef RawFloat<PR> RawFloatType;
    typedef FloatBounds<PR> FloatBoundsType;
    typedef FloatBall<PR, PRE> FloatBallType;
    typedef Float<PR> FloatType;

  private:
    PR precision;

  public:
    TestFloat(Ariadne::Testing::Context& context, PR prec)
        : ContextFixture(context), precision(prec) {}
    static void add_cases(Ariadne::Testing::Suite& suite,
                          const std::string& variant, PR precision);

  private:
    Void test_conversions();
    Void test_operations();
    Void test_predicates();
};

template<class PR>
void TestFloat<PR>::add_cases(Ariadne::Testing::Suite& suite,
                              const std::string& variant, PR precision) {
    using Fixture = TestFloat<PR>;
    auto add = [&](const std::string& name, auto method) {
        suite.add(variant + " / " + name,
                  [precision, method](Ariadne::Testing::Context& context) {
                      Fixture fixture(context, precision);
                      (fixture.*method)();
                  });
    };
    add("conversions", &Fixture::test_conversions);
    add("operations", &Fixture::test_operations);
    add("predicates", &Fixture::test_predicates);
}

template<class PR>
Void TestFloat<PR>::test_conversions() {
    ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(Float<PR>(Dyadic(2), precision)), Integer(2));
    ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(Float<PR>(Dyadic(7, 2u), precision)));

    Positive<Float<PR>> positive_value(2u, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(cast_unsigned(positive_value), Float<PR>(2u, precision));

    FloatError<PR> error(1u, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(cast_exact(error), error.raw());

    FloatApproximation<PR> approximation(2u, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(cast_exact(approximation), approximation.raw());

    if constexpr (Same<PR, DoublePrecision>) {
        RawFloatDP raw(2u, dp);
        FloatDPApproximation approximate(2u, dp);
        ARIADNE_TESTING_EXPECT_EQUAL(cast_raw(raw), raw);
        ARIADNE_TESTING_EXPECT_EQUAL(cast_raw(approximate), approximate.raw());
        ARIADNE_TESTING_EXPECT_EQUAL(cast_approximate(raw).raw(), raw);
        ARIADNE_TESTING_EXPECT_EQUAL(cast_approximate(approximate).raw(), approximate.raw());

        ARIADNE_TESTING_EXPECT_NO_THROW((RoundedFloatDP{approximate}));
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP(String("1.25"), dp), Dyadic(5, 2u));
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP(TwoExp(10), dp), Dyadic(TwoExp(10)));
        ARIADNE_TESTING_EXPECT_EXCEPTION((FloatDP{TwoExp(1024), dp}));

        Dyadic too_precise{Integer(String("9007199254740993"))};
        ARIADNE_TESTING_EXPECT_EXCEPTION((FloatDP{too_precise, dp}));

        FloatDP exact_assignment(0, dp);
        ARIADNE_TESTING_EXPECT_EQUAL((exact_assignment = Dyadic(2)), Dyadic(2));
        ARIADNE_TESTING_EXPECT_EXCEPTION(exact_assignment = too_precise);
        ARIADNE_TESTING_EXPECT_NO_THROW(exact_assignment = Dyadic::nan());
        ARIADNE_TESTING_PROVE(is_nan(exact_assignment));
        ARIADNE_TESTING_EXPECT_NO_THROW(exact_assignment = Dyadic::inf(Sign::POSITIVE));
        ARIADNE_TESTING_PROVE(is_inf(exact_assignment));
        ARIADNE_TESTING_EXPECT_NO_THROW(exact_assignment = Dyadic::inf(Sign::NEGATIVE));
        ARIADNE_TESTING_PROVE(is_inf(exact_assignment));

        ARIADNE_TESTING_EXPECT_EQUAL(integer_cast<Nat>(FloatDP(3u, dp)), Nat(3u));
        ARIADNE_TESTING_EXPECT_EQUAL(integer_cast<Int>(FloatDP(-3, dp)), Int(-3));

        FloatDP resized(1, dp);
        resized.set_precision(dp);
        ARIADNE_TESTING_EXPECT_EQUAL(resized.precision(), dp);

        Float32 f32(FloatDP(1.25_x, dp), FloatDP::ROUND_TO_NEAREST);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<FloatDP>(f32), FloatDP(1.25_x, dp));

        ARIADNE_TESTING_EXPECT_EQUAL(class_name<double>(), String("double"));
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<ApproximateDouble>(), String("ApproximateDouble"));
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<ExactDouble>(), String("ExactDouble"));
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<Rounded<FloatDP>>(), String("Rounded<FloatDP>"));
    } else if constexpr (Same<PR, MultiplePrecision>) {
        PR pr = precision;

        ARIADNE_TESTING_PROVE(PR(64_bits) <= PR(128_bits));

        FloatType from_string(String("1.25"), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(from_string, Dyadic(5, 2u));

        const std::uint64_t max_unsigned = std::numeric_limits<std::uint64_t>::max();
        const FloatType from_max_unsigned(max_unsigned, pr);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(from_max_unsigned), Rational(Integer(max_unsigned)));

        FloatType parsed(7, pr);
        std::istringstream empty_input("");
        ARIADNE_TESTING_EXPECT_NO_THROW(empty_input >> parsed);
        ARIADNE_TESTING_PROVE(empty_input.fail());
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, Dyadic(7));

        std::istringstream invalid_input("2e+");
        ARIADNE_TESTING_EXPECT_NO_THROW(invalid_input >> parsed);
        ARIADNE_TESTING_PROVE(invalid_input.fail());
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, Dyadic(7));

        Dyadic too_wide{Integer(String("18446744073709551617"))};
        ARIADNE_TESTING_EXPECT_EXCEPTION(FloatType(too_wide, PR(64_bits)));
        ARIADNE_TESTING_PROVE(is_nan(FloatType(Dyadic::nan(), pr)));

        FloatType exact_assignment(0, PR(64_bits));
        ARIADNE_TESTING_EXPECT_EQUAL((exact_assignment = Dyadic(2)), Dyadic(2));
        ARIADNE_TESTING_EXPECT_EXCEPTION(exact_assignment = too_wide);

        // Regression: UniformArray exposes CheckedAssignable<FloatMP>.
        // Its precision-preserving T assignment must hide FloatMP's base
        // copy assignment rather than compete with a by-value overload.
        UniformArray<FloatMP> checked_values(1u, pr);
        checked_values[0u] = FloatMP(3, pr);
        ARIADNE_TESTING_EXPECT_EQUAL(checked_values[0u], FloatMP(3, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(checked_values[0u].characteristics(), pr);

        FloatType zero(pr);
        ARIADNE_TESTING_PROVE(is_zero(zero));
        ARIADNE_TESTING_PROVE(is_inf(FloatType::inf(pr)));
        ARIADNE_TESTING_PROVE(is_nan(FloatType::nan(pr)));

        FloatType resized(Dyadic(3, 2u), pr);
        resized.set_precision(PR(96_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(resized.precision(), PR(96_bits));

        FloatType scaled(3, pr);
        scaled *= TwoExp(2);
        ARIADNE_TESTING_EXPECT_EQUAL(scaled, Dyadic(12));
        scaled /= TwoExp(1);
        ARIADNE_TESTING_EXPECT_EQUAL(scaled, Dyadic(6));
        ARIADNE_TESTING_PROVE(same(scaled, FloatType(6, pr)));
        ARIADNE_TESTING_EXPECT_EQUAL(integer_cast<Nat>(FloatType(7u, pr)), Nat(7u));

        if constexpr (Same<PR, MultiplePrecision>) {
            // The FloatDP conversion must preserve IEEE exceptional values,
            // including the sign of zero, without converting them to Rational.
            ARIADNE_TESTING_PROVE(std::isnan(FloatDP(FloatType::nan(pr),
                                                     FloatDP::ROUND_TO_NEAREST, dp)
                                                 .get_d()));

            const FloatDP positive_infinity(FloatType::inf(Sign::POSITIVE, pr),
                                            FloatDP::ROUND_TO_NEAREST, dp);
            const FloatDP negative_infinity(FloatType::inf(Sign::NEGATIVE, pr),
                                            FloatDP::ROUND_TO_NEAREST, dp);
            ARIADNE_TESTING_PROVE(std::isinf(positive_infinity.get_d()));
            ARIADNE_TESTING_PROVE(not std::signbit(positive_infinity.get_d()));
            ARIADNE_TESTING_PROVE(std::isinf(negative_infinity.get_d()));
            ARIADNE_TESTING_PROVE(std::signbit(negative_infinity.get_d()));

            const FloatType negative_zero = FloatType::zero(
                static_cast<unsigned long>(pr.bits()), true);
            const FloatType positive_zero = FloatType::zero(
                static_cast<unsigned long>(pr.bits()));
            const FloatDP converted_negative_zero(negative_zero, FloatDP::ROUND_TO_NEAREST, dp);
            const FloatDP converted_positive_zero(positive_zero, FloatDP::ROUND_TO_NEAREST, dp);
            ARIADNE_TESTING_PROVE(converted_negative_zero.get_d() == 0.0);
            ARIADNE_TESTING_PROVE(std::signbit(converted_negative_zero.get_d()));
            ARIADNE_TESTING_PROVE(converted_positive_zero.get_d() == 0.0);
            ARIADNE_TESTING_PROVE(not std::signbit(converted_positive_zero.get_d()));

            const FloatType third(Rational(1, 3), FloatType::ROUND_TO_NEAREST, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP(third, FloatDP::ROUND_DOWNWARD, dp),
                                         FloatDP(static_cast<Rational>(third), FloatDP::ROUND_DOWNWARD, dp));
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP(third, FloatDP::ROUND_UPWARD, dp),
                                         FloatDP(static_cast<Rational>(third), FloatDP::ROUND_UPWARD, dp));
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Preserve the public zero-interval representation,
            // rather than the old generic formatter's "{0.:0.}" spelling.
            std::ostringstream ap_zero_stream;
            ap_zero_stream << Bounds<FloatMP>(0, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(ap_zero_stream.str(), String("0.0[:]"));

            // Verify sign-sensitive interval arithmetic in the FloatMP
            // specialization, including all endpoint sign combinations.
            using B = Bounds<FloatMP>;
            const B positive(1, 2, pr);
            const B negative(-4, -2, pr);
            const B crossing(-2, 3, pr);
            const B singleton(2, pr);
            const B another_singleton(2, pr);
            const B other_singleton(3, pr);

            const B positive_square = sqr(positive);
            const B negative_square = sqr(negative);
            const B crossing_square = sqr(crossing);
            ARIADNE_TESTING_EXPECT_EQUAL(positive_square.lower_raw(), FloatType(1, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(positive_square.upper_raw(), FloatType(4, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(negative_square.lower_raw(), FloatType(4, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(negative_square.upper_raw(), FloatType(16, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(crossing_square.lower_raw(), FloatType(0, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(crossing_square.upper_raw(), FloatType(9, pr));

            ARIADNE_TESTING_PROVE(definitely(eq(singleton, another_singleton)));
            ARIADNE_TESTING_PROVE(not possibly(eq(singleton, other_singleton)));
            ARIADNE_TESTING_PROVE(not definitely(eq(positive, crossing)));
            ARIADNE_TESTING_PROVE(possibly(eq(positive, crossing)));
            // Touching intervals are consistent but not identical singletons.
            // This exercises the false outcome of the second conjunct in
            // Bounds<F>::eq for the FloatMP instantiation.
            const B touching_left(1, 2, pr);
            const B touching_right(0, 1, pr);
            ARIADNE_TESTING_PROVE(possibly(eq(touching_left, touching_right)));
            ARIADNE_TESTING_PROVE(not definitely(eq(touching_left, touching_right)));
            ARIADNE_TESTING_PROVE(not possibly(eq(negative, positive)));
            ARIADNE_TESTING_PROVE(not same(positive, negative));
            ARIADNE_TESTING_PROVE(not same(positive, B(1, 3, pr)));

            const B products[] = {
                mul(positive, positive), mul(positive, negative), mul(positive, crossing),
                mul(negative, positive), mul(negative, negative), mul(negative, crossing),
                mul(crossing, positive), mul(crossing, negative), mul(crossing, crossing)};
            const Int lower[] = {1, -8, -4, -8, 4, -12, -4, -12, -6};
            const Int upper[] = {4, -2, 6, -2, 16, 8, 6, 8, 9};
            for (Nat i = 0u; i < 9u; ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(products[i].lower_raw(), FloatType(lower[i], pr));
                ARIADNE_TESTING_EXPECT_EQUAL(products[i].upper_raw(), FloatType(upper[i], pr));
            }

            const B division_negative = div(positive, negative);
            ARIADNE_TESTING_PROVE(division_negative.lower_raw() <= FloatType(Dyadic(-1, 1u), pr));
            ARIADNE_TESTING_PROVE(division_negative.upper_raw() >= FloatType(Dyadic(-1, 2u), pr));
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Verify the concrete FloatMP wrapper specializations, including
            // rigorous enclosure when converting from generic real numbers.
            ARIADNE_TESTING_EXPECT_EQUAL(class_name<Bounds<FloatMP>>(), String("FloatMPBounds"));
            ARIADNE_TESTING_EXPECT_EQUAL(class_name<LowerBound<FloatMP>>(), String("FloatMPLowerBound"));
            ARIADNE_TESTING_EXPECT_EQUAL(class_name<UpperBound<FloatMP>>(), String("FloatMPUpperBound"));

            const Rational exact_third(1, 3);
            const Decimal exact_decimal(Integer(125), 3u);
            const FloatMP decimal_nearest(exact_decimal, FloatMP::ROUND_TO_NEAREST, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(decimal_nearest), Rational(1, 8));
            const Bounds<FloatMP> real_enclosure(Real(exact_third), pr);
            ARIADNE_TESTING_PROVE(cmp(real_enclosure.lower_raw(), exact_third) != Comparison::GREATER);
            ARIADNE_TESTING_PROVE(cmp(real_enclosure.upper_raw(), exact_third) != Comparison::LESS);

            // The direct and polymorphic FloatMP conversion paths are tested
            // against a frozen, independently computed Rational TSV oracle.
            // No external floating-point backend is used as an oracle.
        }

        // Exercise native precision controls and decimal formatting.
        // The independent exact arithmetic raw-pointer path has no counterpart in FloatMP.
        const MultiplePrecision from_bits(53_bits);
        ARIADNE_TESTING_EXPECT_EQUAL(from_bits.bits(), 53u);

        std::ostringstream precision_repr;
        repr(precision_repr, MultiplePrecision(96_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(precision_repr.str(), String("MultiplePrecision(96)"));

        FloatType source(Dyadic(3, 2u), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(source), Rational(3, 4));

        const MultiplePrecision old_default = FloatType::get_default_precision();
        FloatType::set_default_precision(MultiplePrecision(96_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(FloatType::get_default_precision(), MultiplePrecision(96_bits));
        FloatType::set_default_precision(old_default);

        resized = Integer(2);
        ARIADNE_TESTING_EXPECT_EQUAL(resized, Dyadic(2));
    }
}

template<class PR>
Void TestFloat<PR>::test_operations() {
    PR pr = precision;
    DoublePrecision pre;
    FloatType vr(pr);

    Nat m(5);
    Int n(-3);
    TwoExp t(-12);
    Dyadic w(-3, 1u);
    FloatType vx(w, pr);
    Dyadic w1(-3, 1u), w2(5, 2u);
    FloatType vx1(w1, pr), vx2(w2, pr);

    ARIADNE_TESTING_EXPECT_EQUAL(vx, w);

    FloatType mixed_float_one(1, pr);
    Real mixed_real_two(2);

    ARIADNE_TESTING_PROVE(not possibly(mixed_real_two == mixed_float_one));
    ARIADNE_TESTING_PROVE(definitely(mixed_real_two != mixed_float_one));
    ARIADNE_TESTING_PROVE(not possibly(mixed_real_two < mixed_float_one));
    ARIADNE_TESTING_PROVE(definitely(mixed_real_two > mixed_float_one));
    ARIADNE_TESTING_PROVE(not possibly(mixed_real_two <= mixed_float_one));
    ARIADNE_TESTING_PROVE(definitely(mixed_real_two >= mixed_float_one));

    ARIADNE_TESTING_PROVE(not possibly(mixed_float_one == mixed_real_two));
    ARIADNE_TESTING_PROVE(definitely(mixed_float_one != mixed_real_two));
    ARIADNE_TESTING_PROVE(definitely(mixed_float_one < mixed_real_two));
    ARIADNE_TESTING_PROVE(not possibly(mixed_float_one > mixed_real_two));
    ARIADNE_TESTING_PROVE(definitely(mixed_float_one <= mixed_real_two));
    ARIADNE_TESTING_PROVE(not possibly(mixed_float_one >= mixed_real_two));

    FloatBoundsType mixed_three(3, pr);
    FloatBoundsType mixed_minus_one(-1, pr);
    FloatBoundsType mixed_two(2, pr);
    FloatBoundsType mixed_one(1, pr);
    FloatBoundsType mixed_half(Dyadic(1, 1u), pr);

    ARIADNE_TESTING_EXPECT_SAME(mixed_float_one + mixed_real_two, mixed_three);
    ARIADNE_TESTING_EXPECT_SAME(mixed_float_one - mixed_real_two, mixed_minus_one);
    ARIADNE_TESTING_EXPECT_SAME(mixed_float_one * mixed_real_two, mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(mixed_float_one / mixed_real_two, mixed_half);
    ARIADNE_TESTING_EXPECT_SAME(mixed_real_two + mixed_float_one, mixed_three);
    ARIADNE_TESTING_EXPECT_SAME(mixed_real_two - mixed_float_one, mixed_one);
    ARIADNE_TESTING_EXPECT_SAME(mixed_real_two * mixed_float_one, mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(mixed_real_two / mixed_float_one, mixed_two);

    ARIADNE_TESTING_EXPECT_SAME(add(mixed_float_one, mixed_real_two), mixed_three);
    ARIADNE_TESTING_EXPECT_SAME(sub(mixed_float_one, mixed_real_two), mixed_minus_one);
    ARIADNE_TESTING_EXPECT_SAME(mul(mixed_float_one, mixed_real_two), mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(div(mixed_float_one, mixed_real_two), mixed_half);
    ARIADNE_TESTING_EXPECT_SAME(add(mixed_real_two, mixed_float_one), mixed_three);
    ARIADNE_TESTING_EXPECT_SAME(sub(mixed_real_two, mixed_float_one), mixed_one);
    ARIADNE_TESTING_EXPECT_SAME(mul(mixed_real_two, mixed_float_one), mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(div(mixed_real_two, mixed_float_one), mixed_two);

    ARIADNE_TESTING_EXPECT_SAME(max(mixed_float_one, mixed_real_two), mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(min(mixed_float_one, mixed_real_two), mixed_one);
    ARIADNE_TESTING_EXPECT_SAME(max(mixed_real_two, mixed_float_one), mixed_two);
    ARIADNE_TESTING_EXPECT_SAME(min(mixed_real_two, mixed_float_one), mixed_one);

    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(RawFloatType(1.25_x, pr)), 1.25_dy);

    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(3u, pr), 3.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(-5, pr), -5.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(ExactDouble(1.25), pr), 1.25_dy);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(TwoExp(-3), pr), 0.125_dy);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(Integer(-23), pr), -23.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(Dyadic(-23, 3u), pr), -2.875_dy);

    ARIADNE_TESTING_EXPECT_EQUAL((vr = 3u), 3.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL((vr = -5), -5.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL((vr = Integer(-23)), -23.0_dy);
    ARIADNE_TESTING_EXPECT_EQUAL((vr = TwoExp(-3)), 0.125_dy);
    ARIADNE_TESTING_EXPECT_EQUAL((vr = Dyadic(-23, 3u)), -2.875_dy);

    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(w, pr).operator Dyadic(), w);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatType(w, pr).operator Rational(), w);

    ARIADNE_TESTING_EXPECT_EQUAL(nul(vx), nul(w));
    ARIADNE_TESTING_EXPECT_EQUAL(pos(vx), pos(w));
    ARIADNE_TESTING_EXPECT_EQUAL(neg(vx), neg(w));
    ARIADNE_TESTING_EXPECT_EQUAL(hlf(vx), hlf(w));

    ARIADNE_TESTING_EXPECT_EQUAL(mul(vx, t), mul(w, t));
    ARIADNE_TESTING_EXPECT_EQUAL(div(vx, t), w / t);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, sqr(vx), sqr(w));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, rec(vx), rec(w));

    //    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models,sqr(vx,pre),sqr(w));
    //    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models,rec(vx,pre),rec(w));

    ARIADNE_TESTING_EXPECT_EQUAL(max(vx1, vx2), max(w1, w2));
    ARIADNE_TESTING_EXPECT_EQUAL(min(vx1, vx2), min(w1, w2));
    ARIADNE_TESTING_EXPECT_EQUAL(abs(vx), abs(w));
    ARIADNE_TESTING_EXPECT_EQUAL(mig(vx).raw(), abs(w));
    ARIADNE_TESTING_EXPECT_EQUAL(mag(vx).raw(), abs(w));
    ARIADNE_TESTING_EXPECT_SAME(mag(vx), PositiveFloatUpperBound<PR>(abs(w), pr));
    ARIADNE_TESTING_EXPECT_SAME(mig(vx), PositiveFloatLowerBound<PR>(abs(w), pr));

    ARIADNE_TESTING_EXPECT_EQUAL(t * vx, t * w);
    ARIADNE_TESTING_EXPECT_EQUAL(vx * t, w * t);
    ARIADNE_TESTING_EXPECT_EQUAL(vx / t, w / t);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, vx1 + vx2, w1 + w2);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, vx1 - vx2, w1 - w2);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, vx1 * vx2, w1 * w2);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, vx1 / vx2, w1 / w2);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, add(vx1, vx2), add(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, sub(vx1, vx2), sub(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, mul(vx1, vx2), mul(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, div(vx1, vx2), div(w1, w2));

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, add(vx1, vx2, pre), add(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, sub(vx1, vx2, pre), sub(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, mul(vx1, vx2, pre), mul(w1, w2));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, div(vx1, vx2, pre), div(w1, w2));

    ARIADNE_TESTING_EXPECT_SAME(add(vx1, vx2, pre), FloatBallType(add(w1, w2), pr, pre));

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, pow(vx, m), pow(w, m));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, pow(vx, n), pow(Rational(w), n));

    //    friend Bounds<F> med(F const& x1, F const& x2);
    //    friend Bounds<F> rad(F const& x1, F const& x2);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, sqr(sqrt(abs(vx))), abs(w));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, log(exp(vx)), w);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, exp(log(abs(vx))), abs(w));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, atan(tan(vx)), w);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(models, tan(atan(vx)), w);

    if constexpr (Same<PR, DoublePrecision>) {
        // At vx=-3/2, the scalar directed sine and the singleton interval
        // sine use different range reductions. Both must enclose the exact
        // value, but their endpoint bit patterns need not agree.
        // The inner bracket is certified by exact rational alternating
        // sine Taylor sums through term indices 35 and 36.
        const FloatBoundsType reference(-0x1.feb7a9b2c6d8bp-1_x, -0x1.feb7a9b2c6d8ap-1_x, pr);
        const FloatBoundsType accuracy(-0x1.feb7a9b2c6d8ep-1_x, -0x1.feb7a9b2c6d87p-1_x, pr);
        const auto scalar_sine = sin(vx);
        const auto interval_sine = sin(FloatBounds<PR>(vx));
        ARIADNE_TESTING_PROVE(refines(reference, scalar_sine));
        ARIADNE_TESTING_PROVE(refines(reference, interval_sine));
        // Permit at most three extra binary64 steps per endpoint beyond
        // the adjacent-float oracle; do not allow arbitrary widening.
        ARIADNE_TESTING_PROVE(refines(scalar_sine, accuracy));
        ARIADNE_TESTING_PROVE(refines(interval_sine, accuracy));
    } else {
        ARIADNE_TESTING_EXPECT_SAME(sin(vx), sin(FloatBounds<PR>(vx)));
    }
    ARIADNE_TESTING_EXPECT_SAME(cos(vx), cos(FloatBounds<PR>(vx)));
    ARIADNE_TESTING_EXPECT_SAME(tan(vx), tan(FloatBounds<PR>(vx)));
    ARIADNE_TESTING_EXPECT_SAME(tanh(vx), tanh(FloatBounds<PR>(vx)));
    ARIADNE_TESTING_EXPECT_SAME(atan(vx), atan(FloatBounds<PR>(vx)));

    FloatBoundsType tanh_wide(-100, 100, pr);
    FloatBoundsType tanh_positive(1, 2, pr);
    FloatBoundsType tanh_negative(-2, -1, pr);
    auto wide_image = tanh(tanh_wide);
    auto positive_image = tanh(tanh_positive);
    auto negative_image = tanh(tanh_negative);
    ARIADNE_TESTING_PROVE(wide_image.lower_raw() >= FloatType(-1, pr));
    ARIADNE_TESTING_PROVE(wide_image.upper_raw() <= FloatType(1, pr));
    ARIADNE_TESTING_PROVE(wide_image.lower_raw() < FloatType(0, pr));
    ARIADNE_TESTING_PROVE(wide_image.upper_raw() > FloatType(0, pr));
    ARIADNE_TESTING_PROVE(positive_image.lower_raw() > FloatType(0, pr));
    ARIADNE_TESTING_PROVE(positive_image.upper_raw() < FloatType(1, pr));
    ARIADNE_TESTING_PROVE(negative_image.lower_raw() > FloatType(-1, pr));
    ARIADNE_TESTING_PROVE(negative_image.upper_raw() < FloatType(0, pr));

    FloatBallType tanh_ball(FloatBoundsType(-1, 1, pr), pre);
    auto tanh_ball_image = tanh(tanh_ball);
    ARIADNE_TESTING_PROVE(tanh_ball_image.lower_raw() <= FloatType(0, pr));
    ARIADNE_TESTING_PROVE(tanh_ball_image.upper_raw() >= FloatType(0, pr));

    FloatLowerBound<PR> tanh_lower(-2, pr);
    FloatUpperBound<PR> tanh_upper(2, pr);
    ARIADNE_TESTING_PROVE(tanh(tanh_lower).raw() > FloatType(-1, pr));
    ARIADNE_TESTING_PROVE(tanh(tanh_upper).raw() < FloatType(1, pr));

    //    ARIADNE_TESTING_EXPECT_SAME(shft(vx,n),shft(w,n));

    if constexpr (Same<PR, DoublePrecision>) {
        FloatDP one(1, dp);
        FloatDP half(Dyadic(1, 1u), dp);
        CurrentRoundingMode current;
        FloatDP::set_rounding_to_nearest();

        ARIADNE_TESTING_EXPECT_EQUAL(pow_rnd(FloatDP(2, dp), Int(-2)), FloatDP(Dyadic(1, 2u), dp));
        ARIADNE_TESTING_EXPECT_NO_THROW(sqrt_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(exp_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(log_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(sin_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(cos_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(tan_rnd(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(atan_rnd(one));

        ARIADNE_TESTING_EXPECT_NO_THROW(sqr(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(rec(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(add(current, one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(sub(current, one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(mul(current, one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(div(current, one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(fma(current, one, half, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(pow(current, one, Nat(2u)));
        ARIADNE_TESTING_EXPECT_NO_THROW(pow(current, one, Int(-2)));
        ARIADNE_TESTING_EXPECT_NO_THROW(sqrt(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(exp(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(log(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(sin(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(cos(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(tan(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(asin(current, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(acos(current, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(atan(current, one));
        ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP::pi(current, dp));

        ARIADNE_TESTING_EXPECT_EQUAL(abs(FloatDP::ROUND_TO_NEAREST, FloatDP(-2, dp)), FloatDP(2, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(mag(FloatDP::ROUND_TO_NEAREST, FloatDP(-2, dp)), FloatDP(2, dp));
        ARIADNE_TESTING_PROVE(same(FloatDP(2, dp), FloatDP(2, dp)));
        ARIADNE_TESTING_PROVE(not same(FloatDP(2, dp), FloatDP(3, dp)));

        FloatDP scaled(2, dp);
        scaled *= TwoExp(2);
        ARIADNE_TESTING_EXPECT_EQUAL(scaled, FloatDP(8, dp));
        scaled /= TwoExp(3);
        ARIADNE_TESTING_EXPECT_EQUAL(scaled, FloatDP(1, dp));

        ARIADNE_TESTING_EXPECT_NO_THROW(pos_opp(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(neg_opp(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(sqr_opp(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(rec_opp(one));
        ARIADNE_TESTING_EXPECT_NO_THROW(add_opp(one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(sub_opp(one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(mul_opp(one, half));
        ARIADNE_TESTING_EXPECT_NO_THROW(div_opp(one, half));

        Dyadic downward_target = Dyadic(1) + Dyadic(3, 54u);
        FloatDP downward_value(downward_target, FloatDP::ROUND_DOWNWARD, dp);
        ARIADNE_TESTING_PROVE(Dyadic(downward_value) <= downward_target);

        Dyadic negative_downward_target = -Dyadic(1) - Dyadic(3, 54u);
        FloatDP negative_downward_value(negative_downward_target, FloatDP::ROUND_DOWNWARD, dp);
        ARIADNE_TESTING_PROVE(Dyadic(negative_downward_value) <= negative_downward_target);

        ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP::pi(FloatDP::ROUND_UPWARD, dp));
        ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP::pi(FloatDP::ROUND_DOWNWARD, dp));
        ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP::pi(FloatDP::ROUND_TO_NEAREST, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP::pi(static_cast<FloatDP::RoundingModeType>(0xffffu), dp));

        ARIADNE_TESTING_PROVE(not one.literal().empty());
        ARIADNE_TESTING_PROVE(not one.literal(FloatDP::ROUND_UPWARD).empty());
        std::ostringstream dp_places_stream;
        write(dp_places_stream, one, DecimalPlaces(3u), FloatDP::ROUND_DOWNWARD);
        ARIADNE_TESTING_PROVE(not dp_places_stream.str().empty());
        std::ostringstream dp_repr_stream;
        repr(dp_repr_stream, one, FloatDP::ROUND_UPWARD);
        ARIADNE_TESTING_PROVE(not dp_repr_stream.str().empty());
        FloatDP::set_output_places(7u);
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::output_places, Nat(7u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(one.literal(FloatDP::ROUND_TOWARD_ZERO));

        DoublePrecision p1;
        DoublePrecision p2;
        ARIADNE_TESTING_EXPECT_NO_THROW(max(p1, p2));
        ARIADNE_TESTING_PROVE(p1 <= p2);
        std::ostringstream precision_repr;
        repr(precision_repr, p1);
        ARIADNE_TESTING_EXPECT_EQUAL(precision_repr.str(), std::string("DoublePrecision()"));

        FloatDP noinit(NoInit{});
        noinit.raw() = FloatDP(2, dp);
        ARIADNE_TESTING_EXPECT_EQUAL(noinit, FloatDP(2, dp));
        ARIADNE_TESTING_EXPECT_NO_THROW((FloatDP{one, dp}));
        ARIADNE_TESTING_PROVE(is_inf(FloatDP::inf(dp)));
        ARIADNE_TESTING_PROVE(is_finite(one));
        ARIADNE_TESTING_PROVE(is_zero(FloatDP(0, dp)));

        std::istringstream dp_input("+2.5:");
        FloatDP parsed(dp);
        dp_input >> parsed;
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, FloatDP(Dyadic(5, 1u), dp));
        ARIADNE_TESTING_EXPECT_EQUAL(dp_input.peek(), static_cast<int>(':'));

        std::istringstream dp_negative("-.5");
        dp_negative >> parsed;
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, FloatDP(Dyadic(-1, 1u), dp));

        std::istringstream dp_exp("2E+3");
        dp_exp >> parsed;
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, FloatDP(2000, dp));

        std::istringstream dp_exp_delimited("2e3:");
        dp_exp_delimited >> parsed;
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, FloatDP(2000, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(dp_exp_delimited.peek(), static_cast<int>(':'));

        std::istringstream dp_exp_negative("2e-3");
        ARIADNE_TESTING_EXPECT_NO_THROW(dp_exp_negative >> parsed);

        std::istringstream dp_overflow("1e9999");
        ARIADNE_TESTING_EXPECT_NO_THROW(dp_overflow >> parsed);
        ARIADNE_TESTING_PROVE(dp_overflow.fail());

        std::istringstream dp_no_digits(".");
        ARIADNE_TESTING_EXPECT_NO_THROW(dp_no_digits >> parsed);
        ARIADNE_TESTING_PROVE(dp_no_digits.fail());

        std::istringstream dp_bad_exp("2e+");
        ARIADNE_TESTING_EXPECT_NO_THROW(dp_bad_exp >> parsed);
        ARIADNE_TESTING_PROVE(dp_bad_exp.fail());

        std::istringstream dp_prefailed("1");
        dp_prefailed.setstate(std::ios::failbit);
        ARIADNE_TESTING_EXPECT_NO_THROW(dp_prefailed >> parsed);
    }

    if constexpr (Same<PR, MultiplePrecision>) {
        FloatType a(2, pr);
        FloatType b(1, pr);
        FloatDP dpa(1, dp);
        ExactDouble ed(0.5);
        CurrentRoundingMode current;

        FloatType::set_rounding_toward_zero();
        ARIADNE_TESTING_EXPECT_EQUAL(fma(current, a, b, b), FloatType(3, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(pow(current, a, Nat(2u)), FloatType(4, pr));
        ARIADNE_TESTING_EXPECT_NO_THROW(tan(current, b));
        ARIADNE_TESTING_EXPECT_NO_THROW(asin(current, b));
        ARIADNE_TESTING_EXPECT_NO_THROW(acos(current, b));
        ARIADNE_TESTING_EXPECT_NO_THROW(FloatType::pi(current, pr));

        ARIADNE_TESTING_EXPECT_EQUAL(add(current, a, dpa), FloatType(3, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(sub(current, a, dpa), FloatType(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(mul(current, a, dpa), FloatType(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, a, dpa), FloatType(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(add(current, dpa, a), FloatType(3, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(sub(current, dpa, a), FloatType(-1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(mul(current, dpa, a), FloatType(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, dpa, a), FloatType(Dyadic(1, 1u), pr));

        ARIADNE_TESTING_EXPECT_EQUAL(add(current, a, ed), FloatType(Dyadic(5, 1u), pr));
        ARIADNE_TESTING_EXPECT_EQUAL(sub(current, a, ed), FloatType(Dyadic(3, 1u), pr));
        ARIADNE_TESTING_EXPECT_EQUAL(mul(current, a, ed), FloatType(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, a, ed), FloatType(4, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(add(current, ed, a), FloatType(Dyadic(5, 1u), pr));
        ARIADNE_TESTING_EXPECT_EQUAL(sub(current, ed, a), FloatType(Dyadic(-3, 1u), pr));
        ARIADNE_TESTING_EXPECT_EQUAL(mul(current, ed, a), FloatType(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, ed, a), FloatType(Dyadic(1, 2u), pr));

        const auto nearest = FloatType::ROUND_TO_NEAREST;
        ARIADNE_TESTING_EXPECT_EQUAL(abs(nearest, FloatType(-2, pr)), FloatType(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(mag(nearest, FloatType(-2, pr)), FloatType(2, pr));

        FloatType inplace(2, pr);
        ARIADNE_TESTING_EXPECT_EQUAL(iadd(nearest, inplace, FloatType(1, pr)), FloatType(3, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(isub(nearest, inplace, FloatType(1, pr)), FloatType(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(imul(nearest, inplace, FloatType(3, pr)), FloatType(6, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(idiv(nearest, inplace, FloatType(2, pr)), FloatType(3, pr));

        ARIADNE_TESTING_PROVE(not a.literal().empty());
        ARIADNE_TESTING_PROVE(not a.literal(nearest).empty());
        std::ostringstream places_stream;
        write(places_stream, a, DecimalPlaces(3u), nearest);
        ARIADNE_TESTING_PROVE(not places_stream.str().empty());
        std::ostringstream repr_stream;
        repr(repr_stream, a, nearest);
        ARIADNE_TESTING_PROVE(not repr_stream.str().empty());

        ARIADNE_TESTING_EXPECT_EQUAL(print(a, DecimalPlaces(0u), nearest), String("2."));
        ARIADNE_TESTING_EXPECT_EQUAL(print(FloatType::nan(pr), DecimalPrecision(3u), nearest), String("nan"));

        std::istringstream float_input("\t\n+2.5:");
        FloatType parsed(pr);
        float_input >> parsed;
        ARIADNE_TESTING_EXPECT_EQUAL(parsed, FloatType(Dyadic(5, 1u), pr));
        ARIADNE_TESTING_EXPECT_EQUAL(float_input.peek(), static_cast<int>(':'));

        FloatType::set_output_places(7u);
        ARIADNE_TESTING_EXPECT_EQUAL(FloatType::output_places, Nat(7u));
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<Rounded<FloatType>>(), String("Rounded<") + class_name<FloatType>() + String(">"));

        if constexpr (Same<PR, MultiplePrecision>) {
            ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP(a, FloatDP::ROUND_TO_NEAREST, dp));
            ARIADNE_TESTING_EXPECT_NO_THROW(FloatDP(a, FloatDP::ROUND_TOWARD_ZERO, dp));
            const auto bad_mode = static_cast<FloatDP::RoundingModeType>(0xffffu);
            ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP(a, bad_mode, dp));
            ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP(FloatType(0, pr), bad_mode, dp));
            ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP(FloatType::nan(pr), bad_mode, dp));
            ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP(FloatType::inf(pr), bad_mode, dp));
        }
        FloatType::set_rounding_to_nearest();
    }
}

template<class PR>
Void TestFloat<PR>::test_predicates() {
    PR pr = precision;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(eq, Float<PR>(-1, pr), Float<PR>(-1, pr));
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(eq, Float<PR>(-1, pr), Float<PR>(-2, pr));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(lt, Float<PR>(-2, pr), Float<PR>(-1, pr));
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(lt, Float<PR>(-2, pr), Float<PR>(-2, pr));
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(lt, Float<PR>(-1, pr), Float<PR>(-2, pr));

    Dyadic w(3, 1u);
    Integer zl(1), zu(2);
    Dyadic wl(5, 2u), wu(7, 2u);
    Rational ql(4, 3), qu(5, 3);

    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), w), cmp(w, w));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), zl), cmp(w, zl));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), zu), cmp(w, zu));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), wl), cmp(w, wl));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), wu), cmp(w, wu));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), ql), cmp(w, ql));
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(Float<PR>(w, pr), qu), cmp(w, qu));

    if constexpr (Same<PR, DoublePrecision>) {
        Rational zero(0);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(FloatDP::inf(Sign::POSITIVE, dp), zero), Comparison::GREATER);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(FloatDP::inf(Sign::NEGATIVE, dp), zero), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(zero, FloatDP::inf(Sign::POSITIVE, dp)), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(zero, FloatDP::inf(Sign::NEGATIVE, dp)), Comparison::GREATER);
    }

    if constexpr (Same<PR, MultiplePrecision>) {
        Float<PR> x(Dyadic(3, 1u), pr);
        Float<PR> one(1, pr);
        Float<PR> two_native(2, pr);

        ARIADNE_TESTING_EXPECT_EQUAL(cmp(two_native, one), Comparison::GREATER);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(two_native, Nat(1u)), Comparison::GREATER);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(one, Nat(2u)), Comparison::LESS);

        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Int(1), two_native), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Int(2), two_native), Comparison::EQUAL);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Int(3), two_native), Comparison::GREATER);

        ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(1.0), two_native), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(2.0), two_native), Comparison::EQUAL);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(3.0), two_native), Comparison::GREATER);

        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Nat(1u), x), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Nat(2u), x), Comparison::GREATER);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(Nat(3u), Float<PR>(3, pr)), Comparison::EQUAL);

        FloatDP dp_low(Dyadic(1), dp);
        FloatDP dp_equal(Dyadic(3, 1u), dp);
        FloatDP dp_high(Dyadic(2), dp);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(x, dp_low), Comparison::GREATER);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(x, dp_equal), Comparison::EQUAL);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(x, dp_high), Comparison::LESS);
    }
}

Void TestFloatStandalone::test_builtin_runtime() {
    ApproximateDouble default_approximation;
    ApproximateDouble a(2.0);
    ApproximateDouble b(-3.0);
    ApproximateDouble literal = 1.25_a;
    ARIADNE_TESTING_EXPECT_EQUAL(default_approximation.get_d(), 0.0);
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<double>(a), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(literal.get_d(), 1.25);

    std::ostringstream approximate_stream;
    approximate_stream << a;
    ARIADNE_TESTING_PROVE(not approximate_stream.str().empty());

    ARIADNE_TESTING_EXPECT_EQUAL(nul(a).get_d(), 0.0);
    ARIADNE_TESTING_EXPECT_EQUAL(pos(a).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(neg(a).get_d(), -2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(add(a, b).get_d(), -1.0);
    ARIADNE_TESTING_EXPECT_EQUAL(sub(a, b).get_d(), 5.0);
    ARIADNE_TESTING_EXPECT_EQUAL(mul(a, b).get_d(), -6.0);
    ARIADNE_TESTING_EXPECT_EQUAL(div(a, b).get_d(), -2.0 / 3.0);

    ARIADNE_TESTING_EXPECT_EQUAL(abs(a).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(abs(b).get_d(), 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(max(a, b).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(max(b, a).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(min(a, b).get_d(), -3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(min(b, a).get_d(), -3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(mag(b).get_d(), 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(mig(b).get_d(), 3.0);

    ARIADNE_TESTING_EXPECT_EQUAL((+a).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL((-a).get_d(), -2.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a + b).get_d(), -1.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a - b).get_d(), 5.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a * b).get_d(), -6.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a / b).get_d(), -2.0 / 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a * TwoExp(2)).get_d(), 8.0);
    ARIADNE_TESTING_EXPECT_EQUAL((a / TwoExp(1)).get_d(), 1.0);

    ApproximateDouble inplace(8.0);
    inplace += ApproximateDouble(2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(inplace.get_d(), 10.0);
    inplace -= ApproximateDouble(3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(inplace.get_d(), 7.0);
    inplace *= ApproximateDouble(2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(inplace.get_d(), 14.0);
    inplace /= ApproximateDouble(7.0);
    ARIADNE_TESTING_EXPECT_EQUAL(inplace.get_d(), 2.0);

    ARIADNE_TESTING_PROVE(same(a, ApproximateDouble(2.0)));
    ARIADNE_TESTING_PROVE(not same(a, b));
    ARIADNE_TESTING_EXPECT_SAME(a == ApproximateDouble(2.0), ApproximateKleenean(true));
    ARIADNE_TESTING_EXPECT_SAME(a != b, ApproximateKleenean(true));
    ARIADNE_TESTING_EXPECT_SAME(a > b, ApproximateKleenean(true));
    ARIADNE_TESTING_EXPECT_SAME(b < a, ApproximateKleenean(true));
    ARIADNE_TESTING_EXPECT_SAME(a >= ApproximateDouble(2.0), ApproximateKleenean(true));
    ARIADNE_TESTING_EXPECT_SAME(b <= a, ApproximateKleenean(true));

    ExactDouble exact_default;
    ExactDouble exact_two(2);
    ExactDouble exact_three(3u);
    ExactDouble exact_signed_ll(4LL);
    ExactDouble exact_unsigned_ll(5ULL);
    ARIADNE_TESTING_EXPECT_EQUAL(exact_default.get_d(), 0.0);
    ARIADNE_TESTING_EXPECT_EQUAL(exact_two.get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(exact_three.get_d(), 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(exact_signed_ll.get_d(), 4.0);
    ARIADNE_TESTING_EXPECT_EQUAL(exact_unsigned_ll.get_d(), 5.0);

    ARIADNE_TESTING_EXPECT_EXCEPTION((ExactDouble{9007199254740993LL}));
    ARIADNE_TESTING_EXPECT_EXCEPTION((ExactDouble{std::numeric_limits<long long>::max()}));
    ARIADNE_TESTING_EXPECT_EXCEPTION((ExactDouble{9007199254740993ULL}));
    ARIADNE_TESTING_EXPECT_EXCEPTION((ExactDouble{std::numeric_limits<unsigned long long>::max()}));

    ExactDouble exact_nan(std::numeric_limits<double>::quiet_NaN());
    ARIADNE_TESTING_PROVE(std::isnan(exact_nan.get_d()));
    if constexpr (std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits) {
        ARIADNE_TESTING_EXPECT_EXCEPTION((ExactDouble{0.1L}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(exact(0.1L));
    }

    ARIADNE_TESTING_PROVE(std::isinf(ExactDouble::infinity().get_d()));
    ARIADNE_TESTING_PROVE(std::isinf(ExactDouble::inf().get_d()));
    ARIADNE_TESTING_PROVE(std::isnan(ExactDouble::nan().get_d()));
    ARIADNE_TESTING_EXPECT_EQUAL(nul(exact_two).get_d(), 0.0);
    ARIADNE_TESTING_EXPECT_EQUAL(abs(ExactDouble(-2)).get_d(), 2.0);
    ARIADNE_TESTING_PROVE(is_finite(exact_two));
    ARIADNE_TESTING_PROVE(not is_finite(ExactDouble::inf()));

    ARIADNE_TESTING_EXPECT_EQUAL((ExactDouble(2) * TwoExp(3)).get_d(), 16.0);
    ARIADNE_TESTING_EXPECT_EQUAL((ExactDouble(2) / TwoExp(1)).get_d(), 1.0);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(2), ExactDouble(2)), Comparison::EQUAL);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(1), ExactDouble(2)), Comparison::LESS);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(ExactDouble(3), ExactDouble(2)), Comparison::GREATER);

    ARIADNE_TESTING_PROVE(ExactDouble(2) == ExactDouble(2));
    ARIADNE_TESTING_PROVE(ExactDouble(2) != ExactDouble(3));
    ARIADNE_TESTING_PROVE(ExactDouble(3) >= ExactDouble(2));
    ARIADNE_TESTING_PROVE(ExactDouble(2) <= ExactDouble(3));
    ARIADNE_TESTING_PROVE(ExactDouble(3) > ExactDouble(2));
    ARIADNE_TESTING_PROVE(ExactDouble(2) < ExactDouble(3));

    ARIADNE_TESTING_EXPECT_EQUAL(exact(0.625L).get_d(), 0.625);
    ARIADNE_TESTING_EXPECT_EQUAL(cast_exact(ApproximateDouble(1.5)).get_d(), 1.5);
    ARIADNE_TESTING_EXPECT_EQUAL(cast_positive(ExactDouble(2)).get_d(), 2.0);
    ARIADNE_TESTING_EXPECT_EQUAL(Positive<ExactDouble>(ExactDouble(3)).get_d(), 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(ApproximateDouble(ExactDouble(1.25)).get_d(), 1.25);
}

Void TestFloatStandalone::test_double_runtime() {
    set_default_builtin_rounding();
    ARIADNE_TESTING_EXPECT_EQUAL(get_builtin_rounding_mode(), ROUND_UPWARD);
    set_builtin_rounding_to_nearest();

    ARIADNE_TESTING_PROVE(texp(1.0) > 2.7 && texp(1.0) < 2.8);
    ARIADNE_TESTING_EXPECT_EQUAL(add_opp(1.0, 2.0), 3.0);
    ARIADNE_TESTING_EXPECT_EQUAL(neg_rec_rnd(2.0), -0.5);
    ARIADNE_TESTING_EXPECT_EQUAL(neg_rec_opp(2.0), -0.5);

    ARIADNE_TESTING_EXPECT_EQUAL(pow_rnd(-2.0, Int(-2)), 0.25);
    ARIADNE_TESTING_EXPECT_EQUAL(pow_rnd(-2.0, Nat(2u)), 4.0);
    ARIADNE_TESTING_EXPECT_EXCEPTION(pow_rnd(0.0, Int(-1)));

    const double infinity_value = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    ARIADNE_TESTING_EXPECT_EQUAL(abslog10floor(0.0), std::numeric_limits<int>::min());
    ARIADNE_TESTING_EXPECT_EQUAL(abslog10floor(-0.0), std::numeric_limits<int>::min());
    ARIADNE_TESTING_EXPECT_EQUAL(abslog10floor(infinity_value), 0);
    ARIADNE_TESTING_EXPECT_EQUAL(abslog10floor(nan), 0);
    ARIADNE_TESTING_PROVE(std::isnan(sqrt_rnd(nan)));
    ARIADNE_TESTING_PROVE(std::isinf(sqrt_rnd(infinity_value)));
    ARIADNE_TESTING_EXPECT_EQUAL(sqrt_rnd(0.0), 0.0);
    ARIADNE_TESTING_EXPECT_EXCEPTION(sqrt_rnd(-1.0));
    ARIADNE_TESTING_PROVE(std::isnan(exp_rnd(nan)));
    ARIADNE_TESTING_PROVE(std::isinf(exp_rnd(infinity_value)));
    ARIADNE_TESTING_EXPECT_EQUAL(exp_rnd(-infinity_value), 0.0);
    ARIADNE_TESTING_PROVE(std::isinf(log_rnd(0.0)));
    ARIADNE_TESTING_PROVE(std::signbit(log_rnd(0.0)));
    ARIADNE_TESTING_EXPECT_EXCEPTION(log_rnd(-1.0));
    ARIADNE_TESTING_EXPECT_EXCEPTION(atan_rnd_series(0.5));

    set_builtin_rounding_toward_zero();
    ARIADNE_TESTING_EXPECT_NO_THROW(pi_rnd());
    ARIADNE_TESTING_EXPECT_NO_THROW(pi_opp());
    set_builtin_rounding_to_nearest();

    const double sin_inputs[] = {-4.0, -2.8, -2.0, -1.2, -0.5, 0.1, 1.0, 1.7, 2.5, 4.0};
    for (double x: sin_inputs) {
        ARIADNE_TESTING_PROVE(std::abs(sin_rnd(x) - std::sin(x)) < 1e-12);
    }
    ARIADNE_TESTING_PROVE(std::isnan(sin_rnd(infinity_value)));

    ARIADNE_TESTING_PROVE(std::abs(cos_rnd(0.1) - std::cos(0.1)) < 1e-12);
    ARIADNE_TESTING_PROVE(std::isnan(cos_rnd(infinity_value)));

    ARIADNE_TESTING_PROVE(std::abs(tan_rnd(-4.0) - std::tan(-4.0)) < 1e-11);
    ARIADNE_TESTING_PROVE(std::isnan(tan_rnd(infinity_value)));

    set_builtin_rounding_upward();
    const double positive_atan_upper = atan_rnd(1.0);
    set_builtin_rounding_downward();
    ARIADNE_TESTING_EXPECT_EQUAL(atan_rnd(-1.0), -positive_atan_upper);
    ARIADNE_TESTING_EXPECT_EQUAL(get_builtin_rounding_mode(), ROUND_DOWNWARD);
    set_builtin_rounding_to_nearest();
    const double positive_atan_nearest = atan_rnd(1.0);
    ARIADNE_TESTING_EXPECT_EQUAL(atan_rnd(-1.0), -positive_atan_nearest);
    ARIADNE_TESTING_EXPECT_EQUAL(get_builtin_rounding_mode(), ROUND_TO_NEAREST);
    set_builtin_rounding_toward_zero();
    ARIADNE_TESTING_EXPECT_NO_THROW(atan_rnd(-0.5));
    set_builtin_rounding_to_nearest();
}

// D46: exact FloatMP -> Dyadic conversion without mpf_t intermediary.
Void TestFloatStandalone::test_floatmp_exact_dyadic_export() {
    const auto precision = MultiplePrecision(256_bits);
    for (unsigned width: {1u, 53u, 127u, 128u, 191u}) {
        const BigUnsigned magnitude = add(
            shift_left(BigUnsigned(1u), width - 1u), BigUnsigned(13u));
        for (unsigned denominator_exponent: {0u, 1u, 7u, 63u, 127u}) {
            for (bool negative: {false, true}) {
                const Integer coefficient = Integer::from_magnitude(
                    magnitude, negative);
                const Dyadic source(coefficient, denominator_exponent);
                const FloatMP exact(source, precision);
                const Dyadic restored = exact.operator Dyadic();
                const Dyadic constructed(exact);
                ARIADNE_TESTING_EXPECT_EQUAL(Rational(constructed), Rational(source));
                ARIADNE_TESTING_EXPECT_EQUAL(Rational(restored), Rational(source));
                ARIADNE_TESTING_EXPECT_EQUAL(Rational(restored),
                                             static_cast<Rational>(exact));
            }
        }
    }
    ARIADNE_TESTING_PROVE(is_nan(static_cast<Dyadic>(
        FloatMP::nan(precision))));
    ARIADNE_TESTING_PROVE(is_inf(static_cast<Dyadic>(
        FloatMP::inf(Sign::POSITIVE, precision))));
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Dyadic>(FloatMP(0, precision)), Dyadic(0));
    const FloatMP imported_zero(Dyadic(0), precision);
    ARIADNE_TESTING_PROVE(imported_zero.is_zero() && !imported_zero.negative());
    ARIADNE_TESTING_EXPECT_EQUAL(imported_zero.precision(), precision);
    ARIADNE_TESTING_PROVE(is_nan(FloatMP::nan(precision).operator Dyadic()));
    for (bool negative: {false, true}) {
        const auto infinite = FloatMP::infinity(256u, negative).operator Dyadic();
        ARIADNE_TESTING_PROVE(is_inf(infinite));
        ARIADNE_TESTING_EXPECT_EQUAL(std::signbit(infinite.get_d()), negative);
        const FloatMP zero = FloatMP::zero(256u, negative);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.operator Dyadic(), Dyadic(0));
        ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(zero), Integer(0));
    }
    const FloatMP positive_scale(TwoExp(512), precision);
    ARIADNE_TESTING_EXPECT_EQUAL(positive_scale.operator Dyadic(), Dyadic(TwoExp(512)));
}

// Native-storage regression uses exact binary significand/exponent facts,
// not another floating implementation or GMP as the test oracle.
// Frozen mathematical expectations for direct native ratio rounding.
// In particular, the huge common factor exercises a non-reduced
// numerator/denominator without constructing a canonical Rational.
Void TestFloatStandalone::test_floatmp_native_ratio_rounding() {
    const MultiplePrecision p(7_bits);
    const auto nearest = FloatMP::ROUND_TO_NEAREST;
    const auto round_up = FloatMP::ROUND_UPWARD;
    const auto round_down = FloatMP::ROUND_DOWNWARD;
    const FloatMP thirds = FloatMP::from_ratio(Integer(1), Integer(3), nearest, p);
    const FloatMP thirds_up = FloatMP::from_ratio(Integer(1), Integer(3), round_up, p);
    const FloatMP negative_thirds = FloatMP::from_ratio(Integer(-1), Integer(3), round_down, p);
    const FloatMP negative_denominator = FloatMP::from_ratio(
        Integer(1), Integer(-3), round_up, p);
    ARIADNE_TESTING_PROVE(compare(thirds.significand(), BigUnsigned(85u)) == 0);
    ARIADNE_TESTING_PROVE(compare(thirds_up.significand(), BigUnsigned(86u)) == 0);
    ARIADNE_TESTING_PROVE(compare(negative_thirds.significand(), BigUnsigned(86u)) == 0);
    ARIADNE_TESTING_PROVE(compare(negative_denominator.significand(), BigUnsigned(85u)) == 0);
    ARIADNE_TESTING_PROVE(thirds.exponent() == -8);
    ARIADNE_TESTING_PROVE(thirds_up.exponent() == -8);
    ARIADNE_TESTING_PROVE(negative_thirds.exponent() == -8);
    ARIADNE_TESTING_PROVE(!thirds.negative() && !thirds_up.negative());
    ARIADNE_TESTING_PROVE(negative_thirds.negative() && negative_denominator.negative());

    const BigUnsigned common = shift_left(BigUnsigned(1u), 256u);
    const Integer numerator = Integer::from_magnitude(common, false);
    const Integer denominator = Integer::from_magnitude(
        mul(common, BigUnsigned(3u)), false);
    const FloatMP nonreduced = FloatMP::from_ratio(numerator, denominator, nearest, p);
    ARIADNE_TESTING_PROVE(compare(nonreduced.significand(), BigUnsigned(85u)) == 0);
    ARIADNE_TESTING_PROVE(nonreduced.exponent() == -8);
    const FloatMP exact = FloatMP::from_ratio(Integer(5), Integer(8), nearest, p);
    ARIADNE_TESTING_PROVE(compare(exact.significand(), BigUnsigned(80u)) == 0);
    ARIADNE_TESTING_PROVE(exact.exponent() == -7);

    bool threw = false;
    try {
        (void)FloatMP::from_ratio(Integer(1), Integer(0), nearest, p);
    } catch (const std::domain_error&) {
        threw = true;
    }
    ARIADNE_TESTING_PROVE(threw);
}

// Decimal-format oracle: exact binary rationals with frozen expected
// strings. No GMP or other floating implementation generates the answers.
Void TestFloatStandalone::test_native_decimal_format() {
    const MultiplePrecision precision(53_bits);
    const FloatMP one_eighth(Rational(Integer(1), Integer(8)),
                             FloatMP::ROUND_TO_NEAREST, precision);
    const FloatMP negative_eighth(Rational(Integer(-1), Integer(8)),
                                  FloatMP::ROUND_TO_NEAREST, precision);
    const FloatMP three_eighths(Rational(Integer(3), Integer(8)),
                                FloatMP::ROUND_TO_NEAREST, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(print(one_eighth, DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("0.12"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(one_eighth, DecimalPlaces(2u),
                                       FloatMP::ROUND_UPWARD),
                                 String("0.13"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(one_eighth, DecimalPlaces(3u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("0.125"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(negative_eighth, DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("-0.12"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(negative_eighth, DecimalPlaces(2u),
                                       FloatMP::ROUND_DOWNWARD),
                                 String("-0.13"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(three_eighths, DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("0.38"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(three_eighths, DecimalPlaces(2u),
                                       FloatMP::ROUND_TOWARD_ZERO),
                                 String("0.37"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(FloatMP(2, precision), DecimalPlaces(0u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("2."));
    ARIADNE_TESTING_EXPECT_EQUAL(print(FloatMP::zero(53u, true), DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("-0.00"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(FloatMP::infinity(53u, true), DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("-inf"));
    ARIADNE_TESTING_EXPECT_EQUAL(print(FloatMP::nan(53u), DecimalPlaces(2u),
                                       FloatMP::ROUND_TO_NEAREST),
                                 String("nan"));

    // The separate binary64 formatter also preserves exact halfway
    // rounding and the signed-zero payload.
    StringStream dp_nearest_stream, dp_upward_stream, dp_tie_stream, dp_zero_stream;
    write(dp_nearest_stream, FloatDP(ExactDouble(0.125), dp), DecimalPlaces(2u), FloatDP::ROUND_TO_NEAREST);
    write(dp_upward_stream, FloatDP(ExactDouble(0.125), dp), DecimalPlaces(2u), FloatDP::ROUND_UPWARD);
    write(dp_tie_stream, FloatDP(ExactDouble(0.375), dp), DecimalPlaces(2u), FloatDP::ROUND_TO_NEAREST);
    write(dp_zero_stream, FloatDP(ExactDouble(-0.0), dp), DecimalPlaces(2u), FloatDP::ROUND_TO_NEAREST);
    ARIADNE_TESTING_EXPECT_EQUAL(dp_nearest_stream.str(), String("0.12"));
    ARIADNE_TESTING_EXPECT_EQUAL(dp_upward_stream.str(), String("0.13"));
    ARIADNE_TESTING_EXPECT_EQUAL(dp_tie_stream.str(), String("0.38"));
    ARIADNE_TESTING_EXPECT_EQUAL(dp_zero_stream.str(), String("-0.00"));
    for (auto value: {FloatDP::nan(dp), FloatDP::inf(Sign::POSITIVE, dp),
                      FloatDP::inf(Sign::NEGATIVE, dp)}) {
        StringStream stream;
        write(stream, value, DecimalPlaces(2u), FloatDP::ROUND_TO_NEAREST);
        const String expected = is_nan(value) ? String("nan") : value.get_d() < 0.0 ? String("-inf")
                                                                                    : String("inf");
        ARIADNE_TESTING_EXPECT_EQUAL(stream.str(), expected);
    }
    const auto old_mode = FloatDP::get_rounding_mode();
    FloatDP::set_rounding_to_nearest();
    const FloatDP zero(ExactDouble(-0.0), dp);
    ARIADNE_TESTING_PROVE(std::signbit(tanh(CurrentRoundingMode{}, zero).get_d()));
    FloatDP::set_rounding_mode(old_mode);
}

Void TestFloatStandalone::test_floatmp_native_significand_storage() {
    for (std::size_t bits: {7u, 53u, 128u, 256u}) {
        const MultiplePrecision precision(bits);
        const BigUnsigned leading = shift_left(BigUnsigned(1u), bits - 1u);
        const BigUnsigned all_ones = sub(shift_left(BigUnsigned(1u), bits),
                                         BigUnsigned(1u));
        const FloatMP one(std::int64_t{1}, precision);
        const FloatMP negative_one(std::int64_t{-1}, precision);
        ARIADNE_TESTING_PROVE(compare(one.significand(), leading) == 0);
        ARIADNE_TESTING_PROVE(compare(negative_one.significand(), leading) == 0);
        ARIADNE_TESTING_PROVE(!one.negative() && negative_one.negative());
        ARIADNE_TESTING_PROVE(one.exponent() == -static_cast<std::int64_t>(bits - 1u));
        ARIADNE_TESTING_PROVE(negative_one.exponent() == one.exponent());
        ARIADNE_TESTING_EXPECT_EQUAL(one.get_d(), 1.0);
        ARIADNE_TESTING_EXPECT_EQUAL(negative_one.get_d(), -1.0);

        // Immediately below +1 and immediately above -1, the p-bit
        // significand wraps to 2^p-1 with the exponent decremented.
        const FloatMP before_one = next(RoundDownward{}, one);
        const FloatMP after_negative_one = next(RoundUpward{}, negative_one);
        ARIADNE_TESTING_PROVE(compare(before_one.significand(), all_ones) == 0);
        ARIADNE_TESTING_PROVE(compare(after_negative_one.significand(), all_ones) == 0);
        ARIADNE_TESTING_PROVE(before_one.exponent() == one.exponent() - 1);
        ARIADNE_TESTING_PROVE(after_negative_one.exponent() == one.exponent() - 1);

        const FloatMP after_one = next(RoundUpward{}, one);
        const FloatMP before_negative_one = next(RoundDownward{}, negative_one);
        const BigUnsigned incremented = add(leading, BigUnsigned(1u));
        ARIADNE_TESTING_PROVE(compare(after_one.significand(), incremented) == 0);
        ARIADNE_TESTING_PROVE(compare(before_negative_one.significand(), incremented) == 0);
        ARIADNE_TESTING_PROVE(after_one.exponent() == one.exponent());
        ARIADNE_TESTING_PROVE(before_negative_one.exponent() == one.exponent());

        // Storage copy/assignment and canonical signed zero are explicit.
        FloatMP copied = one;
        ARIADNE_TESTING_PROVE(compare(copied.significand(), leading) == 0);
        copied = negative_one;
        ARIADNE_TESTING_PROVE(copied.negative());
        ARIADNE_TESTING_PROVE(compare(copied.significand(), leading) == 0);
        const FloatMP negative_zero = FloatMP::zero(
            static_cast<unsigned long>(bits), true);
        ARIADNE_TESTING_PROVE(negative_zero.is_zero() && negative_zero.negative());
        ARIADNE_TESTING_PROVE(negative_zero.significand().is_zero());

        const FloatMP smallest = FloatMP::min(precision);
        const FloatMP largest = FloatMP::max(precision);
        ARIADNE_TESTING_PROVE(compare(smallest.significand(), leading) == 0);
        ARIADNE_TESTING_PROVE(compare(largest.significand(), all_ones) == 0);
        ARIADNE_TESTING_PROVE(smallest.exponent() ==
                              std::numeric_limits<FloatMP::Exponent>::min());
        ARIADNE_TESTING_PROVE(largest.exponent() ==
                              std::numeric_limits<FloatMP::Exponent>::max());
    }
}

// A failed explicitly rounded operation must preserve its caller's mode.
void TestFloatStandalone::test_floatdp_rounding_exception_safety() {
    RoundingSession<FloatDP> restore;
    for (auto mode: {FloatDP::ROUND_DOWNWARD, FloatDP::ROUND_TO_NEAREST}) {
        restore.set(mode);
        ARIADNE_TESTING_EXPECT_EXCEPTION(log(FloatDP::ROUND_UPWARD, FloatDP(-0.5_x, dp)));
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), mode);
        restore.set(FloatDP::ROUND_UPWARD);
        restore.set(mode);
        ARIADNE_TESTING_EXPECT_EXCEPTION(pow(FloatDP::ROUND_UPWARD, FloatDP(0, dp), Int(-1)));
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), mode);
        restore.set(FloatDP::ROUND_UPWARD);
    }
}

// Invalid raw mode integers must be rejected before touching the hardware.
void TestFloatStandalone::test_floatdp_rounding_mode_contract() {
    const auto initial = FloatDP::get_rounding_mode();
    const auto invalid = std::numeric_limits<FloatDP::RoundingModeType>::max();
    ARIADNE_TESTING_EXPECT_EXCEPTION(FloatDP::set_rounding_mode(invalid));
    ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
    ARIADNE_TESTING_EXPECT_EXCEPTION(sin(invalid, FloatDP(0.5_x, dp)));
    ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
    ARIADNE_TESTING_EXPECT_EXCEPTION(cos(invalid, FloatDP(2, dp)));
    ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
}

// Public FloatDP cases left uncovered by the existing directed-rounding
// tests: signed rational fallback and the natural-exponent dispatch.
void TestFloatStandalone::test_floatdp_rounding_fallbacks() {
    const auto saved = FloatDP::get_rounding_mode();
    const FloatDP base_value(2, dp);
    // The Nat overload must not dispatch every request as downward/upward.
    ARIADNE_TESTING_EXPECT_EQUAL(
        pow(FloatDP::ROUND_TO_NEAREST, base_value, Nat(3u)), FloatDP(8, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(
        pow(FloatDP::ROUND_TOWARD_ZERO, base_value, Nat(3u)), FloatDP(8, dp));

    // This exact rational is immediately below -1/2, but conversion by
    // truncation toward zero yields -1/2. Its 202-bit denominator makes
    // the short native-rational converter decline the input, so the
    // general directed-conversion path must step one binary64 ULP down.
    const Integer scale = pow(Integer(2), Nat(201u));
    const Rational below_negative_half(-scale - Integer(1), Integer(2) * scale);
    const FloatDP directed_value(below_negative_half, FloatDP::ROUND_DOWNWARD, dp);
    ARIADNE_TESTING_EXPECT_EQUAL(
        directed_value.get_d(), std::nextafter(-0.5, -std::numeric_limits<double>::infinity()));
    ARIADNE_TESTING_EXPECT_EQUAL(
        FloatDP::get_rounding_mode(), saved);
}

// Exact dyadic results distinguish each certified-kernel fallback.
void TestFloatStandalone::test_floatdp_certificate_boundaries() {
    RoundingSession<FloatDP> session;
    session.set(FloatDP::ROUND_TO_NEAREST);
    const auto value = [](double d) { return FloatDP(ExactDouble(d), dp); };
    for (auto mode: {FloatDP::ROUND_DOWNWARD, FloatDP::ROUND_UPWARD}) {
        // Exact product cancellation leaves a normal residual below 2^-400.
        ARIADNE_TESTING_EXPECT_EQUAL(
            fma(mode, value(0x1.0000000000001p-200), value(0x1.ffffffffffffep-201), value(-0x1p-400)),
            value(-0x1p-504));
        // Result and addend have equal signs but differ by a factor of four.
        ARIADNE_TESTING_EXPECT_EQUAL(
            fma(mode, value(1.0), value(-0.75), value(1.0)), value(0.25));
        // The separate product overflows; the fused exact result is finite.
        ARIADNE_TESTING_EXPECT_EQUAL(
            fma(mode, value(0x1p600), value(0x1p424), value(-0x1p1023)), value(0x1p1023));
        ARIADNE_TESTING_EXPECT_EQUAL(pow(mode, value(2.0), Nat(17u)), value(0x1p17));
        ARIADNE_TESTING_PROVE(is_inf(pow(mode, FloatDP::inf(Sign::POSITIVE, dp), Nat(3u))));
    }
    ARIADNE_TESTING_EXPECT_EQUAL(Detail::checked_unsigned_add(1u, 2u, "precision"), 3u);
    ARIADNE_TESTING_EXPECT_EXCEPTION(Detail::checked_unsigned_add(
        std::numeric_limits<unsigned>::max(), 1u, "precision"));
    // e^-700 is small enough to require more than the initial 128-bit
    // absolute enclosure. The exact activations are positive and <2^-1000.
    for (auto mode: {FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                     FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO}) {
        // Independent Decimal exp/log evaluation at 500 and 1000 decimal
        // digits gives these adjacent exact binary64 rounding results.
        const auto expected = value(mode == FloatDP::ROUND_UPWARD
                                        ? 0x1.14f2b0fb93080p-1010
                                        : 0x1.14f2b0fb9307fp-1010);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(mode, value(-700.0)), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(mode, value(-700.0)), expected);
    }
}

void TestFloatStandalone::test_floatmp_certificate_boundaries() {
    const MultiplePrecision precision(53u);
    const FloatMP one_value(1, precision);
    // A zero addend declines the one-word FMA kernel. With opposite signs
    // and equal leading widths, compare the full magnitudes as well.
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, one_value, one_value, FloatMP(0, precision)), one_value);
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, one_value, one_value, FloatMP(-1.5_x, precision)),
                                 FloatMP(-0.5_x, precision));
    // The hardware sqrt candidate is valid under every ambient mode;
    // the requested FloatMP mode controls the final exact rounding.
    RoundingSession<FloatDP> session;
    for (auto ambient: {FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                        FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO}) {
        auto ambient_scope = ctx().scope("ambient binary64 mode", static_cast<unsigned>(ambient));
        session.set(ambient);
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            auto requested_scope = ctx().scope("requested FloatMP mode", static_cast<unsigned>(mode.value()));
            const auto expected = FloatMP(ExactDouble(
                                              mode == FloatMP::ROUND_TO_NEAREST || mode == FloatMP::ROUND_UPWARD
                                                  ? 0x1.6a09e667f3bcdp0
                                                  : 0x1.6a09e667f3bccp0),
                                          precision);
            ARIADNE_TESTING_EXPECT_EQUAL(sqrt(mode, FloatMP(2, precision)), expected);
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), ambient);
        }
    }
    // At p=32, B=64: slopes below 1 occupy one limb, but exp(1/2)'s
    // endpoint occupies two. Both signs of the smallest near-half offset
    // exercise the boundary between these representations. Frozen answers
    // were independently checked with Decimal at 150 and 300 digits.
    const MultiplePrecision short_precision(32u);
    const FloatMP above(ExactDouble(0x1.00000002p-1), short_precision);
    const FloatMP below(ExactDouble(0x1.fffffffep-2), short_precision);
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        auto requested_scope = ctx().scope("requested FloatMP mode", static_cast<unsigned>(mode.value()));
        const auto upper_answer = FloatMP(ExactDouble(mode == FloatMP::ROUND_UPWARD
                                                          ? 0xec9a9ebdp-33
                                                          : 0xec9a9ebcp-33),
                                          short_precision);
        const auto lower_answer = FloatMP(ExactDouble(mode == FloatMP::ROUND_DOWNWARD ||
                                                              mode == FloatMP::ROUND_TOWARD_ZERO
                                                          ? 0xec9a9eb9p-33
                                                          : 0xec9a9ebap-33),
                                          short_precision);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(mode, above), upper_answer);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(mode, below), lower_answer);
        const auto exponential_answer = FloatMP(ExactDouble(mode == FloatMP::ROUND_DOWNWARD ||
                                                                    mode == FloatMP::ROUND_TOWARD_ZERO
                                                                ? 0xd3094c70p-31
                                                                : 0xd3094c71p-31),
                                                short_precision);
        ARIADNE_TESTING_EXPECT_EQUAL(exp(mode, FloatMP(0.5_x, short_precision)), exponential_answer);
        // Minimal signed exponent also checks LLP64 platforms, where
        // unsigned long cannot hold its magnitude.
        const auto least = FloatMP::min(precision);
        const auto sigmoid_positive = FloatMP(ExactDouble(mode == FloatMP::ROUND_UPWARD
                                                              ? 0x1.0000000000001p-1
                                                              : 0.5),
                                              precision);
        const auto sigmoid_negative = FloatMP(ExactDouble(mode == FloatMP::ROUND_DOWNWARD ||
                                                                  mode == FloatMP::ROUND_TOWARD_ZERO
                                                              ? 0x1.fffffffffffffp-2
                                                              : 0.5),
                                              precision);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(mode, least), sigmoid_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(mode, neg(least)), sigmoid_negative);
        const auto tiny_logarithm = FloatMP(ExactDouble(mode == FloatMP::ROUND_UPWARD
                                                            ? 0x1.62e42fefa39f0p-1
                                                            : 0x1.62e42fefa39efp-1),
                                            precision);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(mode, least), tiny_logarithm);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(mode, neg(least)), tiny_logarithm);
        // These exponents lie on either side of the tiny-input enclosure
        // cutoff, and far beyond practical exact rational import.
        for (Int shift: {Int(-100), Int(-102), Int(-1000000)}) {
            auto exponent_scope = ctx().scope("tiny input exponent", shift);
            const auto tiny_value = shft(one_value, shift);
            const auto logarithm_answer = FloatMP(ExactDouble(mode == FloatMP::ROUND_UPWARD
                                                                  ? 0x1.62e42fefa39f0p-1
                                                                  : 0x1.62e42fefa39efp-1),
                                                  precision);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(mode, tiny_value), logarithm_answer);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(mode, neg(tiny_value)), logarithm_answer);
        }
    }
    // At p=2, sigmoid(1) is in (2/3,3/4), above the nearest midpoint.
    const MultiplePrecision coarse_precision(2u);
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, FloatMP(1, coarse_precision)), FloatMP(0.75_x, coarse_precision));
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(FloatMP::ROUND_TOWARD_ZERO, neg(shft(one_value, Int(-200)))),
                                 FloatMP(ExactDouble(0x1.fffffffffffffp-2), precision));
}

void TestFloatStandalone::test_floatdp_sine_outside_certificate() {
    const auto initial = FloatDP::get_rounding_mode();
    const FloatDP input(0.75_x, dp);
    for (auto mode: {FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                     FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO}) {
        const auto sine_value = sin(mode, input);
        // For 0<x<1, x-x^3/6 < sin(x) < x. Both bounds are exact dyadics.
        ARIADNE_TESTING_PROVE(sine_value > FloatDP(0.6796875_x, dp));
        ARIADNE_TESTING_PROVE(sine_value < input);
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
    }
}

void TestFloatStandalone::test_floatdp_displaced_trigonometric_enclosures() {
    // Exact binary64 neighbours of the mathematical values, independently
    // certified by the alternating rational Taylor sums of orders 35 and 36
    // (term indices 0..35 and 0..36, including the constant/linear term).
    // No FloatDP or FloatMP transcendental evaluation is used as the oracle.
    const auto initial = FloatDP::get_rounding_mode();
    const auto check_cosine = [&](ExactDouble input, ExactDouble lower, ExactDouble upper) {
        const FloatDP x(input, dp), lo(lower, dp), hi(upper, dp);
        for (const auto& argument: {x, neg(x)}) {
            ARIADNE_TESTING_PROVE(cos(down, argument) <= lo);
            ARIADNE_TESTING_PROVE(cos(up, argument) >= hi);
            const auto enclosure = cos(FloatDPBounds(argument));
            ARIADNE_TESTING_PROVE(enclosure.lower_raw() <= lo);
            ARIADNE_TESTING_PROVE(enclosure.upper_raw() >= hi);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
    };
    check_cosine(0x1.36f0255dde974p+1_x, -0x1.837b9dddc1eafp-1_x, -0x1.837b9dddc1eaep-1_x);
    check_cosine(0x1.36f0255dde973p+1_x, -0x1.837b9dddc1eadp-1_x, -0x1.837b9dddc1eacp-1_x);
    check_cosine(2.5_x, -0x1.9a2f7ef858b7ep-1_x, -0x1.9a2f7ef858b7dp-1_x);

    // sin(4) reduces to cos(4-pi/2); the old lower cosine endpoint
    // was greater than the mathematical sine despite outward interval
    // subtraction. This is the Algebra EOP-31 singleton regression.
    const auto enclosure = sin(FloatDPBounds(4, dp));
    ARIADNE_TESTING_PROVE(enclosure.lower_raw() <= FloatDP(-0x1.837b9dddc1eafp-1_x, dp));
    ARIADNE_TESTING_PROVE(enclosure.upper_raw() >= FloatDP(-0x1.837b9dddc1eaep-1_x, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), initial);
}

void TestFloatStandalone::test_floatdp_unary_wrappers() {
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/floatdp_wrappers.tsv");
    if (!data)
        throw std::runtime_error("Missing floatdp_wrappers.tsv");
    std::string line;
    std::set<std::uint64_t> inputs;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        std::uint64_t input, zero, positive, negative, half;
        std::string extra;
        if (!(fields >> std::hex >> input >> zero >> positive >> negative >> half) || (fields >> extra) || !inputs.insert(input).second)
            throw std::runtime_error("Malformed floatdp_wrappers.tsv");
        const ExactDouble source(std::bit_cast<double>(input));
        for (auto mode: {ROUND_TO_NEAREST, ROUND_DOWNWARD, ROUND_UPWARD, ROUND_TOWARD_ZERO}) {
            const FloatDP x(source, mode, dp);
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(nul(mode, x).get_d()), zero);
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(pos(mode, x).get_d()), positive);
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(neg(mode, x).get_d()), negative);
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(hlf(mode, x).get_d()), half);
        }
    }
    if (inputs.size() != 8u)
        throw std::runtime_error("Incomplete floatdp_wrappers.tsv");
}

void TestFloatStandalone::test_floatmp_minmax_oracle() {
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/floatmp_minmax.tsv");
    if (!data)
        throw std::runtime_error("Missing floatmp_minmax.tsv");
    std::string line;
    std::set<unsigned> ids;
    const auto saved = FloatMP::get_rounding_mode();
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        unsigned id, ap, bp, p;
        int negative;
        char mode, kind;
        std::string op, a, b, n, d, extra;
        if (!(fields >> id >> op >> mode >> ap >> a >> bp >> b >> p >> kind >> n >> d >> negative) || (fields >> extra) || !ids.insert(id).second)
            throw std::runtime_error("Malformed floatmp_minmax.tsv");
        const auto rounding = mode == 'N' ? FloatMP::ROUND_TO_NEAREST : mode == 'D' ? FloatMP::ROUND_DOWNWARD
                                                                  : mode == 'U'     ? FloatMP::ROUND_UPWARD
                                                                                    : FloatMP::ROUND_TOWARD_ZERO;
        const auto input = [](const std::string& source, unsigned bits) {
            const MultiplePrecision precision(static_cast<std::size_t>(bits));
            if (source == "nan")
                return FloatMP::nan(precision);
            if (source == "inf" || source == "-inf")
                return FloatMP::inf(source[0] == '-' ? Sign::NEGATIVE : Sign::POSITIVE, precision);
            if (source == "+0" || source == "-0")
                return FloatMP::zero(static_cast<unsigned long>(bits), source[0] == '-');
            return FloatMP(Rational(String(source)), FloatMP::ROUND_TO_NEAREST, precision);
        };
        const FloatMP left = input(a, ap), right = input(b, bp);
        const FloatMP actual = op == "min" ? min(rounding, left, right) : max(rounding, left, right);
        ARIADNE_TESTING_NOTE("FloatMP min/max oracle row " << id);
        ARIADNE_TESTING_EXPECT_EQUAL(actual.precision().bits(), static_cast<std::size_t>(p));
        ARIADNE_TESTING_PROVE(FloatMP::get_rounding_mode() == saved);
        if (kind == 'N') {
            ARIADNE_TESTING_PROVE(actual.kind() == FloatMP::Kind::NaN);
            ARIADNE_TESTING_PROVE(is_nan(actual));
        } else if (kind == 'I') {
            ARIADNE_TESTING_PROVE(actual.kind() == FloatMP::Kind::Infinity);
            ARIADNE_TESTING_PROVE(is_inf(actual));
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), negative != 0);
        } else if (kind == 'F') {
            ARIADNE_TESTING_PROVE(actual.kind() == FloatMP::Kind::Finite);
            ARIADNE_TESTING_PROVE(is_finite(actual));
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(actual), (Rational(Integer(String(n)), Integer(String(d)))));
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), negative != 0);
        } else
            throw std::runtime_error("Unknown FloatMP min/max actual kind");
    }
    if (ids.size() != 648u || *ids.begin() != 0u || *ids.rbegin() != 647u)
        throw std::runtime_error("Incomplete floatmp_minmax.tsv");
}

void TestFloatStandalone::test_floatmp_construction_oracle() {
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/floatmp_construction.tsv");
    if (!data)
        throw std::runtime_error("Missing floatmp_construction.tsv");
    std::string line;
    std::set<unsigned> ids;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        unsigned id, bits;
        int n, d;
        std::string en, ed, extra;
        if (!(fields >> id >> n >> d >> bits >> en >> ed) || (fields >> extra) || !ids.insert(id).second)
            throw std::runtime_error("Malformed floatmp_construction.tsv");
        const MultiplePrecision precision(static_cast<std::size_t>(bits));
        const Rational expected{Integer(String(en)), Integer(String(ed))};
        ARIADNE_TESTING_NOTE("FloatMP construction oracle row " << id);
        const FloatMP from_rational(Rational(n, d), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(from_rational), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(from_rational.precision(), precision);
        const FloatMP empty(precision);
        ARIADNE_TESTING_PROVE(empty.is_zero() && !empty.negative());
        if (d == 1) {
            const FloatMP from_integer(Integer(n), precision);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(from_integer), expected);
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(FloatMP(n, mode, precision)), expected);
                if (n >= 0) {
                    const auto natural = static_cast<unsigned>(n);
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(FloatMP(natural, mode, precision)), expected);
                }
            }
        }
        FloatMP self_move = from_rational;
        auto* alias = &self_move;
        self_move = std::move(*alias);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(self_move), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(self_move.precision(), precision);
    }
    if (ids.size() != 42u || *ids.begin() != 0u || *ids.rbegin() != 41u)
        throw std::runtime_error("Incomplete floatmp_construction.tsv");
}

void TestFloatStandalone::test_floatmp_precision_contracts() {
    const MultiplePrecision low(2u), high(7u);
    ARIADNE_TESTING_PROVE(low < high && !(high < low));
    ARIADNE_TESTING_PROVE(high > low && !(low > high));
    ARIADNE_TESTING_PROVE(high >= low && low >= low && !(low >= high));
    ARIADNE_TESTING_EXPECT_EQUAL(max(low, high), high);
    ARIADNE_TESTING_EXPECT_EQUAL(max(high, low), high);
    std::ostringstream rendered;
    rendered << high;
    ARIADNE_TESTING_EXPECT_EQUAL(rendered.str(), std::string("mp(7)"));
    ARIADNE_TESTING_EXPECT_EXCEPTION(FloatMP(0ul));
    ARIADNE_TESTING_EXPECT_EXCEPTION(FloatMP(1ul));
    ARIADNE_TESTING_EXPECT_EXCEPTION((FloatMP(MultiplePrecision(1u))));
    if constexpr (std::numeric_limits<unsigned long>::digits > std::numeric_limits<FloatMP::Exponent>::digits) {
        ARIADNE_TESTING_EXPECT_EXCEPTION(static_cast<void>(FloatMP(std::numeric_limits<unsigned long>::max())));
    }
    ARIADNE_TESTING_EXPECT_EQUAL(floatmp_exponent_from_bit_length(0u), std::int64_t(0));
    if constexpr (std::numeric_limits<std::size_t>::digits > std::numeric_limits<std::int64_t>::digits) {
        const auto boundary = static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max());
        ARIADNE_TESTING_EXPECT_EQUAL(floatmp_exponent_from_bit_length(boundary), std::numeric_limits<std::int64_t>::max());
        ARIADNE_TESTING_EXPECT_EXCEPTION(floatmp_exponent_from_bit_length(boundary + 1u));
    }
}

void TestFloatStandalone::test_floatmp_exponent_limit_oracle() {
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/floatmp_exponent_limits.tsv");
    if (!data)
        throw std::runtime_error("Missing floatmp_exponent_limits.tsv");
    std::string line;
    std::set<unsigned> ids;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        unsigned id, bits;
        char mode;
        FloatMP::Exponent expected_exponent;
        std::string op, a, b, status, magnitude, extra;
        if (!(fields >> id >> op >> mode >> bits >> a >> b >> status >> magnitude >> expected_exponent) || (fields >> extra) || !ids.insert(id).second)
            throw std::runtime_error("Malformed floatmp_exponent_limits.tsv");
        const MultiplePrecision precision(static_cast<std::size_t>(bits));
        const auto input = [&](const std::string& token) {
            if (token == "min")
                return FloatMP::min(precision);
            if (token == "max")
                return FloatMP::max(precision);
            throw std::runtime_error("Unknown native exponent source");
        };
        const auto rounding = mode == 'N' ? FloatMP::ROUND_TO_NEAREST : mode == 'D' ? FloatMP::ROUND_DOWNWARD
                                                                  : mode == 'U'     ? FloatMP::ROUND_UPWARD
                                                                                    : FloatMP::ROUND_TOWARD_ZERO;
        const FloatMP left = input(a);
        bool overflow = false;
        ARIADNE_TESTING_NOTE("FloatMP exponent limit row " << id);
        try {
            const auto evaluate = [&]() {
                if (op == "shift")
                    return shft(left, static_cast<Int>(std::stoi(b)));
                const FloatMP right = input(b);
                if (op == "div")
                    return div(rounding, left, right);
                if (op == "mul")
                    return mul(rounding, left, right);
                throw std::runtime_error("Unknown native exponent operation");
            };
            const FloatMP actual = evaluate();
            ARIADNE_TESTING_EXPECT_EQUAL(status, std::string("finite"));
            ARIADNE_TESTING_PROVE(actual.kind() == FloatMP::Kind::Finite);
            ARIADNE_TESTING_PROVE(!actual.negative());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), precision);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.exponent(), expected_exponent);
            ARIADNE_TESTING_EXPECT_EQUAL(Integer::from_magnitude(actual.significand(), false), Integer(String(magnitude)));
        } catch (const std::overflow_error&) {
            overflow = true;
        }
        ARIADNE_TESTING_EXPECT_EQUAL(overflow, status == "overflow");
    }
    if (ids.size() != 76u || *ids.begin() != 0u || *ids.rbegin() != 75u)
        throw std::runtime_error("Incomplete floatmp_exponent_limits.tsv");
}

Void TestFloatStandalone::test_floatmp_special_arithmetic() {
    const auto old = FloatMP::get_rounding_mode();
    FloatMP::set_rounding_downward();
    const FloatMP::Rounding current(CurrentRoundingMode{});
    ARIADNE_TESTING_PROVE(current == FloatMP::ROUND_DOWNWARD);
    FloatMP::set_rounding_mode(old);
    const MultiplePrecision precision(128_bits);
    const FloatMP zero = FloatMP::zero(128u), one(1, precision), two_value(2, precision);
    const FloatMP pinf = FloatMP::infinity(128u), ninf = FloatMP::infinity(128u, true);
    const FloatMP nan = FloatMP::nan(128u);
    ARIADNE_TESTING_PROVE(is_nan(neg(nan)));
    ARIADNE_TESTING_PROVE(is_nan(add(near, nan, one)));
    ARIADNE_TESTING_PROVE(is_nan(add(near, one, nan)));
    ARIADNE_TESTING_PROVE(is_nan(add(near, pinf, ninf)));
    ARIADNE_TESTING_EXPECT_EQUAL(add(near, pinf, pinf), pinf);
    ARIADNE_TESTING_EXPECT_EQUAL(add(near, one, ninf), ninf);
    ARIADNE_TESTING_EXPECT_EQUAL(add(near, ninf, one), ninf);
    ARIADNE_TESTING_PROVE(is_nan(mul(near, nan, one)));
    ARIADNE_TESTING_PROVE(is_nan(mul(near, one, nan)));
    ARIADNE_TESTING_PROVE(is_nan(mul(near, zero, pinf)));
    ARIADNE_TESTING_PROVE(is_nan(mul(near, ninf, zero)));
    ARIADNE_TESTING_EXPECT_EQUAL(mul(near, one, ninf), ninf);
    ARIADNE_TESTING_EXPECT_EQUAL(mul(near, ninf, -one), pinf);
    ARIADNE_TESTING_PROVE(is_nan(div(near, nan, one)));
    ARIADNE_TESTING_PROVE(is_nan(div(near, one, nan)));
    ARIADNE_TESTING_PROVE(is_nan(div(near, zero, zero)));
    ARIADNE_TESTING_PROVE(is_nan(div(near, pinf, ninf)));
    ARIADNE_TESTING_EXPECT_EQUAL(div(near, ninf, one), ninf);
    ARIADNE_TESTING_EXPECT_EQUAL(div(near, -one, zero), ninf);
    ARIADNE_TESTING_PROVE(div(near, zero, -one).negative());
    ARIADNE_TESTING_PROVE(div(near, one, ninf).negative());
    ARIADNE_TESTING_PROVE(is_nan(fma(near, nan, one, one)));
    ARIADNE_TESTING_PROVE(is_nan(fma(near, one, nan, one)));
    ARIADNE_TESTING_PROVE(is_nan(fma(near, one, one, nan)));
    ARIADNE_TESTING_PROVE(is_nan(fma(near, zero, pinf, one)));
    ARIADNE_TESTING_PROVE(is_nan(fma(near, pinf, zero, one)));
    ARIADNE_TESTING_PROVE(is_nan(fma(near, pinf, one, ninf)));
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, pinf, one, pinf), pinf);
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, one, ninf, one), ninf);
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, one, one, ninf), ninf);
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, zero, one, two_value), two_value);
    ARIADNE_TESTING_EXPECT_EQUAL(fma(near, one, zero, two_value), two_value);
    for (auto value: {nan, pinf, ninf, FloatMP::zero(128u, true)}) {
        const FloatMP narrowed(value, near, MultiplePrecision(8_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(narrowed.precision(), MultiplePrecision(8_bits));
        ARIADNE_TESTING_PROVE(narrowed.is_nan() == value.is_nan());
        ARIADNE_TESTING_PROVE(narrowed.is_inf() == value.is_inf());
        ARIADNE_TESTING_PROVE(narrowed.negative() == value.negative());
        value.set_precision(precision); // unchanged precision is an explicit no-op.
        value.set_precision(MultiplePrecision(8_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(value.precision(), MultiplePrecision(8_bits));
        ARIADNE_TESTING_PROVE(value.is_nan() == narrowed.is_nan());
        ARIADNE_TESTING_PROVE(value.is_inf() == narrowed.is_inf());
        ARIADNE_TESTING_PROVE(value.negative() == narrowed.negative());
    }
    ARIADNE_TESTING_PROVE(is_nan(static_cast<Dyadic>(nan)));
    ARIADNE_TESTING_PROVE(is_inf(static_cast<Dyadic>(pinf)));
    ARIADNE_TESTING_PROVE(is_inf(static_cast<Dyadic>(ninf)));
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Dyadic>(zero), Dyadic(0));
    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Dyadic>(FloatMP(256, MultiplePrecision(8_bits))), Dyadic(256));
    ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(nan));
    ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(pinf));
    StringStream implicit_repr, explicit_repr;
    repr(implicit_repr, two_value);
    repr(explicit_repr, two_value, FloatMP::get_rounding_mode());
    ARIADNE_TESTING_EXPECT_EQUAL(implicit_repr.str(), explicit_repr.str());
    // Call the raw binary64 adapter, which is distinct from tagged tanh.
    ARIADNE_TESTING_EXPECT_EQUAL(tanh_rnd(FloatDP(0, dp)), FloatDP(0, dp));
}

// Exact small integers isolate precision selection from numerical rounding.
Void TestFloatStandalone::test_floatmp_mixed_precision_arithmetic() {
    for (auto sizes: {
             std::pair{  8u,  16u},
             std::pair{ 16u,   8u},
             std::pair{  8u,   8u},
             std::pair{  8u, 129u},
             std::pair{129u,   8u}
    }) {
        const MultiplePrecision pa(std::size_t{sizes.first});
        const MultiplePrecision pb(std::size_t{sizes.second});
        const MultiplePrecision expected(std::size_t{std::min(sizes.first, sizes.second)});
        const FloatMP a(2, pa), b(4, pb);
        const auto check = [&](const FloatMP& result, int value) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), expected);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(result), Rational(value));
        };
        check(add(near, a, b), 6);
        check(mul(near, a, b), 8);
        ARIADNE_TESTING_EXPECT_EQUAL(div(near, a, b).precision(), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(div(near, a, b)), Rational(1, 2));
        check(med(near, a, b), 3);
        check(rad(near, a, b), 1);
        for (std::size_t c_bits: {4u, 32u}) {
            const FloatMP c(1, MultiplePrecision(c_bits));
            const auto result = fma(near, a, b, c);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), MultiplePrecision(std::min(expected.bits(), c_bits)));
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(result), Rational(9));
        }
    }
    const FloatMP value_two(2, MultiplePrecision(8_bits));
    ARIADNE_TESTING_PROVE(value_two >= Rational(1));
    ARIADNE_TESTING_PROVE(value_two >= Rational(2));
    ARIADNE_TESTING_PROVE(!(value_two >= Rational(3)));
    ARIADNE_TESTING_PROVE(!(FloatMP::nan(8u) >= Rational(2)));
}

void TestFloatStandalone::test_floatmp_mixed_exact_comparisons() {
    const Rational third(1, 3);
    const Rational exact_zero(0);
    const Rational positive_unbounded = Rational::inf(Sign::POSITIVE);
    const Rational negative_unbounded = Rational::inf(Sign::NEGATIVE);
    const Rational unordered = Rational::nan();
    const auto check = [&](const FloatMP& x, const Rational& q, Comparison expected) {
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(x, q), expected);
        const auto reversed = expected == Comparison::LESS ? Comparison::GREATER : expected == Comparison::GREATER ? Comparison::LESS
                                                                                                                   : expected;
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(q, x), reversed);
    };
    for (unsigned bits: {2u, 53u, 65u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const auto smallest = FloatMP::min(p);
        const auto largest = FloatMP::max(p);
        check(smallest, third, Comparison::LESS);
        check(-smallest, -third, Comparison::GREATER);
        check(largest, third, Comparison::GREATER);
        check(-largest, -third, Comparison::LESS);
        check(smallest, -third, Comparison::GREATER);
        check(-smallest, third, Comparison::LESS);
        check(smallest, exact_zero, Comparison::GREATER);
        check(-largest, exact_zero, Comparison::LESS);
        check(largest, positive_unbounded, Comparison::LESS);
        check(-largest, negative_unbounded, Comparison::GREATER);
        check(smallest, unordered, Comparison::INCOMPARABLE);
        check(FloatMP::nan(p), third, Comparison::INCOMPARABLE);
        check(FloatMP::inf(p), positive_unbounded, Comparison::EQUAL);
        check(-FloatMP::inf(p), negative_unbounded, Comparison::EQUAL);
        check(FloatMP::zero(bits, true), exact_zero, Comparison::EQUAL);
        // FloatDP comparisons already delegate to the Rational overload.
        const FloatDP binary64_third(ExactDouble(1.0 / 3.0), dp);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(smallest, binary64_third), Comparison::LESS);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(binary64_third, largest), Comparison::LESS);
        // Exact finite Rational oracle, including equality, opposing
        // signs and close unequal cross products with equal bit widths.
        for (auto x: {FloatMP(Dyadic(3, 1u), p), FloatMP(Dyadic(3, 2u), p),
                      FloatMP(TwoExp(200), p), FloatMP(TwoExp(-200), p)}) {
            const Rational exact = static_cast<Rational>(x);
            for (const auto& q: {third, -third, exact, exact * Rational(3, 2),
                                 exact * Rational(2, 3), -exact}) {
                check(x, q, cmp(exact, q));
                check(-x, q, cmp(-exact, q));
            }
        }
        // Force nontrivial shifts on both sides at equal widths.
        const Integer large_integer = pow(Integer(2), Nat(257)) + Integer(1);
        const Rational wide_ratio(large_integer, large_integer - Integer(2));
        const FloatMP one(1, p);
        check(one, wide_ratio, Comparison::LESS);
        check(one, rec(wide_ratio), Comparison::GREATER);
        check(-one, -wide_ratio, Comparison::GREATER);
    }
}

void TestFloatStandalone::test_floatmp_mixed_binary_arithmetic() {
    for (unsigned bits: {2u, 53u, 65u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP smallest = FloatMP::min(p);
        const FloatMP largest = FloatMP::max(p);
        const FloatMP unit(1, p);
        const ExactDouble one64(1.0);
        const ExactDouble half64(0.5);
        const FloatDP dp_one(one64, dp);
        const FloatDP dp_half(half64, dp);
        const auto check_result = [&](const FloatMP& actual, const FloatMP& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), p);
            if (expected.is_nan()) {
                ARIADNE_TESTING_PROVE(actual.is_nan());
            } else {
                ARIADNE_TESTING_PROVE(actual == expected);
                ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
            }
        };
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            for (const auto& input: {smallest, -smallest, largest, -largest}) {
                check_result(mul(mode, input, one64), input);
                check_result(mul(mode, dp_one, input), input);
                check_result(div(mode, input, one64), input);
                check_result(div(mode, input, dp_one), input);
                check_result(add(mode, input, ExactDouble(0.0)), input);
                check_result(sub(mode, ExactDouble(0.0), input), -input);
            }
            check_result(mul(mode, largest, dp_half), shft(largest, Int(-1)));
            check_result(div(mode, smallest, half64), shft(smallest, Int(1)));
            check_result(div(mode, one64, smallest), pow(mode, smallest, Int(-1)));
            check_result(add(mode, smallest, dp_one),
                         mode == FloatMP::ROUND_UPWARD ? next(up, unit) : unit);
            check_result(sub(mode, dp_one, smallest),
                         mode == FloatMP::ROUND_DOWNWARD || mode == FloatMP::ROUND_TOWARD_ZERO
                             ? next(down, unit)
                             : unit);
            check_result(add(mode, largest, one64),
                         mode == FloatMP::ROUND_UPWARD ? FloatMP::inf(p) : largest);
            check_result(sub(mode, largest, dp_one),
                         mode == FloatMP::ROUND_DOWNWARD || mode == FloatMP::ROUND_TOWARD_ZERO
                             ? next(down, largest)
                             : largest);
            // Ordinary and special-value oracle: both operand orders,
            // both binary64 public types, no intermediate rounding.
            for (const auto& input: {FloatMP(Dyadic(3, 1u), p), FloatMP(Dyadic(-3, 2u), p),
                                     FloatMP::zero(bits, true), FloatMP::inf(p),
                                     -FloatMP::inf(p), FloatMP::nan(p)}) {
                const Rational xq = static_cast<Rational>(input);
                for (const auto& exact64: {ExactDouble(0.1), ExactDouble(-0.75),
                                           ExactDouble(-0.0), ExactDouble(0x1p-1074),
                                           ExactDouble(std::numeric_limits<double>::infinity())}) {
                    const Rational yq(exact64);
                    const FloatDP binary64_value(exact64, dp);
                    check_result(add(mode, input, exact64), FloatMP(xq + yq, mode, p));
                    check_result(add(mode, binary64_value, input), FloatMP(yq + xq, mode, p));
                    check_result(sub(mode, input, binary64_value), FloatMP(xq - yq, mode, p));
                    check_result(sub(mode, exact64, input), FloatMP(yq - xq, mode, p));
                    check_result(mul(mode, input, binary64_value), FloatMP(xq * yq, mode, p));
                    check_result(mul(mode, exact64, input), FloatMP(yq * xq, mode, p));
                    check_result(div(mode, input, exact64), FloatMP(xq / yq, mode, p));
                    check_result(div(mode, binary64_value, input), FloatMP(yq / xq, mode, p));
                }
            }
        }
    }
}

void TestFloatStandalone::test_floatmp_native_exact_conversions() {
    // Only a size_t with at least 64 value bits can express a Dyadic
    // denominator exponent outside FloatMP's signed exponent range.
    if constexpr (std::numeric_limits<std::size_t>::digits >= 64) {
        const auto distance = static_cast<std::size_t>(std::uint64_t{1} << 63u);
        const MultiplePrecision precision(2_bits);
        // The coefficient 1 needs one more bit of normalization at this
        // precision, so the resulting stored exponent would be INT64_MIN-1.
        const Dyadic below_range(Integer(1), distance);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::overflow_error,
                                              (void)FloatMP(below_range, FloatMP::ROUND_DOWNWARD, precision),
                                              "FloatMP exponent overflow");

        // The unrounded exponent is INT64_MIN. At two bits, 127 rounds
        // to either 96 or 128, and rounding to 128 carries the exponent.
        const Dyadic rounds_with_carry(Integer(127), distance + 5u);
        const auto lower = next(up, FloatMP::min(precision));
        const auto upper = next(up, lower);
        ARIADNE_TESTING_PROVE(FloatMP(rounds_with_carry, FloatMP::ROUND_DOWNWARD, precision) == lower);
        ARIADNE_TESTING_PROVE(FloatMP(rounds_with_carry, FloatMP::ROUND_UPWARD, precision) == upper);
        ARIADNE_TESTING_PROVE(FloatMP(rounds_with_carry, FloatMP::ROUND_TO_NEAREST, precision) == upper);
        ARIADNE_TESTING_PROVE(FloatMP(-rounds_with_carry, FloatMP::ROUND_DOWNWARD, precision) == -upper);
        ARIADNE_TESTING_PROVE(FloatMP(-rounds_with_carry, FloatMP::ROUND_UPWARD, precision) == -lower);
        ARIADNE_TESTING_PROVE(FloatMP(-rounds_with_carry, FloatMP::ROUND_TO_NEAREST, precision) == -upper);
    }

    for (unsigned bits: {2u, 53u, 65u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const auto smallest = FloatMP::min(p);
        const auto largest = FloatMP::max(p);
        for (bool negative: {false, true}) {
            const auto tiny = negative ? -smallest : smallest;
            const auto huge = negative ? -largest : largest;
            // Reducing precision at min and increasing precision at max
            // are representable without materializing the binary scale.
            const MultiplePrecision wider(std::size_t{bits + 1u});
            auto expanded = huge;
            expanded.set_precision(wider);
            ARIADNE_TESTING_EXPECT_EQUAL(expanded.precision(), wider);
            ARIADNE_TESTING_PROVE(expanded == huge);
            if (bits > 2u) {
                const MultiplePrecision narrower(std::size_t{bits - 1u});
                auto reduced = tiny;
                reduced.set_precision(narrower);
                ARIADNE_TESTING_EXPECT_EQUAL(reduced.precision(), narrower);
                ARIADNE_TESTING_PROVE(reduced == tiny);
            }
            auto unchanged = tiny;
            bool range_error = false;
            try {
                unchanged.set_precision(wider);
            } catch (const std::overflow_error& e) {
                range_error = std::string(e.what()) == "FloatMP exponent overflow";
            }
            ARIADNE_TESTING_PROVE(range_error);
            ARIADNE_TESTING_PROVE(unchanged == tiny);
            ARIADNE_TESTING_EXPECT_EQUAL(unchanged.precision(), p);

            bool fractional_error = false;
            try {
                (void)cast_integer(tiny);
            } catch (const std::domain_error& e) {
                fractional_error = std::string(e.what()) == "FloatMP is not an integer";
            }
            ARIADNE_TESTING_PROVE(fractional_error);

            if constexpr (std::numeric_limits<std::size_t>::digits >= 64) {
                for (const auto& source: {tiny, negative ? -next(up, smallest) : next(up, smallest)}) {
                    const auto exact = static_cast<Dyadic>(source);
                    const auto expected_distance = (std::uint64_t{1} << 63u) -
                                                   (source == tiny ? bits - 1u : 0u);
                    ARIADNE_TESTING_EXPECT_EQUAL(exact.denominator_exponent(),
                                                 static_cast<std::size_t>(expected_distance));
                    ARIADNE_TESTING_EXPECT_EQUAL(exact.coefficient().negative(), negative);
                    // Both public conversion routes must use the compact
                    // representation, not an intermediate Rational.
                    const auto via_operator = source.operator Dyadic();
                    const Dyadic via_constructor(source);
                    ARIADNE_TESTING_PROVE(via_operator == exact);
                    ARIADNE_TESTING_PROVE(via_constructor == exact);
                    ARIADNE_TESTING_PROVE(FloatMP(exact, p) == source);
                    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO})
                        ARIADNE_TESTING_PROVE(FloatMP(exact, mode, p) == source);
                }
            }

            const FloatMP integral(negative ? -8 : 8, p);
            ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(integral), Integer(negative ? -8 : 8));
            const FloatMP fraction(Dyadic(negative ? -3 : 3, 1u), p);
            ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(fraction));
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(fraction), Rational(negative ? -3 : 3, 2));
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(integral), Rational(negative ? -8 : 8));
        }
        // Exact construction must not silently round. Explicit rounding
        // is independently compared with the Rational path.
        const Dyadic source(Integer(7), 3u);
        if (bits == 2u)
            ARIADNE_TESTING_EXPECT_EXCEPTION(FloatMP(source, p));
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            ARIADNE_TESTING_PROVE(FloatMP(source, mode, p) == FloatMP(Rational(source), mode, p));
            ARIADNE_TESTING_PROVE(FloatMP(-source, mode, p) == FloatMP(Rational(-source), mode, p));
        }
    }
}

// Exponent limits are scalar metadata: these neighbors need no huge allocation.
void TestFloatStandalone::test_floatmp_neighbor_limits() {
    for (unsigned bits: {2u, 65u}) {
        const MultiplePrecision precision(std::size_t{bits});
        const auto smallest = FloatMP::min(precision);
        const auto largest = FloatMP::max(precision);
        const auto positive_infinity = FloatMP::inf(precision);
        const auto negative_infinity = FloatMP::inf(Sign::NEGATIVE, precision);
        const auto quiet_nan = FloatMP::nan(precision);
        ARIADNE_TESTING_PROVE(is_nan(next(up, quiet_nan)));
        ARIADNE_TESTING_PROVE(is_nan(next(down, quiet_nan)));
        ARIADNE_TESTING_PROVE((next(up, positive_infinity)) == (positive_infinity));
        ARIADNE_TESTING_PROVE((next(down, negative_infinity)) == (negative_infinity));
        ARIADNE_TESTING_PROVE((next(down, positive_infinity)) == (largest));
        ARIADNE_TESTING_PROVE((next(up, negative_infinity)) == (-largest));
        ARIADNE_TESTING_PROVE((next(up, largest)) == (positive_infinity));
        ARIADNE_TESTING_PROVE((next(down, -largest)) == (negative_infinity));
        for (bool negative: {false, true}) {
            const auto zero = FloatMP::zero(bits, negative);
            ARIADNE_TESTING_PROVE((next(up, zero)) == (smallest));
            ARIADNE_TESTING_PROVE((next(down, zero)) == (-smallest));
        }
        const auto negative_zero = next(up, -smallest);
        const auto positive_zero = next(down, smallest);
        ARIADNE_TESTING_PROVE(negative_zero.is_zero() && negative_zero.negative());
        ARIADNE_TESTING_PROVE(positive_zero.is_zero() && !positive_zero.negative());
        const auto first_above_min = next(up, smallest);
        ARIADNE_TESTING_EXPECT_EQUAL(first_above_min.exponent(), smallest.exponent());
        ARIADNE_TESTING_PROVE(compare(first_above_min.significand(),
                                      add(smallest.significand(), BigUnsigned(1u))) == 0);
        ARIADNE_TESTING_PROVE((next(down, first_above_min)) == (smallest));
        ARIADNE_TESTING_PROVE((next(up, -first_above_min)) == (-smallest));
        const auto last_below_max = next(down, largest);
        ARIADNE_TESTING_PROVE((next(up, last_below_max)) == (largest));
        ARIADNE_TESTING_PROVE((next(down, -last_below_max)) == (-largest));

        // At a power of two, the predecessor has twice as fine a spacing.
        const auto predecessor = next(down, FloatMP(1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(predecessor.exponent(), -static_cast<FloatMP::Exponent>(bits));
        ARIADNE_TESTING_PROVE(compare(predecessor.significand(),
                                      sub(shift_left(BigUnsigned(1u), bits), BigUnsigned(1u))) == 0);
        ARIADNE_TESTING_PROVE((next(up, predecessor)) == (FloatMP(1, precision)));
        ARIADNE_TESTING_PROVE((next(up, FloatMP(-1, precision))) == (-predecessor));
        ARIADNE_TESTING_PROVE((next(down, -predecessor)) == (FloatMP(-1, precision)));
    }
}

void TestFloatStandalone::test_floatmp_ratio_ties_and_carry() {
    const MultiplePrecision precision(2_bits);
    // n/3 exercises scalar normalization with zero and negative shifts.
    struct Row {
        int numerator;
        int nearest;
        int lower;
        int upper;
    };
    for (auto row: {
             Row{  7,  2,  2,  3},
             Row{ 15,  4,  4,  6},
             Row{ 21,  8,  6,  8},
             Row{100, 32, 32, 48}
    }) {
        for (bool negative: {false, true}) {
            const Integer numerator(negative ? -row.numerator : row.numerator);
            const auto value = [&](auto mode) {
                return static_cast<Rational>(FloatMP::from_ratio(numerator, Integer(3), mode, precision));
            };
            ARIADNE_TESTING_EXPECT_EQUAL(value(near), Rational(negative ? -row.nearest : row.nearest));
            ARIADNE_TESTING_EXPECT_EQUAL(value(down), Rational(negative ? -row.upper : row.lower));
            ARIADNE_TESTING_EXPECT_EQUAL(value(up), Rational(negative ? -row.lower : row.upper));
            ARIADNE_TESTING_EXPECT_EQUAL(value(toward_zero), Rational(negative ? -row.lower : row.lower));
        }
    }
    // Common factors preserve exact halfway values while forcing multi-limb division.
    const Integer two65 = pow(Integer(2), Nat(65u));
    for (int extra: {1, 3}) {
        const Integer numerator = 3 * (two65 + Integer(extra));
        const auto rounded_value = FloatMP::from_ratio(numerator, Integer(3), near, MultiplePrecision(65_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(rounded_value), Rational(two65 + Integer(extra == 1 ? 0 : 4)));
    }
    // 11/3 * 2^MAX rounds from the largest 2-bit finite significand into infinity.
    auto source = FloatMP::max(MultiplePrecision(4_bits));
    for (unsigned step = 0u; step < 4u; ++step)
        source = next(down, source);
    const FloatMP denominator(3, precision);
    ARIADNE_TESTING_PROVE((div(down, source, denominator)) == (FloatMP::max(precision)));
    ARIADNE_TESTING_PROVE(is_inf(div(near, source, denominator)));

    // The same rounding carry at 65-bit precision uses the general ratio kernel.
    // Scale (2^130-2^65-1) to exponent MAX through supported arithmetic.
    const Integer wide_denominator = two65 - Integer(1);
    FloatMP wide_source(wide_denominator * two65 - Integer(1), MultiplePrecision(130_bits));
    const auto scale = rec(near, FloatMP::min(MultiplePrecision(2_bits)));
    imul(near, wide_source, scale);
    const FloatMP wide_divisor(wide_denominator, MultiplePrecision(65_bits));
    ARIADNE_TESTING_PROVE(div(down, wide_source, wide_divisor) == FloatMP::max(MultiplePrecision(65_bits)));
    ARIADNE_TESTING_PROVE(is_inf(div(near, wide_source, wide_divisor)));
    ARIADNE_TESTING_PROVE(is_inf(div(down, -wide_source, wide_divisor)));
}

void TestFloatStandalone::test_floatmp_negative_power_specials() {
    const MultiplePrecision precision(65_bits);
    ARIADNE_TESTING_PROVE(is_nan(pow(near, FloatMP::nan(precision), Int(-1))));
    for (bool negative: {false, true}) {
        for (Int exponent: {-1, -2}) {
            const bool expected_negative = negative && exponent == -1;
            const auto zero_power = pow(near, FloatMP::zero(65u, negative), exponent);
            const auto infinite_power = pow(near, FloatMP::infinity(65u, negative), exponent);
            ARIADNE_TESTING_PROVE(is_inf(zero_power));
            ARIADNE_TESTING_EXPECT_EQUAL(zero_power.negative(), expected_negative);
            ARIADNE_TESTING_PROVE(infinite_power.is_zero());
            ARIADNE_TESTING_EXPECT_EQUAL(infinite_power.negative(), expected_negative);
        }
    }
    const auto tiny = FloatMP::min(precision);
    ARIADNE_TESTING_EXPECT_EQUAL(floor(-tiny), FloatMP(-1, precision));
    ARIADNE_TESTING_EXPECT_EQUAL(ceil(tiny), FloatMP(1, precision));
    ARIADNE_TESTING_PROVE(round(tiny).is_zero());
    ARIADNE_TESTING_PROVE(round(-tiny).is_zero() && round(-tiny).negative());
}

void TestFloatStandalone::test_floatmp_native_negative_powers() {
    const auto min_degree = std::numeric_limits<Int>::min();
    const auto degree_magnitude = static_cast<std::uint64_t>(-(min_degree + 1)) + 1u;
    for (unsigned bits: {2u, 3u, 53u, 65u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP unit(1, p);
        const FloatMP minimum = FloatMP::min(p);
        const FloatMP maximum = FloatMP::max(p);
        const auto reciprocal_exponent = std::numeric_limits<FloatMP::Exponent>::max() -
                                         static_cast<FloatMP::Exponent>(2u * bits - 3u);
        for (bool negative: {false, true}) {
            for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                             FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                const auto reciprocal = pow(mode, negative ? -minimum : minimum, Int(-1));
                ARIADNE_TESTING_PROVE(reciprocal.is_finite() && !reciprocal.is_zero());
                ARIADNE_TESTING_EXPECT_EQUAL(reciprocal.negative(), negative);
                ARIADNE_TESTING_EXPECT_EQUAL(reciprocal.precision(), p);
                ARIADNE_TESTING_EXPECT_EQUAL(reciprocal.exponent(), reciprocal_exponent);
                ARIADNE_TESTING_PROVE(compare(reciprocal.significand(), unit.significand()) == 0);
                ARIADNE_TESTING_PROVE(pow(mode, negative ? -unit : unit, min_degree) == unit);
                const auto expect_exponent_error = [&](const FloatMP& input, Int power) {
                    bool raised = false;
                    try {
                        (void)pow(mode, input, power);
                    } catch (const std::overflow_error& e) {
                        raised = std::string(e.what()) == "FloatMP exponent overflow";
                    }
                    ARIADNE_TESTING_PROVE(raised);
                };
                expect_exponent_error(negative ? -minimum : minimum, Int(-2));
                expect_exponent_error(negative ? -maximum : maximum, Int(-1));
                // 5/4 requires three significant bits. At p=2 use
                // another exact non-power-of-two input below 1; p=3
                // explicitly exercises 5/4 at its minimum precision.
                const auto third_magnitude = bits == 2u ? FloatMP(Dyadic(3, 3u), p)
                                                        : FloatMP(Dyadic(5, 2u), p);
                for (auto magnitude: {FloatMP(Dyadic(3, 1u), p), FloatMP(Dyadic(3, 2u), p),
                                      third_magnitude}) {
                    const auto input = negative ? -magnitude : magnitude;
                    for (Int power: {-1, -2, -3, -17}) {
                        // Exact rational reference, independent of the
                        // scaled powering and its intermediate rounding.
                        const auto exact = pow(static_cast<Rational>(input), power);
                        const FloatMP expected(exact, mode, p);
                        ARIADNE_TESTING_PROVE(pow(mode, input, power) == expected);
                    }
                }
            }
        }
    }

    // For n=|INT_MIN|<=2^63 and d=2^-191,
    // 0<(1+d)^(-n)-(1-n*d)<n*(n+1)*d^2/2<2^-193.
    // 1-n*d is exactly on the p=192 grid below 1; the correction
    // is below half an ulp, but strictly positive.
    const MultiplePrecision p(192_bits);
    const FloatMP unit(1, p);
    const auto input = next(up, unit);
    const FloatMP correction(Dyadic(Integer(degree_magnitude), 191u), p);
    const auto lower = sub(down, unit, correction);
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        const auto expected = mode == FloatMP::ROUND_UPWARD ? next(up, lower) : lower;
        ARIADNE_TESTING_PROVE(pow(mode, input, min_degree) == expected);
    }
}

void TestFloatStandalone::test_floatmp_native_positive_powers() {
    // At odd precision the native minimum is an exact even power of
    // two. Its exact square root has a stored exponent whose double
    // underflows int64_t, although the normalized square is the minimum.
    for (unsigned bits: {53u, 65u, 129u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP smallest = FloatMP::min(p);
        const FloatMP largest = FloatMP::max(p);
        const auto root = sqrt(near, smallest);
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            ARIADNE_TESTING_PROVE(pow(mode, root, Nat(2)) == smallest);
            ARIADNE_TESTING_PROVE(pow(mode, -root, Nat(2)) == smallest);
            for (const auto& magnitude: {smallest, largest}) {
                for (bool negative: {false, true}) {
                    bool raised = false;
                    try {
                        (void)pow(mode, negative ? -magnitude : magnitude, Nat(2));
                    } catch (const std::overflow_error& e) {
                        raised = std::string(e.what()) == "FloatMP exponent overflow";
                    }
                    ARIADNE_TESTING_PROVE(raised);
                }
            }
        }
    }

    // 3^65 has 104 bits and ends in binary 11; 3^66 has 105 bits
    // and ends in 01. At p=103/104 respectively these are exact
    // halfway cases with opposite retained parity. Also check exact
    // representability and non-ties against the independent Rational.
    for (unsigned bits: {2u, 53u, 103u, 104u, 105u, 106u}) {
        const MultiplePrecision p(std::size_t{bits});
        for (const auto& magnitude: {FloatMP(Dyadic(3, 1u), p), FloatMP(Dyadic(3, 2u), p)}) {
            for (bool negative: {false, true}) {
                const auto input = negative ? -magnitude : magnitude;
                for (Nat degree: {Nat(64), Nat(65), Nat(66)}) {
                    const auto exact = pow(static_cast<Rational>(input), degree);
                    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                        const FloatMP expected(exact, mode, p);
                        ARIADNE_TESTING_PROVE(pow(mode, input, degree) == expected);
                    }
                }
            }
        }
    }

    // n<=2^64-1, d=2^-191: 0<(1+d)^n-(1+n*d)<(n*d)^2
    // <2^-254 (n*d<1/2). The linear term is exactly on the p=192
    // grid above 1 and the positive correction is below half an ulp.
    const MultiplePrecision p(192_bits);
    const FloatMP unit(1, p);
    const auto magnitude = next(up, unit);
    const auto max_degree = std::numeric_limits<Nat>::max();
    for (Nat degree: {max_degree, static_cast<Nat>(max_degree - 1u)}) {
        const FloatMP correction(Dyadic(Integer(degree), 191u), p);
        const auto lower = add(down, unit, correction);
        const auto upper = next(up, lower);
        for (bool negative: {false, true}) {
            const bool result_negative = negative && (degree % 2u != 0u);
            for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                             FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                const bool away = result_negative ? mode == FloatMP::ROUND_DOWNWARD
                                                  : mode == FloatMP::ROUND_UPWARD;
                const auto expected = away ? upper : lower;
                ARIADNE_TESTING_PROVE(pow(mode, negative ? -magnitude : magnitude, degree) ==
                                      (result_negative ? -expected : expected));
                ARIADNE_TESTING_PROVE(pow(mode, negative ? -unit : unit, degree) ==
                                      (result_negative ? -unit : unit));
            }
        }
    }
}

void TestFloatStandalone::test_floatmp_decimal_extreme_scales() {
    const MultiplePrecision precision(2_bits);
    const FloatMP small(TwoExp(-2000), precision);
    // Exact integer certificates: 85*2^2000 < 10^604 < 90*2^2000.
    // Thus 2^-2000 lies between 8.5 and 9 units at decimal place 603.
    const std::string prefix = "0." + std::string(602u, '0');
    ARIADNE_TESTING_EXPECT_EQUAL(print(small, DecimalPrecision(1u), near), prefix + "9");
    ARIADNE_TESTING_EXPECT_EQUAL(print(small, DecimalPrecision(1u), down), prefix + "8");
    ARIADNE_TESTING_EXPECT_EQUAL(print(small, DecimalPrecision(1u), up), prefix + "9");
    ARIADNE_TESTING_EXPECT_EQUAL(print(-small, DecimalPrecision(1u), up), "-" + prefix + "8");
    ARIADNE_TESTING_EXPECT_EQUAL(print(-small, DecimalPrecision(1u), down), "-" + prefix + "9");

    // Reuse the independently generated exact decimal oracle for 2^2047.
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/big_unsigned_b132_decimal_structured.tsv");
    if (!data)
        throw std::runtime_error("Missing structured decimal oracle");
    std::string line, large_expected;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        unsigned ordinal;
        std::string source_decimal, source_hex, canonical;
        if (!(fields >> ordinal >> source_decimal >> source_hex >> canonical))
            throw std::runtime_error("Malformed structured decimal oracle");
        if (source_hex == "8" + std::string(511u, '0'))
            large_expected = canonical + ".";
    }
    if (large_expected.empty())
        throw std::runtime_error("Missing power-of-two decimal oracle");
    const FloatMP large(TwoExp(2047), precision);
    ARIADNE_TESTING_EXPECT_EQUAL(print(large, DecimalPrecision(1u), near), large_expected);
    ARIADNE_TESTING_EXPECT_EQUAL(print(-large, DecimalPrecision(1u), near), "-" + large_expected);
    RoundingSession<FloatMP> ambient;
    for (auto ambient_mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                             FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        ambient.set(ambient_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(print(small, DecimalPrecision(1u), near), prefix + "9");
        ARIADNE_TESTING_EXPECT_EQUAL(print(-small, DecimalPrecision(1u), near), "-" + prefix + "9");
        ARIADNE_TESTING_PROVE(FloatMP::get_rounding_mode() == ambient_mode);
    }
    // Reject an unrepresentable decimal-place count before attempting storage.
    bool places_overflow = false;
    try {
        (void)print(FloatMP::min(precision), DecimalPrecision(1u), near);
    } catch (const std::overflow_error&) {
        places_overflow = true;
    }
    ARIADNE_TESTING_PROVE(places_overflow);
}

// Scalar boundaries exercise metadata failure paths without allocating giant values.
void TestFloatStandalone::test_checked_precision_arithmetic() {
    using Detail::checked_unsigned_add;
    using Detail::checked_unsigned_cast;
    constexpr char message[] = "test precision overflow";
    const auto largest = std::numeric_limits<unsigned long>::max();
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_add(0ul, 0ul, message), 0ul);
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_add(largest, 0ul, message), largest);
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_add(0ul, largest, message), largest);
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_add(largest - 5ul, 5ul, message), largest);
    ARIADNE_TESTING_EXPECT_EXCEPTION(checked_unsigned_add(largest - 5ul, 6ul, message));
    // A narrowing destination models the portability check independently of this ABI.
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_cast<std::uint8_t>(255ul, message), std::uint8_t(255u));
    ARIADNE_TESTING_EXPECT_EXCEPTION(checked_unsigned_cast<std::uint8_t>(256ul, message));
    ARIADNE_TESTING_EXPECT_EQUAL(checked_unsigned_cast<unsigned long>(std::uint8_t(255u), message), 255ul);
    ARIADNE_TESTING_PROVE(Detail::unsigned_fits<unsigned long>(std::uint8_t(255u)));
    const auto check_product_bounds = [&]<class CountType>() {
        const auto limit = std::numeric_limits<CountType>::max();
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::compare_unsigned_sum(limit, CountType{1u}, limit), 1);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::compare_unsigned_sum(limit, CountType{0u}, limit), 0);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::compare_unsigned_sum(CountType{0u}, limit, limit), 0);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::compare_unsigned_sum(CountType{0u}, CountType{0u}, limit), -1);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::compare_unsigned_sum(limit, CountType{0u}, CountType{0u}), 1);

        ARIADNE_TESTING_EXPECT_EQUAL(Detail::checked_unsigned_multiply(limit, CountType{0u}, message), CountType{0u});
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::checked_unsigned_multiply(CountType{0u}, limit, message), CountType{0u});
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::checked_unsigned_multiply(limit, CountType{1u}, message), limit);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::checked_unsigned_multiply(limit / CountType{2u}, CountType{2u}, message), limit - CountType{1u});
        ARIADNE_TESTING_EXPECT_EXCEPTION(Detail::checked_unsigned_multiply(limit / CountType{2u} + CountType{1u}, CountType{2u}, message));
    };
    check_product_bounds.template operator()<unsigned long>();
    check_product_bounds.template operator()<std::size_t>();
}

// Public IEEE boundary behavior, using exact constants and elementary pi bounds.
void TestFloatStandalone::test_floatmp_transcendental_specials() {
    const MultiplePrecision precision(128_bits);
    using Unary = FloatMP (*)(const FloatMP&);
    const std::array<Unary, 5u> bounded_domain = {
        +[](const FloatMP& x) { return sin(near, x); },
        +[](const FloatMP& x) { return cos(near, x); },
        +[](const FloatMP& x) { return tan(near, x); },
        +[](const FloatMP& x) { return asin(near, x); },
        +[](const FloatMP& x) { return acos(near, x); }};
    const auto quiet_nan = FloatMP::nan(precision);
    for (auto operation: bounded_domain) {
        ARIADNE_TESTING_PROVE(is_nan(operation(quiet_nan)));
        ARIADNE_TESTING_PROVE(is_nan(operation(FloatMP::inf(precision))));
        ARIADNE_TESTING_PROVE(is_nan(operation(FloatMP::inf(Sign::NEGATIVE, precision))));
    }
    ARIADNE_TESTING_PROVE(is_nan(atan(near, quiet_nan)));
    const std::array<Unary, 4u> odd_functions = {
        +[](const FloatMP& x) { return sin(near, x); },
        +[](const FloatMP& x) { return tan(near, x); },
        +[](const FloatMP& x) { return asin(near, x); },
        +[](const FloatMP& x) { return atan(near, x); }};
    for (bool negative: {false, true}) {
        const auto zero = FloatMP::zero(128u, negative);
        for (auto operation: odd_functions) {
            const auto zero_image = operation(zero);
            ARIADNE_TESTING_PROVE(zero_image.is_zero());
            ARIADNE_TESTING_EXPECT_EQUAL(zero_image.negative(), negative);
            ARIADNE_TESTING_EXPECT_EQUAL(zero_image.precision(), precision);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(cos(near, zero), FloatMP(1, precision));
        const auto right_angle = acos(near, zero);
        ARIADNE_TESTING_PROVE(right_angle > FloatMP(1, precision));
        ARIADNE_TESTING_PROVE(right_angle < FloatMP(2, precision));
        const auto infinite_argument = FloatMP::infinity(128u, negative);
        const auto infinite_atan = atan(near, infinite_argument);
        ARIADNE_TESTING_PROVE(abs(infinite_atan) > FloatMP(1, precision));
        ARIADNE_TESTING_PROVE(abs(infinite_atan) < FloatMP(2, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(infinite_atan.negative(), negative);
    }
    for (int sign: {-1, 1}) {
        const auto boundary_asin = asin(near, FloatMP(sign, precision));
        ARIADNE_TESTING_PROVE(abs(boundary_asin) > FloatMP(1, precision));
        ARIADNE_TESTING_PROVE(abs(boundary_asin) < FloatMP(2, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(boundary_asin.negative(), sign < 0);
        ARIADNE_TESTING_PROVE(is_nan(asin(near, FloatMP(sign * 2, precision))));
        ARIADNE_TESTING_PROVE(is_nan(acos(near, FloatMP(sign * 2, precision))));
    }
    ARIADNE_TESTING_PROVE(acos(near, FloatMP(1, precision)).is_zero());
    const auto straight_angle = acos(near, FloatMP(-1, precision));
    ARIADNE_TESTING_PROVE(straight_angle > FloatMP(3, precision));
    ARIADNE_TESTING_PROVE(straight_angle < FloatMP(4, precision));
    // An exact positive binary scale also exercises rational conversion
    // with a positive exponent, rather than a fractional significand.
    const auto large_log = log(near, FloatMP(1024, MultiplePrecision(8_bits)));
    ARIADNE_TESTING_PROVE(large_log > FloatMP(6, MultiplePrecision(8_bits)));
    ARIADNE_TESTING_PROVE(large_log < FloatMP(7, MultiplePrecision(8_bits)));
    const FloatMP::Rounding typed_zero{Ariadne::Rounding(toward_zero)};
    ARIADNE_TESTING_PROVE(typed_zero == FloatMP::ROUND_TOWARD_ZERO);
}

// Exact power-of-two inputs force zero coefficients at the first working
// precision. Taylor inequalities determine the final neighboring p-bit
// answer independently of any floating-point implementation or oracle.
void TestFloatStandalone::test_floatmp_tiny_transcendentals() {
    const MultiplePrecision precision(128_bits);
    const FloatMP tiny(TwoExp(-256), precision);
    const BigUnsigned leading(std::array<BigUnsigned::Limb, 2u>{0u, 0x8000000000000000ULL});
    const BigUnsigned below(std::array<BigUnsigned::Limb, 2u>{0xffffffffffffffffULL, 0xffffffffffffffffULL});
    const BigUnsigned above(std::array<BigUnsigned::Limb, 2u>{1u, 0x8000000000000000ULL});
    const auto check = [&](const FloatMP& value, const BigUnsigned& significand,
                           FloatMP::Exponent exponent, bool negative) {
        ARIADNE_TESTING_PROVE(value.is_finite() && !value.is_zero());
        ARIADNE_TESTING_PROVE(compare(value.significand(), significand) == 0);
        ARIADNE_TESTING_EXPECT_EQUAL(value.exponent(), exponent);
        ARIADNE_TESTING_EXPECT_EQUAL(value.negative(), negative);
        ARIADNE_TESTING_EXPECT_EQUAL(value.precision(), precision);
    };
    using Unary = FloatMP (*)(FloatMP::RoundingModeType, const FloatMP&);
    const std::array<Unary, 3u> below_magnitude = {
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return sin(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return atan(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return tanh(mode, x); }};
    const std::array<Unary, 2u> above_magnitude = {
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return tan(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return asin(mode, x); }};
    for (bool negative: {false, true}) {
        const FloatMP argument = negative ? -tiny : tiny;
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            const bool toward_zero_result = mode == FloatMP::ROUND_TOWARD_ZERO ||
                                            (mode == FloatMP::ROUND_DOWNWARD && !negative) ||
                                            (mode == FloatMP::ROUND_UPWARD && negative);
            // sin, atan and tanh have magnitude just below |x|;
            // their error is O(x^3), far below half an ulp at x=2^-256.
            for (auto operation: below_magnitude)
                check(operation(mode, argument), toward_zero_result ? below : leading,
                      toward_zero_result ? -384 : -383, negative);
            const bool away_from_zero = (mode == FloatMP::ROUND_UPWARD && !negative) ||
                                        (mode == FloatMP::ROUND_DOWNWARD && negative);
            // tan and asin have magnitude just above |x| by O(x^3).
            for (auto operation: above_magnitude)
                check(operation(mode, argument), away_from_zero ? above : leading, -383, negative);
            // cos(x)<1 by O(x^2), and exp(x) is just above/below 1.
            const bool cos_below = mode == FloatMP::ROUND_DOWNWARD || mode == FloatMP::ROUND_TOWARD_ZERO;
            check(cos(mode, argument), cos_below ? below : leading, cos_below ? -128 : -127, false);
            const bool exp_below = negative &&
                                   (mode == FloatMP::ROUND_DOWNWARD || mode == FloatMP::ROUND_TOWARD_ZERO);
            const bool exp_above = !negative && mode == FloatMP::ROUND_UPWARD;
            check(exp(mode, argument), exp_below ? below : exp_above ? above
                                                                     : leading,
                  exp_below ? -128 : -127, false);
        }
    }
}

// Taylor inequalities determine the exact adjacent result without
// materializing the native exponent or using the transcendental kernels.
void TestFloatStandalone::test_floatmp_native_tiny_transcendentals() {
    using Unary = FloatMP (*)(FloatMP::RoundingModeType, const FloatMP&);
    const std::array<Unary, 3u> below_magnitude = {
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return sin(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return atan(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return tanh(mode, x); }};
    const std::array<Unary, 2u> above_magnitude = {
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return tan(mode, x); },
        +[](FloatMP::RoundingModeType mode, const FloatMP& x) { return asin(mode, x); }};
    for (unsigned bits: {2u, 53u, 65u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP minimum = FloatMP::min(p);
        const FloatMP first_above = next(up, minimum);
        const FloatMP one(1, p);
        for (bool negative: {false, true}) {
            const auto signed_zero = FloatMP::zero(bits, negative);
            for (auto magnitude: {minimum, first_above, FloatMP(TwoExp(-8192), p)}) {
                const auto x = negative ? -magnitude : magnitude;
                const auto closer = magnitude == minimum ? signed_zero : magnitude == first_above ? (negative ? -minimum : minimum)
                                                                                                  : (negative ? next(up, x) : next(down, x));
                const auto farther = negative ? next(down, x) : next(up, x);
                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                    const bool toward_zero_result = mode == FloatMP::ROUND_TOWARD_ZERO ||
                                                    (mode == FloatMP::ROUND_DOWNWARD && !negative) ||
                                                    (mode == FloatMP::ROUND_UPWARD && negative);
                    const bool away = (mode == FloatMP::ROUND_UPWARD && !negative) ||
                                      (mode == FloatMP::ROUND_DOWNWARD && negative);
                    for (auto operation: below_magnitude) {
                        const auto result = operation(mode, x);
                        ARIADNE_TESTING_PROVE(result == (toward_zero_result ? closer : x));
                        ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), negative);
                        ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
                    }
                    for (auto operation: above_magnitude) {
                        const auto result = operation(mode, x);
                        ARIADNE_TESTING_PROVE(result == (away ? farther : x));
                        ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), negative);
                        ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
                    }
                    const bool below_one = mode == FloatMP::ROUND_DOWNWARD ||
                                           mode == FloatMP::ROUND_TOWARD_ZERO;
                    const auto cosine = cos(mode, x);
                    const auto exponential = exp(mode, x);
                    ARIADNE_TESTING_PROVE(cosine == (below_one ? next(down, one) : one));
                    ARIADNE_TESTING_PROVE(exponential == (negative && below_one ? next(down, one) : !negative && mode == FloatMP::ROUND_UPWARD ? next(up, one)
                                                                                                                                               : one));
                    ARIADNE_TESTING_EXPECT_EQUAL(cosine.precision(), p);
                    ARIADNE_TESTING_EXPECT_EQUAL(exponential.precision(), p);
                }
            }
        }
    }
}

// The frozen independent 384-bit pi bracket in floatmp_pi.tsv, divided
// by two and widened on each side by 2^-4096, lies strictly between
// the two adjacent p-bit values and strictly on one side of their midpoint.
void TestFloatStandalone::test_floatmp_native_half_pi_limits() {
    struct Reference {
        unsigned bits;
        BigUnsigned::Limb low_word, high_word;
        bool nearest_up;
    };
    const std::array<Reference, 4u> references = {
        {{2u, 0x3ULL, 0x0ULL, false},
         {53u, 0x1921fb54442d18ULL, 0x0ULL, false},
         {65u, 0x921fb54442d18469ULL, 0x1ULL, true},
         {128u, 0xc4c6628b80dc1cd1ULL, 0xc90fdaa22168c234ULL, false}}
    };
    for (const auto& reference: references) {
        const MultiplePrecision p(std::size_t{reference.bits});
        const BigUnsigned significand(std::array<BigUnsigned::Limb, 2u>{
            reference.low_word, reference.high_word});
        const FloatMP lower(Dyadic(Integer::from_magnitude(significand, false),
                                   reference.bits - 1u),
                            p);
        const auto upper = next(up, lower);
        const auto minimum = FloatMP::min(p);
        const auto maximum = FloatMP::max(p);
        for (bool negative: {false, true}) {
            for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                             FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                const auto nearest = reference.nearest_up ? upper : lower;
                const auto positive_expected = mode == FloatMP::ROUND_TO_NEAREST ? nearest : mode == FloatMP::ROUND_UPWARD ? upper
                                                                                                                           : lower;
                const auto atan_expected = !negative ? positive_expected : mode == FloatMP::ROUND_TO_NEAREST ? -nearest
                                                                     : mode == FloatMP::ROUND_DOWNWARD       ? -upper
                                                                                                             : -lower;
                for (auto magnitude: {minimum, next(up, minimum), FloatMP(TwoExp(-8192), p)}) {
                    const auto result = acos(mode, negative ? -magnitude : magnitude);
                    ARIADNE_TESTING_PROVE(result == positive_expected);
                    ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), false);
                    ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
                }
                for (auto magnitude: {maximum, next(down, maximum), FloatMP(TwoExp(8192), p)}) {
                    const auto result = atan(mode, negative ? -magnitude : magnitude);
                    ARIADNE_TESTING_PROVE(result == atan_expected);
                    ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), negative);
                    ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
                }
            }
        }
    }
}

// Independent references use 400-bit integer outward bounds on log(2)
// (180 atanh terms), exact quotient binade selection, and 150 outward
// Taylor terms for exp of the residual in [0,log(2)]. Both interval
// endpoints determine the same floor significand and midpoint side.
void TestFloatStandalone::test_floatmp_scaled_exponential() {
    struct Reference {
        int power;
        bool negative;
        unsigned bits;
        BigUnsigned::Limb low_word, high_word;
        FloatMP::Exponent exponent;
        bool nearest_up;
    };
    const std::array<Reference, 12u> references = {
        {{20, false, 2u, 0x2ULL, 0u, 1512774, true},
         {20, false, 53u, 0x150abbf9d35028ULL, 0u, 1512723, true},
         {20, false, 128u, 0xf22d9b27b1e8b695ULL, 0xa855dfce9a814783ULL, 1512648, true},
         {20, true, 2u, 0x3ULL, 0u, -1512777, false},
         {20, true, 53u, 0x1855160f1de291ULL, 0u, -1512828, true},
         {20, true, 128u, 0x77ae3edbdac3b9eeULL, 0xc2a8b078ef148dcdULL, -1512903, true},
         {40, false, 2u, 0x2ULL, 0u, 1586259972791LL, false},
         {40, false, 53u, 0x1236f8df379d8dULL, 0u, 1586259972740LL, true},
         {40, false, 128u, 0x0afb06db97b42fd8ULL, 0x91b7c6f9bcec6dafULL, 1586259972665LL, false},
         {40, true, 2u, 0x3ULL, 0u, -1586259972794LL, true},
         {40, true, 53u, 0x1c1beeabe4d55dULL, 0u, -1586259972845LL, true},
         {40, true, 128u, 0x6257adb9c144a951ULL, 0xe0df755f26aaefc5ULL, -1586259972920LL, true}}
    };
    for (const auto& reference: references) {
        const MultiplePrecision p(std::size_t{reference.bits});
        const BigUnsigned significand(std::array<BigUnsigned::Limb, 2u>{
            reference.low_word, reference.high_word});
        const FloatMP lower(Dyadic(Integer::from_magnitude(significand, false),
                                   reference.bits - 1u),
                            p);
        const auto upper = next(up, lower);
        const FloatMP magnitude(TwoExp(reference.power), p);
        const auto input = reference.negative ? -magnitude : magnitude;
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            const bool round_upward = mode == FloatMP::ROUND_UPWARD ||
                                      (mode == FloatMP::ROUND_TO_NEAREST && reference.nearest_up);
            const auto& expected = round_upward ? upper : lower;
            const auto result = exp(mode, input);
            ARIADNE_TESTING_PROVE(result.is_finite() && !result.is_zero());
            ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), false);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
            ARIADNE_TESTING_PROVE(compare(result.significand(), expected.significand()) == 0);
            ARIADNE_TESTING_EXPECT_EQUAL(result.exponent(),
                                         reference.exponent + (expected.exponent() - lower.exponent()));
        }
    }
}

// Independent integer outward log(2)/exp residual certificates: the
// correction for both activations is below the available rounding
// margins for the short references. At p=1536 it is NOT negligible;
// the two distinct reference significands include that correction.
void TestFloatStandalone::test_floatmp_large_trigonometric_oracle() {
    constexpr char filename[] = ARIADNE_TEST_DATA_DIR "/floatmp_large_trig.tsv";
    std::ifstream data(filename);
    if (!data)
        throw std::runtime_error(std::string("Missing FloatMP oracle: ") + filename);
    std::set<std::string> unique_keys;
    std::string line;
    Nat rows = 0u;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        std::size_t bits = 0;
        char op, mode;
        std::string input, n, d, extra;
        if (!(fields >> bits >> op >> mode >> input >> n >> d) || (fields >> extra) ||
            (op != 'S' && op != 'C' && op != 'T') ||
            (mode != 'N' && mode != 'D' && mode != 'U' && mode != 'Z'))
            throw std::runtime_error("Malformed FloatMP large trigonometric oracle row");
        if (!unique_keys.emplace(std::to_string(bits) + ":" + op + ":" + mode + ":" + input).second)
            throw std::runtime_error("Duplicate FloatMP large trigonometric oracle row");
        const MultiplePrecision p(bits);
        const FloatMP x(Integer(String(input)), p);
        const Rational expected{Integer(String(n)), Integer(String(d))};
        const auto rounding = mode == 'N' ? FloatMP::ROUND_TO_NEAREST
                            : mode == 'D' ? FloatMP::ROUND_DOWNWARD
                            : mode == 'U' ? FloatMP::ROUND_UPWARD
                                          : FloatMP::ROUND_TOWARD_ZERO;
        const FloatMP result = op == 'S' ? sin(rounding, x)
                             : op == 'C' ? cos(rounding, x)
                                         : tan(rounding, x);
        ARIADNE_TESTING_PROVE(result.is_finite());
        ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(result), expected);
        ++rows;
    }
    if (rows != 480u)
        throw std::runtime_error("Unexpected FloatMP large trigonometric oracle row count");
}

void TestFloatStandalone::test_floatmp_scaled_activations() {
    using Limb = BigUnsigned::Limb;
    const auto check = [this](const FloatMP& result, const FloatMP& lower,
                              FloatMP::Exponent exponent, bool nearest_up,
                              FloatMP::RoundingModeType mode) {
        const auto upper = next(up, lower);
        const bool round_upward = mode == FloatMP::ROUND_UPWARD ||
                                  (mode == FloatMP::ROUND_TO_NEAREST && nearest_up);
        const auto& expected = round_upward ? upper : lower;
        ARIADNE_TESTING_PROVE(result.is_finite() && !result.is_zero());
        ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), false);
        ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), lower.precision());
        ARIADNE_TESTING_PROVE(compare(result.significand(), expected.significand()) == 0);
        ARIADNE_TESTING_EXPECT_EQUAL(result.exponent(),
                                     exponent + (expected.exponent() - lower.exponent()));
    };
    const auto check_underflow = [this](const FloatMP& result, MultiplePrecision p,
                                        bool nearest_up, FloatMP::RoundingModeType mode) {
        const bool round_upward = mode == FloatMP::ROUND_UPWARD ||
                                  (mode == FloatMP::ROUND_TO_NEAREST && nearest_up);
        ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
        ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), false);
        if (round_upward) {
            ARIADNE_TESTING_PROVE(result == FloatMP::min(p));
        } else {
            ARIADNE_TESTING_PROVE(result.is_zero());
        }
    };
    const std::array modes{FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                           FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
    struct Reference {
        int power, offset;
        unsigned bits;
        Limb low_word, high_word;
        FloatMP::Exponent exponent;
        bool nearest_up;
    };
    const std::array<Reference, 9u> references = {
        {{20, 0, 2u, 0x3ULL, 0u, -1512777, false},
         {20, 0, 53u, 0x1855160f1de291ULL, 0u, -1512828, true},
         {20, 0, 128u, 0x77ae3edbdac3b9eeULL, 0xc2a8b078ef148dcdULL, -1512903, true},
         {40, 0, 2u, 0x3ULL, 0u, -1586259972794LL, true},
         {40, 0, 53u, 0x1c1beeabe4d55dULL, 0u, -1586259972845LL, true},
         {40, 0, 128u, 0x6257adb9c144a951ULL, 0xe0df755f26aaefc5ULL, -1586259972920LL, true},
         {10, -1, 53u, 0x19a3a132ee89eeULL, 0u, -1530, false},
         {10, 0, 53u, 0x19a3a132ee86b9ULL, 0u, -1530, true},
         {10, 1, 53u, 0x19a3a132ee8050ULL, 0u, -1530, true}}
    };
    for (const auto& reference: references) {
        const MultiplePrecision p(std::size_t{reference.bits});
        const FloatMP center(TwoExp(reference.power), p);
        const auto magnitude = reference.offset < 0 ? next(down, center) : reference.offset > 0 ? next(up, center)
                                                                                                : center;
        const FloatMP lower(Dyadic(Integer::from_magnitude(
                                       BigUnsigned(std::array<Limb, 2u>{reference.low_word, reference.high_word}), false),
                                   reference.bits - 1u),
                            p);
        for (auto mode: modes) {
            check(sigmoid(mode, -magnitude), lower, reference.exponent, reference.nearest_up, mode);
            check(softplus(mode, -magnitude), lower, reference.exponent, reference.nearest_up, mode);
        }
    }

    // At the minimum and at half the minimum, use adjacent representable
    // arguments from independent log(2) brackets. The correction from u
    // is much smaller than the strict separation from each boundary.
    struct BoundaryReference {
        unsigned bits;
        Limb input_low, input_high;
        bool below_minimum, nearest_up;
        Limb result_low, result_high;
    };
    const std::array<BoundaryReference, 8u> boundaries = {
        {{65u, 0x62e42fefa39ef2a6ULL, 1u, false, false, 0x088fb5cbc5bf1667ULL, 1u},
         {65u, 0x62e42fefa39ef2a7ULL, 1u, true, true, 0u, 0u},
         {65u, 0x62e42fefa39ef2a8ULL, 1u, true, true, 0u, 0u},
         {65u, 0x62e42fefa39ef2a9ULL, 1u, true, false, 0u, 0u},
         {128u, 0xbaafebb5d8183e3cULL, 0xb17217f7d1cf78fbULL, false, true,
          0x3c41c494a1e1fd12ULL, 0x8000000000000000ULL},
         {128u, 0xbaafebb5d8183e3dULL, 0xb17217f7d1cf78fbULL, true, true, 0u, 0u},
         {128u, 0x1d941ba57bb73194ULL, 0xb17217f7d1cf78fdULL, true, true, 0u, 0u},
         {128u, 0x1d941ba57bb73195ULL, 0xb17217f7d1cf78fdULL, true, false, 0u, 0u}}
    };
    for (const auto& reference: boundaries) {
        const MultiplePrecision p(std::size_t{reference.bits});
        const FloatMP magnitude(Dyadic(Integer::from_magnitude(
                                           BigUnsigned(std::array<Limb, 2u>{reference.input_low, reference.input_high}), false),
                                       reference.bits - 63u),
                                p);
        for (auto mode: modes) {
            for (bool logarithmic: {false, true}) {
                const auto result = logarithmic ? softplus(mode, -magnitude)
                                                : sigmoid(mode, -magnitude);
                if (reference.below_minimum) {
                    check_underflow(result, p, reference.nearest_up, mode);
                } else {
                    const FloatMP lower(Dyadic(Integer::from_magnitude(
                                                   BigUnsigned(std::array<Limb, 2u>{reference.result_low, reference.result_high}), false),
                                               reference.bits - 1u),
                                        p);
                    check(result, lower, std::numeric_limits<FloatMP::Exponent>::min(),
                          reference.nearest_up, mode);
                }
            }
        }
    }

    for (unsigned bits: {2u, 53u, 128u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP cutoff(TwoExp(64), p);
        for (const auto& magnitude: {next(down, cutoff), cutoff, FloatMP::max(p)}) {
            for (auto mode: modes) {
                check_underflow(sigmoid(mode, -magnitude), p, false, mode);
                check_underflow(softplus(mode, -magnitude), p, false, mode);
            }
        }
    }

    // At -1024, p=1536, the two corrections change the retained
    // significand by many ulps. Only the lowest word differs.
    const MultiplePrecision wide(1536_bits);
    std::array<Limb, 24u> words = {
        0xc12a2627757caf9dULL, 0x356bd2b78dc9a2b4ULL, 0xd4945cee53fb78caULL,
        0xf73846b506dc0907ULL, 0x793e302321f4a426ULL, 0xc56b59653053805aULL,
        0x706ee573740ad1e2ULL, 0x92fc8c91b342dba9ULL, 0xf69d8f34692c8a69ULL,
        0x2ea0e5ef05164549ULL, 0x966c71dd0a7afc7bULL, 0x25a3a3a9d73dc88cULL,
        0x41d116f5f0de3c88ULL, 0x7f34a45a61a8c4a7ULL, 0x12faf73b1ff1b1a1ULL,
        0x5d69a99209b38b63ULL, 0x9caca8eb9751a66eULL, 0x2df03b845e7f9bfcULL,
        0x558e3a327380e46cULL, 0x9d53a4a3952caa3cULL, 0x51bfc28aa865cf08ULL,
        0xfce0f447d003150dULL, 0x7a9a997b8f2e642fULL, 0xcd1d09977435cc77ULL};
    const FloatMP wide_input(-1024, wide);
    for (bool logarithmic: {false, true}) {
        if (logarithmic)
            words[0] = 0xc3bb843a146fd992ULL;
        const FloatMP lower(Dyadic(Integer::from_magnitude(BigUnsigned(words), false), 1535u), wide);
        for (auto mode: modes) {
            const auto result = logarithmic ? softplus(mode, wide_input) : sigmoid(mode, wide_input);
            check(result, lower, -3013, logarithmic, mode);
        }
    }
}

// The last representable argument magnitude below each native exponent
// transition and its successor are independently certified. Inputs have
// highest binary exponent 62; the output scale is never materialized.
void TestFloatStandalone::test_floatmp_exponential_exponent_boundaries() {
    struct Reference {
        unsigned bits;
        bool negative;
        BigUnsigned::Limb input_low, input_high;
        BigUnsigned::Limb result_low, result_high;
        bool nearest_up;
    };
    const std::array<Reference, 4u> references = {
        {{65u, false, 0x62e42fefa39ef409ULL, 1u,
          0xfd12773b3a722d4eULL, 1u, false},
         {65u, true, 0x62e42fefa39ef2a6ULL, 1u,
          0x088fb5cbc5bf1667ULL, 1u, false},
         {128u, false, 0xd9177b7a2fcdaf21ULL, 0xb17217f7d1cf7a5bULL,
          0xb7904602d12b43f8ULL, 0xffffffffffffffffULL, false},
         {128u, true, 0xbaafebb5d8183e3cULL, 0xb17217f7d1cf78fbULL,
          0x3c41c494a1e1fd12ULL, 0x8000000000000000ULL, true}}
    };
    for (const auto& reference: references) {
        const MultiplePrecision p(std::size_t{reference.bits});
        const BigUnsigned input_significand(std::array<BigUnsigned::Limb, 2u>{
            reference.input_low, reference.input_high});
        const FloatMP magnitude(Dyadic(Integer::from_magnitude(input_significand, false),
                                       reference.bits - 63u),
                                p);
        const auto outside = next(up, magnitude);
        const auto inside_input = reference.negative ? -magnitude : magnitude;
        const auto outside_input = reference.negative ? -outside : outside;
        const BigUnsigned result_significand(std::array<BigUnsigned::Limb, 2u>{
            reference.result_low, reference.result_high});
        const FloatMP lower(Dyadic(Integer::from_magnitude(result_significand, false),
                                   reference.bits - 1u),
                            p);
        const auto upper = next(up, lower);
        const auto exponent = reference.negative
                                ? std::numeric_limits<FloatMP::Exponent>::min()
                                : std::numeric_limits<FloatMP::Exponent>::max();
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            const bool round_upward = mode == FloatMP::ROUND_UPWARD ||
                                      (mode == FloatMP::ROUND_TO_NEAREST && reference.nearest_up);
            const auto& expected = round_upward ? upper : lower;
            const auto result = exp(mode, inside_input);
            ARIADNE_TESTING_PROVE(result.is_finite() && !result.is_zero());
            ARIADNE_TESTING_EXPECT_EQUAL(result.negative(), false);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
            ARIADNE_TESTING_PROVE(compare(result.significand(), expected.significand()) == 0);
            ARIADNE_TESTING_EXPECT_EQUAL(result.exponent(), exponent);
            bool exponent_error = false;
            try {
                (void)exp(mode, outside_input);
            } catch (const std::overflow_error& e) {
                exponent_error = std::string(e.what()) == "FloatMP exponent overflow";
            }
            ARIADNE_TESTING_PROVE(exponent_error);
        }
    }
}

void TestFloatStandalone::test_floatmp_scaled_rounding_carry() {
    // At the maximum stored exponent E, distinguish an out-of-range
    // exact binade from a rounding carry out of the last finite binade.
    // The following references are certified by exact integer powers:
    // s^n has width p+k, floor(s^n/2^k)=2^p-1, and its nonzero
    // remainder is above/below 2^(k-1) as indicated by nearest_up.
    // In each case n*e+k=INT64_MAX.
    struct CarryReference {
        unsigned bits;
        unsigned significand;
        Nat degree;
        FloatMP::Exponent scale;
        bool nearest_up;
    };
    const std::array<CarryReference, 3u> references = {
        {{3u, 5u, 239u, 38591514798555545LL, true},
         {5u, 19u, 137u, 67323883480691790LL, false},
         {5u, 19u, 250u, 36893488147419099LL, true}}
    };
    if constexpr (std::numeric_limits<std::size_t>::digits >= 64) {
        for (const auto& reference: references) {
            const MultiplePrecision p(std::size_t{reference.bits});
            const FloatMP unit(1, p);
            const FloatMP tiny(Dyadic(Integer(1), static_cast<std::size_t>(reference.scale)), p);
            // Construct the exact input through native division and
            // multiplication, and verify its metadata before powering.
            const auto magnitude = mul(near, div(near, unit, tiny),
                                       FloatMP(reference.significand, p));
            ARIADNE_TESTING_EXPECT_EQUAL(magnitude.exponent(), reference.scale);
            ARIADNE_TESTING_PROVE(compare(magnitude.significand(),
                                          BigUnsigned(reference.significand)) == 0);
            for (bool negative: {false, true}) {
                const bool result_negative = negative && (reference.degree % 2u != 0u);
                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                    const bool carry = (mode == FloatMP::ROUND_TO_NEAREST && reference.nearest_up) ||
                                       (result_negative ? mode == FloatMP::ROUND_DOWNWARD
                                                        : mode == FloatMP::ROUND_UPWARD);
                    const auto expected = carry ? FloatMP::inf(p) : FloatMP::max(p);
                    const auto result = pow(mode, negative ? -magnitude : magnitude, reference.degree);
                    ARIADNE_TESTING_PROVE(result == (result_negative ? -expected : expected));
                    ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
                }
            }
        }
    }

    // Independent exact dyadic/ratio cases for the mixed binary64
    // rounding path: in units of 2^INT64_MAX the last finite p=2
    // significand is 3, its nearest midpoint is 7/2, and the next
    // binade starts at 4. A tie rounds to the even next binade.
    const MultiplePrecision p(2_bits);
    const auto largest = FloatMP::max(p);
    const auto leading = next(down, largest);
    for (bool negative: {false, true}) {
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            const auto check_carry = [&](const FloatMP& result, bool nearest_up) {
                const bool carry = (mode == FloatMP::ROUND_TO_NEAREST && nearest_up) ||
                                   (negative ? mode == FloatMP::ROUND_DOWNWARD
                                             : mode == FloatMP::ROUND_UPWARD);
                const auto expected = carry ? FloatMP::inf(p) : largest;
                ARIADNE_TESTING_PROVE(result == (negative ? -expected : expected));
                ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), p);
            };
            const auto input = negative ? -largest : largest;
            check_carry(mul(mode, input, ExactDouble(1.125)), false); // 27/8
            check_carry(mul(mode, input, ExactDouble(1.25)), true);   // 15/4
            check_carry(mul(mode, negative ? -leading : leading,
                            ExactDouble(1.75)),
                        true);                                        // 7/2, tie
            check_carry(div(mode, input, ExactDouble(0.875)), false); // 24/7
            check_carry(div(mode, input, ExactDouble(0.8125)), true); // 48/13
            bool raised = false;
            try {
                (void)mul(mode, input, ExactDouble(1.5)); // 9/2, outside binade
            } catch (const std::overflow_error& e) {
                raised = std::string(e.what()) == "FloatMP exponent overflow";
            }
            ARIADNE_TESTING_PROVE(raised);
        }
    }
}

void TestFloatStandalone::test_floatmp_ieee_conversion_boundaries() {
    const MultiplePrecision precision(128_bits);
    const auto largest = FloatMP::max(precision);
    const auto smallest = FloatMP::min(precision);
    const FloatMP outside_double(TwoExp(2048), precision);
    const FloatMP near_two(Dyadic(Integer(0x3fffffffffffffULL), 53u), precision);
    std::array<BigUnsigned::Limb, 16u> boundary_words{};
    boundary_words.back() = 0xfffffffffffffc00ULL; // 2^1024-2^970, the overflow halfway point.
    const FloatMP overflow_halfway(Integer::from_magnitude(BigUnsigned(boundary_words), false), precision);
    struct Row {
        FloatMP::Rounding mode;
        std::uint64_t overflow_positive, overflow_negative;
        std::uint64_t underflow_positive, underflow_negative;
        std::uint64_t carry_positive, carry_negative;
    };
    const std::array<Row, 4u> rows = {
        Row{ FloatMP::ROUND_TO_NEAREST, 0x7ff0000000000000ULL, 0xfff0000000000000ULL,
            0u, 0x8000000000000000ULL, 0x4000000000000000ULL, 0xc000000000000000ULL},
        Row{   FloatMP::ROUND_DOWNWARD, 0x7fefffffffffffffULL, 0xfff0000000000000ULL,
            0u, 0x8000000000000001ULL, 0x3fffffffffffffffULL, 0xc000000000000000ULL},
        Row{     FloatMP::ROUND_UPWARD, 0x7ff0000000000000ULL, 0xffefffffffffffffULL,
            1u, 0x8000000000000000ULL, 0x4000000000000000ULL, 0xbfffffffffffffffULL},
        Row{FloatMP::ROUND_TOWARD_ZERO, 0x7fefffffffffffffULL, 0xffefffffffffffffULL,
            0u, 0x8000000000000000ULL, 0x3fffffffffffffffULL, 0xbfffffffffffffffULL}
    };
    RoundingSession<FloatMP> ambient;
    for (const auto& row: rows) {
        ambient.set(row.mode);
        for (const auto& value: {largest, outside_double, overflow_halfway}) {
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(value.get_d()), row.overflow_positive);
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>((-value).get_d()), row.overflow_negative);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(smallest.get_d()), row.underflow_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>((-smallest).get_d()), row.underflow_negative);
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(near_two.get_d()), row.carry_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>((-near_two).get_d()), row.carry_negative);
        const FloatMP short_one(1, MultiplePrecision(2_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(short_one.get_d()), 0x3ff0000000000000ULL);
    }
}

void TestFloatStandalone::test_floatmp_scalar_ratio_limits() {
    const auto largest_word = std::numeric_limits<std::uint64_t>::max();
    const MultiplePrecision precision(64_bits);
    const Rational source{Integer(largest_word - 1u), Integer(largest_word)};
    // 2^64*(d-1)/d=2^64-1-1/d, so the floor is 2^64-2;
    // nearest and upward retain 2^64-1. A final increment never wraps.
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        const auto image = FloatMP(source, mode, precision);
        const auto expected = (mode == FloatMP::ROUND_DOWNWARD || mode == FloatMP::ROUND_TOWARD_ZERO)
                                ? largest_word - 1u
                                : largest_word;
        ARIADNE_TESTING_EXPECT_EQUAL(image.significand().limb(0u), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(image.exponent(), FloatMP::Exponent(-64));
    }
    const MultiplePrecision short_precision(2_bits);
    const Rational short_source(11, 3);
    ARIADNE_TESTING_PROVE(FloatMP(short_source, near, short_precision) == FloatMP(4, short_precision));
    ARIADNE_TESTING_PROVE(FloatMP(short_source, up, short_precision) == FloatMP(4, short_precision));
    ARIADNE_TESTING_PROVE(FloatMP(short_source, down, short_precision) == FloatMP(3, short_precision));
}

void TestFloatStandalone::test_floatmp_computational_limits() {
    const MultiplePrecision precision(128_bits);
    // The new fixture assertion requires ctx() from the enclosing instance.
    const auto expect_overflow = [this](auto operation) {
        bool raised = false;
        try {
            (void)operation();
        } catch (const std::overflow_error&) {
            raised = true;
        }
        ARIADNE_TESTING_PROVE(raised);
    };
    // These compact native inputs hit resource guards BEFORE a Taylor
    // series or an enormous exact rational power can be constructed.
    expect_overflow([&] { return exp(near, FloatMP(TwoExp(2050), precision)); });
    // The existing exp reduction guard needs at most 2048 halvings.
    // First work=p+32 gives reduction_bits=6 at 53/128 bits and
    // reduction_bits=16 at 512 bits. Test the first rejected argument
    // without evaluating the huge permitted boundary itself.
    for (unsigned bits: {53u, 128u, 512u}) {
        const MultiplePrecision p(std::size_t{bits});
        const FloatMP limit(TwoExp(bits == 512u ? 2032 : 2042), p);
        const auto maximum = FloatMP::max(p);
        for (auto magnitude: {next(up, limit), FloatMP(TwoExp(2050), p),
                              next(down, maximum), maximum}) {
            for (bool negative: {false, true}) {
                const auto x = negative ? -magnitude : magnitude;
                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                    expect_overflow([&] { return exp(mode, x); });
                }
            }
        }
    }
    // These arguments are inside the reduction cap but their exact exp
    // is outside the native exponent range (e>2 implies exp(2^64)>2^(2^64)).
    for (auto p: {MultiplePrecision(53_bits), precision}) {
        for (bool negative: {false, true}) {
            const FloatMP magnitude(TwoExp(64), p);
            const auto x = negative ? -magnitude : magnitude;
            for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                             FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO})
                expect_overflow([&] { return exp(mode, x); });
        }
    }
    expect_overflow([&] { return sin(near, FloatMP(TwoExp(4097), precision)); });
    expect_overflow([&] { return pow(near, FloatMP::min(precision), Nat(2)); });
    // The short evaluator runs before the inverse-domain preflight.
    // Even at short precisions, the first argument outside either
    // endpoint must still be rejected in every requested rounding mode.
    for (auto p: {MultiplePrecision(53_bits), MultiplePrecision(64_bits)}) {
        const auto magnitude = next(up, FloatMP(1, p));
        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            ARIADNE_TESTING_PROVE(asin(mode, magnitude).is_nan());
            ARIADNE_TESTING_PROVE(asin(mode, -magnitude).is_nan());
            ARIADNE_TESTING_PROVE(acos(mode, magnitude).is_nan());
            ARIADNE_TESTING_PROVE(acos(mode, -magnitude).is_nan());
        }
    }
    // The native maximum has a compact significand but an enormous binary
    // exponent. Domain and resource checks must precede Rational import.
    for (auto p: {MultiplePrecision(53_bits), precision}) {
        const auto maximum = FloatMP::max(p);
        const auto just_over_limit = next(up, FloatMP(TwoExp(4096), p));
        for (auto magnitude: {maximum, just_over_limit}) {
            for (bool negative: {false, true}) {
                const auto x = negative ? -magnitude : magnitude;
                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                    ARIADNE_TESTING_PROVE(asin(mode, x).is_nan());
                    ARIADNE_TESTING_PROVE(acos(mode, x).is_nan());
                    expect_overflow([&] { return sin(mode, x); });
                    expect_overflow([&] { return cos(mode, x); });
                    expect_overflow([&] { return tan(mode, x); });
                }
            }
        }
    }
}

void TestFloatStandalone::test_floatmp_exact_series_thresholds() {
    // With p=128 exp_series receives work=p+40=168. This input
    // makes its first fixed-point term EXACTLY the stopping threshold.
    // 0<exp(y)-1<2y and 0<1-exp(-y)<y put both inside half an ulp.
    const MultiplePrecision exp_precision(128_bits);
    const FloatMP exp_input(Dyadic(1, 168u), exp_precision);
    const FloatMP exp_one(1, exp_precision);
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        const auto positive_expected = mode == FloatMP::ROUND_UPWARD
                                         ? next(RoundUpward{}, exp_one)
                                         : exp_one;
        const auto negative_expected = (mode == FloatMP::ROUND_DOWNWARD ||
                                        mode == FloatMP::ROUND_TOWARD_ZERO)
                                         ? next(RoundDownward{}, exp_one)
                                         : exp_one;
        ARIADNE_TESTING_PROVE(exp(mode, exp_input) == positive_expected);
        ARIADNE_TESTING_PROVE(exp(mode, neg(exp_input)) == negative_expected);
    }
    // p=129 gives the cosine kernel work=161. For y=2^-80,
    // its first omitted term Q*y*y/2 equals 2^guard exactly.
    // 0<1-cos(y)<y*y/2 is far below half the spacing beneath 1.
    const MultiplePrecision cos_precision(129_bits);
    const FloatMP cos_input(Dyadic(1, 80u), cos_precision);
    const FloatMP cos_one(1, cos_precision);
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        const auto expected = (mode == FloatMP::ROUND_DOWNWARD ||
                               mode == FloatMP::ROUND_TOWARD_ZERO)
                                ? next(RoundDownward{}, cos_one)
                                : cos_one;
        ARIADNE_TESTING_PROVE(cos(mode, cos_input) == expected);
        ARIADNE_TESTING_PROVE(cos(mode, neg(cos_input)) == expected);
    }
}

void TestFloatStandalone::test_floatmp_public_edge_paths() {
    const MultiplePrecision precision(128_bits);
    const FloatMP one(1, precision);
    // A short subnormal reaches the general binary64 converter while
    // retaining every source bit: there are no discarded bits to round.
    const FloatMP exact_subnormal(Dyadic(1, 1023u), MultiplePrecision(2_bits));
    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
        RoundingSession<FloatMP> rounding_scope;
        rounding_scope.set(mode);
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(exact_subnormal.get_d()),
                                     std::uint64_t{0x0008000000000000});
    }
    ARIADNE_TESTING_PROVE(ceil(one) == one);
    ARIADNE_TESTING_PROVE(round(FloatMP(Dyadic(9, 3u), precision)) == one);
    ARIADNE_TESTING_PROVE(abs(near, one) == one);
    ARIADNE_TESTING_PROVE(abs(near, neg(one)) == one);

    // Reading a malformed exponent preserves the old value. Uppercase E
    // and nondigit mantissa prefixes are valid, and punctuation is retained.
    FloatMP parsed(7, precision);
    std::istringstream malformed("2e3.4:");
    malformed >> parsed;
    ARIADNE_TESTING_PROVE(malformed.fail());
    ARIADNE_TESTING_PROVE(parsed == FloatMP(7, precision));
    std::istringstream valid("-.5E+2:");
    valid >> parsed;
    ARIADNE_TESTING_PROVE(!valid.fail());
    ARIADNE_TESTING_PROVE(parsed == FloatMP(-50, precision));
    ARIADNE_TESTING_EXPECT_EQUAL(valid.peek(), int(':'));

    const MultiplePrecision two_bits(2_bits), three_bits(3_bits);
    const FloatMP broad(8, three_bits), narrow(1, two_bits);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(broad, narrow), Comparison::GREATER);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(narrow, broad), Comparison::LESS);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(FloatMP(1, three_bits), narrow), Comparison::EQUAL);
    ARIADNE_TESTING_EXPECT_EQUAL(cmp(FloatMP(Dyadic(7, 2u), three_bits),
                                     FloatMP(Dyadic(3, 1u), two_bits)),
                                 Comparison::GREATER);

    for (bool negative: {false, true}) {
        const auto signed_zero = FloatMP::zero(128u, negative);
        const auto shifted_zero = shft(signed_zero, Int(3));
        ARIADNE_TESTING_PROVE(shifted_zero.is_zero());
        ARIADNE_TESTING_EXPECT_EQUAL(shifted_zero.negative(), negative);
        const auto infinite_source = FloatMP::infinity(128u, negative);
        const auto shifted_infinity = shft(infinite_source, Int(-3));
        ARIADNE_TESTING_PROVE(shifted_infinity.is_inf());
        ARIADNE_TESTING_EXPECT_EQUAL(shifted_infinity.negative(), negative);
        const auto squared_infinity = pow(near, infinite_source, Nat(2));
        ARIADNE_TESTING_PROVE(squared_infinity.is_inf() && !squared_infinity.negative());
        const auto cubed_infinity = pow(near, infinite_source, Nat(3));
        ARIADNE_TESTING_PROVE(cubed_infinity.is_inf());
        ARIADNE_TESTING_EXPECT_EQUAL(cubed_infinity.negative(), negative);
    }
    ARIADNE_TESTING_PROVE(shft(FloatMP::nan(precision), Int(3)).is_nan());

    // 0<y-tanh(y)<y^3, far below half the spacing at this y. Unlike
    // an exact power of two, its predecessor keeps the same binade.
    const FloatMP tiny(Dyadic(3, 256u), precision);
    const auto tiny_predecessor = next(RoundDownward{}, tiny);
    ARIADNE_TESTING_PROVE(tanh(near, tiny) == tiny);
    ARIADNE_TESTING_PROVE(tanh(down, tiny) == tiny_predecessor);
    ARIADNE_TESTING_PROVE(tanh(up, tiny) == tiny);
    ARIADNE_TESTING_PROVE(tanh(FloatMP::ROUND_TOWARD_ZERO, tiny) == tiny_predecessor);
    ARIADNE_TESTING_PROVE(tanh(near, neg(tiny)) == neg(tiny));
    ARIADNE_TESTING_PROVE(tanh(down, neg(tiny)) == neg(tiny));
    ARIADNE_TESTING_PROVE(tanh(up, neg(tiny)) == neg(tiny_predecessor));
    ARIADNE_TESTING_PROVE(tanh(FloatMP::ROUND_TOWARD_ZERO, neg(tiny)) == neg(tiny_predecessor));

    // sum(k=0..3,1/k!)<e<sum(k=0..4,1/k!)+1/100:
    // 8/3<e<1631/600<30/11. Raising the positive bounds to the
    // fourth power proves 48<exp(4)<56. At p=2 the enclosing
    // representable values are 48 and 64, with midpoint 56.
    const FloatMP four(4, two_bits);
    ARIADNE_TESTING_PROVE(exp(near, four) == FloatMP(48, two_bits));
    ARIADNE_TESTING_PROVE(exp(down, four) == FloatMP(48, two_bits));
    ARIADNE_TESTING_PROVE(exp(up, four) == FloatMP(64, two_bits));
    ARIADNE_TESTING_PROVE(exp(FloatMP::ROUND_TOWARD_ZERO, four) == FloatMP(48, two_bits));
}

// Native exponent limits are represented as metadata, never enormous
// Rational inputs. The fixture's exact results come from a standalone oracle.
void TestFloatStandalone::test_floatmp_log_native_exponents() {
    std::ifstream data(ARIADNE_TEST_DATA_DIR "/floatmp_log_native.tsv");
    if (!data)
        throw std::runtime_error("Missing floatmp_log_native.tsv");
    std::set<std::tuple<unsigned, char, std::string>> keys;
    std::string line;
    while (std::getline(data, line)) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        unsigned bits;
        char mode;
        std::string source, numerator, denominator, extra;
        if (!(fields >> bits >> mode >> source >> numerator >> denominator) || (fields >> extra) ||
            (mode != 'N' && mode != 'D' && mode != 'U' && mode != 'Z') ||
            (source != "min" && source != "max") ||
            !keys.emplace(bits, mode, source).second) {
            throw std::runtime_error("Malformed floatmp_log_native.tsv");
        }
        const MultiplePrecision precision(static_cast<std::size_t>(bits));
        const auto input = source == "min" ? FloatMP::min(precision) : FloatMP::max(precision);
        const auto rounding = mode == 'N' ? FloatMP::ROUND_TO_NEAREST : mode == 'D' ? FloatMP::ROUND_DOWNWARD
                                                                  : mode == 'U'     ? FloatMP::ROUND_UPWARD
                                                                                    : FloatMP::ROUND_TOWARD_ZERO;
        const Rational expected{Integer(String(numerator)), Integer(String(denominator))};
        ARIADNE_TESTING_NOTE("log native " << source << " precision " << bits << " mode " << mode);
        const auto image = log(rounding, input);
        ARIADNE_TESTING_PROVE(image.is_finite());
        ARIADNE_TESTING_EXPECT_EQUAL(image.precision(), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image), expected);
    }
    if (keys.size() != 32u)
        throw std::runtime_error("Incomplete native logarithm oracle");
}

void TestFloatStandalone::test_floatmp_elementary_specials() {
    const MultiplePrecision precision(128_bits);
    const auto quiet_nan = FloatMP::nan(precision);
    ARIADNE_TESTING_PROVE(is_nan(sqrt(near, quiet_nan)));
    ARIADNE_TESTING_PROVE(is_nan(sqrt(near, FloatMP(-1, precision))));
    ARIADNE_TESTING_PROVE(is_nan(log(near, quiet_nan)));
    ARIADNE_TESTING_PROVE(is_nan(log(near, FloatMP(-1, precision))));
    ARIADNE_TESTING_PROVE(is_nan(exp(near, quiet_nan)));
    using Integral = FloatMP (*)(const FloatMP&);
    const std::array<Integral, 3u> integral_operations = {
        +[](const FloatMP& x) { return floor(x); },
        +[](const FloatMP& x) { return ceil(x); },
        +[](const FloatMP& x) { return round(x); }};
    for (auto operation: integral_operations) {
        ARIADNE_TESTING_PROVE(is_nan(operation(quiet_nan)));
        const FloatMP scaled_integer(4, MultiplePrecision(2_bits));
        ARIADNE_TESTING_PROVE(operation(scaled_integer) == scaled_integer);
        for (bool negative: {false, true}) {
            const auto infinity_image = operation(FloatMP::infinity(128u, negative));
            ARIADNE_TESTING_PROVE(infinity_image.is_inf());
            ARIADNE_TESTING_EXPECT_EQUAL(infinity_image.negative(), negative);
            const auto zero_image = operation(FloatMP::zero(128u, negative));
            ARIADNE_TESTING_PROVE(zero_image.is_zero());
            ARIADNE_TESTING_EXPECT_EQUAL(zero_image.negative(), negative);
        }
    }
    for (bool negative: {false, true}) {
        const auto infinite_source = FloatMP::infinity(128u, negative);
        const auto root_image = sqrt(near, infinite_source);
        const auto log_image = log(near, infinite_source);
        const auto exp_image = exp(near, infinite_source);
        if (negative) {
            ARIADNE_TESTING_PROVE(root_image.is_nan());
            ARIADNE_TESTING_PROVE(log_image.is_nan());
            ARIADNE_TESTING_PROVE(exp_image.is_zero() && !exp_image.negative());
        } else {
            ARIADNE_TESTING_PROVE(root_image.is_inf() && !root_image.negative());
            ARIADNE_TESTING_PROVE(log_image.is_inf() && !log_image.negative());
            ARIADNE_TESTING_PROVE(exp_image.is_inf() && !exp_image.negative());
        }
        const auto zero = FloatMP::zero(128u, negative);
        const auto root_zero = sqrt(near, zero);
        ARIADNE_TESTING_PROVE(root_zero.is_zero());
        ARIADNE_TESTING_EXPECT_EQUAL(root_zero.negative(), negative);
        const auto log_zero = log(near, zero);
        ARIADNE_TESTING_PROVE(log_zero.is_inf() && log_zero.negative());
        ARIADNE_TESTING_PROVE(exp(near, zero) == FloatMP(1, precision));
    }
}

void TestFloatStandalone::add_cases_before_precision(Ariadne::Testing::Suite& suite) {
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_checked_precision_arithmetic);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_decimal_extreme_scales);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_special_arithmetic);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_neighbor_limits);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_transcendental_specials);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_tiny_transcendentals);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_tiny_transcendentals);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_half_pi_limits);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_scaled_exponential);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_scaled_activations);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_large_trigonometric_oracle);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_exponential_exponent_boundaries);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_scaled_rounding_carry);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_ieee_conversion_boundaries);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_elementary_specials);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_log_native_exponents);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_public_edge_paths);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_exact_series_thresholds);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_scalar_ratio_limits);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_computational_limits);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_ratio_ties_and_carry);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_negative_power_specials);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_negative_powers);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_positive_powers);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_mixed_precision_arithmetic);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_mixed_exact_comparisons);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_mixed_binary_arithmetic);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_exact_conversions);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_exponent_limit_oracle);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_precision_contracts);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_construction_oracle);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_minmax_oracle);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_unary_wrappers);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_rounding_exception_safety);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_rounding_mode_contract);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_rounding_fallbacks);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_certificate_boundaries);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_certificate_boundaries);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_sine_outside_certificate);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatdp_displaced_trigonometric_enclosures);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_float_literals);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_directed_bound_oracles);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_builtin_runtime);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_double_runtime);
}

void TestFloatStandalone::add_cases_after_precision(Ariadne::Testing::Suite& suite) {
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_exact_dyadic_export);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_significand_storage);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_floatmp_native_ratio_rounding);
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestFloatStandalone, test_native_decimal_format);
}

int main(int argc, char** argv) {
    std::cout << std::setprecision(20);
    std::cerr << std::setprecision(20);
    Ariadne::Testing::Suite suite("float");
    TestFloatStandalone::add_cases_before_precision(suite);
    TestFloat<DoublePrecision>::add_cases(suite, "FloatDP", dp);
    TestFloat<MultiplePrecision>::add_cases(suite, "FloatMP 128", MultiplePrecision(128_bits));
    TestFloatStandalone::add_cases_after_precision(suite);
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
