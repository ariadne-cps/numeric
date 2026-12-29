/***************************************************************************
 *            test_float_bounds.cpp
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

#include <cassert>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "numeric/builtin.hpp"
#include "numeric/decimal.hpp"
#include "numeric/float.decl.hpp"
#include "numeric/float_bounds.hpp"
#include "numeric/float_error.hpp"
#include "numeric/float_lower_bound.hpp"
#include "numeric/float_upper_bound.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/lower_number.hpp"
#include "numeric/rational.hpp"
#include "numeric/upper_number.hpp"
#include "test_floats.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;
using namespace std;

namespace {

template<class PR>
constexpr bool check_float_bounds_concept() {
    using R = RawFloat<PR>;
    using B = FloatBounds<PR>;
    return requires(PR pr, Nat m, Int n, R a, R b, B x, B y) {
        B(pr);
        B(n, pr);
        B(m, pr);
        B(a);
        B(a, b);
        B(n, m, pr);
        x = a;
        x = y;
        nul(x);
        pos(x);
        neg(x);
        hlf(x);
        sqr(x);
        rec(x);
        +x;
        -x;
        x + y;
        x - y;
        x * y;
        x / y;
        add(x, y);
        sub(x, y);
        mul(x, y);
        div(x, y);
        pow(x, m);
        pow(x, n);
        max(x, y);
        min(x, y);
        abs(x);
        sqrt(x);
        exp(x);
        log(x);
        sin(x);
        cos(x);
        tan(x);
        atan(x);
        x.precision();
        x.lower_raw();
        x.upper_raw();
    };
}

static_assert(check_float_bounds_concept<DoublePrecision>());
static_assert(check_float_bounds_concept<MultiplePrecision>());

class TestBoundsEndpointOwnership : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    Void test_endpoint_ownership() {
        using B = Bounds<FloatMP>;
        const auto check_endpoint = [&](const FloatMP& actual, const FloatMP& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), expected.precision());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.is_nan(), expected.is_nan());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.is_inf(), expected.is_inf());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.exponent(), expected.exponent());
            ARIADNE_TESTING_PROVE(compare(actual.significand(), expected.significand()) == 0);
        };
        const auto check_bounds = [&](const B& actual, const FloatMP& lo, const FloatMP& hi) {
            check_endpoint(actual.lower_raw(), lo);
            check_endpoint(actual.upper_raw(), hi);
        };
        for (unsigned bits: {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision precision(bits);
            const FloatMP sparse(3, precision);
            const FloatMP dense(Integer::from_magnitude(FloatMP::max(precision).significand(), false), precision);
            const FloatMP zero_value(0, precision);
            const FloatMP infinity_value = FloatMP::inf(precision);
            const FloatMP nan_value = FloatMP::nan(precision);
            const std::vector<std::pair<FloatMP, FloatMP>> endpoints{
                {                 sparse,                   dense},
                {                 -dense,                 -sparse},
                {                 -dense,                  sparse},
                {             zero_value,             -zero_value},
                {            -zero_value,              zero_value},
                {             zero_value,                   dense},
                {                 -dense,              zero_value},
                {        -infinity_value,                   dense},
                {                 -dense,          infinity_value},
                {        -infinity_value,          infinity_value},
                {              nan_value,               nan_value},
                {FloatMP::min(precision), FloatMP::max(precision)},
                {                 sparse,              zero_value}
            };
            for (const auto& pair: endpoints) {
                const auto& lo = pair.first;
                const auto& hi = pair.second;
                const B copied(lo, hi);
                check_bounds(copied, lo, hi);
                const B temporary{FloatMP(lo), FloatMP(hi)};
                check_bounds(temporary, lo, hi);
                FloatMP owned_lo(lo), owned_hi(hi);
                const bool lower_heap = owned_lo.significand().size() > BigUnsigned::inline_capacity;
                const bool upper_heap = owned_hi.significand().size() > BigUnsigned::inline_capacity;
                ARIADNE_TESTING_EXPECT_EQUAL(owned_lo.significand().has_heap_limbs(), lower_heap);
                ARIADNE_TESTING_EXPECT_EQUAL(owned_hi.significand().has_heap_limbs(), upper_heap);
                const auto* lower_storage = owned_lo.significand().limbs().data();
                const auto* upper_storage = owned_hi.significand().limbs().data();
                const B transferred(std::move(owned_lo), std::move(owned_hi));
                check_bounds(transferred, lo, hi);
                if (lower_heap)
                    ARIADNE_TESTING_PROVE(transferred.lower_raw().significand().limbs().data() == lower_storage);
                else
                    check_endpoint(owned_lo, lo);
                if (upper_heap)
                    ARIADNE_TESTING_PROVE(transferred.upper_raw().significand().limbs().data() == upper_storage);
                else
                    check_endpoint(owned_hi, hi);
                // Moved-from values may be assigned a fresh representation.
                owned_lo = sparse;
                owned_hi = dense;
                check_bounds(transferred, lo, hi);
                // Exercise both mixed value categories, which continue to copy.
                check_bounds(B(FloatMP(lo), hi), lo, hi);
                check_bounds(B(lo, FloatMP(hi)), lo, hi);
                FloatMP shared_endpoint(lo);
                const auto* shared_storage = shared_endpoint.significand().limbs().data();
                const B shared(std::move(shared_endpoint), std::move(shared_endpoint));
                check_bounds(shared, lo, lo);
                if (lower_heap) {
                    ARIADNE_TESTING_PROVE(shared.upper_raw().significand().limbs().data() == shared_storage);
                    ARIADNE_TESTING_PROVE(shared.lower_raw().significand().limbs().data() != shared_storage);
                } else {
                    check_endpoint(shared_endpoint, lo);
                }
                check_bounds(copied, lo, hi);
            }

            // Previously heap-owning objects may retain unused capacity.
            // A special value at any precision still has no active heap limbs.
            FloatMP recycled(3, MultiplePrecision(1024u));
            ARIADNE_TESTING_PROVE(recycled.significand().has_heap_limbs());
            recycled = zero_value;
            ARIADNE_TESTING_PROVE(!recycled.significand().has_heap_limbs());
            const B recycled_bounds(std::move(recycled), FloatMP(dense));
            check_bounds(recycled_bounds, zero_value, dense);
            check_endpoint(recycled, zero_value);

            FloatMP different_lo(sparse);
            FloatMP different_hi(1, MultiplePrecision(bits + 1u));
            const FloatMP original_hi(different_hi);
            ARIADNE_TESTING_EXPECT_EXCEPTION(B(std::move(different_lo), std::move(different_hi)));
            check_endpoint(different_lo, sparse);
            check_endpoint(different_hi, original_hi);

            const FloatMP high_value = add(up, sparse, dense);
            const B positive(sparse, high_value);
            const B crossing(-dense, high_value);
            const PositiveBounds<FloatMP> positive_owned{FloatMP(sparse), FloatMP(high_value)};
            check_bounds(positive_owned, sparse, high_value);
            check_bounds(add(positive, crossing), add(down, sparse, crossing.lower_raw()),
                         add(up, high_value, crossing.upper_raw()));
            check_bounds(sub(positive, crossing), sub(down, sparse, crossing.upper_raw()),
                         sub(up, high_value, crossing.lower_raw()));
            check_bounds(mul(positive, positive), mul(down, sparse, sparse),
                         mul(up, high_value, high_value));
            check_bounds(div(positive, positive), div(down, sparse, high_value),
                         div(up, high_value, sparse));
            check_bounds(div(positive, crossing), -infinity_value, infinity_value);
            check_bounds(sqr(positive), mul(down, sparse, sparse),
                         mul(up, high_value, high_value));
            check_bounds(sqr(crossing), zero_value,
                         max(mul(up, dense, dense), mul(up, high_value, high_value)));
            check_bounds(rec(positive), rec(down, high_value), rec(up, sparse));
            check_bounds(rec(crossing), -infinity_value, infinity_value);
            check_bounds(rec(B(zero_value)), FloatMP(1, precision), FloatMP(-1, precision));
            check_bounds(neg(positive), neg(high_value), neg(sparse));
            check_bounds(hlf(positive), hlf(sparse), hlf(high_value));
            // Fused interval FMA rounds each selected corner only once.
            // Retain the endpoint representation checks, but use the
            // directed fused scalar operations as the reference.
            check_bounds(fma(positive, positive, crossing),
                         fma(down, sparse, sparse, crossing.lower_raw()),
                         fma(up, high_value, high_value, crossing.upper_raw()));
            const MultiplePrecision wider(bits + 1u);
            const B wider_positive(FloatMP(2, wider), FloatMP(3, wider));
            check_bounds(mul(positive, wider_positive),
                         mul(down, sparse, wider_positive.lower_raw()),
                         mul(up, high_value, wider_positive.upper_raw()));
            check_bounds(div(positive, wider_positive),
                         div(down, sparse, wider_positive.upper_raw()),
                         div(up, high_value, wider_positive.lower_raw()));
            check_bounds(positive, sparse, high_value);
        }
    }
};

} // namespace

template<class PR>
class TestFloatBounds : public Ariadne::Testing::ContextFixture {
    typedef RawFloat<PR> RawFloatType;
    typedef FloatType<BoundedTag, PR> FloatBoundsType;
    typedef FloatType<ExactTag, PR> FloatValueType;

  private:
    PR pr;

  public:
    TestFloatBounds(Ariadne::Testing::Context& context, PR prec)
        : ContextFixture(context), pr(prec) {}

  private:
    inline FloatBoundsType make_float_bounds(ExactDouble l, ExactDouble u) { return FloatBoundsType(l, u, pr); }

  public:
    Void test_constructors();
    Void test_header_api();
    Void test_conversions();
    Void test_input();
    Void test_class();
    Void test_comparison();
    Void test_precision();
    Void test_inl_mixed_operations();
    Void test_tpl_api_and_branches();
    Void test_correct_rounded_arithmetic();
    Void test_accurate_rounded_arithmetic();
    Void test_exact_rounded_arithmetic();
    Void test_aliasing();
    Void test_monotone_functions();
    Void test_trigonometric_functions();
    Void test_native_trigonometric_interval_limits();
    Void regression_tests();
    static void add_cases(Ariadne::Testing::Suite& suite, const std::string& variant, PR precision);
};

template<class PR>
Void TestFloatBounds<PR>::test_header_api() {
    Decimal decimal_one(String("1.0"));
    Decimal decimal_two(String("2.0"));
    FloatBoundsType decimal_bounds(decimal_one, decimal_two, pr);
    ARIADNE_TESTING_EXPECT_SAME(decimal_bounds, FloatBoundsType(1, 2, pr));

    FloatBoundsType twoexp_bounds(TwoExp(1), pr);
    ARIADNE_TESTING_EXPECT_SAME(twoexp_bounds, FloatBoundsType(2, pr));

    RawFloatType raw_one(1, pr);
    FloatBoundsType assigned(pr);
    assigned = raw_one;
    ARIADNE_TESTING_EXPECT_SAME(assigned, FloatBoundsType(1, pr));

    FloatBoundsType source(1, 2, pr);

    if constexpr (Same<PR, MultiplePrecision>) {
        RawFloatType lower_mismatched(1, MultiplePrecision(64_bits));
        RawFloatType upper_mismatched(2, MultiplePrecision(128_bits));
        ARIADNE_TESTING_EXPECT_EXCEPTION(FloatBoundsType(lower_mismatched, upper_mismatched));
    }

    ValidatedNumber generic = source.generic();
    assigned = generic;
    ARIADNE_TESTING_EXPECT_SAME(assigned, source);

    FloatBoundsType created = source.create(generic);
    ARIADNE_TESTING_EXPECT_SAME(created, source);

    ARIADNE_TESTING_EXPECT_EQUAL(source.characteristics(), pr);
    ARIADNE_TESTING_EXPECT_NO_THROW(source.generic());

    ARIADNE_TESTING_EXPECT_SAME(sqr(FloatBoundsType(-2, -1, pr)), FloatBoundsType(1, 4, pr));
    ARIADNE_TESTING_EXPECT_SAME(sqr(FloatBoundsType(-2, 1, pr)), FloatBoundsType(0, 4, pr));

    ARIADNE_TESTING_PROVE(is_indeterminate(eq(FloatBoundsType(0, 2, pr), FloatBoundsType(1, 3, pr))));

    RawFloatType raw_zero(0, pr);
    ARIADNE_TESTING_EXPECT_SAME(asin(raw_zero), FloatBoundsType(0, pr));
    ARIADNE_TESTING_EXPECT_SAME(acos(raw_one), FloatBoundsType(0, pr));

    FloatBoundsType point(raw_one);
    ARIADNE_TESTING_PROVE(not possibly(point != raw_one));
    ARIADNE_TESTING_PROVE(definitely(point <= raw_one));
    ARIADNE_TESTING_PROVE(definitely(point >= raw_one));

    ARIADNE_TESTING_PROVE(definitely(raw_one == point));
    ARIADNE_TESTING_PROVE(not possibly(raw_one != point));
    ARIADNE_TESTING_PROVE(not possibly(raw_one < point));
    ARIADNE_TESTING_PROVE(not possibly(raw_one > point));
    ARIADNE_TESTING_PROVE(definitely(raw_one <= point));
    ARIADNE_TESTING_PROVE(definitely(raw_one >= point));
}

template<class PR>
Void TestFloatBounds<PR>::test_precision() {
    FloatBoundsType bx(Rational(1), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(bx.lower().precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(bx.upper().precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(max(bx, bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(min(bx, bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(abs(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx + bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx - bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx * bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx / bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(sqrt(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(exp(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(log(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(sin(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(tan(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(atan(bx).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx + 2u).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx - 2u).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx * 2u).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx / 2u).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx + 2).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx - 2).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx * 2).precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL((bx / 2).precision(), pr);

    ARIADNE_TESTING_EXPECT_EQUAL(abs(FloatBoundsType(-1, 2, pr)).lower().precision(), pr);
}

template<class PR>
Void TestFloatBounds<PR>::test_inl_mixed_operations() {
    FloatBoundsType x(-2, 3, pr);
    RawFloatType positive(2, pr);
    RawFloatType negative(-2, pr);
    RawFloatType zero(0, pr);

    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_add(x, positive),
        FloatBoundsType(0, 5, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_add(positive, x),
        FloatBoundsType(0, 5, pr));

    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_sub(x, positive),
        FloatBoundsType(-4, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_sub(positive, x),
        FloatBoundsType(-1, 4, pr));

    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_mul(x, positive),
        FloatBoundsType(-4, 6, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_mul(x, negative),
        FloatBoundsType(-6, 4, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_mul(positive, x),
        FloatBoundsType(-4, 6, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_mul(negative, x),
        FloatBoundsType(-6, 4, pr));

    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(x, positive),
        FloatBoundsType(-1, 1.5_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(x, negative),
        FloatBoundsType(-1.5_x, 1, pr));

    auto divided_by_zero = Operations<FloatBoundsType>::_div(x, zero);
    ARIADNE_TESTING_PROVE(is_inf(divided_by_zero.lower_raw()));
    ARIADNE_TESTING_PROVE(is_inf(divided_by_zero.upper_raw()));
    ARIADNE_TESTING_PROVE(divided_by_zero.lower_raw() < zero);
    ARIADNE_TESTING_PROVE(divided_by_zero.upper_raw() > zero);

    FloatBoundsType positive_denominator(1, 4, pr);
    FloatBoundsType negative_denominator(-4, -1, pr);
    FloatBoundsType crossing_zero(-1, 1, pr);

    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(positive, positive_denominator),
        FloatBoundsType(0.5_x, 2, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(negative, positive_denominator),
        FloatBoundsType(-2, -0.5_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(positive, negative_denominator),
        FloatBoundsType(-2, -0.5_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(
        Operations<FloatBoundsType>::_div(negative, negative_denominator),
        FloatBoundsType(0.5_x, 2, pr));

    auto divided_by_crossing = Operations<FloatBoundsType>::_div(positive, crossing_zero);
    ARIADNE_TESTING_PROVE(is_inf(divided_by_crossing.lower_raw()));
    ARIADNE_TESTING_PROVE(is_inf(divided_by_crossing.upper_raw()));
    ARIADNE_TESTING_PROVE(divided_by_crossing.lower_raw() < zero);
    ARIADNE_TESTING_PROVE(divided_by_crossing.upper_raw() > zero);
}

template<class PR>
Void TestFloatBounds<PR>::test_tpl_api_and_branches() {
    FloatLowerBound<PR> concrete_lower(-1, pr);
    FloatUpperBound<PR> concrete_upper(2, pr);
    ValidatedLowerNumber generic_lower(concrete_lower);
    ValidatedUpperNumber generic_upper(concrete_upper);

    FloatBoundsType mixed_upper(concrete_lower, generic_upper);
    FloatBoundsType mixed_lower(generic_lower, concrete_upper);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mixed_upper.lower_raw(), RawFloatType(-1, pr));
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mixed_upper.upper_raw(), RawFloatType(2, pr));
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mixed_lower.lower_raw(), RawFloatType(-1, pr));
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mixed_lower.upper_raw(), RawFloatType(2, pr));

    FloatBoundsType base(-1, 2, pr);
    FloatError<PR> error(1u, pr);
    FloatBoundsType widened = base.pm(error);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(widened.lower_raw(), RawFloatType(-2, pr));
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(widened.upper_raw(), RawFloatType(3, pr));

    ARIADNE_TESTING_EXPECT_NO_THROW(trunc(FloatBoundsType(1, 1, pr)));
    Dyadic delta(1, 30u);
    FloatBoundsType inexact(Dyadic(1) - delta, Dyadic(1) + delta, pr);
    FloatBoundsType truncated = trunc(inexact);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(truncated.lower_raw(), inexact.lower_raw());
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(truncated.upper_raw(), inexact.upper_raw());
    ARIADNE_TESTING_EXPECT_NO_THROW(trunc(inexact, Nat(40u)));

    // All supported floating-point bounds use the same public
    // zero-interval representation, including native FloatMP.
    {
        std::ostringstream zero_output;
        zero_output << FloatBoundsType(0, pr);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_output.str(), String("0.0[:]"));
    }

    if constexpr (Same<PR, MultiplePrecision>) {
        // A nonzero MP value may round to zero when converted to binary64.
        // Stream output must preserve its scale and enclose both endpoints.
        const auto check_output = [this](const FloatBoundsType& value) {
            std::ostringstream stream;
            stream << value;
            const String printed = stream.str();
            const auto colon = printed.find(':');
            ARIADNE_TESTING_PROVE(colon != String::npos);
            if (colon == String::npos || printed.size() < 3u)
                return;
            ARIADNE_TESTING_PROVE(printed.front() == '{' && printed.back() == '}');
            const Rational lower(Decimal(printed.substr(1u, colon - 1u)));
            const Rational upper(Decimal(printed.substr(colon + 1u, printed.size() - colon - 2u)));
            ARIADNE_TESTING_PROVE(lower <= Rational(value.lower_raw()));
            ARIADNE_TESTING_PROVE(upper >= Rational(value.upper_raw()));
            if (value.lower_raw() > RawFloatType(0, pr))
                ARIADNE_TESTING_PROVE(lower > Rational(0));
            if (value.upper_raw() < RawFloatType(0, pr))
                ARIADNE_TESTING_PROVE(upper < Rational(0));
        };
        const RawFloatType tiny(TwoExp(-1500), pr);
        const RawFloatType large(TwoExp(1500), pr);
        check_output(FloatBoundsType(tiny));
        check_output(FloatBoundsType(-tiny));
        check_output(FloatBoundsType(-tiny, tiny));
        check_output(FloatBoundsType(large));
        check_output(sigmoid(FloatBoundsType(-1000, pr)));
        check_output(softplus(FloatBoundsType(-1000, pr)));
    }

    // The endpoints meet, but the two intervals are not equal singleton
    // intervals: the second equality in eq() must evaluate to false.
    {
        FloatBoundsType left(1, 2, pr);
        FloatBoundsType right(0, 1, pr);
        ARIADNE_TESTING_PROVE(possibly(eq(left, right)));
        ARIADNE_TESTING_PROVE(not definitely(eq(left, right)));
    }

    ARIADNE_TESTING_EXPECT_SAME(cos(FloatBoundsType(-10, 10, pr)), FloatBoundsType(-1, 1, pr));
    ARIADNE_TESTING_EXPECT_NO_THROW(cos(FloatBoundsType(-3.2_q, 0.2_q, pr)));
    ARIADNE_TESTING_EXPECT_NO_THROW(cos(FloatBoundsType(-0.2_q, 3.2_q, pr)));
    ARIADNE_TESTING_EXPECT_NO_THROW(cos(FloatBoundsType(1.0_q, 4.0_q, pr)));

    FloatBoundsType empty(2, 1, pr);
    ARIADNE_TESTING_EXPECT_EXCEPTION(cos(empty));
    ARIADNE_TESTING_EXPECT_EXCEPTION(tan(empty));
}

template<class PR>
Void TestFloatBounds<PR>::test_conversions() {
    ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(FloatBounds<PR>(Dyadic(2), pr)), Integer(2));
    ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(FloatBounds<PR>(Dyadic(1), Dyadic(2), pr)), Integer(2));
    ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(FloatBounds<PR>(Dyadic(5, 2u), Dyadic(2), pr)), Integer(2));
    ARIADNE_TESTING_EXPECT_EQUAL(cast_integer(FloatBounds<PR>(Dyadic(7, 2u), Dyadic(9, 2u), pr)), Integer(2));
    ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(FloatBounds<PR>(Dyadic(9, 2u), Dyadic(11, 2u), pr)));
    ARIADNE_TESTING_EXPECT_EXCEPTION(cast_integer(FloatBoundsType(-0.75_x, -0.625_x, pr)));
}

// Test that interval arithmetic is rounded correctly,
// without paying attention to accuracy issues.
template<class PR>
Void TestFloatBounds<PR>::test_correct_rounded_arithmetic() {
    FloatBoundsType onethird = FloatBoundsType(1, pr) / FloatBoundsType(3, pr);
    ARIADNE_TESTING_EXPECT_LESS(onethird.lower_raw(), onethird.upper_raw());
    FloatBoundsType one_approx = onethird * FloatBoundsType(3, pr);
    ARIADNE_TESTING_EXPECT_LESS(one_approx.lower_raw(), 1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(one_approx.upper_raw(), 1.0_x);
}

// Test that interval arithmetic gives the most accurate rounded values
template<class PR>
Void TestFloatBounds<PR>::test_accurate_rounded_arithmetic() {
    if constexpr (Same<PR, DoublePrecision>) {
        ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(1, pr) / FloatBoundsType(3, pr), FloatBoundsType(0.33333333333333331_pr, 0.33333333333333337_pr, pr));
        ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(2, pr) / FloatBoundsType(5, pr), FloatBoundsType(0.39999999999999997_pr, 0.40000000000000002_pr, pr));

        ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(3, 5, pr), -1), FloatBoundsType(0.19999999999999998_pr, 0.33333333333333337_pr, pr));
        ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(3, 5, pr), -2), FloatBoundsType(0.039999999999999986955_pr, 0.11111111111111114658_pr, pr));
    }
}

// Test that interval arithmetic gives exact values if possible
template<class PR>
Void TestFloatBounds<PR>::test_exact_rounded_arithmetic() {
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) + FloatBoundsType(2, 4, pr), FloatBoundsType(7, 11, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) - FloatBoundsType(2, 6, pr), FloatBoundsType(-1, 5, pr));

    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) * FloatBoundsType(2, 4, pr), FloatBoundsType(10, 28, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) * FloatBoundsType(-2, 4, pr), FloatBoundsType(-14, 28, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) * FloatBoundsType(-4, -2, pr), FloatBoundsType(-28, -10, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, 5, pr) * FloatBoundsType(2, 4, pr), FloatBoundsType(-28, 20, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, 5, pr) * FloatBoundsType(-2, 4, pr), FloatBoundsType(-28, 20, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, 5, pr) * FloatBoundsType(-4, -2, pr), FloatBoundsType(-20, 28, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, -5, pr) * FloatBoundsType(2, 4, pr), FloatBoundsType(-28, -10, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, -5, pr) * FloatBoundsType(-2, 4, pr), FloatBoundsType(-28, 14, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, -5, pr) * FloatBoundsType(-4, -2, pr), FloatBoundsType(10, 28, pr));

    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) / FloatBoundsType(2, 4, pr), FloatBoundsType(1.25_x, 3.50_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(5, 7, pr) / FloatBoundsType(-4, -2, pr), FloatBoundsType(-3.50_x, -1.25_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, 5, pr) / FloatBoundsType(2, 4, pr), FloatBoundsType(-3.50_x, 2.50_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, 5, pr) / FloatBoundsType(-4, -2, pr), FloatBoundsType(-2.50_x, 3.5_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, -5, pr) / FloatBoundsType(2, 4, pr), FloatBoundsType(-3.50_x, -1.25_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(FloatBoundsType(-7, -5, pr) / FloatBoundsType(-4, -2, pr), FloatBoundsType(1.25_x, 3.50_x, pr));

    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 0u), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 0u), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 0u), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 0u), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 1u), FloatBoundsType(5, 7, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 1u), FloatBoundsType(-5, 7, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 1u), FloatBoundsType(-7, 5, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 1u), FloatBoundsType(-7, -5, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 2u), FloatBoundsType(25, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 2u), FloatBoundsType(0, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 2u), FloatBoundsType(0, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 2u), FloatBoundsType(25, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 3u), FloatBoundsType(125, 343, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 3u), FloatBoundsType(-125, 343, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 3u), FloatBoundsType(-343, 125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 3u), FloatBoundsType(-343, -125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 4u), FloatBoundsType(625, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 4u), FloatBoundsType(0, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 4u), FloatBoundsType(0, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 4u), FloatBoundsType(625, 2401, pr));

    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 0), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 0), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 0), FloatBoundsType(1, 1, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 1), FloatBoundsType(5, 7, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 1), FloatBoundsType(-5, 7, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 1), FloatBoundsType(-7, 5, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 1), FloatBoundsType(-7, -5, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 2), FloatBoundsType(25, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 2), FloatBoundsType(0, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 2), FloatBoundsType(0, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 2), FloatBoundsType(25, 49, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 3), FloatBoundsType(125, 343, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 3), FloatBoundsType(-125, 343, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 3), FloatBoundsType(-343, 125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 3), FloatBoundsType(-343, -125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 4), FloatBoundsType(625, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 4), FloatBoundsType(0, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 4), FloatBoundsType(0, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 4), FloatBoundsType(625, 2401, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 5), FloatBoundsType(3125, 16807, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 5), FloatBoundsType(-3125, 16807, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 5), FloatBoundsType(-16807, 3125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 5), FloatBoundsType(-16807, -3125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(5, 7, pr), 7), FloatBoundsType(78125, 823543, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-5, 7, pr), 7), FloatBoundsType(-78125, 823543, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, 5, pr), 7), FloatBoundsType(-823543, 78125, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-7, -5, pr), 7), FloatBoundsType(-823543, -78125, pr));

    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(2, 4, pr), -1), FloatBoundsType(0.25_x, 0.5_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-4, -2, pr), -1), FloatBoundsType(-0.5_x, -0.25_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(2, 4, pr), -2), FloatBoundsType(0.0625_x, 0.25_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-4, -2, pr), -2), FloatBoundsType(0.0625_x, 0.25_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(2, 4, pr), -3), FloatBoundsType(0.015625_x, 0.125_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(pow(FloatBoundsType(-4, -2, pr), -3), FloatBoundsType(-0.125_x, -0.015625_x, pr));

    ARIADNE_TESTING_EXPECT_SAME(rec(FloatBoundsType(2, 4, pr)), FloatBoundsType(0.25_x, 0.50_x, pr));
    ARIADNE_TESTING_EXPECT_SAME(rec(FloatBoundsType(-4, -2, pr)), FloatBoundsType(-0.50_x, -0.25_x, pr));
}

template<>
Void TestFloatBounds<DoublePrecision>::test_constructors() {
    FloatDP zero(0, pr);

    // Construct from pair
    FloatBoundsType xd1(FloatDP(1.125_x, pr), FloatDP(2.25_x, pr));
    ARIADNE_TESTING_PROVE(xd1.lower_raw() == 1.125_x);
    ARIADNE_TESTING_PROVE(xd1.upper_raw() == 2.25_x);

    // Default constructor
    FloatBoundsType xd2(pr);
    if (xd2.lower_raw() > xd2.upper_raw()) {
        {
            std::ostringstream warning_stream;
            warning_stream << "FloatBoundsType default constructor returns an empty set.";
            this->ctx().warning(warning_stream.str());
        }
    } else {
        ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, xd2, FloatBoundsType(zero, zero));
    }

    // Constructor from Rational with approximations
    FloatBoundsType xd3(Rational(21, 10), pr);
    ARIADNE_TESTING_EXPECT_LESS(Rational(xd3.lower_raw()), Rational(21, 10));
    ARIADNE_TESTING_EXPECT_GREATER(Rational(xd3.upper_raw()), Rational(21, 10));

    // Constructor from rational bounds
    FloatBoundsType xd4(2.1_q, 3.2_q, pr);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(xd4.lower_raw(), 2.1_pr);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(xd4.upper_raw(), 3.2_pr);

    // Approximate constructor from a single value
    FloatBoundsType xd5(Rational(1, 3), pr);
    ARIADNE_TESTING_EXPECT_LESS(Rational(xd5.lower_raw()), Rational(1, 3));
    ARIADNE_TESTING_EXPECT_GREATER(Rational(xd5.upper_raw()), Rational(1, 3));

    // ExactTag constructor from a single value
    FloatBoundsType xd6(FloatDP(1.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(xd6.lower_raw(), FloatDP(1.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(xd6.upper_raw(), FloatDP(1.25_x, pr));
}

template<class PR>
Void TestFloatBounds<PR>::test_constructors() {
    RawFloatType zero(0, pr);

    // Construct from pair
    FloatBoundsType xd1(RawFloatType(1.125_x, pr), RawFloatType(2.25_x, pr));
    ARIADNE_TESTING_PROVE(xd1.lower_raw() == 1.125_x);
    ARIADNE_TESTING_PROVE(xd1.upper_raw() == 2.25_x);

    // Default value constructor
    FloatBoundsType xd2(pr);
    if (xd2.lower_raw() > xd2.upper_raw()) {
        {
            std::ostringstream warning_stream;
            warning_stream << "FloatBoundsType default constructor returns an empty set.";
            this->ctx().warning(warning_stream.str());
        }
    } else {
        ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, xd2, FloatBoundsType(zero, zero));
    }

    // Constructor with approximations
    FloatBoundsType xd3(Rational(21, 10), pr);
    ARIADNE_TESTING_EXPECT_LESS(Rational(xd3.lower_raw()), Rational(21, 10));
    ARIADNE_TESTING_EXPECT_GREATER(Rational(xd3.upper_raw()), Rational(21, 10));

    // Constructor from approximate values
    FloatBoundsType xd4(2.1_q, 3.2_q, pr);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(xd4.lower_raw(), Rational(21, 10));
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(xd4.upper_raw(), Rational(32, 10));

    // ApproximateTag constructor from a single value
    FloatBoundsType xd5(Rational(1, 3), pr);
    ARIADNE_TESTING_EXPECT_LESS(xd5.lower_raw(), Rational(1, 3));
    ARIADNE_TESTING_EXPECT_GREATER(xd5.upper_raw(), Rational(1, 3));

    // ExactTag constructor from a single value
    FloatBoundsType xd6(RawFloatType(1.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(xd6.lower_raw(), RawFloatType(1.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(xd6.upper_raw(), RawFloatType(1.25_x, pr));
}

template<class PR>
Void TestFloatBounds<PR>::test_class() {
    // Test lower, upper, midpoint, radius, width
    RawFloatType one_(1.0_x, pr);
    RawFloatType two_(2.0_x, pr);
    RawFloatType three_(3.0_x, pr);

    // Tests for exact operations
    ARIADNE_TESTING_EXPECT_EQUAL(FloatBoundsType(-0.25_x, 0.50_x, pr).lower().raw(), -0.25_x);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatBoundsType(-0.25_x, 0.50_x, pr).upper().raw(), 0.5_x);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatBoundsType(-0.25_x, 0.50_x, pr).value(), 0.125_x);
    ARIADNE_TESTING_EXPECT_EQUAL(FloatBoundsType(-0.25_x, 0.50_x, pr).error().raw(), 0.375_x);

    FloatBoundsType midpoint_bounds(one_, three_);
    ARIADNE_TESTING_EXPECT_EQUAL(midpoint(midpoint_bounds), two_);
    if constexpr (Same<PR, DoublePrecision>) {
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<FloatBoundsType>(), String("FloatDPBounds"));
    } else {
        ARIADNE_TESTING_EXPECT_EQUAL(class_name<FloatBoundsType>(), String("FloatMPBounds"));
    }

    // Tests for inexact operations
    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(-1, 2, pr) / 3).lower().raw(), div(down, -one_, three_));
    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(-1, 2, pr) / 3).upper().raw(), div(up, two_, three_));
    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(-1, 2, pr) / 3).value(), hlf(add(up, div(down, -one_, three_), div(up, two_, three_))));
    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(-1, 2, pr) / 3).error().raw(), hlf(sub(up, div(up, two_, three_), div(down, -one_, three_))));
}

template<class PR>
Void TestFloatBounds<PR>::test_input() {
    FloatBoundsType x(pr);

    string input("[1.125,2.75] [0.4,0.6]");
    stringstream iss(input);

    iss >> x;
    ARIADNE_TESTING_EXPECT_EQUAL(x.lower_raw(), Rational(9, 8));
    ARIADNE_TESTING_EXPECT_EQUAL(x.upper_raw(), Rational(11, 4));

    iss >> x;
    // TODO: Make stream input produce rounded values
    // ARIADNE_TEST_COMPARE(x.lower_raw(),<,Rational(2,5))
    // ARIADNE_TEST_COMPARE(x.upper_raw(),>,Rational(3,5))
    if (not(x.lower_raw() <= Rational(2, 5) and x.upper_raw() >= Rational(3, 5))) {
        {
            std::ostringstream warning_stream;
            warning_stream << "FloatType<BoundedTag," << class_name<PR>() << "> string constructor returns an approximate interval, not an outwardly rounded interval.";
            this->ctx().warning(warning_stream.str());
        }
    }

    {
        stringstream alternate("(1.0:2.0) [1.0;2.0]");
        alternate >> x;
        ARIADNE_TESTING_PROVE(not alternate.fail());
        alternate >> x;
        ARIADNE_TESTING_PROVE(not alternate.fail());
    }

    {
        stringstream invalid_left("{1.0:2.0]");
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid_left >> x);
    }
    {
        stringstream invalid_middle("[1.0|2.0]");
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid_middle >> x);
    }
    {
        stringstream invalid_right("[1.0:2.0}");
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid_right >> x);
    }
    {
        stringstream invalid_number("[x:2.0]");
        ARIADNE_TESTING_EXPECT_EXCEPTION(invalid_number >> x);
    }
}

template<class PR>
Void TestFloatBounds<PR>::test_comparison() {
    // FIXME: If using Boost style interval tests, uncomment the line below
    // and comment out the line after
    // ARIADNE_TESTING_PROVE(indeterminate(ivld1==ivld2));
    FloatBoundsType ivl1(1.125_x, 2.25_x, pr);
    FloatBoundsType ivl2 = ivl1;

    ARIADNE_TESTING_PROVE(!definitely(ivl1 == ivl2));
    ARIADNE_TESTING_PROVE(possibly(ivl1 == ivl2));
    FloatBoundsType& ivl1ref = ivl1;
    ivl1ref = FloatBoundsType(5.25_x, 7.375_x, pr);
    cout << "ivl1ref=" << ivl1ref << endl;
    ARIADNE_TESTING_PROVE(ivl1ref.lower_raw() == 5.25_x);
}

template<class PR>
Void TestFloatBounds<PR>::test_aliasing() {
    FloatValueType ex2(1.5_x, pr);
    FloatValueType ex3(2.25_x, pr);

    FloatBoundsType vx1(pr);
    FloatBoundsType vx2(1.5_x, 2.25_x, pr);
    FloatBoundsType vx3(3.125_x, 4.0625_x, pr);

    // Check to make sure aliases are handled correctly
    vx1 = vx3;
    vx1 = vx2 - vx1;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 - vx3));
    vx1 = vx3;
    vx1 = vx2 * vx1;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 * vx3));
    vx1 = vx2;
    vx1 = vx1 * vx3;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 * vx3));
    vx1 = vx2;
    vx1 = vx1 * ex3;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 * ex3));
    vx1 = vx3;
    vx1 = ex2 * vx1;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(ex2 * vx3));
    vx1 = vx2;
    vx1 = vx1 / vx3;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 / vx3));
    vx1 = vx2;
    vx1 = vx1 / ex3;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(vx2 / ex3));
    vx1 = vx3;
    vx1 = ex2 / vx1;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(same, vx1, FloatBoundsType(ex2 / vx3));
}

template<class PR>
Void TestFloatBounds<PR>::test_monotone_functions() {
    // Neural activation enclosures are monotone and match independently
    // rounded endpoint evaluation, for both precision specializations.
    const FloatBoundsType activation_input(-2, 3, pr);
    const FloatBoundsType sig = sigmoid(activation_input);
    const FloatBoundsType sp = softplus(activation_input);
    ARIADNE_TESTING_EXPECT_EQUAL(
        sig.lower_raw(), sigmoid(down, RawFloatType(-2, pr)));
    ARIADNE_TESTING_EXPECT_EQUAL(
        sig.upper_raw(), sigmoid(up, RawFloatType(3, pr)));
    ARIADNE_TESTING_EXPECT_EQUAL(
        sp.lower_raw(), softplus(down, RawFloatType(-2, pr)));
    ARIADNE_TESTING_EXPECT_EQUAL(
        sp.upper_raw(), softplus(up, RawFloatType(3, pr)));
    ARIADNE_TESTING_PROVE(sig.lower_raw() <= sig.upper_raw());
    ARIADNE_TESTING_PROVE(sp.lower_raw() <= sp.upper_raw());

    FloatBoundsType two_(2.0_x, pr);
    FloatBoundsType sqrt_two = sqrt(two_);
    FloatBoundsType sqr_sqrt_two = sqr(sqrt_two);
    ARIADNE_TESTING_INSPECT("sqrt_two", sqrt_two);
    ARIADNE_TESTING_INSPECT("sqr_sqrt_two", sqr_sqrt_two);
    if (Same<PR, DoublePrecision>) {
        ARIADNE_TESTING_EXPECT_EQUAL(sqrt_two.lower_raw(), 1.4142135623730949_pr);
        ARIADNE_TESTING_EXPECT_EQUAL(sqrt_two.upper_raw(), 1.4142135623730951_pr);
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(sqrt_two.lower_raw(), 1.4142135623730949_pr);
        ARIADNE_TESTING_EXPECT_GREATER(sqrt_two.lower_raw(), 1.4142135623730947_pr);
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(sqrt_two.upper_raw(), 1.4142135623730951_pr);
        ARIADNE_TESTING_EXPECT_LESS(sqrt_two.upper_raw(), 1.4142135623730954_pr);
    }
    ARIADNE_TESTING_EXPECT_EQUAL(sqrt_two.lower_raw(), sqrt(down, RawFloatType(2.0_x, pr)));
    ARIADNE_TESTING_EXPECT_EQUAL(sqrt_two.upper_raw(), sqrt(up, RawFloatType(2.0_x, pr)));
    ARIADNE_TESTING_PROVE(sqrt_two.lower_raw() < sqrt_two.upper_raw());
    ARIADNE_TESTING_EXPECT_LESS(sqr_sqrt_two.lower_raw(), 2.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(sqr_sqrt_two.upper_raw(), 2.0_x);

    FloatBoundsType one(1.0_x, pr);
    FloatBoundsType exp_one = exp(one);
    FloatBoundsType log_exp_one = log(exp_one);
    ARIADNE_TESTING_INSPECT("exp_one", exp_one);
    ARIADNE_TESTING_INSPECT("log_exp_one", log_exp_one);
    if (Same<PR, DoublePrecision>) {
        ARIADNE_TESTING_EXPECT_LESS(exp_one.lower_raw(), 2.71828182845905_pr);
        ARIADNE_TESTING_EXPECT_GREATER(exp_one.lower_raw(), 2.71828182845903_pr);
        ARIADNE_TESTING_EXPECT_GREATER(exp_one.upper_raw(), 2.71828182845904_pr);
        ARIADNE_TESTING_EXPECT_LESS(exp_one.upper_raw(), 2.71828182845906_pr);
    }
    ARIADNE_TESTING_EXPECT_EQUAL(exp_one.lower_raw(), exp(down, RawFloatType(1.0_x, pr)));
    ARIADNE_TESTING_EXPECT_EQUAL(exp_one.upper_raw(), exp(up, RawFloatType(1.0_x, pr)));
    ARIADNE_TESTING_PROVE(exp_one.lower_raw() < exp_one.upper_raw());
    ARIADNE_TESTING_EXPECT_LESS(log_exp_one.lower_raw(), 1.0_x);
    ARIADNE_TESTING_EXPECT_LESS(log_exp_one.lower_raw(), 1.0_x);

    if (Same<PR, DoublePrecision>) {
        FloatBoundsType e(2.7182818284590451_pr, 2.7182818284590455_pr, pr);
        FloatBoundsType loge = log(e);
        ARIADNE_TESTING_INSPECT("e", e);
        ARIADNE_TESTING_EXPECT_LESS(loge.lower_raw(), 1.0_x);
        ARIADNE_TESTING_EXPECT_GREATER(loge.lower_raw(), 0.9999999999998_pr);
        ARIADNE_TESTING_EXPECT_GREATER(loge.upper_raw(), 1.0_x);
        ARIADNE_TESTING_EXPECT_LESS(loge.upper_raw(), 1.000000000002_pr);
    }
}

template<class PR>
Void TestFloatBounds<PR>::test_trigonometric_functions() {
    try {
        FloatBoundsType x(6.283185307179586_pr, 6.283185307179587_pr, pr);
        FloatBoundsType sinx = sin(x);
        ARIADNE_TESTING_INSPECT("x", x);
        ARIADNE_TESTING_EXPECT_LESS(sinx.lower_raw(), 0.0_x);
        ARIADNE_TESTING_EXPECT_GREATER(sinx.lower_raw(), -1e-14_pr);
        ARIADNE_TESTING_EXPECT_GREATER(sinx.upper_raw(), 0.0_x);
        ARIADNE_TESTING_EXPECT_LESS(sinx.upper_raw(), +1e-14_pr);
        ARIADNE_TESTING_PROVE(sinx.lower_raw() < sinx.upper_raw());
    } catch (...) {
    }

    try {
        FloatBoundsType x(7.0685834705770345_pr, pr);
        FloatBoundsType sinx = sin(x);
        ARIADNE_TESTING_INSPECT("x", x);
        ARIADNE_TESTING_EXPECT_LESS(sinx.lower_raw(), 0.7071067811866_pr);
        ARIADNE_TESTING_EXPECT_GREATER(sinx.upper_raw(), 0.7071067811865_pr);
        ARIADNE_TESTING_PROVE(sinx.lower_raw() < sinx.upper_raw());
    } catch (...) {
    }
}

template<class PR>
Void TestFloatBounds<PR>::test_native_trigonometric_interval_limits() {
    if constexpr (Same<PR, MultiplePrecision>) {
        const FloatMP zero(0, pr);
        const FloatMP one(1, pr);
        const FloatMP two(2, pr);
        const FloatMP eight(8, pr);
        const FloatMP sixteen(16, pr);
        const FloatMP minimum = FloatMP::min(pr);
        const FloatMP maximum = FloatMP::max(pr);
        const FloatMP first = next(up, minimum);
        const FloatMP last = next(down, maximum);
        const FloatMP expected_tangent_infinity = FloatMP::inf(pr);
        const auto check_full = [&](const FloatMP& a, const FloatMP& b) {
            ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(a, b), 15u);
            const FloatBoundsType x(a, b);
            const auto sx = sin(x);
            const auto cx = cos(x);
            const auto tx = tan(x);
            ARIADNE_TESTING_EXPECT_EQUAL(sx.lower_raw(), -one);
            ARIADNE_TESTING_EXPECT_EQUAL(sx.upper_raw(), one);
            ARIADNE_TESTING_EXPECT_EQUAL(cx.lower_raw(), -one);
            ARIADNE_TESTING_EXPECT_EQUAL(cx.upper_raw(), one);
            ARIADNE_TESTING_EXPECT_EQUAL(tx.lower_raw(), -expected_tangent_infinity);
            ARIADNE_TESTING_EXPECT_EQUAL(tx.upper_raw(), expected_tangent_infinity);
        };
        check_full(last, maximum);
        check_full(-maximum, -last);
        check_full(-maximum, maximum);
        check_full(zero, maximum);
        check_full(minimum, maximum);
        check_full(-maximum, minimum);
        check_full(eight, sixteen);
        check_full(-FloatMP(4, pr), FloatMP(4, pr));

        // [1,7] crosses four successive critical points despite being
        // narrower than the width used by the quick full-period checks.
        check_full(one, FloatMP(7, pr));

        // [12,16] contains 4*pi, 9*pi/2 and 5*pi, but no sine minimum.
        // Its large upper endpoint alone cannot imply a full sine range.
        const FloatMP twelve(12, pr);
        const FloatBoundsType tail(twelve, sixteen);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(twelve, sixteen), 7u);
        const auto tail_sine = sin(tail);
        ARIADNE_TESTING_EXPECT_EQUAL(tail_sine.lower_raw(), min(sin(down, twelve), sin(down, sixteen)));
        ARIADNE_TESTING_EXPECT_EQUAL(tail_sine.upper_raw(), one);
        ARIADNE_TESTING_PROVE(tail_sine.lower_raw() > -one);

        // Only the two-bit left endpoint is on the integer 8-grid.
        // Both endpoints are strictly between 15*pi/2 and 8*pi.
        const FloatMP grid_left(24, MultiplePrecision(2_bits));
        const FloatMP fine_right(Dyadic(193, 3u), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(grid_left, fine_right), 0u);

        // Distinct adjacent values at the minimum exponent have a
        // width below the normalized FloatMP range, but no nonzero
        // critical point. Check both the mask and all public wrappers.
        const auto check_tiny = [&](const FloatMP& a, const FloatMP& b, unsigned mask) {
            ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(a, b), mask);
            const FloatBoundsType x(a, b);
            const auto sx = sin(x);
            const auto cx = cos(x);
            const auto tx = tan(x);
            ARIADNE_TESTING_EXPECT_EQUAL(sx.lower_raw(), sin(down, a));
            ARIADNE_TESTING_EXPECT_EQUAL(sx.upper_raw(), sin(up, b));
            ARIADNE_TESTING_EXPECT_EQUAL(cx.lower_raw(), min(cos(down, a), cos(down, b)));
            ARIADNE_TESTING_EXPECT_EQUAL(cx.upper_raw(), one);
            ARIADNE_TESTING_EXPECT_EQUAL(tx.lower_raw(), tan(down, a));
            ARIADNE_TESTING_EXPECT_EQUAL(tx.upper_raw(), tan(up, b));
        };
        check_tiny(minimum, first, 0u);
        check_tiny(-first, -minimum, 0u);
        check_tiny(-minimum, minimum, 1u);
        check_tiny(zero, minimum, 1u);

        // Narrow ordinary intervals must not be widened to a full period.
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(one, two), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(-two, -one), 8u);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(-two, two), 11u);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(one, one), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(Detail::floatmp_trig_critical_mask(zero, zero), 1u);
    }
}

template<class PR>
Void TestFloatBounds<PR>::regression_tests() {
    RawFloatType inf_ = RawFloatType::inf(pr);

    // Regression test; fails dramatically on certain types of rounding
    {
        FloatBoundsType x(1.5707963267948966_pr, 1.5707963267948968_pr, pr);
        FloatBoundsType cosx = cos(x);
        ARIADNE_TESTING_INSPECT("x", x);
        ARIADNE_TESTING_EXPECT_LESS(cosx.lower_raw(), 0.0_x);
        ARIADNE_TESTING_EXPECT_GREATER(cosx.lower_raw(), -1e-14_pr);
        ARIADNE_TESTING_EXPECT_GREATER(cosx.upper_raw(), 0.0_x);
        ARIADNE_TESTING_EXPECT_LESS(cosx.upper_raw(), +1e-14_pr);
        ARIADNE_TESTING_PROVE(cosx.lower_raw() < cosx.upper_raw());
    }

    // Regression test for inverse trigonometric functions at the domain endpoints.
    // These used to reach sqrt_rnd(-inf) through the asin transformation.
    {
        FloatBoundsType minus_one(-1, pr);
        FloatBoundsType plus_one(1, pr);

        FloatBoundsType asin_minus_one = asin(minus_one);
        FloatBoundsType asin_plus_one = asin(plus_one);
        FloatBoundsType acos_minus_one = acos(minus_one);
        FloatBoundsType acos_plus_one = acos(plus_one);

        ARIADNE_TESTING_EXPECT_LESS(asin_minus_one.lower_raw(), -1.5_pr);
        ARIADNE_TESTING_EXPECT_GREATER(asin_minus_one.upper_raw(), -1.6_pr);
        ARIADNE_TESTING_EXPECT_LESS(asin_plus_one.lower_raw(), 1.6_pr);
        ARIADNE_TESTING_EXPECT_GREATER(asin_plus_one.upper_raw(), 1.5_pr);
        ARIADNE_TESTING_EXPECT_LESS(acos_minus_one.lower_raw(), 3.2_pr);
        ARIADNE_TESTING_EXPECT_GREATER(acos_minus_one.upper_raw(), 3.1_pr);
        ARIADNE_TESTING_EXPECT_EQUAL(acos_plus_one.lower_raw(), RawFloatType(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(acos_plus_one.upper_raw(), RawFloatType(0, pr));
    }

    // Inverse trigonometric interval evaluation intersects with the real domain [-1,1].
    {
        FloatBoundsType below(-2, -2, pr);
        FloatBoundsType above(2, 2, pr);
        FloatBoundsType crossing_low(-2, 0, pr);
        FloatBoundsType crossing_high(0, 2, pr);

        FloatBoundsType asin_below = asin(below);
        FloatBoundsType asin_above = asin(above);
        FloatBoundsType acos_below = acos(below);
        FloatBoundsType acos_above = acos(above);

        ARIADNE_TESTING_PROVE(asin_below.lower_raw() > asin_below.upper_raw());
        ARIADNE_TESTING_PROVE(asin_above.lower_raw() > asin_above.upper_raw());
        ARIADNE_TESTING_PROVE(acos_below.lower_raw() > acos_below.upper_raw());
        ARIADNE_TESTING_PROVE(acos_above.lower_raw() > acos_above.upper_raw());

        FloatBoundsType asin_crossing_low = asin(crossing_low);
        FloatBoundsType asin_crossing_high = asin(crossing_high);
        ARIADNE_TESTING_PROVE(asin_crossing_low.lower_raw() <= asin_crossing_low.upper_raw());
        ARIADNE_TESTING_PROVE(asin_crossing_high.lower_raw() <= asin_crossing_high.upper_raw());
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(asin_crossing_low.upper_raw(), RawFloatType(0, pr));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(asin_crossing_high.lower_raw(), RawFloatType(0, pr));
    }

    // Tangent intervals that may contain a pole must return the whole-real hull.
    {
        FloatBoundsType around_half_pi(1.5707_pr, 1.5709_pr, pr);
        FloatBoundsType tan_around_half_pi = tan(around_half_pi);
        ARIADNE_TESTING_EXPECT_EQUAL(tan_around_half_pi.lower_raw(), -inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(tan_around_half_pi.upper_raw(), +inf_);
    }

    // Tangent range reduction must remain valid at both pole enclosures,
    // including after translation by one period.
    {
        FloatBoundsType around_positive_half_pi(1.5707_pr, 1.5709_pr, pr);
        FloatBoundsType around_negative_half_pi(-1.5709_pr, -1.5707_pr, pr);
        FloatBoundsType around_three_half_pi(4.7123_pr, 4.7125_pr, pr);

        FloatBoundsType positive = tan(around_positive_half_pi);
        FloatBoundsType negative = tan(around_negative_half_pi);
        FloatBoundsType translated = tan(around_three_half_pi);

        ARIADNE_TESTING_EXPECT_EQUAL(positive.lower_raw(), -inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(positive.upper_raw(), +inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(negative.lower_raw(), -inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(negative.upper_raw(), +inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(translated.lower_raw(), -inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(translated.upper_raw(), +inf_);
    }

    // Tangent away from poles remains finite and encloses the endpoint values.
    {
        FloatBoundsType x(0.25_x, 0.5_x, pr);
        FloatBoundsType tx = tan(x);
        ARIADNE_TESTING_PROVE(tx.lower_raw() <= tx.upper_raw());
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(tx.lower_raw(), tan(down, RawFloatType(0.25_x, pr)));
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(tx.upper_raw(), tan(up, RawFloatType(0.5_x, pr)));
    }

    // Regression test for dividing by interval with lower endpoint -0.0 or upper endpoint +0.0

    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(1.0_x, 2.0_x, pr) / FloatBoundsType(-0.0_x, 1.0_x, pr)).upper_raw(), +inf_);
    ARIADNE_TESTING_EXPECT_EQUAL((FloatBoundsType(1.0_x, 2.0_x, pr) / FloatBoundsType(-1.0_x, +0.0_x, pr)).lower_raw(), -inf_);

    ARIADNE_TESTING_EXPECT_EQUAL(rec(FloatBoundsType(-0.0_x, +1.0_x, pr)).upper_raw(), +inf_);
    ARIADNE_TESTING_EXPECT_EQUAL(rec(FloatBoundsType(-1.0_x, +0.0_x, pr)).lower_raw(), -inf_);

    // Reciprocal is undefined on the singleton zero, but intervals crossing
    // zero retain the whole-real hull of their two defined branches.
    {
        FloatBoundsType zero(0, pr);
        FloatBoundsType crossing(-1, 1, pr);
        FloatBoundsType rec_zero = rec(zero);
        FloatBoundsType rec_crossing = rec(crossing);
        ARIADNE_TESTING_PROVE(rec_zero.lower_raw() > rec_zero.upper_raw());
        ARIADNE_TESTING_EXPECT_EQUAL(rec_crossing.lower_raw(), -inf_);
        ARIADNE_TESTING_EXPECT_EQUAL(rec_crossing.upper_raw(), +inf_);
    }
}

template<class PR>
void TestFloatBounds<PR>::add_cases(Ariadne::Testing::Suite& suite,
                                    const std::string& variant, PR precision) {
    using Fixture = TestFloatBounds<PR>;
    auto add = [&](const std::string& name, auto method) {
        suite.add(variant + " / " + name,
                  [precision, method](Ariadne::Testing::Context& context) {
                      Fixture fixture(context, precision);
                      (fixture.*method)();
                  });
    };
    add("constructors", &Fixture::test_constructors);
    add("header api", &Fixture::test_header_api);
    add("input", &Fixture::test_input);
    add("class", &Fixture::test_class);
    add("conversions", &Fixture::test_conversions);
    add("comparison", &Fixture::test_comparison);
    add("aliasing", &Fixture::test_aliasing);
    add("precision", &Fixture::test_precision);
    add("inl mixed operations", &Fixture::test_inl_mixed_operations);
    add("tpl api and branches", &Fixture::test_tpl_api_and_branches);
    add("correct rounded arithmetic", &Fixture::test_correct_rounded_arithmetic);
    add("accurate rounded arithmetic", &Fixture::test_accurate_rounded_arithmetic);
    add("exact rounded arithmetic", &Fixture::test_exact_rounded_arithmetic);
    add("monotone functions", &Fixture::test_monotone_functions);
    add("trigonometric functions", &Fixture::test_trigonometric_functions);
    if constexpr (Same<PR, MultiplePrecision>)
        add("native trigonometric interval limits", &Fixture::test_native_trigonometric_interval_limits);
    add("regression tests", &Fixture::regression_tests);
}

static void test_floatmp_tangent_pole_resolution(Ariadne::Testing::Context& context) {
    const MultiplePrecision precision(384_bits);
    // The independently certified lower bound from floatmp_pi.tsv,
    // divided exactly by two. Its MP384 successor is above pi/2.
    const Integer coefficient(
        "30946263300823101954888425259784296108860594177929936231961025381527827855583154673559277957637088071546809309872923");
    const FloatMP lower(Dyadic(coefficient, 383u), precision);
    const FloatMP upper = next(up, lower);
    const auto left = tan(FloatMPBounds(next(down, lower), lower));
    const auto right = tan(FloatMPBounds(upper, next(up, upper)));
    const auto crossing = tan(FloatMPBounds(lower, upper));
    const FloatMP positive_inf = FloatMP::inf(precision);

    ARIADNE_TESTING_PROVE_CTX(context, left.lower_raw() > 0 && left.upper_raw() < positive_inf);
    ARIADNE_TESTING_PROVE_CTX(context, right.lower_raw() > -positive_inf && right.upper_raw() < 0);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(context, crossing.lower_raw(), -positive_inf);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(context, crossing.upper_raw(), positive_inf);
}

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("float bounds");
    ARIADNE_TESTING_ADD_TEST_TO(suite, TestBoundsEndpointOwnership, test_endpoint_ownership);
    suite.add("FloatMP tangent classifies adjacent intervals at pi/2", test_floatmp_tangent_pole_resolution);
    TestFloatBounds<DoublePrecision>::add_cases(suite, "FloatDP", dp);
    TestFloatBounds<MultiplePrecision>::add_cases(suite, "FloatMP 53", MultiplePrecision(53_bits));
    TestFloatBounds<MultiplePrecision>::add_cases(suite, "FloatMP 128", MultiplePrecision(128_bits));
    return Ariadne::Testing::run_suite(suite, argc, argv);
}

