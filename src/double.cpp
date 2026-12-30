/***************************************************************************
 *            double.cpp
 *
 *  Copyright  2008-22  Pieter Collins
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

/** @file double.cpp
 *  @brief Certified elementary functions over the built-in binary64 type.
 *  @details The correctly rounded square-root primitive follows the IEEE 754
 *  arithmetic contract \cite IEEE7542019. The tanh path uses Ziv-style
 *  refinement, accepting a result only when both rigorous fixed-point
 *  endpoints round identically \cite Ziv1991. The Machin identity used for
 *  pi is documented in Jones's 1706 publication \cite Jones1706.
 */

#include "numeric/double.hpp"

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

#include "numeric/big_unsigned.hpp"
#include "numeric/builtin.hpp"
#include "numeric/concepts.hpp"
#include "numeric/decimal.hpp"
#include "numeric/detail/checked_arithmetic.hpp"
#include "numeric/detail/fixed_point.hpp"
#include "numeric/dyadic.hpp"
#include "numeric/floatdp.hpp"
#include "numeric/rational.hpp"
#include "numeric/rounding.hpp"
#include "numeric/twoexp.hpp"
#include "utility/macros.hpp"
#include "utility/standard.hpp"

namespace Ariadne {

/************  Publicly-accessible rounding-mode changing *******************/

Void set_default_builtin_rounding() { set_builtin_rounding_upward(); }

static const double _pi_up = 3.1415926535897936;
static const double _pi_down = 3.1415926535897931;

static const double _pi_approx = 3.1415926535897931;

// The floor of log_10(|x|). abslog10floor(x)+1 is the number of digits of x before the decimal point.
// Returns the smallest representable  int  if x is zero
int abslog10floor(double x) {
    if (x == 0.0) {
        return std::numeric_limits<int>::min();
    }
    if (!std::isfinite(x)) {
        return 0;
    }
    return static_cast<int>(std::floor(std::log10(std::abs(x))));
    // static const double MIN_INT=-2147483648.;
    // return std::max(std::floor(std::log10(std::abs(x))),MIN_INT);
}

static inline double horner_rnd(Int n, double x, const long long int* c) {
    volatile double y = 1. / c[n];
    for (Int i = n - 1; i >= 0; --i) {
        y = 1.0 / c[i] + x * y;
    }
    return y;
}

static inline double horner_opp(Int n, double x, const long long int* c) {
    volatile double y = -1. / c[n];
    for (Int i = n - 1; i >= 0; --i) {
        y = -1.0 / c[i] + x * y;
    }
    return -y;
}

// Rounded-fused multiple-and-add
double fma_rnd(double x, double y, double z) {
    return std::fma((volatile double&)x, (volatile double&)y, (volatile double&)z);
}

// Rounded power
double pow_rnd(double x, Nat m) {
    if (m == 0) {
        return 1.0;
    }
    if (x == 0) {
        return 0.0;
    }
    // if(x>=0.0 || (m%2==0)) { double r,p; r=1.0; p=(x>=0)?x:-x; while(m) { if(m%2) { r=mul_rnd(r,p); } p=mul_rnd(p,p); m/=2; } return r; }
    // else { double r,p r=-1.0; p=x; while(m) { if(m%2) { r=mul_rnd(-r,p); } p=mul_rnd(-p,p); m/=2; } return r; }
    if (x > 0.0 || (m % 2 == 0)) {
        volatile double r, p;
        r = 1.0;
        p = std::abs(x);
        while (m) {
            if (m % 2) {
                r = r * p;
            }
            p = p * p;
            m /= 2;
        }
        return r;
    } else {
        volatile double r, p;
        r = -1.0;
        p = x;
        while (m) {
            if (m % 2) {
                r = (-r) * p;
            }
            p = (-p) * p;
            m /= 2;
        }
        return r;
    }
}

// Rounded power
double pow_rnd(double x, Int n) {
    if (n >= 0) {
        return pow_rnd(x, Nat(n));
    }
    ARIADNE_PRECONDITION(x != 0.0);
    // Form |n| without negating INT_MIN in its signed type.
    const Nat magnitude = Nat(-(n + 1)) + Nat(1);
    if (x > 0.0 || (n % 2 == -1)) {
        volatile double r = 1.0 / x;
        return pow_rnd(r, magnitude);
    } else {
        volatile double r = -1.0 / x;
        return pow_rnd(r, magnitude);
    }
}

double sqrt_rnd(double x) {
    if (std::isnan(x)) {
        return x;
    }
    ARIADNE_PRECONDITION(x >= 0.0);

    // F4: binary64 sqrt is a correctly rounded IEEE-754 primitive \cite IEEE7542019.
    // FloatDP's explicit-mode wrapper already installs the requested
    // hardware rounding mode (with -frounding-math or /fp:strict);
    // Newton iteration here was both slower and harder to certify.
    // std::sqrt also preserves the sign of negative zero.
    return std::sqrt(x);
}

double pos_sin_rnd_series(double x);
double neg_sin_rnd_series(double x);
double pos_cos_rnd_series(double x);
double neg_cos_rnd_series(double x);
double tan_rnd_series(double x);

double texp(double x) {
    double r = 1.0;
    double t = 1.0;
    for (Nat i = 1; i != 20; ++i) {
        t *= x;
        t /= i;
        r += t;
    }
    return r;
}

namespace {
double exp_certified_finite(double x, rounding_mode_t mode);
}

// Correctly rounded exponential function
double exp_rnd(double x) {
    if (std::isnan(x)) {
        return x;
    }
    if (x == std::numeric_limits<double>::infinity()) {
        return x;
    }
    if (x == -std::numeric_limits<double>::infinity()) {
        return 0.0;
    }
    if (x == 0.0) {
        return 1.0;
    }

    // Handle certified extremes before any conversion of the reduction
    // quotient to an integer. These conservative cutoffs are not the
    // exact overflow/underflow transition points.
    const rounding_mode_t mode = get_builtin_rounding_mode();
    if (x >= 1024.0) {
        // e > 8/3, hence e^3 > 16 and e^1024 > 2^1364.
        // This is beyond even the nearest overflow midpoint.
        return (mode == ROUND_DOWNWARD || mode == ROUND_TOWARD_ZERO)
                 ? std::numeric_limits<double>::max()
                 : std::numeric_limits<double>::infinity();
    }
    if (x <= -1024.0) {
        // By the same inequality, 0 < e^x < 2^-1364 < 2^-1075.
        return mode == ROUND_UPWARD ? std::numeric_limits<double>::denorm_min() : 0.0;
    }

    // For 0 < t <= 2^-55, 0 < exp(t)-1 < 2*t and
    // 0 < 1-exp(-t) < t. Both differences are strictly below the
    // corresponding nearest-even midpoints adjacent to 1.
    if (std::abs(x) <= 0x1p-55) {
        if (x > 0.0) {
            return mode == ROUND_UPWARD ? std::nextafter(1.0, 2.0) : 1.0;
        }
        return (mode == ROUND_DOWNWARD || mode == ROUND_TOWARD_ZERO)
                 ? std::nextafter(1.0, 0.0)
                 : 1.0;
    }

    return exp_certified_finite(x, mode);
}

namespace {

struct TanhFixedInterval {
    BigUnsigned lower;
    BigUnsigned upper;
};

bool tanh_any_bits_below(const BigUnsigned& value, std::size_t limit) noexcept {
    return BigUnsigned::any_bits_below(value.limbs(), limit);
}

BigUnsigned tanh_ceil_shift_right(const BigUnsigned& value, std::size_t shift) {
    BigUnsigned quotient = shift_right(value, shift);
    if (tanh_any_bits_below(value, shift)) {
        quotient = add(quotient, BigUnsigned(1u));
    }
    return quotient;
}

BigUnsigned tanh_ceil_div_limb(const BigUnsigned& value, BigUnsigned::Limb divisor) {
    auto [quotient, remainder] = divrem_limb(value, divisor);
    if (remainder != 0u)
        quotient = add(quotient, BigUnsigned(1u));
    return quotient;
}

TanhFixedInterval tanh_next_exp_term(const TanhFixedInterval& term,
                                     const BigUnsigned& argument,
                                     std::size_t work,
                                     BigUnsigned::Limb divisor) {
    BigUnsigned lower = shift_right(mul(term.lower, argument), work);
    BigUnsigned upper = tanh_ceil_shift_right(mul(term.upper, argument), work);
    auto [lower_quotient, lower_remainder] = divrem_limb(lower, divisor);
    (void)lower_remainder;
    return {std::move(lower_quotient), tanh_ceil_div_limb(upper, divisor)};
}

TanhFixedInterval tanh_square_fixed(const TanhFixedInterval& value,
                                    std::size_t work) {
    return {shift_right(square(value.lower), work),
            tanh_ceil_shift_right(square(value.upper), work)};
}

// Round an exact nonnegative dyadic endpoint to binary64 by encoding
// its integer significand. No arithmetic under the ambient floating mode
// is used for the final conversion, including subnormal and overflow cases.
double exp_round_fixed(const BigUnsigned& value, std::size_t work,
                       rounding_mode_t mode) {
    constexpr std::uint64_t fraction_mask = (std::uint64_t{1} << 52u) - 1u;
    const auto overflow = [mode]() {
        return (mode == ROUND_DOWNWARD || mode == ROUND_TOWARD_ZERO)
                 ? std::numeric_limits<double>::max()
                 : std::numeric_limits<double>::infinity();
    };
    if (value.is_zero())
        return 0.0;
    const std::size_t width = value.bit_length();
    if (width > work && width - work > 1024u)
        return overflow();
    if (work > width && work - width > 1075u)
        return mode == ROUND_UPWARD ? std::numeric_limits<double>::denorm_min() : 0.0;
    int exponent = width >= work ? static_cast<int>(width - work) - 1
                                 : -static_cast<int>(work - width) - 1;
    const bool normal = exponent >= -1022;
    const std::size_t target = normal ? 53u : 1074u;
    const std::size_t scale = normal ? width : work;
    const std::size_t dropped = scale > target ? scale - target : 0u;
    const BigUnsigned retained = scale >= target
                                   ? shift_right(value, dropped)
                                   : shift_left(value, target - scale);
    std::uint64_t significand = retained.limb(0u);
    if (dropped != 0u) {
        const bool increment =
            mode == ROUND_UPWARD ? BigUnsigned::any_bits_below(value.limbs(), dropped)
                                 : mode == ROUND_TO_NEAREST && dropped <= width &&
                                       Detail::nearest_even_binary_increment(value.limbs(), dropped,
                                                                             (significand & 1u) != 0u);
        if (increment)
            ++significand;
    }
    // A subnormal significand of 2^52 encodes the smallest normal.
    if (!normal)
        return std::bit_cast<double>(significand);
    if (significand == (std::uint64_t{1} << 53u)) {
        significand >>= 1u;
        ++exponent;
    }
    if (exponent > 1023)
        return overflow();
    const auto encoded = (static_cast<std::uint64_t>(exponent + 1023) << 52u) |
                         (significand & fraction_mask);
    return std::bit_cast<double>(encoded);
}

// Certified fallback for 2^-55 < |x| < 1024. Reduce |x| by an exact
// power of two until t<1/2. Use the positive outward Taylor recurrence
// with an exact one-limb dyadic argument and the existing outward squaring.
double exp_certified_finite(double x, rounding_mode_t mode) {
    int exponent;
    const double fraction = std::frexp(std::abs(x), &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    const int halvings = exponent >= 0 ? exponent + 1 : 0;
    // The reduced argument is the exact 53-bit significand times
    // 2^(-denominator_bits), independent of the working grid. Multiply
    // each term by the single-limb significand rather than by a padded
    // fixed-point integer, then divide by k*2^denominator_bits with the
    // same directed quotient helper used by sigmoid and softplus.
    const std::size_t denominator_bits = static_cast<std::size_t>(53 + halvings - exponent);
    const BigUnsigned argument(significand);
    // The initial width is a performance choice. A narrower first pass
    // must still certify both rounded endpoints; ambiguous cases refine.
    for (std::size_t work = 96u;;) {
        const BigUnsigned one = shift_left(BigUnsigned(1u), work);
        TanhFixedInterval term{one, one};
        TanhFixedInterval exponential{one, one};
        for (BigUnsigned::Limb k = 1u;; ++k) {
            term = {
                Detail::shifted_unsigned_divide(mul(term.lower, argument), denominator_bits, k, false),
                Detail::shifted_unsigned_divide(mul(term.upper, argument), denominator_bits, k, true)};
            exponential.lower = add(exponential.lower, term.lower);
            exponential.upper = add(exponential.upper, term.upper);
            // Once the upper term is at most one fixed-point unit,
            // the remaining positive series is less than two units.
            if (term.upper.bit_length() <= 1u) {
                exponential.upper = add(exponential.upper, BigUnsigned(2u));
                break;
            }
        }
        for (int i = 0; i < halvings; ++i)
            exponential = tanh_square_fixed(exponential, work);

        // Choose a reciprocal scale that preserves relative precision
        // even when exp(x) is subnormal. This is roughly work+log2(exp(|x|)).
        std::size_t result_work = work;
        if (x < 0.0) {
            result_work = exponential.upper.bit_length();
            exponential = {
                Detail::scaled_unsigned_quotient(one, exponential.upper, result_work, false),
                Detail::scaled_unsigned_quotient(one, exponential.lower, result_work, true)};
        }
        const double lower = exp_round_fixed(exponential.lower, result_work, mode);
        const double upper = exp_round_fixed(exponential.upper, result_work, mode);
        if (lower == upper)
            return lower;
        // For nonzero dyadic x, exp(x) is transcendental, so it cannot
        // coincide with a dyadic rounding boundary. Enclosures converge.
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "exp certified precision overflow");
    }
}

BigUnsigned tanh_ceil_div_scaled(const BigUnsigned& numerator,
                                 const BigUnsigned& denominator,
                                 std::size_t work) {
    return Detail::scaled_unsigned_quotient(numerator, denominator, work, true);
}

// Rigorous fixed-point enclosure for tanh(x), x in [2^-28,20).
// Write z=x/128, enclose exp(z) by its positive Taylor series, then
// square eight times to obtain exp(2*x). All lower endpoints round down
// and all upper endpoints round up in integer arithmetic.
TanhFixedInterval tanh_fixed_interval(double x, std::size_t work) {
    int exponent;
    const double fraction = std::frexp(x, &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    // x is in [2^-28,20), hence -27<=exponent<=5. The caller starts
    // work at 96 and only increases it; unsigned subtraction is exact.
    const std::size_t shift = work - static_cast<std::size_t>(60 - exponent);

    const BigUnsigned one = shift_left(BigUnsigned(1u), work);
    const BigUnsigned argument = shift_left(BigUnsigned(significand), shift);
    TanhFixedInterval term{one, one};
    TanhFixedInterval exponential{one, one};

    // z=x/128<1/4, so each upper term is at most ceil(previous/4).
    // Starting at 2^work, at most ceil(work/2) steps reach one unit.
    // Thus k fits a 64-bit limb on supported size_t<=64-bit targets;
    // no arbitrary Taylor iteration cap is needed.
    for (BigUnsigned::Limb k = 1u;; ++k) {
        term = tanh_next_exp_term(term, argument, work, k);
        exponential.lower = add(exponential.lower, term.lower);
        exponential.upper = add(exponential.upper, term.upper);
        // Here z<=5/32. Once a complete term is at most one fixed-point
        // unit, all remaining positive Taylor terms total less than two.
        if (term.upper.bit_length() <= 1u) {
            exponential.upper = add(exponential.upper, BigUnsigned(2u));
            break;
        }
    }

    for (unsigned i = 0u; i < 8u; ++i) {
        exponential = tanh_square_fixed(exponential, work);
    }

    const BigUnsigned lower_numerator = sub(exponential.lower, one);
    const BigUnsigned upper_numerator = sub(exponential.upper, one);
    const BigUnsigned lower_denominator = add(exponential.lower, one);
    const BigUnsigned upper_denominator = add(exponential.upper, one);

    return {
        quot(shift_left(lower_numerator, work), lower_denominator),
        tanh_ceil_div_scaled(upper_numerator, upper_denominator, work)};
}

double tanh_round_fixed_positive(const BigUnsigned& value, std::size_t work,
                                 rounding_mode_t mode) {
    // The lower exponential starts at least at 1+z; each of its eight
    // fixed-point squares is at least 1+twice the previous increment.
    // Hence the lower tanh endpoint is at least floor(2^work*x/(1+x)),
    // which is >=2^(work-29) for x>=2^-28. Both endpoints therefore have
    // at least work-28>=68 bits; zero, short and unshifted cases cannot
    // reach this private normal-binary64 converter.
    const std::size_t width = value.bit_length();
    const std::size_t shift = width - 53u;
    BigUnsigned retained = shift_right(value, shift);
    bool increment = false;
    if (mode == ROUND_TO_NEAREST) {
        increment = Detail::nearest_even_binary_increment(value.limbs(), shift,
                                                          (retained.limb(0u) & 1u) != 0u);
    } else if (mode == ROUND_UPWARD) {
        increment = tanh_any_bits_below(value, shift);
    }
    if (increment)
        retained = add(retained, BigUnsigned(1u));

    // Endpoints are <=2^work, so width-work lies in [-28,1]. Form
    // the small difference before narrowing, even at large work scales.
    const int difference = width >= work ? static_cast<int>(width - work)
                                         : -static_cast<int>(work - width);
    return std::ldexp(static_cast<double>(retained.limb(0u)), difference - 53);
}

double tanh_positive_rnd(double x, rounding_mode_t mode) {
    if (mode == ROUND_TOWARD_ZERO)
        mode = ROUND_DOWNWARD;

    // For sufficiently small positive binary64 x,
    // 0 < x-tanh(x) < x^3 lies below half the spacing beneath x.
    if (x < 0x1p-28) {
        return mode == ROUND_DOWNWARD ? std::nextafter(x, 0.0) : x;
    }

    // For x>=20, 0 < 1-tanh(x) < 2*exp(-40) < 2^-53.
    // Hence the directed lower result is predecessor(1), while nearest
    // and upward round to 1.
    if (x >= 20.0) {
        return mode == ROUND_DOWNWARD ? std::nextafter(1.0, 0.0) : 1.0;
    }

    // Ziv refinement: the exact value is accepted only when both rigorous
    // fixed-point endpoints round to the same binary64 result \cite Ziv1991.
    for (std::size_t work = 96u;;) {
        const auto enclosure = tanh_fixed_interval(x, work);
        const double lower = tanh_round_fixed_positive(enclosure.lower, work, mode);
        const double upper = tanh_round_fixed_positive(enclosure.upper, work, mode);
        if (lower == upper)
            return lower;
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "tanh certified precision overflow");
    }
}

} // namespace

double tanh_rnd(double x) {
    if (std::isnan(x) || x == 0.0)
        return x;
    if (x == std::numeric_limits<double>::infinity())
        return 1.0;
    if (x == -std::numeric_limits<double>::infinity())
        return -1.0;

    const rounding_mode_t mode = get_builtin_rounding_mode();
    if (x > 0.0)
        return tanh_positive_rnd(x, mode);

    rounding_mode_t positive_mode = mode;
    if (mode == ROUND_DOWNWARD)
        positive_mode = ROUND_UPWARD;
    else if (mode == ROUND_UPWARD || mode == ROUND_TOWARD_ZERO)
        positive_mode = ROUND_DOWNWARD;
    return -tanh_positive_rnd(-x, positive_mode);
}

namespace {

// Enclose log((b+a)/(b-a)) = 2*atanh(a/b) for 0<=a/b<=1/3.
// All powers and divisions are rounded outward as integer fixed-point
// quantities. The positive tail after a term <= one unit is less than
// two units (successive exact terms shrink by at least a factor of 9).
TanhFixedInterval log_ratio_fixed(const BigUnsigned& numerator,
                                  const BigUnsigned& denominator,
                                  std::size_t work) {
    if (numerator.is_zero())
        return {};
    const TanhFixedInterval argument{
        Detail::scaled_unsigned_quotient(numerator, denominator, work, false),
        Detail::scaled_unsigned_quotient(numerator, denominator, work, true)};
    const auto squared = tanh_square_fixed(argument, work);
    auto power = argument;
    TanhFixedInterval sum{};
    for (BigUnsigned::Limb odd = 1u;; odd += 2u) {
        const auto lower = divrem_limb(power.lower, odd).first;
        const auto upper = tanh_ceil_div_limb(power.upper, odd);
        sum.lower = add(sum.lower, lower);
        sum.upper = add(sum.upper, upper);
        if (upper.bit_length() <= 1u) {
            sum.upper = add(sum.upper, BigUnsigned(2u));
            break;
        }
        power.lower = shift_right(mul(power.lower, squared.lower), work);
        power.upper = tanh_ceil_shift_right(mul(power.upper, squared.upper), work);
    }
    return {shift_left(sum.lower, 1u), shift_left(sum.upper, 1u)};
}

double log_certified_positive(double x, rounding_mode_t mode) {
    // frexp normalizes even subnormals exactly. Write x=2^n*y with
    // 1<=y<2 and y=M/2^52. Then z=(M-2^52)/(M+2^52) lies in [0,1/3).
    int exponent;
    const double fraction = std::frexp(x, &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    const auto unit = BigUnsigned::Limb{1} << 52u;
    const int n = exponent - 1;
    const bool negative = n < 0;
    const BigUnsigned multiplier(static_cast<BigUnsigned::Limb>(negative ? -n : n));
    const BigUnsigned numerator(significand - unit);
    const BigUnsigned denominator(significand + unit);
    auto positive_mode = mode;
    if (negative && mode == ROUND_DOWNWARD)
        positive_mode = ROUND_UPWARD;
    else if (negative && mode == ROUND_UPWARD)
        positive_mode = ROUND_DOWNWARD;

    for (std::size_t work = 128u;;) {
        const auto local = log_ratio_fixed(numerator, denominator, work);
        TanhFixedInterval magnitude = local;
        if (n != 0) {
            // The common first-pass enclosure of log(2) depends only on
            // the integer grid, not on x or the floating rounding mode.
            // Immutable local static initialization is thread-safe. Cache
            // both rigorous endpoints, never a rounded binary64 constant.
            // Rare refinements still use the same series at their own width.
            static const auto initial_log_two =
                log_ratio_fixed(BigUnsigned(1u), BigUnsigned(3u), 128u);
            const auto log_two = work == 128u
                                   ? initial_log_two
                                   : log_ratio_fixed(BigUnsigned(1u), BigUnsigned(3u), work);
            const auto scaled_lower = mul(multiplier, log_two.lower);
            const auto scaled_upper = mul(multiplier, log_two.upper);
            if (negative) {
                // -log(x)=|n|*log(2)-log(y)>0. Near one the
                // subtraction may lose bits; refinement recovers them.
                magnitude = {compare(scaled_lower, local.upper) > 0
                                 ? sub(scaled_lower, local.upper)
                                 : BigUnsigned(),
                             sub(scaled_upper, local.lower)};
            } else {
                magnitude = {add(scaled_lower, local.lower),
                             add(scaled_upper, local.upper)};
            }
        }
        const double lower = exp_round_fixed(magnitude.lower, work, positive_mode);
        const double upper = exp_round_fixed(magnitude.upper, work, positive_mode);
        if (lower == upper)
            return negative ? -lower : lower;
        // For positive dyadic x!=1, log(x) cannot be a nonzero
        // algebraic number (Lindemann); in particular not a dyadic
        // rounding boundary. Both rigorous endpoints converge.
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "log certified precision overflow");
    }
}

} // namespace

double log_rnd(double x) {
    if (std::isnan(x))
        return x;
    // Preserve the established raw double/FloatDP negative-domain
    // precondition, including negative infinity.
    ARIADNE_PRECONDITION(x >= 0.0);
    if (x == 0.0)
        return -std::numeric_limits<double>::infinity();
    if (x == 1.0)
        return 0.0;
    if (std::isinf(x))
        return x;
    return log_certified_positive(x, get_builtin_rounding_mode());
}

double pi_rnd() {
    switch (get_builtin_rounding_mode()) {
        case ROUND_TO_NEAREST:
            return _pi_approx;
        case ROUND_DOWNWARD:
            return _pi_down;
        case ROUND_UPWARD:
            return _pi_up;
        default:
            return _pi_approx;
    }
}

double pi_opp() {
    switch (get_builtin_rounding_mode()) {
        case ROUND_TO_NEAREST:
            return _pi_approx;
        case ROUND_DOWNWARD:
            return _pi_up;
        case ROUND_UPWARD:
            return _pi_down;
        default:
            return _pi_approx;
    }
}

namespace {

enum class CertifiedTrig { Sine,
                           Cosine,
                           Tangent };

rounding_mode_t trig_positive_mode(rounding_mode_t mode, bool negative) {
    if (negative && mode == ROUND_DOWNWARD)
        return ROUND_UPWARD;
    if (negative && mode == ROUND_UPWARD)
        return ROUND_DOWNWARD;
    return mode;
}

// Alternating arctan(1/base) series: every term is an exact rational,
// rounded outward to the common integer scale. Once its floor is zero,
// the alternating remainder is bounded by the first omitted term.
TanhFixedInterval trig_atan_reciprocal(unsigned base, const BigUnsigned& one) {
    BigUnsigned power(base);
    const BigUnsigned factor(static_cast<BigUnsigned::Limb>(base) * base);
    BigUnsigned odd(1u);
    BigUnsigned lower, upper;
    bool positive = true;
    for (;;) {
        auto [term, remainder] = divrem(one, mul(power, odd));
        const BigUnsigned term_upper = remainder.is_zero() ? term : add(term, BigUnsigned(1u));
        if (term.is_zero()) {
            if (positive)
                upper = add(upper, term_upper);
            else
                lower = sub(lower, term_upper);
            break;
        }
        if (positive) {
            lower = add(lower, term);
            upper = add(upper, term_upper);
        } else {
            lower = sub(lower, term_upper);
            upper = sub(upper, term);
        }
        power = mul(power, factor);
        odd = add(odd, BigUnsigned(2u));
        positive = !positive;
    }
    return {std::move(lower), std::move(upper)};
}

// Machin's identity: pi/2 = 8 atan(1/5) - 2 atan(1/239) \cite Jones1706.
TanhFixedInterval trig_half_pi(const BigUnsigned& one) {
    const auto first = trig_atan_reciprocal(5u, one);
    const auto second = trig_atan_reciprocal(239u, one);
    return {sub(shift_left(first.lower, 3u), shift_left(second.upper, 1u)),
            sub(shift_left(first.upper, 3u), shift_left(second.lower, 1u))};
}

// Enclose sin or cos on the certified reduced argument in [0,pi/2].
// Accumulate even and odd Taylor terms separately to avoid signed
// intermediate magnitudes. The input interval may slightly exceed pi/2
// but is below 2. Once a term is at most one unit the omitted tail is
// bounded by two units; the terms are decreasing from that point.
TanhFixedInterval trig_series(const TanhFixedInterval& argument,
                              const BigUnsigned& one, std::size_t work,
                              bool cosine) {
    const auto argument_squared = tanh_square_fixed(argument, work);
    TanhFixedInterval term = cosine ? TanhFixedInterval{one, one} : argument;
    TanhFixedInterval positive{}, negative{};
    bool plus = true;
    BigUnsigned::Limb index = cosine ? 0u : 1u;
    for (;;) {
        auto& sum = plus ? positive : negative;
        sum.lower = add(sum.lower, term.lower);
        sum.upper = add(sum.upper, term.upper);
        if (term.upper.bit_length() <= 1u) {
            positive.upper = add(positive.upper, BigUnsigned(2u));
            negative.upper = add(negative.upper, BigUnsigned(2u));
            break;
        }
        term.lower = shift_right(mul(term.lower, argument_squared.lower), work);
        term.upper = tanh_ceil_shift_right(mul(term.upper, argument_squared.upper), work);
        for (unsigned j = 0u; j < 2u; ++j) {
            ++index;
            term.lower = divrem_limb(term.lower, index).first;
            term.upper = tanh_ceil_div_limb(term.upper, index);
        }
        plus = !plus;
    }
    // Both mathematical functions are nonnegative on [0,pi/2].
    return {compare(positive.lower, negative.upper) > 0
                ? sub(positive.lower, negative.upper)
                : BigUnsigned(),
            sub(positive.upper, negative.lower)};
}

// Exact floor(x/(pi/2)) for finite nonnegative binary64 x.
// No narrowing of the quadrant index, even for maximum finite x.
BigUnsigned trig_quadrant_index(double x) {
    if (x < 1.0)
        return BigUnsigned();
    int exponent;
    const double fraction = std::frexp(x, &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    std::size_t work = 128u + static_cast<std::size_t>(exponent);
    for (;;) {
        const auto scale = shift_left(BigUnsigned(1u), work);
        const auto argument = shift_left(BigUnsigned(significand),
                                         work - 53u + static_cast<std::size_t>(exponent));
        const auto half_pi = trig_half_pi(scale);
        const auto lower = quot(argument, half_pi.upper);
        const auto upper = quot(argument, half_pi.lower);
        if (compare(lower, upper) == 0)
            return lower;
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "quadrant index precision overflow");
    }
}

// Positive finite interval: all strictly positive critical points are
// indexed by floor(a/(pi/2))+1 through floor(b/(pi/2)). A nonzero
// binary64 endpoint cannot equal a nonzero integral multiple of pi/2.
unsigned trig_positive_critical_mask(double a, double b) {
    if (a == b)
        return a == 0.0 ? 1u : 0u;
    const auto first = trig_quadrant_index(a);
    const auto last = trig_quadrant_index(b);
    const auto count = sub(last, first);
    if (count.bit_length() > 2u)
        return 15u;
    unsigned mask = a == 0.0 ? 1u : 0u;
    const auto sector = static_cast<unsigned>(first.limb(0u) & 3u);
    const auto steps = static_cast<unsigned>(count.limb(0u));
    for (unsigned j = 1u; j <= steps; ++j)
        mask |= 1u << ((sector + j) & 3u);
    return mask;
}

double trig_certified(double x, CertifiedTrig function) {
    if (!std::isfinite(x))
        return std::numeric_limits<double>::quiet_NaN();
    if (x == 0.0)
        return function == CertifiedTrig::Cosine ? 1.0 : x;
    const auto mode = get_builtin_rounding_mode();
    const bool input_negative = x < 0.0;
    const double magnitude = std::abs(x);

    // For 0<t<=2^-28, t-sin(t)<t^3/6 and tan(t)-t<t^3.
    // These are below half of either adjacent binary64 spacing, even
    // for subnormals. Also 0<1-cos(t)<t^2/2<2^-54.
    if (magnitude <= 0x1p-28) {
        if (function == CertifiedTrig::Cosine)
            return (mode == ROUND_DOWNWARD || mode == ROUND_TOWARD_ZERO)
                     ? std::nextafter(1.0, 0.0)
                     : 1.0;
        const auto positive_mode = trig_positive_mode(mode, input_negative);
        const double result = function == CertifiedTrig::Sine
                                ? ((positive_mode == ROUND_DOWNWARD || positive_mode == ROUND_TOWARD_ZERO)
                                       ? std::nextafter(magnitude, 0.0)
                                       : magnitude)
                                : (positive_mode == ROUND_UPWARD
                                       ? std::nextafter(magnitude, std::numeric_limits<double>::infinity())
                                       : magnitude);
        return input_negative ? -result : result;
    }

    int exponent;
    const double fraction = std::frexp(magnitude, &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    // Reserve exponent bits for argument reduction, leaving at least
    // 128 bits for the reduced value. No quotient is narrowed to a
    // machine integer, even when x is near DBL_MAX.
    std::size_t work = 128u + static_cast<std::size_t>(exponent > 0 ? exponent : 0);
    for (;;) {
        const BigUnsigned one = shift_left(BigUnsigned(1u), work);
        const BigUnsigned scaled = shift_left(BigUnsigned(significand),
                                              work - static_cast<std::size_t>(exponent < 53 ? 53 - exponent : 0) +
                                                  static_cast<std::size_t>(exponent > 53 ? exponent - 53 : 0));
        const auto half_pi = trig_half_pi(one);
        const auto quadrant = quot(scaled, half_pi.upper);
        if (compare(quadrant, quot(scaled, half_pi.lower)) == 0) {
            const TanhFixedInterval reduced{
                sub(scaled, mul(quadrant, half_pi.upper)),
                sub(scaled, mul(quadrant, half_pi.lower))};
            const unsigned sector = static_cast<unsigned>(quadrant.limb(0u) & 3u);
            const auto sine = trig_series(reduced, one, work, false);
            const auto cosine = trig_series(reduced, one, work, true);
            TanhFixedInterval result;
            bool result_negative;
            bool ready = true;
            if (function == CertifiedTrig::Sine) {
                result = (sector & 1u) != 0u ? cosine : sine;
                result_negative = (sector >= 2u) != input_negative;
            } else if (function == CertifiedTrig::Cosine) {
                result = (sector & 1u) != 0u ? sine : cosine;
                result_negative = sector == 1u || sector == 2u;
            } else {
                const auto& numerator = (sector & 1u) != 0u ? cosine : sine;
                const auto& denominator = (sector & 1u) != 0u ? sine : cosine;
                result_negative = ((sector & 1u) != 0u) != input_negative;
                ready = !denominator.lower.is_zero();
                if (ready) {
                    result = {Detail::scaled_unsigned_quotient(numerator.lower, denominator.upper, work, false),
                              Detail::scaled_unsigned_quotient(numerator.upper, denominator.lower, work, true)};
                }
            }
            if (ready) {
                const auto positive_mode = trig_positive_mode(mode, result_negative);
                const double lower = exp_round_fixed(result.lower, work, positive_mode);
                const double upper = exp_round_fixed(result.upper, work, positive_mode);
                if (lower == upper)
                    return result_negative ? -lower : lower;
            }
        }
        // Nonzero dyadic arguments cannot be quadrant boundaries, poles
        // or exact dyadic trigonometric results (Lindemann-Weierstrass).
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "trigonometric certified precision overflow");
    }
}

} // namespace

unsigned Detail::binary64_trig_critical_mask(double lower, double upper) {
    ARIADNE_PRECONDITION(std::isfinite(lower) && std::isfinite(upper) && lower <= upper);
    if (lower >= 0.0)
        return trig_positive_critical_mask(lower, upper);
    const unsigned negative = trig_positive_critical_mask(upper < 0.0 ? -upper : 0.0, -lower);
    // Reflect sector j to -j modulo four.
    const unsigned reflected = (negative & 5u) | ((negative & 2u) << 2u) |
                               ((negative & 8u) >> 2u);
    return upper <= 0.0 ? reflected : reflected | trig_positive_critical_mask(0.0, upper);
}

double sin_rnd(double x) {
    return trig_certified(x, CertifiedTrig::Sine);
}

double nul_rnd(double) { return 0.0; }
double pos_rnd(double x) { return +x; }
double neg_rnd(double x) { return -x; }
double hlf_rnd(double x) { return x / 2; }
double sqr_rnd(double x) { return (volatile double&)x * (volatile double&)x; }
double rec_rnd(double x) { return 1.0 / (volatile double&)x; }
double add_rnd(double x1, double x2) { return (volatile double&)x1 + (volatile double&)x2; }
double sub_rnd(double x1, double x2) { return (volatile double&)x1 - (volatile double&)x2; }
double mul_rnd(double x1, double x2) { return (volatile double&)x1 * (volatile double&)x2; }
double div_rnd(double x1, double x2) { return (volatile double&)x1 / (volatile double&)x2; }

double abs_rnd(double x) { return std::abs(x); }
double max_rnd(double x1, double x2) { return std::max(x1, x2); }
double min_rnd(double x1, double x2) { return std::min(x1, x2); }

double add_opp(double x, double y) {
    volatile double t = (-x) - y;
    return -t;
}
double sub_opp(double x, double y) {
    volatile double t = (-x) + y;
    return -t;
}
double mul_opp(double x, double y) {
    volatile double t = (-x) * y;
    return -t;
}
double div_opp(double x, double y) {
    volatile double t = (-x) / y;
    return -t;
}

double neg_rec_rnd(double x) { return (-1.0) / (volatile double&)x; }
double neg_rec_opp(double x) {
    volatile double t = 1.0 / x;
    return -t;
}

double cos_rnd(double x) {
    return trig_certified(x, CertifiedTrig::Cosine);
}

double pos_sin_rnd_series(double x) {
    static const long long int c[9] = {1LL, -6LL, 120LL, -5040LL, 362880LL, -39916800LL, 6227020800LL, -1307674368000LL, 355687428096000LL};

    // Compute sin(x) by Taylor series
    volatile double s, w, y;
    // TODO: Use Horner's scheme. Need a different algorithm for the case that x is negative
    s = x * x;
    w = horner_rnd(8, s, c);
    y = x * w;

    return y;
}

double neg_sin_rnd_series(double x) {
    static const long long int c[9] = {1LL, -6LL, 120LL, -5040LL, 362880LL, -39916800LL, 6227020800LL, -1307674368000LL, 355687428096000LL};

    // Compute sin(x) by Taylor series
    volatile double s, w, y;
    // TODO: Use Horner's scheme. Need a different algorithm for the case that x is negative
    s = (-x) * x;
    s = -s;
    w = horner_opp(8, s, c);
    y = x * (-w);

    return y;
}

double pos_cos_rnd_series(double x) {
    static const long long int c[9] = {1LL, -2LL, 24LL, -720LL, 40320LL, -3628800LL, 479001600LL, -87178291200LL, 20922789888000LL};

    // Compute cos(x) by Taylor series. Since cos(x) is decreasing in x^2,
    // we need to use opposite rounding for the computation of x^2

    volatile double s, y;
    s = (-x) * x;
    s = -s;
    y = 0.0;
    y = horner_rnd(8, s, c);
    return y;
}

double neg_cos_rnd_series(double x) {
    static const long long int c[9] = {1LL, -2LL, 24LL, -720LL, 40320LL, -3628800LL, 479001600LL, -87178291200LL, 20922789888000LL};
    volatile double s, y;
    s = x * x;
    y = 0.0;
    y = horner_opp(8, s, c);
    return -y;
}

double tan_rnd(double x) {
    return trig_certified(x, CertifiedTrig::Tangent);
}

double tan_rnd_series(double x) {
    // Need |x|<=pi/8

    // Numerators of Taylor coefficients
    static const int64_t cn[13] = {
        1LL, 1LL, 2LL, 17LL, 62LL, 1382LL, 21844LL, 929569LL, 6404582LL, 443861162LL,
        18888466084LL, 113927491862LL, 58870668456604LL};

    // Denominators of Taylor coefficients
    static const int64_t cd[13] = {
        1LL, 3LL, 15LL, 315LL, 2835LL, 155925LL, 6081075LL, 638512875LL, 10854718875LL, 1856156927625LL,
        194896477400625LL, 2900518163668125LL, 3698160658676859375LL};

    // To get enough accuracy, we need |x|<pi/8
    // since we can't store the rational coefficients exactly.
    // Note that we could in principle use approximations to the
    // coesfficients, but this goes against the "spirit" of the code.

    volatile double c, s, w, r;
    if (x >= 0) {
        s = x * x;
        w = double(cn[12]) / cd[12];
        for (Int i = 11; i >= 0; --i) {
            c = double(cn[i]) / cd[i];
            w = c + s * w;
        }
        r = x * w;
    } else {
        s = (-x) * x;
        s = -s;
        w = double(-cn[12]) / cd[12];
        for (Int i = 12; i >= 0; --i) {
            c = double(-cn[i]) / cd[i];
            w = c + s * w;
        }
        r = x * (-w);
    }
    return r;
}

namespace {

enum class CertifiedInverseTrig { Arctangent,
                                  Arcsine,
                                  Arccosine };

// Exact dyadic ratio, including subnormal inputs.
TanhFixedInterval inverse_input_ratio(double magnitude) {
    int exponent;
    const double fraction = std::frexp(magnitude, &exponent);
    const auto significand = static_cast<BigUnsigned::Limb>(std::ldexp(fraction, 53));
    const int shift = exponent - 53;
    if (shift >= 0)
        return {shift_left(BigUnsigned(significand), static_cast<std::size_t>(shift)),
                BigUnsigned(1u)};
    return {BigUnsigned(significand),
            shift_left(BigUnsigned(1u), static_cast<std::size_t>(-shift))};
}

TanhFixedInterval inverse_subtract(const TanhFixedInterval& a,
                                   const TanhFixedInterval& b) {
    // All callers know the exact difference is nonnegative.
    return {compare(a.lower, b.upper) > 0 ? sub(a.lower, b.upper) : BigUnsigned(),
            sub(a.upper, b.lower)};
}

// atan(a/b), 0<=a/b<=1/2. Outward fixed-point powers and alternating
// series. When the upper term is <= one unit, the alternating remainder
// has magnitude <= one unit.
TanhFixedInterval inverse_atan_series(const BigUnsigned& numerator,
                                      const BigUnsigned& denominator,
                                      std::size_t work) {
    if (numerator.is_zero())
        return {};
    TanhFixedInterval power{
        Detail::scaled_unsigned_quotient(numerator, denominator, work, false),
        Detail::scaled_unsigned_quotient(numerator, denominator, work, true)};
    const auto squared = tanh_square_fixed(power, work);
    TanhFixedInterval positive{}, negative{};
    bool plus = true;
    for (BigUnsigned::Limb odd = 1u;; odd += 2u) {
        const auto term_lower = divrem_limb(power.lower, odd).first;
        const auto term_upper = tanh_ceil_div_limb(power.upper, odd);
        auto& sum = plus ? positive : negative;
        sum.lower = add(sum.lower, term_lower);
        sum.upper = add(sum.upper, term_upper);
        if (term_upper.bit_length() <= 1u) {
            positive.upper = add(positive.upper, BigUnsigned(1u));
            negative.upper = add(negative.upper, BigUnsigned(1u));
            break;
        }
        power.lower = shift_right(mul(power.lower, squared.lower), work);
        power.upper = tanh_ceil_shift_right(mul(power.upper, squared.upper), work);
        plus = !plus;
    }
    return inverse_subtract(positive, negative);
}

// Arbitrary nonnegative rational: reciprocal reflection first, then
// atan(t)=pi/4-atan((1-t)/(1+t)) for 1/2<t<=1.
TanhFixedInterval inverse_atan_ratio(const BigUnsigned& numerator,
                                     const BigUnsigned& denominator,
                                     const TanhFixedInterval& half_pi,
                                     std::size_t work) {
    if (numerator.is_zero())
        return {};
    const bool reciprocal = compare(numerator, denominator) > 0;
    const auto& a = reciprocal ? denominator : numerator;
    const auto& b = reciprocal ? numerator : denominator;
    TanhFixedInterval result;
    if (compare(shift_left(a, 1u), b) <= 0) {
        result = inverse_atan_series(a, b, work);
    } else {
        const TanhFixedInterval quarter_pi{shift_right(half_pi.lower, 1u),
                                           tanh_ceil_shift_right(half_pi.upper, 1u)};
        result = inverse_subtract(quarter_pi,
                                  inverse_atan_series(sub(b, a), add(b, a), work));
    }
    return reciprocal ? inverse_subtract(half_pi, result) : result;
}

double inverse_trig_certified(double x, CertifiedInverseTrig function) {
    if (std::isnan(x))
        return x;
    const bool arctangent = function == CertifiedInverseTrig::Arctangent;
    const bool arccosine = function == CertifiedInverseTrig::Arccosine;
    const double magnitude = std::abs(x);
    if (!arctangent)
        ARIADNE_PRECONDITION(magnitude <= 1.0);
    if (x == 0.0 && !arccosine)
        return x;
    if (arccosine && x == 1.0)
        return 0.0;

    const auto mode = get_builtin_rounding_mode();
    const bool input_negative = x < 0.0;
    const bool result_negative = !arccosine && input_negative;
    const auto positive_mode = trig_positive_mode(mode, result_negative);
    // For 0<t<=2^-28, both 0<t-atan(t)<t^3 and
    // 0<asin(t)-t<t^3 are below half either adjacent spacing.
    if (!arccosine && magnitude <= 0x1p-28) {
        const double tiny_result = arctangent
                                     ? ((positive_mode == ROUND_DOWNWARD || positive_mode == ROUND_TOWARD_ZERO)
                                            ? std::nextafter(magnitude, 0.0)
                                            : magnitude)
                                     : (positive_mode == ROUND_UPWARD
                                            ? std::nextafter(magnitude, std::numeric_limits<double>::infinity())
                                            : magnitude);
        return result_negative ? -tiny_result : tiny_result;
    }

    const bool endpoint = arctangent ? std::isinf(x) : magnitude == 1.0;
    const auto input_ratio = (endpoint || x == 0.0)
                               ? TanhFixedInterval{}
                               : inverse_input_ratio(magnitude);
    // For asin/acos, sqrt(1-x^2) is bracketed at the integer scale
    // by isqrt(floor((d^2-n^2)*2^(2*work)/d^2)) and its successor.
    // These are exact integer operations, not a rounded FloatDP sqrt.
    BigUnsigned denominator_squared, radicand;
    if (!arctangent && !endpoint && x != 0.0) {
        denominator_squared = square(input_ratio.upper);
        radicand = sub(denominator_squared, square(input_ratio.lower));
    }

    for (std::size_t work = 128u;;) {
        const BigUnsigned scale = shift_left(BigUnsigned(1u), work);
        const auto half_pi = trig_half_pi(scale);
        TanhFixedInterval result{};
        bool ready = true;
        if (endpoint) {
            result = half_pi;
        } else if (arctangent) {
            result = inverse_atan_ratio(input_ratio.lower, input_ratio.upper, half_pi, work);
        } else if (x != 0.0) {
            const auto double_work = Detail::checked_unsigned_add(work, work,
                                                                  "inverse trig square scale overflow");
            const auto root_lower = isqrt(quot(shift_left(radicand, double_work), denominator_squared));
            ready = !root_lower.is_zero();
            if (ready) {
                const auto root_upper = add(root_lower, BigUnsigned(1u));
                const auto scaled_numerator = shift_left(input_ratio.lower, work);
                // asin(t)=atan(t/sqrt(1-t^2)), with monotone atan.
                const auto lower = inverse_atan_ratio(scaled_numerator,
                                                      mul(input_ratio.upper, root_upper), half_pi, work);
                const auto upper = inverse_atan_ratio(scaled_numerator,
                                                      mul(input_ratio.upper, root_lower), half_pi, work);
                result = {lower.lower, upper.upper};
            }
        }
        if (ready) {
            if (arccosine) {
                result = input_negative
                           ? TanhFixedInterval{add(half_pi.lower, result.lower),
                                               add(half_pi.upper, result.upper)}
                           : inverse_subtract(half_pi, result);
            }
            const double lower = exp_round_fixed(result.lower, work, positive_mode);
            const double upper = exp_round_fixed(result.upper, work, positive_mode);
            if (lower == upper)
                return result_negative ? -lower : lower;
        }
        // Except for explicitly handled zeros, inverse trig values of
        // algebraic arguments are transcendental; pi endpoints also
        // cannot be dyadic rounding boundaries.
        work = Detail::checked_unsigned_add(work, std::size_t{64u},
                                            "inverse trig certified precision overflow");
    }
}

} // namespace

double atan_rnd_series(double x) {
    ARIADNE_PRECONDITION(std::abs(x) < 0.5);
    return inverse_trig_certified(x, CertifiedInverseTrig::Arctangent);
}

double atan_rnd(double x) {
    return inverse_trig_certified(x, CertifiedInverseTrig::Arctangent);
}

double asin_rnd(double x) {
    return inverse_trig_certified(x, CertifiedInverseTrig::Arcsine);
}

double acos_rnd(double x) {
    return inverse_trig_certified(x, CertifiedInverseTrig::Arccosine);
}

} // namespace Ariadne
