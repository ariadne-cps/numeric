/***************************************************************************
 *            test_float_rounding.cpp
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
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <fenv.h>

#include "numeric/double.hpp"
#include "numeric/dyadic.hpp"
#include "numeric/floatmp.hpp"
#include "numeric/floats.hpp"
#include "numeric/numeric.hpp"
#include "numeric/rounding.hpp"
#include "utility/macros.hpp"

#include "ariadne-testing.hpp"

using namespace std;
using namespace Ariadne;

namespace {

template<class PR>
constexpr bool check_float_rounding_concept() {
    using F = RawFloat<PR>;
    return requires(PR pr, Int n, Nat m, ExactDouble d, F x, F y) {
        F(pr);
        F(n, pr);
        F(m, pr);
        F(d, pr);
        x = n;
        x = m;
        x = d;
        x = y;
        max(x, y);
        min(x, y);
        abs(x);
        nul(x);
        pos(x);
        neg(x);
        hlf(x);
        add(near, x, y);
        add(down, x, y);
        add(up, x, y);
        sub(near, x, y);
        sub(down, x, y);
        sub(up, x, y);
        mul(near, x, y);
        mul(down, x, y);
        mul(up, x, y);
        div(near, x, y);
        div(down, x, y);
        div(up, x, y);
        sqr(approx, x);
        rec(approx, x);
        sqrt(approx, x);
        exp(approx, x);
        log(approx, x);
        sin(approx, x);
        cos(approx, x);
        tan(approx, x);
        tanh(approx, x);
        asin(approx, x);
        acos(approx, x);
        atan(approx, x);
        pow(approx, x, n);
        pow(approx, x, m);
        +x;
        -x;
        x + y;
        x - y;
        x * y;
        x / y;
        F::set_rounding_to_nearest();
        F::set_rounding_downward();
        F::set_rounding_upward();
        F::set_rounding_toward_zero();
        F::get_rounding_mode();
        x.precision();
    };
}

static_assert(check_float_rounding_concept<DoublePrecision>());
static_assert(check_float_rounding_concept<MultiplePrecision>());

#ifndef ARIADNE_TEST_DATA_DIR
#error "Provide the absolute test data directory from CMake"
#endif

inline constexpr char ARIADNE_FLOATMP_ROUNDING_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_rounding.tsv";
inline constexpr char ARIADNE_FLOATMP_ADD_SUB_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_add_sub.tsv";
inline constexpr char ARIADNE_FLOATMP_EXP_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_exp.tsv";
inline constexpr char ARIADNE_FLOATMP_POW_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_pow.tsv";
inline constexpr char ARIADNE_FLOATMP_SQRT_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_sqrt.tsv";
inline constexpr char ARIADNE_FLOATMP_LOG_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_log.tsv";
inline constexpr char ARIADNE_FLOATMP_CENTERED_EXP_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_centered_exp.tsv";
inline constexpr char ARIADNE_FLOATMP_ASIN_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_asin.tsv";
inline constexpr char ARIADNE_FLOATMP_ACOS_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_acos.tsv";
inline constexpr char ARIADNE_FLOATMP_ATAN_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_atan.tsv";
inline constexpr char ARIADNE_FLOATMP_SIN_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_sin.tsv";
inline constexpr char ARIADNE_FLOATMP_COS_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_cos.tsv";
inline constexpr char ARIADNE_FLOATMP_TAN_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_tan.tsv";
inline constexpr char ARIADNE_FLOATMP_GET_D_ORACLE_PATH[] = ARIADNE_TEST_DATA_DIR "/floatmp_get_d.tsv";
// Exact references, keyed by precision, mode, and the rational input.
// Ordered lookup avoids quadratic duplicate checking and linear scans as
// the frozen oracle dataset grows. The comparator uses exact Rational order.
// Render the actual rounding-mode key in structured failure contexts.
const char* floatmp_rounding_label(FloatMP::RoundingModeType mode) {
    if (mode == FloatMP::ROUND_TO_NEAREST)
        return "nearest";
    if (mode == FloatMP::ROUND_DOWNWARD)
        return "downward";
    if (mode == FloatMP::ROUND_UPWARD)
        return "upward";
    if (mode == FloatMP::ROUND_TOWARD_ZERO)
        return "toward_zero";
    return "unknown";
}
struct FloatMPGoldenKey {
    std::size_t bits;
    char mode;
    Rational input;
};
struct FloatMPGoldenKeyLess {
    bool operator()(const FloatMPGoldenKey& a,
                    const FloatMPGoldenKey& b) const {
        if (a.bits != b.bits)
            return a.bits < b.bits;
        if (a.mode != b.mode)
            return a.mode < b.mode;
        return static_cast<bool>(a.input < b.input);
    }
};
using FloatMPGoldenTable = std::map<FloatMPGoldenKey, Rational, FloatMPGoldenKeyLess>;
FloatMPGoldenTable load_floatmp_golden_rows(const char* path,
                                            std::size_t expected_rows) {
    std::ifstream file(path);
    if (!file)
        throw std::runtime_error(
            std::string("Missing FloatMP oracle: ") + path);
    FloatMPGoldenTable rows;
    std::string line;
    unsigned long line_number = 0ul;
    while (std::getline(file, line)) {
        ++line_number;
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        std::size_t bits = 0u;
        std::string tag, in_num, in_den, out_num, out_den, extra;
        if (!(fields >> bits >> tag >> in_num >> in_den >> out_num >> out_den) || (fields >> extra)) {
            throw std::runtime_error("Malformed FloatMP oracle line " + std::to_string(line_number));
        }
        if (bits < 2u || tag.size() != 1u ||
            (tag[0] != 'N' && tag[0] != 'D' && tag[0] != 'U' && tag[0] != 'Z')) {
            throw std::runtime_error("Invalid FloatMP oracle mode/precision at line " + std::to_string(line_number));
        }
        const Rational input{Integer(String(in_num)), Integer(String(in_den))};
        const Rational expected{Integer(String(out_num)), Integer(String(out_den))};
        if (!rows.emplace(FloatMPGoldenKey{bits, tag[0], input},
                          expected)
                 .second) {
            throw std::runtime_error("Duplicate FloatMP oracle line " + std::to_string(line_number));
        }
    }
    if (rows.size() != expected_rows)
        throw std::runtime_error(
            std::string("Unexpected FloatMP oracle row count in ") + path +
            ": " + std::to_string(rows.size()) +
            " (expected " + std::to_string(expected_rows) + ")");
    return rows;
}
// Recover nearest-even binary64 input independently of FloatDP's rounded
// constructor. Rational::get_d truncates; compare the exact midpoint and
// resolve ties by the low bit of the adjacent binary64 significands.
double nearest_binary64_oracle_input(const Rational& source) {
    const double truncated = source.get_d();
    const Rational base{ExactDouble(truncated)};
    if (cmp(source, base) == Comparison::EQUAL)
        return truncated;
    const bool toward_negative = cmp(source, base) == Comparison::LESS;
    const double adjacent = std::nextafter(truncated,
                                           toward_negative ? -std::numeric_limits<double>::infinity()
                                                           : std::numeric_limits<double>::infinity());
    const Rational midpoint = (base + Rational(ExactDouble(adjacent))) / Rational(2);
    const Comparison position = cmp(source, midpoint);
    if (position == Comparison::EQUAL) {
        return (std::bit_cast<std::uint64_t>(truncated) & 1u) != 0u
                 ? adjacent
                 : truncated;
    }
    const bool closer_to_adjacent = toward_negative
                                      ? position == Comparison::LESS
                                      : position == Comparison::GREATER;
    return closer_to_adjacent ? adjacent : truncated;
}

const Rational& find_floatmp_golden(const FloatMPGoldenTable& rows,
                                    std::size_t bits,
                                    FloatMP::RoundingModeType mode,
                                    const Rational& input) {
    char tag = '?';
    if (mode == FloatMP::ROUND_TO_NEAREST)
        tag = 'N';
    else if (mode == FloatMP::ROUND_DOWNWARD)
        tag = 'D';
    else if (mode == FloatMP::ROUND_UPWARD)
        tag = 'U';
    else if (mode == FloatMP::ROUND_TOWARD_ZERO)
        tag = 'Z';
    else
        throw std::invalid_argument("Unknown FloatMP rounding mode");
    const auto found = rows.find(FloatMPGoldenKey{bits, tag, input});
    if (found != rows.end())
        return found->second;
    throw std::runtime_error("Missing FloatMP oracle: bits=" + std::to_string(bits) + " mode=" + tag);
}
const Rational& floatmp_golden(std::size_t bits,
                               FloatMP::RoundingModeType mode,
                               const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_ROUNDING_ORACLE_PATH, 4794u);
    return find_floatmp_golden(rows, bits, mode, input);
}
const Rational& floatmp_add_sub_golden(std::size_t bits,
                                       FloatMP::RoundingModeType mode,
                                       const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_ADD_SUB_ORACLE_PATH, 1780u);
    return find_floatmp_golden(rows, bits, mode, input);
}
const Rational& floatmp_exp_golden(std::size_t bits,
                                   FloatMP::RoundingModeType mode,
                                   const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_EXP_ORACLE_PATH, 320u);
    return find_floatmp_golden(rows, bits, mode, input);
}
const Rational& floatmp_sqrt_golden(std::size_t bits,
                                    FloatMP::RoundingModeType mode,
                                    const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_SQRT_ORACLE_PATH, 300u);
    return find_floatmp_golden(rows, bits, mode, input);
}
const Rational& floatmp_log_golden(std::size_t bits,
                                   FloatMP::RoundingModeType mode,
                                   const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_LOG_ORACLE_PATH, 452u);
    return find_floatmp_golden(rows, bits, mode, input);
}

const Rational& floatmp_centered_exp_golden(std::size_t bits,
                                            FloatMP::RoundingModeType mode,
                                            const Rational& input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_CENTERED_EXP_ORACLE_PATH, 568u);
    return find_floatmp_golden(rows, bits, mode, input);
}

// Inverse-trigonometric references are keyed by the ORIGINAL Rational.
// Nearest/even conversion of that source was computed offline, independent
// of FloatMP, and cannot silently follow a broken FloatMP constructor.
const Rational& floatmp_asin_golden(std::size_t bits,
                                    FloatMP::RoundingModeType mode,
                                    const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_ASIN_ORACLE_PATH, 728u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}
const Rational& floatmp_acos_golden(std::size_t bits,
                                    FloatMP::RoundingModeType mode,
                                    const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_ACOS_ORACLE_PATH, 728u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}

const Rational& floatmp_atan_golden(std::size_t bits,
                                    FloatMP::RoundingModeType mode,
                                    const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_ATAN_ORACLE_PATH, 1348u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}

// Trigonometric fixtures use the original signed Rational. Offline
// input conversion to a p-bit binary value was independently rounded
// nearest/even, so no FloatMP constructor error can shift the key.
const Rational& floatmp_sin_golden(std::size_t bits,
                                   FloatMP::RoundingModeType mode,
                                   const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_SIN_ORACLE_PATH, 1080u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}
const Rational& floatmp_cos_golden(std::size_t bits,
                                   FloatMP::RoundingModeType mode,
                                   const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_COS_ORACLE_PATH, 1080u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}

const Rational& floatmp_tan_golden(std::size_t bits,
                                   FloatMP::RoundingModeType mode,
                                   const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_TAN_ORACLE_PATH, 1216u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}

// Expected values are unsigned binary64 bit-patterns stored as exact
// integral Rationals (denominator 1) in the existing golden file format.
// Original source keys are intentionally independent of FloatMP::get_d
// and of any FloatMP constructor's result.
const Rational& floatmp_get_d_bits_golden(std::size_t bits,
                                          FloatMP::RoundingModeType mode,
                                          const Rational& original_input) {
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_FLOATMP_GET_D_ORACLE_PATH, 272u);
    return find_floatmp_golden(rows, bits, mode, original_input);
}

// Integer power lookup uses the original exact Rational and exponent
// as its key. The offline data performs the nearest-even input rounding
// independently, so the test does not derive its oracle from FloatMP.
struct FloatMPPowerGoldenKey {
    std::size_t bits;
    char mode;
    Rational input;
    std::size_t degree;
};
struct FloatMPPowerGoldenKeyLess {
    bool operator()(const FloatMPPowerGoldenKey& a,
                    const FloatMPPowerGoldenKey& b) const {
        if (a.bits != b.bits)
            return a.bits < b.bits;
        if (a.mode != b.mode)
            return a.mode < b.mode;
        if (a.input != b.input)
            return static_cast<bool>(a.input < b.input);
        return a.degree < b.degree;
    }
};
using FloatMPPowerGoldenTable =
    std::map<FloatMPPowerGoldenKey, Rational, FloatMPPowerGoldenKeyLess>;

FloatMPPowerGoldenTable load_floatmp_power_golden_rows(
    const char* path = ARIADNE_FLOATMP_POW_ORACLE_PATH,
    std::size_t expected_rows = 2400u) {
    std::ifstream file(path);
    if (!file)
        throw std::runtime_error(
            std::string("Missing FloatMP integer power oracle: ") + path);
    FloatMPPowerGoldenTable rows;
    std::string line;
    std::size_t line_number = 0u;
    while (std::getline(file, line)) {
        ++line_number;
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream fields(line);
        std::size_t bits = 0u;
        std::size_t degree = 0u;
        std::string mode, in_num, in_den, out_num, out_den, extra;
        if (!(fields >> bits >> mode >> in_num >> in_den >> degree >> out_num >> out_den) || (fields >> extra)) {
            throw std::runtime_error("Malformed FloatMP power fixture line " + std::to_string(line_number));
        }
        if (bits < 2u || mode.size() != 1u ||
            (mode[0] != 'N' && mode[0] != 'D' &&
             mode[0] != 'U' && mode[0] != 'Z')) {
            throw std::runtime_error("Invalid FloatMP power fixture metadata at line " + std::to_string(line_number));
        }
        const Rational input{Integer(String(in_num)), Integer(String(in_den))};
        const Rational expected{Integer(String(out_num)), Integer(String(out_den))};
        if (!rows.emplace(FloatMPPowerGoldenKey{bits, mode[0], input, degree},
                          expected)
                 .second) {
            throw std::runtime_error("Duplicate FloatMP power fixture line " + std::to_string(line_number));
        }
    }
    if (rows.size() != expected_rows)
        throw std::runtime_error(
            "Unexpected FloatMP integer power oracle row count: " + std::to_string(rows.size()));
    return rows;
}
const Rational& floatmp_power_golden(std::size_t bits,
                                     FloatMP::RoundingModeType mode,
                                     const Rational& input,
                                     Nat degree) {
    static const auto rows = load_floatmp_power_golden_rows();
    char tag = '?';
    if (mode == FloatMP::ROUND_TO_NEAREST)
        tag = 'N';
    else if (mode == FloatMP::ROUND_DOWNWARD)
        tag = 'D';
    else if (mode == FloatMP::ROUND_UPWARD)
        tag = 'U';
    else if (mode == FloatMP::ROUND_TOWARD_ZERO)
        tag = 'Z';
    else
        throw std::invalid_argument("Unknown FloatMP integer power rounding mode");
    const auto found = rows.find(FloatMPPowerGoldenKey{
        bits, tag, input, static_cast<std::size_t>(degree)});
    if (found != rows.end())
        return found->second;
    throw std::runtime_error("Missing FloatMP power fixture: bits=" + std::to_string(bits) + " mode=" + tag +
                             " degree=" + std::to_string(degree));
}

// Diagnostic-only wall-clock checkpoints. They do not alter test inputs,
// assertions, execution order, or the arithmetic implementation.
class FloatMPPhaseTiming {
    const char* _name;
    std::size_t _enclosing_bits;
    std::chrono::steady_clock::time_point _begin;

  public:
    FloatMPPhaseTiming(const char* name, std::size_t enclosing_bits)
        : _name(name), _enclosing_bits(enclosing_bits),
          _begin(std::chrono::steady_clock::now()) {
        std::cerr << "[floatmp-timing] BEGIN " << _name
                  << " suite_bits=" << _enclosing_bits << '\n';
    }
    ~FloatMPPhaseTiming() {
        const auto elapsed = std::chrono::duration<double, std::milli>(
                                 std::chrono::steady_clock::now() - _begin)
                                 .count();
        std::cerr << "[floatmp-timing] END " << _name
                  << " suite_bits=" << _enclosing_bits
                  << " elapsed_ms=" << elapsed << '\n';
    }
    FloatMPPhaseTiming(const FloatMPPhaseTiming&) = delete;
    FloatMPPhaseTiming& operator=(const FloatMPPhaseTiming&) = delete;
};

} // namespace

template<class PR>
class TestFloatRounding : public Ariadne::Testing::ContextFixture {
    using Float = RawFloat<PR>;
    PR precision;

  public:
    TestFloatRounding(PR prec, Ariadne::Testing::Context& ctx);
    // Every method is registered as its own case, preserving phase order.
    Void test_class();
    Void test_limits();
    Void test_conversion_from_to();
    Void test_conversion_between();
    Void test_stream();
    Void test_comparison();
    Void test_rounding_mode();
    Void test_rounding_session();
    Void test_double_rounding();
    Void test_directed_residuals();
    Void test_short_add_sub_window();
    Void test_short_fma_window();
    Void test_coupled_product_rounding();
    Void test_coupled_ratio_rounding();
    Void test_coupled_sum_rounding();
    Void test_fused_bounds_fma();
    Void test_arithmetic();
    Void test_cosine();
    Void test_arctan();
    Void test_precision_regressions();
    Void test_short_power_and_tanh();
    Void test_sigmoid_softplus();
    Void test_activation_benchmark_inputs();
    Void test_function();
    Void test_floatdp_exp_extremes();
    Void test_floatdp_trig_extremes();
    Void test_floatdp_log_extremes();
    Void test_floatdp_inverse_trig_extremes();
    Void test_floatdp_bounds_oracles();
    Void test_floatdp_monotone_bounds_oracles();
    Void test_floatmp_trig_bounds_oracles(const char* path, std::size_t rows, unsigned operation);
    Void test_bounds_log_sqrt_domain();
    Void test_bounds_sqrt_oracles();
    template<class Scalar, class Hull>
    Void test_historical_binary64_audit(const char* primary_path, std::size_t primary_rows,
                                        const char* supplement_path, std::size_t supplement_rows, int first, int last,
                                        std::size_t expected_points, double (*raw)(double), Scalar scalar, Hull hull);
    template<class Evaluate>
    Void test_floatdp_general_transcendental(const char* path, std::size_t total_rows,
                                             std::size_t binary64_rows, std::size_t outside_rows,
                                             Evaluate evaluate);
};

template<class PR>
TestFloatRounding<PR>::TestFloatRounding(PR pr, Ariadne::Testing::Context& ctx)
    : Ariadne::Testing::ContextFixture(ctx), precision(pr) {
}

// Test that the type implements all operations of
// the Float concept without testing correctness
template<class PR>
Void TestFloatRounding<PR>::test_class() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;
    // Construct from an Int
    Float f1(2, precision);
    this->ctx().inspect("f1", f1);
    ARIADNE_TESTING_EXPECT_EQUAL(f1, 2);
    // Construct from an ExactDouble
    Float f2(1.25_x, precision);
    this->ctx().inspect("f2", f2);
    ARIADNE_TESTING_EXPECT_EQUAL(f2, 1.25_x);
    // Copy constructor
    Float f3(f2);
    this->ctx().inspect("f3", f3);
    ARIADNE_TESTING_EXPECT_EQUAL(f3, f2);

    // Assign from an Int
    this->ctx().note("execute: f1=3");
    f1 = 3;
    ARIADNE_TESTING_EXPECT_EQUAL(f1, 3);
    // Assign from a double
    this->ctx().note("execute: f2=2.25_x");
    f2 = 2.25_x;
    ARIADNE_TESTING_EXPECT_EQUAL(f2, 2.25_x);
    // Copy assignment
    this->ctx().note("execute: f3=f2");
    f3 = f2;
    ARIADNE_TESTING_EXPECT_EQUAL(f3, f2);
    // Self-assignment
    this->ctx().note("execute: self-assignment f3");
    Float& self = f3;
    f3 = self;
    ARIADNE_TESTING_EXPECT_EQUAL(f3, f2);

    if (not(precision == Float::get_default_precision())) {
        PR low_precision = min(precision, Float::get_default_precision());
        PR high_precision = max(precision, Float::get_default_precision());
        Float f4(2.25_x, high_precision);
        this->ctx().inspect("f4", f4);
        Float f5(3.75_x, low_precision);
        this->ctx().inspect("f5", f5);
        this->ctx().note("execute: f5=f4");
        f5 = f4;
        ARIADNE_TESTING_EXPECT_EQUAL(f5.precision(), high_precision);
        ARIADNE_TESTING_EXPECT_EQUAL(f5, f4);
        Float f6(low_precision);
        this->ctx().inspect("f6", f6);
        this->ctx().note("execute: f6=std::move(f4)");
        f6 = std::move(f4);
        ARIADNE_TESTING_EXPECT_EQUAL(f6.precision(), high_precision);
        ARIADNE_TESTING_EXPECT_EQUAL(f6, f5);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_limits() {
    ExactDouble pinf_d = cast_exact(std::numeric_limits<double>::infinity());
    ExactDouble ninf_d = cast_exact(-std::numeric_limits<double>::infinity());
    ExactDouble nan_d = cast_exact(std::numeric_limits<double>::quiet_NaN());

    Float zero = Float(0, precision);
    Float one = Float(1, precision);
    Float two_value = Float(2, precision);

    Float min = Float::min(precision);
    Float eps = Float::eps(precision);
    Float max = Float::max(precision);

    Float inf_ = Float::inf(precision);
    Float pinf = Float::inf(Sign::POSITIVE, precision);
    Float ninf = Float::inf(Sign::NEGATIVE, precision);
    Float zinf = Float::inf(Sign::ZERO, precision);
    Float nan = Float::nan(precision);

    this->ctx().inspect("eps", eps);
    ARIADNE_TESTING_EXPECT_GREATER(add(down, one, eps), one);
    ARIADNE_TESTING_EXPECT_EQUAL(add(down, one, div(up, eps, two_value)), one);

    ARIADNE_TESTING_PROVE(min > zero);
    ARIADNE_TESTING_PROVE(max < inf_);

    ARIADNE_TESTING_PROVE(add(down, inf_, min) == inf_);
    ARIADNE_TESTING_PROVE(add(up, max, min) == inf_);

    if constexpr (Same<PR, MultiplePrecision>) {
        // The MP exponent gap spans the entire signed 64-bit range.
        // Directed rounding must respond to the tiny operand's sign.
        ARIADNE_TESTING_PROVE(add(near, max, min) == max);
        ARIADNE_TESTING_PROVE(add(down, max, min) == max);
        ARIADNE_TESTING_PROVE(add(up, max, -min) == max);
        ARIADNE_TESTING_PROVE(add(down, max, -min) == next(down, max));
        ARIADNE_TESTING_PROVE(add(down, -max, -min) == -inf_);
        ARIADNE_TESTING_PROVE(add(up, -max, -min) == -max);
        ARIADNE_TESTING_PROVE(add(up, -max, min) == next(up, -max));
        // In-place addition retains the destination precision even when
        // the dominant source operand has fewer significant bits.
        const MultiplePrecision wider(precision.bits() * 2u);
        FloatMP wide_tiny = FloatMP::min(wider);
        const FloatMP wide_high(max, wider);
        // Rescaling FloatMP at INT64_MAX must not construct a gigantic Rational.
        ARIADNE_TESTING_PROVE(wide_high.precision() == wider);
        ARIADNE_TESTING_PROVE(wide_high == max);
        ARIADNE_TESTING_PROVE(FloatMP(wide_high, precision) == max);
        ARIADNE_TESTING_PROVE(FloatMP(-max, wider) == -wide_high);
        ARIADNE_TESTING_PROVE(iadd(up, wide_tiny, max) == next(up, wide_high));
    }

    ARIADNE_TESTING_PROVE(is_nan(zinf));
    ARIADNE_TESTING_EXPECT_EQUAL(pinf, inf_);
    ARIADNE_TESTING_EXPECT_EQUAL(ninf, -inf_);

    ARIADNE_TESTING_PROVE(is_nan(nan));
    ARIADNE_TESTING_PROVE(not(nan == nan));
    ARIADNE_TESTING_PROVE(not(nan == one));
    ARIADNE_TESTING_PROVE(not(one == nan));
    ARIADNE_TESTING_PROVE((nan != nan));
    ARIADNE_TESTING_PROVE((nan != one));
    ARIADNE_TESTING_PROVE((one != nan));
    ARIADNE_TESTING_PROVE(not(nan <= nan));
    ARIADNE_TESTING_PROVE(not(nan <= one));
    ARIADNE_TESTING_PROVE(not(one <= nan));
    ARIADNE_TESTING_PROVE(not(nan >= nan));
    ARIADNE_TESTING_PROVE(not(nan >= one));
    ARIADNE_TESTING_PROVE(not(one >= nan));
    ARIADNE_TESTING_PROVE(not(nan < nan));
    ARIADNE_TESTING_PROVE(not(nan < one));
    ARIADNE_TESTING_PROVE(not(one < nan));
    ARIADNE_TESTING_PROVE(not(nan > nan));
    ARIADNE_TESTING_PROVE(not(nan > one));
    ARIADNE_TESTING_PROVE(not(one > nan));

    ARIADNE_TESTING_EXPECT_EQUAL(Float(pinf_d, precision).get_d(), pinf_d.get_d());
    ARIADNE_TESTING_EXPECT_EQUAL(Float(ninf_d, precision).get_d(), ninf_d.get_d());
    ARIADNE_TESTING_PROVE(is_nan(Float(nan_d, precision)));

    ARIADNE_TESTING_EXPECT_EQUAL(Float(Dyadic::inf(Sign::POSITIVE), precision).get_d(), pinf_d.get_d());
    ARIADNE_TESTING_EXPECT_EQUAL(Float(Dyadic::inf(Sign::NEGATIVE), precision).get_d(), ninf_d.get_d());
    ARIADNE_TESTING_PROVE(is_nan(Float(Dyadic::inf(Sign::ZERO), precision)));

    ARIADNE_TESTING_EXPECT_EQUAL(Float(Dyadic::inf(Sign::POSITIVE), upward, precision).get_d(), pinf_d.get_d());
    ARIADNE_TESTING_EXPECT_EQUAL(Float(Dyadic::inf(Sign::NEGATIVE), upward, precision).get_d(), ninf_d.get_d());
    ARIADNE_TESTING_PROVE(is_nan(Float(Dyadic::inf(Sign::ZERO), upward, precision)));

    ARIADNE_TESTING_EXPECT_EQUAL(Float(Rational::inf(Sign::POSITIVE), downward, precision).get_d(), pinf_d.get_d());
    ARIADNE_TESTING_EXPECT_EQUAL(Float(Rational::inf(Sign::NEGATIVE), downward, precision).get_d(), ninf_d.get_d());
    ARIADNE_TESTING_PROVE(is_nan(Float(Rational::inf(Sign::ZERO), downward, precision)));
}

template<class PR>
Void TestFloatRounding<PR>::test_conversion_from_to() {
    // Convert from dyadic
    Float f1(Dyadic(5, 2u), precision);
    ARIADNE_TESTING_EXPECT_EQUAL(f1, 1.25_x);

    // Convert from self
    Float f2(f1, downward, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(f1, f2);
    Float f3(f1, upward, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(f1, f3);

    // Convert from integers
    Int n;
    n = std::numeric_limits<Int>::min();
    ARIADNE_TESTING_PROVE(Float(n, precision) == n);
    n = std::numeric_limits<Int>::max();
    ARIADNE_TESTING_PROVE(Float(n, precision) == n);
    Nat nn = std::numeric_limits<Nat>::max();
    ARIADNE_TESTING_PROVE(Float(nn, precision) == nn);

    // Convert to a rational
    ARIADNE_TESTING_EXPECT_EQUAL(Rational(Float(1.0_x, precision)), Rational(1));
    ARIADNE_TESTING_EXPECT_EQUAL(Rational(Float(2.25_x, precision)), Rational(9, 4));

    // Convert from a rational
    Int num = 1;
    Int den = 3;
    Rational q(1, 3);
    ARIADNE_TESTING_EXPECT_LESS(Rational(Float(q, downward, precision)), q);
    ARIADNE_TESTING_EXPECT_GREATER(Rational(Float(Rational(num, den), upward, precision)), q);
    ARIADNE_TESTING_EXPECT_LESS(Float(Rational(num, den), downward, precision), Float(Rational(num, den), upward, precision));

    // D9: exact public short-rational conversion, independent of fenv.
    if constexpr (Same<PR, DoublePrecision>) {
        const auto saved = FloatDP::get_rounding_mode();
        const std::array<std::pair<std::uint64_t, std::uint64_t>, 12> fractions = {
            {{1u, 3u}, {2u, 5u}, {1u, 1u}, {3u, 2u}, {7u, 13u}, {UINT64_MAX, UINT64_MAX - 2u}, {UINT64_MAX, 1u}, {1u, UINT64_MAX}, {UINT64_MAX, 3u}, {(std::uint64_t{1} << 53u) + 13u, (std::uint64_t{1} << 54u) + 17u}, {((std::uint64_t{1} << 53u) + 75u), ((std::uint64_t{1} << 54u) + 109u)}, {1u, std::uint64_t{1} << 63u}}
        };
        for (auto ambient: {FloatDP::ROUND_TO_NEAREST,
                            FloatDP::ROUND_DOWNWARD,
                            FloatDP::ROUND_UPWARD,
                            FloatDP::ROUND_TOWARD_ZERO}) {
            FloatDP::set_rounding_mode(ambient);
            for (auto [numerator_word, denominator_word]: fractions) {
                for (bool negative: {false, true}) {
                    const Rational exact(
                        negative ? -Integer(numerator_word) : Integer(numerator_word),
                        Integer(denominator_word));
                    for (auto requested: {FloatDP::ROUND_TO_NEAREST,
                                          FloatDP::ROUND_DOWNWARD,
                                          FloatDP::ROUND_UPWARD,
                                          FloatDP::ROUND_TOWARD_ZERO}) {
                        const FloatDP converted(exact, requested, dp);
                        const Rational actual{ExactDouble(converted.get_d())};
                        const auto relation = cmp(actual, exact);
                        if (requested == FloatDP::ROUND_DOWNWARD) {
                            ARIADNE_TESTING_PROVE(relation != Comparison::GREATER);
                        } else if (requested == FloatDP::ROUND_UPWARD) {
                            ARIADNE_TESTING_PROVE(relation != Comparison::LESS);
                        } else if (numerator_word != denominator_word) {
                            // Historical nearest mode truncates toward zero.
                            ARIADNE_TESTING_PROVE(negative
                                                      ? relation != Comparison::LESS
                                                      : relation != Comparison::GREATER);
                        }
                        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), ambient);
                    }
                }
            }
        }
        FloatDP::set_rounding_mode(saved);
    }

    // Convert from a negative rational
    num = -2;
    den = 5;
    ARIADNE_TESTING_EXPECT_LESS(Rational(Float(q, downward, precision)), q);
    ARIADNE_TESTING_EXPECT_GREATER(Rational(Float(q, upward, precision)), q);
    ARIADNE_TESTING_EXPECT_LESS(Float(q, downward, precision), Float(q, upward, precision));

    // Convert into a dyadic
    Dyadic d1(f1);
    ARIADNE_TESTING_EXPECT_EQUAL(d1, f1);
    ARIADNE_TESTING_EXPECT_EQUAL(Dyadic(Float::inf(Sign::POSITIVE, precision)), Dyadic(std::numeric_limits<double>::infinity()));
    ARIADNE_TESTING_EXPECT_EQUAL(Dyadic(Float::inf(Sign::NEGATIVE, precision)), Dyadic(-std::numeric_limits<double>::infinity()));
    ARIADNE_TESTING_PROVE(is_nan(Dyadic(Float::inf(Sign::ZERO, precision))));
}

template<>
Void TestFloatRounding<DoublePrecision>::test_conversion_between() {
    // Keep cross-precision conversion coverage with the native backend.
    // A 100-bit directed 1/3 lies strictly between the corresponding
    // 53-bit rounded values and the exact rational 1/3.
    const MultiplePrecision source_precision(100_bits);
    const Rational exact(1, 3);
    const FloatMP xap1(exact, downward, source_precision);
    const FloatDP xdp1(xap1, downward, DoublePrecision());
    ARIADNE_TESTING_EXPECT_LESS(Rational(xdp1), Rational(xap1));
    const FloatMP xap2(exact, upward, source_precision);
    const FloatDP xdp2(xap2, upward, DoublePrecision());
    ARIADNE_TESTING_EXPECT_GREATER(Rational(xdp2), Rational(xap2));
    ARIADNE_TESTING_EXPECT_GREATER(xdp2, xdp1);
}

template<class PR>
Void TestFloatRounding<PR>::test_conversion_between() {
    // The DoublePrecision-specific FloatMP-to-FloatDP conversion test
    // is specialized above; this case checks FloatDP-to-FloatMP.
    const FloatDP source(Rational(1, 3), upward, DoublePrecision());
    const Float converted(source, PR(100_bits));
    ARIADNE_TESTING_EXPECT_EQUAL(converted, source);

    const FloatDP exact_source(1.25_x, dp);
    const Float exact_converted(exact_source, PR(100_bits));
    ARIADNE_TESTING_EXPECT_EQUAL(exact_converted, exact_source);
}

template<class PR>
Void TestFloatRounding<PR>::test_precision_regressions() {
    // Exercise the native non-dyadic ratio path through the public FloatMP
    // API; the expected 1/3 mantissas follow exactly from integer division
    // of 2^(p+1) by three, independently of FloatMP.
    if constexpr (Same<PR, MultiplePrecision>) {
        // M150: independent exact-Rational checks exercise short
        // quotient/remainder rounding on scalar boundaries and signs.
        // These also cover p=64 and cases crossing a power of two.
        const std::array<std::pair<std::uint64_t, std::uint64_t>, 11u> ratios = {
            {{1u, 3u}, {2u, 5u}, {3u, 7u}, {7u, 13u}, {std::uint64_t{1} << 53u, 3u}, {(std::uint64_t{1} << 53u) + 13u, (std::uint64_t{1} << 54u) + 17u}, {std::uint64_t{1} << 63u, 3u}, {std::uint64_t{1} << 63u, (std::uint64_t{1} << 63u) - 1u}, {UINT64_MAX, UINT64_MAX - 2u}, {UINT64_MAX, 3u}, {1u, UINT64_MAX}}
        };
        for (unsigned target_bits: {2u, 7u, 31u, 53u, 63u, 64u}) {
            const MultiplePrecision target_precision(
                static_cast<std::size_t>(target_bits));
            for (auto [numerator_word, denominator_word]: ratios) {
                for (bool negative_input: {false, true}) {
                    const Rational exact(
                        negative_input ? -Integer(numerator_word)
                                       : Integer(numerator_word),
                        Integer(denominator_word));
                    const FloatMP lower_result(
                        exact, FloatMP::ROUND_DOWNWARD, target_precision);
                    const FloatMP upper_result(
                        exact, FloatMP::ROUND_UPWARD, target_precision);
                    const FloatMP nearest_result(
                        exact, FloatMP::ROUND_TO_NEAREST, target_precision);
                    const FloatMP zero_result(
                        exact, FloatMP::ROUND_TOWARD_ZERO, target_precision);
                    const Rational lower_exact = static_cast<Rational>(lower_result);
                    const Rational upper_exact = static_cast<Rational>(upper_result);
                    ARIADNE_TESTING_EXPECT_LESS_EQUAL(lower_exact, exact);
                    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(upper_exact, exact);
                    ARIADNE_TESTING_PROVE(lower_result == upper_result ||
                                          upper_result == next(RoundUpward{}, lower_result));
                    ARIADNE_TESTING_EXPECT_EQUAL(zero_result, negative_input ? upper_result : lower_result);
                    const Rational midpoint = (lower_exact + upper_exact) / Rational(2);
                    if (exact < midpoint) {
                        ARIADNE_TESTING_EXPECT_EQUAL(nearest_result, lower_result);
                    } else if (exact > midpoint) {
                        ARIADNE_TESTING_EXPECT_EQUAL(nearest_result, upper_result);
                    }
                }
            }
        }
        FloatMPPhaseTiming timing_native_ratio("native_ratio", precision.bits());
        for (Bits bits: {2_bits, 7_bits, 31_bits, 32_bits, 33_bits, 53_bits,
                         64_bits, 65_bits, 127_bits, 128_bits, 129_bits,
                         255_bits, 256_bits, 257_bits, 1023_bits, 1024_bits,
                         1100_bits, 1536_bits}) {
            const MultiplePrecision p(bits);
            const Integer scale = pow(Integer(2), Nat(p.bits() + 1u));
            const Integer floor_mantissa = quot(scale, Integer(3));
            const Integer rem_mantissa = scale - 3 * floor_mantissa;
            const bool nearest_increment = rem_mantissa * 2 > 3;
            for (bool negative_input: {false, true}) {
                const Rational input = negative_input ? Rational(-1, 3)
                                                      : Rational(1, 3);
                const auto check = [&](FloatMP::RoundingModeType ap_mode,
                                       bool increment) {
                    const Integer magnitude = floor_mantissa +
                                              Integer(increment ? 1 : 0);
                    const Rational expected(negative_input ? -magnitude : magnitude,
                                            scale);
                    const FloatMP native(input, ap_mode, p);
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(native), expected);
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(native), floatmp_golden(p.bits(), ap_mode, input));
                };
                check(FloatMP::ROUND_TO_NEAREST,
                      nearest_increment);
                check(FloatMP::ROUND_DOWNWARD,
                      negative_input);
                check(FloatMP::ROUND_UPWARD,
                      !negative_input);
                check(FloatMP::ROUND_TOWARD_ZERO,
                      false);
            }

            // This non-dyadic pair forces multiprecision quotient/remainder.
            const Rational large_ratio(
                pow(Integer(2), Nat(1800u)) + Integer(7),
                pow(Integer(2), Nat(1500u)) + Integer(11));
            const auto verify = [&](auto ap_mode) {
                const FloatMP native(large_ratio, ap_mode, p);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(native), floatmp_golden(p.bits(), ap_mode, large_ratio));
            };
            verify(FloatMP::ROUND_TO_NEAREST);
            verify(FloatMP::ROUND_DOWNWARD);
            verify(FloatMP::ROUND_UPWARD);
            verify(FloatMP::ROUND_TOWARD_ZERO);
        }
    }
    if constexpr (Same<PR, MultiplePrecision>) {
        // Exact halfway cases at p=2 (ties to even) and the signed
        // directed-rounding counterparts. All literals are independent
        // of both floating-point backends.
        const MultiplePrecision p(2_bits);
        for (const Rational& input: {Rational(5, 4), Rational(7, 4),
                                     Rational(-5, 4), Rational(-7, 4)}) {
            const Rational nearest_expected =
                input == Rational(5, 4) ? Rational(1) : input == Rational(7, 4) ? Rational(2)
                                                    : input == Rational(-5, 4)  ? Rational(-1)
                                                                                : Rational(-2);
            const auto check = [&](FloatMP::RoundingModeType ap_mode,
                                   const Rational& exact) {
                const FloatMP candidate(input, ap_mode, p);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(candidate), exact);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(candidate), floatmp_golden(p.bits(), ap_mode, input));
            };
            check(FloatMP::ROUND_TO_NEAREST,
                  nearest_expected);
            const Rational lower = input == Rational(5, 4) ? Rational(1) : input == Rational(7, 4) ? Rational(3, 2)
                                                                     : input == Rational(-5, 4)    ? Rational(-3, 2)
                                                                                                   : Rational(-2);
            const Rational upper = input == Rational(5, 4) ? Rational(3, 2) : input == Rational(7, 4) ? Rational(2)
                                                                        : input == Rational(-5, 4)    ? Rational(-1)
                                                                                                      : Rational(-3, 2);
            check(FloatMP::ROUND_DOWNWARD, lower);
            check(FloatMP::ROUND_UPWARD, upper);
            check(FloatMP::ROUND_TOWARD_ZERO,
                  input < 0 ? upper : lower);
        }
    }
    if constexpr (Same<PR, MultiplePrecision>) {
        // Broad, exact non-dyadic quotients across the limb boundaries.
        // Stored exact integer-rounding references replace backend cross-checks;
        // independently expected 1/3 and halfway cases remain unchanged.
        for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits, 1536_bits}) {
            const MultiplePrecision p(bits);
            const Integer power = pow(Integer(2), Nat(p.bits()));
            for (Int offset: {Int(1), Int(7), Int(19), Int(257)}) {
                const Rational positive_ratio(
                    power + Integer(offset),
                    2 * power - Integer(offset + 2));
                for (bool negative_input: {false, true}) {
                    const Rational exact_input = negative_input
                                                   ? -positive_ratio
                                                   : positive_ratio;
                    const auto verify = [&](auto ap_mode) {
                        const FloatMP candidate(exact_input, ap_mode, p);
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(candidate), floatmp_golden(p.bits(), ap_mode, exact_input));
                    };
                    verify(FloatMP::ROUND_TO_NEAREST);
                    verify(FloatMP::ROUND_DOWNWARD);
                    verify(FloatMP::ROUND_UPWARD);
                    verify(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }
    }
    if constexpr (Same<PR, MultiplePrecision>) {
        // Sparse multi-limb denominators remain sparse after Knuth
        // normalization; verify exact rounding for each sign and mode.
        for (Bits bits: {128_bits, 256_bits, 1024_bits, 1536_bits}) {
            const MultiplePrecision p(bits);
            const Integer power = pow(Integer(2), Nat(p.bits()));
            for (Int offset: {Int(1), Int(17), Int(257)}) {
                const Rational positive_ratio(
                    power + Integer(offset), 2 * power + Integer(offset + 2));
                for (bool negative_input: {false, true}) {
                    const Rational input = negative_input
                                             ? -positive_ratio
                                             : positive_ratio;
                    const auto verify = [&](auto ap_mode) {
                        const FloatMP candidate(input, ap_mode, p);
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(candidate), floatmp_golden(p.bits(), ap_mode, input));
                    };
                    verify(FloatMP::ROUND_TO_NEAREST);
                    verify(FloatMP::ROUND_DOWNWARD);
                    verify(FloatMP::ROUND_UPWARD);
                    verify(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }
    }
    if constexpr (Same<PR, MultiplePrecision>) {
        // Fused multiply/subtract carry can include a borrow from the
        // previous word. Stress runs of zero and all-one low limbs,
        // quotient-correction boundaries, signs and all rounding modes.
        // Stored exact integer-rounding references replace backend cross-checks;
        // exact 1/3 and halfway tests above remain in place.
        for (Bits bits: {65_bits, 128_bits, 129_bits, 255_bits, 256_bits,
                         257_bits, 511_bits, 512_bits, 1023_bits, 1024_bits,
                         1025_bits, 1536_bits}) {
            const MultiplePrecision p(bits);
            const Integer power = pow(Integer(2), Nat(p.bits()));
            for (Int offset: {Int(1), Int(3), Int(257)}) {
                const Integer x = power - Integer(offset);
                const Integer y = power + Integer(offset + 2);
                for (bool reverse: {false, true}) {
                    const Rational positive_ratio = reverse
                                                      ? Rational(y, x)
                                                      : Rational(x, y);
                    for (bool negative_input: {false, true}) {
                        const Rational input = negative_input
                                                 ? -positive_ratio
                                                 : positive_ratio;
                        const auto verify = [&](auto ap_mode) {
                            const FloatMP candidate(input, ap_mode, p);
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(candidate), floatmp_golden(p.bits(), ap_mode, input));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }
    }
    if constexpr (Same<PR, DoublePrecision>) {
        // F4: verify directed binary64 square roots against exact
        // rational squares, not against the old iterative implementation.
        // Include subnormals, exponent extremes, exact squares and
        // values surrounding normal binade boundaries.
        const DoublePrecision sqrt_precision;
        const double values[] = {
            2.0, 3.0, 4.0, 9.0, 0.5, 1.25,
            std::nextafter(1.0, 0.0),
            std::nextafter(1.0, std::numeric_limits<double>::infinity()),
            std::nextafter(4.0, 0.0),
            std::nextafter(4.0, std::numeric_limits<double>::infinity()),
            std::numeric_limits<double>::denorm_min(),
            std::numeric_limits<double>::min(),
            std::nextafter(std::numeric_limits<double>::min(), 0.0),
            std::numeric_limits<double>::max()};
        for (double exact_input: values) {
            const FloatDP value(ExactDouble(exact_input), sqrt_precision);
            const Rational x{ExactDouble(exact_input)};
            const auto prior = FloatDP::get_rounding_mode();
            const FloatDP lower = sqrt(FloatDP::ROUND_DOWNWARD, value);
            const FloatDP upper = sqrt(FloatDP::ROUND_UPWARD, value);
            const FloatDP nearest = sqrt(FloatDP::ROUND_TO_NEAREST, value);
            const FloatDP toward_zero_result = sqrt(FloatDP::ROUND_TOWARD_ZERO, value);
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), prior);
            const Rational lo(ExactDouble(lower.get_d()));
            const Rational hi(ExactDouble(upper.get_d()));
            ARIADNE_TESTING_EXPECT_LESS_EQUAL(lo * lo, x);
            ARIADNE_TESTING_EXPECT_GREATER_EQUAL(hi * hi, x);
            ARIADNE_TESTING_PROVE(upper.get_d() == lower.get_d() ||
                                  std::nextafter(lower.get_d(),
                                                 std::numeric_limits<double>::infinity()) == upper.get_d());
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(toward_zero_result.get_d()), std::bit_cast<std::uint64_t>(lower.get_d()));
            const Rational midpoint = (lo + hi) / Rational(2);
            const Rational midpoint_square = midpoint * midpoint;
            const bool choose_upper = midpoint_square < x ||
                                      (midpoint_square == x &&
                                       (std::bit_cast<std::uint64_t>(lower.get_d()) & 1u) != 0u);
            const double expected_nearest = choose_upper
                                              ? upper.get_d()
                                              : lower.get_d();
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(nearest.get_d()), std::bit_cast<std::uint64_t>(expected_nearest));
        }
        // IEEE-754 distinguishes positive and negative zero; preserve
        // the sign across all four explicit rounding modes.
        const FloatDP negative_zero(ExactDouble(-0.0), sqrt_precision);
        for (auto mode: {FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                         FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO}) {
            ARIADNE_TESTING_PROVE(std::signbit(sqrt(mode, negative_zero).get_d()));
        }
        ARIADNE_TESTING_PROVE(is_nan(sqrt(FloatDP::ROUND_TO_NEAREST,
                                          FloatDP::nan(sqrt_precision))));
        ARIADNE_TESTING_PROVE(is_inf(sqrt(FloatDP::ROUND_TO_NEAREST,
                                          FloatDP::inf(sqrt_precision))));
    }
    // Preserve exact-rounding regression coverage for FloatMP with the
    // public arithmetic API over all required precisions and modes.
    if constexpr (Same<PR, MultiplePrecision>) {
        using F = RawFloat<PR>;
        for (Bits bits: {2_bits, 7_bits, 24_bits, 53_bits, 54_bits, 63_bits, 64_bits,
                         113_bits, 256_bits, 1024_bits}) {
            const PR pr(bits);
            for (auto mode: {F::ROUND_TO_NEAREST, F::ROUND_DOWNWARD,
                             F::ROUND_UPWARD, F::ROUND_TOWARD_ZERO}) {
                const F x(Rational(17, 13), mode, pr);
                const F y(Rational(-11, 19), mode, pr);
                const Rational a = static_cast<Rational>(x);
                const Rational b = static_cast<Rational>(y);
                const auto check = [&](const F& actual, const Rational& exact) {
                    ARIADNE_TESTING_EXPECT_EQUAL(actual, F(exact, mode, pr));
                };
                check(add(mode, x, y), a + b);
                check(sub(mode, x, y), a - b);
                check(mul(mode, x, y), a * b);
                check(div(mode, x, y), a / b);
                check(fma(mode, x, y, x), a * b + a);
                if (pr.bits() >= 53u && pr.bits() <= 64u) {
                    // D147: exercise both signs, exact cancellation,
                    // and the direct 2-limb-product + 1-limb-addend path.
                    const F one(1, pr), negative_one(-1, pr);
                    const F tiny = shft(one, -static_cast<Int>(pr.bits()));
                    check(fma(mode, x, x, x), a * a + a);
                    check(fma(mode, x, x, negative_one), a * a - Rational(1));
                    check(fma(mode, one, one, negative_one), Rational(0));
                    check(fma(mode, negative_one, one, one), Rational(0));
                    check(fma(mode, x, y, tiny),
                          a * b + static_cast<Rational>(tiny));
                    // Unaligned large gaps deliberately stay on the
                    // original generic path.
                    const F distant = shft(one, Int(128));
                    check(fma(mode, one, one, distant),
                          Rational(1) + static_cast<Rational>(distant));
                    if (mode == F::ROUND_DOWNWARD) {
                        ARIADNE_TESTING_PROVE(fma(mode, one, one, negative_one).negative());
                        ARIADNE_TESTING_PROVE(fma(mode, negative_one, one, one).negative());
                    }
                }
                check(pow(mode, x, Nat(7u)), a * a * a * a * a * a * a);

                ARIADNE_TESTING_EXPECT_EQUAL(sqrt(mode, F(4, pr)), F(2, pr));
                if (bits >= 4_bits) {
                    ARIADNE_TESTING_EXPECT_EQUAL(sqrt(mode, F(9, pr)), F(3, pr));
                } else {
                    // At two bits, 9 rounds to 8 except in upward mode,
                    // where it rounds to 12, before sqrt is evaluated.
                    const F rounded_nine(Rational(9), mode, pr);
                    const bool round_upward = mode == F::ROUND_UPWARD;
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(rounded_nine), Rational(round_upward ? 12 : 8));
                    const Int expected = round_upward ? 4 : (mode == F::ROUND_TO_NEAREST ? 3 : 2);
                    ARIADNE_TESTING_EXPECT_EQUAL(sqrt(mode, rounded_nine), F(expected, pr));
                }

                const F two_value(2, pr);
                const Rational root_lower = static_cast<Rational>(
                    sqrt(F::ROUND_DOWNWARD, two_value));
                const Rational root_upper = static_cast<Rational>(
                    sqrt(F::ROUND_UPWARD, two_value));
                ARIADNE_TESTING_EXPECT_LESS_EQUAL(root_lower * root_lower, Rational(2));
                ARIADNE_TESTING_EXPECT_GREATER_EQUAL(root_upper * root_upper, Rational(2));
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Fixed exact dyadic literals, independently generated from
            // rigorous rational enclosures, independently of FloatMP
            // conversion or FloatMP arithmetic.
            // For each row the nearest-even mantissa M has exponent e;
            // down/up use M plus their separately certified integer delta.
            struct CertifiedLiteral {
                const char* operation;
                unsigned bits;
                Int exponent;
                const char* nearest_mantissa;
                Int down_offset;
                Int up_offset;
            };
            static const CertifiedLiteral expected[] = {
                {   "sqrt2",  128u,  -127,
                 "240615969168004511545033772477625056927",  0, 1                                                                                                                                                                                                                                                                              },
                {   "sqrt2",  256u,  -255,
                 "81877371507464127617551201542979628307507432471243237061821853600756754782485",  0, 1                                                                                                                                                                                                                                        },
                {   "sqrt2", 1024u, -1023,
                 "127116100615364628366052028422228385109549339363277773668712774121205113882836385245579298214279956427891394679477132134293915806934836260631367995992135823438869876926245592272026536661973063905698010856540683205419763801114347235341470756348731874877833367845541044116835881896947807071342075615375081392715", -1, 0},
                {"exp_half",  128u,  -127,
                 "280515388193368458015406427511040113881", -1, 0                                                                                                                                                                                                                                                                              },
                {"exp_half",  256u,  -255,
                 "95454440252185294983886966005124823429889078541787437355320193447306720442726",  0, 1                                                                                                                                                                                                                                        },
                {"exp_half", 1024u, -1023,
                 "148194745481954716082317888363455823456070480866279839338113084411204029676709818203132581631311711177728819167258549487238671063611984378104029593810429844208825070153844097581609333789019814401213030206345714196895102345447040710261659875317126576627766610707108418090765348768199197232529394147236509021090", -1, 0},
                {    "log2",  128u,  -128,
                 "235865763225513294137944142764154484399",  0, 1                                                                                                                                                                                                                                                                              },
                {    "log2",  256u,  -256,
                 "80260960185991308862233904206310070533990667611589946606122867505419956976172", -1, 0                                                                                                                                                                                                                                        },
                {    "log2", 1024u, -1024,
                 "124606592794178379834942157015327973260725777549818548919889062160856542278503538017240508556319343545235776417566655832902220557522478644110217075261513836839396089380897954160502582582011535456352891435689181660887803024528449058262732172678320723819450786384318433514902743298912695256684345870847729194438",  0, 1},
                {      "pi",  128u,  -126,
                 "267257146016241686964920093290467695825",  0, 1                                                                                                                                                                                                                                                                              },
                {      "pi",  256u,  -254,
                 "90942894222941581070058735694432465663348344332098107489693037779484723616546",  0, 1                                                                                                                                                                                                                                        },
                {      "pi", 1024u, -1022,
                 "141190488647306426951497947939679424974931379369199690146440126562466409291619758234410430492087736172907390888290563508264155720409054555597508847013932624303633293809435642998784554044791800749147419391451534200559935013628202594044220234864921212360009141120460241474543779193546148756924903705307226952602",  0, 1},
                {"sin_half",   53u,   -54,                                                                                                                                                                                                                                                                            "8636562708039152", -1, 0},
                {"sin_half",  128u,  -129,                                                                                                                                                                                                                                                     "326280114077167906689097124699132648243",  0, 1},
                {"sin_half",  256u,  -257,
                 "111027369497412508784314791148902648293994217576031053546226341313477387335312", -1, 0                                                                                                                                                                                                                                       },
                {"sin_half", 1024u, -1025,
                 "172371999885288789128716840567144047953759349476369256334737458968483142997910650916441548737119101143602980846427532337793230109910643907421443819149435799871037387373869579663640966923121927526805195778868067048300347801194629542755640128151062422101982536195161049560508328652059747480969032691608841231624", -1, 0},
                {"cos_half",   53u,   -53,                                                                                                                                                                                                                                                                            "7904560997432656", -1, 0},
                {"cos_half",  128u,  -128,                                                                                                                                                                                                                                                     "298625871328596996571466326832836172165",  0, 1},
                {"cos_half",  256u,  -256,
                 "101617118319522600545601981648807607350213579319835970884288805016705398675944",  0, 1                                                                                                                                                                                                                                       },
                {"cos_half", 1024u, -1024,
                 "157762414678520649592707644765600265788274071390691627946472084316739856684105644928097150639079359415661197561565092641738842940635149605067256924545601776964818603475456673753501326513258696538222222055589487086313973209608156611433960402938690734994439009100183662423673858021971513755127657214343043463501",  0, 1}
            };
            for (const auto& row: expected) {
                const MultiplePrecision p{static_cast<std::size_t>(row.bits)};
                const Integer mantissa(String(row.nearest_mantissa));
                const Integer denominator = pow(Integer(2), Nat(-row.exponent));
                const auto exact = [&](Int delta) {
                    return Rational(mantissa + Integer(delta), denominator);
                };
                const FloatMP operand_half(Rational(1, 2), p);
                const FloatMP operand_two(2, p);
                const auto evaluate = [&](auto mode) -> FloatMP {
                    if (std::string(row.operation) == "sqrt2")
                        return sqrt(mode, operand_two);
                    if (std::string(row.operation) == "exp_half")
                        return exp(mode, operand_half);
                    if (std::string(row.operation) == "log2")
                        return log(mode, operand_two);
                    if (std::string(row.operation) == "sin_half")
                        return sin(mode, operand_half);
                    if (std::string(row.operation) == "cos_half")
                        return cos(mode, operand_half);
                    return FloatMP::pi(mode, p);
                };
                const FloatMP nearest = evaluate(FloatMP::ROUND_TO_NEAREST);
                const FloatMP lower = evaluate(FloatMP::ROUND_DOWNWARD);
                const FloatMP upper = evaluate(FloatMP::ROUND_UPWARD);
                const FloatMP zero = evaluate(FloatMP::ROUND_TOWARD_ZERO);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(nearest), exact(0));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(lower), exact(row.down_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(upper), exact(row.up_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(zero), exact(row.down_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(nearest.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(lower.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(upper.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(zero.precision().bits(), row.bits);
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Independent exact dyadic oracle values around +/-1/2:
            // both rational Taylor enclosure endpoints were rounded
            // offline to the SAME target literal for every mode.
            // This is an independent golden oracle, not a FloatMP-derived
            // expectation. Check both signs and both sides of 1/2.
            struct NearHalfTrigLiteral {
                const char* function;
                unsigned bits;
                unsigned offset_bits;
                Int offset_sign;
                bool negative_input;
                Int exponent;
                const char* nearest_mantissa;
                Int down_offset;
                Int up_offset;
                Int zero_offset;
            };
            static const NearHalfTrigLiteral expected[] = {
                {"sin",   53u,   50u, -1, false,   -54,                                                                                                                                                                                                                                                                                                       "8636562708039138", -1, 0, -1},
                {"cos",   53u,   50u, -1, false,   -53,                                                                                                                                                                                                                                                                                                       "7904560997432659",  0, 1,  0},
                {"sin",   53u,   50u, -1,  true,   -54,                                                                                                                                                                                                                                                                                                      "-8636562708039138",  0, 1,  1},
                {"cos",   53u,   50u, -1,  true,   -53,                                                                                                                                                                                                                                                                                                       "7904560997432659",  0, 1,  0},
                {"sin",   53u,   50u,  1, false,   -54,                                                                                                                                                                                                                                                                                                       "8636562708039166", -1, 0, -1},
                {"cos",   53u,   50u,  1, false,   -53,                                                                                                                                                                                                                                                                                                       "7904560997432652", -1, 0, -1},
                {"sin",   53u,   50u,  1,  true,   -54,                                                                                                                                                                                                                                                                                                      "-8636562708039166",  0, 1,  1},
                {"cos",   53u,   50u,  1,  true,   -53,                                                                                                                                                                                                                                                                                                       "7904560997432652", -1, 0, -1},
                {"sin",  128u,  125u, -1, false,  -129,                                                                                                                                                                                                                                                                                "326280114077167906689097124699132648229",  0, 1,  0},
                {"cos",  128u,  125u, -1, false,  -128,                                                                                                                                                                                                                                                                                "298625871328596996571466326832836172169",  0, 1,  0},
                {"sin",  128u,  125u, -1,  true,  -129,                                                                                                                                                                                                                                                                               "-326280114077167906689097124699132648229", -1, 0,  0},
                {"cos",  128u,  125u, -1,  true,  -128,                                                                                                                                                                                                                                                                                "298625871328596996571466326832836172169",  0, 1,  0},
                {"sin",  128u,  125u,  1, false,  -129,                                                                                                                                                                                                                                                                                "326280114077167906689097124699132648257",  0, 1,  0},
                {"cos",  128u,  125u,  1, false,  -128,                                                                                                                                                                                                                                                                                "298625871328596996571466326832836172162", -1, 0, -1},
                {"sin",  128u,  125u,  1,  true,  -129,                                                                                                                                                                                                                                                                               "-326280114077167906689097124699132648257", -1, 0,  0},
                {"cos",  128u,  125u,  1,  true,  -128,                                                                                                                                                                                                                                                                                "298625871328596996571466326832836172162", -1, 0, -1},
                {"sin",  256u,  253u, -1, false,  -257,                                                                                                                                                                                                                                         "111027369497412508784314791148902648293994217576031053546226341313477387335298", -1, 0, -1},
                {"cos",  256u,  253u, -1, false,  -256,                                                                                                                                                                                                                                         "101617118319522600545601981648807607350213579319835970884288805016705398675948", -1, 0, -1},
                {"sin",  256u,  253u, -1,  true,  -257,                                                                                                                                                                                                                                        "-111027369497412508784314791148902648293994217576031053546226341313477387335298",  0, 1,  1},
                {"cos",  256u,  253u, -1,  true,  -256,                                                                                                                                                                                                                                         "101617118319522600545601981648807607350213579319835970884288805016705398675948", -1, 0, -1},
                {"sin",  256u,  253u,  1, false,  -257,                                                                                                                                                                                                                                         "111027369497412508784314791148902648293994217576031053546226341313477387335326", -1, 0, -1},
                {"cos",  256u,  253u,  1, false,  -256,                                                                                                                                                                                                                                         "101617118319522600545601981648807607350213579319835970884288805016705398675940",  0, 1,  0},
                {"sin",  256u,  253u,  1,  true,  -257,                                                                                                                                                                                                                                        "-111027369497412508784314791148902648293994217576031053546226341313477387335326",  0, 1,  1},
                {"cos",  256u,  253u,  1,  true,  -256,                                                                                                                                                                                                                                         "101617118319522600545601981648807607350213579319835970884288805016705398675940",  0, 1,  0},
                {"sin", 1024u, 1021u, -1, false, -1025,  "172371999885288789128716840567144047953759349476369256334737458968483142997910650916441548737119101143602980846427532337793230109910643907421443819149435799871037387373869579663640966923121927526805195778868067048300347801194629542755640128151062422101982536195161049560508328652059747480969032691608841231610", -1, 0, -1},
                {"cos", 1024u, 1021u, -1, false, -1024,  "157762414678520649592707644765600265788274071390691627946472084316739856684105644928097150639079359415661197561565092641738842940635149605067256924545601776964818603475456673753501326513258696538222222055589487086313973209608156611433960402938690734994439009100183662423673858021971513755127657214343043463505",  0, 1,  0},
                {"sin", 1024u, 1021u, -1,  true, -1025, "-172371999885288789128716840567144047953759349476369256334737458968483142997910650916441548737119101143602980846427532337793230109910643907421443819149435799871037387373869579663640966923121927526805195778868067048300347801194629542755640128151062422101982536195161049560508328652059747480969032691608841231610",  0, 1,  1},
                {"cos", 1024u, 1021u, -1,  true, -1024,  "157762414678520649592707644765600265788274071390691627946472084316739856684105644928097150639079359415661197561565092641738842940635149605067256924545601776964818603475456673753501326513258696538222222055589487086313973209608156611433960402938690734994439009100183662423673858021971513755127657214343043463505",  0, 1,  0},
                {"sin", 1024u, 1021u,  1, false, -1025,  "172371999885288789128716840567144047953759349476369256334737458968483142997910650916441548737119101143602980846427532337793230109910643907421443819149435799871037387373869579663640966923121927526805195778868067048300347801194629542755640128151062422101982536195161049560508328652059747480969032691608841231638", -1, 0, -1},
                {"cos", 1024u, 1021u,  1, false, -1024,  "157762414678520649592707644765600265788274071390691627946472084316739856684105644928097150639079359415661197561565092641738842940635149605067256924545601776964818603475456673753501326513258696538222222055589487086313973209608156611433960402938690734994439009100183662423673858021971513755127657214343043463497",  0, 1,  0},
                {"sin", 1024u, 1021u,  1,  true, -1025, "-172371999885288789128716840567144047953759349476369256334737458968483142997910650916441548737119101143602980846427532337793230109910643907421443819149435799871037387373869579663640966923121927526805195778868067048300347801194629542755640128151062422101982536195161049560508328652059747480969032691608841231638",  0, 1,  1},
                {"cos", 1024u, 1021u,  1,  true, -1024,  "157762414678520649592707644765600265788274071390691627946472084316739856684105644928097150639079359415661197561565092641738842940635149605067256924545601776964818603475456673753501326513258696538222222055589487086313973209608156611433960402938690734994439009100183662423673858021971513755127657214343043463497",  0, 1,  0}
            };
            for (const auto& row: expected) {
                const MultiplePrecision p{static_cast<std::size_t>(row.bits)};
                const Rational delta(Integer(1),
                                     pow(Integer(2), Nat(row.offset_bits)));
                const Rational positive = Rational(1, 2) +
                                          (row.offset_sign < 0 ? -delta : delta);
                const Rational exact_input =
                    row.negative_input ? -positive : positive;
                const FloatMP argument(exact_input, FloatMP::ROUND_TO_NEAREST, p);
                // All selected dyadic arguments are p-bit representable:
                // the checked function must not see a different input.
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(argument), exact_input);
                const Integer mantissa(String(row.nearest_mantissa));
                const Integer denominator =
                    pow(Integer(2), Nat(-row.exponent));
                const auto exact = [&](Int offset) {
                    return Rational(mantissa + Integer(offset), denominator);
                };
                const auto evaluate = [&](auto mode) {
                    return std::string(row.function) == "sin"
                             ? sin(mode, argument)
                             : cos(mode, argument);
                };
                const FloatMP nearest = evaluate(FloatMP::ROUND_TO_NEAREST);
                const FloatMP lower = evaluate(FloatMP::ROUND_DOWNWARD);
                const FloatMP upper = evaluate(FloatMP::ROUND_UPWARD);
                const FloatMP zero = evaluate(FloatMP::ROUND_TOWARD_ZERO);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(nearest), exact(0));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(lower), exact(row.down_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(upper), exact(row.up_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(zero), exact(row.zero_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(nearest.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(lower.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(upper.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(zero.precision().bits(), row.bits);
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Independent mathematically certified exact dyadic literals
            // of atan(+-1/2 +- 2^-(p-3)). No FloatMP is used
            // to derive the expected mantissas or directed offsets.
            struct AtanExpected {
                unsigned bits, offset_bits;
                Int offset_sign;
                bool negative_input;
                Int exponent;
                const char* nearest_mantissa;
                Int down_offset, up_offset, zero_offset;
            };
            static const AtanExpected expected[] = {
                {  53u,   50u, -1, false,   -54,                                                                                                                                                                                                                                                                                                       "8352332796508995", -1, 0, -1},
                {  53u,   50u, -1,  true,   -54,                                                                                                                                                                                                                                                                                                      "-8352332796508995",  0, 1,  1},
                {  53u,   50u,  1, false,   -54,                                                                                                                                                                                                                                                                                                       "8352332796509020",  0, 1,  0},
                {  53u,   50u,  1,  true,   -54,                                                                                                                                                                                                                                                                                                      "-8352332796509020", -1, 0,  0},
                { 128u,  125u, -1, false,  -129,                                                                                                                                                                                                                                                                                "315542211616056235508655905213297364215", -1, 0, -1},
                { 128u,  125u, -1,  true,  -129,                                                                                                                                                                                                                                                                               "-315542211616056235508655905213297364215",  0, 1,  1},
                { 128u,  125u,  1, false,  -129,                                                                                                                                                                                                                                                                                "315542211616056235508655905213297364240",  0, 1,  0},
                { 128u,  125u,  1,  true,  -129,                                                                                                                                                                                                                                                                               "-315542211616056235508655905213297364240", -1, 0,  0},
                { 256u,  253u, -1, false,  -257,                                                                                                                                                                                                                                         "107373450632179258931464468992502143670939545571605869416383036103061999339261",  0, 1,  0},
                { 256u,  253u, -1,  true,  -257,                                                                                                                                                                                                                                        "-107373450632179258931464468992502143670939545571605869416383036103061999339261", -1, 0,  0},
                { 256u,  253u,  1, false,  -257,                                                                                                                                                                                                                                         "107373450632179258931464468992502143670939545571605869416383036103061999339287", -1, 0, -1},
                { 256u,  253u,  1,  true,  -257,                                                                                                                                                                                                                                        "-107373450632179258931464468992502143670939545571605869416383036103061999339287",  0, 1,  1},
                {1024u, 1021u, -1, false, -1025,  "166699224739215292881125319598038346462953795978162326636292450871431032119258242184401154484764005946607347345377978929188361233397565402058863543332761952867976377120522096751547155783154721876987164034590575540231000736940058769795865598096281237086736548576233083171219137660006199486594544307781066487450",  0, 1,  0},
                {1024u, 1021u, -1,  true, -1025, "-166699224739215292881125319598038346462953795978162326636292450871431032119258242184401154484764005946607347345377978929188361233397565402058863543332761952867976377120522096751547155783154721876987164034590575540231000736940058769795865598096281237086736548576233083171219137660006199486594544307781066487450", -1, 0,  0},
                {1024u, 1021u,  1, false, -1025,  "166699224739215292881125319598038346462953795978162326636292450871431032119258242184401154484764005946607347345377978929188361233397565402058863543332761952867976377120522096751547155783154721876987164034590575540231000736940058769795865598096281237086736548576233083171219137660006199486594544307781066487476", -1, 0, -1},
                {1024u, 1021u,  1,  true, -1025, "-166699224739215292881125319598038346462953795978162326636292450871431032119258242184401154484764005946607347345377978929188361233397565402058863543332761952867976377120522096751547155783154721876987164034590575540231000736940058769795865598096281237086736548576233083171219137660006199486594544307781066487476",  0, 1,  1}
            };
            for (const auto& row: expected) {
                const MultiplePrecision p{static_cast<std::size_t>(row.bits)};
                const Rational delta(Integer(1),
                                     pow(Integer(2), Nat(row.offset_bits)));
                const Rational y = Rational(1, 2) +
                                   (row.offset_sign < 0 ? -delta : delta);
                const Rational input = row.negative_input ? -y : y;
                const FloatMP argument(input, FloatMP::ROUND_TO_NEAREST, p);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(argument), input);
                const Integer mantissa(String(row.nearest_mantissa));
                const Integer denominator = pow(Integer(2), Nat(-row.exponent));
                const auto target = [&](Int offset) {
                    return Rational(mantissa + Integer(offset), denominator);
                };
                const FloatMP nearest_result = atan(FloatMP::ROUND_TO_NEAREST, argument);
                const FloatMP downward_result = atan(FloatMP::ROUND_DOWNWARD, argument);
                const FloatMP upward_result = atan(FloatMP::ROUND_UPWARD, argument);
                const FloatMP toward_zero_result = atan(FloatMP::ROUND_TOWARD_ZERO, argument);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(nearest_result), target(0));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(downward_result), target(row.down_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(upward_result), target(row.up_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(toward_zero_result), target(row.zero_offset));
                ARIADNE_TESTING_EXPECT_EQUAL(nearest_result.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(downward_result.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(upward_result.precision().bits(), row.bits);
                ARIADNE_TESTING_EXPECT_EQUAL(toward_zero_result.precision().bits(), row.bits);
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // M149: independent exact-Rational enclosure and midpoint
            // checks for the hardware-estimate/integer-certified sqrt.
            // 54/64-bit cases additionally exercise the old fallback.
            const auto saved_ambient = FloatDP::get_rounding_mode();
            const auto saved_mp = FloatMP::get_rounding_mode();
            std::uint64_t state = 0xd1b54a32d192ed03ull;
            for (auto ambient: {FloatDP::ROUND_TO_NEAREST,
                                FloatDP::ROUND_DOWNWARD,
                                FloatDP::ROUND_UPWARD,
                                FloatDP::ROUND_TOWARD_ZERO}) {
                FloatDP::set_rounding_mode(ambient);
                for (unsigned bits_value: {2u, 7u, 16u, 31u, 53u, 54u, 64u}) {
                    const MultiplePrecision short_precision(
                        static_cast<std::size_t>(bits_value));
                    const std::uint64_t leading =
                        std::uint64_t{1} << (bits_value - 1u);
                    for (unsigned index = 0u; index < 24u; ++index) {
                        state ^= state >> 12u;
                        state ^= state << 25u;
                        state ^= state >> 27u;
                        const std::uint64_t raw = state * 2685821657736338717ull;
                        const std::uint64_t significand =
                            leading | (raw & (leading - 1u));
                        const FloatMP base_value(
                            Integer(significand), FloatMP::ROUND_TO_NEAREST,
                            short_precision);
                        for (Int shift_value: {Int(-512), Int(-1), Int(0),
                                               Int(1), Int(512)}) {
                            const FloatMP argument = shft(base_value, shift_value);
                            const Rational exact_argument =
                                static_cast<Rational>(argument);
                            const FloatMP lower_result =
                                sqrt(FloatMP::ROUND_DOWNWARD, argument);
                            const FloatMP upper_result =
                                sqrt(FloatMP::ROUND_UPWARD, argument);
                            const FloatMP nearest_result =
                                sqrt(FloatMP::ROUND_TO_NEAREST, argument);
                            const FloatMP zero_result =
                                sqrt(FloatMP::ROUND_TOWARD_ZERO, argument);
                            const Rational lower_exact =
                                static_cast<Rational>(lower_result);
                            const Rational upper_exact =
                                static_cast<Rational>(upper_result);
                            ARIADNE_TESTING_EXPECT_LESS_EQUAL(lower_exact * lower_exact, exact_argument);
                            ARIADNE_TESTING_EXPECT_GREATER_EQUAL(upper_exact * upper_exact, exact_argument);
                            ARIADNE_TESTING_PROVE(lower_result == upper_result ||
                                                  upper_result == next(RoundUpward{}, lower_result));
                            ARIADNE_TESTING_EXPECT_EQUAL(zero_result, lower_result);
                            const Rational midpoint =
                                (lower_exact + upper_exact) / Rational(2);
                            const Rational midpoint_square = midpoint * midpoint;
                            if (exact_argument < midpoint_square) {
                                ARIADNE_TESTING_EXPECT_EQUAL(nearest_result, lower_result);
                            } else if (exact_argument > midpoint_square) {
                                ARIADNE_TESTING_EXPECT_EQUAL(nearest_result, upper_result);
                            }
                            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), ambient);
                            ARIADNE_TESTING_PROVE(FloatMP::get_rounding_mode() == saved_mp);
                        }
                    }
                }
            }
            FloatDP::set_rounding_mode(saved_ambient);
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Integer square-root remainder and halfway rounding:
            // freeze the correctly rounded results computed independently
            // from exact integer square root and midpoint comparisons.
            // Keep the same rounded inputs and all four rounding modes.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Rational step(Integer(1),
                                    pow(Integer(2), Nat(mp.bits())));
                const Rational exact_values[] = {
                    Rational(1), Rational(2), Rational(3), Rational(4),
                    Rational(5), Rational(9), Rational(15, 16),
                    Rational(17, 16), Rational(1, 4), Rational(9, 16),
                    Rational(1) - step, Rational(1) + step,
                    Rational(4) - step, Rational(4) + step};
                const auto check = [&](const FloatMP& input) {
                    const Rational exact_input = static_cast<Rational>(input);
                    const auto check_mode = [&](auto am) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sqrt(am, input)), floatmp_sqrt_golden(mp.bits(), am, exact_input));
                    };
                    check_mode(FloatMP::ROUND_TO_NEAREST);
                    check_mode(FloatMP::ROUND_DOWNWARD);
                    check_mode(FloatMP::ROUND_UPWARD);
                    check_mode(FloatMP::ROUND_TOWARD_ZERO);
                };
                for (const Rational& value: exact_values) {
                    check(FloatMP(value, FloatMP::ROUND_TO_NEAREST, mp));
                }
                const FloatMP scale_source(Rational(5, 4), mp);
                for (Int shift: {Int(-2000), Int(-127), Int(127), Int(2000)}) {
                    check(shft(scale_source, shift));
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Equal-precision normalized values with distinct exponents:
            // compare against exact Rational ordering, including negative
            // values, reversal, same-exponent cases and mixed precision.
            // The min/max comparisons exercise the int64 exponent limits
            // without materializing impossibly large Rational values.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const FloatMP low(Rational(3, 4), mp);
                const FloatMP high(Rational(9, 8), mp);
                const FloatMP same_exp_a(Rational(5, 4), mp);
                const FloatMP same_exp_b(Rational(7, 4), mp);
                const FloatMP operands[] = {
                    low, high, neg(low), neg(high),
                    same_exp_a, same_exp_b, neg(same_exp_a), neg(same_exp_b)};
                const auto check = [&](const FloatMP& lhs, const FloatMP& rhs) {
                    ARIADNE_TESTING_PROVE(cmp(lhs, rhs) == cmp(static_cast<Rational>(lhs),
                                                               static_cast<Rational>(rhs)));
                };
                for (const FloatMP& lhs: operands) {
                    for (const FloatMP& rhs: operands) {
                        check(lhs, rhs);
                    }
                }

                const FloatMP other_precision(Rational(5, 4),
                                              MultiplePrecision(24_bits));
                check(same_exp_a, other_precision);
                check(other_precision, high);
                check(high, other_precision);

                const FloatMP smallest = FloatMP::min(mp);
                const FloatMP largest = FloatMP::max(mp);
                ARIADNE_TESTING_PROVE(largest > smallest);
                ARIADNE_TESTING_PROVE(neg(largest) < neg(smallest));
                ARIADNE_TESTING_PROVE(largest > neg(largest));
                ARIADNE_TESTING_PROVE(smallest > neg(smallest));
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Portable small-limb quotient/remainder, with exact golden
            // values on identical rounded binary inputs.
            // 7/53/64 exercise small and capacity-boundary cases;
            // 128/256 exercise wider native quotient/remainder.
            for (Bits bits: {7_bits, 53_bits, 64_bits, 128_bits, 256_bits}) {
                const MultiplePrecision mp(bits);
                const Integer base = pow(Integer(2), Nat(mp.bits()));
                for (unsigned i = 0; i < 32u; ++i) {
                    const Integer numerator = base + Integer(13u + 2u * i);
                    const Integer denominator = 2 * base + Integer(17u + 3u * i);
                    const Rational exact(numerator, denominator);
                    const Rational divisor(
                        base + Integer(31u + 5u * i),
                        3 * base + Integer(19u + 7u * i));
                    for (Int sign: {Int(-1), Int(1)}) {
                        const Rational signed_exact = sign < 0 ? -exact : exact;
                        const FloatMP input(signed_exact,
                                            FloatMP::ROUND_TO_NEAREST, mp);
                        const FloatMP other(divisor,
                                            FloatMP::ROUND_TO_NEAREST, mp);
                        // Divide the values actually rounded on input,
                        // not the original exact rationals.
                        const Rational exact_quotient =
                            static_cast<Rational>(input) /
                            static_cast<Rational>(other);
                        const auto check = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(FloatMP(signed_exact, am, mp)), floatmp_golden(mp.bits(), am, signed_exact));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(div(am, input, other)), floatmp_golden(mp.bits(), am, exact_quotient));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // The general non-unit-denominator path of from_ratio()
            // must round both signs correctly for division and Rational
            // construction, including exact and inexact quotients.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                for (Int numerator: {Int(-17), Int(-3), Int(1), Int(17)}) {
                    for (Int denominator: {Int(-16), Int(-7), Int(-3),
                                           Int(3), Int(7), Int(16)}) {
                        const FloatMP a(numerator, mp);
                        const FloatMP b(denominator, mp);
                        const Rational ratio(numerator, denominator);
                        const auto check = [&](auto ap_mode) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(div(ap_mode, a, b)), floatmp_golden(mp.bits(), ap_mode, ratio));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(FloatMP(ratio, ap_mode, mp)), floatmp_golden(mp.bits(), ap_mode, ratio));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // A dyadic Rational uses the direct binary-significand path.
            // Exercise both signs and exact/tie cases against frozen exact values.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Integer power = pow(Integer(2), Nat(mp.bits()));
                const Integer numerators[] = {
                    power - Integer(1), power + Integer(1),
                    Integer(1) - power, -power - Integer(1)};
                for (unsigned shift: {1u, 7u, 31u, 130u}) {
                    const Integer denominator = pow(Integer(2), Nat(shift));
                    for (const Integer& numerator: numerators) {
                        const Rational exact(numerator, denominator);
                        const auto check = [&](auto am) {
                            const FloatMP result(exact, am, mp);
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(result), floatmp_golden(mp.bits(), am, exact));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Differential checks for direct binary-integer rounding.
            // Construct values just above and below precision boundaries,
            // including both signs and significand-carry cases.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Integer power_of_two = pow(Integer(2), Nat(mp.bits()));
                const Integer values[] = {
                    power_of_two + Integer(1), power_of_two - Integer(1),
                    -power_of_two - Integer(1), -power_of_two + Integer(1),
                    Integer(3), Integer(-3)};
                for (const Integer& exact: values) {
                    const auto check = [&](auto ap_mode) {
                        const FloatMP a(exact, ap_mode, mp);
                        const Rational rounded_a = static_cast<Rational>(a);
                        ARIADNE_TESTING_EXPECT_EQUAL(rounded_a, floatmp_golden(mp.bits(), ap_mode, Rational(exact)));

                        const FloatMP b(-3, mp);
                        const FloatMP c(1, mp);
                        const Rational exact_b(-3);
                        const Rational exact_c(1);
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(add(ap_mode, a, b)), floatmp_golden(mp.bits(), ap_mode, rounded_a + exact_b));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sub(ap_mode, a, b)), floatmp_golden(mp.bits(), ap_mode, rounded_a - exact_b));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(mul(ap_mode, a, b)), floatmp_golden(mp.bits(), ap_mode, rounded_a * exact_b));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(fma(ap_mode, a, b, c)), floatmp_golden(mp.bits(), ap_mode,
                                                                                                                  rounded_a * exact_b + exact_c));
                    };
                    check(FloatMP::ROUND_TO_NEAREST);
                    check(FloatMP::ROUND_DOWNWARD);
                    check(FloatMP::ROUND_UPWARD);
                    check(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Cancellation, ties and large exponent gaps: use independently
            // frozen exact rational values of the *rounded binary operands*.
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const FloatMP one(1, mp);
                const FloatMP fraction(Rational(7, 11), FloatMP::ROUND_TO_NEAREST, mp);
                const FloatMP tiny = shft(one, -static_cast<Int>(mp.bits()));
                const FloatMP values[] = {
                    one, neg(one), fraction, neg(fraction),
                    tiny, neg(tiny), shft(one, Int(-200)),
                    shft(one, Int(200)), shft(one, Int(-1400)),
                    shft(one, Int(1400))};
                for (const FloatMP& x: values) {
                    for (const FloatMP& y: values) {
                        const Rational exact_x = static_cast<Rational>(x);
                        const Rational exact_y = static_cast<Rational>(y);
                        const Rational exact_sum = exact_x + exact_y;
                        const Rational exact_difference = exact_x - exact_y;
                        const auto verify = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(add(am, x, y)), floatmp_add_sub_golden(mp.bits(), am, exact_sum));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sub(am, x, y)), floatmp_add_sub_golden(mp.bits(), am, exact_difference));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
                const FloatMP z(0, mp);
                ARIADNE_TESTING_PROVE(sub(FloatMP::ROUND_DOWNWARD, one, one).negative());
                ARIADNE_TESTING_PROVE(not sub(FloatMP::ROUND_UPWARD, one, one).negative());
                ARIADNE_TESTING_PROVE(add(FloatMP::ROUND_DOWNWARD, z, neg(z)).negative());
                ARIADNE_TESTING_PROVE(is_nan(sub(FloatMP::ROUND_TO_NEAREST,
                                                 FloatMP::inf(Sign::POSITIVE, mp),
                                                 FloatMP::inf(Sign::POSITIVE, mp))));
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Exercise precision-dependent exp reduction and reconstruction
            // against fixed exact binary outputs from rigorously certified
            // rational Taylor enclosures (independently of FloatMP).
            for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                for (const Dyadic& argument:
                     {Dyadic(1, 2u), Dyadic(-1, 2u), Dyadic(3, 2u),
                      Dyadic(-3, 2u), Dyadic(1, 1u), Dyadic(-1, 1u),
                      Dyadic(1, 0u), Dyadic(-1, 0u), Dyadic(3, 0u),
                      Dyadic(-3, 0u), Dyadic(7, 0u), Dyadic(-7, 0u),
                      Dyadic(1, 16u), Dyadic(-1, 16u),
                      Dyadic(1, 64u), Dyadic(-1, 64u),
                      Dyadic(1023, 10u), Dyadic(-1023, 10u),
                      Dyadic(256, 0u), Dyadic(-256, 0u)}) {
                    const FloatMP a(argument, mp);
                    const Rational exact_input(argument);
                    const auto compare_exponential = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(exp(ap_mode, a)), floatmp_exp_golden(mp.bits(), ap_mode, exact_input));
                    };
                    compare_exponential(FloatMP::ROUND_TO_NEAREST);
                    compare_exponential(FloatMP::ROUND_DOWNWARD);
                    compare_exponential(FloatMP::ROUND_UPWARD);
                    compare_exponential(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // One-round integer power, with an independent exact oracle:
            // nearest-round the original input, form its exact integer power,
            // then round once in the requested direction. Fixture keys use
            // signed_input so no FloatMP-derived value becomes the oracle.
            FloatMPPhaseTiming timing_integer_pow("integer_pow", precision.bits());
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Rational magnitudes[] = {
                    Rational(0), Rational(1), Rational(1, 2),
                    Rational(3, 4), Rational(17, 16), Rational(5, 3),
                    Rational(3), Rational(131, 128)};
                for (const Rational& magnitude: magnitudes) {
                    for (Int sign_factor: {Int(-1), Int(1)}) {
                        const Rational signed_input =
                            sign_factor < 0 ? -magnitude : magnitude;
                        const FloatMP ap_input(
                            signed_input, FloatMP::ROUND_TO_NEAREST, mp);
                        for (Nat power: {Nat(0u), Nat(1u), Nat(2u),
                                         Nat(3u), Nat(7u), Nat(8u),
                                         Nat(13u), Nat(31u)}) {
                            const auto check = [&](auto ap_mode) {
                                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(
                                                                 pow(ap_mode, ap_input, power)),
                                                             floatmp_power_golden(
                                                                 mp.bits(), ap_mode, signed_input, power));
                            };
                            check(FloatMP::ROUND_TO_NEAREST);
                            check(FloatMP::ROUND_DOWNWARD);
                            check(FloatMP::ROUND_UPWARD);
                            check(FloatMP::ROUND_TOWARD_ZERO);
                        }
                    }
                }
            }

            // Signed zero, infinities and NaN follow the preexisting
            // IEEE-style special-case rules; 0th power stays one.
            const MultiplePrecision mp(53_bits);
            const FloatMP minus_zero = FloatMP::zero(53ul, true);
            const FloatMP minus_infinity =
                FloatMP::inf(Sign::NEGATIVE, mp);
            const FloatMP plus_infinity =
                FloatMP::inf(Sign::POSITIVE, mp);
            ARIADNE_TESTING_PROVE(pow(FloatMP::ROUND_TO_NEAREST, minus_zero, Nat(7u)).negative());
            ARIADNE_TESTING_PROVE(not pow(FloatMP::ROUND_TO_NEAREST, minus_zero, Nat(8u)).negative());
            ARIADNE_TESTING_PROVE(pow(FloatMP::ROUND_TO_NEAREST, minus_infinity, Nat(7u)).negative());
            ARIADNE_TESTING_PROVE(not pow(FloatMP::ROUND_TO_NEAREST, minus_infinity, Nat(8u)).negative());
            ARIADNE_TESTING_EXPECT_EQUAL(pow(FloatMP::ROUND_TO_NEAREST, plus_infinity, Nat(0u)), FloatMP(1, mp));
            ARIADNE_TESTING_EXPECT_EQUAL(pow(FloatMP::ROUND_TO_NEAREST, FloatMP::nan(mp), Nat(0u)), FloatMP(1, mp));
            ARIADNE_TESTING_PROVE(is_nan(
                pow(FloatMP::ROUND_TO_NEAREST, FloatMP::nan(mp), Nat(7u))));
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified centered logarithm around +1/2: exactly rounded
            // golden values obtained from rigorous rational atanh series.
            // Preserve all input visits, cutoff probes and rounding modes.
            FloatMPPhaseTiming timing_centered_log("centered_log", precision.bits());
            for (Bits bits: {53_bits, 7_bits, 128_bits, 256_bits,
                             1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Nat ulp_power(static_cast<Nat>(mp.bits()));
                const Rational ulp(Integer(1), pow(Integer(2), ulp_power));
                const Nat cutoff_power(static_cast<Nat>(
                    (static_cast<unsigned long>(mp.bits()) + 33ul) / 2ul));
                const Rational cutoff(Integer(1), pow(Integer(2), cutoff_power));
                const Rational values[] = {
                    Rational(1, 2), Rational(1, 2) - ulp,
                    Rational(1, 2) + ulp,
                    Rational(1, 2) - Rational(4) * ulp,
                    Rational(1, 2) + Rational(4) * ulp,
                    Rational(1, 2) - cutoff,
                    Rational(1, 2) + cutoff,
                    Rational(1, 2) - Rational(2) * cutoff,
                    Rational(1, 2) + Rational(2) * cutoff,
                    Rational(1, 4), Rational(3, 4),
                    Rational(1, 3), Rational(2, 3),
                    Rational(1), Rational(2)};
                for (const Rational& exact: values) {
                    const FloatMP ap_input(exact,
                                           FloatMP::ROUND_TO_NEAREST, mp);
                    const Rational rounded_input = static_cast<Rational>(ap_input);
                    const auto check = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(log(ap_mode, ap_input)), floatmp_log_golden(mp.bits(), ap_mode, rounded_input));
                    };
                    check(FloatMP::ROUND_TO_NEAREST);
                    check(FloatMP::ROUND_DOWNWARD);
                    check(FloatMP::ROUND_UPWARD);
                    check(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified exponential oracle around BOTH +/-1/2.
            // Keep the exact window boundary, one step outside it,
            // all four directions, very low precision, high-precision
            // cache upgrades and revisiting a lower precision.
            FloatMPPhaseTiming timing_centered_exp("centered_exp", precision.bits());
            for (Bits bits: {53_bits, 7_bits, 128_bits, 256_bits,
                             1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Nat exponent_ulp(static_cast<Nat>(mp.bits()));
                const Rational ulp(Integer(1),
                                   pow(Integer(2), exponent_ulp));
                const Nat cutoff_exponent(static_cast<Nat>(
                    (static_cast<unsigned long>(mp.bits()) + 33ul) / 2ul));
                const Rational cutoff(Integer(1),
                                      pow(Integer(2), cutoff_exponent));
                const Rational magnitudes[] = {
                    Rational(1, 2), Rational(1, 2) - ulp,
                    Rational(1, 2) + ulp,
                    Rational(1, 2) - Rational(4) * ulp,
                    Rational(1, 2) + Rational(4) * ulp,
                    Rational(1, 2) - cutoff,
                    Rational(1, 2) + cutoff,
                    Rational(1, 2) - Rational(2) * cutoff,
                    Rational(1, 2) + Rational(2) * cutoff,
                    Rational(1, 4), Rational(3, 4),
                    Rational(1, 3), Rational(2, 3),
                    Rational(1), Rational(2)};
                for (const Rational& magnitude: magnitudes) {
                    for (Int sign_factor: {Int(-1), Int(1)}) {
                        const Rational exact = sign_factor < 0
                                                 ? -magnitude
                                                 : magnitude;
                        const FloatMP ap_input(exact,
                                               FloatMP::ROUND_TO_NEAREST, mp);
                        const Rational rounded_input =
                            static_cast<Rational>(ap_input);
                        const auto check = [&](auto ap_mode) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(exp(ap_mode, ap_input)), floatmp_centered_exp_golden(
                                                                                                            mp.bits(), ap_mode, rounded_input));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified arcsine/arccosine local Taylor enclosures at
            // both signs of 1/2. Preserve cache growth/reuse and the
            // exact inclusion-threshold and exterior-fallback probes.
            // The golden reference is keyed by the ORIGINAL source Rational.
            FloatMPPhaseTiming timing_centered_asin_acos("centered_asin_acos", precision.bits());
            for (Bits bits: {53_bits, 7_bits, 128_bits, 256_bits,
                             1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Nat offset_power(static_cast<Nat>(mp.bits()));
                const Rational ulp(Integer(1),
                                   pow(Integer(2), offset_power));
                // Initial work is bits+32: exercise the exact centered
                // inclusion threshold as well as the fallback exterior.
                const Nat threshold_power(
                    (static_cast<unsigned long>(mp.bits()) + 33ul) / 2ul);
                const Rational threshold_offset(
                    Integer(1), pow(Integer(2), threshold_power));
                const Rational magnitudes[] = {
                    Rational(1, 2), Rational(1, 2) - ulp, Rational(1, 2) + ulp,
                    Rational(1, 2) - Rational(4) * ulp,
                    Rational(1, 2) + Rational(4) * ulp,
                    Rational(1, 2) - threshold_offset,
                    Rational(1, 2) + threshold_offset,
                    Rational(1, 2) - Rational(2) * threshold_offset,
                    Rational(1, 2) + Rational(2) * threshold_offset,
                    Rational(1, 4), Rational(3, 4),
                    Rational(1, 3), Rational(2, 3)};
                for (const Rational& magnitude: magnitudes) {
                    for (Int input_sign: {Int(-1), Int(1)}) {
                        const Rational signed_value =
                            input_sign < 0 ? -magnitude : magnitude;
                        const FloatMP ap_input(signed_value,
                                               FloatMP::ROUND_TO_NEAREST, mp);
                        const auto check = [&](auto ap_mode) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(asin(ap_mode, ap_input)), floatmp_asin_golden(mp.bits(), ap_mode, signed_value));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(acos(ap_mode, ap_input)), floatmp_acos_golden(mp.bits(), ap_mode, signed_value));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified atan(1/2) linearization on both sides of the
            // exact work-dependent crossover, including signs, directed
            // rounding, and cache precision upgrades/reuse. Reference
            // keyed by the ORIGINAL input, independently rounded offline.
            FloatMPPhaseTiming timing_centered_atan("centered_atan", precision.bits());
            {
                const MultiplePrecision exact_precision(128_bits);
                const Rational center_offset(Dyadic(5, 128u));
                const Rational magnitude = Rational(1, 2) - center_offset;
                for (const auto& input: {magnitude, -magnitude}) {
                    const FloatMP value(input, near, exact_precision);
                    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(atan(mode, value)), floatmp_atan_golden(128u, mode, input));
                    }
                }
            }

            for (Bits bits: {53_bits, 7_bits, 128_bits, 256_bits,
                             1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Nat exponent_ulp(static_cast<Nat>(mp.bits()));
                const Rational ulp(Integer(1),
                                   pow(Integer(2), exponent_ulp));
                const Nat cutoff_power(static_cast<Nat>(
                    (static_cast<unsigned long>(mp.bits()) + 33ul) / 2ul));
                const Rational cutoff(Integer(1),
                                      pow(Integer(2), cutoff_power));
                const Rational magnitudes[] = {
                    Rational(1, 2), Rational(1, 2) - ulp,
                    Rational(1, 2) + ulp,
                    Rational(1, 2) - Rational(4) * ulp,
                    Rational(1, 2) + Rational(4) * ulp,
                    Rational(1, 2) - cutoff, Rational(1, 2) + cutoff,
                    Rational(1, 2) - Rational(2) * cutoff,
                    Rational(1, 2) + Rational(2) * cutoff,
                    Rational(1, 4), Rational(3, 4), Rational(5, 7),
                    Rational(1, 3), Rational(2, 3), Rational(1),
                    Rational(2)};
                for (const Rational& magnitude: magnitudes) {
                    for (Int sign_factor: {Int(-1), Int(1)}) {
                        const Rational exact =
                            sign_factor < 0 ? -magnitude : magnitude;
                        const FloatMP ap_input(exact,
                                               FloatMP::ROUND_TO_NEAREST, mp);
                        const auto check = [&](auto ap_mode) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(atan(ap_mode, ap_input)), floatmp_atan_golden(mp.bits(), ap_mode, exact));
                        };
                        check(FloatMP::ROUND_TO_NEAREST);
                        check(FloatMP::ROUND_DOWNWARD);
                        check(FloatMP::ROUND_UPWARD);
                        check(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Single-recurrence atan certification at |x|=1/2 and |x|=2,
            // small arguments, both signs, and all directed modes.
            // Use an independently certified exact binary oracle, keyed
            // by the original Dyadic source before input rounding.
            FloatMPPhaseTiming timing_single_recurrence_atan("single_recurrence_atan", precision.bits());
            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                for (const Dyadic& argument:
                     {Dyadic(1, 64u), Dyadic(-1, 64u),
                      Dyadic(255, 9u), Dyadic(-255, 9u),
                      Dyadic(1, 1u), Dyadic(-1, 1u),
                      Dyadic(257, 9u), Dyadic(-257, 9u),
                      Dyadic(1, 0u), Dyadic(-1, 0u),
                      Dyadic(1023, 9u), Dyadic(-1023, 9u),
                      Dyadic(2, 0u), Dyadic(-2, 0u),
                      Dyadic(1025, 9u), Dyadic(-1025, 9u)}) {
                    const FloatMP a(Rational(argument), FloatMP::ROUND_TO_NEAREST, mp);
                    const auto check_atan = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(atan(ap_mode, a)), floatmp_atan_golden(
                                                                                                  mp.bits(), ap_mode, Rational(argument)));
                    };
                    check_atan(FloatMP::ROUND_TO_NEAREST);
                    check_atan(FloatMP::ROUND_DOWNWARD);
                    check_atan(FloatMP::ROUND_UPWARD);
                    check_atan(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified atan(1/2) cache and centered argument reduction:
            // probe either side of 1/4, 1/2 and 5/7, both signs,
            // different precision/cache ordering, and all rounding modes.
            // The independent golden key is the ORIGINAL source Rational.
            const Rational epsilon(Dyadic(1, 40u));
            const Rational tiny(Dyadic(1, 100u));
            const Rational values[] = {
                Rational(0), Rational(1, 8),
                Rational(1, 4) - epsilon, Rational(1, 4), Rational(1, 4) + epsilon,
                Rational(1, 3) - epsilon, Rational(1, 3), Rational(1, 3) + epsilon,
                Rational(1, 2) - epsilon,
                Rational(1, 2) - tiny, Rational(1, 2),
                Rational(1, 2) + tiny, Rational(1, 2) + epsilon,
                Rational(5, 7) - epsilon, Rational(5, 7), Rational(5, 7) + epsilon,
                Rational(3, 4), Rational(1), Rational(2), Rational(3)};
            for (Bits bits: {53_bits, 7_bits, 128_bits, 1024_bits, 256_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                for (const Rational& value: values) {
                    for (Int sign: {Int(-1), Int(1)}) {
                        const Rational exact = sign < 0 ? -value : value;
                        const FloatMP a(exact, FloatMP::ROUND_TO_NEAREST, mp);
                        const auto verify = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(atan(am, a)), floatmp_atan_golden(mp.bits(), am, exact));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified asin/acos one-evaluation and shared enclosure:
            // retain endpoint choices, near +/-1 and zero probes, all
            // rounding modes, and independently rounded source-input keys.
            for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Rational epsilon(Dyadic(1, 40u));
                const Rational inputs[] = {
                    Rational(0), Rational(1, 64), Rational(-1, 64),
                    Rational(1, 2), Rational(-1, 2),
                    Rational(1, 2) - epsilon, Rational(1, 2) + epsilon,
                    epsilon - Rational(1, 2), -Rational(1, 2) - epsilon,
                    Rational(3, 4), Rational(-3, 4),
                    Rational(7, 8), Rational(-7, 8),
                    Rational(1) - epsilon, epsilon - Rational(1),
                    Rational(1), Rational(-1)};
                for (const Rational& input: inputs) {
                    const FloatMP a(input, FloatMP::ROUND_TO_NEAREST, mp);
                    const auto compare_inverse = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(asin(ap_mode, a)), floatmp_asin_golden(mp.bits(), ap_mode, input));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(acos(ap_mode, a)), floatmp_acos_golden(mp.bits(), ap_mode, input));
                    };
                    compare_inverse(FloatMP::ROUND_TO_NEAREST);
                    compare_inverse(FloatMP::ROUND_DOWNWARD);
                    compare_inverse(FloatMP::ROUND_UPWARD);
                    compare_inverse(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Certified sine/cosine around both +/-1/2 with cache/guard
            // threshold crossings at 96/128/192/224/256/1024 bits.
            // Revisit 128 bits for cache reuse, comparing the same test
            // calls to independently certified original-input fixtures.
            FloatMPPhaseTiming timing_centered_sin_cos("centered_sin_cos", precision.bits());
            for (Bits bits: {96_bits, 128_bits, 192_bits, 224_bits,
                             256_bits, 1024_bits, 128_bits}) {
                const MultiplePrecision mp(bits);
                const Nat offset_power(static_cast<unsigned long>(mp.bits()) / 2ul + 16ul);
                const Rational small_offset(Integer(1), pow(Integer(2), offset_power));
                for (const Rational& magnitude: {
                         Rational(1, 2), Rational(1, 2) - small_offset,
                         Rational(1, 2) + small_offset,
                         Rational(1, 2) - Rational(2) * small_offset,
                         Rational(1, 2) + Rational(2) * small_offset,
                         Rational(1, 4), Rational(3, 4)}) {
                    for (Int sign: {Int(-1), Int(1)}) {
                        const Rational exact =
                            sign < 0 ? -magnitude : magnitude;
                        const FloatMP a(exact,
                                        FloatMP::ROUND_TO_NEAREST, mp);
                        const auto verify = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sin(am, a)), floatmp_sin_golden(mp.bits(), am, exact));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(cos(am, a)), floatmp_cos_golden(mp.bits(), am, exact));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Local certified sin/cos/tan near +/-1/2, including
            // exact centers, small offsets and fallback arguments.
            // Preserve all rounding modes and the work>=256 dispatch
            // transition; use exact source-keyed independent oracles.
            FloatMPPhaseTiming timing_local_sin_cos("local_sin_cos", precision.bits());
            for (Bits bits: {53_bits, 7_bits, 128_bits, 192_bits, 224_bits,
                             256_bits, 384_bits, 1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Rational unit(Integer(1),
                                    pow(Integer(2), Nat(mp.bits())));
                const Rational half(1, 2);
                const Rational nearby[] = {
                    half, half - unit, half + unit,
                    half - Rational(8) * unit, half + Rational(8) * unit,
                    Rational(3, 8), Rational(5, 8), Rational(1, 4),
                    Rational(3, 4)};
                for (const Rational& positive: nearby) {
                    for (Int sign: {Int(-1), Int(1)}) {
                        const Rational value = sign < 0 ? -positive : positive;
                        const FloatMP a(value, FloatMP::ROUND_TO_NEAREST, mp);
                        const auto verify = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sin(am, a)), floatmp_sin_golden(mp.bits(), am, value));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(cos(am, a)), floatmp_cos_golden(mp.bits(), am, value));
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tan(am, a)), floatmp_tan_golden(mp.bits(), am, value));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Tangent-centered enclosure at +/-1/2. Preserve precision
            // ordering, cache reuse and upgrades, and both sides of the
            // exact |delta| <= 2^-ceil(work/2) threshold. Compare against
            // certified independently rounded source-keyed golden values.
            FloatMPPhaseTiming timing_centered_tan("centered_tan", precision.bits());
            for (Bits bits: {53_bits, 7_bits, 256_bits, 128_bits, 1024_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const Nat offset_denominator_power(static_cast<unsigned long>(mp.bits()) / 2ul + 16ul);
                const Rational step(Integer(1), pow(Integer(2), offset_denominator_power));
                const Rational half(1, 2);
                const Rational values[] = {
                    half, half - step, half + step,
                    half - Rational(2) * step, half + Rational(2) * step,
                    half - Rational(8) * step, half + Rational(8) * step,
                    Rational(1, 4), Rational(3, 4)};
                for (const Rational& magnitude: values) {
                    for (Int sign: {Int(-1), Int(1)}) {
                        const Rational exact = sign < 0 ? -magnitude : magnitude;
                        const FloatMP a(exact, FloatMP::ROUND_TO_NEAREST, mp);
                        const auto verify = [&](auto am) {
                            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tan(am, a)), floatmp_tan_golden(mp.bits(), am, exact));
                        };
                        verify(FloatMP::ROUND_TO_NEAREST);
                        verify(FloatMP::ROUND_DOWNWARD);
                        verify(FloatMP::ROUND_UPWARD);
                        verify(FloatMP::ROUND_TOWARD_ZERO);
                    }
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // The single-sqrt cosine enclosure is used by tangent for
            // |x|<=1. Preserve both signs, low precision and reconstruction
            // across |x|=1, with certified exact source-keyed references.
            FloatMPPhaseTiming timing_tangent_sqrt_cos("tangent_sqrt_cos", precision.bits());
            {
                const MultiplePrecision pole_precision(97_bits);
                const Rational pole_source{Integer(String("124451306656115542615260972311")),
                                           pow(Integer(2), Nat(96))};
                for (const auto& source: {pole_source, -pole_source}) {
                    const FloatMP value(source, near, pole_precision);
                    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tan(mode, value)), floatmp_tan_golden(97u, mode, source));
                    }
                }
            }

            for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                for (const Dyadic& argument:
                     {Dyadic(1, 64u), Dyadic(-1, 64u),
                      Dyadic(1, 1u), Dyadic(-1, 1u),
                      Dyadic(3, 2u), Dyadic(-3, 2u),
                      Dyadic(1023, 10u), Dyadic(-1023, 10u),
                      Dyadic(1, 0u), Dyadic(-1, 0u),
                      Dyadic(1025, 10u), Dyadic(-1025, 10u),
                      Dyadic(3, 1u), Dyadic(-3, 1u)}) {
                    // Some source dyadics need more than seven significant
                    // bits; retain nearest/even input rounding instead of
                    // using the exact Dyadic constructor at that precision.
                    const Rational exact(argument);
                    const FloatMP a(exact, FloatMP::ROUND_TO_NEAREST, mp);
                    const auto check_tangent = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tan(ap_mode, a)), floatmp_tan_golden(mp.bits(), ap_mode, exact));
                    };
                    check_tangent(FloatMP::ROUND_TO_NEAREST);
                    check_tangent(FloatMP::ROUND_DOWNWARD);
                    check_tangent(FloatMP::ROUND_UPWARD);
                    check_tangent(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Single-recurrence sine/cosine/tangent rounding (including
            // cosine reconstructed from sine). Keep the exact dyadic
            // inputs, both sides of |x|=1 and the very small arguments,
            // using independent correctly rounded rational references.
            for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                for (const Dyadic& argument:
                     {Dyadic(1, 2u), Dyadic(-1, 2u), Dyadic(3, 2u),
                      Dyadic(-3, 2u), Dyadic(5, 1u), Dyadic(-5, 1u),
                      Dyadic(7, 1u), Dyadic(-7, 1u), Dyadic(2, 1u), Dyadic(-2, 1u),
                      Dyadic(7, 3u), Dyadic(-7, 3u),
                      Dyadic(1023, 10u), Dyadic(-1023, 10u),
                      Dyadic(31, 5u), Dyadic(-31, 5u),
                      Dyadic(17, 4u), Dyadic(-17, 4u),
                      Dyadic(1, 64u), Dyadic(-1, 64u),
                      Dyadic(1, 128u), Dyadic(-1, 128u)}) {
                    const FloatMP a(argument, mp);
                    const Rational source(argument);
                    auto oracle_scope = this->ctx().scope("oracles", "floatmp_sin.tsv, floatmp_cos.tsv, floatmp_tan.tsv");
                    auto bits_scope = this->ctx().scope("bits", mp.bits());
                    auto input_scope = this->ctx().scope("original_input", source);
                    const auto compare_trigonometric = [&](auto ap_mode) {
                        auto rounding_scope = this->ctx().scope("rounding", floatmp_rounding_label(ap_mode));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(sin(ap_mode, a)), floatmp_sin_golden(mp.bits(), ap_mode, source));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(cos(ap_mode, a)), floatmp_cos_golden(mp.bits(), ap_mode, source));
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tan(ap_mode, a)), floatmp_tan_golden(mp.bits(), ap_mode, source));
                    };
                    compare_trigonometric(FloatMP::ROUND_TO_NEAREST);
                    compare_trigonometric(FloatMP::ROUND_DOWNWARD);
                    compare_trigonometric(FloatMP::ROUND_UPWARD);
                    compare_trigonometric(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Check log range-reduction boundaries, cancellation near 1,
            // cached log(2) enclosures and all directed rounding modes
            // against independently certified original-input golden values.
            FloatMPPhaseTiming timing_log_boundaries("log_boundaries", precision.bits());
            {
                const MultiplePrecision cancellation_precision(128_bits);
                const Rational epsilon(Dyadic(1, 98u));
                for (const auto& input: {Rational(1) - epsilon, Rational(1) + epsilon}) {
                    const FloatMP value(input, near, cancellation_precision);
                    for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                     FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(log(mode, value)), floatmp_log_golden(128u, mode, input));
                    }
                }
            }

            for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const Rational epsilon(Dyadic(1, 40u));
                const Rational inputs[] = {
                    Rational(1, 2), Rational(3, 4), Rational(3, 2),
                    Rational(2), Rational(1, 8), Rational(8),
                    Rational(1) - epsilon, Rational(1) + epsilon,
                    Rational(3, 4) - epsilon, Rational(3, 4) + epsilon,
                    Rational(3, 2) - epsilon, Rational(3, 2) + epsilon,
                    Rational(1, 2) + epsilon};
                for (const Rational& input: inputs) {
                    const FloatMP ap_input(input, FloatMP::ROUND_TO_NEAREST, mp);
                    const auto check = [&](auto ap_mode) {
                        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(log(ap_mode, ap_input)), floatmp_log_golden(mp.bits(), ap_mode, input));
                    };
                    check(FloatMP::ROUND_TO_NEAREST);
                    check(FloatMP::ROUND_DOWNWARD);
                    check(FloatMP::ROUND_UPWARD);
                    check(FloatMP::ROUND_TOWARD_ZERO);
                }
            }
        }

        // Transcendental directed-rounding checks at multiple precisions.
        // Exact mathematical identities supplement these enclosures.
        for (Bits bits: {7_bits, 24_bits, 53_bits, 54_bits, 63_bits, 64_bits, 113_bits}) {
            const PR pr(bits);
            const F quarter(Dyadic(1, 2u), pr);
            const F negative_quarter(Dyadic(-1, 2u), pr);
            const F one(1, pr);
            const F two_value(2, pr);
            const auto enclosure = [&](auto operation, const F& x) {
                const F lower = operation(F::ROUND_DOWNWARD, x);
                const F upper = operation(F::ROUND_UPWARD, x);
                const F nearest = operation(F::ROUND_TO_NEAREST, x);
                const F toward_zero_result = operation(F::ROUND_TOWARD_ZERO, x);
                ARIADNE_TESTING_PROVE(lower <= nearest && nearest <= upper);
                ARIADNE_TESTING_PROVE(lower <= toward_zero_result && toward_zero_result <= upper);
            };
            enclosure([](auto mode, const auto& x) { return sqrt(mode, x); }, two_value);
            enclosure([](auto mode, const auto& x) { return exp(mode, x); }, quarter);
            enclosure([](auto mode, const auto& x) { return exp(mode, x); }, negative_quarter);
            enclosure([](auto mode, const auto& x) { return log(mode, x); }, two_value);
            enclosure([](auto mode, const auto& x) { return sin(mode, x); }, quarter);
            enclosure([](auto mode, const auto& x) { return cos(mode, x); }, negative_quarter);
            enclosure([](auto mode, const auto& x) { return tan(mode, x); }, quarter);
            enclosure([](auto mode, const auto& x) { return atan(mode, x); }, negative_quarter);
            enclosure([](auto mode, const auto& x) { return asin(mode, x); }, quarter);
            enclosure([](auto mode, const auto& x) { return acos(mode, x); }, quarter);
            if constexpr (Same<PR, MultiplePrecision>) {
                if (pr.bits() >= 53u && pr.bits() <= 64u) {
                    // D148: all four modes around both signed centers.
                    // The source-keyed p=53 golden oracles elsewhere test
                    // exact output values; these additionally check p=54,
                    // p=63 and p=64 enclosure ordering for every short
                    // transcendental, including the outer fallback.
                    const F half(Dyadic(1, 1u), pr);
                    const F epsilon(Dyadic(1, static_cast<unsigned>(pr.bits())), pr);
                    const F below = sub(F::ROUND_TO_NEAREST, half, epsilon);
                    const F above = add(F::ROUND_TO_NEAREST, half, epsilon);
                    for (const F& x: {below, half, above}) {
                        for (const F& signed_x: {x, neg(x)}) {
                            enclosure([](auto m, const auto& v) { return exp(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return sin(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return cos(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return tan(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return tanh(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return atan(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return asin(m, v); }, signed_x);
                            enclosure([](auto m, const auto& v) { return acos(m, v); }, signed_x);
                            if (!signed_x.negative()) {
                                enclosure([](auto m, const auto& v) { return log(m, v); }, signed_x);
                            }
                        }
                    }
                }
            }
            ARIADNE_TESTING_PROVE(F::pi(F::ROUND_DOWNWARD, pr) <=
                                  F::pi(F::ROUND_TO_NEAREST, pr));
            ARIADNE_TESTING_PROVE(F::pi(F::ROUND_TO_NEAREST, pr) <=
                                  F::pi(F::ROUND_UPWARD, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(exp(F::ROUND_TO_NEAREST, F(0, pr)), one);
            ARIADNE_TESTING_EXPECT_EQUAL(log(F::ROUND_TO_NEAREST, one), F(0, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(sin(F::ROUND_TO_NEAREST, F(0, pr)), F(0, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(cos(F::ROUND_TO_NEAREST, F(0, pr)), one);
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // Exercise cold and warm pi-cache paths, switching precisions
            // and rounding modes. pi = 4*atan(1): multiplication by the
            // exact power of two preserves p-bit correct rounding. The atan
            // source-keyed fixture was certified independently of FloatMP
            // (and its scaled pi values also checked with a Machin bound).
            for (Bits bits: {53_bits, 256_bits, 7_bits, 1024_bits, 128_bits, 53_bits}) {
                const MultiplePrecision mp(bits);
                const auto check_pi = [&](auto ap_mode) {
                    const FloatMP first = FloatMP::pi(ap_mode, mp);
                    const FloatMP repeated = FloatMP::pi(ap_mode, mp);
                    const Rational reference = Rational(4) *
                                               floatmp_atan_golden(mp.bits(), ap_mode, Rational(1));
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(first), reference);
                    ARIADNE_TESTING_EXPECT_SAME(first, repeated);
                };
                check_pi(FloatMP::ROUND_TO_NEAREST);
                check_pi(FloatMP::ROUND_UPWARD);
                check_pi(FloatMP::ROUND_DOWNWARD);
                check_pi(FloatMP::ROUND_TOWARD_ZERO);
                check_pi(FloatMP::ROUND_TO_NEAREST);
            }
        }

        if constexpr (Same<PR, MultiplePrecision>) {
            // FloatMP::get_d must implement correctly rounded IEEE 754
            // binary64 conversion from each stored p-bit value, including
            // midpoint ties, signed subnormals, overflows and signed zero.
            // Frozen bit-pattern references are calculated independently
            // from the ORIGINAL exact Rational and p-bit input rounding.
            const auto previous_ap = FloatMP::get_rounding_mode();
            for (Bits bits: {53_bits, 128_bits, 256_bits, 1024_bits}) {
                const MultiplePrecision mp(bits);
                const FloatMP one(1, mp);
                const FloatMP negative_one(-1, mp);
                const FloatMP tie_even(Integer(String("9007199254740993")), mp);
                const FloatMP tie_odd(Integer(String("9007199254740995")), mp);
                const FloatMP near_overflow(
                    Integer(String("18014398509481983")), mp);
                const FloatMP values[] = {
                    one, negative_one,
                    FloatMP(Rational(1, 3), FloatMP::ROUND_TO_NEAREST, mp),
                    FloatMP(Rational(-17, 13), FloatMP::ROUND_TO_NEAREST, mp),
                    tie_even, tie_odd,
                    shft(one, Int(-1200)), shft(negative_one, Int(-1200)),
                    shft(one, Int(-1076)), shft(one, Int(-1075)),
                    shft(negative_one, Int(-1075)),
                    shft(one, Int(-1074)), shft(one, Int(-1022)),
                    shft(one, Int(1023)), shft(one, Int(1024)),
                    shft(negative_one, Int(1024)),
                    shft(near_overflow, Int(970))};
                const Rational original_inputs[] = {
                    Rational(1), Rational(-1), Rational(1, 3), Rational(-17, 13),
                    Rational(Integer(String("9007199254740993"))),
                    Rational(Integer(String("9007199254740995"))),
                    Rational(Dyadic(1, 1200u)), Rational(Dyadic(-1, 1200u)),
                    Rational(Dyadic(1, 1076u)), Rational(Dyadic(1, 1075u)),
                    Rational(Dyadic(-1, 1075u)),
                    Rational(Dyadic(1, 1074u)), Rational(Dyadic(1, 1022u)),
                    Rational(Dyadic(TwoExp(static_cast<Int>(1023)))),
                    Rational(Dyadic(TwoExp(static_cast<Int>(1024)))),
                    -Rational(Dyadic(TwoExp(static_cast<Int>(1024)))),
                    Rational(Integer(String("18014398509481983"))) *
                        Rational(Dyadic(TwoExp(static_cast<Int>(970))))};
                static_assert(std::size(values) == std::size(original_inputs));
                const auto check = [&](auto ap_mode) {
                    FloatMP::set_rounding_mode(ap_mode);
                    for (std::size_t i = 0u; i < std::size(values); ++i) {
                        const Rational actual_bits{Integer(String(std::to_string(
                            std::bit_cast<std::uint64_t>(values[i].get_d()))))};
                        ARIADNE_TESTING_EXPECT_EQUAL(actual_bits, floatmp_get_d_bits_golden(
                                                                      mp.bits(), ap_mode, original_inputs[i]));
                    }
                };
                check(FloatMP::ROUND_TO_NEAREST);
                check(FloatMP::ROUND_DOWNWARD);
                check(FloatMP::ROUND_UPWARD);
                check(FloatMP::ROUND_TOWARD_ZERO);

                const FloatMP negative_zero = FloatMP::zero(
                    static_cast<unsigned long>(mp.bits()), true);
                const FloatMP positive_zero = FloatMP::zero(
                    static_cast<unsigned long>(mp.bits()));
                ARIADNE_TESTING_PROVE(std::signbit(negative_zero.get_d()));
                ARIADNE_TESTING_PROVE(not std::signbit(positive_zero.get_d()));
                ARIADNE_TESTING_PROVE(std::isnan(FloatMP::nan(mp).get_d()));
                ARIADNE_TESTING_PROVE(std::isinf(FloatMP::inf(mp).get_d()));
            }
            FloatMP::set_rounding_mode(previous_ap);
        }

        // A deterministic comparison oracle with varied binary scales.
        unsigned long state = 0xC0A4E5u;
        for (Bits bits: {7_bits, 53_bits, 128_bits, 256_bits, 1024_bits}) {
            const PR pr(bits);
            for (unsigned i = 0; i < 300u; ++i) {
                state = state * 1664525u + 1013904223u;
                const long na = static_cast<long>(state % 200001u) - 100000L;
                state = state * 1664525u + 1013904223u;
                const long nb = static_cast<long>(state % 200001u) - 100000L;
                const unsigned sa = (i * 17u) % 200u;
                const unsigned sb = (i * 29u) % 200u;
                const Rational a = Rational(na) / Rational(Dyadic(TwoExp(static_cast<Int>(sa))));
                const Rational b = Rational(nb) / Rational(Dyadic(TwoExp(static_cast<Int>(sb))));
                const F fa(a, F::ROUND_TO_NEAREST, pr);
                const F fb(b, F::ROUND_TO_NEAREST, pr);
                const Rational exact_a = static_cast<Rational>(fa);
                const Rational exact_b = static_cast<Rational>(fb);
                ARIADNE_TESTING_EXPECT_EQUAL(cmp(fa, fb), cmp(exact_a, exact_b));
            }
        }

        const PR pr(53_bits);
        const F positive_zero(0, pr);
        const F negative_zero = neg(positive_zero);
        ARIADNE_TESTING_EXPECT_EQUAL(cmp(positive_zero, negative_zero), Comparison::EQUAL);
        ARIADNE_TESTING_PROVE(is_nan(add(near, F::inf(Sign::POSITIVE, pr),
                                         F::inf(Sign::NEGATIVE, pr))));
        ARIADNE_TESTING_PROVE(is_nan(mul(near, F(0, pr),
                                         F::inf(Sign::POSITIVE, pr))));
        ARIADNE_TESTING_PROVE(is_nan(div(near, F(0, pr), F(0, pr))));
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_stream() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;

    stringstream ss("1.25 -2.25 42 2.375e1 2.35e1");
    Float f1(precision), f2(precision), f3(precision), f4(precision), f5(precision);
    ss >> f1;
    cout << f1 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f1, 1.25_x);
    ss >> f2;
    cout << f2 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f2, -2.25_x);
    ss >> f3;
    cout << f3 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f3, 42.0_x);
    try {
        ss >> f4;
        cout << f4 << endl;
        if (f4 != 23.75_x) {
            this->ctx().warning(std::string("Cannot create Float<") + class_name<PR>() + "> from string literal in exponential form 2.375e1");
        }
    } catch (const std::exception& e) {
        cerr << e.what() << endl;
    }

    try {
        ss >> f5;
        cout << f5 << endl;
        if (f4 != 23.5_x) {
            this->ctx().warning(std::string("Cannot create Float<") + class_name<PR>() + "> from string literal in exponential form 2.35e1");
        }
    } catch (const std::exception& e) {
        cerr << e.what() << endl;
    }

    stringstream delimited("1.25,2.5");
    Float fd(precision);
    char delimiter = '\0';
    delimited >> fd;
    ARIADNE_TESTING_EXPECT_EQUAL(fd, 1.25_x);
    delimited >> delimiter;
    ARIADNE_TESTING_EXPECT_EQUAL(delimiter, ',');

    stringstream terminal("2");
    Float terminal_value(precision);
    terminal >> terminal_value;
    ARIADNE_TESTING_EXPECT_EQUAL(terminal_value, 2);
    ARIADNE_TESTING_PROVE(terminal.eof());
    ARIADNE_TESTING_PROVE(not terminal.fail());

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        typename Float::RoundingModeType old_rnd = Float::get_rounding_mode();
        auto test_rounding_independent_parse = [&]() {
            stringstream input_stream("1.25");
            Float fr(precision);
            input_stream >> fr;
            ARIADNE_TESTING_EXPECT_EQUAL(fr, 1.25_x);
        };

        Float::set_rounding_upward();
        test_rounding_independent_parse();
        Float::set_rounding_downward();
        test_rounding_independent_parse();
        Float::set_rounding_toward_zero();
        test_rounding_independent_parse();
        Float::set_rounding_to_nearest();
        test_rounding_independent_parse();

        Float::set_rounding_mode(old_rnd);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_comparison() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;

    Float f0(3.00_x, precision);
    this->ctx().inspect("f0", f0);
    Float f1(1.25_x, precision);
    this->ctx().inspect("f1", f1);
    Float f2(-1.25_x, precision);
    this->ctx().inspect("f2", f2);
    Float f3(-2.25_x, precision);
    this->ctx().inspect("f3", f3);
    Float f4(1.25_x, precision);
    this->ctx().inspect("f4", f4);

    // Test comparison of two equal numbers
    ARIADNE_TESTING_EXPECT_EQUAL(f1, f4);
    ARIADNE_TESTING_PROVE(!(f1 != f4));
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(f1, f4);
    ARIADNE_TESTING_PROVE(!(f1 > f4));
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, f4);
    ARIADNE_TESTING_PROVE(!(f1 < f4));

    // Test comparison of two different numbers
    ARIADNE_TESTING_PROVE(!(f1 == f2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, f2);
    ARIADNE_TESTING_PROVE(!(f1 <= f2));
    ARIADNE_TESTING_EXPECT_GREATER(f1, f2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, f2);
    ARIADNE_TESTING_PROVE(!(f1 < f2));

    // Test comparison of two negative numbers
    ARIADNE_TESTING_PROVE(!(f2 == f3));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f2, f3);
    ARIADNE_TESTING_PROVE(!(f2 <= f3));
    ARIADNE_TESTING_EXPECT_GREATER(f2, f3);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f2, f3);
    ARIADNE_TESTING_PROVE(!(f2 < f3));

    // Test comparison with in int
    Int i2 = 1;
    ARIADNE_TESTING_PROVE(!(f1 == i2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, i2);
    ARIADNE_TESTING_PROVE(!(f1 <= i2));
    ARIADNE_TESTING_EXPECT_GREATER(f1, i2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, i2);
    ARIADNE_TESTING_PROVE(!(f1 < i2));

    Int i1 = 1;
    ARIADNE_TESTING_PROVE(!(i1 == f2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(i1, f2);
    ARIADNE_TESTING_PROVE(!(i1 <= f2));
    ARIADNE_TESTING_EXPECT_GREATER(i1, f2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(i1, f2);
    ARIADNE_TESTING_PROVE(!(i1 < f2));

    // Test comparison with a double
    ExactDouble x2 = 1.0_x;
    ARIADNE_TESTING_PROVE(!(f1 == x2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, x2);
    ARIADNE_TESTING_PROVE(!(f1 <= x2));
    ARIADNE_TESTING_EXPECT_GREATER(f1, x2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, x2);
    ARIADNE_TESTING_PROVE(!(f1 < x2));

    ExactDouble x1 = 1.0_x;
    ARIADNE_TESTING_PROVE(!(x1 == f2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(x1, f2);
    ARIADNE_TESTING_PROVE(!(x1 <= f2));
    ARIADNE_TESTING_EXPECT_GREATER(x1, f2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(x1, f2);
    ARIADNE_TESTING_PROVE(!(x1 < f2));

    // Test comparison with an integer
    Integer z0(-3);
    this->ctx().inspect("z0", z0);
    ARIADNE_TESTING_PROVE(!(f1 == z0));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, z0);
    ARIADNE_TESTING_PROVE(!(f1 <= z0));
    ARIADNE_TESTING_EXPECT_GREATER(f1, z0);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, z0);
    ARIADNE_TESTING_PROVE(!(f1 < z0));
    ARIADNE_TESTING_PROVE(!(z0 == f1));
    ARIADNE_TESTING_EXPECT_LESS(z0, f1);

    // Test comparison with a dyadic
    Dyadic w2(-5, 2u);
    this->ctx().inspect("w2", w2);
    ARIADNE_TESTING_PROVE(!(f1 == w2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, w2);
    ARIADNE_TESTING_PROVE(!(w2 == f1));
    ARIADNE_TESTING_EXPECT_LESS(w2, f1);
    ARIADNE_TESTING_PROVE(!(f1 <= w2));
    ARIADNE_TESTING_EXPECT_GREATER(f1, w2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, w2);
    ARIADNE_TESTING_PROVE(!(f1 < w2));
    ARIADNE_TESTING_EXPECT_EQUAL(f2, w2);
    ARIADNE_TESTING_PROVE(!(f2 != w2));

    // Test comparison with a rational
    Rational q2(-5, 4);
    this->ctx().inspect("q2", q2);
    ARIADNE_TESTING_PROVE(!(f1 == q2));
    ARIADNE_TESTING_EXPECT_NOT_EQUAL(f1, q2);
    ARIADNE_TESTING_PROVE(!(f1 <= q2));
    ARIADNE_TESTING_EXPECT_GREATER(f1, q2);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f1, q2);
    ARIADNE_TESTING_PROVE(!(f1 < q2));
    ARIADNE_TESTING_EXPECT_EQUAL(f2, q2);
    ARIADNE_TESTING_PROVE(!(f2 != q2));

    if constexpr (Same<PR, MultiplePrecision>) {
        // Exercise the public Rational-left comparison API in all three
        // ordered outcomes, not merely the FloatMP-left overloads.
        const Rational equal(-5, 4);
        const Rational lower(-9, 4);
        const Rational higher(5, 4);

        ARIADNE_TESTING_EXPECT_EQUAL(equal, f2);
        ARIADNE_TESTING_PROVE(!(equal != f2));
        ARIADNE_TESTING_PROVE(!(equal < f2));
        ARIADNE_TESTING_PROVE(!(equal > f2));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(equal, f2);
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(equal, f2);

        ARIADNE_TESTING_PROVE(!(lower == f2));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(lower, f2);
        ARIADNE_TESTING_EXPECT_LESS(lower, f2);
        ARIADNE_TESTING_PROVE(!(lower > f2));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(lower, f2);
        ARIADNE_TESTING_PROVE(!(lower >= f2));

        ARIADNE_TESTING_PROVE(!(higher == f2));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(higher, f2);
        ARIADNE_TESTING_PROVE(!(higher < f2));
        ARIADNE_TESTING_EXPECT_GREATER(higher, f2);
        ARIADNE_TESTING_PROVE(!(higher <= f2));
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(higher, f2);

        // Both directions must reject unordered operands before trying
        // to materialize a nonfinite Rational from the FloatMP value.
        const FloatMP ap_nan = FloatMP::nan(precision);
        const Rational rational_nan = Rational::nan();
        ARIADNE_TESTING_PROVE(cmp(equal, ap_nan) == Comparison::INCOMPARABLE);
        ARIADNE_TESTING_PROVE(cmp(rational_nan, f2) == Comparison::INCOMPARABLE);
        ARIADNE_TESTING_PROVE(cmp(ap_nan, equal) == Comparison::INCOMPARABLE);
        ARIADNE_TESTING_PROVE(cmp(f2, rational_nan) == Comparison::INCOMPARABLE);

        // Compare FloatMP and FloatDP directly in both operand orders.
        // -1.25 and the two neighbors used below are exactly representable
        // by both backends, so expected order does not depend on rounding.
        const FloatDP dp_equal(-1.25_x, dp);
        const FloatDP dp_lower(-2.25_x, dp);
        const FloatDP dp_higher(1.25_x, dp);

        // FloatMP on the left: equal, less, greater.
        ARIADNE_TESTING_EXPECT_EQUAL(f2, dp_equal);
        ARIADNE_TESTING_PROVE(!(f2 != dp_equal));
        ARIADNE_TESTING_PROVE(!(f2 < dp_equal));
        ARIADNE_TESTING_PROVE(!(f2 > dp_equal));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(f2, dp_equal);
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f2, dp_equal);

        ARIADNE_TESTING_PROVE(!(f2 == dp_lower));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(f2, dp_lower);
        ARIADNE_TESTING_PROVE(!(f2 < dp_lower));
        ARIADNE_TESTING_EXPECT_GREATER(f2, dp_lower);
        ARIADNE_TESTING_PROVE(!(f2 <= dp_lower));
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(f2, dp_lower);

        ARIADNE_TESTING_PROVE(!(f2 == dp_higher));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(f2, dp_higher);
        ARIADNE_TESTING_EXPECT_LESS(f2, dp_higher);
        ARIADNE_TESTING_PROVE(!(f2 > dp_higher));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(f2, dp_higher);
        ARIADNE_TESTING_PROVE(!(f2 >= dp_higher));

        // FloatDP on the left: exercise the distinct mixed overloads.
        ARIADNE_TESTING_EXPECT_EQUAL(dp_equal, f2);
        ARIADNE_TESTING_PROVE(!(dp_equal != f2));
        ARIADNE_TESTING_PROVE(!(dp_equal < f2));
        ARIADNE_TESTING_PROVE(!(dp_equal > f2));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(dp_equal, f2);
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(dp_equal, f2);

        ARIADNE_TESTING_PROVE(!(dp_lower == f2));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(dp_lower, f2);
        ARIADNE_TESTING_EXPECT_LESS(dp_lower, f2);
        ARIADNE_TESTING_PROVE(!(dp_lower > f2));
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(dp_lower, f2);
        ARIADNE_TESTING_PROVE(!(dp_lower >= f2));

        ARIADNE_TESTING_PROVE(!(dp_higher == f2));
        ARIADNE_TESTING_EXPECT_NOT_EQUAL(dp_higher, f2);
        ARIADNE_TESTING_PROVE(!(dp_higher < f2));
        ARIADNE_TESTING_EXPECT_GREATER(dp_higher, f2);
        ARIADNE_TESTING_PROVE(!(dp_higher <= f2));
        ARIADNE_TESTING_EXPECT_GREATER_EQUAL(dp_higher, f2);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_rounding_mode() {
    Float three(3, precision);
    Float third_down(precision), third_near(precision), third_up(precision), third_rnd(precision);

    Float::set_rounding_mode(downward);
    third_up = rec(up, three);
    third_rnd = rec(rounded, three);
    if (third_rnd == third_up) {
        this->ctx().note("Performing upward-rounded operation changes rounding mode for future operations.");
    } else {
        this->ctx().note("Performing upward-rounded operation preserves rounding mode for future operations.");
    }

    Float::set_rounding_mode(upward);
    third_down = rec(down, three);
    third_rnd = rec(rounded, three);
    if (third_rnd == third_down) {
        this->ctx().note("Performing downward-rounded operation changes rounding mode for future operations.");
    } else {
        this->ctx().note("Performing downward-rounded operation preserves rounding mode for future operations.");
    }

    third_near = rec(near, three);
    if (third_near == third_down) {
        Float::set_rounding_mode(upward);
    } else {
        Float::set_rounding_mode(downward);
    }
    third_near = rec(near, three);
    third_rnd = rec(rounded, three);
    if (third_rnd == third_near) {
        this->ctx().note("Performing to-nearest-rounded operation changes rounding mode for future operations.");
    } else {
        this->ctx().note("Performing to-nearest-rounded operation preserves rounding mode for future operations.");
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_rounding_session() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;

    using RoundingModeType = typename Float::RoundingModeType;

    const RoundingModeType original = Float::get_rounding_mode();
    const RoundingModeType down_mode = static_cast<RoundingModeType>(down);
    const RoundingModeType near_mode = static_cast<RoundingModeType>(near);
    const RoundingModeType up_mode = static_cast<RoundingModeType>(up);

    const Float one(1, precision);
    const Float three(3, precision);
    const Float third_near = div(near, one, three);
    const Float third_up = div(up, one, three);
    const Float third_down = div(down, one, three);

    Float::set_rounding_mode(down_mode);
    {
        RoundingSession<Float> session;
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == down_mode);

        CurrentRoundingMode current = session.set(near);
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == near_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, one, three), third_near);

        current = session.set(near);
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == near_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, one, three), third_near);

        current = session.set(up);
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == up_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, one, three), third_up);
    }
    ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == down_mode);

    {
        RoundingSession<Float> session;
        CurrentRoundingMode current = session.set(down);
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == down_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(div(current, one, three), third_down);
    }
    ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == down_mode);

    {
        RoundingSession<Float> outer;
        outer.set(up);
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == up_mode);
        {
            RoundingSession<Float> inner;
            inner.set(near);
            ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == near_mode);
        }
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == up_mode);
    }
    ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == down_mode);

    Float::set_rounding_mode(original);
}

template<>
Void TestFloatRounding<DoublePrecision>::test_directed_residuals() {
    // D7: compare every public directed result against the independent
    // current-hardware-rounding adapter (not the certified path).
    const auto original = FloatDP::get_rounding_mode();
    const std::array<double, 15> boundaries = {
        0.0, -0.0, 1.0, -1.0, 0.5, -0.5,
        2.0, -2.0, 0x1p-400, 0x1p-450, 0x1p400,
        std::numeric_limits<double>::min(),
        std::numeric_limits<double>::denorm_min(),
        std::numeric_limits<double>::max(),
        -std::numeric_limits<double>::max()};
    std::uint64_t state = 0x9e3779b97f4a7c15ull;
    auto next = [&]() -> double {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        const std::uint64_t value = state * 2685821657736338717ull;
        const double mantissa = 0.5 + double(value >> 11) * 0x1p-54;
        return std::ldexp((value & 1u) ? -mantissa : mantissa,
                          static_cast<int>((value >> 5) % 1801u) - 900);
    };
    auto bits = [](FloatDP x) { return std::bit_cast<std::uint64_t>(x.get_d()); };
    for (const auto ambient: {FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD}) {
        FloatDP::set_rounding_mode(ambient);
        for (const auto requested: {FloatDP::ROUND_DOWNWARD, FloatDP::ROUND_UPWARD}) {
            for (unsigned index = 0; index < 800u; ++index) {
                const double a = index < boundaries.size() ? boundaries[index] : next();
                const double b = index < boundaries.size() ? boundaries[(index + 7u) % boundaries.size()] : next();
                const double c = index < boundaries.size() ? boundaries[(index + 11u) % boundaries.size()] : next();
                const FloatDP x(ExactDouble(a), precision);
                const FloatDP y(ExactDouble(b), precision);
                const FloatDP z(ExactDouble(c), precision);
                const FloatDP positive(ExactDouble(std::fabs(a)), precision);
                const FloatDP actual_add = add(requested, x, y);
                const FloatDP actual_sub = sub(requested, x, y);
                const FloatDP actual_mul = mul(requested, x, y);
                const FloatDP actual_div = div(requested, x, y);
                const FloatDP actual_fma = fma(requested, x, y, z);
                const FloatDP actual_sqrt = sqrt(requested, positive);
                const FloatDP actual_pow = pow(requested, positive, Nat(7u));
                ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), ambient);
                RoundingSession<FloatDP> reference_rounding;
                const CurrentRoundingMode current = reference_rounding.set(requested);
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_add), bits(add(current, x, y)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_sub), bits(sub(current, x, y)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_mul), bits(mul(current, x, y)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_div), bits(div(current, x, y)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_fma), bits(fma(current, x, y, z)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_sqrt), bits(sqrt(current, positive)));
                ARIADNE_TESTING_EXPECT_EQUAL(bits(actual_pow), bits(pow(current, positive, Nat(7u))));
            }
        }
    }
    // D10: the unchanged 32 rational benchmark inputs check that
    // both pow7 directions match the direct hardware-rounding path.
    FloatDP::set_rounding_to_nearest();
    const Integer pow_base = pow(Integer(2), Nat(53u));
    for (unsigned index = 0u; index < 32u; ++index) {
        const Rational source(
            pow_base + Integer(13u + 2u * index),
            2 * pow_base + Integer(17u + 3u * index));
        const Rational companion(
            pow_base + Integer(31u + 5u * index),
            3 * pow_base + Integer(19u + 7u * index));
        const FloatDP input(source, FloatDP::ROUND_TO_NEAREST, dp);
        const FloatDP other(companion, FloatDP::ROUND_TO_NEAREST, dp);
        for (auto requested: {FloatDP::ROUND_DOWNWARD,
                              FloatDP::ROUND_UPWARD}) {
            const FloatDP got_mul = mul(requested, input, other);
            const FloatDP got_div = div(requested, input, other);
            const FloatDP got_fma = fma(requested, input, other, input);
            const FloatDP got_pow = pow(requested, input, Nat(7u));
            // D12: exercise FMA3 repeated squaring beyond the fixed
            // benchmark exponent, including zero and the fast-path limit.
            const std::array<Nat, 7u> degrees = {
                Nat(0u), Nat(1u), Nat(2u), Nat(3u), Nat(8u), Nat(15u), Nat(16u)};
            std::array<std::uint64_t, 7u> observed_powers{};
            for (std::size_t degree_index = 0u;
                 degree_index < degrees.size(); ++degree_index) {
                observed_powers[degree_index] =
                    bits(pow(requested, input, degrees[degree_index]));
            }
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), static_cast<FloatDP::RoundingModeType>(FloatDP::ROUND_TO_NEAREST));
            RoundingSession<FloatDP> reference;
            const CurrentRoundingMode current = reference.set(requested);
            ARIADNE_TESTING_EXPECT_EQUAL(bits(got_mul), bits(mul(current, input, other)));
            ARIADNE_TESTING_EXPECT_EQUAL(bits(got_div), bits(div(current, input, other)));
            ARIADNE_TESTING_EXPECT_EQUAL(bits(got_fma), bits(fma(current, input, other, input)));
            ARIADNE_TESTING_EXPECT_EQUAL(bits(got_pow), bits(pow(current, input, Nat(7u))));
            for (std::size_t degree_index = 0u;
                 degree_index < degrees.size(); ++degree_index) {
                ARIADNE_TESTING_EXPECT_EQUAL(observed_powers[degree_index], bits(pow(current, input, degrees[degree_index])));
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), static_cast<FloatDP::RoundingModeType>(FloatDP::ROUND_TO_NEAREST));
    }
    // D13: exercise the degree-seven specialisation at finite and
    // extreme magnitudes. Failed certification must reproduce the
    // unchanged hardware-rounding fallback exactly, including overflow.
    FloatDP::set_rounding_to_nearest();
    const std::array<double, 13u> power_seven_edges = {
        {0.0, -0.0, -1.0, 1.0, 0.5, 2.0, 0x1p-400, 0x1p-200,
         0x1p-70, 0x1p-10, 0x1p10, 0x1p70, 0x1p400}
    };
    for (double source_value: power_seven_edges) {
        const FloatDP edge(ExactDouble(source_value), dp);
        for (auto requested: {FloatDP::ROUND_DOWNWARD,
                              FloatDP::ROUND_UPWARD}) {
            const FloatDP obtained = pow(requested, edge, Nat(7u));
            ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), static_cast<FloatDP::RoundingModeType>(FloatDP::ROUND_TO_NEAREST));
            RoundingSession<FloatDP> reference;
            const CurrentRoundingMode current = reference.set(requested);
            const FloatDP expected = pow(current, edge, Nat(7u));
            ARIADNE_TESTING_EXPECT_EQUAL(bits(obtained), bits(expected));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(FloatDP::get_rounding_mode(), static_cast<FloatDP::RoundingModeType>(FloatDP::ROUND_TO_NEAREST));
    }
    FloatDP::set_rounding_mode(original);
}

template<class PR>
Void TestFloatRounding<PR>::test_directed_residuals() {
}

template<>
Void TestFloatRounding<DoublePrecision>::test_double_rounding() {
    volatile double one = 1;
    volatile double two_value = 2;
    volatile double three = 3;
    volatile double five = 5;
    const double onethirddown = 0.33333333333333331483;
    const double onethirdup = 0.33333333333333337034;
    const double onethirdchop = 0.33333333333333331483;
    const double onethirdnearest = 0.33333333333333331483;
    const double twofifthsdown = 0.39999999999999996669;
    const double twofifthsup = 0.40000000000000002220;
    const double twofifthschop = 0.39999999999999996669;
    const double twofifthsnearest = 0.40000000000000002220;

    Ariadne::set_builtin_rounding_mode(downward);
    double onethirdrounddown = one / three;
    ARIADNE_TESTING_EXPECT_EQUAL(onethirdrounddown, onethirddown);
    Ariadne::set_builtin_rounding_mode(upward);
    double onethirdroundup = one / three;
    ARIADNE_TESTING_EXPECT_EQUAL(onethirdroundup, onethirdup);
    Ariadne::set_builtin_rounding_mode(toward_zero);
    double onethirdroundchop = one / three;
    ARIADNE_TESTING_EXPECT_EQUAL(onethirdroundchop, onethirdchop);
    Ariadne::set_builtin_rounding_mode(to_nearest);
    double onethirdroundnearest = one / three;
    ARIADNE_TESTING_EXPECT_EQUAL(onethirdroundnearest, onethirdnearest);

    Ariadne::set_builtin_rounding_downward();
    double twofifthsrounddown = two_value / five;
    ARIADNE_TESTING_EXPECT_EQUAL(twofifthsrounddown, twofifthsdown);
    Ariadne::set_builtin_rounding_upward();
    double twofifthsroundup = two_value / five;
    ARIADNE_TESTING_EXPECT_EQUAL(twofifthsroundup, twofifthsup);
    Ariadne::set_builtin_rounding_toward_zero();
    double twofifthsroundchop = two_value / five;
    ARIADNE_TESTING_EXPECT_EQUAL(twofifthsroundchop, twofifthschop);
    Ariadne::set_builtin_rounding_to_nearest();
    double twofifthsroundnearest = two_value / five;
    ARIADNE_TESTING_EXPECT_EQUAL(twofifthsroundnearest, twofifthsnearest);
}

template<class PR>
Void TestFloatRounding<PR>::test_double_rounding() {
}

template<class PR>
Void TestFloatRounding<PR>::test_short_add_sub_window() {
    // All exact reference values are computed as Rationals of the actual
    // stored operands, then independently rounded by the ratio constructor.
    // Include mixed-width inputs and in-place operations, which retain the
    // destination precision instead of selecting the smaller precision.
    const std::array<std::pair<unsigned, unsigned>, 10u> widths{
        {{2u, 2u}, {7u, 7u}, {24u, 24u}, {53u, 53u}, {64u, 64u}, {2u, 64u}, {64u, 2u}, {53u, 64u}, {64u, 53u}, {64u, 65u}}
    };
    for (const auto& pair: widths) {
        const MultiplePrecision ph(pair.first), pl(pair.second);
        const MultiplePrecision pr(std::min(pair.first, pair.second));
        const Integer leading_high = pow(Integer(2), Nat(pair.first - 1u));
        const Integer leading_low = pow(Integer(2), Nat(pair.second - 1u));
        const std::array<FloatMP, 3u> highs{
            FloatMP(leading_high, ph), FloatMP(leading_high + Integer(1), ph),
            FloatMP(leading_high + leading_high - Integer(1), ph)};
        const std::array<FloatMP, 2u> lows{
            FloatMP(leading_low, pl), FloatMP(leading_low + leading_low - Integer(1), pl)};
        // The shifted low operand has exactly this stored exponent gap.
        // Include each limb boundary, both sides of the sticky cutoff,
        // and large gaps. Public and in-place destinations can differ.
        const unsigned edge = pair.second + 3u;
        const unsigned widened_edge = edge + (pair.second > pair.first ? pair.second - pair.first : 0u);
        for (unsigned gap: {0u, 1u, 63u, 64u, 65u, 127u, 128u, 129u, 160u, 1024u,
                            edge - 1u, edge, edge + 1u, widened_edge - 1u, widened_edge, widened_edge + 1u}) {
            for (const auto& high: highs) {
                for (const auto& low: lows) {
                    const FloatMP shifted = shft(low, -static_cast<Int>(gap));
                    for (bool negative: {false, true}) {
                        const FloatMP a = negative ? -high : high;
                        const FloatMP b = negative ? -shifted : shifted;
                        const Rational x = static_cast<Rational>(a), y = static_cast<Rational>(b);
                        for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                         FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                            const auto check = [&](const FloatMP& actual, const Rational& exact, MultiplePrecision target) {
                                ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), target);
                                ARIADNE_TESTING_EXPECT_EQUAL(actual, FloatMP(exact, mode, target));
                                if (exact == Rational(0))
                                    ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), mode == FloatMP::ROUND_DOWNWARD);
                            };
                            check(add(mode, a, b), x + y, pr);
                            check(sub(mode, a, b), x - y, pr);
                            check(sub(mode, b, a), y - x, pr);
                            check(add(mode, a, -b), x - y, pr);
                            FloatMP destination(b);
                            isub(mode, destination, a);
                            check(destination, y - x, pl);
                            destination = a;
                            iadd(mode, destination, b);
                            check(destination, x + y, ph);
                        }
                    }
                }
            }
        }
    }

    // Test the full native exponent gap without exporting enormous
    // rationals, including the directed overflow at the largest value.
    for (unsigned bits: {2u, 53u, 64u}) {
        const MultiplePrecision pr(bits);
        const FloatMP largest = FloatMP::max(pr);
        const FloatMP smallest = FloatMP::min(pr);
        ARIADNE_TESTING_PROVE(add(near, largest, smallest) == largest);
        ARIADNE_TESTING_PROVE(add(down, largest, smallest) == largest);
        ARIADNE_TESTING_PROVE(is_inf(add(up, largest, smallest)));
        ARIADNE_TESTING_PROVE(sub(down, largest, smallest) == next(down, largest));
        ARIADNE_TESTING_PROVE(sub(up, largest, smallest) == largest);
        ARIADNE_TESTING_PROVE(add(up, -largest, smallest) == next(up, -largest));
        ARIADNE_TESTING_PROVE(is_inf(sub(down, -largest, smallest)));
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_short_fma_window() {
    // All reference results use exact Rational arithmetic before a single
    // independent destination conversion. Test both product/addend scale
    // orderings, the one/two-limb product boundary and mixed precisions.
    const std::array<std::array<unsigned, 3u>, 16u> widths{
        {{2u, 2u, 2u}, {24u, 24u, 24u}, {53u, 53u, 53u}, {64u, 64u, 64u}, {32u, 33u, 64u}, {2u, 64u, 53u}, {64u, 53u, 2u}, {53u, 64u, 64u}, {64u, 65u, 53u}, {65u, 65u, 65u}, {127u, 127u, 127u}, {128u, 128u, 128u}, {65u, 128u, 127u}, {128u, 65u, 128u}, {128u, 128u, 65u}, {128u, 129u, 128u}}
    };
    for (const auto& w: widths) {
        const MultiplePrecision pa(w[0]), pb(w[1]), pc(w[2]);
        const MultiplePrecision pr(std::min({w[0], w[1], w[2]}));
        const Integer ha = pow(Integer(2), Nat(w[0] - 1u));
        const Integer hb = pow(Integer(2), Nat(w[1] - 1u));
        const Integer hc = pow(Integer(2), Nat(w[2] - 1u));
        const std::array<FloatMP, 2u> as{FloatMP(ha, pa), FloatMP(ha + ha - Integer(1), pa)};
        const std::array<FloatMP, 2u> bs{FloatMP(hb, pb), FloatMP(hb + hb - Integer(1), pb)};
        const std::array<FloatMP, 2u> cs{FloatMP(hc, pc), FloatMP(hc + hc - Integer(1), pc)};
        const Int cancellation = static_cast<Int>(w[0] + w[1]) - static_cast<Int>(w[2]) - 1;
        for (const auto& a0: as) {
            for (const auto& b: bs) {
                for (const auto& c0: cs) {
                    const Int product_width = static_cast<Int>(mul(a0.significand(), b.significand()).bit_length());
                    const Int p = static_cast<Int>(pr.bits());
                    const Int product_edge = static_cast<Int>(w[2]) + std::max<Int>(0, p - product_width) + 3;
                    const Int addend_edge = product_width + std::max<Int>(0, p - static_cast<Int>(w[2])) + 3;
                    for (Int shift: {Int(-1024), Int(-128), Int(-64), Int(-1), Int(0), Int(1),
                                     Int(63), Int(64), Int(65), Int(128), Int(129), Int(1024),
                                     cancellation - 1, cancellation, cancellation + 1,
                                     -product_edge - 1, -product_edge, -product_edge + 1,
                                     addend_edge - 1, addend_edge, addend_edge + 1}) {
                        const FloatMP shifted = shft(c0, shift);
                        for (bool product_negative: {false, true}) {
                            const FloatMP a = product_negative ? -a0 : a0;
                            const Rational product = static_cast<Rational>(a) * static_cast<Rational>(b);
                            for (bool addend_negative: {false, true}) {
                                const FloatMP c = addend_negative ? -shifted : shifted;
                                const Rational exact = product + static_cast<Rational>(c);
                                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                                    const FloatMP actual = fma(mode, a, b, c);
                                    ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), pr);
                                    ARIADNE_TESTING_EXPECT_EQUAL(actual, FloatMP(exact, mode, pr));
                                    if (exact == Rational(0))
                                        ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), mode == FloatMP::ROUND_DOWNWARD);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // Coincident scales: a one-word product padded to two limbs must
    // still support carry into the next word, reversed difference and
    // exact signed-zero cancellation. A full two-word product exercises
    // carry and borrow between its low and high limbs.
    const MultiplePrecision p32(32u), p33(33u), p64(64u);
    const Integer radix = pow(Integer(2), Nat(32u));
    const FloatMP max_word(radix * radix - Integer(1), p64);
    const FloatMP leading_word(pow(Integer(2), Nat(63u)), p64);
    const std::array<std::pair<FloatMP, FloatMP>, 3u> factors{
        {{FloatMP(radix - Integer(1), p32), FloatMP(radix + Integer(1), p33)},
         {FloatMP(2, MultiplePrecision(2u)), FloatMP(2, MultiplePrecision(2u))},
         {max_word, max_word}}
    };
    for (const auto& pair: factors) {
        const auto& a = pair.first;
        const auto& b = pair.second;
        const MultiplePrecision pr(std::min(a.precision().bits(), b.precision().bits()));
        for (const FloatMP& signed_a: {a, -a}) {
            for (const FloatMP& c: {max_word, -max_word, leading_word, -leading_word}) {
                ARIADNE_TESTING_PROVE(signed_a.exponent() + b.exponent() == c.exponent());
                const Rational exact = static_cast<Rational>(signed_a) *
                                           static_cast<Rational>(b) +
                                       static_cast<Rational>(c);
                for (auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                 FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                    const FloatMP actual = fma(mode, signed_a, b, c);
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), pr);
                    ARIADNE_TESTING_EXPECT_EQUAL(actual, FloatMP(exact, mode, pr));
                    if (exact == Rational(0))
                        ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), mode == FloatMP::ROUND_DOWNWARD);
                }
            }
        }
    }

    // Both exponent-extreme directions without constructing a huge Rational.
    for (unsigned bits: {2u, 53u, 64u, 65u, 128u, 129u}) {
        const MultiplePrecision pr(bits);
        const FloatMP one(1, pr), largest = FloatMP::max(pr), smallest = FloatMP::min(pr);
        ARIADNE_TESTING_PROVE(fma(near, largest, one, smallest) == largest);
        ARIADNE_TESTING_PROVE(is_inf(fma(up, largest, one, smallest)));
        ARIADNE_TESTING_PROVE(fma(down, largest, one, -smallest) == next(down, largest));
        // A product with finite scale and a tiny magnitude is dominated
        // by the addend; retain its signed sticky contribution.
        const FloatMP tiny = shft(one, Int(-1024));
        ARIADNE_TESTING_PROVE(fma(near, tiny, one, largest) == largest);
        ARIADNE_TESTING_PROVE(is_inf(fma(up, tiny, one, largest)));
        ARIADNE_TESTING_PROVE(fma(down, -tiny, one, largest) == next(down, largest));
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_coupled_product_rounding() {
    // The scalar directed results are the compatibility oracle; an
    // independent exact rational product checks the numerical contract
    // for finite ordinary operands. Compare zero signs and NaN kinds too.
    const auto check_same = [&](const FloatMP& actual, const FloatMP& expected) {
        ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), expected.precision());
        ARIADNE_TESTING_PROVE(actual.kind() == expected.kind());
        if (!expected.is_nan()) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual, expected);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
        }
    };
    const auto check = [&](const FloatMP& a, const FloatMP& b, bool ordinary) {
        const auto pr = min(a.precision(), b.precision());
        const FloatMP lo = mul(down, a, b), hi = mul(up, a, b), mid = mul(near, a, b);
        FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
        floatmp_mul_roundings(a, b, actual_lo, actual_hi, &actual_mid);
        check_same(actual_lo, lo);
        check_same(actual_hi, hi);
        check_same(actual_mid, mid);
        const auto bounds = mul(a, b);
        check_same(bounds.lower_raw(), lo);
        check_same(bounds.upper_raw(), hi);
        if (ordinary) {
            const Rational exact = static_cast<Rational>(a) * static_cast<Rational>(b);
            check_same(lo, FloatMP(exact, FloatMP::ROUND_DOWNWARD, pr));
            check_same(hi, FloatMP(exact, FloatMP::ROUND_UPWARD, pr));
            check_same(mid, FloatMP(exact, FloatMP::ROUND_TO_NEAREST, pr));
            const Ball<FloatMP, FloatMP> x(a), y(b);
            const auto product = mul(x, y);
            check_same(product.value_raw(), mid);
            const auto error_precision = product.error_raw().precision();
            check_same(product.error_raw(), FloatMP(hlf(sub(up, hi, lo)), up, error_precision));
        }
    };
    const std::array<std::pair<unsigned, unsigned>, 9u> widths{
        {{2u, 2u}, {24u, 24u}, {53u, 53u}, {64u, 64u}, {65u, 65u}, {128u, 128u}, {257u, 257u}, {53u, 128u}, {257u, 64u}}
    };
    for (const auto& pair: widths) {
        const MultiplePrecision pa(pair.first), pb(pair.second);
        const FloatMP a(Rational(7, 11), FloatMP::ROUND_TO_NEAREST, pa);
        const FloatMP b(Rational(13, 19), FloatMP::ROUND_TO_NEAREST, pb);
        const FloatMP one_a(1, pa), one_b(1, pb);
        const FloatMP dense_a(pow(Integer(2), Nat(pair.first)) - Integer(1), pa);
        const FloatMP dense_b(pow(Integer(2), Nat(pair.second)) - Integer(1), pb);
        for (const FloatMP& x: {a, -a, one_a, -one_a, dense_a, -dense_a}) {
            for (const FloatMP& y: {b, -b, one_b, -one_b, dense_b, -dense_b})
                check(x, y, true);
            const auto square = sqr(x);
            check_same(square.lower_raw(), sqr(down, x));
            check_same(square.upper_raw(), sqr(up, x));
        }
        const FloatMP za(0, pa), zb(0, pb), ia = FloatMP::inf(pa), ib = FloatMP::inf(pb);
        for (const FloatMP& x: {za, -za, ia, -ia, FloatMP::nan(pa), a}) {
            for (const FloatMP& y: {zb, -zb, ib, -ib, FloatMP::nan(pb), b})
                check(x, y, false);
        }
    }
    // At 64-bit output, the successor of one at 129 bits still affects
    // the upward product even though rounding the product to nearest gives exactly three.
    // Exercise the wide operand in both positions.
    const FloatMP three(3, MultiplePrecision(64_bits));
    const FloatMP above_one = next(up, FloatMP(1, MultiplePrecision(129_bits)));
    check(three, above_one, true);
    check(above_one, three, true);

    // A halfway product whose away-from-zero endpoint crosses the
    // maximal exponent. The truncating endpoint is still finite.
    const FloatMP edge = shft(FloatMP::max(MultiplePrecision(3u)), Int(-1));
    const FloatMP one(1, MultiplePrecision(2u));
    check(edge, one, false);
    check(-edge, one, false);
    ARIADNE_TESTING_PROVE(is_inf(mul(up, edge, one)));
    ARIADNE_TESTING_PROVE(is_inf(mul(down, -edge, one)));
}

template<class PR>
Void TestFloatRounding<PR>::test_coupled_ratio_rounding() {
    const auto check_same = [&](const FloatMP& actual, const FloatMP& expected) {
        ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), expected.precision());
        ARIADNE_TESTING_PROVE(actual.kind() == expected.kind());
        if (!expected.is_nan()) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual, expected);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
        }
    };
    const auto check = [&](const FloatMP& a, const FloatMP& b, bool ordinary) {
        const auto pr = min(a.precision(), b.precision());
        const FloatMP lo = div(down, a, b), hi = div(up, a, b), mid = div(near, a, b);
        FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
        floatmp_div_roundings(a, b, actual_lo, actual_hi, &actual_mid);
        check_same(actual_lo, lo);
        check_same(actual_hi, hi);
        check_same(actual_mid, mid);
        const auto interval = div(a, b);
        check_same(interval.lower_raw(), lo);
        check_same(interval.upper_raw(), hi);
        if (ordinary) {
            // Validate the directed enclosure and nearest choice with
            // exact rational distances, independently of ratio conversion.
            const Rational exact = static_cast<Rational>(a) / static_cast<Rational>(b);
            const Rational dl = exact - static_cast<Rational>(lo);
            const Rational du = static_cast<Rational>(hi) - exact;
            ARIADNE_TESTING_PROVE(dl >= Rational(0));
            ARIADNE_TESTING_PROVE(du >= Rational(0));
            if (lo != hi)
                ARIADNE_TESTING_EXPECT_EQUAL(next(up, lo), hi);
            check_same(div(FloatMP::ROUND_TOWARD_ZERO, a, b), exact < Rational(0) ? hi : lo);
            if (dl < du)
                check_same(mid, lo);
            else if (du < dl)
                check_same(mid, hi);
            else if (lo != hi)
                ARIADNE_TESTING_PROVE((mid.significand().limb(0u) & 1u) == 0u);
            const auto v = Operations<Ball<FloatMP, FloatMP>>::_div(a, b, pr);
            check_same(v.value_raw(), mid);
            check_same(v.error_raw(), FloatMP(hlf(sub(up, hi, lo)), up, pr));
        }
    };
    const std::array<std::pair<unsigned, unsigned>, 20u> widths{
        {{2u, 2u}, {24u, 24u}, {53u, 53u}, {64u, 64u}, {65u, 65u}, {128u, 128u}, {257u, 257u}, {53u, 128u}, {257u, 64u}, {3u, 64u}, {64u, 3u}, {64u, 65u}, {65u, 64u}, {128u, 53u}, {128u, 3u}, {3u, 128u}, {127u, 128u}, {128u, 129u}, {129u, 128u}, {256u, 256u}}
    };
    for (const auto& pair: widths) {
        const MultiplePrecision pa(pair.first), pb(pair.second);
        const FloatMP a(Rational(7, 11), FloatMP::ROUND_TO_NEAREST, pa);
        const FloatMP b(Rational(13, 19), FloatMP::ROUND_TO_NEAREST, pb);
        const FloatMP one_a(1, pa), one_b(1, pb);
        const FloatMP dense_a(pow(Integer(2), Nat(pair.first)) - Integer(1), pa);
        const FloatMP dense_b(pow(Integer(2), Nat(pair.second)) - Integer(1), pb);
        const FloatMP near_dense_b(pow(Integer(2), Nat(pair.second)) - Integer(2), pb);
        const FloatMP near_leading_b(pow(Integer(2), Nat(pair.second - 1u)) + Integer(1), pb);
        for (const FloatMP& x: {a, -a, one_a, -one_a, dense_a, -dense_a}) {
            for (const FloatMP& y: {b, -b, one_b, -one_b, dense_b, -dense_b,
                                    near_dense_b, -near_dense_b, near_leading_b, -near_leading_b})
                check(x, y, true);
            const auto reciprocal = rec(x);
            check_same(reciprocal.lower_raw(), rec(down, x));
            check_same(reciprocal.upper_raw(), rec(up, x));
        }
        const FloatMP za(0, pa), zb(0, pb), ia = FloatMP::inf(pa), ib = FloatMP::inf(pb);
        for (const FloatMP& x: {za, -za, ia, -ia, FloatMP::nan(pa), a}) {
            for (const FloatMP& y: {zb, -zb, ib, -ib, FloatMP::nan(pb), b})
                check(x, y, false);
            const auto reciprocal = rec(x);
            check_same(reciprocal.lower_raw(), rec(down, x));
            check_same(reciprocal.upper_raw(), rec(up, x));
        }
    }
    // An exact binary ratio with the destination width unchanged must
    // preserve the entire significand and adjust only sign and scale.
    // Cover both inline and heap storage, with no rational conversion.
    for (unsigned bits: {64u, 65u, 128u, 256u, 257u, 512u}) {
        const MultiplePrecision pr(bits);
        const FloatMP sparse(1, pr);
        const FloatMP dense(Integer::from_magnitude(FloatMP::max(pr).significand(), false), pr);
        for (const Int binary_shift: {Int(-129), Int(0), Int(129)}) {
            const auto binary = shft(FloatMP(1, pr), binary_shift);
            for (const auto& source: {sparse, -sparse, dense, -dense}) {
                for (bool negative_denominator: {false, true}) {
                    const auto divisor_value = negative_denominator ? -binary : binary;
                    const auto expected = shft(negative_denominator ? -source : source, -binary_shift);
                    const auto require_exact = [&](const FloatMP& actual) {
                        check_same(actual, expected);
                        ARIADNE_TESTING_EXPECT_EQUAL(actual.exponent(), expected.exponent());
                        ARIADNE_TESTING_PROVE(compare(actual.significand(), expected.significand()) == 0);
                    };
                    for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                           FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO})
                        require_exact(div(mode, source, divisor_value));
                    FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
                    floatmp_div_roundings(source, divisor_value, actual_lo, actual_hi, &actual_mid);
                    require_exact(actual_lo);
                    require_exact(actual_hi);
                    require_exact(actual_mid);
                }
            }
        }
    }
    // The exact-width binary shortcut must retain the existing checked
    // scale contract. Choose the upper-edge source so that even the
    // intermediate exponent subtraction by a normalized one fits.
    // At the lower edge, division by two must still reject an exponent
    // outside the native range, in scalar and coupled rounding alike.
    for (unsigned bits: {64u, 65u, 128u, 256u, 257u, 512u}) {
        const MultiplePrecision pr(bits);
        const FloatMP unit(1, pr), two(2, pr);
        const auto lower_edge = FloatMP::min(pr);
        const auto upper_edge = shft(FloatMP::max(pr), -static_cast<Int>(bits - 1u));
        for (const auto& source: {lower_edge, -lower_edge, upper_edge, -upper_edge}) {
            for (const auto& denominator: {unit, -unit}) {
                const auto expected = denominator.negative() ? -source : source;
                const auto require_exact = [&](const FloatMP& actual) {
                    ARIADNE_TESTING_PROVE(actual.is_finite() && !actual.is_zero());
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), pr);
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.exponent(), expected.exponent());
                    ARIADNE_TESTING_PROVE(compare(actual.significand(), expected.significand()) == 0);
                };
                for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                       FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO})
                    require_exact(div(mode, source, denominator));
                FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
                floatmp_div_roundings(source, denominator, actual_lo, actual_hi, &actual_mid);
                require_exact(actual_lo);
                require_exact(actual_hi);
                require_exact(actual_mid);
                floatmp_div_roundings(source, denominator, actual_lo, actual_hi, nullptr);
                require_exact(actual_lo);
                require_exact(actual_hi);
            }
        }
        const auto expect_overflow = [](auto evaluate) {
            try {
                evaluate();
            } catch (const std::overflow_error&) {
                return;
            }
            throw std::runtime_error("exact binary ratio lost checked exponent overflow");
        };
        for (const auto& source: {lower_edge, -lower_edge}) {
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO})
                expect_overflow([&] { (void)div(mode, source, two); });
            FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
            expect_overflow([&] {
                floatmp_div_roundings(source, two, actual_lo, actual_hi, &actual_mid);
            });
        }
    }
    // Binary denominator and halfway quotient at the maximal exponent.
    const FloatMP edge = shft(FloatMP::max(MultiplePrecision(3u)), Int(-1));
    const FloatMP one(1, MultiplePrecision(2u));
    check(edge, one, false);
    check(-edge, one, false);
    ARIADNE_TESTING_PROVE(is_inf(div(up, edge, one)));
    ARIADNE_TESTING_PROVE(is_inf(div(down, -edge, one)));
}

template<class PR>
Void TestFloatRounding<PR>::test_coupled_sum_rounding() {
    const auto check_same = [&](const FloatMP& actual, const FloatMP& expected) {
        ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), expected.precision());
        ARIADNE_TESTING_PROVE(actual.kind() == expected.kind());
        if (!expected.is_nan()) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual, expected);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.negative(), expected.negative());
        }
    };
    const auto check = [&](const FloatMP& a, const FloatMP& b, bool ordinary) {
        const auto pr = min(a.precision(), b.precision());
        for (bool subtract: {false, true}) {
            const FloatMP lo = subtract ? sub(down, a, b) : add(down, a, b);
            const FloatMP hi = subtract ? sub(up, a, b) : add(up, a, b);
            const FloatMP mid = subtract ? sub(near, a, b) : add(near, a, b);
            FloatMP actual_lo(pr), actual_hi(pr), actual_mid(pr);
            floatmp_add_sub_roundings(a, b, subtract, actual_lo, actual_hi, &actual_mid);
            check_same(actual_lo, lo);
            check_same(actual_hi, hi);
            check_same(actual_mid, mid);
            const auto interval = subtract ? sub(a, b) : add(a, b);
            check_same(interval.lower_raw(), lo);
            check_same(interval.upper_raw(), hi);
            if (ordinary) {
                const Rational exact = subtract ? static_cast<Rational>(a) - static_cast<Rational>(b)
                                                : static_cast<Rational>(a) + static_cast<Rational>(b);
                // Rational has no signed zero. Compare numerical values
                // independently, and compare the sign with scalar above.
                ARIADNE_TESTING_EXPECT_EQUAL(lo, FloatMP(exact, FloatMP::ROUND_DOWNWARD, pr));
                ARIADNE_TESTING_EXPECT_EQUAL(hi, FloatMP(exact, FloatMP::ROUND_UPWARD, pr));
                ARIADNE_TESTING_EXPECT_EQUAL(mid, FloatMP(exact, FloatMP::ROUND_TO_NEAREST, pr));
                using V = Ball<FloatMP, FloatMP>;
                if (a.precision() == b.precision()) {
                    const V x(a), y(b);
                    const auto value = subtract ? sub(x, y) : add(x, y);
                    check_same(value.value_raw(), mid);
                    check_same(value.error_raw(), FloatMP(hlf(sub(up, hi, lo)), up, pr));
                }
                const auto point = subtract ? Operations<V>::_sub(a, b, pr) : Operations<V>::_add(a, b, pr);
                check_same(point.value_raw(), mid);
                check_same(point.error_raw(), FloatMP(hlf(sub(up, hi, lo)), up, pr));
            }
        }
    };
    const std::array<std::pair<unsigned, unsigned>, 12u> widths{
        {{2u, 2u}, {24u, 24u}, {53u, 53u}, {64u, 64u}, {65u, 65u}, {128u, 128u}, {257u, 257u}, {53u, 128u}, {257u, 64u}, {3u, 64u}, {64u, 3u}, {128u, 53u}}
    };
    for (const auto& pair: widths) {
        const MultiplePrecision pa(pair.first), pb(pair.second);
        const FloatMP a(pow(Integer(2), Nat(pair.first)) - Integer(1), pa);
        const FloatMP b(pow(Integer(2), Nat(pair.second - 1u)), pb);
        for (Int gap: {Int(-1024), Int(-129), Int(-64), Int(-1), Int(0), Int(1),
                       Int(63), Int(64), Int(65), Int(128), Int(129), Int(1024)}) {
            const FloatMP shifted = shft(b, gap);
            for (const FloatMP& x: {a, -a})
                for (const FloatMP& y: {shifted, -shifted})
                    check(x, y, true);
        }
        const FloatMP za(0, pa), zb(0, pb), ia = FloatMP::inf(pa), ib = FloatMP::inf(pb);
        const FloatMP one_a(1, pa), one_b(1, pb);
        for (const FloatMP& x: {one_a, -one_a, a, -a}) {
            for (const FloatMP& y: {one_b, -one_b, b, -b})
                check(x, y, true);
        }
        for (const FloatMP& x: {za, -za, ia, -ia, FloatMP::nan(pa), a}) {
            for (const FloatMP& y: {zb, -zb, ib, -ib, FloatMP::nan(pb), b})
                check(x, y, false);
        }
    }
    // At 64 and 65 bits, the two magnitudes have equal widths after
    // alignment even though only one significand occupies two limbs.
    const FloatMP one64(1, MultiplePrecision(64_bits));
    const FloatMP one65(1, MultiplePrecision(65_bits));
    check(one64, one65, true);
    check(one64, next(up, one65), true);
    const auto cancelled = sub(one64, one65);
    ARIADNE_TESTING_PROVE(cancelled.lower_raw().is_zero() && cancelled.lower_raw().negative());
    ARIADNE_TESTING_PROVE(cancelled.upper_raw().is_zero() && !cancelled.upper_raw().negative());

    // For two 65-bit operands, the sticky path begins at a stored
    // exponent gap of 198. Verify the directed endpoints and nearest
    // on either side while the tiny operand changes the exact result.
    for (Int gap: {Int(-197), Int(-198)}) {
        const auto tiny = shft(one65, gap);
        check(one65, tiny, true);
        check(one65, -tiny, true);
    }

    // At 64 output bits the unrounded exponent exceeds the native maximum
    // even though the wide input and its tiny addend are both finite.
    const FloatMP wide_maximum = FloatMP::max(MultiplePrecision(65_bits));
    const FloatMP narrow_minimum = FloatMP::min(MultiplePrecision(64_bits));
    ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::overflow_error,
                                          (void)add(near, wide_maximum, narrow_minimum),
                                          "FloatMP exponent overflow");
    ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::overflow_error,
                                          (void)add(wide_maximum, narrow_minimum),
                                          "FloatMP exponent overflow");

    // At 64 output bits, subtracting a tiny positive value from the first
    // value beyond the finite binade leaves the unrounded exponent in range.
    // Only the rounding carry can take the result to infinity.
    const FloatMP narrow_maximum = FloatMP::max(MultiplePrecision(64_bits));
    const FloatMP widened(narrow_maximum, MultiplePrecision(65_bits));
    const FloatMP next_binade = next(up, next(up, widened));
    const FloatMP positive_infinity = FloatMP::inf(MultiplePrecision(64_bits));
    const auto near_overflow = sub(next_binade, narrow_minimum);
    check_same(near_overflow.lower_raw(), narrow_maximum);
    check_same(near_overflow.upper_raw(), positive_infinity);
    check_same(sub(down, next_binade, narrow_minimum), narrow_maximum);
    check_same(sub(up, next_binade, narrow_minimum), positive_infinity);
    check_same(sub(near, next_binade, narrow_minimum), positive_infinity);

    // Both signs of exact cancellation, and scale restoration at both
    // native exponent limits. Avoid materializing enormous rationals.
    for (unsigned bits: {2u, 53u, 64u, 65u, 128u}) {
        const MultiplePrecision pr(bits);
        const FloatMP largest = FloatMP::max(pr), smallest = FloatMP::min(pr);
        for (const FloatMP& x: {largest, -largest})
            for (const FloatMP& y: {smallest, -smallest})
                check(x, y, false);
        const FloatMP one(1, pr);
        check(one, one, true);
        check(one, -one, true);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_fused_bounds_fma() {
    using B = Bounds<FloatMP>;
    const auto check = [&](const B& a, const B& b, const B& c) {
        const auto pr = min(min(a.precision(), b.precision()), c.precision());
        const Rational al = static_cast<Rational>(a.lower_raw());
        const Rational au = static_cast<Rational>(a.upper_raw());
        const Rational bl = static_cast<Rational>(b.lower_raw());
        const Rational bu = static_cast<Rational>(b.upper_raw());
        const Rational cl = static_cast<Rational>(c.lower_raw());
        const Rational cu = static_cast<Rational>(c.upper_raw());
        const std::array<Rational, 4u> corners{al * bl, al * bu, au * bl, au * bu};
        Rational lo = corners[0u], hi = corners[0u];
        for (const auto& corner: corners) {
            if (corner < lo)
                lo = corner;
            if (corner > hi)
                hi = corner;
        }
        const auto fused = fma(a, b, c);
        const auto separated = add(mul(a, b), c);
        ARIADNE_TESTING_EXPECT_EQUAL(fused.precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(fused.lower_raw(), FloatMP(lo + cl, FloatMP::ROUND_DOWNWARD, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(fused.upper_raw(), FloatMP(hi + cu, FloatMP::ROUND_UPWARD, pr));
        ARIADNE_TESTING_PROVE(separated.lower_raw() <= fused.lower_raw());
        ARIADNE_TESTING_PROVE(fused.upper_raw() <= separated.upper_raw());
    };
    for (unsigned bits: {2u, 24u, 53u, 64u, 65u, 128u, 257u}) {
        const MultiplePrecision pr(bits);
        const FloatMP z(0, pr), a(Rational(7, 11), FloatMP::ROUND_TO_NEAREST, pr);
        const FloatMP b(Rational(13, 7), FloatMP::ROUND_TO_NEAREST, pr);
        const std::array<B, 7u> intervals{B(a, b), B(-b, -a), B(-a, b),
                                          B(z, b), B(-b, z), B(z), B(a)};
        for (const auto& x: intervals)
            for (const auto& y: intervals)
                for (const auto& v: intervals)
                    check(x, y, v);
        // A nonzero residual hidden by rounding the product first.
        const FloatMP dense(pow(Integer(2), Nat(bits)) - Integer(1), pr);
        const FloatMP cancel = -mul(near, dense, dense);
        const B x(dense), y(dense), v(cancel);
        check(x, y, v);
        const auto fused = fma(x, y, v);
        const auto separated = add(mul(x, y), v);
        ARIADNE_TESTING_EXPECT_EQUAL(fused.lower_raw(), fused.upper_raw());
        ARIADNE_TESTING_PROVE(fused.lower_raw() > separated.lower_raw() ||
                              fused.upper_raw() < separated.upper_raw());

        const MultiplePrecision wider(bits + 1u);
        check(B(a, b), B(FloatMP(-b, wider), FloatMP(a, wider)), B(FloatMP(-a, wider)));
        check(B(FloatMP(a, wider), FloatMP(b, wider)), B(-b, -a), B(z));

        // Preserve the established nonfinite and reversed-bound fallback.
        const FloatMP infinity_value = FloatMP::inf(pr);
        const B whole(-infinity_value, infinity_value), positive(a, b), reversed(b, a);
        for (const auto& special: {whole, reversed}) {
            const auto old = add(mul(special, positive), positive);
            const auto current = fma(special, positive, positive);
            ARIADNE_TESTING_EXPECT_EQUAL(current.lower_raw(), old.lower_raw());
            ARIADNE_TESTING_EXPECT_EQUAL(current.upper_raw(), old.upper_raw());
        }
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_arithmetic() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;

    /*
        static bool full_precision_warning = false;
        const Float pi_near=Float::pi(near,precision);
        const Float four   =Float(4,precision);
        if( mul(up,pi_near,4.0_x) != mul(up,pi_near,four) ) {
            if(not full_precision_warning) {
                full_precision_warning=true;
                ARIADNE_TEST_WARN("Mixed Float/Builtin operations may not use full precision.");
            }
        }
    */

    const Float eps = Float::eps(precision);
    const Float one = Float(1.0_x, precision);
    const Float two_value = Float(2.0_x, precision);

    // Set next_up some variables
    Float f1(1.25_x, precision);
    Float f2(2.25_x, precision);
    Float f3(-3.25_x, precision);
    Float f4(precision);
    Float f5(precision);

    // Minimum (this should always remain exact)
    f4 = min(f1, f2);
    cout << "min(" << f1 << "," << f2 << ") = " << f4 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f4, f1);
    f4 = min(f1, f3);
    cout << "min(" << f1 << "," << f3 << ") = " << f4 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f4, f3);

    // Maximum (this should always remain exact)
    f4 = max(f1, f2);
    cout << "max(" << f1 << "," << f2 << ") = " << f4 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f4, f2);
    f4 = max(f1, f3);
    cout << "max(" << f1 << "," << f3 << ") = " << f4 << endl;
    ARIADNE_TESTING_EXPECT_EQUAL(f4, f1);

    // Absolute value (this should always remain exact)
    f4 = abs(f1);
    cout << "abs(" << f1 << ") = " << f4 << endl;
    ARIADNE_TESTING_PROVE(f4 == 1.25_x);
    f5 = abs(f3);
    cout << "abs(" << f3 << ") = " << f5 << endl;
    ARIADNE_TESTING_PROVE(f5 == 3.25_x);

    // Median (this should remain exact here)
    f3 = med(near, f1, f2);
    cout << f1 << " <= med(" << f1 << "," << f2 << ")=" << f3 << " <= " << f2 << endl;
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(f1, f3);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(f3, f2);
    ARIADNE_TESTING_PROVE(f3 == 1.75_x);

    // Negation (this should always remain exact)
    f3 = neg(f1);
    cout << "neg(" << f1 << ") = " << f3 << endl;
    f3 = -f1;
    cout << "- " << f1 << " = " << f3 << endl;
    ARIADNE_TESTING_PROVE(f3 == -1.25_x);

    // Rounding
    f3 = next(down, f1);
    f4 = next(up, f1);
    cout << f3 << " < " << f1 << " < " << f4 << endl;
    ARIADNE_TESTING_EXPECT_LESS(f3, f1);
    ARIADNE_TESTING_EXPECT_GREATER(f4, f1);

    // Addition (this should remain exact here)
    f3 = add(down, f1, f2);
    f4 = add(up, f1, f2);
    cout << f3 << " <= " << f1 << " + " << f2 << " <= " << f4 << endl;
    ARIADNE_TESTING_PROVE(f3 <= 3.5_x);
    ARIADNE_TESTING_PROVE(f4 >= 3.5_x);
    // Addition
    ARIADNE_TESTING_EXPECT_GREATER(add(up, one, hlf(eps)), 1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(add(down, one, eps), 1.0_x);
    if (add(down, one, hlf(eps)) != one) {
        this->ctx().warning("Results of floating-point operations stored to higher-precision in registers than memory.");
        ARIADNE_TESTING_EXPECT_GREATER(add(down, one, shft(eps, -11)), one);
    }
    ARIADNE_TESTING_EXPECT_EQUAL(add(down, one, shft(eps, -12)), one);
    Float one_add_down_half_epsilon = add(down, one, hlf(eps));
    ARIADNE_TESTING_EXPECT_EQUAL(one_add_down_half_epsilon, one);
    ARIADNE_TESTING_EXPECT_EQUAL(one, 1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(one, 1.0_x);

    // Subtraction (this should remain exact here)
    f3 = sub(down, f1, f2);
    f4 = sub(up, f1, f2);
    cout << f3 << " <= " << f1 << " - " << f2 << " <= " << f4 << endl;
    ARIADNE_TESTING_PROVE(f3 <= -1);
    ARIADNE_TESTING_PROVE(f4 >= -1);

    // Multiplication (this should remain exact here)
    f3 = mul(down, f1, f2);
    f4 = mul(up, f1, f2);
    cout << f3 << " <= " << f1 << " * " << f2 << " <= " << f4 << endl;
    ARIADNE_TESTING_PROVE(f3 <= 2.8125_x);
    ARIADNE_TESTING_PROVE(f4 >= 2.8125_x);

    // Division (not exact; should catch errors here)
    f3 = div(down, f1, f2);
    f4 = div(up, f1, f2);
    f5 = div(approx, f1, f2);
    cout << f3 << " <= " << f1 << " / " << f2 << " <= " << f4 << endl;
    Float five(5, precision);
    Float nine(9, precision);

    // The exact binary64 upper bound; a decimal _x literal is not portable
    // when long double has more than 64 bits of significand precision.
    ExactDouble expected_five_ninths_up = 0x1.1c71c71c71c72p-1_x;
    ARIADNE_TESTING_EXPECT_LESS(div(down, five, nine), expected_five_ninths_up);

    ARIADNE_TESTING_EXPECT_LESS(div(down, Float(5.0_x, precision), Float(9.0_x, precision)), div(up, Float(5.0_x, precision), Float(9.0_x, precision)));
    ARIADNE_TESTING_EXPECT_LESS(div(down, Float(5, precision), Float(9, precision)), div(up, Float(5, precision), Float(9, precision)));
    ARIADNE_TESTING_EXPECT_LESS(div(down, five, nine), div(up, five, nine));
    Float five_ninths_down = div(down, five, nine);
    Float five_ninths_near = div(near, five, nine);
    Float five_ninths_up = div(up, five, nine);
    ARIADNE_TESTING_EXPECT_LESS(five_ninths_down, five_ninths_up);
    ARIADNE_TESTING_EXPECT_LESS(mul(down, five_ninths_down, nine), five);
    ARIADNE_TESTING_EXPECT_GREATER(mul(up, five_ninths_up, nine), five);

    Float::set_rounding_downward();
    ARIADNE_TESTING_EXPECT_EQUAL(div(rounded, five, nine), five_ninths_down);
    Float::set_rounding_to_nearest();
    ARIADNE_TESTING_EXPECT_EQUAL(div(rounded, five, nine), five_ninths_near);
    Float::set_rounding_upward();
    ARIADNE_TESTING_EXPECT_EQUAL(div(rounded, five, nine), five_ninths_up);

    Float pi_down = Float::pi(down, precision);
    ARIADNE_TESTING_EXPECT_EQUAL(div(down, pi_down, two_value), hlf(pi_down));

    // Power (not exact; should catch errors here)
    f3 = pow(down, f1, 3);
    f4 = pow(up, f1, 3);
    cout << f3 << " <= pow(" << f1 << ",3) <= " << f4 << endl;
    ARIADNE_TESTING_PROVE(f3 <= 1.953125_x);
    ARIADNE_TESTING_PROVE(f4 >= 1.953125_x);

    f3 = pow(down, f1, -2);
    f4 = pow(up, f1, -2);
    cout << f3 << " <= pow(" << f1 << ",-2) <= " << f4 << endl;
    // ARIADNE_TEST_ASSERT(Rational(f3)<Rational(16,25));
    // ARIADNE_TEST_ASSERT(Rational(f4)>Rational(16,25));

    // Floor and ceiling
    f2 = Float(-3.25_x, precision);
    f3 = Float(-2, precision);

    ARIADNE_TESTING_PROVE(floor(f1) == 1);
    ARIADNE_TESTING_PROVE(ceil(f1) == 2);
    ARIADNE_TESTING_PROVE(floor(f2) == -4);
    ARIADNE_TESTING_PROVE(ceil(f2) == -3);
    ARIADNE_TESTING_PROVE(floor(f3) == -2);
    ARIADNE_TESTING_PROVE(ceil(f3) == -2);

    if constexpr (Same<PR, MultiplePrecision>) {
        // Independent exact rational/integer expectations for native
        // integral rounding, including ties away from zero.
        const FloatMP half(Dyadic(1, 1u), precision);
        const FloatMP minus_half(Dyadic(-1, 1u), precision);
        const FloatMP quarter(Dyadic(1, 2u), precision);
        const FloatMP minus_quarter(Dyadic(-1, 2u), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(round(half), FloatMP(1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(round(minus_half), FloatMP(-1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(round(quarter), FloatMP(0, precision));
        ARIADNE_TESTING_PROVE(is_zero(round(minus_quarter)));
        ARIADNE_TESTING_PROVE(round(minus_quarter).negative());
        ARIADNE_TESTING_EXPECT_EQUAL(floor(quarter), FloatMP(0, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(ceil(quarter), FloatMP(1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(floor(minus_quarter), FloatMP(-1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(ceil(minus_quarter), FloatMP(0, precision));
        ARIADNE_TESTING_PROVE(not ceil(minus_quarter).negative());
        // Import of the most negative signed 64-bit integer must not
        // overflow by attempting to negate it in the signed domain.
        const std::int64_t min_i64 = std::numeric_limits<std::int64_t>::min();
        const FloatMP min_i64_float(min_i64, MultiplePrecision(128_bits));
        ARIADNE_TESTING_EXPECT_EQUAL(Rational(min_i64_float), Rational(Integer(min_i64)));
        // No huge shift allocation at the minimum signed exponent.
        const FloatMP tiny = FloatMP::min(precision);
        const FloatMP minus_tiny = -tiny;
        ARIADNE_TESTING_EXPECT_EQUAL(floor(tiny), FloatMP(0, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(ceil(tiny), FloatMP(1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(floor(minus_tiny), FloatMP(-1, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(ceil(minus_tiny), FloatMP(0, precision));
        ARIADNE_TESTING_PROVE(is_zero(round(minus_tiny)));
        ARIADNE_TESTING_PROVE(round(minus_tiny).negative());
    }

    // Conversion to integer types
    Int i3, i4;
    i3 = integer_cast<Int>(floor(f1));
    i4 = integer_cast<Int>(ceil(f1));
    cout << i3 << " < " << f1 << " < " << i4 << endl;
    ARIADNE_TESTING_PROVE(i3 == 1);
    ARIADNE_TESTING_PROVE(i4 == 2);
    i3 = integer_cast<Int>(floor(f2));
    i4 = integer_cast<Int>(ceil(f2));
    cout << i3 << " < " << f2 << " < " << i4 << endl;
    ARIADNE_TESTING_PROVE(i3 == -4);
    ARIADNE_TESTING_PROVE(i4 == -3);

    // Check interval conversions
    Float z(0, precision);
    Float o(1, precision);
    Float t(3, precision);

    Float odtd = div(down, o, t);
    Float odtu = div(up, o, t);
    cout << odtd << " <= 1/3 <= " << odtu << endl;
    ARIADNE_TESTING_EXPECT_LESS(odtd, odtu);
    // Regression test to catch errors when Float result is not assigned to a variable
    cout << div(down, o, t) << " <= 1/3 <= " << div(up, o, t) << endl;
    ARIADNE_TESTING_EXPECT_LESS(div(down, o, t), div(up, o, t));

    ARIADNE_TESTING_EXPECT_EQUAL(med(near, Float(2, precision), Float(3, precision)), 2.5_x);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(rad(up, Float(2, precision), Float(3, precision)), 0.5_x);
    if constexpr (Same<Float, FloatDP>) {
        ARIADNE_TESTING_EXPECT_LESS_EQUAL(rad(up, Float(2, precision), Float(3, precision)), 0.5000000000000002_pr);
    }

    // The following line should not compile
    // f5=f1+f2;
}

template<class PR>
Void TestFloatRounding<PR>::test_function() {
    cout << ARIADNE_PRETTY_FUNCTION << endl;

    cout << setprecision(20);

    Float x(1, precision);
    Float ra = exp(near, x);
    Float rl = next(down, ra);
    Float ru = next(up, ra);
    this->ctx().inspect("rl", rl);
    this->ctx().inspect("ru", ru);
    ARIADNE_TESTING_EXPECT_LESS(rl, ru);
    ARIADNE_TESTING_PROVE(2.71_dec < rl);
    ARIADNE_TESTING_PROVE(ru < 2.72_dec);

    // The following don't work as rounded operators not exported.
    // test_inverse_pair("sin",&sin_down,&sin_up,&asin_down,&asin_up);
    // The following don't work as acos is decreasing
    // test_inverse_pair("cos",&cos_down,&cos_up,&acos_down,&acos_up);
    // test_inverse_pair("cos",&cos_up,&cos_down,&acos_down,&acos_up);
    // test_inverse_pair("tan",&tan_down,&tan_up,&atan_down,&atan_up);
    // test_inverse_pair("sinh",&sinh_down,&sinh_up,&asinh_down,&asinh_up);
    // test_inverse_pair("cosh",&cosh_down,&cosh_up,&acosh_down,&acosh_up);
    // test_inverse_pair("tanh",&tanh_down,&tanh_up,&atanh_down,&atanh_up);
}

template<class X>
X twc(X x) { return shft(x, 1); }
template<class X>
X qtr(X x) { return shft(x, -2); }

template<class PR>
Void TestFloatRounding<PR>::test_cosine() {
    // 3.14159265358979323846264338327950288419716939937510
    const Float pi_down = Float::pi(down, precision);
    const Float pi_up = Float::pi(up, precision);
    const Float three = Float(3, precision);

    const Float third_pi_down = div(down, pi_down, three);
    const Float third_pi_up = div(up, pi_up, three);

    const Float zero(0.0_x, precision);
    const Float one(1.0_x, precision);

    const Float three_pi_down = mul(down, pi_down, three);
    const Float three_pi_up = mul(up, pi_up, three);

    ARIADNE_TESTING_EXPECT_GREATER(cos(up, hlf(pi_down)), 0.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(up, zero), 1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, third_pi_down), 0.5_x);
    ARIADNE_TESTING_EXPECT_GREATER(sqr(up, cos(up, qtr(pi_down))), 0.5_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, hlf(pi_down)), 0.0_x);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(cos(up, hlf(pi_up)), 0.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, pi_down), -1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, pi_up), -1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(up, twc(pi_down)), 1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(up, twc(pi_up)), 1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, three_pi_down), -1.0_x);
    ARIADNE_TESTING_EXPECT_GREATER(cos(up, three_pi_up), -1.0_x);

    ARIADNE_TESTING_EXPECT_EQUAL(cos(down, zero), 1.0_x);
    ARIADNE_TESTING_EXPECT_LESS(cos(down, third_pi_up), 0.5_x);
    ARIADNE_TESTING_EXPECT_LESS(sqr(down, cos(down, qtr(pi_up))), 0.5_x);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(cos(down, hlf(pi_down)), 0.0_x);
    ARIADNE_TESTING_EXPECT_LESS(cos(down, hlf(pi_up)), 0.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(down, pi_down), -1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(down, pi_up), -1.0_x);
    ARIADNE_TESTING_EXPECT_LESS(cos(down, twc(pi_down)), 1.0_x);
    ARIADNE_TESTING_EXPECT_LESS(cos(down, twc(pi_up)), 1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(down, three_pi_down), -1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(cos(down, three_pi_up), -1.0_x);

    Float sin_rnd_up_one = sin(up, one);
    Float sin_rnd_down_one = sin(down, one);
    Float sin_rnd_approx_one = sin(near, one);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sin_rnd_down_one, sin_rnd_approx_one);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sin_rnd_approx_one, sin_rnd_up_one);
    ARIADNE_TESTING_EXPECT_LESS(sin_rnd_down_one, sin_rnd_up_one);
}

template<>
Void TestFloatRounding<DoublePrecision>::test_arctan() {
    DoublePrecision pr;

    static const FloatDP pi_down(3.1415926535897931_pr, pr);
    static const FloatDP pi_near(3.1415926535897931_pr, pr);
    static const FloatDP pi_up(3.1415926535897936_pr, pr);

    static const FloatDP third_pi_down(1.0471975511965976_pr, pr);
    static const FloatDP third_pi_up(1.0471975511965978_pr, pr);

    static const FloatDP quarter_pi_down(0.7853981633974483_pr, pr);
    // static const FloatDP quarter_pi_near(0.7853981633974483_pr,pr);
    static const FloatDP quarter_pi_up(0.7853981633974484_pr, pr);

    static const FloatDP sixth_pi_down(0.52359877559829882_pr, pr);
    static const FloatDP sixth_pi_up(0.52359877559829893_pr, pr);

    static const FloatDP atan_quarter_down(0.244978663126864143_pr, pr);
    // static const FloatDP atan_quarter_near(0.244978663126864154_pr,pr);
    static const FloatDP atan_quarter_up(0.244978663126864171_pr, pr);

    static const FloatDP sqrt_three_down(1.732050807568877193_pr, pr);
    // static const FloatDP sqrt_three_near(1.732050807568877294_pr,pr);
    static const FloatDP sqrt_three_up(1.732050807568877415_pr, pr);

    static const FloatDP sqrt_rec_three_down(0.57735026918962573_pr, pr);
    // static const FloatDP sqrt_three_near(0.57735026918962573_pr,pr);
    static const FloatDP sqrt_rec_three_up(0.57735026918962584_pr, pr);

    static const FloatDP zero(0.0_x, pr);
    static const FloatDP one(1.0_x, pr);
    static const FloatDP quarter(0.25_x, pr);

    static const FloatDP eps = FloatDP::eps(pr);

    ARIADNE_TESTING_EXPECT_EQUAL(atan(up, zero), zero);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, one), quarter_pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, -one), -quarter_pi_down);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, sqrt_three_up), third_pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, -sqrt_three_down), -third_pi_down);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, sqrt_rec_three_up), sixth_pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, -sqrt_rec_three_down), -sixth_pi_down);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, quarter), atan_quarter_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(atan(up, -quarter), -atan_quarter_down);

    ARIADNE_TESTING_EXPECT_EQUAL(atan(down, zero), zero);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, +one), quarter_pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, -one), -quarter_pi_up);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, +sqrt_three_down), third_pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, -sqrt_three_up), -third_pi_up);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, sqrt_rec_three_down), sixth_pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, -sqrt_rec_three_up), -sixth_pi_up);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, +quarter), atan_quarter_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(atan(down, -quarter), -atan_quarter_up);

    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, atan(down, one), quarter_pi_up), eps);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, atan(down, sqrt_three_up), third_pi_up), eps);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, atan(down, sqrt_rec_three_down), sixth_pi_up), eps);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, atan(down, quarter), atan_quarter_up), hlf(eps));
}

template<class PR>
Void TestFloatRounding<PR>::test_arctan() {
    // pi~=3.14159265358979323846264338327950288419716939937510
    const Float pi_down = Float::pi(down, precision);
    const Float pi_near = Float::pi(near, precision);
    this->ctx().inspect("pi_near", pi_near);
    const Float pi_up = Float::pi(up, precision);

    Float three = Float(3, precision);
    const Float sqrt_three_down = sqrt(down, three);
    const Float sqrt_three_up = sqrt(up, three);

    const Float sqrt_rec_three_down = sqrt(down, rec(down, three));
    const Float sqrt_rec_three_up = sqrt(up, rec(up, three));

    const Float zero(0, precision);
    const Float one(1, precision);
    const Float four(4, precision);
    const Float six(6, precision);
    const Float eps = Float::eps(precision);

    ARIADNE_TESTING_EXPECT_EQUAL(atan(up, zero), zero);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, +one), four), pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, -one), four), -pi_down);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, +sqrt_three_up), three), pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, -sqrt_three_down), three), -pi_down);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, +sqrt_rec_three_up), six), pi_up);
    ARIADNE_TESTING_EXPECT_GREATER_EQUAL(mul(up, atan(up, -sqrt_rec_three_down), six), -pi_down);

    ARIADNE_TESTING_EXPECT_EQUAL(atan(down, zero), zero);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, +one), four), pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, -one), four), -pi_up);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, +sqrt_three_down), three), pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, -sqrt_three_up), three), -pi_up);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, +sqrt_rec_three_down), six), pi_down);
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(mul(down, atan(down, -sqrt_rec_three_up), six), -pi_up);

    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, mul(down, atan(down, one), four), pi_up), shft(eps, 2));
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, mul(down, atan(down, sqrt_three_up), three), pi_up), shft(eps, 2));
    ARIADNE_TESTING_EXPECT_LESS_EQUAL(sub(down, mul(down, atan(down, sqrt_rec_three_down), six), pi_up), shft(eps, 2));

    // Regression test
    ARIADNE_TESTING_EXPECT_LESS(div(down, pi_down, four), div(up, pi_up, four));
}

template<class PR>
Void TestFloatRounding<PR>::test_short_power_and_tanh() {
    if constexpr (Same<PR, MultiplePrecision>) {
        static const auto rows = load_floatmp_power_golden_rows(
            ARIADNE_TEST_DATA_DIR "/floatmp_pow_short.tsv", 3680u);
        for (const auto& [key, expected]: rows) {
            const FloatMP value(key.input, near, MultiplePrecision(key.bits));
            const auto check = [&](auto mode) {
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(pow(mode, value, Nat(key.degree))), expected);
            };
            switch (key.mode) {
                case 'N':
                    check(near);
                    break;
                case 'D':
                    check(down);
                    break;
                case 'U':
                    check(up);
                    break;
                case 'Z':
                    check(toward_zero);
                    break;
                default:
                    throw std::runtime_error("Invalid short-power oracle mode");
            }
        }
    }
    static const auto rows = load_floatmp_golden_rows(
        ARIADNE_TEST_DATA_DIR "/floatmp_tanh.tsv", 1204u);
    for (const auto& [key, expected]: rows) {
        if constexpr (Same<PR, DoublePrecision>) {
            if (key.bits != 53u)
                continue;
        }
        const auto pr = [&]() {
            if constexpr (Same<PR, MultiplePrecision>)
                return PR(key.bits);
            else
                return PR{};
        }();
        const Float value(key.input, near, pr);
        const auto check = [&](auto mode) {
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tanh(mode, value)), expected);
            const auto old = Float::get_rounding_mode();
            Float::set_rounding_mode(mode);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(tanh(CurrentRoundingMode{}, value)), expected);
            Float::set_rounding_mode(old);
        };
        switch (key.mode) {
            case 'N':
                check(near);
                break;
            case 'D':
                check(down);
                break;
            case 'U':
                check(up);
                break;
            case 'Z':
                check(toward_zero);
                break;
            default:
                throw std::runtime_error("Invalid tanh oracle mode");
        }
    }
    if constexpr (Same<PR, DoublePrecision>) {
        // Reuse independent frozen transcendental literals for the shared
        // binary64 adapter. Expected values remain offline exact certificates.
        // Recover nearest-even binary64 input exactly: Rational::get_d()
        // truncates toward zero, whereas the frozen oracles were generated
        // after nearest-even source conversion.
        const auto verify = [&](const char* path, std::size_t count,
                                auto evaluate, bool check_nearest) {
            const auto golden = load_floatmp_golden_rows(path, count);
            const Rational window(Integer(1), pow(Integer(2), Nat(43u)));
            for (const auto& [key, expected]: golden) {
                if (key.bits != 53u || (key.mode == 'N' && !check_nearest))
                    continue;
                const FloatDP input(ExactDouble(nearest_binary64_oracle_input(key.input)), dp);
                if (abs(abs(static_cast<Rational>(input)) - Rational(1, 2)) > window)
                    continue;
                const auto check = [&](auto mode) {
                    const auto old = FloatDP::get_rounding_mode();
                    const FloatDP actual = evaluate(mode, input);
                    ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(actual), expected);
                    // F1: compare exact IEEE-754 encodings of the frozen
                    // binary64 golden values, not only Rational values.
                    ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(actual.get_d()), std::bit_cast<std::uint64_t>(expected.get_d()));
                    ARIADNE_TESTING_PROVE(FloatDP::get_rounding_mode() == old);
                };
                switch (key.mode) {
                    case 'N':
                        check(near);
                        break;
                    case 'D':
                        check(down);
                        break;
                    case 'U':
                        check(up);
                        break;
                    case 'Z':
                        check(toward_zero);
                        break;
                    default:
                        throw std::runtime_error("Invalid shared transcendental oracle mode");
                }
            }
        };
        // F5: activate the previously skipped nearest-even frozen
        // source-keyed oracles for log, tan and atan. They validate the
        // same certified kernel used for the fast directed operations.
        // exp_nearest remains on its previous independent fallback.
        // F6: the existing independent centered-exp golden oracle also
        // checks nearest-even (previously excluded from the fast kernel).
        verify(ARIADNE_FLOATMP_CENTERED_EXP_ORACLE_PATH, 568u, [](auto mode, FloatDP value) { return exp(mode, value); }, true);
        verify(ARIADNE_FLOATMP_LOG_ORACLE_PATH, 452u, [](auto mode, FloatDP value) { return log(mode, value); }, true);
        verify(ARIADNE_FLOATMP_SIN_ORACLE_PATH, 1080u, [](auto mode, FloatDP value) { return sin(mode, value); }, true);
        verify(ARIADNE_FLOATMP_COS_ORACLE_PATH, 1080u, [](auto mode, FloatDP value) { return cos(mode, value); }, true);
        verify(ARIADNE_FLOATMP_TAN_ORACLE_PATH, 1216u, [](auto mode, FloatDP value) { return tan(mode, value); }, true);
        verify(ARIADNE_FLOATMP_ATAN_ORACLE_PATH, 1348u, [](auto mode, FloatDP value) { return atan(mode, value); }, true);
        verify(ARIADNE_FLOATMP_ASIN_ORACLE_PATH, 728u, [](auto mode, FloatDP value) { return asin(mode, value); }, true);
        verify(ARIADNE_FLOATMP_ACOS_ORACLE_PATH, 728u, [](auto mode, FloatDP value) { return acos(mode, value); }, true);
    }
    const Float negative_zero(ExactDouble(-0.0), precision);
    ARIADNE_TESTING_PROVE(std::signbit(negative_zero.get_d()));
    ARIADNE_TESTING_PROVE(std::signbit(tanh(near, negative_zero).get_d()));
    for (auto mode: {Float::ROUND_TO_NEAREST, Float::ROUND_DOWNWARD,
                     Float::ROUND_UPWARD, Float::ROUND_TOWARD_ZERO}) {
        const Float converted(ExactDouble(-0.0), mode, precision);
        ARIADNE_TESTING_PROVE(std::signbit(converted.get_d()));
        ARIADNE_TESTING_PROVE(std::signbit(tanh(mode, converted).get_d()));
    }
    if constexpr (Same<PR, MultiplePrecision>) {
        const FloatDP source(ExactDouble(-0.0), dp);
        ARIADNE_TESTING_PROVE(Float(source, precision).negative());
        ARIADNE_TESTING_PROVE(Float(source, up, precision).negative());
    }
    ARIADNE_TESTING_PROVE(is_nan(tanh(near, Float::nan(precision))));
    ARIADNE_TESTING_EXPECT_EQUAL(tanh(near, Float::inf(Sign::POSITIVE, precision)), Float(1, precision));
    ARIADNE_TESTING_EXPECT_EQUAL(tanh(near, Float::inf(Sign::NEGATIVE, precision)), Float(-1, precision));
    if constexpr (Same<PR, DoublePrecision>) {
        const Float least(ExactDouble(std::numeric_limits<double>::denorm_min()), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(near, least), least);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(up, least), least);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(down, least), Float(0, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(toward_zero, least), Float(0, precision));
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(near, -least), -least);
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(down, -least), -least);
        ARIADNE_TESTING_PROVE(std::signbit(tanh(up, -least).get_d()));
        ARIADNE_TESTING_EXPECT_EQUAL(tanh(up, -least), negative_zero);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_sigmoid_softplus() {
    const Float zero(0, precision);
    const Float one(1, precision);
    const Float logarithm_argument(2, precision);
    const Float half(ExactDouble(0.5), precision);
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, zero), half);
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, zero), half);
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, zero), half);
    ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, zero), log(down, logarithm_argument));
    ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, zero), log(up, logarithm_argument));
    ARIADNE_TESTING_PROVE(is_nan(sigmoid(near, Float::nan(precision))));
    ARIADNE_TESTING_PROVE(is_nan(softplus(near, Float::nan(precision))));
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, Float::inf(Sign::POSITIVE, precision)), one);
    ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, Float::inf(Sign::NEGATIVE, precision)), zero);
    ARIADNE_TESTING_EXPECT_EQUAL(softplus(near, Float::inf(Sign::NEGATIVE, precision)), zero);
    ARIADNE_TESTING_PROVE(is_inf(softplus(near, Float::inf(Sign::POSITIVE, precision))));

    for (int i = -4; i <= 4; ++i) {
        const Float x(i, precision);
        const Float sig_lo = sigmoid(down, x);
        const Float sig_hi = sigmoid(up, x);
        const Float sig_near = sigmoid(near, x);
        const Float sp_lo = softplus(down, x);
        const Float sp_hi = softplus(up, x);
        const Float sp_near = softplus(near, x);
        ARIADNE_TESTING_PROVE(zero <= sig_lo);
        ARIADNE_TESTING_PROVE(sig_lo <= sig_near);
        ARIADNE_TESTING_PROVE(sig_near <= sig_hi);
        ARIADNE_TESTING_PROVE(sig_hi <= one);
        ARIADNE_TESTING_PROVE(zero <= sp_lo);
        ARIADNE_TESTING_PROVE(sp_lo <= sp_near);
        ARIADNE_TESTING_PROVE(sp_near <= sp_hi);
        if (i > 0) {
            ARIADNE_TESTING_PROVE(sp_lo > x);
        }
        const Float reflected = sigmoid(up, neg(x));
        const Float reflected_lower = sigmoid(down, neg(x));
        ARIADNE_TESTING_PROVE(
            static_cast<Rational>(sig_lo) + static_cast<Rational>(reflected_lower) <= Rational(1));
        ARIADNE_TESTING_PROVE(
            static_cast<Rational>(sig_hi) + static_cast<Rational>(reflected) >= Rational(1));
    }
    if constexpr (Same<PR, DoublePrecision>) {
        // Force the wide-rational fallback: the exact value is one
        // binary64-negligible amount above/below 1/2. Directed rounding
        // must move by one ULP, without a stalled DBL_MIN increment.
        const Integer scale = pow(Integer(2), Nat(201u));
        const Rational above_half(scale + Integer(1), Integer(2) * scale);
        const Rational below_half(scale - Integer(1), Integer(2) * scale);
        const Float half_up(above_half, Float::ROUND_UPWARD, precision);
        const Float half_down(below_half, Float::ROUND_DOWNWARD, precision);
        ARIADNE_TESTING_EXPECT_EQUAL(
            half_up.get_d(), std::nextafter(0.5, 1.0));
        ARIADNE_TESTING_EXPECT_EQUAL(
            half_down.get_d(), std::nextafter(0.5, 0.0));
        // Independently established binary64 rounding oracles at +/-1/2.
        // These exact hex literals also exercise the cached centers in
        // every directed mode, not merely the relative output ordering.
        const Float positive_half(ExactDouble(0.5), precision);
        const Float negative_half = neg(positive_half);
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(near, positive_half),
            Float(ExactDouble(0x1.3eb2fd4d34391p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(down, positive_half),
            Float(ExactDouble(0x1.3eb2fd4d34390p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(up, positive_half),
            Float(ExactDouble(0x1.3eb2fd4d34391p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(near, negative_half),
            Float(ExactDouble(0x1.829a0565978dfp-2), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(down, negative_half),
            Float(ExactDouble(0x1.829a0565978dep-2), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            sigmoid(up, negative_half),
            Float(ExactDouble(0x1.829a0565978dfp-2), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(near, positive_half),
            Float(ExactDouble(0x1.f2ba37edae032p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(down, positive_half),
            Float(ExactDouble(0x1.f2ba37edae031p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(up, positive_half),
            Float(ExactDouble(0x1.f2ba37edae032p-1), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(near, negative_half),
            Float(ExactDouble(0x1.e5746fdb5c064p-2), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(down, negative_half),
            Float(ExactDouble(0x1.e5746fdb5c063p-2), precision));
        ARIADNE_TESTING_EXPECT_EQUAL(
            softplus(up, negative_half),
            Float(ExactDouble(0x1.e5746fdb5c064p-2), precision));
        // General activation inputs outside the narrow fixed85 window.
        // The independently implemented MP directed endpoints must select
        // exactly one binary64 result in each rounding mode. This tests
        // the actual rounded result, rather than only endpoint ordering.
        const MultiplePrecision reference_precision(256u);
        const double general_inputs[] = {
            -700.0, -128.0, -64.0, -17.25, -2.3125, -0.8125,
            -0.0625, -0x1p-70, 0x1p-70, 0.0625, 0.8125,
            2.3125, 17.25, 39.5,
            // Include the normal/subnormal transition and rounding to zero.
            -708.0, -709.0, -744.0, -745.0, -746.0, -799.0,
            -0x1p-60, 0x1p-60, 1.0, -1.0, 40.0,
            -0.03125, 0.03125, -8.0, 8.0, -32.0, 32.0,
            -0x1.0000000000800p-1, 0x1.0000000000800p-1,
            // Nontrivial dyadic denominators on both sides of limb boundaries.
            -0x1.0000000000001p-10, 0x1.0000000000001p-10,
            -0x1.0000000000001p-12, 0x1.0000000000001p-12,
            -0x1.0000000000001p-13, 0x1.0000000000001p-13,
            -0x1.0000000000001p-30, 0x1.0000000000001p-30,
            -0x1p-150, 0x1p-150, -0x1.0000000000001p-100, 0x1.0000000000001p-100,
            -0x1.fffffffffffffp+4, 0x1.fffffffffffffp+4,
            -0x1.fffffffffffffp-1, 0x1.fffffffffffffp-1};
        const typename Float::RoundingModeType general_modes[] = {
            near, down, up, toward_zero};
        const FloatMP::RoundingModeType reference_modes[] = {
            FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
            FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
        const char mode_labels[] = {'N', 'D', 'U', 'Z'};
        static_assert(std::size(general_modes) == std::size(reference_modes));
        // FloatDP's legacy Rational constructor truncates in nearest mode.
        // Project both MP256 enclosure endpoints with the independently
        // tested IEEE binary64 conversion FloatMP::get_d instead.
        for (double input: general_inputs) {
            const Float x(ExactDouble(input), precision);
            const FloatMP reference_x(ExactDouble(input), reference_precision);
            const FloatMP lower = softplus(FloatMP::ROUND_DOWNWARD, reference_x);
            const FloatMP upper = softplus(FloatMP::ROUND_UPWARD, reference_x);
            const FloatMP sigmoid_lower = sigmoid(FloatMP::ROUND_DOWNWARD, reference_x);
            const FloatMP sigmoid_upper = sigmoid(FloatMP::ROUND_UPWARD, reference_x);
            for (std::size_t i = 0u; i < std::size(general_modes); ++i) {
                const auto mode = general_modes[i];
                RoundingSession<FloatMP> reference_session;
                reference_session.set(reference_modes[i]);
                const Float expected_lower(ExactDouble(lower.get_d()), precision);
                const Float expected_upper(ExactDouble(upper.get_d()), precision);
                const Float expected_sigmoid_lower(ExactDouble(sigmoid_lower.get_d()), precision);
                const Float expected_sigmoid_upper(ExactDouble(sigmoid_upper.get_d()), precision);
                const Float actual_softplus = softplus(mode, x);
                const Float actual_sigmoid = sigmoid(mode, x);
                if (expected_lower != expected_upper || actual_softplus != expected_lower ||
                    expected_sigmoid_lower != expected_sigmoid_upper || actual_sigmoid != expected_sigmoid_lower) {
                    this->ctx().inspect("activation input", input);
                    this->ctx().inspect("rounding mode", std::string(1u, mode_labels[i]));
                }
                ARIADNE_TESTING_EXPECT_EQUAL(expected_lower, expected_upper);
                ARIADNE_TESTING_EXPECT_EQUAL(actual_softplus, expected_lower);
                ARIADNE_TESTING_EXPECT_EQUAL(expected_sigmoid_lower, expected_sigmoid_upper);
                ARIADNE_TESTING_EXPECT_EQUAL(actual_sigmoid, expected_sigmoid_lower);
            }
        }

        // For every nonzero |x| < 2^-60, the exact sigmoid is strictly
        // between 1/2 and its next representable value. Directed modes
        // must select the correct adjacent binary64 number.
        const Float tiny_positive(ExactDouble(std::numeric_limits<double>::denorm_min()), precision);
        const Float tiny_negative = neg(tiny_positive);
        const Float half_below(ExactDouble(std::nextafter(0.5, 0.0)), precision);
        const Float half_above(ExactDouble(std::nextafter(0.5, 1.0)), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, tiny_positive), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, tiny_positive), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, tiny_positive), half_above);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(toward_zero, tiny_positive), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, tiny_negative), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, tiny_negative), half_below);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, tiny_negative), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(toward_zero, tiny_negative), half_below);
        // An exact positive/negative least subnormal changes log(2) by
        // less than 2^-1074. The known binary64 neighbors of log(2)
        // and its nearest-even value are unchanged by this perturbation.
        const Float log_two_lower(ExactDouble(0x1.62e42fefa39efp-1), precision);
        const Float log_two_upper(ExactDouble(0x1.62e42fefa39f0p-1), precision);
        for (const Float& input: {tiny_positive, tiny_negative}) {
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(near, input), log_two_lower);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, input), log_two_lower);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, input), log_two_upper);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(toward_zero, input), log_two_lower);
        }

        const Float forty(40, precision);
        const Float minus_eight_hundred(-800, precision);
        const Float below_one(ExactDouble(std::nextafter(1.0, 0.0)), precision);
        const Float first_subnormal(ExactDouble(std::numeric_limits<double>::denorm_min()), precision);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, forty), below_one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, forty), one);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, forty), forty);
        const Float forty_above(ExactDouble(std::nextafter(
                                    40.0, std::numeric_limits<double>::infinity())),
                                precision);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, forty), one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(toward_zero, forty), below_one);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, forty), forty_above);

        // The CurrentRoundingMode overloads must dispatch through the
        // active mode; preserve the caller's original mode via RAII.
        const auto original_mode = Float::get_rounding_mode();
        {
            RoundingSession<Float> session;
            const CurrentRoundingMode current = session.set(up);
            ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(current, tiny_positive), half_above);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(current, forty), forty_above);
        }
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == original_mode);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, minus_eight_hundred), first_subnormal);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, minus_eight_hundred), zero);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, minus_eight_hundred), first_subnormal);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, minus_eight_hundred), zero);
    } else {
        const unsigned long bits = static_cast<unsigned long>(precision.bits());
        const Float tiny = shft(one, -static_cast<Int>(bits * 4ul + 64ul));
        const Float half_below = next(down, half);
        const Float half_above = next(up, half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, tiny), half);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, tiny), half_above);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, neg(tiny)), half_below);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, neg(tiny)), half);
        // Also exercises the independent log(2) enclosure for a tiny
        // nonzero softplus argument without huge rational imports.
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(near, tiny), log(near, logarithm_argument));

        // Both CurrentRoundingMode overloads must use the active MP mode.
        const auto original_mode = Float::get_rounding_mode();
        {
            RoundingSession<Float> session;
            CurrentRoundingMode current = session.set(up);
            ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(current, tiny), half_above);
            const Float positive(3, precision);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(current, positive), softplus(up, positive));
            current = session.set(down);
            ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(current, neg(tiny)), half_below);
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(current, positive), softplus(down, positive));
        }
        ARIADNE_TESTING_PROVE(Float::get_rounding_mode() == original_mode);

        // For x>=p+16 the positive sigmoid correction is too small to
        // affect nearest rounding, but directed rounding still differs.
        const Float large_positive(static_cast<int>(bits + 32ul), precision);
        const Float below_one = next(down, one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, large_positive), below_one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(toward_zero, large_positive), below_one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, large_positive), one);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, large_positive), one);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, large_positive), large_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(near, large_positive), large_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, large_positive), next(up, large_positive));
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(toward_zero, large_positive), large_positive);

        // exp(-2^64) lies below the minimum positive FloatMP value.
        // The upward-rounded result nevertheless must remain nonzero.
        const Float extreme_negative = neg(shft(one, Int(64)));
        const Float least_positive = Float::min(precision);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(up, extreme_negative), least_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(down, extreme_negative), zero);
        ARIADNE_TESTING_EXPECT_EQUAL(sigmoid(near, extreme_negative), zero);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, extreme_negative), least_positive);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(down, extreme_negative), zero);
        ARIADNE_TESTING_EXPECT_EQUAL(softplus(near, extreme_negative), zero);

        if (bits == 64ul) {
            // |x|>64 forces the rigorous exp(+|x|) reciprocal enclosure,
            // rather than the narrow fixed-point exp(-|x|) path.
            const Float beyond_window(65, precision);
            const Float opposite = neg(beyond_window);
            ARIADNE_TESTING_PROVE(sigmoid(down, beyond_window) <= sigmoid(up, beyond_window));
            ARIADNE_TESTING_PROVE(sigmoid(down, opposite) <= sigmoid(up, opposite));
            ARIADNE_TESTING_EXPECT_EQUAL(softplus(up, beyond_window), next(up, beyond_window));
            ARIADNE_TESTING_PROVE(softplus(down, opposite) > zero);
            ARIADNE_TESTING_PROVE(softplus(down, opposite) <= softplus(up, opposite));
        }
    }
}

// The shared benchmark evaluates 32 binary64- or MP-rounded rational
// inputs around 1/2. Exercise exactly that distribution before attempting
// a long benchmark so slow/nonconvergent certification is caught by CI.
template<class PR>
Void TestFloatRounding<PR>::test_activation_benchmark_inputs() {
    unsigned bits = 53u;
    if constexpr (Same<PR, MultiplePrecision>) {
        bits = static_cast<unsigned>(precision.bits());
    }
    const Integer base = pow(Integer(2), Nat(bits));
    using Mode = typename Float::RoundingModeType;
    const Mode modes[] = {
        Float::ROUND_TO_NEAREST,
        Float::ROUND_DOWNWARD,
        Float::ROUND_UPWARD};
    const Float zero(0, precision);
    const Float one(1, precision);
    for (unsigned i = 0u; i < 32u; ++i) {
        const Rational q(
            base + Integer(13u + 2u * i),
            Integer(2) * base + Integer(17u + 3u * i));
        const Float x(q, Float::ROUND_TO_NEAREST, precision);
        for (Mode mode: modes) {
            for (const Float& input: {x, neg(x)}) {
                const Float sig = sigmoid(mode, input);
                const Float sp = softplus(mode, input);
                ARIADNE_TESTING_PROVE(sig >= zero);
                ARIADNE_TESTING_PROVE(sig <= one);
                ARIADNE_TESTING_PROVE(sp >= zero);
            }
        }
    }
}

// General binary64 audit: the 53-bit golden entries used here have finite
// binary64-representable inputs (after nearest-even source conversion) and
// results. Unlike the near-half performance-kernel regression, this audit
// must exercise every eligible row, including the legacy fallback.
template<class PR>
template<class Evaluate>
Void TestFloatRounding<PR>::test_floatdp_general_transcendental(
    const char* path, std::size_t total_rows, std::size_t binary64_rows,
    std::size_t outside_rows, Evaluate evaluate) {
    static_assert(Same<PR, DoublePrecision>);
    const auto golden = load_floatmp_golden_rows(path, total_rows);
    const Rational window(Integer(1), pow(Integer(2), Nat(43u)));
    std::size_t checked = 0u, outside = 0u;
    std::array<std::size_t, 4u> modes{}, wrong_rounding{}, invalid_bound{}, nonfinite{};
    std::size_t ambient_failures = 0u;
    std::size_t outside_mismatches = 0u;
    const auto initial_mode = FloatDP::get_rounding_mode();
    for (const auto& [key, expected]: golden) {
        if (key.bits != 53u)
            continue;
        const FloatDP input(ExactDouble(nearest_binary64_oracle_input(key.input)), dp);
        const bool in_window = abs(abs(static_cast<Rational>(input)) - Rational(1, 2)) <= window;
        ++checked;
        if (!in_window)
            ++outside;
        const auto check = [&](auto mode, std::size_t mode_index) {
            ++modes[mode_index];
            const FloatDP actual = evaluate(mode, input);
            const auto ambient = FloatDP::get_rounding_mode();
            ARIADNE_TESTING_PROVE(ambient == initial_mode);
            // Do not let an ambient-mode defect contaminate subsequent rows.
            if (ambient != initial_mode) {
                ++ambient_failures;
                FloatDP::set_rounding_mode(initial_mode);
            }
            const bool finite = !is_nan(actual) && !is_inf(actual);
            if (!finite || static_cast<Rational>(actual) != expected) {
                this->ctx().inspect("oracle source", key.input);
                this->ctx().inspect("binary64 input", static_cast<Rational>(input));
                this->ctx().inspect("rounding mode", std::string(1u, key.mode));
                this->ctx().inspect("near-half window", in_window);
                this->ctx().inspect("actual", actual);
                this->ctx().inspect("correct rounding", expected);
            }
            ARIADNE_TESTING_PROVE(finite);
            if (!finite) {
                ++nonfinite[mode_index];
                return;
            }
            const Rational actual_exact = static_cast<Rational>(actual);
            if (actual_exact != expected) {
                ++wrong_rounding[mode_index];
                if (!in_window)
                    ++outside_mismatches;
            }
            // These are independent checks of validity, not of optimality:
            // a conservative directed result may pass even if not correctly
            // rounded. Nearest and toward-zero have their own exact oracle.
            if (key.mode == 'D') {
                if (actual_exact > expected)
                    ++invalid_bound[mode_index];
                ARIADNE_TESTING_PROVE(actual_exact <= expected);
            } else if (key.mode == 'U') {
                if (actual_exact < expected)
                    ++invalid_bound[mode_index];
                ARIADNE_TESTING_PROVE(actual_exact >= expected);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(actual_exact, expected);
            // Rational zero does not encode the sign of IEEE zero.
            // Signed zero is tested separately by the existing special cases.
            if (expected != Rational(0)) {
                ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(actual.get_d()),
                                             std::bit_cast<std::uint64_t>(expected.get_d()));
            }
        };
        switch (key.mode) {
            case 'N':
                check(near, 0u);
                break;
            case 'D':
                check(down, 1u);
                break;
            case 'U':
                check(up, 2u);
                break;
            case 'Z':
                check(toward_zero, 3u);
                break;
            default:
                throw std::runtime_error("Invalid general binary64 oracle mode");
        }
    }
    // The test runner limits individual diagnostics; keep a complete
    // per-mode census in the failure log without suppressing assertions.
    std::cout << "[binary64-oracle] " << path << " rows=" << checked
              << " outside=" << outside << " outside_rounding_mismatches=" << outside_mismatches
              << " ambient_failures=" << ambient_failures << '\n';
    constexpr std::array<char, 4u> labels{'N', 'D', 'U', 'Z'};
    for (std::size_t i = 0u; i < labels.size(); ++i) {
        std::cout << "  " << labels[i] << ": checked=" << modes[i]
                  << " wrong_rounding=" << wrong_rounding[i]
                  << " invalid_directed_bound=" << invalid_bound[i]
                  << " nonfinite=" << nonfinite[i] << '\n';
    }
    ARIADNE_TESTING_EXPECT_EQUAL(checked, binary64_rows);
    ARIADNE_TESTING_EXPECT_EQUAL(outside, outside_rows);
    for (const auto mode_count: modes) {
        ARIADNE_TESTING_EXPECT_EQUAL(mode_count, binary64_rows / 4u);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_exp_extremes() {
    static_assert(Same<PR, DoublePrecision>);
    const double positive_infinity = std::numeric_limits<double>::infinity();
    const double largest = std::numeric_limits<double>::max();
    const double least = std::numeric_limits<double>::denorm_min();
    const double smallest_normal = std::numeric_limits<double>::min();
    const double below_one = std::nextafter(1.0, 0.0);
    const double above_one = std::nextafter(1.0, 2.0);
    const std::array modes{FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                           FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO};
    constexpr std::array<char, 4u> labels{'N', 'D', 'U', 'Z'};
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto check = [&](double input, const std::array<double, 4u>& expected) {
        const FloatDP x(ExactDouble(input), dp);
        for (std::size_t i = 0u; i < modes.size(); ++i) {
            const FloatDP actual = exp(modes[i], x);
            const auto ambient = FloatDP::get_rounding_mode();
            ARIADNE_TESTING_PROVE(ambient == original_mode);
            if (ambient != original_mode)
                FloatDP::set_rounding_mode(original_mode);
            const bool correct = std::isnan(expected[i])
                                   ? is_nan(actual)
                                   : std::bit_cast<std::uint64_t>(actual.get_d()) ==
                                         std::bit_cast<std::uint64_t>(expected[i]);
            if (!correct) {
                this->ctx().inspect("exp input", input);
                this->ctx().inspect("rounding mode", std::string(1u, labels[i]));
                this->ctx().inspect("actual", actual.get_d());
                this->ctx().inspect("expected", expected[i]);
            }
            ARIADNE_TESTING_PROVE(correct);
        }
        // Bounds are real enclosures: compare values, not the sign of zero.
        if (!std::isnan(input)) {
            const auto image = exp(Bounds<FloatDP>(x));
            ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw().get_d(), expected[1]);
            ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw().get_d(), expected[2]);
            const auto ambient = FloatDP::get_rounding_mode();
            ARIADNE_TESTING_PROVE(ambient == original_mode);
            if (ambient != original_mode)
                FloatDP::set_rounding_mode(original_mode);
        }
    };

    // Independent analytic inequalities, not std::exp or FloatMP.
    // For 0<t<=2^-55, exp(t)-1<2*t and 1-exp(-t)<t.
    // For t>=1024, e^t>2^1364 since e^3>16.
    check(0.0, {1.0, 1.0, 1.0, 1.0});
    check(-0.0, {1.0, 1.0, 1.0, 1.0});
    for (double t: {least, smallest_normal, 0x1p-55}) {
        check(t, {1.0, 1.0, above_one, 1.0});
        check(-t, {1.0, below_one, 1.0, below_one});
    }
    for (double t: {1024.0, 1e20, largest}) {
        check(t, {positive_infinity, largest, positive_infinity, largest});
        check(-t, {0.0, 0.0, least, 0.0});
    }
    check(positive_infinity, {positive_infinity, positive_infinity, positive_infinity, positive_infinity});
    check(-positive_infinity, {0.0, 0.0, 0.0, 0.0});
    const double nan = std::numeric_limits<double>::quiet_NaN();
    check(nan, {nan, nan, nan, nan});

    // Independently certified by exact Fraction Taylor terms directly
    // on abs(x), without binary range reduction. Bound the omitted
    // positive tail by twice the first omitted term once the ratio is
    // <=1/2, then use an outward reciprocal for negative arguments.
    // The cases straddle limb shifts, reduction boundaries and the
    // region immediately above the tiny-argument shortcut.
    check(-0x1.0000000000001p-54, {0x1.fffffffffffffp-1, 0x1.fffffffffffffp-1, 0x1.0000000000000p+0, 0x1.fffffffffffffp-1});
    check(0x1.0000000000001p-54, {0x1.0000000000000p+0, 0x1.0000000000000p+0, 0x1.0000000000001p+0, 0x1.0000000000000p+0});
    check(-0x1.0000000000001p-13, {0x1.fff0003fff555p-1, 0x1.fff0003fff555p-1, 0x1.fff0003fff556p-1, 0x1.fff0003fff555p-1});
    check(0x1.0000000000001p-13, {0x1.0008002000555p+0, 0x1.0008002000555p+0, 0x1.0008002000556p+0, 0x1.0008002000555p+0});
    check(-0x1.0000000000001p-12, {0x1.ffe000fffaaacp-1, 0x1.ffe000fffaaabp-1, 0x1.ffe000fffaaacp-1, 0x1.ffe000fffaaabp-1});
    check(0x1.0000000000001p-12, {0x1.0010008002aabp+0, 0x1.0010008002aabp+0, 0x1.0010008002aacp+0, 0x1.0010008002aabp+0});
    check(-0x1.0000000000001p-11, {0x1.ffc003ffd556bp-1, 0x1.ffc003ffd556ap-1, 0x1.ffc003ffd556bp-1, 0x1.ffc003ffd556ap-1});
    check(0x1.0000000000001p-11, {0x1.0020020015560p+0, 0x1.0020020015560p+0, 0x1.0020020015561p+0, 0x1.0020020015560p+0});
    check(-0x1.0000000000001p+0, {0x1.78b56362cef36p-2, 0x1.78b56362cef36p-2, 0x1.78b56362cef37p-2, 0x1.78b56362cef36p-2});
    check(0x1.0000000000001p+0, {0x1.5bf0a8b14576bp+1, 0x1.5bf0a8b14576ap+1, 0x1.5bf0a8b14576bp+1, 0x1.5bf0a8b14576ap+1});
    check(-0x1.fffffffffffffp+5, {0x1.969d47321e4fep-93, 0x1.969d47321e4fep-93, 0x1.969d47321e4ffp-93, 0x1.969d47321e4fep-93});
    check(0x1.fffffffffffffp+5, {0x1.425982cf597a5p+92, 0x1.425982cf597a4p+92, 0x1.425982cf597a5p+92, 0x1.425982cf597a4p+92});

    // Adjacent binary64 inputs around the overflow, normal/subnormal,
    // least-subnormal and zero/least-subnormal transitions.
    // Certified independently by the direct positive Taylor series
    // (4,200 terms at scale 2^2600, outward reciprocal for x<0).
    const auto from_bits = [](std::uint64_t encoding) { return std::bit_cast<double>(encoding); };
    check(from_bits(0x40862e42fefa39eeULL),
          {from_bits(0x7feffffffffffb2aULL), from_bits(0x7feffffffffffb2aULL), from_bits(0x7feffffffffffb2bULL), from_bits(0x7feffffffffffb2aULL)});
    check(from_bits(0x40862e42fefa39efULL),
          {from_bits(0x7fefffffffffff2aULL), from_bits(0x7fefffffffffff2aULL), from_bits(0x7fefffffffffff2bULL), from_bits(0x7fefffffffffff2aULL)});
    check(from_bits(0x40862e42fefa39f0ULL),
          {from_bits(0x7ff0000000000000ULL), from_bits(0x7fefffffffffffffULL), from_bits(0x7ff0000000000000ULL), from_bits(0x7fefffffffffffffULL)});
    check(from_bits(0xc086232bdd7abcd1ULL),
          {from_bits(0x001000000000027cULL), from_bits(0x001000000000027bULL), from_bits(0x001000000000027cULL), from_bits(0x001000000000027bULL)});
    check(from_bits(0xc086232bdd7abcd2ULL),
          {from_bits(0x001000000000007cULL), from_bits(0x001000000000007bULL), from_bits(0x001000000000007cULL), from_bits(0x001000000000007bULL)});
    check(from_bits(0xc086232bdd7abcd3ULL),
          {from_bits(0x000ffffffffffe7cULL), from_bits(0x000ffffffffffe7bULL), from_bits(0x000ffffffffffe7cULL), from_bits(0x000ffffffffffe7bULL)});
    check(from_bits(0xc0874385446d71c2ULL),
          {from_bits(0x0000000000000001ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000002ULL), from_bits(0x0000000000000001ULL)});
    check(from_bits(0xc0874385446d71c3ULL),
          {from_bits(0x0000000000000001ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000002ULL), from_bits(0x0000000000000001ULL)});
    check(from_bits(0xc0874385446d71c4ULL),
          {from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL)});
    check(from_bits(0xc0874910d52d3050ULL),
          {from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL)});
    check(from_bits(0xc0874910d52d3051ULL),
          {from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL)});
    check(from_bits(0xc0874910d52d3052ULL),
          {from_bits(0x0000000000000000ULL), from_bits(0x0000000000000000ULL), from_bits(0x0000000000000001ULL), from_bits(0x0000000000000000ULL)});
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_trig_extremes() {
    static_assert(Same<PR, DoublePrecision>);
    const std::array modes{FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                           FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO};
    struct TrigCase {
        std::uint64_t input;
        std::uint64_t expected[3][4];
    };
    // Independent integer certificates: pi/2=2*(atan(1/2)+atan(1/3)),
    // scale 2^1800, alternating Taylor terms and outward quotient.
    // Tiny cases use strict analytic inequalities including signed zero.
    const TrigCase cases[] = {
        {0x0000000000000001ULL,
         {{0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000000000000001ULL, 0x0000000000000000ULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x0000000000000001ULL, 0x0000000000000001ULL, 0x0000000000000002ULL, 0x0000000000000001ULL}}},
        {0x8000000000000001ULL,
         {{0x8000000000000001ULL, 0x8000000000000001ULL, 0x8000000000000000ULL, 0x8000000000000000ULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x8000000000000001ULL, 0x8000000000000002ULL, 0x8000000000000001ULL, 0x8000000000000001ULL}}},
        {0x0010000000000000ULL,
         {{0x0010000000000000ULL, 0x000fffffffffffffULL, 0x0010000000000000ULL, 0x000fffffffffffffULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x0010000000000000ULL, 0x0010000000000000ULL, 0x0010000000000001ULL, 0x0010000000000000ULL}}},
        {0x8010000000000000ULL,
         {{0x8010000000000000ULL, 0x8010000000000000ULL, 0x800fffffffffffffULL, 0x800fffffffffffffULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x8010000000000000ULL, 0x8010000000000001ULL, 0x8010000000000000ULL, 0x8010000000000000ULL}}},
        {0x3e30000000000000ULL,
         {{0x3e30000000000000ULL, 0x3e2fffffffffffffULL, 0x3e30000000000000ULL, 0x3e2fffffffffffffULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x3e30000000000000ULL, 0x3e30000000000000ULL, 0x3e30000000000001ULL, 0x3e30000000000000ULL}}},
        {0xbe30000000000000ULL,
         {{0xbe30000000000000ULL, 0xbe30000000000000ULL, 0xbe2fffffffffffffULL, 0xbe2fffffffffffffULL},
         {0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0xbe30000000000000ULL, 0xbe30000000000001ULL, 0xbe30000000000000ULL, 0xbe30000000000000ULL}}},
        {0x3ff921fb54442d17ULL,
         {{0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x3cb469898cc51702ULL, 0x3cb469898cc51701ULL, 0x3cb469898cc51702ULL, 0x3cb469898cc51701ULL},
         {0x4329153d9443ed0bULL, 0x4329153d9443ed0bULL, 0x4329153d9443ed0cULL, 0x4329153d9443ed0bULL}}},
        {0x3ff921fb54442d18ULL,
         {{0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0x3c91a62633145c07ULL, 0x3c91a62633145c06ULL, 0x3c91a62633145c07ULL, 0x3c91a62633145c06ULL},
         {0x434d02967c31cdb5ULL, 0x434d02967c31cdb4ULL, 0x434d02967c31cdb5ULL, 0x434d02967c31cdb4ULL}}},
        {0x3ff921fb54442d19ULL,
         {{0x3ff0000000000000ULL, 0x3fefffffffffffffULL, 0x3ff0000000000000ULL, 0x3fefffffffffffffULL},
         {0xbca72cece675d1fdULL, 0xbca72cece675d1fdULL, 0xbca72cece675d1fcULL, 0xbca72cece675d1fcULL},
         {0xc33617a15494767aULL, 0xc33617a15494767bULL, 0xc33617a15494767aULL, 0xc33617a15494767aULL}}},
        {0x4330000000000000ULL,
         {{0x3febf996908bb506ULL, 0x3febf996908bb506ULL, 0x3febf996908bb507ULL, 0x3febf996908bb506ULL},
         {0xbfdf1300d681503fULL, 0xbfdf1300d6815040ULL, 0xbfdf1300d681503fULL, 0xbfdf1300d681503fULL},
         {0xbffccef2838da5caULL, 0xbffccef2838da5cbULL, 0xbffccef2838da5caULL, 0xbffccef2838da5caULL}}},
        {0x4415af1d78b58c40ULL,
         {{0xbfe4a5e605fd6450ULL, 0xbfe4a5e605fd6451ULL, 0xbfe4a5e605fd6450ULL, 0xbfe4a5e605fd6450ULL},
         {0x3fe872720fc60d3dULL, 0x3fe872720fc60d3dULL, 0x3fe872720fc60d3eULL, 0x3fe872720fc60d3dULL},
         {0xbfeb06fbbe995394ULL, 0xbfeb06fbbe995394ULL, 0xbfeb06fbbe995393ULL, 0xbfeb06fbbe995393ULL}}},
        {0xc415af1d78b58c40ULL,
         {{0x3fe4a5e605fd6450ULL, 0x3fe4a5e605fd6450ULL, 0x3fe4a5e605fd6451ULL, 0x3fe4a5e605fd6450ULL},
         {0x3fe872720fc60d3dULL, 0x3fe872720fc60d3dULL, 0x3fe872720fc60d3eULL, 0x3fe872720fc60d3dULL},
         {0x3feb06fbbe995394ULL, 0x3feb06fbbe995393ULL, 0x3feb06fbbe995394ULL, 0x3feb06fbbe995393ULL}}},
        {0x7fefffffffffffffULL,
         {{0x3f7452fc98b34e97ULL, 0x3f7452fc98b34e96ULL, 0x3f7452fc98b34e97ULL, 0x3f7452fc98b34e96ULL},
         {0xbfefffe62ecfab75ULL, 0xbfefffe62ecfab76ULL, 0xbfefffe62ecfab75ULL, 0xbfefffe62ecfab75ULL},
         {0xbf74530cfe729484ULL, 0xbf74530cfe729484ULL, 0xbf74530cfe729483ULL, 0xbf74530cfe729483ULL}}},
        {0xffefffffffffffffULL,
         {{0xbf7452fc98b34e97ULL, 0xbf7452fc98b34e97ULL, 0xbf7452fc98b34e96ULL, 0xbf7452fc98b34e96ULL},
         {0xbfefffe62ecfab75ULL, 0xbfefffe62ecfab76ULL, 0xbfefffe62ecfab75ULL, 0xbfefffe62ecfab75ULL},
         {0x3f74530cfe729484ULL, 0x3f74530cfe729483ULL, 0x3f74530cfe729484ULL, 0x3f74530cfe729483ULL}}},
    };
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto evaluate = [](unsigned operation, auto mode, FloatDP x) {
        if (operation == 0u)
            return sin(mode, x);
        if (operation == 1u)
            return cos(mode, x);
        return tan(mode, x);
    };
    for (const auto& entry: cases) {
        const FloatDP input(ExactDouble(std::bit_cast<double>(entry.input)), dp);
        for (unsigned operation = 0u; operation < 3u; ++operation) {
            for (std::size_t i = 0u; i < modes.size(); ++i) {
                const FloatDP actual = evaluate(operation, modes[i], input);
                const auto ambient = FloatDP::get_rounding_mode();
                ARIADNE_TESTING_PROVE(ambient == original_mode);
                if (ambient != original_mode)
                    FloatDP::set_rounding_mode(original_mode);
                const auto encoded = std::bit_cast<std::uint64_t>(actual.get_d());
                if (encoded != entry.expected[operation][i]) {
                    this->ctx().inspect("input encoding", entry.input);
                    this->ctx().inspect("operation index", operation);
                    this->ctx().inspect("rounding mode index", i);
                    this->ctx().inspect("actual encoding", encoded);
                    this->ctx().inspect("expected encoding", entry.expected[operation][i]);
                }
                ARIADNE_TESTING_EXPECT_EQUAL(encoded, entry.expected[operation][i]);
            }
            const Bounds<FloatDP> argument(input);
            const auto image = operation == 0u ? sin(argument) : operation == 1u ? cos(argument)
                                                                                 : tan(argument);
            ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw().get_d(),
                                         std::bit_cast<double>(entry.expected[operation][1]));
            ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw().get_d(),
                                         std::bit_cast<double>(entry.expected[operation][2]));
            const auto ambient = FloatDP::get_rounding_mode();
            ARIADNE_TESTING_PROVE(ambient == original_mode);
            if (ambient != original_mode)
                FloatDP::set_rounding_mode(original_mode);
        }
    }
    for (double input: {0.0, -0.0, std::numeric_limits<double>::infinity(),
                        -std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::quiet_NaN()}) {
        for (unsigned operation = 0u; operation < 3u; ++operation) {
            for (auto mode: modes) {
                const FloatDP actual = evaluate(operation, mode, FloatDP(ExactDouble(input), dp));
                if (std::isfinite(input)) {
                    const double expected = operation == 1u ? 1.0 : input;
                    ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(actual.get_d()),
                                                 std::bit_cast<std::uint64_t>(expected));
                } else {
                    ARIADNE_TESTING_PROVE(is_nan(actual));
                }
                const auto ambient = FloatDP::get_rounding_mode();
                ARIADNE_TESTING_PROVE(ambient == original_mode);
                if (ambient != original_mode)
                    FloatDP::set_rounding_mode(original_mode);
            }
        }
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_log_extremes() {
    static_assert(Same<PR, DoublePrecision>);
    const std::array modes{FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                           FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO};
    struct LogCase {
        std::uint64_t input;
        std::uint64_t expected[4];
    };
    // Independent exact rational powers of (y-1)/(y+1), with
    // outward sum and explicit tail at scale 2^256 (refine if needed).
    const LogCase cases[] = {
        {0x0000000000000001ULL,
         {0xc0874385446d71c3ULL, 0xc0874385446d71c4ULL, 0xc0874385446d71c3ULL, 0xc0874385446d71c3ULL}},
        {0x0000000000000002ULL,
         {0xc0873df9b3adb335ULL, 0xc0873df9b3adb335ULL, 0xc0873df9b3adb334ULL, 0xc0873df9b3adb334ULL}},
        {0x000fffffffffffffULL,
         {0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd3ULL, 0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd2ULL}},
        {0x0010000000000000ULL,
         {0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd3ULL, 0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd2ULL}},
        {0x0010000000000001ULL,
         {0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd3ULL, 0xc086232bdd7abcd2ULL, 0xc086232bdd7abcd2ULL}},
        {0x3fdfffffffffffffULL,
         {0xbfe62e42fefa39f0ULL, 0xbfe62e42fefa39f1ULL, 0xbfe62e42fefa39f0ULL, 0xbfe62e42fefa39f0ULL}},
        {0x3fe0000000000000ULL,
         {0xbfe62e42fefa39efULL, 0xbfe62e42fefa39f0ULL, 0xbfe62e42fefa39efULL, 0xbfe62e42fefa39efULL}},
        {0x3fe0000000000001ULL,
         {0xbfe62e42fefa39edULL, 0xbfe62e42fefa39eeULL, 0xbfe62e42fefa39edULL, 0xbfe62e42fefa39edULL}},
        {0x3fe6a09e667f3bccULL,
         {0xbfd62e42fefa39f1ULL, 0xbfd62e42fefa39f1ULL, 0xbfd62e42fefa39f0ULL, 0xbfd62e42fefa39f0ULL}},
        {0x3fe6a09e667f3bcdULL,
         {0xbfd62e42fefa39eeULL, 0xbfd62e42fefa39eeULL, 0xbfd62e42fefa39edULL, 0xbfd62e42fefa39edULL}},
        {0x3fe6a09e667f3bceULL,
         {0xbfd62e42fefa39ebULL, 0xbfd62e42fefa39ecULL, 0xbfd62e42fefa39ebULL, 0xbfd62e42fefa39ebULL}},
        {0x3fefffffffffffffULL,
         {0xbca0000000000000ULL, 0xbca0000000000001ULL, 0xbca0000000000000ULL, 0xbca0000000000000ULL}},
        {0x3ff0000000000000ULL,
         {0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL}},
        {0x3ff0000000000001ULL,
         {0x3cafffffffffffffULL, 0x3cafffffffffffffULL, 0x3cb0000000000000ULL, 0x3cafffffffffffffULL}},
        {0x3ffc000000000000ULL,
         {0x3fe1e85f5e7040d0ULL, 0x3fe1e85f5e7040d0ULL, 0x3fe1e85f5e7040d1ULL, 0x3fe1e85f5e7040d0ULL}},
        {0x3fffffffffffffffULL,
         {0x3fe62e42fefa39eeULL, 0x3fe62e42fefa39eeULL, 0x3fe62e42fefa39efULL, 0x3fe62e42fefa39eeULL}},
        {0x4000000000000000ULL,
         {0x3fe62e42fefa39efULL, 0x3fe62e42fefa39efULL, 0x3fe62e42fefa39f0ULL, 0x3fe62e42fefa39efULL}},
        {0x4000000000000001ULL,
         {0x3fe62e42fefa39f1ULL, 0x3fe62e42fefa39f1ULL, 0x3fe62e42fefa39f2ULL, 0x3fe62e42fefa39f1ULL}},
        {0x7fefffffffffffffULL,
         {0x40862e42fefa39efULL, 0x40862e42fefa39efULL, 0x40862e42fefa39f0ULL, 0x40862e42fefa39efULL}},
    };
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = FloatDP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatDP::set_rounding_mode(original_mode);
    };
    for (const auto& entry: cases) {
        const FloatDP input(ExactDouble(std::bit_cast<double>(entry.input)), dp);
        for (std::size_t i = 0u; i < modes.size(); ++i) {
            const FloatDP actual = log(modes[i], input);
            verify_ambient();
            const auto encoded = std::bit_cast<std::uint64_t>(actual.get_d());
            if (encoded != entry.expected[i]) {
                this->ctx().inspect("input encoding", entry.input);
                this->ctx().inspect("rounding mode index", i);
                this->ctx().inspect("actual encoding", encoded);
                this->ctx().inspect("expected encoding", entry.expected[i]);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(encoded, entry.expected[i]);
        }
        const auto image = log(Bounds<FloatDP>(input));
        ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw().get_d(), std::bit_cast<double>(entry.expected[1]));
        ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw().get_d(), std::bit_cast<double>(entry.expected[2]));
        verify_ambient();
    }
    // Reuse the cached log(2) enclosure in both signs, across binades
    // and all combinations of ambient/requested rounding mode. The frozen
    // oracle encodings, not a result of a preceding log call, remain the
    // reference. The scoped session also restores the original mode.
    for (const auto ambient: modes) {
        RoundingSession<FloatDP> session;
        session.set(ambient);
        for (const auto& entry: cases) {
            if (entry.input != 0x3fe0000000000000ULL &&
                entry.input != 0x4000000000000000ULL &&
                entry.input != 0x3fefffffffffffffULL &&
                entry.input != 0x7fefffffffffffffULL) {
                continue;
            }
            const FloatDP input(ExactDouble(std::bit_cast<double>(entry.input)), dp);
            for (std::size_t i = 0u; i < modes.size(); ++i) {
                const FloatDP actual = log(modes[i], input);
                ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(actual.get_d()), entry.expected[i]);
                ARIADNE_TESTING_PROVE(FloatDP::get_rounding_mode() == ambient);
            }
        }
    }
    verify_ambient();
    const double positive_infinity = std::numeric_limits<double>::infinity();
    const double quiet_nan_value = std::numeric_limits<double>::quiet_NaN();
    for (auto mode: modes) {
        for (double input: {0.0, -0.0}) {
            const FloatDP actual = log(mode, FloatDP(ExactDouble(input), dp));
            ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(actual.get_d()),
                                         std::bit_cast<std::uint64_t>(-positive_infinity));
            verify_ambient();
        }
        const FloatDP infinite_result = log(mode, FloatDP(ExactDouble(positive_infinity), dp));
        ARIADNE_TESTING_EXPECT_EQUAL(std::bit_cast<std::uint64_t>(infinite_result.get_d()),
                                     std::bit_cast<std::uint64_t>(positive_infinity));
        verify_ambient();
        ARIADNE_TESTING_PROVE(is_nan(log(mode, FloatDP(ExactDouble(quiet_nan_value), dp))));
        verify_ambient();
        for (double input: {-1.0, -std::numeric_limits<double>::denorm_min(), -positive_infinity}) {
            ARIADNE_TESTING_EXPECT_EXCEPTION(log(mode, FloatDP(ExactDouble(input), dp)));
            verify_ambient();
        }
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_inverse_trig_extremes() {
    static_assert(Same<PR, DoublePrecision>);
    const std::array modes{FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                           FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO};
    struct InverseCase {
        std::uint64_t input;
        std::uint64_t expected[3][4];
    };
    struct AtanCase {
        std::uint64_t input;
        std::uint64_t expected[4];
    };
    // Independent integer model at scale 2^256 (refined if needed):
    // pi/2=2*(atan(1/2)+atan(1/3)); for 1/2<t<=1 use
    // atan(t)=atan(1/2)+atan((2*t-1)/(2+t)). Exact rational
    // power multipliers, outward integer square-root brackets.
    // Tiny cases use strict analytic inequalities.
    const InverseCase cases[] = {
        {0x0000000000000000ULL,
         {{0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL},
         {0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x8000000000000000ULL,
         {{0x8000000000000000ULL, 0x8000000000000000ULL, 0x8000000000000000ULL, 0x8000000000000000ULL},
         {0x8000000000000000ULL, 0x8000000000000000ULL, 0x8000000000000000ULL, 0x8000000000000000ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x0000000000000001ULL,
         {{0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000000000000001ULL, 0x0000000000000000ULL},
         {0x0000000000000001ULL, 0x0000000000000001ULL, 0x0000000000000002ULL, 0x0000000000000001ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x8000000000000001ULL,
         {{0x8000000000000001ULL, 0x8000000000000001ULL, 0x8000000000000000ULL, 0x8000000000000000ULL},
         {0x8000000000000001ULL, 0x8000000000000002ULL, 0x8000000000000001ULL, 0x8000000000000001ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x000fffffffffffffULL,
         {{0x000fffffffffffffULL, 0x000ffffffffffffeULL, 0x000fffffffffffffULL, 0x000ffffffffffffeULL},
         {0x000fffffffffffffULL, 0x000fffffffffffffULL, 0x0010000000000000ULL, 0x000fffffffffffffULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x800fffffffffffffULL,
         {{0x800fffffffffffffULL, 0x800fffffffffffffULL, 0x800ffffffffffffeULL, 0x800ffffffffffffeULL},
         {0x800fffffffffffffULL, 0x8010000000000000ULL, 0x800fffffffffffffULL, 0x800fffffffffffffULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x0010000000000000ULL,
         {{0x0010000000000000ULL, 0x000fffffffffffffULL, 0x0010000000000000ULL, 0x000fffffffffffffULL},
         {0x0010000000000000ULL, 0x0010000000000000ULL, 0x0010000000000001ULL, 0x0010000000000000ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x8010000000000000ULL,
         {{0x8010000000000000ULL, 0x8010000000000000ULL, 0x800fffffffffffffULL, 0x800fffffffffffffULL},
         {0x8010000000000000ULL, 0x8010000000000001ULL, 0x8010000000000000ULL, 0x8010000000000000ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}}},
        {0x3e30000000000000ULL,
         {{0x3e30000000000000ULL, 0x3e2fffffffffffffULL, 0x3e30000000000000ULL, 0x3e2fffffffffffffULL},
         {0x3e30000000000000ULL, 0x3e30000000000000ULL, 0x3e30000000000001ULL, 0x3e30000000000000ULL},
         {0x3ff921fb53442d18ULL, 0x3ff921fb53442d18ULL, 0x3ff921fb53442d19ULL, 0x3ff921fb53442d18ULL}}},
        {0xbe30000000000000ULL,
         {{0xbe30000000000000ULL, 0xbe30000000000000ULL, 0xbe2fffffffffffffULL, 0xbe2fffffffffffffULL},
         {0xbe30000000000000ULL, 0xbe30000000000001ULL, 0xbe30000000000000ULL, 0xbe30000000000000ULL},
         {0x3ff921fb55442d18ULL, 0x3ff921fb55442d18ULL, 0x3ff921fb55442d19ULL, 0x3ff921fb55442d18ULL}}},
        {0x3e30000000000001ULL,
         {{0x3e30000000000001ULL, 0x3e30000000000000ULL, 0x3e30000000000001ULL, 0x3e30000000000000ULL},
         {0x3e30000000000001ULL, 0x3e30000000000001ULL, 0x3e30000000000002ULL, 0x3e30000000000001ULL},
         {0x3ff921fb53442d18ULL, 0x3ff921fb53442d18ULL, 0x3ff921fb53442d19ULL, 0x3ff921fb53442d18ULL}}},
        {0xbe30000000000001ULL,
         {{0xbe30000000000001ULL, 0xbe30000000000001ULL, 0xbe30000000000000ULL, 0xbe30000000000000ULL},
         {0xbe30000000000001ULL, 0xbe30000000000002ULL, 0xbe30000000000001ULL, 0xbe30000000000001ULL},
         {0x3ff921fb55442d18ULL, 0x3ff921fb55442d18ULL, 0x3ff921fb55442d19ULL, 0x3ff921fb55442d18ULL}}},
        {0x3fdfffffffffffffULL,
         {{0x3fddac670561bb4fULL, 0x3fddac670561bb4eULL, 0x3fddac670561bb4fULL, 0x3fddac670561bb4eULL},
         {0x3fe0c152382d7365ULL, 0x3fe0c152382d7364ULL, 0x3fe0c152382d7365ULL, 0x3fe0c152382d7364ULL},
         {0x3ff0c152382d7366ULL, 0x3ff0c152382d7365ULL, 0x3ff0c152382d7366ULL, 0x3ff0c152382d7365ULL}}},
        {0xbfdfffffffffffffULL,
         {{0xbfddac670561bb4fULL, 0xbfddac670561bb4fULL, 0xbfddac670561bb4eULL, 0xbfddac670561bb4eULL},
         {0xbfe0c152382d7365ULL, 0xbfe0c152382d7365ULL, 0xbfe0c152382d7364ULL, 0xbfe0c152382d7364ULL},
         {0x4000c152382d7365ULL, 0x4000c152382d7365ULL, 0x4000c152382d7366ULL, 0x4000c152382d7365ULL}}},
        {0x3fe0000000000000ULL,
         {{0x3fddac670561bb4fULL, 0x3fddac670561bb4fULL, 0x3fddac670561bb50ULL, 0x3fddac670561bb4fULL},
         {0x3fe0c152382d7366ULL, 0x3fe0c152382d7365ULL, 0x3fe0c152382d7366ULL, 0x3fe0c152382d7365ULL},
         {0x3ff0c152382d7366ULL, 0x3ff0c152382d7365ULL, 0x3ff0c152382d7366ULL, 0x3ff0c152382d7365ULL}}},
        {0xbfe0000000000000ULL,
         {{0xbfddac670561bb4fULL, 0xbfddac670561bb50ULL, 0xbfddac670561bb4fULL, 0xbfddac670561bb4fULL},
         {0xbfe0c152382d7366ULL, 0xbfe0c152382d7366ULL, 0xbfe0c152382d7365ULL, 0xbfe0c152382d7365ULL},
         {0x4000c152382d7366ULL, 0x4000c152382d7365ULL, 0x4000c152382d7366ULL, 0x4000c152382d7365ULL}}},
        {0x3fe0000000000001ULL,
         {{0x3fddac670561bb51ULL, 0x3fddac670561bb51ULL, 0x3fddac670561bb52ULL, 0x3fddac670561bb51ULL},
         {0x3fe0c152382d7367ULL, 0x3fe0c152382d7366ULL, 0x3fe0c152382d7367ULL, 0x3fe0c152382d7366ULL},
         {0x3ff0c152382d7365ULL, 0x3ff0c152382d7364ULL, 0x3ff0c152382d7365ULL, 0x3ff0c152382d7364ULL}}},
        {0xbfe0000000000001ULL,
         {{0xbfddac670561bb51ULL, 0xbfddac670561bb52ULL, 0xbfddac670561bb51ULL, 0xbfddac670561bb51ULL},
         {0xbfe0c152382d7367ULL, 0xbfe0c152382d7367ULL, 0xbfe0c152382d7366ULL, 0xbfe0c152382d7366ULL},
         {0x4000c152382d7366ULL, 0x4000c152382d7365ULL, 0x4000c152382d7366ULL, 0x4000c152382d7365ULL}}},
        {0x3fefffffffffffffULL,
         {{0x3fe921fb54442d18ULL, 0x3fe921fb54442d17ULL, 0x3fe921fb54442d18ULL, 0x3fe921fb54442d17ULL},
         {0x3ff921fb50442d18ULL, 0x3ff921fb50442d18ULL, 0x3ff921fb50442d19ULL, 0x3ff921fb50442d18ULL},
         {0x3e50000000000000ULL, 0x3e50000000000000ULL, 0x3e50000000000001ULL, 0x3e50000000000000ULL}}},
        {0xbfefffffffffffffULL,
         {{0xbfe921fb54442d18ULL, 0xbfe921fb54442d18ULL, 0xbfe921fb54442d17ULL, 0xbfe921fb54442d17ULL},
         {0xbff921fb50442d18ULL, 0xbff921fb50442d19ULL, 0xbff921fb50442d18ULL, 0xbff921fb50442d18ULL},
         {0x400921fb52442d18ULL, 0x400921fb52442d18ULL, 0x400921fb52442d19ULL, 0x400921fb52442d18ULL}}},
        {0x3ff0000000000000ULL,
         {{0x3fe921fb54442d18ULL, 0x3fe921fb54442d18ULL, 0x3fe921fb54442d19ULL, 0x3fe921fb54442d18ULL},
         {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL},
         {0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL, 0x0000000000000000ULL}}},
        {0xbff0000000000000ULL,
         {{0xbfe921fb54442d18ULL, 0xbfe921fb54442d19ULL, 0xbfe921fb54442d18ULL, 0xbfe921fb54442d18ULL},
         {0xbff921fb54442d18ULL, 0xbff921fb54442d19ULL, 0xbff921fb54442d18ULL, 0xbff921fb54442d18ULL},
         {0x400921fb54442d18ULL, 0x400921fb54442d18ULL, 0x400921fb54442d19ULL, 0x400921fb54442d18ULL}}},
    };
    const AtanCase atan_cases[] = {
        {0x3ff0000000000001ULL, {0x3fe921fb54442d19ULL, 0x3fe921fb54442d19ULL, 0x3fe921fb54442d1aULL, 0x3fe921fb54442d19ULL}},
        {0xbff0000000000001ULL, {0xbfe921fb54442d19ULL, 0xbfe921fb54442d1aULL, 0xbfe921fb54442d19ULL, 0xbfe921fb54442d19ULL}},
        {0x4415af1d78b58c40ULL, {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}},
        {0xc415af1d78b58c40ULL, {0xbff921fb54442d18ULL, 0xbff921fb54442d19ULL, 0xbff921fb54442d18ULL, 0xbff921fb54442d18ULL}},
        {0x7fefffffffffffffULL, {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}},
        {0xffefffffffffffffULL, {0xbff921fb54442d18ULL, 0xbff921fb54442d19ULL, 0xbff921fb54442d18ULL, 0xbff921fb54442d18ULL}},
        {0x7ff0000000000000ULL, {0x3ff921fb54442d18ULL, 0x3ff921fb54442d18ULL, 0x3ff921fb54442d19ULL, 0x3ff921fb54442d18ULL}},
        {0xfff0000000000000ULL, {0xbff921fb54442d18ULL, 0xbff921fb54442d19ULL, 0xbff921fb54442d18ULL, 0xbff921fb54442d18ULL}},
    };
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto evaluate = [](unsigned operation, auto mode, FloatDP x) {
        if (operation == 0u)
            return atan(mode, x);
        if (operation == 1u)
            return asin(mode, x);
        return acos(mode, x);
    };
    const auto verify_ambient = [&]() {
        const auto ambient = FloatDP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatDP::set_rounding_mode(original_mode);
    };
    const auto check = [&](std::uint64_t input_bits, unsigned operation,
                           std::size_t mode_index, std::uint64_t expected) {
        const FloatDP input(ExactDouble(std::bit_cast<double>(input_bits)), dp);
        const FloatDP actual = evaluate(operation, modes[mode_index], input);
        verify_ambient();
        const auto encoded = std::bit_cast<std::uint64_t>(actual.get_d());
        if (encoded != expected) {
            this->ctx().inspect("input encoding", input_bits);
            this->ctx().inspect("operation index", operation);
            this->ctx().inspect("rounding mode index", mode_index);
            this->ctx().inspect("actual encoding", encoded);
            this->ctx().inspect("expected encoding", expected);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(encoded, expected);
    };
    const auto check_bounds = [&](std::uint64_t input_bits, unsigned operation,
                                  const std::uint64_t (&expected)[4]) {
        const Bounds<FloatDP> argument(FloatDP(ExactDouble(std::bit_cast<double>(input_bits)), dp));
        const auto image = operation == 0u ? atan(argument) : operation == 1u ? asin(argument)
                                                                              : acos(argument);
        ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw().get_d(), std::bit_cast<double>(expected[1]));
        ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw().get_d(), std::bit_cast<double>(expected[2]));
        verify_ambient();
    };
    for (const auto& entry: cases) {
        for (unsigned operation = 0u; operation < 3u; ++operation) {
            for (std::size_t i = 0u; i < modes.size(); ++i)
                check(entry.input, operation, i, entry.expected[operation][i]);
            check_bounds(entry.input, operation, entry.expected[operation]);
        }
    }
    for (const auto& entry: atan_cases) {
        for (std::size_t i = 0u; i < modes.size(); ++i)
            check(entry.input, 0u, i, entry.expected[i]);
        check_bounds(entry.input, 0u, entry.expected);
    }
    const double quiet_nan_value = std::numeric_limits<double>::quiet_NaN();
    const double positive_infinity = std::numeric_limits<double>::infinity();
    for (auto mode: modes) {
        for (unsigned operation = 0u; operation < 3u; ++operation) {
            ARIADNE_TESTING_PROVE(is_nan(evaluate(operation, mode, FloatDP(ExactDouble(quiet_nan_value), dp))));
            verify_ambient();
        }
        for (double input: {std::nextafter(1.0, 2.0), -std::nextafter(1.0, 2.0),
                            positive_infinity, -positive_infinity}) {
            const FloatDP argument(ExactDouble(input), dp);
            ARIADNE_TESTING_EXPECT_EXCEPTION(asin(mode, argument));
            verify_ambient();
            ARIADNE_TESTING_EXPECT_EXCEPTION(acos(mode, argument));
            verify_ambient();
        }
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_bounds_oracles() {
    static_assert(Same<PR, DoublePrecision>);
    using B = Bounds<FloatDP>;
    struct Family {
        const char* path;
        std::size_t rows;
        unsigned operation;
    };
    const Family families[] = {
        {         ARIADNE_TEST_DATA_DIR "/floatmp_exp.tsv",  320u, 0u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_exp_grid.tsv", 1020u, 0u},
        {ARIADNE_TEST_DATA_DIR "/floatmp_centered_exp.tsv",  568u, 0u},
        {         ARIADNE_TEST_DATA_DIR "/floatmp_log.tsv",  452u, 1u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_log_grid.tsv",  508u, 1u},
        {         ARIADNE_TEST_DATA_DIR "/floatmp_sin.tsv", 1080u, 2u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_sin_grid.tsv", 1020u, 2u},
        {         ARIADNE_TEST_DATA_DIR "/floatmp_cos.tsv", 1080u, 3u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_cos_grid.tsv", 1020u, 3u},
        {         ARIADNE_TEST_DATA_DIR "/floatmp_tan.tsv", 1216u, 4u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_tan_grid.tsv", 1020u, 4u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_atan.tsv", 1348u, 5u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_asin.tsv",  728u, 6u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_acos.tsv",  728u, 7u}
    };
    const auto evaluate = [](unsigned operation, const B& argument) {
        switch (operation) {
            case 0u:
                return exp(argument);
            case 1u:
                return log(argument);
            case 2u:
                return sin(argument);
            case 3u:
                return cos(argument);
            case 4u:
                return tan(argument);
            case 5u:
                return atan(argument);
            case 6u:
                return asin(argument);
            case 7u:
                return acos(argument);
            default:
                throw std::logic_error("Unknown Bounds oracle operation");
        }
    };
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = FloatDP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatDP::set_rounding_mode(original_mode);
    };
    std::size_t singleton_checks = 0u;
    for (const auto& family: families) {
        const auto golden = load_floatmp_golden_rows(family.path, family.rows);
        for (const auto& [key, expected]: golden) {
            if (key.bits != 53u || (key.mode != 'D' && key.mode != 'U'))
                continue;
            const FloatDP input(ExactDouble(nearest_binary64_oracle_input(key.input)), dp);
            const B image = evaluate(family.operation, B(input));
            verify_ambient();
            const auto endpoint = key.mode == 'D' ? image.lower_raw() : image.upper_raw();
            if (static_cast<Rational>(endpoint) != expected) {
                this->ctx().inspect("fixture", std::string(family.path));
                this->ctx().inspect("input", key.input);
                this->ctx().inspect("mode", std::string(1u, key.mode));
                this->ctx().inspect("actual", endpoint);
                this->ctx().inspect("expected", expected);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(endpoint), expected);
            ++singleton_checks;
        }
    }
    ARIADNE_TESTING_EXPECT_EQUAL(singleton_checks, 2982u);

    // Independent critical-point oracle on the ordinary dyadic grid.
    // 3.14159265358979323846264338327950288 < pi <
    // 3.14159265358979323846264338327950289; endpoints are exact rationals.
    const Rational pi_lower(Integer(String("314159265358979323846264338327950288")),
                            Integer(String("100000000000000000000000000000000000")));
    const Rational pi_upper(Integer(String("314159265358979323846264338327950289")),
                            Integer(String("100000000000000000000000000000000000")));
    const auto critical_mask = [&](const Rational& a, const Rational& b) {
        unsigned mask = 0u;
        for (int j = -5; j <= 5; ++j) {
            const Rational first = Rational(j, 2) * pi_lower;
            const Rational last = Rational(j, 2) * pi_upper;
            const Rational lo = min(first, last), hi = max(first, last);
            if (a <= lo && hi <= b)
                mask |= 1u << static_cast<unsigned>((j + 8) % 4);
            else
                ARIADNE_TESTING_PROVE(hi < a || b < lo);
        }
        return mask;
    };
    const std::array<const char*, 3u> grids{
        ARIADNE_TEST_DATA_DIR "/floatdp_sin_grid.tsv",
        ARIADNE_TEST_DATA_DIR "/floatdp_cos_grid.tsv",
        ARIADNE_TEST_DATA_DIR "/floatdp_tan_grid.tsv"};
    const FloatDP infinity_value = FloatDP::inf(dp);
    std::size_t interval_checks = 0u;
    for (unsigned operation = 0u; operation < grids.size(); ++operation) {
        const auto golden = load_floatmp_golden_rows(grids[operation], 1020u);
        const auto check = [&](int i, int j) {
            const Rational a(i, 16), b(j, 16);
            const unsigned mask = critical_mask(a, b);
            const B argument(FloatDP(ExactDouble(a.get_d()), dp),
                             FloatDP(ExactDouble(b.get_d()), dp));
            const B image = evaluate(operation + 2u, argument);
            verify_ambient();
            if (operation == 2u && (mask & 10u) != 0u) {
                ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw(), -infinity_value);
                ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw(), infinity_value);
            } else {
                const Rational& ad = golden.at(FloatMPGoldenKey{53u, 'D', a});
                const Rational& bd = golden.at(FloatMPGoldenKey{53u, 'D', b});
                const Rational& au = golden.at(FloatMPGoldenKey{53u, 'U', a});
                const Rational& bu = golden.at(FloatMPGoldenKey{53u, 'U', b});
                const bool minimum = operation == 0u ? (mask & 8u) != 0u : operation == 1u && (mask & 4u) != 0u;
                const bool maximum = operation == 0u ? (mask & 2u) != 0u : operation == 1u && (mask & 1u) != 0u;
                const Rational expected_lower = minimum ? Rational(-1) : min(ad, bd);
                const Rational expected_upper = maximum ? Rational(1) : max(au, bu);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
            }
            ++interval_checks;
        };
        for (int k = -127; k < 127; ++k)
            check(k, k + 1);
        // Wide intervals, including multiple periods and translated extrema.
        check(-127, 127);
        check(-127, -1);
        check(1, 127);
        check(-60, 60);
        check(-127, -40);
        check(40, 127);
        const FloatDP huge(ExactDouble(std::numeric_limits<double>::max()), dp);
        const FloatDP huge_predecessor(ExactDouble(std::nextafter(huge.get_d(), 0.0)), dp);
        const B huge_interval(huge_predecessor, huge);
        const B huge_image = evaluate(operation + 2u, huge_interval);
        const B unbounded_image = evaluate(operation + 2u, B(-infinity_value, infinity_value));
        const FloatDP limit = operation == 2u ? infinity_value : FloatDP(1, dp);
        ARIADNE_TESTING_EXPECT_EQUAL(huge_image.lower_raw(), -limit);
        ARIADNE_TESTING_EXPECT_EQUAL(huge_image.upper_raw(), limit);
        ARIADNE_TESTING_EXPECT_EQUAL(unbounded_image.lower_raw(), -limit);
        ARIADNE_TESTING_EXPECT_EQUAL(unbounded_image.upper_raw(), limit);
        verify_ambient();
    }
    ARIADNE_TESTING_EXPECT_EQUAL(interval_checks, 780u);
}

template<class PR>
Void TestFloatRounding<PR>::test_floatdp_monotone_bounds_oracles() {
    static_assert(Same<PR, DoublePrecision>);
    using B = Bounds<FloatDP>;
    struct Family {
        const char* path;
        std::size_t rows;
        std::size_t inputs;
        unsigned operation;
    };
    const Family families[] = {
        {         ARIADNE_TEST_DATA_DIR "/floatmp_exp.tsv",  320u,  20u, 0u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_exp_grid.tsv", 1020u, 255u, 0u},
        {ARIADNE_TEST_DATA_DIR "/floatmp_centered_exp.tsv",  568u,  30u, 0u},
        {         ARIADNE_TEST_DATA_DIR "/floatmp_log.tsv",  452u,  25u, 1u},
        {    ARIADNE_TEST_DATA_DIR "/floatdp_log_grid.tsv",  508u, 127u, 1u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_atan.tsv", 1348u,  67u, 2u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_asin.tsv",  728u,  39u, 3u},
        {        ARIADNE_TEST_DATA_DIR "/floatmp_acos.tsv",  728u,  39u, 4u}
    };
    const auto evaluate = [](unsigned operation, const B& argument) {
        switch (operation) {
            case 0u:
                return exp(argument);
            case 1u:
                return log(argument);
            case 2u:
                return atan(argument);
            case 3u:
                return asin(argument);
            case 4u:
                return acos(argument);
            default:
                throw std::logic_error("Unknown monotone Bounds oracle operation");
        }
    };
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = FloatDP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatDP::set_rounding_mode(original_mode);
    };
    const auto raw_input = [](const Rational& source) {
        return FloatDP(ExactDouble(nearest_binary64_oracle_input(source)), dp);
    };
    std::size_t interval_checks = 0u;
    for (const auto& family: families) {
        const auto golden = load_floatmp_golden_rows(family.path, family.rows);
        std::vector<Rational> inputs;
        // The golden map orders a fixed precision and mode by exact source.
        for (const auto& [key, expected]: golden) {
            if (key.bits == 53u && key.mode == 'D') {
                inputs.push_back(key.input);
                // Require the matching upward oracle, even for coincident
                // nearest-binary64 images of distinct rational sources.
                static_cast<void>(golden.at(FloatMPGoldenKey{53u, 'U', key.input}));
                static_cast<void>(expected);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(inputs.size(), family.inputs);
        if (inputs.size() != family.inputs)
            throw std::runtime_error("Incomplete monotone Bounds oracle");
        const auto check = [&](const Rational& a, const Rational& b) {
            const B argument(raw_input(a), raw_input(b));
            const B image = evaluate(family.operation, argument);
            verify_ambient();
            // acos is decreasing; the other four functions are increasing.
            const bool decreasing = family.operation == 4u;
            const auto& expected_lower = golden.at(FloatMPGoldenKey{53u, 'D', decreasing ? b : a});
            const auto& expected_upper = golden.at(FloatMPGoldenKey{53u, 'U', decreasing ? a : b});
            if (static_cast<Rational>(image.lower_raw()) != expected_lower ||
                static_cast<Rational>(image.upper_raw()) != expected_upper) {
                this->ctx().inspect("fixture", std::string(family.path));
                this->ctx().inspect("lower source", a);
                this->ctx().inspect("upper source", b);
                this->ctx().inspect("image", image);
            }
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
            ++interval_checks;
        };
        for (std::size_t i = 1u; i < inputs.size(); ++i)
            check(inputs[i - 1u], inputs[i]);
        check(inputs.front(), inputs.back());

        if (family.operation == 3u || family.operation == 4u) {
            // Preserve the established domain-intersection contract.
            for (int side: {-1, 0, 1}) {
                const Rational a(side <= 0 ? -1 : 0);
                const Rational b(side >= 0 ? 1 : 0);
                const B argument(FloatDP(side <= 0 ? -2 : 0, dp),
                                 FloatDP(side >= 0 ? 2 : 0, dp));
                const B image = evaluate(family.operation, argument);
                verify_ambient();
                const bool decreasing = family.operation == 4u;
                const auto& expected_lower = golden.at(FloatMPGoldenKey{53u, 'D', decreasing ? b : a});
                const auto& expected_upper = golden.at(FloatMPGoldenKey{53u, 'U', decreasing ? a : b});
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
            }
            for (int side: {-1, 1}) {
                const B argument(FloatDP(side < 0 ? -3 : 2, dp),
                                 FloatDP(side < 0 ? -2 : 3, dp));
                const B image = evaluate(family.operation, argument);
                verify_ambient();
                ARIADNE_TESTING_PROVE(image.lower_raw() > image.upper_raw());
            }
        }
    }
    ARIADNE_TESTING_EXPECT_EQUAL(interval_checks, 602u);

    // Extended endpoint conventions, independent of the scalar results.
    const FloatDP infinity_value = FloatDP::inf(dp);
    const FloatDP zero_value(0, dp);
    const B exp_image = exp(B(-infinity_value, infinity_value));
    ARIADNE_TESTING_EXPECT_EQUAL(exp_image.lower_raw(), zero_value);
    ARIADNE_TESTING_EXPECT_EQUAL(exp_image.upper_raw(), infinity_value);
    verify_ambient();
    const B log_image = log(B(zero_value, infinity_value));
    ARIADNE_TESTING_EXPECT_EQUAL(log_image.lower_raw(), -infinity_value);
    ARIADNE_TESTING_EXPECT_EQUAL(log_image.upper_raw(), infinity_value);
    verify_ambient();
    const B atan_image = atan(B(-infinity_value, infinity_value));
    const FloatDP half_pi_upper(ExactDouble(std::bit_cast<double>(std::uint64_t{0x3ff921fb54442d19ULL})), dp);
    ARIADNE_TESTING_EXPECT_EQUAL(atan_image.lower_raw(), -half_pi_upper);
    ARIADNE_TESTING_EXPECT_EQUAL(atan_image.upper_raw(), half_pi_upper);
    verify_ambient();
}

template<class PR>
Void TestFloatRounding<PR>::test_floatmp_trig_bounds_oracles(
    const char* path, std::size_t rows, unsigned operation) {
    static_assert(Same<PR, MultiplePrecision>);
    using B = Bounds<FloatMP>;
    const auto evaluate = [operation](const B& argument) {
        if (operation == 0u)
            return sin(argument);
        if (operation == 1u)
            return cos(argument);
        return tan(argument);
    };
    // Independent pi/2 enclosure: 2*(atan(1/2)+atan(1/3)).
    // Each alternating rational term was rounded outward at scale 2^1400;
    // the first omitted term bounds the tail. No production pi is used.
    const Integer scale(String("27669029702758120146491942186874884129832195596687593922941153328644615037061218897472958124908361305229397532165999293867885545372978607205176630181452676933921073841230450143984178961558051196639818353232501575334232440224365258413261224549068647496733893492858693838936019366894056124879628942806188005563423883960767413509787430715244414672882018609567819742394979958289448147350615740681597522011228581960985268453376"));
    const Rational half_pi_lower(Integer(String("43462410223071345360909576011862240337982196919972617725808644399562904102239273517578431681847085380324905883968853743801721844822585858628453729139401219834094436172907261889487894685393189879098654819333670189519427476600812378128389168297087684577129571113225988153270280344960501598032399824768795362958854053418727191985460074724208317441095666048889150212401553313025929382668610426099060008365829698051235393055694")), scale);
    const Rational half_pi_upper(Integer(String("43462410223071345360909576011862240337982196919972617725808644399562904102239273517578431681847085380324905883968853743801721844822585858628453729139401219834094436172907261889487894685393189879098654819333670189519427476600812378128389168297087684577129571113225988153270280344960501598032399824768795362958854053418727191985460074724208317441095666048889150212401553313025929382668610426099060008365829698051235393057964")), scale);
    const auto critical_mask = [&](const Rational& a, const Rational& b) {
        unsigned mask = 0u;
        // All finite fixture inputs lie in [-3.5,3.5].
        ARIADNE_TESTING_PROVE(a >= Rational(-4) && b <= Rational(4));
        for (int j = -3; j <= 3; ++j) {
            const Rational first = Rational(j) * half_pi_lower;
            const Rational last = Rational(j) * half_pi_upper;
            const Rational lo = min(first, last), hi = max(first, last);
            if (a <= lo && hi <= b)
                mask |= 1u << static_cast<unsigned>((j + 4) % 4);
            else
                ARIADNE_TESTING_PROVE(hi < a || b < lo);
        }
        return mask;
    };
    const auto original_mode = FloatMP::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = FloatMP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatMP::set_rounding_mode(original_mode);
    };
    const auto golden = load_floatmp_golden_rows(path, rows);
    std::map<std::size_t, std::vector<Rational>> inputs;
    for (const auto& [key, expected]: golden) {
        if (key.mode == 'D') {
            inputs[key.bits].push_back(key.input);
            static_cast<void>(golden.at(FloatMPGoldenKey{key.bits, 'U', key.input}));
            static_cast<void>(expected);
        }
    }
    std::size_t singleton_checks = 0u;
    std::size_t interval_checks = 0u;
    for (const auto& [bits, keys]: inputs) {
        const MultiplePrecision precision_value(bits);
        const auto raw_input = [&](const Rational& source_value) {
            return FloatMP(source_value, near, precision_value);
        };
        const auto check = [&](const Rational& a, const Rational& b) {
            const FloatMP left = raw_input(a), right = raw_input(b);
            const unsigned mask = critical_mask(static_cast<Rational>(left),
                                                static_cast<Rational>(right));
            const B image = evaluate(B(left, right));
            verify_ambient();
            if (operation == 2u && (mask & 10u) != 0u) {
                const FloatMP infinity_value = FloatMP::inf(precision_value);
                ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw(), -infinity_value);
                ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw(), infinity_value);
            } else {
                const auto& ad = golden.at(FloatMPGoldenKey{bits, 'D', a});
                const auto& bd = golden.at(FloatMPGoldenKey{bits, 'D', b});
                const auto& au = golden.at(FloatMPGoldenKey{bits, 'U', a});
                const auto& bu = golden.at(FloatMPGoldenKey{bits, 'U', b});
                const bool minimum = operation == 0u ? (mask & 8u) != 0u : operation == 1u && (mask & 4u) != 0u;
                const bool maximum = operation == 0u ? (mask & 2u) != 0u : operation == 1u && (mask & 1u) != 0u;
                const Rational expected_lower = minimum ? Rational(-1) : min(ad, bd);
                const Rational expected_upper = maximum ? Rational(1) : max(au, bu);
                if (static_cast<Rational>(image.lower_raw()) != expected_lower ||
                    static_cast<Rational>(image.upper_raw()) != expected_upper) {
                    this->ctx().inspect("precision", bits);
                    this->ctx().inspect("lower source", a);
                    this->ctx().inspect("upper source", b);
                    this->ctx().inspect("image", image);
                }
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
                ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
            }
        };
        for (const auto& key: keys) {
            check(key, key);
            ++singleton_checks;
        }
        for (std::size_t i = 1u; i < keys.size(); ++i) {
            check(keys[i - 1u], keys[i]);
            ++interval_checks;
        }
        check(keys.front(), keys.back());
        ++interval_checks;
    }
    ARIADNE_TESTING_EXPECT_EQUAL(singleton_checks, rows / 4u);
    ARIADNE_TESTING_EXPECT_EQUAL(interval_checks, rows / 4u);

    // At 53 bits, adjacent values at 2^200 are separated by 2^148,
    // hence span all critical sectors. Include the reflected interval
    // and an unbounded interval. No scalar oracle at huge x is needed.
    const MultiplePrecision precision_value(53_bits);
    const FloatMP huge(ExactDouble(0x1p200), precision_value);
    const FloatMP successor(ExactDouble(0x1.0000000000001p200), precision_value);
    const FloatMP infinity_value = FloatMP::inf(precision_value);
    const FloatMP limit = operation == 2u ? infinity_value : FloatMP(1, precision_value);
    for (const B& argument: {B(huge, successor), B(-successor, -huge),
                             B(-infinity_value, infinity_value)}) {
        const B image = evaluate(argument);
        ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw(), -limit);
        ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw(), limit);
        verify_ambient();
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_bounds_log_sqrt_domain() {
    using B = Bounds<Float>;
    const Float zero_value(0, precision), one_value(1, precision);
    const Float two_value(2, precision), four_value(4, precision);
    const Float infinity_value = Float::inf(precision);
    const Float nan_value = Float::nan(precision);
    const auto original_mode = Float::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = Float::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            Float::set_rounding_mode(original_mode);
    };
    const auto check = [&](const B& image, const Float& expected_lower, const Float& expected_upper) {
        ARIADNE_TESTING_EXPECT_EQUAL(image.lower_raw(), expected_lower);
        ARIADNE_TESTING_EXPECT_EQUAL(image.upper_raw(), expected_upper);
        ARIADNE_TESTING_EXPECT_EQUAL(image.precision(), precision);
        verify_ambient();
    };
    // Real domain intersection, with the established extended log(0).
    check(sqrt(B(-one_value, four_value)), zero_value, two_value);
    check(sqrt(B(-infinity_value, four_value)), zero_value, two_value);
    check(sqrt(B(-one_value, zero_value)), zero_value, zero_value);
    check(sqrt(B(zero_value)), zero_value, zero_value);
    check(sqrt(B(one_value, four_value)), one_value, two_value);
    check(sqrt(B(-infinity_value, infinity_value)), zero_value, infinity_value);
    check(sqrt(B(infinity_value)), infinity_value, infinity_value);
    check(log(B(-one_value, one_value)), -infinity_value, zero_value);
    check(log(B(-infinity_value, one_value)), -infinity_value, zero_value);
    check(log(B(-one_value, zero_value)), -infinity_value, -infinity_value);
    check(log(B(zero_value)), -infinity_value, -infinity_value);
    check(log(B(one_value)), zero_value, zero_value);
    check(log(B(-infinity_value, infinity_value)), -infinity_value, infinity_value);
    check(log(B(infinity_value)), infinity_value, infinity_value);
    for (const B& argument: {B(-four_value, -one_value), B(-infinity_value, -one_value),
                             B(-infinity_value), B(four_value, one_value),
                             B(one_value, -one_value)}) {
        check(sqrt(argument), one_value, -one_value);
        check(log(argument), one_value, -one_value);
    }
    for (const B& argument: {B(nan_value), B(nan_value, one_value), B(one_value, nan_value)}) {
        const auto root_image = sqrt(argument);
        ARIADNE_TESTING_PROVE(is_nan(root_image.lower_raw()) && is_nan(root_image.upper_raw()));
        verify_ambient();
        const auto log_image = log(argument);
        ARIADNE_TESTING_PROVE(is_nan(log_image.lower_raw()) && is_nan(log_image.upper_raw()));
        verify_ambient();
    }
    // Raw scalar policy is intentionally NOT unified: FloatDP throws
    // on negative arguments, FloatMP returns NaN. Test all four modes.
    for (auto mode: {Float::ROUND_TO_NEAREST, Float::ROUND_DOWNWARD,
                     Float::ROUND_UPWARD, Float::ROUND_TOWARD_ZERO}) {
        for (const Float& argument: {-one_value, -infinity_value}) {
            if constexpr (Same<PR, DoublePrecision>) {
                ARIADNE_TESTING_EXPECT_EXCEPTION(sqrt(mode, argument));
                verify_ambient();
                ARIADNE_TESTING_EXPECT_EXCEPTION(log(mode, argument));
            } else {
                ARIADNE_TESTING_PROVE(is_nan(sqrt(mode, argument)));
                verify_ambient();
                ARIADNE_TESTING_PROVE(is_nan(log(mode, argument)));
            }
            verify_ambient();
        }
        ARIADNE_TESTING_PROVE(is_nan(sqrt(mode, nan_value)));
        verify_ambient();
        ARIADNE_TESTING_PROVE(is_nan(log(mode, nan_value)));
        verify_ambient();
        ARIADNE_TESTING_EXPECT_EQUAL(sqrt(mode, zero_value), zero_value);
        verify_ambient();
        ARIADNE_TESTING_EXPECT_EQUAL(log(mode, zero_value), -infinity_value);
        verify_ambient();
    }
    if constexpr (Same<PR, DoublePrecision>) {
        // Exact squares of powers of two, including the least subnormal.
        const Float least(ExactDouble(0x1p-1074), precision);
        const Float normal(ExactDouble(0x1p-1022), precision);
        const Float least_root(ExactDouble(0x1p-537), precision);
        const Float normal_root(ExactDouble(0x1p-511), precision);
        check(sqrt(B(least)), least_root, least_root);
        check(sqrt(B(normal)), normal_root, normal_root);
        check(sqrt(B(least, normal)), least_root, normal_root);
        check(sqrt(B(-one_value, least)), zero_value, least_root);
    }
}

template<class PR>
Void TestFloatRounding<PR>::test_bounds_sqrt_oracles() {
    using B = Bounds<Float>;
    const auto golden = load_floatmp_golden_rows(ARIADNE_FLOATMP_SQRT_ORACLE_PATH, 300u);
    std::map<std::size_t, std::vector<Rational>> inputs;
    for (const auto& [key, expected]: golden) {
        if (key.mode != 'D')
            continue;
        if constexpr (Same<PR, DoublePrecision>) {
            // The +/-2000 exponent cases are FloatMP-only. Keep every
            // p=53 fixture input in the binary64 normal range.
            if (key.bits != 53u ||
                key.input < Rational(ExactDouble(std::numeric_limits<double>::min())) ||
                key.input > Rational(ExactDouble(std::numeric_limits<double>::max())))
                continue;
        }
        inputs[key.bits].push_back(key.input);
        static_cast<void>(golden.at(FloatMPGoldenKey{key.bits, 'U', key.input}));
        static_cast<void>(expected);
    }
    const auto original_mode = Float::get_rounding_mode();
    std::size_t singleton_checks = 0u, interval_checks = 0u;
    for (const auto& [bits, keys]: inputs) {
        const PR precision_value = [&]() {
            if constexpr (Same<PR, DoublePrecision>)
                return precision;
            else
                return PR(bits);
        }();
        const auto raw_input = [&](const Rational& source_value) {
            // Unlike other fixtures, sqrt keys are already rounded dyadics.
            const Float input(source_value, near, precision_value);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(input), source_value);
            return input;
        };
        const auto check = [&](const Rational& a, const Rational& b) {
            const B image = sqrt(B(raw_input(a), raw_input(b)));
            const auto& expected_lower = golden.at(FloatMPGoldenKey{bits, 'D', a});
            const auto& expected_upper = golden.at(FloatMPGoldenKey{bits, 'U', b});
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
            const auto ambient = Float::get_rounding_mode();
            ARIADNE_TESTING_PROVE(ambient == original_mode);
            if (ambient != original_mode)
                Float::set_rounding_mode(original_mode);
        };
        for (const auto& key: keys) {
            check(key, key);
            ++singleton_checks;
        }
        for (std::size_t i = 1u; i < keys.size(); ++i) {
            check(keys[i - 1u], keys[i]);
            ++interval_checks;
        }
        check(keys.front(), keys.back());
        ++interval_checks;
    }
    const std::size_t expected_count = Same<PR, DoublePrecision> ? 13u : 75u;
    ARIADNE_TESTING_EXPECT_EQUAL(singleton_checks, expected_count);
    ARIADNE_TESTING_EXPECT_EQUAL(interval_checks, expected_count);
}

template<class PR>
template<class Scalar, class Hull>
Void TestFloatRounding<PR>::test_historical_binary64_audit(
    const char* primary_path, std::size_t primary_rows,
    const char* supplement_path, std::size_t supplement_rows, int first, int last,
    std::size_t expected_points, double (*raw)(double), Scalar scalar, Hull hull) {
    static_assert(Same<PR, DoublePrecision>);
    auto golden = load_floatmp_golden_rows(primary_path, primary_rows);
    if (supplement_path != nullptr) {
        const auto extra = load_floatmp_golden_rows(supplement_path, supplement_rows);
        for (const auto& [key, expected]: extra) {
            const auto [entry, inserted] = golden.emplace(key, expected);
            if (!inserted && entry->second != expected)
                throw std::runtime_error("Conflicting historical audit references");
        }
    }
    const std::array modes{FloatDP::ROUND_TO_NEAREST, FloatDP::ROUND_DOWNWARD,
                           FloatDP::ROUND_UPWARD, FloatDP::ROUND_TOWARD_ZERO};
    constexpr std::array<char, 4u> labels{'N', 'D', 'U', 'Z'};
    const auto original_mode = FloatDP::get_rounding_mode();
    const auto verify_ambient = [&]() {
        const auto ambient = FloatDP::get_rounding_mode();
        ARIADNE_TESTING_PROVE(ambient == original_mode);
        if (ambient != original_mode)
            FloatDP::set_rounding_mode(original_mode);
    };
    const auto reference = [&](int k, char mode) -> const Rational& {
        const auto entry = golden.find(FloatMPGoldenKey{53u, mode, Rational(k, 16)});
        if (entry == golden.end())
            throw std::runtime_error(std::string("Missing historical audit reference in ") +
                                     primary_path + ": k=" + std::to_string(k) + "/16, mode=" + mode);
        return entry->second;
    };
    // Validate the entire requested key set before evaluating any kernel.
    for (int k = first; k <= last; ++k) {
        if (k == -8 || k == 8)
            continue;
        for (char mode: labels)
            static_cast<void>(reference(k, mode));
    }
    std::size_t points = 0u;
    for (int k = first; k <= last; ++k) {
        if (k == -8 || k == 8)
            continue;
        const Rational source_value(k, 16);
        const FloatDP input(ExactDouble(static_cast<double>(k) / 16.0), dp);
        for (std::size_t i = 0u; i < modes.size(); ++i) {
            const auto& expected = reference(k, labels[i]);
            double raw_value;
            {
                RoundingSession<FloatDP> session;
                session.set(modes[i]);
                raw_value = raw(input.get_d());
                ARIADNE_TESTING_PROVE(FloatDP::get_rounding_mode() == modes[i]);
            }
            verify_ambient();
            const auto actual = scalar(modes[i], input);
            verify_ambient();
            if (!std::isfinite(raw_value) || is_nan(actual) || is_inf(actual) ||
                Rational(ExactDouble(raw_value)) != expected || static_cast<Rational>(actual) != expected) {
                this->ctx().inspect("historical input", source_value);
                this->ctx().inspect("mode", std::string(1u, labels[i]));
                this->ctx().inspect("raw", raw_value);
                this->ctx().inspect("dispatcher", actual);
                this->ctx().inspect("expected", expected);
            }
            ARIADNE_TESTING_PROVE(std::isfinite(raw_value));
            ARIADNE_TESTING_PROVE(!is_nan(actual) && !is_inf(actual));
            ARIADNE_TESTING_EXPECT_EQUAL(Rational(ExactDouble(raw_value)), expected);
            ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(actual), expected);
        }
        const auto image = hull(Bounds<FloatDP>(input));
        verify_ambient();
        const auto& expected_lower = reference(k, 'D');
        const auto& expected_upper = reference(k, 'U');
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.lower_raw()), expected_lower);
        ARIADNE_TESTING_EXPECT_EQUAL(static_cast<Rational>(image.upper_raw()), expected_upper);
        ++points;
    }
    ARIADNE_TESTING_EXPECT_EQUAL(points, expected_points);
}

int main(int argc, char** argv) {
    std::cout << std::setprecision(20);
    std::cerr << std::setprecision(20);

    Ariadne::Testing::Suite suite("float_rounding");
    suite.add("FloatMP / native binary64 import", [](Ariadne::Testing::Context&) {
        // The Rational route decodes with frexp/ldexp, independently of
        // the binary64 field extraction. Existing frozen rounding
        // oracles continue to qualify the shared native rounding kernels.
        constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
        constexpr std::array<std::uint64_t, 9u> fractions{
            0u, 1u, 2u, 3u, hidden >> 1u, (hidden >> 1u) + 1u,
            0x5555555555555ULL, hidden - 2u, hidden - 1u};
        constexpr std::array<unsigned, 14u> fields{
            0u, 1u, 2u, 63u, 511u, 960u, 1022u, 1023u, 1024u,
            1086u, 1535u, 2045u, 2046u, 2047u};
        constexpr std::array<unsigned, 13u> precisions{
            2u, 7u, 24u, 51u, 52u, 53u, 54u, 64u, 65u, 128u, 256u, 257u, 1024u};
        const std::array<FloatMP::RoundingModeType, 4u> modes{
            FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
            FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
        for (unsigned bits: precisions) {
            const MultiplePrecision pr(bits);
            for (const auto mode: modes) {
                const auto check = [&](std::uint64_t raw) {
                    const ExactDouble source(std::bit_cast<double>(raw));
                    const FloatMP via_rational = (raw & (UINT64_MAX >> 1u)) == 0u
                                                   ? FloatMP::zero(static_cast<unsigned long>(bits), (raw >> 63u) != 0u)
                                                   : FloatMP(Rational(source), mode, pr);
                    const FloatMP direct(source, mode, pr);
                    const FloatMP via_dp(FloatDP(source, dp), mode, pr);
                    const auto same = [&](const FloatMP& value) {
                        return value.precision() == pr &&
                               value.kind() == via_rational.kind() &&
                               value.negative() == via_rational.negative() &&
                               value.exponent() == via_rational.exponent() &&
                               compare(value.significand(), via_rational.significand()) == 0;
                    };
                    if (!same(direct) || !same(via_dp))
                        throw std::runtime_error("binary64 import mismatch: raw=" +
                                                 std::to_string(raw) + ", bits=" +
                                                 std::to_string(bits) + ", mode=" +
                                                 std::to_string(static_cast<unsigned>(mode.value())));
                };
                for (unsigned field: fields) {
                    for (auto fraction: fractions) {
                        // Only quiet NaNs and infinities in the special
                        // field; signalling host exceptions are not a
                        // FloatMP payload contract.
                        if (field == 2047u && fraction != 0u && (fraction & (hidden >> 1u)) == 0u)
                            continue;
                        const auto raw = (static_cast<std::uint64_t>(field) << 52u) | fraction;
                        check(raw);
                        check(raw | (std::uint64_t{1} << 63u));
                    }
                }
                if (bits < 53u) {
                    const auto half = std::uint64_t{1} << (52u - bits);
                    // Even/odd halfway and immediate neighbors, plus a
                    // tie carrying into the next binade.
                    for (auto fraction: std::array<std::uint64_t, 7u>{
                             half - 1u, half, half + 1u, 3u * half - 1u,
                             3u * half, 3u * half + 1u, hidden - half}) {
                        for (unsigned field: {1u, 1023u, 2046u}) {
                            const auto raw = (static_cast<std::uint64_t>(field) << 52u) | fraction;
                            check(raw);
                            check(raw | (std::uint64_t{1} << 63u));
                        }
                    }
                }
            }
        }
    });
    suite.add("FloatMP / native integer import", [](Ariadne::Testing::Context&) {
        const std::array<FloatMP::RoundingModeType, 4u> modes{
            FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
            FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
        const Integer denominator(1u);
        RoundingSession<FloatMP> session;
        for (unsigned bits: {2u, 7u, 24u, 31u, 32u, 52u, 53u, 63u, 64u,
                             65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            const auto reference = [&](const Integer& n, auto mode) {
                // The old integer constructor used exactly this ratio path.
                return FloatMP::from_ratio(n, denominator, mode, pr);
            };
            const auto require_same = [&](const FloatMP& actual, const FloatMP& expected) {
                if (actual.precision() != pr || actual.kind() != expected.kind() ||
                    actual.negative() != expected.negative() ||
                    actual.exponent() != expected.exponent() ||
                    compare(actual.significand(), expected.significand()) != 0)
                    throw std::runtime_error("native integer import mismatch at bits=" +
                                             std::to_string(bits));
            };
            for (const auto mode: modes) {
                FloatMP::set_rounding_mode(mode);
                const auto check_builtin = [&](auto n) {
                    const Integer source(n);
                    const FloatMP expected = reference(source, mode);
                    require_same(FloatMP(n, mode, pr), expected);
                    require_same(FloatMP(source, mode, pr), expected);
                    const FloatMP nearest = reference(source, FloatMP::ROUND_TO_NEAREST);
                    require_same(FloatMP(n, pr), nearest);
                    FloatMP assigned(pr);
                    assigned = n;
                    // Preserve the established signed builtin nearest
                    // assignment and unsigned ambient-mode assignment.
                    if constexpr (std::is_signed_v<decltype(n)>)
                        require_same(assigned, nearest);
                    else
                        require_same(assigned, expected);
                    assigned = source;
                    require_same(assigned, expected);
                };
                check_builtin(std::int64_t{0});
                check_builtin(std::numeric_limits<std::int64_t>::min());
                check_builtin(std::numeric_limits<std::int64_t>::max());
                check_builtin(std::numeric_limits<std::uint64_t>::max());
                for (unsigned width: {1u, 2u, 7u, 24u, 31u, 32u, 53u, 63u, 64u}) {
                    const auto leading = std::uint64_t{1} << (width - 1u);
                    const auto dense = leading | (leading - 1u);
                    for (auto word: {leading - 1u, leading, leading | 1u, dense}) {
                        check_builtin(word);
                        if (word <= static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
                            const auto signed_word = static_cast<std::int64_t>(word);
                            check_builtin(signed_word);
                            check_builtin(-signed_word);
                        }
                    }
                }
                const auto check_big = [&](const BigUnsigned& magnitude) {
                    for (bool negative: {false, true}) {
                        const Integer source = Integer::from_magnitude(magnitude, negative);
                        const FloatMP expected = reference(source, mode);
                        require_same(FloatMP(source, mode, pr), expected);
                        FloatMP assigned(pr);
                        assigned = source;
                        require_same(assigned, expected);
                    }
                };
                for (unsigned width: {65u, 127u, 128u, 255u, 256u, 257u, 512u, 1024u}) {
                    const auto leading = shift_left(BigUnsigned(1u), width - 1u);
                    check_big(leading);
                    check_big(add(leading, BigUnsigned(1u)));
                    check_big(sub(shift_left(BigUnsigned(1u), width), BigUnsigned(1u)));
                }
                // Halfway, its neighbors, odd retained parity and carry;
                // include integer inputs larger than both short and heap thresholds.
                const auto half = shift_left(BigUnsigned(1u), 6u);
                const auto leading = shift_left(BigUnsigned(1u), bits + 6u);
                const auto tie = add(leading, half);
                check_big(sub(tie, BigUnsigned(1u)));
                check_big(tie);
                check_big(add(tie, BigUnsigned(1u)));
                check_big(add(tie, shift_left(BigUnsigned(1u), 7u)));
                check_big(sub(shift_left(BigUnsigned(1u), bits + 7u), half));
            }
        }
    });
    suite.add("FloatMP / borrowed multilimb rounding exact cases", [](Ariadne::Testing::Context&) {
        const std::array<FloatMP::RoundingModeType, 4u> modes{
            FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
            FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO};
        const BigUnsigned unit(1u);
        for (unsigned bits: {65u, 127u, 128u, 255u, 256u, 257u, 512u}) {
            const MultiplePrecision pr(bits);
            const auto first = shift_left(unit, bits - 1u);
            const auto last = sub(shift_left(unit, bits), unit);
            for (const auto& retained: {first, add(first, unit), last}) {
                for (unsigned drop: {1u, 2u, 63u, 64u, 65u, 127u, 256u}) {
                    const auto half = shift_left(unit, drop - 1u);
                    const auto base = shift_left(retained, drop);
                    for (const auto& discarded: {BigUnsigned{}, sub(half, unit), half,
                                                 add(half, unit)}) {
                        // For drop=1, half+1 is an exact next bin, not a remainder.
                        if (discarded.bit_length() > drop)
                            continue;
                        const auto exact = add(base, discarded);
                        const int half_order = compare(discarded, half);
                        for (bool negative: {false, true}) {
                            const Integer source = Integer::from_magnitude(exact, negative);
                            for (const auto mode: modes) {
                                const bool away = !discarded.is_zero() &&
                                                  (mode == FloatMP::ROUND_TO_NEAREST
                                                       ? half_order > 0 || (half_order == 0 && (retained.limb(0u) & 1u) != 0u)
                                                   : mode == FloatMP::ROUND_DOWNWARD ? negative
                                                                                     : mode == FloatMP::ROUND_UPWARD && !negative);
                                auto expected = away ? add(retained, unit) : retained;
                                auto exponent = static_cast<FloatMP::Exponent>(drop);
                                if (expected.bit_length() > bits) {
                                    expected = first;
                                    ++exponent;
                                }
                                const FloatMP actual(source, mode, pr);
                                if (actual.precision() != pr || actual.negative() != negative ||
                                    actual.exponent() != exponent || compare(actual.significand(), expected) != 0)
                                    throw std::runtime_error("borrowed wide rounding exact case mismatch");
                            }
                        }
                    }
                }
            }
            // Exact copy and expansion, including crossing the inline boundary.
            for (unsigned width: {1u, 64u, 65u, 128u, 256u, 257u}) {
                if (width > bits)
                    continue;
                const auto exact = sub(shift_left(unit, width), unit);
                const auto expected = shift_left(exact, bits - width);
                const Integer source = Integer::from_magnitude(exact, true);
                const FloatMP actual(source, FloatMP::ROUND_TO_NEAREST, pr);
                if (!actual.negative() || actual.exponent() != -static_cast<FloatMP::Exponent>(bits - width) ||
                    compare(actual.significand(), expected) != 0)
                    throw std::runtime_error("borrowed wide exact expansion mismatch");
            }
        }
    });
    suite.add("FloatMP / exact mixed binary64 comparison", [](Ariadne::Testing::Context&) {
        constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
        const std::array<unsigned, 12u> fields{
            0u, 1u, 2u, 63u, 511u, 1022u, 1023u, 1024u, 1535u, 2045u, 2046u, 2047u};
        const std::array<std::uint64_t, 7u> fractions{
            0u, 1u, 3u, hidden >> 1u, 0x5555555555555ULL, hidden - 2u, hidden - 1u};
        const auto require = [](const FloatMP& a, const FloatDP& b, Comparison expected) {
            const auto reversed = expected == Comparison::LESS    ? Comparison::GREATER
                                : expected == Comparison::GREATER ? Comparison::LESS
                                                                  : expected;
            const bool equal = expected == Comparison::EQUAL;
            const bool less = expected == Comparison::LESS;
            const bool greater = expected == Comparison::GREATER;
            if (cmp(a, b) != expected || cmp(b, a) != reversed ||
                (a == b) != equal || (b == a) != equal ||
                (a != b) != !equal || (b != a) != !equal ||
                (a < b) != less || (b > a) != less ||
                (a > b) != greater || (b < a) != greater ||
                (a <= b) != (less || equal) || (b >= a) != (less || equal) ||
                (a >= b) != (greater || equal) || (b <= a) != (greater || equal))
                throw std::runtime_error("mixed FloatMP/FloatDP comparison mismatch");
        };
        std::vector<FloatDP> dp_values;
        for (auto field: fields) {
            for (auto fraction: fractions) {
                if (field == 2047u && fraction != 0u && (fraction & (hidden >> 1u)) == 0u)
                    continue;
                const auto raw = (static_cast<std::uint64_t>(field) << 52u) | fraction;
                dp_values.emplace_back(ExactDouble(std::bit_cast<double>(raw)), dp);
                dp_values.emplace_back(ExactDouble(std::bit_cast<double>(raw | (std::uint64_t{1} << 63u))), dp);
            }
        }
        RoundingSession<FloatMP> session;
        for (unsigned bits: {2u, 7u, 24u, 52u, 53u, 54u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            std::vector<FloatMP> mp_values;
            for (const auto& value: dp_values) {
                mp_values.emplace_back(value, FloatMP::ROUND_DOWNWARD, pr);
                mp_values.emplace_back(value, FloatMP::ROUND_UPWARD, pr);
            }
            // Neighbors on the MP lattice include differences below a
            // binary64 ulp at p>53; test both sides and both signs.
            const FloatMP one(1, pr);
            for (const auto& v: {next(down, one), one, next(up, one)}) {
                mp_values.push_back(v);
                mp_values.push_back(-v);
            }
            std::vector<Rational> dp_references;
            for (const auto& b: dp_values)
                dp_references.emplace_back(b);
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                FloatMP::set_rounding_mode(mode);
                // Independent exact Rational ordering on bounded exponents.
                // Sampled pairs include zero, infinity, quiet NaN, sign changes,
                // equal/unequal leading positions and cross-precision ties.
                for (std::size_t i = 0u; i < mp_values.size(); ++i) {
                    const auto& a = mp_values[i];
                    const Rational qa(a);
                    const auto check = [&](std::size_t j) {
                        require(a, dp_values[j], cmp(qa, dp_references[j]));
                    };
                    check((i / 2u) % dp_values.size());
                    check((i / 2u + 1u) % dp_values.size());
                    check((i * 13u + 7u) % dp_values.size());
                    check((i * 17u + 31u) % dp_values.size());
                    check(0u);
                    check(1u);
                    check(dp_values.size() - 8u);
                    check(dp_values.size() - 7u);
                    check(dp_values.size() - 4u);
                    check(dp_values.size() - 3u);
                    check(dp_values.size() - 2u);
                    check(dp_values.size() - 1u);
                }
                const auto lo = FloatMP::min(pr);
                const auto hi = FloatMP::max(pr);
                const FloatDP small(ExactDouble(std::numeric_limits<double>::denorm_min()), dp);
                const FloatDP large(ExactDouble(std::numeric_limits<double>::max()), dp);
                // Native MP exponent limits cannot be materialized as Rational.
                require(lo, small, Comparison::LESS);
                require(hi, large, Comparison::GREATER);
                require(-lo, -small, Comparison::GREATER);
                require(-hi, -large, Comparison::LESS);
            }
        }
    });
    suite.add("FloatMP / exact mixed integer and binary64 comparison", [](Ariadne::Testing::Context&) {
        const auto require = [](const FloatMP& a, const auto& b, Comparison expected) {
            const auto reversed = expected == Comparison::LESS    ? Comparison::GREATER
                                : expected == Comparison::GREATER ? Comparison::LESS
                                                                  : expected;
            const bool equal = expected == Comparison::EQUAL;
            const bool less = expected == Comparison::LESS;
            const bool greater = expected == Comparison::GREATER;
            if (cmp(a, b) != expected || cmp(b, a) != reversed ||
                (a == b) != equal || (b == a) != equal ||
                (a != b) != !equal || (b != a) != !equal ||
                (a < b) != less || (b > a) != less ||
                (a > b) != greater || (b < a) != greater ||
                (a <= b) != (less || equal) || (b >= a) != (less || equal) ||
                (a >= b) != (greater || equal) || (b <= a) != (greater || equal))
                throw std::runtime_error("exact mixed comparison mismatch");
        };
        RoundingSession<FloatMP> session;
        for (unsigned bits: {2u, 24u, 52u, 53u, 54u, 63u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            const FloatMP one_mp(1, pr);
            const FloatMP zero_mp(0, pr);
            const auto check = [&](const auto& source) {
                const Rational exact(source);
                const FloatMP lower(source, FloatMP::ROUND_DOWNWARD, pr);
                const FloatMP upper(source, FloatMP::ROUND_UPWARD, pr);
                const auto check_one = [&](const FloatMP& v) {
                    require(v, source, cmp(Rational(v), exact));
                };
                for (const auto& v: {lower, upper, zero_mp, -zero_mp, one_mp, -one_mp,
                                     FloatMP::infinity(static_cast<unsigned long>(pr.bits())), -FloatMP::infinity(static_cast<unsigned long>(pr.bits())), FloatMP::nan(pr)})
                    check_one(v);
                if (lower.is_finite() && !lower.is_zero()) {
                    check_one(next(down, lower));
                    check_one(next(up, lower));
                }
                if (upper.is_finite() && !upper.is_zero()) {
                    check_one(next(down, upper));
                    check_one(next(up, upper));
                }
            };
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                FloatMP::set_rounding_mode(mode);
                check(0);
                check(1);
                check(-1);
                check(std::numeric_limits<std::int64_t>::min());
                check(std::numeric_limits<std::int64_t>::max());
                check(std::numeric_limits<std::uint64_t>::max());
                for (unsigned width: {7u, 31u, 32u, 53u, 63u, 64u}) {
                    const auto word = std::uint64_t{1} << (width - 1u);
                    check(word);
                    check(word | (word - 1u));
                    if (width <= 63u) {
                        check(static_cast<std::int64_t>(word));
                        check(-static_cast<std::int64_t>(word));
                    }
                }
                for (unsigned width: {1u, 64u, 65u, 128u, 255u, 256u, 257u, 512u, 1024u}) {
                    const auto leading = shift_left(BigUnsigned(1u), width - 1u);
                    const auto dense = sub(shift_left(BigUnsigned(1u), width), BigUnsigned(1u));
                    for (bool negative: {false, true}) {
                        check(Integer::from_magnitude(leading, negative));
                        check(Integer::from_magnitude(dense, negative));
                    }
                }
                check(Integer(0));
                constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
                for (unsigned field: {0u, 1u, 511u, 1022u, 1023u, 1535u, 2046u, 2047u}) {
                    for (std::uint64_t fraction: {std::uint64_t{0}, std::uint64_t{1}, hidden >> 1u, hidden - 1u}) {
                        if (field == 2047u && fraction == 1u)
                            continue;
                        const auto raw = (static_cast<std::uint64_t>(field) << 52u) | fraction;
                        check(ExactDouble(std::bit_cast<double>(raw)));
                        check(ExactDouble(std::bit_cast<double>(raw | (std::uint64_t{1} << 63u))));
                    }
                }
                const auto lo_mp = FloatMP::min(pr);
                const auto hi_mp = FloatMP::max(pr);
                require(lo_mp, 0, Comparison::GREATER);
                require(lo_mp, 1, Comparison::LESS);
                require(hi_mp, std::numeric_limits<std::uint64_t>::max(), Comparison::GREATER);
                require(-hi_mp, std::numeric_limits<std::int64_t>::min(), Comparison::LESS);
                require(lo_mp, Integer(1), Comparison::LESS);
                require(hi_mp, Integer(1), Comparison::GREATER);
                require(lo_mp, ExactDouble(std::numeric_limits<double>::denorm_min()), Comparison::LESS);
                require(hi_mp, ExactDouble(std::numeric_limits<double>::max()), Comparison::GREATER);
            }
        }
    });
    suite.add("FloatMP / exact scaled comparison across limb boundaries", [](Ariadne::Testing::Context&) {
        // The reference uses two exact Rational operands, never the
        // FloatMP mixed comparison being tested.
        const auto check = [](const FloatMP& value, const auto& operand) {
            const Rational a(value);
            const Rational b(operand);
            if (cmp(value, operand) != cmp(a, b) ||
                cmp(operand, value) != cmp(b, a))
                throw std::runtime_error("scaled mixed comparison mismatch");
        };
        for (unsigned cmp_width: {2u, 53u, 64u, 65u, 128u, 256u, 257u, 512u}) {
            const auto leading = shift_left(BigUnsigned(1u), cmp_width - 1u);
            const auto dense = sub(shift_left(BigUnsigned(1u), cmp_width), BigUnsigned(1u));
            for (const auto& coefficient: {leading, dense}) {
                const Integer seed = Integer::from_magnitude(coefficient, false);
                const FloatMP unscaled(seed, MultiplePrecision(cmp_width));
                for (unsigned cmp_gap: {0u, 1u, 63u, 64u, 65u, 127u, 128u, 129u, 255u, 256u, 257u}) {
                    const Int displacement = static_cast<Int>(cmp_gap);
                    const auto shifted = shift_left(coefficient, cmp_gap);
                    const Integer shifted_integer = Integer::from_magnitude(shifted, false);
                    const auto check_integer_neighborhood = [&](const FloatMP& value, const Integer& middle) {
                        for (const auto& probe: {middle - Integer(1), middle, middle + Integer(1)}) {
                            check(value, probe);
                            check(-value, -probe);
                        }
                    };
                    const auto check_rational_neighborhood = [&](const FloatMP& value, const Rational& epsilon) {
                        const Rational exact(value);
                        // Non-dyadic probes also exercise the cross product
                        // and alignment in the general Rational path.
                        for (const auto& probe: {exact - epsilon, exact, exact + epsilon}) {
                            check(value, probe);
                            check(-value, -probe);
                        }
                    };
                    const auto positive_scale = shft(unscaled, displacement);
                    check_integer_neighborhood(positive_scale, shifted_integer);
                    check_rational_neighborhood(positive_scale, Rational(1, 3));

                    if (cmp_gap == 0u)
                        continue;
                    // Identical retained prefix with zero, one low bit,
                    // a high discarded bit or a dense discarded tail.
                    // Tests shifts on either side of every limb boundary,
                    // including exact multiples of 64 and heap storage.
                    const auto tail_top = shift_left(BigUnsigned(1u), cmp_gap - 1u);
                    const auto tail_dense = sub(shift_left(BigUnsigned(1u), cmp_gap), BigUnsigned(1u));
                    const Integer epsilon_denominator = Integer::from_magnitude(
                        shift_left(BigUnsigned(3u), cmp_gap), false);
                    const Rational epsilon(Integer(1), epsilon_denominator);
                    for (const auto& tail: {BigUnsigned{}, BigUnsigned(1u), tail_top, tail_dense}) {
                        const auto magnitude = add(shifted, tail);
                        const Integer wide = Integer::from_magnitude(magnitude, false);
                        const FloatMP exact_wide(wide, MultiplePrecision(cmp_width + cmp_gap));
                        const auto negative_scale = shft(exact_wide, -displacement);
                        check_integer_neighborhood(negative_scale, seed);
                        check_rational_neighborhood(negative_scale, epsilon);
                    }
                }
            }
        }
    });
    suite.add("FloatMP / exact mixed binary64 arithmetic", [](Ariadne::Testing::Context&) {
        constexpr std::uint64_t hidden = std::uint64_t{1} << 52u;
        std::vector<ExactDouble> binary_values;
        for (unsigned field: {0u, 1u, 511u, 1022u, 1023u, 1024u, 1535u, 2046u, 2047u}) {
            for (std::uint64_t fraction: {std::uint64_t{0}, std::uint64_t{1},
                                          hidden >> 1u, hidden - 1u}) {
                if (field == 2047u && fraction == 1u)
                    continue; // Quiet NaNs only.
                const auto raw = (static_cast<std::uint64_t>(field) << 52u) | fraction;
                binary_values.emplace_back(std::bit_cast<double>(raw));
                binary_values.emplace_back(std::bit_cast<double>(raw | (std::uint64_t{1} << 63u)));
            }
        }
        RoundingSession<FloatMP> session;
        for (unsigned bits: {2u, 24u, 52u, 53u, 54u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            const auto require_same = [&](const FloatMP& actual, const FloatMP& expected) {
                if (actual.precision() != pr || actual.kind() != expected.kind() ||
                    actual.negative() != expected.negative() ||
                    actual.exponent() != expected.exponent() ||
                    compare(actual.significand(), expected.significand()) != 0)
                    throw std::runtime_error("mixed binary64 arithmetic mismatch at bits=" +
                                             std::to_string(bits));
            };
            const FloatMP one_mp(1, pr);
            const FloatMP zero_mp(0, pr);
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                FloatMP::set_rounding_mode(mode);
                for (std::size_t i = 0u; i < binary_values.size(); ++i) {
                    const auto& y = binary_values[i];
                    const Rational q(y);
                    const FloatDP y_dp(y, dp);
                    const FloatMP lower(y, FloatMP::ROUND_DOWNWARD, pr);
                    const FloatMP upper(y, FloatMP::ROUND_UPWARD, pr);
                    const auto check = [&](const FloatMP& x) {
                        const Rational r(x);
                        // Preserve the established mixed-arithmetic contract:
                        // one rounding of the exact result, with Rational's
                        // canonical positive zero and special-value semantics.
                        const auto verify = [&](const auto& rhs) {
                            require_same(add(mode, x, rhs), FloatMP(r + q, mode, pr));
                            require_same(add(mode, rhs, x), FloatMP(q + r, mode, pr));
                            require_same(sub(mode, x, rhs), FloatMP(r - q, mode, pr));
                            require_same(sub(mode, rhs, x), FloatMP(q - r, mode, pr));
                            require_same(mul(mode, x, rhs), FloatMP(r * q, mode, pr));
                            require_same(mul(mode, rhs, x), FloatMP(q * r, mode, pr));
                            require_same(div(mode, x, rhs), FloatMP(r / q, mode, pr));
                            require_same(div(mode, rhs, x), FloatMP(q / r, mode, pr));
                        };
                        verify(y);
                        verify(y_dp);
                    };
                    for (const auto& x: {lower, upper, -lower, one_mp, -one_mp, zero_mp, -zero_mp,
                                         FloatMP(binary_values[(13u * i + 7u) % binary_values.size()], pr),
                                         FloatMP::inf(pr), -FloatMP::inf(pr), FloatMP::nan(pr)})
                        check(x);
                    if (lower.is_finite() && !lower.is_zero()) {
                        check(next(down, lower));
                        check(next(up, lower));
                    }
                }
                // Native MP exponent limits cannot be exported to Rational.
                // Exact identities must retain their exponent and sign.
                const ExactDouble exact_one(1.0);
                const ExactDouble exact_zero(-0.0);
                for (const auto& x: {FloatMP::min(pr), -FloatMP::min(pr),
                                     FloatMP::max(pr), -FloatMP::max(pr)}) {
                    require_same(add(mode, x, exact_zero), x);
                    require_same(sub(mode, exact_zero, x), -x);
                    require_same(mul(mode, x, exact_one), x);
                    require_same(mul(mode, exact_one, x), x);
                    require_same(div(mode, x, exact_one), x);
                    const ExactDouble binary_inf(std::numeric_limits<double>::infinity());
                    const ExactDouble binary_nan(std::numeric_limits<double>::quiet_NaN());
                    const auto signed_inf = FloatMP::infinity(bits, x.negative());
                    const auto verify = [&](const auto& z, const auto& inf_value, const auto& nan_value) {
                        require_same(mul(mode, x, z), zero_mp);
                        require_same(mul(mode, z, x), zero_mp);
                        require_same(div(mode, x, z), signed_inf);
                        require_same(div(mode, z, x), zero_mp);
                        require_same(add(mode, x, inf_value), FloatMP::inf(pr));
                        require_same(sub(mode, x, inf_value), -FloatMP::inf(pr));
                        require_same(sub(mode, inf_value, x), FloatMP::inf(pr));
                        require_same(mul(mode, x, inf_value), signed_inf);
                        require_same(mul(mode, inf_value, x), signed_inf);
                        require_same(div(mode, x, inf_value), zero_mp);
                        require_same(div(mode, inf_value, x), signed_inf);
                        require_same(add(mode, nan_value, x), FloatMP::nan(pr));
                        require_same(sub(mode, x, nan_value), FloatMP::nan(pr));
                        require_same(mul(mode, nan_value, x), FloatMP::nan(pr));
                        require_same(div(mode, x, nan_value), FloatMP::nan(pr));
                    };
                    for (const auto& z: {ExactDouble(0.0), exact_zero}) {
                        verify(z, binary_inf, binary_nan);
                        verify(FloatDP(z, dp), FloatDP(binary_inf, dp), FloatDP(binary_nan, dp));
                    }
                }
            }
        }
    });
    suite.add("FloatMP / mixed scaled products and quotients near exponent limits", [](Ariadne::Testing::Context&) {
        constexpr auto min_exponent = std::numeric_limits<FloatMP::Exponent>::min();
        constexpr auto max_exponent = std::numeric_limits<FloatMP::Exponent>::max();
        const Integer min_scale(min_exponent);
        const Integer max_scale(max_exponent);
        const std::array<ExactDouble, 7u> positive_binary{
            ExactDouble(0.5), ExactDouble(1.0), ExactDouble(1.5),
            ExactDouble(2.0), ExactDouble(std::bit_cast<double>(std::uint64_t{0x3ff0000000000001ULL})),
            ExactDouble(std::numeric_limits<double>::denorm_min()),
            ExactDouble(std::numeric_limits<double>::max())};
        RoundingSession<FloatMP> session;
        for (unsigned bits: {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u}) {
            const MultiplePrecision pr(bits);
            const Int margin = static_cast<Int>(2u * bits + 2048u);
            const std::array<Int, 5u> distances{0, 1, margin - 1, margin, margin + 1};
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                FloatMP::set_rounding_mode(mode);
                for (bool at_upper_limit: {false, true}) {
                    for (const auto distance: distances) {
                        const auto positive_mp = at_upper_limit
                                                   ? shft(FloatMP::max(pr), -distance)
                                                   : shft(FloatMP::min(pr), distance);
                        for (bool negative_mp: {false, true}) {
                            const auto x = negative_mp ? -positive_mp : positive_mp;
                            // Replace only the stored exponent by zero
                            // in the reference calculation. The integer
                            // coefficient is exactly representable at p.
                            const FloatMP coefficient(
                                Integer::from_magnitude(x.significand(), x.negative()), pr);
                            const Rational r(coefficient);
                            for (const auto& positive_y: positive_binary) {
                                for (bool negative_y: {false, true}) {
                                    const ExactDouble y(negative_y ? -positive_y.get_d()
                                                                   : positive_y.get_d());
                                    const Rational q(y);
                                    const auto check = [&](const Rational& ratio,
                                                           bool reciprocal_scale, auto evaluate) {
                                        const Integer scale = reciprocal_scale
                                                                ? -Integer(x.exponent())
                                                                : Integer(x.exponent());
                                        // Toward-zero gives the unrounded
                                        // normalized exponent even when
                                        // another mode rounds across a binade.
                                        const FloatMP truncated(ratio, FloatMP::ROUND_TOWARD_ZERO, pr);
                                        const FloatMP rounded_value(ratio, mode, pr);
                                        const Integer base_exp = scale + Integer(truncated.exponent());
                                        const Integer rounded_exp = scale + Integer(rounded_value.exponent());
                                        const bool expect_error = cmp(base_exp, min_scale) == Comparison::LESS ||
                                                                  cmp(base_exp, max_scale) == Comparison::GREATER;
                                        const bool expect_inf = !expect_error &&
                                                                cmp(rounded_exp, max_scale) == Comparison::GREATER;
                                        FloatMP actual(pr);
                                        try {
                                            actual = evaluate();
                                        } catch (const std::overflow_error&) {
                                            if (expect_error)
                                                return;
                                            throw;
                                        }
                                        if (expect_error || actual.precision() != pr ||
                                            actual.negative() != rounded_value.negative() ||
                                            (expect_inf ? !actual.is_inf() : (!actual.is_finite() || actual.is_zero() || cmp(Integer(actual.exponent()), rounded_exp) != Comparison::EQUAL || compare(actual.significand(), rounded_value.significand()) != 0)))
                                            throw std::runtime_error("mixed scaled arithmetic range/rounding mismatch at bits=" +
                                                                     std::to_string(bits));
                                    };
                                    const auto verify = [&](const auto& rhs) {
                                        check(r * q, false, [&] { return mul(mode, x, rhs); });
                                        check(r * q, false, [&] { return mul(mode, rhs, x); });
                                        check(r / q, false, [&] { return div(mode, x, rhs); });
                                        check(q / r, true, [&] { return div(mode, rhs, x); });
                                    };
                                    verify(y);
                                    verify(FloatDP(y, dp));
                                }
                            }
                        }
                    }
                }
            }
        }
    });
    suite.add("FloatMP / direct copy assignment across storage classes", [](Ariadne::Testing::Context&) {
        std::vector<FloatMP> values;
        for (unsigned bits: {2u, 53u, 64u, 65u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            const FloatMP unit(1, pr);
            const FloatMP zero_value(0, pr);
            for (const auto& value: {unit, -unit, next(up, unit), zero_value,
                                     -zero_value, FloatMP::min(pr), -FloatMP::max(pr),
                                     FloatMP::inf(pr), -FloatMP::inf(pr), FloatMP::nan(pr)})
                values.push_back(value);
        }
        const auto require_same = [](const FloatMP& actual, const FloatMP& expected) {
            if (actual.precision() != expected.precision() || actual.kind() != expected.kind() ||
                actual.negative() != expected.negative() || actual.exponent() != expected.exponent() ||
                compare(actual.significand(), expected.significand()) != 0)
                throw std::runtime_error("FloatMP copy assignment changed representation");
        };
        RoundingSession<FloatMP> session;
        for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                               FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
            FloatMP::set_rounding_mode(mode);
            for (const auto& initial: values) {
                for (const auto& source: values) {
                    const FloatMP original(source);
                    FloatMP destination(initial);
                    if (&(destination = source) != &destination)
                        throw std::runtime_error("FloatMP assignment returned wrong object");
                    require_same(destination, original);
                    auto* alias = &destination;
                    destination = *alias;
                    require_same(destination, original);
                    destination = FloatMP(2, destination.precision());
                    require_same(source, original);
                }
            }
        }
        // Repeated assignment into an existing destination, including
        // transitions from heap through zero and back to heap.
        FloatMP destination(MultiplePrecision(53u));
        for (const auto& source: values) {
            destination = source;
            require_same(destination, source);
        }
        for (auto it = values.rbegin(); it != values.rend(); ++it) {
            destination = *it;
            require_same(destination, *it);
        }
    });
    suite.add("FloatMP / precision conversion constructs the exact source once", [](Ariadne::Testing::Context&) {
        const auto require_same = [](const FloatMP& actual, const FloatMP& expected) {
            if (actual.precision() != expected.precision() || actual.kind() != expected.kind() ||
                actual.negative() != expected.negative() || actual.exponent() != expected.exponent() ||
                compare(actual.significand(), expected.significand()) != 0)
                throw std::runtime_error("FloatMP precision conversion changed representation");
        };
        RoundingSession<FloatMP> session;
        for (unsigned source_bits: {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision source_pr(source_bits);
            const FloatMP unit(1, source_pr);
            const FloatMP zero_value(0, source_pr);
            const FloatMP third(Rational(1, 3), FloatMP::ROUND_TO_NEAREST, source_pr);
            const FloatMP dense(Integer::from_magnitude(FloatMP::max(source_pr).significand(), false), source_pr);
            const std::array<FloatMP, 11u> bounded{unit, -unit, third, -third, dense, -dense,
                                                   zero_value, -zero_value, FloatMP::inf(source_pr), -FloatMP::inf(source_pr), FloatMP::nan(source_pr)};
            for (const auto mode: {FloatMP::ROUND_TO_NEAREST, FloatMP::ROUND_DOWNWARD,
                                   FloatMP::ROUND_UPWARD, FloatMP::ROUND_TOWARD_ZERO}) {
                FloatMP::set_rounding_mode(mode);
                for (const auto& source: bounded) {
                    const FloatMP original(source);
                    require_same(FloatMP(source, source_pr), original);
                    require_same(FloatMP(source, mode, source_pr), original);
                    for (unsigned target_bits: {2u, 24u, 53u, 64u, 65u, 128u, 256u, 257u, 512u, 1024u}) {
                        const MultiplePrecision target_pr(target_bits);
                        const auto expected = [&](FloatMP::RoundingModeType rounding) {
                            if (source.is_zero())
                                return FloatMP::zero(target_bits, source.negative());
                            return FloatMP(Rational(source), rounding, target_pr);
                        };
                        require_same(FloatMP(source, mode, target_pr), expected(mode));
                        require_same(FloatMP(source, target_pr), expected(FloatMP::ROUND_TO_NEAREST));
                    }
                    require_same(source, original);
                }
                // Do not export native exponent-limit values to Rational.
                for (const auto& source: {FloatMP::min(source_pr), -FloatMP::min(source_pr),
                                          FloatMP::max(source_pr), -FloatMP::max(source_pr)}) {
                    require_same(FloatMP(source, source_pr), source);
                    require_same(FloatMP(source, mode, source_pr), source);
                }
                // At the minimum stored exponent widening a normalized
                // coefficient requires an unrepresentable smaller exponent.
                // At the maximum stored exponent narrowing requires a
                // larger exponent before rounding. Both remain errors.
                const auto expect_overflow = [](auto evaluate) {
                    try {
                        (void)evaluate();
                    } catch (const std::overflow_error&) {
                        return;
                    }
                    throw std::runtime_error("FloatMP precision conversion lost checked exponent overflow");
                };
                expect_overflow([&] {
                    return FloatMP(FloatMP::min(source_pr), mode, MultiplePrecision(source_bits + 1u));
                });
                if (source_bits > 2u)
                    expect_overflow([&] {
                        return FloatMP(FloatMP::max(source_pr), mode, MultiplePrecision(source_bits - 1u));
                    });
            }
        }
    });
    suite.add("FloatMP / move and swap preserve owned representations", [](Ariadne::Testing::Context&) {
        std::vector<FloatMP> values;
        for (unsigned bits: {2u, 53u, 65u, 256u, 257u, 512u, 1024u}) {
            const MultiplePrecision pr(bits);
            const FloatMP unit(1, pr);
            const FloatMP zero_value(0, pr);
            for (const auto& value: {unit, -unit, zero_value, -zero_value, FloatMP::min(pr),
                                     -FloatMP::max(pr), FloatMP::inf(pr), -FloatMP::inf(pr),
                                     FloatMP::nan(pr)})
                values.push_back(value);
        }
        const auto require_same = [](const FloatMP& actual, const FloatMP& expected) {
            if (actual.precision() != expected.precision() || actual.kind() != expected.kind() ||
                actual.negative() != expected.negative() || actual.exponent() != expected.exponent() ||
                compare(actual.significand(), expected.significand()) != 0)
                throw std::runtime_error("FloatMP move/swap changed representation");
        };
        for (const auto& initial: values) {
            for (const auto& source: values) {
                FloatMP a(initial);
                FloatMP b(source);
                a.swap(b);
                require_same(a, source);
                require_same(b, initial);
                // FloatMP move assignment is exchange, not destructive
                // assignment. Preserve the old destination in the source.
                if (&(a = std::move(b)) != &a)
                    throw std::runtime_error("FloatMP move assignment returned wrong object");
                require_same(a, initial);
                require_same(b, source);
                auto* alias = &a;
                a = std::move(*alias);
                require_same(a, initial);
                a.swap(*alias);
                require_same(a, initial);
                FloatMP moved(std::move(b));
                require_same(moved, source);
                b = initial;
                require_same(b, initial);
                require_same(moved, source);
            }
        }
        static_assert(std::is_nothrow_move_constructible_v<FloatMP>);
        static_assert(std::is_nothrow_move_assignable_v<FloatMP>);
    });
    // Preserve the legacy order: 16 phases for FloatDP, FloatMP/64, FloatMP/192.
    // Each phase has its own result; an exception does not hide later phases.
    auto register_precision = [&suite]<class PR>(std::string variant, PR precision) {
        using Fixture = TestFloatRounding<PR>;
        auto add = [&](const char* phase, auto method) {
            suite.add(variant + " / " + phase, [variant, precision, method](Ariadne::Testing::Context& ctx) {
                    auto variant_scope=ctx.scope("precision_variant",variant);
                    Fixture fixture(precision,ctx);
                    (fixture.*method)(); }, Ariadne::Testing::CaseMetadata{{"float-rounding"}, variant});
        };
        add("test_rounding_mode", &Fixture::test_rounding_mode);
        add("test_rounding_session", &Fixture::test_rounding_session);
        add("test_class", &Fixture::test_class);
        add("test_limits", &Fixture::test_limits);
        add("test_conversion_from_to", &Fixture::test_conversion_from_to);
        add("test_conversion_between", &Fixture::test_conversion_between);
        add("test_stream", &Fixture::test_stream);
        add("test_comparison", &Fixture::test_comparison);
        add("test_double_rounding", &Fixture::test_double_rounding);
        add("test_directed_residuals", &Fixture::test_directed_residuals);
        add("test_arithmetic", &Fixture::test_arithmetic);
        add("test_function", &Fixture::test_function);
        add("test_cosine", &Fixture::test_cosine);
        add("test_arctan", &Fixture::test_arctan);
        add("test_precision_regressions", &Fixture::test_precision_regressions);
        add("test_short_power_and_tanh", &Fixture::test_short_power_and_tanh);
        add("test_sigmoid_softplus", &Fixture::test_sigmoid_softplus);
        add("test_activation_benchmark_inputs", &Fixture::test_activation_benchmark_inputs);
    };
    register_precision("FloatDP", dp);
    suite.add("FloatMP / short add-sub / exact and sticky windows", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_short_add_sub_window();
    });
    suite.add("FloatMP / short FMA / exact and sticky windows", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_short_fma_window();
    });
    suite.add("FloatMP / coupled product / directed and nearest", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_coupled_product_rounding();
    });
    suite.add("FloatMP / coupled ratio / directed and nearest", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_coupled_ratio_rounding();
    });
    suite.add("FloatMP / coupled sum / directed and nearest", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_coupled_sum_rounding();
    });
    suite.add("FloatMP / fused interval FMA / exact corner enclosure", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_fused_bounds_fma();
    });
    const auto add_historical_audit = [&suite](const char* name, const char* primary_path,
                                               std::size_t primary_rows, const char* supplement_path, std::size_t supplement_rows,
                                               int first, int last, std::size_t points, double (*raw)(double), auto scalar, auto hull) {
        suite.add(std::string("FloatDP / historical EOP-33 audit / ") + name,
                  [=](Ariadne::Testing::Context& ctx) {
                      TestFloatRounding<DoublePrecision> fixture(dp, ctx);
                      fixture.test_historical_binary64_audit(primary_path, primary_rows,
                                                             supplement_path, supplement_rows, first, last, points, raw, scalar, hull);
                  });
    };
    add_historical_audit("exp", ARIADNE_TEST_DATA_DIR "/floatdp_exp_grid.tsv", 1020u, ARIADNE_TEST_DATA_DIR "/floatdp_audit_exp.tsv", 8u, -128, 128, 255u, &Ariadne::exp_rnd, [](auto mode, FloatDP value) { return exp(mode, value); }, [](const Bounds<FloatDP>& value) { return exp(value); });
    add_historical_audit("log", ARIADNE_TEST_DATA_DIR "/floatdp_log_grid.tsv", 508u, ARIADNE_FLOATMP_LOG_ORACLE_PATH, 452u, 1, 128, 127u, &Ariadne::log_rnd, [](auto mode, FloatDP value) { return log(mode, value); }, [](const Bounds<FloatDP>& value) { return log(value); });
    add_historical_audit("sin", ARIADNE_TEST_DATA_DIR "/floatdp_sin_grid.tsv", 1020u, ARIADNE_TEST_DATA_DIR "/floatdp_audit_sin.tsv", 8u, -128, 128, 255u, &Ariadne::sin_rnd, [](auto mode, FloatDP value) { return sin(mode, value); }, [](const Bounds<FloatDP>& value) { return sin(value); });
    add_historical_audit("cos", ARIADNE_TEST_DATA_DIR "/floatdp_cos_grid.tsv", 1020u, ARIADNE_TEST_DATA_DIR "/floatdp_audit_cos.tsv", 8u, -128, 128, 255u, &Ariadne::cos_rnd, [](auto mode, FloatDP value) { return cos(mode, value); }, [](const Bounds<FloatDP>& value) { return cos(value); });
    add_historical_audit("tan", ARIADNE_TEST_DATA_DIR "/floatdp_tan_grid.tsv", 1020u, ARIADNE_TEST_DATA_DIR "/floatdp_audit_tan.tsv", 8u, -128, 128, 255u, &Ariadne::tan_rnd, [](auto mode, FloatDP value) { return tan(mode, value); }, [](const Bounds<FloatDP>& value) { return tan(value); });
    add_historical_audit("atan", ARIADNE_TEST_DATA_DIR "/floatdp_audit_atan.tsv", 1020u, nullptr, 0u, -128, 128, 255u, &Ariadne::atan_rnd, [](auto mode, FloatDP value) { return atan(mode, value); }, [](const Bounds<FloatDP>& value) { return atan(value); });
    add_historical_audit("asin", ARIADNE_TEST_DATA_DIR "/floatdp_audit_asin.tsv", 124u, nullptr, 0u, -16, 16, 31u, &Ariadne::asin_rnd, [](auto mode, FloatDP value) { return asin(mode, value); }, [](const Bounds<FloatDP>& value) { return asin(value); });
    add_historical_audit("acos", ARIADNE_TEST_DATA_DIR "/floatdp_audit_acos.tsv", 124u, nullptr, 0u, -16, 16, 31u, &Ariadne::acos_rnd, [](auto mode, FloatDP value) { return acos(mode, value); }, [](const Bounds<FloatDP>& value) { return acos(value); });

    suite.add("FloatDP / Bounds / log and sqrt domains", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_bounds_log_sqrt_domain();
    });
    suite.add("FloatMP / Bounds / log and sqrt domains", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(128_bits), ctx);
        fixture.test_bounds_log_sqrt_domain();
    });
    suite.add("FloatDP / Bounds / independent sqrt oracles", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_bounds_sqrt_oracles();
    });
    suite.add("FloatMP / Bounds / independent sqrt oracles", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
        fixture.test_bounds_sqrt_oracles();
    });
    const auto add_mp_bounds_oracle = [&suite](const char* name, const char* path,
                                               std::size_t rows, unsigned operation) {
        suite.add(std::string("FloatMP / Bounds / independent ") + name,
                  [path, rows, operation](Ariadne::Testing::Context& ctx) {
                      TestFloatRounding<MultiplePrecision> fixture(MultiplePrecision(53_bits), ctx);
                      fixture.test_floatmp_trig_bounds_oracles(path, rows, operation);
                  });
    };
    add_mp_bounds_oracle("sin", ARIADNE_FLOATMP_SIN_ORACLE_PATH, 1080u, 0u);
    add_mp_bounds_oracle("cos", ARIADNE_FLOATMP_COS_ORACLE_PATH, 1080u, 1u);
    add_mp_bounds_oracle("tan", ARIADNE_FLOATMP_TAN_ORACLE_PATH, 1216u, 2u);
    suite.add("FloatDP / Bounds / independent monotone interval oracles", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_monotone_bounds_oracles();
    });
    suite.add("FloatDP / Bounds / independent elementary oracles", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_bounds_oracles();
    });
    suite.add("FloatDP / IEEE extremes / inverse trig", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_inverse_trig_extremes();
    });
    suite.add("FloatDP / IEEE extremes / log", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_log_extremes();
    });
    suite.add("FloatDP / IEEE extremes / trig", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_trig_extremes();
    });
    suite.add("FloatDP / IEEE extremes / exp", [](Ariadne::Testing::Context& ctx) {
        TestFloatRounding<DoublePrecision> fixture(dp, ctx);
        fixture.test_floatdp_exp_extremes();
    });
    // Keep each oracle family a separate case so one failing operation
    // cannot suppress the audit of another. These run in ordinary CI.
    const auto add_binary64_oracle = [&suite](const char* name, const char* path,
                                              std::size_t total_rows, std::size_t binary64_rows,
                                              std::size_t outside_rows, auto evaluate) {
        suite.add(std::string("FloatDP / general oracle / ") + name,
                  [path, total_rows, binary64_rows, outside_rows, evaluate](Ariadne::Testing::Context& ctx) {
                      TestFloatRounding<DoublePrecision> fixture(dp, ctx);
                      fixture.test_floatdp_general_transcendental(path, total_rows, binary64_rows, outside_rows, evaluate);
                  });
    };
    add_binary64_oracle("exp", ARIADNE_FLOATMP_EXP_ORACLE_PATH, 320u, 80u, 72u,
                        [](auto mode, FloatDP value) { return exp(mode, value); });
    add_binary64_oracle("exp ordinary grid", ARIADNE_TEST_DATA_DIR "/floatdp_exp_grid.tsv", 1020u, 1020u, 1012u,
                        [](auto mode, FloatDP value) { return exp(mode, value); });
    add_binary64_oracle("centered exp", ARIADNE_FLOATMP_CENTERED_EXP_ORACLE_PATH, 568u, 120u, 64u,
                        [](auto mode, FloatDP value) { return exp(mode, value); });
    add_binary64_oracle("log", ARIADNE_FLOATMP_LOG_ORACLE_PATH, 452u, 100u, 72u,
                        [](auto mode, FloatDP value) { return log(mode, value); });
    add_binary64_oracle("log ordinary grid", ARIADNE_TEST_DATA_DIR "/floatdp_log_grid.tsv", 508u, 508u, 504u,
                        [](auto mode, FloatDP value) { return log(mode, value); });
    add_binary64_oracle("sin", ARIADNE_FLOATMP_SIN_ORACLE_PATH, 1080u, 144u, 104u,
                        [](auto mode, FloatDP value) { return sin(mode, value); });
    add_binary64_oracle("sin ordinary grid", ARIADNE_TEST_DATA_DIR "/floatdp_sin_grid.tsv", 1020u, 1020u, 1012u,
                        [](auto mode, FloatDP value) { return sin(mode, value); });
    add_binary64_oracle("cos", ARIADNE_FLOATMP_COS_ORACLE_PATH, 1080u, 144u, 104u,
                        [](auto mode, FloatDP value) { return cos(mode, value); });
    add_binary64_oracle("cos ordinary grid", ARIADNE_TEST_DATA_DIR "/floatdp_cos_grid.tsv", 1020u, 1020u, 1012u,
                        [](auto mode, FloatDP value) { return cos(mode, value); });
    add_binary64_oracle("tan", ARIADNE_FLOATMP_TAN_ORACLE_PATH, 1216u, 208u, 168u,
                        [](auto mode, FloatDP value) { return tan(mode, value); });
    add_binary64_oracle("tan ordinary grid", ARIADNE_TEST_DATA_DIR "/floatdp_tan_grid.tsv", 1020u, 1020u, 1012u,
                        [](auto mode, FloatDP value) { return tan(mode, value); });
    add_binary64_oracle("atan", ARIADNE_FLOATMP_ATAN_ORACLE_PATH, 1348u, 268u, 196u,
                        [](auto mode, FloatDP value) { return atan(mode, value); });
    add_binary64_oracle("asin", ARIADNE_FLOATMP_ASIN_ORACLE_PATH, 728u, 156u, 100u,
                        [](auto mode, FloatDP value) { return asin(mode, value); });
    add_binary64_oracle("acos", ARIADNE_FLOATMP_ACOS_ORACLE_PATH, 728u, 156u, 100u,
                        [](auto mode, FloatDP value) { return acos(mode, value); });
    register_precision("FloatMP-64", MultiplePrecision(64_bits));
    register_precision("FloatMP-192", MultiplePrecision(192_bits));
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
