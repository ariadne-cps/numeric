/***************************************************************************
 *            big_unsigned.cpp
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

/** @file big_unsigned.cpp
 *  @brief Native unsigned multiprecision arithmetic.
 *  @details Normalized multi-limb division is a variant of Knuth's Algorithm D
 *  \cite Knuth1997. Balanced large products use Karatsuba multiplication
 *  \cite KaratsubaOfman1962. The exact divide-and-conquer square-root
 *  construction follows the SqrtRem method described by Brent and Zimmermann
 *  \cite BrentZimmermann2010. Limb kernels, density gates, dispatch thresholds
 *  and workspace management are Ariadne-specific implementation choices.
 */

#include "numeric/big_unsigned.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64)
#include <intrin.h>
#endif

#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)
#include <immintrin.h>
#endif

namespace Ariadne {

#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
namespace Detail {
void mul_low_into_x86_64(BigUnsigned::LimbView a,
                         BigUnsigned::LimbView b,
                         BigUnsigned::MutableLimbView output) noexcept;
void mul_low_into_comba_x86_64(BigUnsigned::LimbView a,
                               BigUnsigned::LimbView b,
                               BigUnsigned::MutableLimbView output) noexcept;
void mul_low_into_carry_x86_64(BigUnsigned::LimbView a,
                               BigUnsigned::LimbView b,
                               BigUnsigned::MutableLimbView output) noexcept;
} // namespace Detail
#endif

#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
namespace Detail {
void mul_low_into_carry_arm64(BigUnsigned::LimbView a,
                              BigUnsigned::LimbView b,
                              BigUnsigned::MutableLimbView output) noexcept;
// B37: exact symmetric full square; requires 2*a.size() output limbs,
// disjoint from the canonical nonempty input, and at least eight limbs.
void square_into_symmetric_arm64(BigUnsigned::LimbView a,
                                 BigUnsigned::MutableLimbView output) noexcept;
} // namespace Detail
#endif

// Reference and native multiplication kernels now live in this translation
// unit alongside the architecture-specific division, decimal and dispatch
// paths. Architecture guards keep the previous per-target selections intact.
//
// Portable reference kernel (previously big_unsigned_fallback.cpp).
// Available even when an optimized backend is selected, for differential
// testing and baseline benchmarks.
namespace {

// This pure C++20 reference is available on all supported targets, even
// when an optimized architecture backend is selected for production.
// Keeping it compiled makes portable-vs-native tests and A/B benchmarks
// independent of ISA support.
// Portable 64x64 -> 128 multiply using only standard 64-bit arithmetic.
// Represent operands as a1*2^32 + a0 and b1*2^32 + b0.
std::pair<std::uint64_t, std::uint64_t> multiply_wide(
    std::uint64_t a, std::uint64_t b) noexcept {
    constexpr std::uint64_t mask = 0xffffffffull;
    const std::uint64_t a0 = a & mask;
    const std::uint64_t a1 = a >> 32u;
    const std::uint64_t b0 = b & mask;
    const std::uint64_t b1 = b >> 32u;

    const std::uint64_t p00 = a0 * b0;
    const std::uint64_t p01 = a0 * b1;
    const std::uint64_t p10 = a1 * b0;
    const std::uint64_t p11 = a1 * b1;

    // The middle accumulator is at most 3*(2^32-1), so 64 bits suffice.
    const std::uint64_t middle = (p00 >> 32u) + (p01 & mask) + (p10 & mask);
    const std::uint64_t low = (p00 & mask) | (middle << 32u);
    const std::uint64_t high = p11 + (p01 >> 32u) +
                               (p10 >> 32u) + (middle >> 32u);
    return {low, high};
}

// Compute the product modulo 2^(64*out.size()), storing only low limbs.
// The destination must be distinct from both source spans; kernel zeroes it.
// At each step the carry is below 2^64: (B-1)^2 + 2(B-1) = B^2-1.
void multiply_limbs(std::span<const std::uint64_t> a,
                    std::span<const std::uint64_t> b,
                    std::span<std::uint64_t> out) noexcept {
    std::fill(out.begin(), out.end(), std::uint64_t{0});

    for (std::size_t i = 0u; i < a.size() && i < out.size(); ++i) {
        std::uint64_t carry = 0u;
        const std::size_t terms = std::min(b.size(), out.size() - i);

        for (std::size_t j = 0u; j < terms; ++j) {
            const auto [low, high] = multiply_wide(a[i], b[j]);
            const std::uint64_t sum = out[i + j] + low;
            const std::uint64_t overflow1 = static_cast<std::uint64_t>(sum < low);
            const std::uint64_t result = sum + carry;
            const std::uint64_t overflow2 = static_cast<std::uint64_t>(result < sum);

            out[i + j] = result;
            carry = high + overflow1 + overflow2;
        }

        if (i + terms < out.size()) {
            // No prior row can have written beyond index i+terms-1.
            out[i + terms] = carry;
        }
    }
}

} // namespace

void BigUnsigned::mul_low_into_portable(
    LimbView a, LimbView b, MutableLimbView output) {
    multiply_limbs(a, b, output);
}

// x86-64 baseline, Comba and MULQ carry-chain kernels
// (previously big_unsigned_x86-64.cpp; original copyright Luca Geretti).
#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
namespace Detail {
namespace {

using Limb = BigUnsigned::Limb;

// Every supported x86-64 CPU has a 64x64->128 unsigned product.
// MSVC offers _umul128; GCC/Clang lower unsigned __int128 to the
// baseline instruction. No optional CPU extension or runtime CPUID.
// All shifts are on unsigned values; no signed-overflow assumptions.
std::pair<Limb, Limb> multiply_wide_x86_64(Limb a, Limb b) noexcept {
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64)
    unsigned __int64 high = 0u;
    const unsigned __int64 low = _umul128(a, b, &high);
    return {low, high};
#else
    __extension__ using Wide = unsigned __int128;
    const Wide product = static_cast<Wide>(a) * static_cast<Wide>(b);
    return {static_cast<Limb>(product),
            static_cast<Limb>(product >> 64u)};
#endif
}

} // namespace

// Same radix-B schoolbook recurrence as the portable reference, B=2^64.
// Every inner step satisfies product + existing_limb + carry < B^2,
// so high_product + two overflow bits is representable in one limb.
// Source spans and output must not overlap; all output words are set.
void mul_low_into_x86_64(BigUnsigned::LimbView a,
                         BigUnsigned::LimbView b,
                         BigUnsigned::MutableLimbView output) noexcept {
    std::fill(output.begin(), output.end(), Limb{0});

    for (std::size_t i = 0u; i < a.size() && i < output.size(); ++i) {
        Limb carry = 0u;
        const std::size_t terms = std::min(b.size(), output.size() - i);

        for (std::size_t j = 0u; j < terms; ++j) {
            const auto [low, high] = multiply_wide_x86_64(a[i], b[j]);
            const Limb sum = output[i + j] + low;
            const Limb overflow1 = static_cast<Limb>(sum < low);
            const Limb value = sum + carry;
            const Limb overflow2 = static_cast<Limb>(value < sum);

            output[i + j] = value;
            carry = high + overflow1 + overflow2;
        }

        if (i + terms < output.size()) {
            output[i + terms] = carry;
        }
    }
}

// Experimental column-wise (Comba) schoolbook multiplication in radix 2^64.
// The 192-bit lo:hi:top accumulator collects the 128-bit partial products
// for one output column plus the propagated high part of the preceding one.
// This structure writes each output digit exactly once. The low-word and
// high-word additions are unsigned, and their overflows extend 'top'.
// In an actual representable operand view, top is bounded by the number of
// products in a column; even in the all-ones case it fits a limb.
// No allocation, global state, BMI2, ADX or alignment beyond uint64_t.
// Input and output spans must be disjoint, including partial overlap.
void mul_low_into_comba_x86_64(BigUnsigned::LimbView a,
                               BigUnsigned::LimbView b,
                               BigUnsigned::MutableLimbView output) noexcept {
    std::fill(output.begin(), output.end(), Limb{0});
    if (a.empty() || b.empty()) {
        return;
    }

    // The highest nonzero product column is at a.size()+b.size()-2.
    // Avoid overflow in the size sum even for a truncated operation.
    const std::size_t columns =
        a.size() > std::numeric_limits<std::size_t>::max() - b.size()
            ? output.size()
            : std::min(output.size(), a.size() + b.size() - 1u);

    Limb lo = 0u, hi = 0u, top = 0u;
    for (std::size_t k = 0u; k < columns; ++k) {
        const std::size_t first = k >= b.size() ? k - b.size() + 1u : 0u;
        const std::size_t last = std::min(k, a.size() - 1u);
        for (std::size_t i = first; i <= last; ++i) {
            const auto [product_lo, product_hi] =
                multiply_wide_x86_64(a[i], b[k - i]);

            const Limb next_lo = lo + product_lo;
            const Limb carry_lo = static_cast<Limb>(next_lo < lo);
            const Limb next_hi = hi + product_hi;
            const Limb carry_hi = static_cast<Limb>(next_hi < hi);
            const Limb high_with_carry = next_hi + carry_lo;
            const Limb carry_hi_extra = static_cast<Limb>(
                high_with_carry < next_hi);

            lo = next_lo;
            hi = high_with_carry;
            top += carry_hi + carry_hi_extra;
        }

        output[k] = lo;
        lo = hi;
        hi = top;
        top = 0u;
    }
    if (columns < output.size()) {
        output[columns] = lo;
    }
}

// B53: ARM64 B38/B40's exact-zero row elimination and adaptive dense
// dispatch, now for the baseline x86-64 MULQ/ADDQ/ADCQ recurrence.
// The result buffer is zero-filled. If ai==0, the entire row's sum
// and final carry are zero: omitting it leaves the same result.
// The dense template has no per-row branch; only >=64 active rows
// and >=64 multiplier limbs pay for a linear density prescan.
// Neither kernel requires BMI2, ADX, new alignment or allocations.
#if (defined(__GNUC__) || defined(__clang__)) && \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(_MSC_VER)
namespace {

bool use_sparse_carry_rows_x86_64(BigUnsigned::LimbView rows) noexcept {
    const std::size_t threshold = std::max<std::size_t>(
        2u, rows.size() / 8u);
    std::size_t zeros = 0u;
    for (const Limb digit: rows) {
        if (digit == 0u && ++zeros >= threshold) {
            return true;
        }
    }
    return false;
}

template<bool SkipZeroRows>
void mul_low_into_carry_x86_64_impl(
    BigUnsigned::LimbView a, BigUnsigned::LimbView b,
    BigUnsigned::MutableLimbView output) noexcept {
    std::fill(output.begin(), output.end(), Limb{0});
    for (std::size_t i = 0u; i < a.size() && i < output.size(); ++i) {
        const Limb ai = a[i];
        if constexpr (SkipZeroRows) {
            if (ai == 0u) {
                continue;
            }
        }
        Limb carry = 0u;
        const std::size_t terms = std::min(b.size(), output.size() - i);
        for (std::size_t j = 0u; j < terms; ++j) {
            Limb lo = ai, hi;
            const Limb previous = output[i + j];
            const Limb bj = b[j];
            __asm__ volatile(
                "mulq %[bj]\n\t"
                "addq %[previous], %%rax\n\t"
                "adcq $0, %%rdx\n\t"
                "addq %[carry], %%rax\n\t"
                "adcq $0, %%rdx\n\t"
                : "+&a"(lo), "=&d"(hi)
                : [bj] "r"(bj), [previous] "r"(previous),
                  [carry] "r"(carry)
                : "cc");
            output[i + j] = lo;
            carry = hi;
        }
        if (i + terms < output.size()) {
            output[i + terms] = carry;
        }
    }
}
} // namespace
#endif

// Preserve the public test/benchmark entry point for the native kernel.
// Its MSVC implementation remains the historical B3 fallback.
void mul_low_into_carry_x86_64(BigUnsigned::LimbView a,
                               BigUnsigned::LimbView b,
                               BigUnsigned::MutableLimbView output) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(_MSC_VER)
    const std::size_t active = std::min(a.size(), output.size());
    if (active < 64u || b.size() < 64u ||
        use_sparse_carry_rows_x86_64(a.first(active))) {
        mul_low_into_carry_x86_64_impl<true>(a, b, output);
    } else {
        mul_low_into_carry_x86_64_impl<false>(a, b, output);
    }
#else
    mul_low_into_x86_64(a, b, output);
#endif
}
} // namespace Detail
#endif

// AArch64 MUL/UMULH/ADDS/ADC multiplication and symmetric square
// (previously big_unsigned_arm64.cpp; original copyright Luca Geretti).
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
namespace Detail {
using Limb = BigUnsigned::Limb;

// Native ARMv8-A row-schoolbook with explicit two-carry handling.
// Unlike the shared __int128 fused implementation, inline assembly fixes
// the sequence: MUL, UMULH, two ADDS/ADC pairs per product. This path
// demonstrated integrated speedups on Apple Silicon at 1024-4096 bits.
// The intermediate is bounded by (B-1)^2 + 2(B-1) = B^2-1, B=2^64.
// Inputs/output cannot overlap. Output is fully overwritten, no allocation.
// B39 compiles two exact kernels: dense B37 (no zero guard inside
// any row) and sparse B38 (skip exact-zero rows), choosing once before
// multiplying. The full and truncated output contracts are unchanged.
namespace {

// The B39 density scan is useful only for large rows. B40 bypasses
// it in each caller below 64 active outer or multiplier limbs:
// those cases and Karatsuba's 32/33-limb leaves retain B38's cheaper
// per-row zero guard. Large dense products still select B37's
// branch-free inner recurrence after a linear, early-exit scan.
bool use_sparse_rows(BigUnsigned::LimbView rows) noexcept {
    const std::size_t threshold = std::max<std::size_t>(
        2u, rows.size() / 8u);
    std::size_t zeros = 0u;
    for (const Limb limb: rows) {
        if (limb == 0u && ++zeros >= threshold) {
            return true;
        }
    }
    return false;
}

template<bool SkipZeroRows>
void mul_low_into_carry_arm64_impl(BigUnsigned::LimbView a,
                                   BigUnsigned::LimbView b,
                                   BigUnsigned::MutableLimbView output) noexcept {
    std::fill(output.begin(), output.end(), Limb{0});
    for (std::size_t i = 0u; i < a.size() && i < output.size(); ++i) {
        const Limb ai = a[i];
        // The dense instantiation is exactly B37's branch-free inner
        // recurrence. Only the sparse instantiation skips zero rows.
        if constexpr (SkipZeroRows) {
            if (ai == 0u) {
                continue;
            }
        }
        Limb carry = 0u;
        const std::size_t terms = std::min(b.size(), output.size() - i);
        for (std::size_t j = 0u; j < terms; ++j) {
            Limb lo, hi;
            const Limb bj = b[j];
            const Limb previous = output[i + j];
            __asm__ volatile(
                "mul %x[lo], %x[ai], %x[bj]\n\t"
                "umulh %x[hi], %x[ai], %x[bj]\n\t"
                "adds %x[lo], %x[lo], %x[previous]\n\t"
                "adc %x[hi], %x[hi], xzr\n\t"
                "adds %x[lo], %x[lo], %x[carry]\n\t"
                "adc %x[hi], %x[hi], xzr\n\t"
                : [lo] "=&r"(lo), [hi] "=&r"(hi)
                : [ai] "r"(ai), [bj] "r"(bj),
                  [previous] "r"(previous), [carry] "r"(carry)
                : "cc");
            output[i + j] = lo;
            carry = hi;
        }
        if (i + terms < output.size()) {
            output[i + terms] = carry;
        }
    }
}

} // namespace

void mul_low_into_carry_arm64(BigUnsigned::LimbView a,
                              BigUnsigned::LimbView b,
                              BigUnsigned::MutableLimbView output) noexcept {
    const std::size_t active = std::min(a.size(), output.size());
    // B40: preserve the measured B38 fast path for 1024/2048-bit
    // products and for the recursive base cases of cutoff-32
    // Karatsuba. Only large products pay for density classification.
    if (active < 64u || b.size() < 64u ||
        use_sparse_rows(a.first(active))) {
        mul_low_into_carry_arm64_impl<true>(a, b, output);
    } else {
        mul_low_into_carry_arm64_impl<false>(a, b, output);
    }
}

// B37: symmetric AArch64 full square. Off-diagonal products a[i]*a[j]
// with i<j are computed once using the same native carry-chain
// instruction sequence as the selected generic ARM64 multiplier.
// After doubling the off-diagonal sum, add the n diagonal products.
// This uses n*(n+1)/2 wide products instead of n*n. The two linear
// carry passes are exact in radix B=2^64; the final carry is zero
// since a^2 < B^(2*n). No heap allocation, new ISA extension,
// global state or compiler-specific optimization setting is needed.
// Contract: n>=8; output.size()==2*n; all views are disjoint.
namespace {
template<bool SkipZeroRows>
void square_into_symmetric_arm64_impl(BigUnsigned::LimbView a,
                                      BigUnsigned::MutableLimbView output) noexcept {
    __extension__ using Wide = unsigned __int128;
    const std::size_t n = a.size();
    std::fill(output.begin(), output.end(), Limb{0});

    // Accumulate the strictly upper triangle, one product per pair.
    // output[i+n] lies past all columns previously touched by row i.
    for (std::size_t i = 0u; i + 1u < n; ++i) {
        const Limb ai = a[i];
        // Dense rows retain B37's unchanged carry recurrence; sparse
        // rows skip zero cross-products. Diagonal additions always run.
        if constexpr (SkipZeroRows) {
            if (ai == 0u) {
                continue;
            }
        }
        Limb carry = 0u;
        for (std::size_t j = i + 1u; j < n; ++j) {
            const std::size_t k = i + j;
            const Limb bj = a[j];
            const Limb previous = output[k];
            Limb lo, hi;
            __asm__ volatile(
                "mul %x[lo], %x[ai], %x[bj]\n\t"
                "umulh %x[hi], %x[ai], %x[bj]\n\t"
                "adds %x[lo], %x[lo], %x[previous]\n\t"
                "adc %x[hi], %x[hi], xzr\n\t"
                "adds %x[lo], %x[lo], %x[carry]\n\t"
                "adc %x[hi], %x[hi], xzr\n\t"
                : [lo] "=&r"(lo), [hi] "=&r"(hi)
                : [ai] "r"(ai), [bj] "r"(bj),
                  [previous] "r"(previous), [carry] "r"(carry)
                : "cc");
            output[k] = lo;
            carry = hi;
        }
        output[i + n] = carry;
    }

    // Add the symmetric lower triangle by doubling cross terms.
    Limb carry = 0u;
    for (std::size_t k = 0u; k < output.size(); ++k) {
        const Limb word = output[k];
        output[k] = (word << 1u) | carry;
        carry = word >> 63u;
    }

    // Diagonal products occupy disjoint pairs of positions before
    // carry propagation. Wide additions preserve all carries.
    carry = 0u;
    for (std::size_t i = 0u; i < n; ++i) {
        const Wide diagonal = static_cast<Wide>(a[i]) * a[i];
        const std::size_t k = 2u * i;
        const Wide low = static_cast<Wide>(output[k]) +
                         static_cast<Limb>(diagonal) + carry;
        output[k] = static_cast<Limb>(low);
        carry = static_cast<Limb>(low >> 64u);
        const Wide high = static_cast<Wide>(output[k + 1u]) +
                          static_cast<Limb>(diagonal >> 64u) + carry;
        output[k + 1u] = static_cast<Limb>(high);
        carry = static_cast<Limb>(high >> 64u);
    }
}
} // namespace

void square_into_symmetric_arm64(BigUnsigned::LimbView a,
                                 BigUnsigned::MutableLimbView output) noexcept {
    // Only a[0..n-2] contributes off-diagonal rows. The diagonal
    // is evaluated for every input limb in either instantiation.
    // B40: at <=64 limbs (<=63 cross-product rows) avoid a second
    // scan; the original B38 row guard works particularly well on
    // the sparse powers used by the official benchmark.
    if (a.size() <= 64u ||
        use_sparse_rows(a.first(a.size() - 1u))) {
        square_into_symmetric_arm64_impl<true>(a, output);
    } else {
        square_into_symmetric_arm64_impl<false>(a, output);
    }
}
} // namespace Detail
#endif

BigUnsigned::MutableLimbView BigUnsigned::Scratch::acquire(std::size_t count) {
    if (count <= inline_capacity) {
        std::fill_n(_inline_limbs.data(), count, Limb{0});
        return {_inline_limbs.data(), count};
    }

    // A new request reuses existing vector capacity whenever possible.
    _heap.resize(count);
    std::fill(_heap.begin(), _heap.end(), Limb{0});
    return {_heap.data(), count};
}

std::size_t BigUnsigned::Scratch::capacity() const noexcept {
    return std::max(inline_capacity, _heap.capacity());
}

BigUnsigned::BigUnsigned(std::span<const Limb> digits) {
    set_limbs(digits);
}

BigUnsigned::Limb* BigUnsigned::mutable_data() noexcept {
    return _size <= inline_capacity ? _inline_limbs.data() : _heap.data();
}

void BigUnsigned::resize_for_result(std::size_t limbs) {
    if (limbs > inline_capacity) {
        _heap.resize(limbs, 0u);
    } else {
        _inline_limbs.fill(0u);
    }

    _size = limbs;
}

void BigUnsigned::normalize() noexcept {
    auto* digits = mutable_data();

    while (_size != 0u && digits[_size - 1u] == 0u) {
        --_size;
    }

    if (_size <= inline_capacity && !_heap.empty()) {
        // Read the significant digits before releasing heap storage.
        std::copy_n(_heap.data(), _size, _inline_limbs.data());
        _heap.clear();
    }
}

void BigUnsigned::assign(LimbView digits) {
    set_limbs(digits);
}

void BigUnsigned::set_limbs(std::span<const Limb> digits) {
    // The empty sequence is the unique representation of zero.
    while (!digits.empty() && digits.back() == 0u) {
        digits = digits.first(digits.size() - 1u);
    }

    if (digits.size() <= inline_capacity) {
        // Copy before mutating state: digits may refer to our own storage.
        std::array<Limb, inline_capacity> replacement{};
        std::copy(digits.begin(), digits.end(), replacement.begin());

        _inline_limbs = replacement;
        _size = digits.size();
        _heap.clear();
    } else {
        // Construct first so allocation failures leave this value intact.
        std::vector<Limb> replacement(digits.begin(), digits.end());

        _heap.swap(replacement);
        _size = digits.size();
    }
}

std::size_t BigUnsigned::bit_length() const noexcept {
    if (_size == 0u) {
        return 0u;
    }

    return 64u * (_size - 1u) +
           64u - static_cast<unsigned>(std::countl_zero(limb(_size - 1u)));
}

void BigUnsigned::swap(BigUnsigned& other) noexcept {
    using std::swap;
    swap(*this, other);
}

int compare(const BigUnsigned& a, const BigUnsigned& b) noexcept {
    if (a._size != b._size) {
        return a._size < b._size ? -1 : 1;
    }

    // Choose inline or heap storage just once per operand. In
    // particular, avoid repeated limb() bounds/storage checks while
    // scanning long equal prefixes from the most significant limb.
    const auto left = a.limbs();
    const auto right = b.limbs();
    for (std::size_t i = left.size(); i != 0u; --i) {
        const auto lhs = left[i - 1u];
        const auto rhs = right[i - 1u];
        if (lhs != rhs) {
            return lhs < rhs ? -1 : 1;
        }
    }

    return 0;
}

BigUnsigned::Limb BigUnsigned::add_into(
    LimbView a, LimbView b, MutableLimbView output) {
    const std::size_t count = std::max(a.size(), b.size());
    if (output.size() < count) {
        throw std::length_error("BigUnsigned add_into output too small");
    }

    Limb carry = 0u;
    for (std::size_t i = 0u; i < count; ++i) {
        const Limb left = i < a.size() ? a[i] : 0u;
        const Limb right = i < b.size() ? b[i] : 0u;
        const Limb sum = left + right;
        const Limb value = sum + carry;

        carry = static_cast<Limb>(sum < left || value < sum);
        output[i] = value;
    }

    const auto tail = output.subspan(count);
    std::fill(tail.begin(), tail.end(), Limb{0});
    return carry;
}

BigUnsigned::Limb BigUnsigned::sub_into(
    LimbView a, LimbView b, MutableLimbView output) {
    const std::size_t count = std::max(a.size(), b.size());
    if (output.size() < count) {
        throw std::length_error("BigUnsigned sub_into output too small");
    }

    Limb borrow = 0u;
    for (std::size_t i = 0u; i < count; ++i) {
        const Limb left = i < a.size() ? a[i] : 0u;
        const Limb right = i < b.size() ? b[i] : 0u;
        const Limb difference = left - right;
        const Limb value = difference - borrow;

        borrow = static_cast<Limb>(left < right || difference < borrow);
        output[i] = value;
    }

    const auto tail = output.subspan(count);
    std::fill(tail.begin(), tail.end(), Limb{0});
    return borrow;
}

bool BigUnsigned::any_bits_below(LimbView source, std::size_t limit) noexcept {
    const std::size_t whole = std::min(limit / 64u, source.size());
    for (std::size_t i = 0u; i < whole; ++i) {
        if (source[i] != 0u)
            return true;
    }
    const unsigned partial = static_cast<unsigned>(limit % 64u);
    return partial != 0u && whole < source.size() &&
           (source[whole] & ((Limb{1} << partial) - 1u)) != 0u;
}

std::size_t BigUnsigned::shift_right_into(
    LimbView source, std::size_t bits, MutableLimbView output) {
    const std::size_t whole = bits / 64u;
    const auto count = shift_right_output_limbs(source.size(), bits);
    if (output.size() < count) {
        throw std::length_error("BigUnsigned shift_right_into output too small");
    }
    const unsigned partial = static_cast<unsigned>(bits % 64u);
    for (std::size_t i = 0u; i < count; ++i) {
        const Limb low = source[whole + i];
        const Limb high = i + 1u < count ? source[whole + i + 1u] : Limb{0};
        output[i] = partial == 0u ? low : (low >> partial) | (high << (64u - partial));
    }
    const auto tail = output.subspan(count);
    std::fill(tail.begin(), tail.end(), Limb{0});
    auto used = count;
    while (used != 0u && output[used - 1u] == 0u)
        --used;
    return used;
}

// R38: compute a short-bit-shifted sum/difference directly into
// BigUnsigned's own storage. Neither input is ever materialized as
// a shifted BigUnsigned. The Subtract mode assumes a>=b after shifts
// and detects negative results through the final borrow.
template<bool Subtract>
BigUnsigned BigUnsigned::shifted_combine(
    LimbView a, unsigned shift_a, LimbView b, unsigned shift_b) {
    if (shift_a >= 64u || shift_b >= 64u) {
        throw std::invalid_argument("shifted_combine requires shifts <64");
    }

    // Each valid 64-bit limb range has at most SIZE_MAX/8 elements;
    // one spill word and one carry word still fit the size type.
    const std::size_t size_a = a.size() + (shift_a != 0u && !a.empty() ? 1u : 0u);
    const std::size_t size_b = b.size() + (shift_b != 0u && !b.empty() ? 1u : 0u);
    const std::size_t count = std::max(size_a, size_b);
    if (count == 0u) {
        return BigUnsigned{};
    }

    BigUnsigned result;
    result.resize_for_result(count + 1u);
    Limb* out = result.mutable_data();
    Limb carry_or_borrow = 0u;

    const Limb* const ap = a.data();
    const Limb* const bp = b.data();
    const std::size_t as = a.size(), bs = b.size();
    auto accumulate = [&](Limb av, Limb bv, std::size_t i) {
        if constexpr (Subtract) {
            const Limb partial = av - bv;
            const Limb value = partial - carry_or_borrow;
            carry_or_borrow = static_cast<Limb>(
                av < bv || partial < carry_or_borrow);
            out[i] = value;
        } else {
            const Limb partial = av + bv;
            const Limb value = partial + carry_or_borrow;
            carry_or_borrow = static_cast<Limb>(
                partial < av || value < partial);
            out[i] = value;
        }
    };

    // D41: x86-64's single shifted first operand carries its spill
    // bits forward rather than rereading the preceding input limb.
    // Other operand/shift arrangements keep the proven R38 loop.
#if defined(__x86_64__) || defined(_M_X64)
    if (shift_a != 0u && shift_b == 0u) {
        Limb spill = 0u;
        for (std::size_t i = 0u; i < count; ++i) {
            const Limb current = i < as ? ap[i] : Limb{0};
            const Limb av = (current << shift_a) | spill;
            spill = current >> (64u - shift_a);
            const Limb bv = i < bs ? bp[i] : Limb{0};
            accumulate(av, bv, i);
        }
    } else
#endif
    {
        for (std::size_t i = 0u; i < count; ++i) {
            Limb av = i < as ? ap[i] : Limb{0};
            if (shift_a != 0u) {
                av <<= shift_a;
                if (i != 0u && i - 1u < as) {
                    av |= ap[i - 1u] >> (64u - shift_a);
                }
            }
            Limb bv = i < bs ? bp[i] : Limb{0};
            if (shift_b != 0u) {
                bv <<= shift_b;
                if (i != 0u && i - 1u < bs) {
                    bv |= bp[i - 1u] >> (64u - shift_b);
                }
            }
            accumulate(av, bv, i);
        }
    }

    if constexpr (Subtract) {
        if (carry_or_borrow != 0u) {
            throw std::underflow_error("negative shifted difference");
        }
    }
    out[count] = Subtract ? Limb{0} : carry_or_borrow;
    result.normalize();
    return result;
}

BigUnsigned BigUnsigned::add_shifted(
    LimbView a, unsigned shift_a, LimbView b, unsigned shift_b) {
    return shifted_combine<false>(a, shift_a, b, shift_b);
}

BigUnsigned BigUnsigned::sub_shifted(
    LimbView a, unsigned shift_a, LimbView b, unsigned shift_b) {
    return shifted_combine<true>(a, shift_a, b, shift_b);
}

BigUnsigned add(const BigUnsigned& a, const BigUnsigned& b) {
    const std::size_t count = std::max(a._size, b._size);
    if (count == 0u)
        return BigUnsigned{};
    if (count == 1u) {
        const auto left = a._size == 0u ? BigUnsigned::Limb{0} : a._inline_limbs[0u];
        const auto right = b._size == 0u ? BigUnsigned::Limb{0} : b._inline_limbs[0u];
        const auto low = left + right;
        if (low >= left)
            return BigUnsigned(low);
        const std::array<BigUnsigned::Limb, 2u> digits{low, 1u};
        return BigUnsigned(digits);
    }

    BigUnsigned result;
    result.resize_for_result(count + 1u);
    auto out = BigUnsigned::MutableLimbView(result.mutable_data(), count + 1u);
    out[count] = BigUnsigned::add_into(a.limbs(), b.limbs(), out.first(count));
    result.normalize();
    return result;
}

BigUnsigned sub(const BigUnsigned& a, const BigUnsigned& b) {
    if (a._size < b._size) {
        throw std::underflow_error("BigUnsigned negative result");
    }

    const auto left = a.limbs();
    const auto right = b.limbs();
    std::size_t active = a._size;

    // B41: if the canonical operands have equal width, identical
    // leading limbs cancel exactly. The first different limb decides
    // the unsigned ordering; the result needs at most 'active' limbs.
    // This avoids allocating/subtracting dozens of high zero-result
    // limbs for nearly equal large integers. A dense random pair
    // generally differs in its first (highest) inspected limb.
    if (a._size == b._size) {
        while (active != 0u && left[active - 1u] == right[active - 1u]) {
            --active;
        }
        if (active == 0u) {
            return BigUnsigned{};
        }
        if (left[active - 1u] < right[active - 1u]) {
            throw std::underflow_error("BigUnsigned negative result");
        }
    }

    if (active == 1u) {
        return BigUnsigned(left[0u] - (right.empty() ? 0u : right[0u]));
    }
    BigUnsigned result;
    result.resize_for_result(active);
    const auto out = BigUnsigned::MutableLimbView(
        result.mutable_data(), active);
    // The high differing limb (or unequal canonical lengths) proves
    // a>=b, so subtraction cannot borrow out of the active range.
    (void)BigUnsigned::sub_into(
        left.first(active), right.first(std::min(active, right.size())), out);
    result.normalize();
    return result;
}

BigUnsigned shift_left(const BigUnsigned& a, std::size_t bits) {
    return BigUnsigned::shift_left_view(a.limbs(), bits);
}

BigUnsigned BigUnsigned::shift_left_view(LimbView source, std::size_t bits) {
    if (source.empty()) {
        return BigUnsigned{};
    }

    const std::size_t words = bits / 64u;
    const unsigned offset = static_cast<unsigned>(bits % 64u);

    // a has at most SIZE_MAX/8 limbs, words<=SIZE_MAX/64; their sum
    // plus the spill limb fits size_t, even for the largest bit count.
    BigUnsigned result;
    result.resize_for_result(source.size() + words + 1u);
    auto* digits = result.mutable_data();

    BigUnsigned::Limb carry = 0u;
    for (std::size_t i = 0u; i < source.size(); ++i) {
        const auto value = source[i];

        digits[words + i] = (value << offset) | carry;
        carry = offset == 0u ? 0u : (value >> (64u - offset));
    }

    digits[words + source.size()] = carry;
    result.normalize();

    return result;
}

BigUnsigned shift_right(const BigUnsigned& a, std::size_t bits) {
    return BigUnsigned::shift_right_view(a.limbs(), bits);
}

BigUnsigned BigUnsigned::shift_right_view(LimbView source, std::size_t bits) {
    const std::size_t words = bits / 64u;
    if (words >= source.size())
        return BigUnsigned{};
    BigUnsigned result;
    result.resize_for_result(source.size() - words);
    (void)BigUnsigned::shift_right_into(source, bits,
                                        BigUnsigned::MutableLimbView(result.mutable_data(), result._size));
    result.normalize();
    return result;
}

// Divide a 128-bit (high:low) numerator by a nonzero 64-bit divisor.
// Caller invariant: high < divisor, so the quotient fits one limb.
// Used for both single-limb division and multiprecision quotient estimates.
namespace {

#if !(defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))) &&          \
    !(defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)) && \
    !(defined(ARIADNE_BIG_UNSIGNED_X86_64) && (defined(__GNUC__) || defined(__clang__)) && !defined(_MSC_VER))
// Retain the correctness-first, ISA-independent C++20 fallback.
[[maybe_unused]] std::pair<std::uint64_t, std::uint64_t> divide_wide_portable(
    std::uint64_t high, std::uint64_t low, std::uint64_t divisor) noexcept {
    std::uint64_t remainder = high;
    std::uint64_t quotient = 0u;
    for (unsigned bit = 64u; bit != 0u; --bit) {
        const std::uint64_t overflow = remainder >> 63u;
        remainder = (remainder << 1u) | ((low >> (bit - 1u)) & std::uint64_t{1});
        if (overflow != 0u || remainder >= divisor) {
            remainder -= divisor;
            quotient |= std::uint64_t{1} << (bit - 1u);
        }
    }
    return {quotient, remainder};
}

#endif

std::pair<std::uint64_t, std::uint64_t> divide_wide(
    std::uint64_t high, std::uint64_t low, std::uint64_t divisor) noexcept {
    // Dividing a single 64-bit limb does not require wide arithmetic.
    if (high == 0u) {
        return {low / divisor, low % divisor};
    }
#if defined(ARIADNE_BIG_UNSIGNED_ARM64) && (defined(__GNUC__) || defined(__clang__))
    // B48: a 32-bit divisor admits an exact 128/32 quotient via
    // two 64/32 hardware divisions, instead of the compiler's
    // 128/64 __udivti3 helper on ARM64. Since high<divisor<2^32,
    // both partial numerators fit 64 bits and the quotient halves
    // fit 32 bits. The same exact result serves joint, quotient-only
    // and remainder-only callers. Leave other targets and all
    // larger divisors on their existing paths.
    if (divisor <= std::uint64_t{0xffffffffu}) {
        constexpr std::uint64_t mask = 0xffffffffULL;
        const std::uint64_t upper = (high << 32u) | (low >> 32u);
        const std::uint64_t quotient_high = upper / divisor;
        const std::uint64_t upper_remainder = upper % divisor;
        const std::uint64_t lower =
            (upper_remainder << 32u) | (low & mask);
        const std::uint64_t quotient_low = lower / divisor;
        return {(quotient_high << 32u) | quotient_low, lower % divisor};
    }
#endif
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)
    // MSVC x64 intrinsic available since Visual Studio 2019.
    unsigned __int64 remainder = 0u;
    const unsigned __int64 quotient = _udiv128(
        high, low, divisor, &remainder);
    return {quotient, remainder};
#elif defined(ARIADNE_BIG_UNSIGNED_X86_64) && (defined(__GNUC__) || defined(__clang__)) && \
    !defined(_MSC_VER)
    // B26: DIVQ divides RDX:RAX by a 64-bit operand, returning
    // quotient in RAX and remainder in RDX. The caller guarantees
    // 0 <= high < divisor, so the quotient fits in 64 bits and the
    // hardware divide cannot overflow. Both registers are read/write
    // operands; the divisor is distinct from them. No BMI2/ADX,
    // extra build flags or CPU dispatch are required.
    __asm__ volatile(
        "divq %[divisor]"
        : "+a"(low), "+d"(high)
        : [divisor] "r"(divisor)
        : "cc");
    return {low, high};
#elif defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    // The extension is supported here; suppress only -Wpedantic.
    __extension__ using Wide = unsigned __int128;
    const Wide dividend = (static_cast<Wide>(high) << 64u) |
                          static_cast<Wide>(low);
    return {static_cast<std::uint64_t>(dividend / divisor),
            static_cast<std::uint64_t>(dividend % divisor)};
#else
    return divide_wide_portable(high, low, divisor);
#endif
}

// B57: exact 64-bit preinverted normalized 2-by-1 division.
// For B=2^64 and B/2 <= d < B, inverse=floor((B^2-1)/d)-B.
// The quotient approximation uses one wide product, two carry
// corrections and no DIVQ per limb; d is fixed for the whole stream.
// B63: GCC x86-64 selects it for >=16-limb quotient-producing
// callers, based on the GMP-verified B62 16/32/64-limb timings,
// and (B61) >=8-limb single-limb remainder-only callers.
// Other general division callers retain their existing selection.
// The normalized square-root division also reuses this helper on ARM64
// and Clang. No BMI2/ADX or other optional instructions are required.
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
std::pair<std::uint64_t, std::uint64_t> divide_preinverted(
    std::uint64_t high, std::uint64_t low,
    std::uint64_t normalized, std::uint64_t inverse) noexcept {
    __extension__ using Wide = unsigned __int128;
    const Wide estimate = static_cast<Wide>(high) * inverse;
    const Wide sum = estimate +
                     (static_cast<Wide>(high + 1u) << 64u) + low;
    std::uint64_t quotient = static_cast<std::uint64_t>(sum >> 64u);
    const std::uint64_t estimate_low = static_cast<std::uint64_t>(sum);
    std::uint64_t remainder = low - quotient * normalized;
    const std::uint64_t low_estimate =
        static_cast<std::uint64_t>(remainder > estimate_low);
    quotient -= low_estimate;
    remainder += low_estimate * normalized;
    if (remainder >= normalized) {
        ++quotient;
        remainder -= normalized;
    }
    return {quotient, remainder};
}

#endif

#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER) && defined(__SIZEOF_INT128__)
// B61: same exact B57 normalized pi1 used by quotient-producing division.
// Rem-only inputs need the remainder, not an entire quotient array.
std::uint64_t remainder_preinverted_x86_64(
    BigUnsigned::LimbView words, std::uint64_t divisor) noexcept {
    const unsigned shift = static_cast<unsigned>(std::countl_zero(divisor));
    const std::uint64_t normalized = divisor << shift;
    const std::uint64_t inverse = divide_wide(
                                      ~normalized, std::numeric_limits<std::uint64_t>::max(),
                                      normalized)
                                      .first;
    std::uint64_t remaining = shift == 0u ? std::uint64_t{0} : words.back() >> (64u - shift);
    for (std::size_t i = words.size(); i != 0u; --i) {
        const std::uint64_t low = shift == 0u ? words[i - 1u] : (words[i - 1u] << shift) | (i > 1u ? words[i - 2u] >> (64u - shift) : std::uint64_t{0});
        remaining = divide_preinverted(
                        remaining, low, normalized, inverse)
                        .second;
    }
    return remaining >> shift;
}
#endif

} // namespace

BigUnsigned::Limb BigUnsigned::divrem_limb_into(
    LimbView a, Limb divisor, MutableLimbView quotient) {
    if (divisor == 0u) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    if (quotient.size() < a.size()) {
        throw std::length_error("BigUnsigned quotient output too small");
    }

    // B57: division by 2^k is an exact right shift and mask,
    // valid on every target; handle k=0 without an invalid shift.
    if (std::has_single_bit(divisor)) {
        const unsigned bits = static_cast<unsigned>(std::countr_zero(divisor));
        if (bits == 0u) {
            std::copy(a.begin(), a.end(), quotient.begin());
        } else {
            for (std::size_t i = 0u; i < a.size(); ++i) {
                const Limb upper = i + 1u < a.size() ? a[i + 1u] : Limb{0};
                quotient[i] = (a[i] >> bits) | (upper << (64u - bits));
            }
        }
        const auto tail = quotient.subspan(a.size());
        std::fill(tail.begin(), tail.end(), Limb{0});
        return a.empty() ? Limb{0} : (a.front() & (divisor - 1u));
    }

#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER) &&                 \
    defined(__SIZEOF_INT128__)
    // B63: the exact B62 GMP-verified pi1 kernel beats DIVQ
    // at 16, 32 and 64 limbs on the user's GCC x86-64 host.
    // Preserve DIVQ below 16 limbs and on other compiler/ISA paths.
    // Construct the exact reciprocal with one native 128/64 DIVQ:
    // (B^2-1)/normalized - B = ((B-1-normalized)*B+B-1)/normalized.
    if (a.size() >= 16u) {
        const unsigned shift = static_cast<unsigned>(std::countl_zero(divisor));
        const Limb normalized = divisor << shift;
        const Limb inverse = divide_wide(
                                 ~normalized, std::numeric_limits<Limb>::max(),
                                 normalized)
                                 .first;
        Limb rem = shift == 0u ? Limb{0} : a.back() >> (64u - shift);
        for (std::size_t i = a.size(); i != 0u; --i) {
            const Limb low = shift == 0u ? a[i - 1u] : (a[i - 1u] << shift) | (i > 1u ? a[i - 2u] >> (64u - shift) : Limb{0});
            const auto [digit, next] = divide_preinverted(
                rem, low, normalized, inverse);
            quotient[i - 1u] = digit;
            rem = next;
        }
        const auto tail = quotient.subspan(a.size());
        std::fill(tail.begin(), tail.end(), Limb{0});
        return rem >> shift;
    }
#endif

#if defined(ARIADNE_BIG_UNSIGNED_ARM64) && defined(__SIZEOF_INT128__) && \
    (defined(__GNUC__) || defined(__clang__))
    // B49: amortize a small divisor's reciprocal over a whole
    // multi-limb quotient. B48 needed two native UDIV instructions
    // for every limb (two exact 64/32 steps). For >=8 limbs, one
    // precomputed R=floor(2^64/divisor) replaces both divisions
    // with UMULH and at most one correction per 32-bit half.
    // The small-input path stays unchanged to avoid setup overhead.
    if (a.size() >= 8u &&
        divisor <= Limb{0xffffffffu}) {
        __extension__ using Wide = unsigned __int128;
        const Limb maximum = std::numeric_limits<Limb>::max();
        const Limb reciprocal = maximum / divisor +
                                static_cast<Limb>(maximum % divisor == divisor - 1u);
        const auto divide_half = [divisor, reciprocal](Limb numerator) {
            // Numerator < divisor*2^32 < 2^64.
            // R=floor(2^64/divisor) yields a quotient estimate
            // either exact or one low; residual is <2*divisor.
            Limb digit = static_cast<Limb>(
                (static_cast<Wide>(numerator) * reciprocal) >> 64u);
            Limb residual = numerator - digit * divisor;
            if (residual >= divisor) {
                ++digit;
                residual -= divisor;
            }
            return std::pair<Limb, Limb>{digit, residual};
        };
        Limb remainder = 0u;
        for (std::size_t i = a.size(); i != 0u; --i) {
            const Limb word = a[i - 1u];
            const Limb upper = (remainder << 32u) | (word >> 32u);
            const auto [high_digit, partial] = divide_half(upper);
            const Limb lower = (partial << 32u) |
                               (word & Limb{0xffffffffu});
            const auto [low_digit, next] = divide_half(lower);
            quotient[i - 1u] = (high_digit << 32u) | low_digit;
            remainder = next;
        }
        const auto tail = quotient.subspan(a.size());
        std::fill(tail.begin(), tail.end(), Limb{0});
        return remainder;
    }
#endif
    Limb remainder = 0u;
    std::size_t remaining = a.size();
    // A leading limb below the divisor is already the exact remainder;
    // its quotient digit is zero. In normalized short FloatMP ratios
    // this removes the redundant first divide of a two-limb numerator.
    if (remaining != 0u && a.back() < divisor) {
        quotient[--remaining] = 0u;
        remainder = a.back();
    }
    for (std::size_t i = remaining; i != 0u; --i) {
        const auto [digit, next] = divide_wide(
            remainder, a[i - 1u], divisor);
        quotient[i - 1u] = digit;
        remainder = next;
    }
    const auto tail = quotient.subspan(a.size());
    std::fill(tail.begin(), tail.end(), Limb{0});
    return remainder;
}

// B62: caller-owned quotient comparison for the SAME non-power-of-two
// single-limb inputs, without changing production's >=64 limb pi1 gate.
// Both helpers retain the public kernel's exact quotient-output contract.
// Defined only for the GCC x86-64 configuration under test.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER) &&                 \
    defined(__SIZEOF_INT128__)
BigUnsigned::Limb quotient_limb_pi1_into_diagnostic(
    BigUnsigned::LimbView a, BigUnsigned::Limb divisor,
    BigUnsigned::MutableLimbView quotient) {
    using Limb = BigUnsigned::Limb;
    if (divisor == 0u) {
        throw std::domain_error("B62 quotient pi1 division by zero");
    }
    if (quotient.size() < a.size()) {
        throw std::length_error("B62 quotient pi1 output too small");
    }
    if (a.empty() || std::has_single_bit(divisor)) {
        return BigUnsigned::divrem_limb_into(a, divisor, quotient);
    }
    const unsigned shift = static_cast<unsigned>(std::countl_zero(divisor));
    const Limb normalized = divisor << shift;
    const Limb inverse = divide_wide(
                             ~normalized, std::numeric_limits<Limb>::max(), normalized)
                             .first;
    Limb remaining = shift == 0u ? Limb{0} : a.back() >> (64u - shift);
    for (std::size_t i = a.size(); i != 0u; --i) {
        const Limb low = shift == 0u ? a[i - 1u] : (a[i - 1u] << shift) | (i > 1u ? a[i - 2u] >> (64u - shift) : Limb{0});
        const auto [digit, next] = divide_preinverted(
            remaining, low, normalized, inverse);
        quotient[i - 1u] = digit;
        remaining = next;
    }
    std::fill(quotient.begin() + static_cast<std::ptrdiff_t>(a.size()),
              quotient.end(), Limb{0});
    return remaining >> shift;
}

BigUnsigned::Limb quotient_limb_divq_into_diagnostic(
    BigUnsigned::LimbView a, BigUnsigned::Limb divisor,
    BigUnsigned::MutableLimbView quotient) {
    using Limb = BigUnsigned::Limb;
    if (divisor == 0u) {
        throw std::domain_error("B62 quotient DIVQ division by zero");
    }
    if (quotient.size() < a.size()) {
        throw std::length_error("B62 quotient DIVQ output too small");
    }
    Limb remaining = 0u;
    for (std::size_t i = a.size(); i != 0u; --i) {
        const auto [digit, next] = divide_wide(remaining, a[i - 1u], divisor);
        quotient[i - 1u] = digit;
        remaining = next;
    }
    std::fill(quotient.begin() + static_cast<std::ptrdiff_t>(a.size()),
              quotient.end(), Limb{0});
    return remaining;
}
#endif

// B61: independent diagnostic reference to the *old* owning single-limb
// DIVQ remainder. This preserves the B60 baseline after pi1 promotion.
BigUnsigned rem_limb_divq_diagnostic(
    const BigUnsigned& a, const BigUnsigned& b) {
    if (b.size() != 1u) {
        return rem(a, b);
    }
    const auto words = a.limbs();
    const BigUnsigned::Limb divisor = b.limb(0u);
    BigUnsigned::Limb remaining = 0u;
    for (std::size_t i = words.size(); i != 0u; --i) {
        remaining = divide_wide(remaining, words[i - 1u], divisor).second;
    }
    return BigUnsigned(remaining);
}

// Preserve the B60 diagnostic pi1 comparison on the exact same operands.
// Production now selects the identical preinverse kernel only on GCC x86-64
// for non-power-of-two single-limb divisors and >=8-limb dividends.
BigUnsigned rem_limb_preinverse_diagnostic(
    const BigUnsigned& a, const BigUnsigned& b) {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER) &&                 \
    defined(__SIZEOF_INT128__)
    if (b.size() == 1u && a.size() >= 8u &&
        !std::has_single_bit(b.limb(0u))) {
        return BigUnsigned(remainder_preinverted_x86_64(
            a.limbs(), b.limb(0u)));
    }
#endif
    return rem(a, b);
}

std::pair<BigUnsigned, BigUnsigned::Limb> divrem_limb(
    const BigUnsigned& a, BigUnsigned::Limb divisor) {
    BigUnsigned::Scratch scratch;
    auto digits = scratch.acquire(a.size());
    const auto remainder = BigUnsigned::divrem_limb_into(
        a.limbs(), divisor, digits);
    return {BigUnsigned(digits), remainder};
}

std::size_t BigUnsigned::divrem_scratch_limbs(
    std::size_t dividend_limbs, std::size_t divisor_limbs) {
    if (divisor_limbs < 2u || dividend_limbs < divisor_limbs) {
        return 0u;
    }
    const auto max = std::numeric_limits<std::size_t>::max();
    if (divisor_limbs > max - 1u ||
        dividend_limbs > max - 1u - divisor_limbs) {
        throw std::length_error("BigUnsigned division scratch size overflow");
    }
    // B27: the fused subtraction eliminates the digit-product buffer.
    // Only the normalized dividend (n+1) and divisor (m) remain.
    return dividend_limbs + divisor_limbs + 1u;
}

namespace {

#if !(defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))) && \
    !(defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__))
// Portable 64x64 -> 128 fallback for the fused division step. The
// same algebra as the reference multiply kernel: no wide integer or
// optional CPU instruction is required.
[[maybe_unused]] std::pair<BigUnsigned::Limb, BigUnsigned::Limb>
    multiply_digit_portable(BigUnsigned::Limb x, BigUnsigned::Limb y) noexcept {
    using Limb = BigUnsigned::Limb;
    constexpr Limb mask = 0xffffffffULL;
    const Limb x0 = x & mask, x1 = x >> 32u, y0 = y & mask, y1 = y >> 32u;
    const Limb p00 = x0 * y0, p01 = x0 * y1, p10 = x1 * y0, p11 = x1 * y1;
    const Limb middle = (p00 >> 32u) + (p01 & mask) + (p10 & mask);
    return {(p00 & mask) | (middle << 32u),
            p11 + (p01 >> 32u) + (p10 >> 32u) + (middle >> 32u)};
}

#endif

template<bool Subtract>
BigUnsigned::Limb accumulate_product(
    BigUnsigned::LimbView a, BigUnsigned::LimbView b,
    BigUnsigned::MutableLimbView output) noexcept {
    using Limb = BigUnsigned::Limb;
    Limb escaped = 0u;
    for (std::size_t i = 0u; i < a.size(); ++i) {
        if (a[i] == 0u) {
            continue;
        }
        Limb carry = 0u;
        for (std::size_t j = 0u; j < b.size(); ++j) {
            Limb low, high;
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)
            low = _umul128(a[i], b[j], &high);
            const Limb previous = low;
            low += carry;
            high += static_cast<Limb>(low < previous);
#elif defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
            __extension__ using Wide = unsigned __int128;
            const Wide product = static_cast<Wide>(a[i]) * b[j] + carry;
            low = static_cast<Limb>(product);
            high = static_cast<Limb>(product >> 64u);
#else
            const auto product = multiply_digit_portable(a[i], b[j]);
            low = product.first + carry;
            high = product.second + static_cast<Limb>(low < product.first);
#endif
            const Limb old = output[i + j];
            if constexpr (Subtract) {
                output[i + j] = old - low;
                carry = high + static_cast<Limb>(old < low);
            } else {
                output[i + j] = old + low;
                carry = high + static_cast<Limb>(output[i + j] < old);
            }
        }
        for (std::size_t k = i + b.size(); carry != 0u && k < output.size(); ++k) {
            const Limb old = output[k];
            if constexpr (Subtract) {
                output[k] = old - carry;
                carry = static_cast<Limb>(old < carry);
            } else {
                output[k] = old + carry;
                carry = static_cast<Limb>(output[k] < old);
            }
        }
        escaped |= carry;
    }
    return escaped;
}

// Subtract digit*divisor from the (m+1)-limb partial dividend in
// place, fusing multiplication and subtraction into one pass.
// Each carry is the high product limb plus the subtraction borrow.
// The wide product+carry is < 2^128, so carry always fits 64 bits.
// Return whether the signed mathematical difference is negative.
template<bool SparseZero>
bool subtract_digit_product(BigUnsigned::MutableLimbView window,
                            BigUnsigned::LimbView divisor,
                            BigUnsigned::Limb digit) noexcept {
    using Limb = BigUnsigned::Limb;
    Limb carry = 0u;
    for (std::size_t i = 0u; i < divisor.size(); ++i) {
        if constexpr (SparseZero) {
            // If this normalized divisor limb is zero, the high
            // product vanishes. Only the incoming carry/borrow must
            // be subtracted; the dense kernel stays unchanged.
            if (divisor[i] == 0u) {
                const Limb old = window[i];
                window[i] = old - carry;
                carry = static_cast<Limb>(old < carry);
                continue;
            }
        }
        Limb low, high;
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)
        high = 0u;
        low = _umul128(divisor[i], digit, &high);
        const Limb previous = low;
        low += carry;
        high += static_cast<Limb>(low < previous);
#elif defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
        __extension__ using Wide = unsigned __int128;
        const Wide product = static_cast<Wide>(divisor[i]) * digit + carry;
        low = static_cast<Limb>(product);
        high = static_cast<Limb>(product >> 64u);
#else
        const auto [product_low, product_high] =
            multiply_digit_portable(divisor[i], digit);
        low = product_low + carry;
        high = product_high + static_cast<Limb>(low < product_low);
#endif
        const Limb old = window[i];
        window[i] = old - low;
        carry = high + static_cast<Limb>(old < low);
    }
    const std::size_t m = divisor.size();
    const Limb old = window[m];
    window[m] = old - carry;
    return old < carry;
}

// B55: x86-64 GNU/Clang baseline MULQ/ADDQ/ADCQ/SUBQ/ADCQ
// specialization for the existing fused digit-product subtraction.
// It computes high:low = divisor[i]*digit + carry, subtracts
// low from window[i], then folds the subtraction borrow into high.
// The exact recurrence and (m+1)-limb two's-complement result
// match subtract_digit_product<SparseZero>. Skipping a zero divisor
// limb still subtracts the incoming carry/borrow. No BMI2/ADX.
// Production selects this kernel for divisor lengths >=8 limbs;
// smaller divisors retain the C++ wide implementation.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && (defined(__GNUC__) || defined(__clang__)) && \
    !defined(_MSC_VER)
template<bool SparseZero>
bool subtract_digit_product_x86_64(
    BigUnsigned::MutableLimbView window,
    BigUnsigned::LimbView divisor,
    BigUnsigned::Limb digit) noexcept {
    using Limb = BigUnsigned::Limb;
    Limb carry = 0u;
    for (std::size_t i = 0u; i < divisor.size(); ++i) {
        if constexpr (SparseZero) {
            if (divisor[i] == 0u) {
                const Limb old = window[i];
                window[i] = old - carry;
                carry = static_cast<Limb>(old < carry);
                continue;
            }
        }
        Limb low = divisor[i], high;
        Limb old = window[i];
        __asm__ volatile(
            "mulq %[digit]\n\t"
            "addq %[carry], %%rax\n\t"
            "adcq $0, %%rdx\n\t"
            "subq %%rax, %[old]\n\t"
            "adcq $0, %%rdx\n\t"
            : "+&a"(low), "=&d"(high), [old] "+&r"(old)
            : [digit] "r"(digit), [carry] "r"(carry)
            : "cc");
        window[i] = old;
        carry = high;
    }
    const std::size_t m = divisor.size();
    const Limb old = window[m];
    window[m] = old - carry;
    return old < carry;
}
#endif

// Undo one unit of an overestimated quotient digit. When the
// subtraction was negative, the working window holds its two's
// complement modulo B^(m+1). After adding the divisor back, a
// nonzero high limb means the estimate is still too large.
// Knuth's normalized estimate needs at most two such add-backs \cite Knuth1997.
void add_back_divisor(BigUnsigned::MutableLimbView window,
                      BigUnsigned::LimbView divisor) noexcept {
    using Limb = BigUnsigned::Limb;
    Limb carry = 0u;
    for (std::size_t i = 0u; i < divisor.size(); ++i) {
        const Limb old = window[i];
        const Limb sum = old + divisor[i];
        const Limb result = sum + carry;
        carry = static_cast<Limb>((sum < old) || (result < sum));
        window[i] = result;
    }
    window[divisor.size()] += carry;
}

} // namespace

template<bool WantQuotient, bool WantRemainder>
void BigUnsigned::divrem_selected_into(
    LimbView a, LimbView b, MutableLimbView quotient,
    MutableLimbView remainder, MutableLimbView scratch) {
    static_assert(WantQuotient || WantRemainder);
    // Private callers provide a nonzero canonical divisor, exact output
    // capacities and scratch from divrem_scratch_limbs(). The public span
    // adapter validates all of these before entering any specialization.
    const std::size_t quotient_limbs =
        a.size() < b.size() ? 0u : a.size() - b.size() + 1u;

    if constexpr (WantQuotient) {
        std::fill(quotient.begin(), quotient.end(), Limb{0});
    }
    if constexpr (WantRemainder) {
        std::fill(remainder.begin(), remainder.end(), Limb{0});
    }
    if (a.size() < b.size()) {
        if constexpr (WantRemainder) {
            std::copy(a.begin(), a.end(), remainder.begin());
        }
        return;
    }

    // B57: detect an exact power of B=2^64 times a power of two.
    // For b=B^k*2^s, q=a>>(64*k+s), r=a mod b. This bypasses
    // all quotient estimates and product-subtractions, for every
    // output mode, including remainder-only. No temporary storage.
    const bool power_of_two = std::has_single_bit(b.back()) &&
                              (b.size() == 1u ||
                               (b.front() == 0u &&
                                std::all_of(b.begin() + 1u, b.end() - 1u,
                                            [](Limb word) { return word == 0u; })));
    if (power_of_two) {
        const std::size_t skip = b.size() - 1u;
        const unsigned bits = static_cast<unsigned>(std::countr_zero(b.back()));
        if constexpr (WantQuotient) {
            for (std::size_t i = 0u; i < quotient_limbs; ++i) {
                const std::size_t index = i + skip;
                const Limb upper = index + 1u < a.size() ? a[index + 1u] : Limb{0};
                quotient[i] = bits == 0u ? a[index] : (a[index] >> bits) | (upper << (64u - bits));
            }
        }
        if constexpr (WantRemainder) {
            std::copy_n(a.begin(), skip, remainder.begin());
            remainder[skip] = a[skip] & (b.back() - 1u);
        }
        return;
    }

    if (b.size() == 1u) {
        if constexpr (WantQuotient) {
            const Limb low = divrem_limb_into(a, b[0], quotient);
            if constexpr (WantRemainder) {
                remainder[0u] = low;
            }
        } else {
            // B61: exact normalized pi1 speeds up 8+ limb rem-only
            // division on GCC x86-64, without quotient allocation.
            // Preserve short DIVQ, power-of-two, ARM64 and Clang paths.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER) &&                 \
    defined(__SIZEOF_INT128__)
            if (a.size() >= 8u) {
                remainder[0u] = remainder_preinverted_x86_64(a, b[0u]);
            } else
#endif
            {
                Limb low = 0u;
                for (std::size_t i = a.size(); i != 0u; --i) {
                    low = divide_wide(low, a[i - 1u], b[0u]).second;
                }
                remainder[0u] = low;
            }
        }
        return;
    }

    // B45: remove an exact B^k factor (B=2^64) from the divisor.
    // a = a_hi*B^k+a_lo and b = b_hi*B^k, 0 <= a_lo < B^k:
    // q = a_hi/b_hi and r = (a_hi%b_hi)*B^k+a_lo.
    // Reuse the already checked and zero-initialized output/scratch;
    // the high-span division needs strictly less scratch storage.
    if (b.front() == 0u) {
        std::size_t zero_limbs = 1u;
        while (zero_limbs + 1u < b.size() && b[zero_limbs] == 0u) {
            ++zero_limbs;
        }
        divrem_selected_into<WantQuotient, WantRemainder>(
            a.subspan(zero_limbs), b.subspan(zero_limbs), quotient,
            WantRemainder ? remainder.subspan(zero_limbs)
                          : MutableLimbView{},
            scratch);
        if constexpr (WantRemainder) {
            std::copy_n(a.begin(), zero_limbs, remainder.begin());
        }
        return;
    }

    const std::size_t n = a.size();
    const std::size_t m = b.size();

    // B36: for equal-length canonical operands the high limb can
    // establish an exact quotient of zero or one without normalization.
    // If ah<bh, then a<b. If bh<ah<2*bh, then b<=a<2*b.
    // Test ah-bh<bh without doubling bh (which could overflow).
    // Equal high limbs retain B28's exact borrow/compare path.
    // All output and scratch requirements were checked above.
    if (n == m) {
        const Limb ah = a.back(), bh = b.back();
        if (ah < bh) {
            // Quotient is already zero-initialized.
            if constexpr (WantRemainder) {
                std::copy(a.begin(), a.end(), remainder.begin());
            }
            return;
        }
        if (ah == bh || ah - bh < bh) {
            if constexpr (WantRemainder) {
                Limb borrow = 0u;
                for (std::size_t i = 0u; i < m; ++i) {
                    const Limb difference = a[i] - b[i];
                    remainder[i] = difference - borrow;
                    borrow = static_cast<Limb>((a[i] < b[i]) ||
                                               (difference < borrow));
                }
                if (borrow != 0u) {
                    // Possible only if the high limbs are equal.
                    std::copy(a.begin(), a.end(), remainder.begin());
                }
                if constexpr (WantQuotient) {
                    quotient[0u] = static_cast<Limb>(borrow == 0u);
                }
            } else if constexpr (WantQuotient) {
                if (ah > bh) {
                    // Strict high-limb dominance proves quotient 1.
                    quotient[0u] = 1u;
                } else {
                    // B28: equal high limbs require a lower-limb scan.
                    for (std::size_t i = m; i != 0u; --i) {
                        if (a[i - 1u] != b[i - 1u]) {
                            quotient[0u] = static_cast<Limb>(a[i - 1u] > b[i - 1u]);
                            return;
                        }
                    }
                    quotient[0u] = 1u;
                }
            }
            return;
        }
    }

    auto u = scratch.first(n + 1u);
    auto v = scratch.subspan(n + 1u, m);

    // All three compile-time output modes share the same normalized
    // quotient estimation, in-place subtraction and correction.
    const unsigned shift = static_cast<unsigned>(std::countl_zero(b.back()));
    Limb carry = 0u;
    for (std::size_t i = 0u; i < n; ++i) {
        const auto digit = a[i];
        u[i] = (digit << shift) | carry;
        carry = shift == 0u ? 0u : digit >> (64u - shift);
    }
    u[n] = carry;
    carry = 0u;
    for (std::size_t i = 0u; i < m; ++i) {
        const auto digit = b[i];
        v[i] = (digit << shift) | carry;
        carry = shift == 0u ? 0u : digit >> (64u - shift);
    }

    // B29: only sufficiently large, sparse normalized divisors
    // justify testing individual zero limbs. The selection is made
    // once per division, and the dense digit loop has no extra check.
    const std::size_t quotient_digits = n - m + 1u;
    const bool use_sparse = m >= 8u && quotient_digits >= 8u &&
                            static_cast<std::size_t>(
                                std::count(v.begin(), v.end(), Limb{0})) >= m / 2u + m % 2u;

    const auto divide_digits = [&]<bool SparseZero>() {
        for (std::size_t counter = quotient_digits; counter != 0u; --counter) {
            const std::size_t j = counter - 1u;
            const Limb high = u[j + m];
            const Limb low = u[j + m - 1u];
            Limb digit = high >= v[m - 1u] ? std::numeric_limits<Limb>::max() : divide_wide(high, low, v[m - 1u]).first;
            const auto window = u.subspan(j, m + 1u);
            // B55: a single selector outside the hot inner limb loop.
            // >=8-limb x86 divisors use an exact native MULQ/ADCQ
            // multiply/subtract recurrence; all other targets and
            // smaller denominators keep the original wide C++ code.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && (defined(__GNUC__) || defined(__clang__)) && \
    !defined(_MSC_VER)
            bool overestimated = m >= 8u ? subtract_digit_product_x86_64<SparseZero>(
                                               window, v, digit)
                                         : subtract_digit_product<SparseZero>(window, v, digit);
#else
            bool overestimated =
                subtract_digit_product<SparseZero>(window, v, digit);
#endif
            while (overestimated) {
                --digit;
                add_back_divisor(window, v);
                overestimated = window.back() != 0u;
            }
            if constexpr (WantQuotient) {
                quotient[j] = digit;
            }
        }
    };
    if (use_sparse) {
        divide_digits.template operator()<true>();
    } else {
        divide_digits.template operator()<false>();
    }

    if constexpr (WantRemainder) {
        // The final partial dividend already holds the remainder.
        for (std::size_t i = 0u; i < m; ++i) {
            const Limb high = i + 1u < m ? u[i + 1u] : Limb{0};
            remainder[i] = shift == 0u ? u[i] : (u[i] >> shift) | (high << (64u - shift));
        }
    }
}

void BigUnsigned::divrem_into(
    LimbView a, LimbView b, MutableLimbView quotient,
    MutableLimbView remainder, MutableLimbView scratch) {
    // Keep the historical public output sizes and fail-before-mutation
    // checks, even though specialized internal outputs can be smaller.
    if (b.empty()) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    if (quotient.size() < a.size() ||
        remainder.size() < std::min(a.size(), b.size())) {
        throw std::length_error("BigUnsigned division output too small");
    }
    const auto required = divrem_scratch_limbs(a.size(), b.size());
    if (scratch.size() < required) {
        throw std::length_error("BigUnsigned division scratch too small");
    }
    divrem_selected_into<true, true>(a, b, quotient, remainder, scratch);
}

std::pair<BigUnsigned, BigUnsigned> divrem(
    const BigUnsigned& a, const BigUnsigned& b) {
    if (b.is_zero()) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    BigUnsigned quotient;
    BigUnsigned remainder;
    quotient.resize_for_result(a.size());
    const auto rem_size = std::min(a.size(), b.size());
    remainder.resize_for_result(rem_size);
    BigUnsigned::Scratch workspace;
    const auto scratch = workspace.acquire(
        BigUnsigned::divrem_scratch_limbs(a.size(), b.size()));
    BigUnsigned::divrem_into(
        a.limbs(), b.limbs(),
        BigUnsigned::MutableLimbView(quotient.mutable_data(), a.size()),
        BigUnsigned::MutableLimbView(remainder.mutable_data(), rem_size),
        scratch);
    quotient.normalize();
    remainder.normalize();
    return {std::move(quotient), std::move(remainder)};
}

template<bool WantQuotient>
BigUnsigned BigUnsigned::divide_short(const BigUnsigned& a, const BigUnsigned& b) {
    // Fixed result scratch is uninitialized; the selected kernel writes
    // every output and used scratch element before reading it. Scalar
    // exits never touch these arrays.
    std::array<Limb, inline_capacity> digits;
    std::array<Limb, 2u * inline_capacity + 1u> workspace;
    if (a._size < b._size) {
        if constexpr (WantQuotient) {
            return BigUnsigned{};
        } else {
            return a;
        }
    }
    // The caller has checked the divisor, so both operands here
    // are nonempty and inline. Scalar division needs no scratch.
    if (a._size == 1u) {
        const Limb left = a._inline_limbs[0u], right = b._inline_limbs[0u];
        if constexpr (WantQuotient) {
            return BigUnsigned(left < right ? Limb{0} : left / right);
        } else {
            return BigUnsigned(left < right ? left : left % right);
        }
    }
    if (a._size == b._size) {
        const Limb high = a._inline_limbs[a._size - 1u];
        const Limb divisor_high = b._inline_limbs[b._size - 1u];
        // The same exact q=0/1 criterion as B36, before preparing
        // a normalized dividend, divisor or general owning result.
        if (high < divisor_high) {
            if constexpr (WantQuotient)
                return BigUnsigned{};
            else
                return a;
        }
        if (high == divisor_high || high - divisor_high < divisor_high) {
            const int order = compare(a, b);
            if constexpr (WantQuotient) {
                return BigUnsigned(static_cast<Limb>(order >= 0));
            } else {
                return order < 0 ? a : sub(a, b);
            }
        }
    }

    // For n,m<=inline_capacity, n+m+1<=9. Retain the exact
    // selected single-limb/Knuth/power-of-two arithmetic while
    // avoiding the larger generic Scratch and owning intermediates.
    const std::size_t count = WantQuotient
                                ? a._size - b._size + 1u
                                : b._size;
    const auto output = MutableLimbView(digits.data(), count);
    const auto scratch = MutableLimbView(workspace.data(),
                                         divrem_scratch_limbs(a._size, b._size));
    divrem_selected_into<WantQuotient, !WantQuotient>(
        a.limbs(), b.limbs(), WantQuotient ? output : MutableLimbView{},
        WantQuotient ? MutableLimbView{} : output, scratch);
    return BigUnsigned(LimbView(digits.data(), count));
}

void BigUnsigned::divexact_limb_into(LimbView a, Limb divisor, MutableLimbView quotient) {
    if (divisor == 0u) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    if (quotient.size() < a.size()) {
        throw std::length_error("BigUnsigned exact quotient output too small");
    }
    if (a.empty()) {
        std::fill(quotient.begin(), quotient.end(), Limb{0});
        return;
    }
    const unsigned shift = static_cast<unsigned>(std::countr_zero(divisor));
    if (a.size() == 1u || std::has_single_bit(divisor)) {
        if (divrem_limb_into(a, divisor, quotient) != 0u) {
            throw std::domain_error("BigUnsigned nonexact division");
        }
        return;
    }
    if (shift != 0u && (a.front() & ((Limb{1} << shift) - 1u)) != 0u) {
        throw std::domain_error("BigUnsigned nonexact division");
    }
    const Limb odd = divisor >> shift;
    // The seed is an inverse modulo 32 for every odd residue. Each
    // Newton step squares its error, giving 10,20,40,80 correct bits
    // \cite BrentZimmermann2010.
    Limb inverse = (3u * odd) ^ Limb { 2 };
    for (unsigned i = 0u; i < 4u; ++i) {
        inverse *= Limb{2} - odd * inverse;
    }
    Limb carry = 0u;
    for (std::size_t i = 0u; i < a.size(); ++i) {
        const Limb upper = i + 1u < a.size() ? a[i + 1u] : Limb{0};
        const Limb word = shift == 0u ? a[i] : (a[i] >> shift) | (upper << (64u - shift));
        const Limb digit = (word - carry) * inverse;
        Limb high;
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && !defined(__clang__)
        (void)_umul128(digit, odd, &high);
#elif defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
        __extension__ using Wide = unsigned __int128;
        high = static_cast<Limb>((static_cast<Wide>(digit) * odd) >> 64u);
#else
        high = multiply_digit_portable(digit, odd).second;
#endif
        const Limb borrow = static_cast<Limb>(word < carry);
        carry = high + borrow;
        quotient[i] = digit;
    }
    if (carry != 0u) {
        throw std::domain_error("BigUnsigned nonexact division");
    }
    const auto tail = quotient.subspan(a.size());
    std::fill(tail.begin(), tail.end(), Limb{0});
}

BigUnsigned quot_exact(const BigUnsigned& a, const BigUnsigned& b) {
    if (b.size() != 1u) {
        return quot(a, b);
    }
    const auto divisor = b.limb(0u);
    if (divisor == 1u) {
        return a;
    }
    if (a.size() <= 1u) {
        return quot(a, b);
    }
    if (std::has_single_bit(divisor)) {
        return shift_right(a, static_cast<unsigned>(std::countr_zero(divisor)));
    }
    BigUnsigned result;
    result.resize_for_result(a.size());
    BigUnsigned::divexact_limb_into(a.limbs(), divisor,
                                    BigUnsigned::MutableLimbView(result.mutable_data(), a.size()));
    result.normalize();
    return result;
}

BigUnsigned quot(const BigUnsigned& a, const BigUnsigned& b) {
    if (b.is_zero()) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    if (a.size() <= BigUnsigned::inline_capacity) {
        return BigUnsigned::divide_short<true>(a, b);
    }
    const auto count = a.size() < b.size() ? 0u : a.size() - b.size() + 1u;
    BigUnsigned quotient;
    quotient.resize_for_result(count);
    BigUnsigned::Scratch workspace;
    const auto scratch = workspace.acquire(
        BigUnsigned::divrem_scratch_limbs(a.size(), b.size()));
    BigUnsigned::divrem_selected_into<true, false>(
        a.limbs(), b.limbs(),
        BigUnsigned::MutableLimbView(quotient.mutable_data(), count),
        {}, scratch);
    quotient.normalize();
    return quotient;
}

BigUnsigned rem(const BigUnsigned& a, const BigUnsigned& b) {
    if (b.is_zero()) {
        throw std::domain_error("BigUnsigned division by zero");
    }
    if (a.size() <= BigUnsigned::inline_capacity) {
        return BigUnsigned::divide_short<false>(a, b);
    }
    const auto count = std::min(a.size(), b.size());
    BigUnsigned remainder;
    remainder.resize_for_result(count);
    BigUnsigned::Scratch workspace;
    const auto scratch = workspace.acquire(
        BigUnsigned::divrem_scratch_limbs(a.size(), b.size()));
    BigUnsigned::divrem_selected_into<false, true>(
        a.limbs(), b.limbs(), {},
        BigUnsigned::MutableLimbView(remainder.mutable_data(), count),
        scratch);
    remainder.normalize();
    return remainder;
}

// R27: a bounded scalar Euclidean tail does not need to divide its
// leading word if that word is smaller than the divisor. For a one-limb
// dividend this is simply the native remainder. A power-of-two divisor
// needs only the low-limb mask for every dividend width. This helper
// does not allocate or mutate its borrowed input.
namespace {
BigUnsigned::Limb gcd_short_scalar_tail(
    BigUnsigned::LimbView a, BigUnsigned::Limb current) noexcept {
    using Limb = BigUnsigned::Limb;
    if (current == 1u) {
        return Limb{1};
    }
    Limb remaining;
    if (std::has_single_bit(current)) {
        remaining = a.front() & (current - 1u);
    } else if (a.size() == 1u) {
        remaining = a.front() % current;
    } else {
        remaining = a.back();
        if (remaining >= current) {
            remaining %= current;
        }
        for (std::size_t i = a.size() - 1u; i != 0u; --i) {
            remaining = divide_wide(remaining, a[i - 1u], current).second;
        }
    }
    while (remaining != 0u) {
        const Limb next = current % remaining;
        current = remaining;
        remaining = next;
    }
    return current;
}
} // namespace

BigUnsigned BigUnsigned::gcd_bounded(LimbView a, LimbView b) {
    // Canonical views satisfy a>=b>0 and have at most capacity limbs.
    // Three rotating outputs leave the two live inputs disjoint from
    // the next result; the division scratch is independent of all four.
    constexpr std::size_t capacity = 128u;
    std::array<std::array<Limb, capacity>, 3u> remainders;
    std::array<Limb, 2u * capacity + 1u> workspace;
    const auto subtract_views = [](LimbView x, LimbView y, MutableLimbView output) {
        std::size_t count = x.size();
        // Both call sites have already established equal input lengths.
        while (count != 0u && x[count - 1u] == y[count - 1u]) {
            --count;
        }
        (void)sub_into(x.first(count), y.first(std::min(count, y.size())),
                       output.first(count));
        while (count != 0u && output[count - 1u] == 0u) {
            --count;
        }
        return output.first(count);
    };
    std::size_t next = 0u;
    while (!b.empty()) {
        if (b.size() == 1u) {
            // Short GCDs avoid the needless leading 128/64 division;
            // large tails keep B61's measured preinverted dispatch.
            if (a.size() <= 8u) {
                return BigUnsigned(gcd_short_scalar_tail(a, b[0u]));
            }
            Limb current = b[0u];
            if (current == 1u) {
                return BigUnsigned(Limb{1});
            }
            Limb remaining;
            divrem_selected_into<false, true>(a, b, {},
                                              MutableLimbView(&remaining, 1u), {});
            while (remaining != 0u) {
                const Limb value = current % remaining;
                current = remaining;
                remaining = value;
            }
            return BigUnsigned(current);
        }
        auto output = MutableLimbView(remainders[next].data(), b.size());
        if (a.size() == b.size() && a.back() - b.back() <= b.back()) {
            // Preserve R11's exact quotient-one/two shortcut. Matching
            // leading limbs cancel before subtracting any lower words.
            output = subtract_views(a, b, output);
            bool at_least_b = output.size() == b.size();
            if (at_least_b) {
                for (std::size_t i = b.size(); i != 0u; --i) {
                    if (output[i - 1u] != b[i - 1u]) {
                        at_least_b = output[i - 1u] > b[i - 1u];
                        break;
                    }
                }
            }
            if (at_least_b) {
                const auto difference = subtract_views(output, b,
                                                       MutableLimbView(workspace.data(), output.size()));
                std::copy(difference.begin(), difference.end(), output.begin());
                output = output.first(difference.size());
            }
        } else {
            divrem_selected_into<false, true>(a, b, {}, output,
                                              MutableLimbView(workspace.data(), divrem_scratch_limbs(a.size(), b.size())));
            std::size_t count = output.size();
            while (count != 0u && output[count - 1u] == 0u) {
                --count;
            }
            output = output.first(count);
        }
        a = b;
        b = output;
        next = (next + 1u) % remainders.size();
    }
    return BigUnsigned(a);
}

/** @brief Compute the greatest common divisor by Euclidean reduction.
 *  @details The Euclidean algorithm is classical \cite Knuth1997. Prefix
 *  cancellation, quotient-one/two subtraction and scalar-tail paths are
 *  Ariadne-specific optimizations preserving the Euclidean remainders.
 */
BigUnsigned gcd(const BigUnsigned& lhs, const BigUnsigned& rhs) {
    using Limb = BigUnsigned::Limb;
    // R10: borrow the original magnitudes for the first reduction.
    // Do not copy full-width numerator and denominator merely to
    // discover a small remainder (or an exact divisor).
    if (lhs.is_zero()) {
        return rhs;
    }
    if (rhs.is_zero()) {
        return lhs;
    }
    const BigUnsigned* larger = &lhs;
    const BigUnsigned* smaller = &rhs;
    if (compare(*larger, *smaller) < 0) {
        std::swap(larger, smaller);
    }

    // R27: if the entire high-word prefix is identical, the difference
    // fits in one limb and gcd(a,b)=gcd(a,a-b). Test only short inputs:
    // unrelated magnitudes fail the first high-limb comparison cheaply.
    // Equal inputs must return their whole value, not a scalar zero.
    if (larger->size() == smaller->size() &&
        larger->size() >= 2u && larger->size() <= 8u) {
        const auto a = larger->limbs();
        const auto b = smaller->limbs();
        std::size_t i = a.size() - 1u;
        while (i != 0u && a[i] == b[i]) {
            --i;
        }
        if (i == 0u) {
            if (a[0u] == b[0u]) {
                return *larger;
            }
            // Ordering has already proved a[0]>b[0].
            return BigUnsigned(gcd_short_scalar_tail(a, a[0u] - b[0u]));
        }
    }

    if (larger->size() <= 128u && smaller->size() > 1u) {
        return BigUnsigned::gcd_bounded(larger->limbs(), smaller->limbs());
    }

    // R8: complete a one-limb divisor with native scalar Euclid.
    const auto scalar_tail = [](const BigUnsigned& dividend,
                                const BigUnsigned& divisor) -> BigUnsigned {
        Limb current = divisor.limb(0u);
        if (dividend.size() <= 8u) {
            return BigUnsigned(gcd_short_scalar_tail(dividend.limbs(), current));
        }
        if (current == 1u) {
            return BigUnsigned(Limb{1});
        }
        Limb remaining = rem(dividend, divisor).limb(0u);
        while (remaining != 0u) {
            const Limb next = current % remaining;
            current = remaining;
            remaining = next;
        }
        return BigUnsigned(current);
    };

    // R11: for equally wide ordered inputs, if the top limb of a
    // is at most twice that of b, then a<3*b. Euclid's quotient is
    // exactly one or two, so the remainder needs only subtraction.
    // Using high_a-high_b<=high_b avoids overflow of 2*high_b.
    const auto reduce = [](const BigUnsigned& a,
                           const BigUnsigned& b) -> BigUnsigned {
        if (a.size() == b.size()) {
            const Limb high_a = a.limb(a.size() - 1u);
            const Limb high_b = b.limb(b.size() - 1u);
            // The caller maintains a>=b, hence high_a>=high_b.
            if (high_a - high_b <= high_b) {
                BigUnsigned difference = sub(a, b);
                // If high_a<2*high_b, a<2*b: the quotient is one.
                // At equality it can be either one or two.
                if (high_a - high_b == high_b &&
                    compare(difference, b) >= 0) {
                    return sub(difference, b);
                }
                return difference;
            }
        }
        return rem(a, b);
    };

    if (smaller->size() == 1u) {
        return scalar_tail(*larger, *smaller);
    }
    BigUnsigned first = reduce(*larger, *smaller);
    if (first.is_zero()) {
        return *smaller;
    }
    if (first.size() == 1u) {
        return scalar_tail(*smaller, first);
    }

    // Only the multi-limb continuation needs one owned copy; thereafter
    // reuse moved remainders as in the original Euclidean loop.
    BigUnsigned a = *smaller;
    BigUnsigned b = std::move(first);
    while (!b.is_zero()) {
        if (b.size() == 1u) {
            return scalar_tail(a, b);
        }
        BigUnsigned remainder = reduce(a, b);
        a = std::move(b);
        b = std::move(remainder);
    }
    return a;
}

BigUnsigned from_decimal(std::string_view input) {
    if (input.empty()) {
        throw std::invalid_argument("BigUnsigned empty decimal input");
    }
    for (const char digit: input) {
        if (digit < '0' || digit > '9') {
            throw std::invalid_argument("BigUnsigned invalid decimal digit");
        }
    }

    // Share the exact block recurrences between inline and heap storage.
    // Only the append operation differs; neither path copies a completed
    // temporary vector into a second owning magnitude.
    const auto parse = [input](auto& digits, auto append) {
    // B47/B50: use native wide multiplication for medium/long
    // decimal inputs; B47 lowered the threshold to 32 digits.
    // B50 packs 19 digits per 64-bit chunk (10^19 < 2^64), one
    // extra digit per full limb scan versus radix 10^18. Keep the
    // original B19 radix-10^9 portable path for smaller inputs
    // and toolchains without unsigned 128-bit arithmetic.
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
        if (input.size() >= 32u) {
            __extension__ using Wide = unsigned __int128;
            constexpr std::size_t group = 19u;
            constexpr BigUnsigned::Limb full_radix = 10000000000000000000ULL;
            // Consume a possibly short first group, then multiply by
            // the compile-time constant 10^19 on all full groups.
            // Every multiply+carry remains strictly below 2^128.
            const std::size_t first = input.size() % group == 0u ? group : input.size() % group;
            std::size_t pos = 0u;
            while (pos < input.size()) {
                const std::size_t count = pos == 0u ? first : group;
                BigUnsigned::Limb radix = full_radix;
                if (count != group) {
                    radix = 1u;
                    for (std::size_t i = 0u; i < count; ++i)
                        radix *= 10u;
                }
                BigUnsigned::Limb chunk = 0u;
                for (std::size_t i = 0u; i < count; ++i) {
                    chunk = chunk * 10u +
                            static_cast<BigUnsigned::Limb>(input[pos + i] - '0');
                }
                BigUnsigned::Limb carry = chunk;
                for (auto& digit: digits) {
                    const Wide product = static_cast<Wide>(digit) * radix + carry;
                    digit = static_cast<BigUnsigned::Limb>(product);
                    carry = static_cast<BigUnsigned::Limb>(product >> 64u);
                }
                if (carry != 0u) {
                    append(carry);
                }
                pos += count;
            }
            return;
        }
#endif

        // Multiply in base-10^9 blocks using 32-bit half-products, never
        // assuming compiler support for a 128-bit integer.
        constexpr std::size_t group = 9u;
        constexpr BigUnsigned::Limb low_mask = 0xffffffffULL;
        std::size_t pos = 0u;
        while (pos < input.size()) {
            const std::size_t count = std::min(group, input.size() - pos);
            BigUnsigned::Limb radix = 1u;
            BigUnsigned::Limb chunk = 0u;
            for (std::size_t i = 0u; i < count; ++i) {
                radix *= 10u;
                chunk = chunk * 10u +
                        static_cast<BigUnsigned::Limb>(input[pos + i] - '0');
            }
            BigUnsigned::Limb carry = chunk;
            for (auto& digit: digits) {
                const BigUnsigned::Limb low = (digit & low_mask) * radix + carry;
                const BigUnsigned::Limb high =
                    (digit >> 32u) * radix + (low >> 32u);
                digit = (high << 32u) | (low & low_mask);
                carry = high >> 32u;
            }
            if (carry != 0u) {
                append(carry);
            }
            pos += count;
        }
    };

    BigUnsigned result;
    // 10^77 < 2^256: every input of at most 77 decimal digits
    // fits in our four inline limbs, including leading zeroes.
    if (input.size() <= 77u) {
        const auto storage = BigUnsigned::MutableLimbView(result._inline_limbs);
        auto digits = storage.first(0u);
        parse(digits, [&](BigUnsigned::Limb carry) {
            const std::size_t count = digits.size();
            storage[count] = carry;
            digits = storage.first(count + 1u);
        });
        result._size = digits.size();
    } else {
        auto& digits = result._heap;
        // ceil(digits/19) is safe since 10^19 < 2^64. Reserve
        // without zero-initializing unused capacity on long inputs.
        digits.reserve(input.size() / 19u +
                       static_cast<std::size_t>(input.size() % 19u != 0u));
        parse(digits, [&](BigUnsigned::Limb carry) {
            digits.push_back(carry);
        });
        result._size = digits.size();
        if (result._size <= BigUnsigned::inline_capacity) {
            std::copy(digits.begin(), digits.end(), result._inline_limbs.begin());
            // A long zero prefix must not leave a tiny value owning
            // heap capacity proportional to the original input text.
            result._heap = std::vector<BigUnsigned::Limb>{};
        }
    }
    return result;
}

namespace {

// B51: B46's exact reciprocal removed the runtime/inline 128/64
// division that made earlier B25/B30 radix-10^18 x86-64 attempts
// slower than the base-10^9 implementation. Permit the new
// multiply-only 18-digit formatter on both AArch64 and x86-64
// GCC/Clang with 128-bit integer support. The B19 base-10^9 path
// remains selected for <=8 limbs and unsupported toolchains,
// including MSVC. No CPU extension (BMI2/ADX) is required.
#if (defined(ARIADNE_BIG_UNSIGNED_ARM64) || defined(ARIADNE_BIG_UNSIGNED_X86_64)) && \
    defined(__SIZEOF_INT128__) &&                                                    \
    (defined(__GNUC__) || defined(__clang__))
std::string to_decimal_blocks_wide(const BigUnsigned& value) {
    __extension__ using Wide = unsigned __int128;
    using Limb = BigUnsigned::Limb;
    constexpr Limb radix = 1000000000000000000ULL;
    constexpr std::size_t block_width = 18u;

    // B46: replace the compiler's 128/64 runtime division (__udivti3
    // on ARM64 Clang) with an exact constant-divisor reciprocal.
    // R=floor(2^128/radix) (2^128 is not divisible by radix).
    // For N=high*2^64+low and high<radix, floor(N*R/2^128) differs
    // from floor(N/radix) by at most one, always on the low side:
    // 0 <= N/radix-N*R/2^128 < radix/2^64 < 1.
    // The provisional remainder is <2*radix<2^64, so its low
    // 64-bit subtraction is the exact nonnegative remainder.
    constexpr Wide reciprocal = (~Wide{0}) / static_cast<Wide>(radix);
    constexpr Limb reciprocal_high = static_cast<Limb>(reciprocal >> 64u);
    constexpr Limb reciprocal_low = static_cast<Limb>(reciprocal);
    static_assert(reciprocal_high == 18u);
    static_assert(radix <= std::numeric_limits<Limb>::max() / 2u);

    const auto limbs = value.limbs();
    std::vector<BigUnsigned::Limb> work(limbs.begin(), limbs.end());
    std::vector<BigUnsigned::Limb> blocks;
    // Decimal recursion admits at most 32 limbs per leaf. Two blocks
    // per limb therefore reserve at most 64 elements, without overflow.
    blocks.reserve(limbs.size() * 2u);
    while (!work.empty()) {
        BigUnsigned::Limb remainder = 0u;
        for (std::size_t i = work.size(); i != 0u; --i) {
            // High 128 bits of (remainder*2^64+digit)*R.
            // Compute its quotient with only 64x64->128 products.
            // The cross-term fits in Wide because remainder<radix.
            const Limb digit = work[i - 1u];
            const Wide cross =
                static_cast<Wide>(remainder) * reciprocal_low +
                static_cast<Wide>(digit) * reciprocal_high +
                ((static_cast<Wide>(digit) * reciprocal_low) >> 64u);
            Limb quotient = remainder * reciprocal_high +
                            static_cast<Limb>(cross >> 64u);
            Limb residual = digit - quotient * radix;
            if (residual >= radix) {
                ++quotient;
                residual -= radix;
            }
            work[i - 1u] = quotient;
            remainder = residual;
        }
        blocks.push_back(remainder);
        while (!work.empty() && work.back() == 0u) {
            work.pop_back();
        }
    }

    // B42: one exactly sized output and no per-block temporary strings.
    static constexpr auto digit_pairs = [] {
        std::array<char, 200> table{};
        for (unsigned p = 0u; p < 100u; ++p) {
            table[2u * p] = static_cast<char>('0' + p / 10u);
            table[2u * p + 1u] = static_cast<char>('0' + p % 10u);
        }
        return table;
    }();
    std::array<char, 20> head{};
    // Each block is <10^18, so its at most 18 digits fit in head[20].
    const auto end = std::to_chars(
                         head.data(), head.data() + head.size(), blocks.back())
                         .ptr;
    const std::size_t top_width = static_cast<std::size_t>(end - head.data());
    std::string result;
    // A <=2048-bit leaf has at most 617 decimal digits; resize owns
    // the container's allocation/max_size checks.
    result.resize(top_width + (blocks.size() - 1u) * block_width);
    std::copy_n(head.data(), top_width, result.data());
    char* output = result.data() + result.size();
    for (std::size_t i = 0u; i + 1u < blocks.size(); ++i) {
        BigUnsigned::Limb block = blocks[i];
        for (unsigned p = 0u; p < block_width / 2u; ++p) {
            const unsigned pair = static_cast<unsigned>(block % 100u);
            block /= 100u;
            output -= 2u;
            output[0u] = digit_pairs[2u * pair];
            output[1u] = digit_pairs[2u * pair + 1u];
        }
    }
    return result;
}
#endif

// B19's quick base-10^9 division remains the small-value and
// portable fallback leaf algorithm.
std::string to_decimal_blocks(const BigUnsigned& value) {
    if (value.is_zero()) {
        return "0";
    }
#if (defined(ARIADNE_BIG_UNSIGNED_ARM64) || defined(ARIADNE_BIG_UNSIGNED_X86_64)) && \
    defined(__SIZEOF_INT128__) &&                                                    \
    (defined(__GNUC__) || defined(__clang__))
    // B51: reuse B46's exact reciprocal formatter on both targets
    // for >=9 limbs. Keep 8-limb and smaller inputs on radix-10^9
    // so the small-value path and its allocation profile stay fixed.
    if (value.size() > 8u) {
        return to_decimal_blocks_wide(value);
    }
#endif

    constexpr BigUnsigned::Limb radix = 1000000000u;
    constexpr std::size_t block_width = 9u;
    const auto limbs = value.limbs();
    // Eight limbs cover the entire selected radix-10^9 leaf on
    // native GCC/Clang builds. Keep its division scratch and blocks
    // on the stack; larger portable leaves retain owned heap storage.
    // Each limb contributes fewer than three nine-digit blocks.
    std::array<BigUnsigned::Limb, 8> inline_work{};
    std::array<unsigned, 24> inline_blocks{};
    std::span<BigUnsigned::Limb> work;
    std::span<unsigned> blocks;
#if (defined(ARIADNE_BIG_UNSIGNED_ARM64) || defined(ARIADNE_BIG_UNSIGNED_X86_64)) && \
    defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    work = {inline_work.data(), limbs.size()};
    std::copy(limbs.begin(), limbs.end(), work.begin());
    blocks = inline_blocks;
#else
    std::vector<BigUnsigned::Limb> heap_work;
    std::vector<unsigned> heap_blocks;
    if (limbs.size() <= inline_work.size()) {
        work = {inline_work.data(), limbs.size()};
        std::copy(limbs.begin(), limbs.end(), work.begin());
        blocks = inline_blocks;
    } else {
        heap_work.assign(limbs.begin(), limbs.end());
        // At most 32 leaf limbs require at most 96 blocks.
        heap_blocks.resize(limbs.size() * 3u);
        work = heap_work;
        blocks = heap_blocks;
    }
#endif
    std::size_t work_size = work.size();
    std::size_t block_count = 0u;
    while (work_size != 0u) {
        // radix < 2^32. Two 64/32 divisions avoid a general 128/64
        // division, and the per-limb output update is in-place.
        std::uint64_t remainder = 0u;
        for (std::size_t i = work_size; i != 0u; --i) {
            const BigUnsigned::Limb digit = work[i - 1u];
            const std::uint64_t upper = (remainder << 32u) | (digit >> 32u);
            const std::uint64_t quotient_high = upper / radix;
            remainder = upper % radix;
            const std::uint64_t lower = (remainder << 32u) |
                                        (digit & BigUnsigned::Limb{0xffffffffu});
            const std::uint64_t quotient_low = lower / radix;
            remainder = lower % radix;
            work[i - 1u] = (quotient_high << 32u) | quotient_low;
        }
        blocks[block_count++] = static_cast<unsigned>(remainder);
        while (work_size != 0u && work[work_size - 1u] == 0u) {
            --work_size;
        }
    }

    // B31: format the base-10^9 blocks into one exactly sized
    // string. Writing from the end preserves leading zeros in each
    // nine-digit block without temporary strings or repeated appends.
    static constexpr auto digit_pairs = [] {
        std::array<char, 200> table{};
        for (unsigned pair_value = 0u; pair_value < 100u; ++pair_value) {
            table[2u * pair_value] = static_cast<char>('0' + pair_value / 10u);
            table[2u * pair_value + 1u] = static_cast<char>('0' + pair_value % 10u);
        }
        return table;
    }();

    std::array<char, 10> top_buffer{};
    // Blocks are <10^9: at most nine digits fit in top_buffer[10].
    const auto top_end = std::to_chars(
                             top_buffer.data(), top_buffer.data() + top_buffer.size(),
                             blocks[block_count - 1u])
                             .ptr;
    const std::size_t top_width = static_cast<std::size_t>(
        top_end - top_buffer.data());
    std::string result;
    result.resize(top_width + (block_count - 1u) * block_width);
    std::copy_n(top_buffer.data(), top_width, result.data());

    char* output = result.data() + result.size();
    for (std::size_t i = 0u; i + 1u < block_count; ++i) {
        unsigned block = blocks[i]; // Each block is strictly below 10^9.
        for (unsigned pair_index = 0u; pair_index < 4u; ++pair_index) {
            const unsigned pair = block % 100u;
            block /= 100u;
            output -= 2u;
            output[0u] = digit_pairs[2u * pair];
            output[1u] = digit_pairs[2u * pair + 1u];
        }
        *--output = static_cast<char>('0' + block);
    }
    return result;
}

// Each power equals 10^(9*2^i); width is its exact number of
// decimal digits after the split. Computed once per conversion.
struct DecimalSplitPower {
    BigUnsigned value;
    std::size_t width;
};

// B59: the user's GMP-verified x86-64 GCC B58 experiment favored 32
// limbs at 2048 and 4096 bits. Preserve the measured 16-limb
// production baseline on all other compiler/architecture combinations.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && !defined(__clang__) && \
    !defined(_MSC_VER) && defined(__SIZEOF_INT128__)
constexpr std::size_t decimal_recursive_cutoff_limbs = 32u;
#else
constexpr std::size_t decimal_recursive_cutoff_limbs = 16u;
#endif

// B43: append into a single owning output string throughout the
// divide-and-conquer recursion. min_digits is the exact field width
// required by an ancestor's low half; only a leaf emits zero padding.
// No leading zeros are introduced for the root (min_digits==0).
template<std::size_t CutoffLimbs>
void append_decimal_recursive_with_cutoff(
    const BigUnsigned& value,
    const std::vector<DecimalSplitPower>& powers,
    std::string& output, std::size_t min_digits) {
    if (value.size() > CutoffLimbs) {
        // Preserve B22's balanced power selection and exact divrem.
        const std::size_t midpoint = value.bit_length() / 2u;
        std::size_t count = powers.size();
        // A recursive operand has >16 limbs, so its midpoint is >=512
        // bits. The initial 30-bit split power always fits: count stays >0.
        while (powers[count - 1u].value.bit_length() > midpoint) {
            --count;
        }
        {
            const auto& divisor = powers[count - 1u];
            auto [high, low] = divrem(value, divisor.value);

            // The quotient contributes the high digits. If an
            // ancestor requested a fixed-width decimal field, the
            // high part carries only the width not owned by 'low'.
            const std::size_t high_width = min_digits > divisor.width
                                             ? min_digits - divisor.width
                                             : 0u;
            append_decimal_recursive_with_cutoff<CutoffLimbs>(high, powers, output, high_width);
            // 0 <= low < 10^width, so its representation must occupy
            // exactly 'width' characters, including leading zeros.
            append_decimal_recursive_with_cutoff<CutoffLimbs>(low, powers, output, divisor.width);
            return;
        }
    }

    const std::string leaf = to_decimal_blocks(value);
    if (leaf.size() < min_digits) {
        output.append(min_digits - leaf.size(), '0');
    }
    output += leaf;
}

// One shared exact implementation for the selected production cutoff
// and the B58/B59 diagnostic controls, avoiding algorithm drift.
template<std::size_t CutoffLimbs>
std::string decimal_with_cutoff(const BigUnsigned& value) {
    // Keep the bounded leaf formatting contract explicit for all callers.
    static_assert(CutoffLimbs >= 16u && CutoffLimbs <= 32u);
    if (value.is_zero()) {
        return "0";
    }
    if (value.size() <= CutoffLimbs) {
        return to_decimal_blocks(value);
    }

    // Squaring successive powers of 10^9 costs logarithmically many
    // products. Each recursive step uses the shared exact divrem;
    // no GMP boundary conversions, global caches, or ISA assumptions.
    std::vector<DecimalSplitPower> powers;
    powers.push_back({BigUnsigned(std::uint64_t{1000000000u}), 9u});
    const std::size_t bit_length = value.bit_length();
    const std::size_t midpoint = bit_length / 2u;
    for (;;) {
        const auto& last = powers.back();
        const std::size_t bits = last.value.bit_length();
        // The square has at least 2*bits-1 bits; avoid the large
        // unnecessary final square when it cannot fit the midpoint.
        if (bits > (midpoint + 1u) / 2u) {
            break;
        }
        // width is a decimal digit count, so width<=bits. The preceding
        // bound gives 2*bits<=midpoint+1 and makes 2*width representable.
        BigUnsigned squared = square(last.value);
        if (squared.bit_length() > midpoint) {
            break;
        }
        const std::size_t width = last.width * 2u;
        powers.push_back({std::move(squared), width});
    }
    std::string result;
    // floor(bits/3)+1 safely bounds decimal digits since
    // log10(2)<1/3. Reserve once and avoid repeated intermediate
    // string allocation/copying, for both x86-64 and ARM64.
    const std::size_t digit_capacity = bit_length / 3u + 1u;
    // Some standard-library string layouts can admit every possible
    // bits/3+1 bound. Retain the runtime guard only for narrower layouts.
#if defined(__cpp_lib_constexpr_string) && __cpp_lib_constexpr_string >= 201907L
    constexpr bool bound_always_fits =
        std::numeric_limits<std::size_t>::max() / 3u + 1u <= std::string{}.max_size();
    if constexpr (bound_always_fits) {
        result.reserve(digit_capacity);
    } else if (digit_capacity <= result.max_size()) {
        result.reserve(digit_capacity);
    }
#else
    // Retain support for the project's older C++20 library baselines.
    if (digit_capacity <= result.max_size()) {
        result.reserve(digit_capacity);
    }
#endif
    append_decimal_recursive_with_cutoff<CutoffLimbs>(value, powers, result, 0u);
    return result;
}

} // namespace

std::string to_decimal(const BigUnsigned& value) {
    return decimal_with_cutoff<decimal_recursive_cutoff_limbs>(value);
}

// B59 diagnostic control: preserve the original production-16 baseline.
std::string to_decimal_cutoff16_diagnostic(const BigUnsigned& value) {
    return decimal_with_cutoff<16u>(value);
}

// B58 diagnostic control: preserve the experimentally measured 32 variant.
std::string to_decimal_cutoff32_diagnostic(const BigUnsigned& value) {
    return decimal_with_cutoff<32u>(value);
}

namespace {

// Compiler-supported wide accumulation, shared by GCC/Clang x86-64 and ARM64.
// The intermediate is bounded by (B-1)^2+2*(B-1)=B^2-1, B=2^64.
// Preserve the historical MSVC x64 native B3 fallback. On other toolchains
// without unsigned __int128, retain portable multiplication as a fallback.
// Inputs and output must be disjoint; all output limbs are overwritten.
// B53: x86-64 GNU counterpart of ARM64 B38/B40: two compile-time
// recurrences, one skipping exact-zero outer rows and one without a
// branch in dense rows. A skipped row contributes zero and its final
// carry slot has never been touched by an earlier row. No input aliasing.
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) &&                               \
    defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
bool use_sparse_fused_rows_x86_64(BigUnsigned::LimbView rows) noexcept {
    const std::size_t threshold = std::max<std::size_t>(
        2u, rows.size() / 8u);
    std::size_t zeros = 0u;
    for (const BigUnsigned::Limb digit: rows) {
        if (digit == 0u && ++zeros >= threshold) {
            return true;
        }
    }
    return false;
}

template<bool SkipZeroRows>
void multiply_limbs_fused_x86_64_impl(
    BigUnsigned::LimbView a, BigUnsigned::LimbView b,
    BigUnsigned::MutableLimbView output) noexcept {
    __extension__ using Wide = unsigned __int128;
    using Limb = BigUnsigned::Limb;
    std::fill(output.begin(), output.end(), Limb{0});
    for (std::size_t i = 0u; i < a.size() && i < output.size(); ++i) {
        const Limb ai = a[i];
        if constexpr (SkipZeroRows) {
            if (ai == 0u) {
                continue;
            }
        }
        Limb carry = 0u;
        const std::size_t terms = std::min(b.size(), output.size() - i);
        for (std::size_t j = 0u; j < terms; ++j) {
            const Wide total = static_cast<Wide>(ai) * b[j] +
                               output[i + j] + carry;
            output[i + j] = static_cast<Limb>(total);
            carry = static_cast<Limb>(total >> 64u);
        }
        if (i + terms < output.size()) {
            output[i + terms] = carry;
        }
    }
}
#endif

void multiply_limbs_fused(BigUnsigned::LimbView a,
                          BigUnsigned::LimbView b,
                          BigUnsigned::MutableLimbView output) noexcept {
#if defined(_MSC_VER) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(ARIADNE_BIG_UNSIGNED_X86_64)
    Detail::mul_low_into_x86_64(a, b, output);
#elif defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) &&                      \
    defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                   \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__GNUC__) && \
    !defined(__clang__) && !defined(_MSC_VER)
    // B40's ARM64 threshold: for small rows avoid an extra density
    // prescan, for large rows pick a branch-free dense recurrence
    // unless enough exact-zero rows justify skipping them.
    const std::size_t active = std::min(a.size(), output.size());
    if (active < 64u || b.size() < 64u ||
        use_sparse_fused_rows_x86_64(a.first(active))) {
        multiply_limbs_fused_x86_64_impl<true>(a, b, output);
    } else {
        multiply_limbs_fused_x86_64_impl<false>(a, b, output);
    }
#else
    __extension__ using Wide = unsigned __int128;
    std::fill(output.begin(), output.end(), BigUnsigned::Limb{0});
    for (std::size_t i = 0u; i < a.size() && i < output.size(); ++i) {
        BigUnsigned::Limb carry = 0u;
        const std::size_t terms = std::min(b.size(), output.size() - i);
        for (std::size_t j = 0u; j < terms; ++j) {
            const Wide total = static_cast<Wide>(a[i]) * b[j] + output[i + j] + carry;
            output[i + j] = static_cast<BigUnsigned::Limb>(total);
            carry = static_cast<BigUnsigned::Limb>(total >> 64u);
        }
        if (i + terms < output.size()) {
            output[i + terms] = carry;
        }
    }
#endif
#else
    BigUnsigned::mul_low_into_portable(a, b, output);
#endif
}

} // namespace

bool BigUnsigned::has_native_multiply() noexcept {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) || defined(ARIADNE_BIG_UNSIGNED_ARM64)
    return true;
#else
    return false;
#endif
}

bool BigUnsigned::has_arm64_multiply() noexcept {
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
    return true;
#else
    return false;
#endif
}

bool BigUnsigned::has_x86_64_carry_multiply() noexcept {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(ARIADNE_BIG_UNSIGNED_X86_64) && (defined(__GNUC__) || defined(__clang__)) && !defined(_MSC_VER)
    return true;
#else
    return false;
#endif
}

bool BigUnsigned::has_x86_64_multiply() noexcept {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
    return true;
#else
    return false;
#endif
}

bool BigUnsigned::selected_multiply_uses_fused() noexcept {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED)
    return true;
#else
    return false;
#endif
}

void BigUnsigned::mul_low_into_comba(
    LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
    Detail::mul_low_into_comba_x86_64(a, b, output);
#else
    mul_low_into_portable(a, b, output);
#endif
}

void BigUnsigned::mul_low_into_fused(
    LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64) || defined(ARIADNE_BIG_UNSIGNED_ARM64)
    multiply_limbs_fused(a, b, output);
#else
    mul_low_into_portable(a, b, output);
#endif
}

void BigUnsigned::mul_low_into_arm64_carry(
    LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
    Detail::mul_low_into_carry_arm64(a, b, output);
#else
    mul_low_into_portable(a, b, output);
#endif
}

void BigUnsigned::mul_low_into_x86_64_carry(
    LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
    Detail::mul_low_into_carry_x86_64(a, b, output);
#else
    mul_low_into_portable(a, b, output);
#endif
}

void BigUnsigned::mul_low_into_schoolbook(
    LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_X86_64)
    // Reproduce the B3 selected behavior, including its one-limb
    // portable fallback, to preserve a strict A/B control.
    if (a.size() >= 2u && b.size() >= 2u) {
        Detail::mul_low_into_x86_64(a, b, output);
        return;
    }
#endif
    mul_low_into_portable(a, b, output);
}

void BigUnsigned::mul_low_into(LimbView a, LimbView b, MutableLimbView output) {
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
    // Apple Silicon measurements and native GMP differential tests validate
    // the explicit carry-chain path; fused remains available for comparison.
    Detail::mul_low_into_carry_arm64(a, b, output);
#elif defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED)
    // B54: on the SAME x86-64 host, B53's updated fused recurrence
    // beat the B52 32x32 MULQ/ADCQ special case on dense inputs
    // (801.142 vs 858.091 ns). Re-evaluate fused for all GCC sizes,
    // including 32-limb Karatsuba leaves. The forced assembly entry
    // point remains available for independent benchmarking.
    multiply_limbs_fused(a, b, output);
#else
    mul_low_into_schoolbook(a, b, output);
#endif
}

namespace {

void check_full_product_size(
    BigUnsigned::LimbView a, BigUnsigned::LimbView b,
    BigUnsigned::MutableLimbView output) {
    if (a.empty() || b.empty()) {
        return;
    }
    // Real limb ranges occupy sizeof(Limb) bytes per element. Their
    // lengths sum to at most SIZE_MAX/4 on the supported 8-bit-byte ABIs.
    if (output.size() < a.size() + b.size()) {
        throw std::length_error("BigUnsigned mul_into output too small");
    }
}

} // namespace

void BigUnsigned::mul_into(LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into(a, b, output);
}

void BigUnsigned::mul_into_arm64_carry(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_arm64_carry(a, b, output);
}

void BigUnsigned::mul_into_x86_64_carry(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_x86_64_carry(a, b, output);
}

void BigUnsigned::mul_into_portable(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_portable(a, b, output);
}

void BigUnsigned::mul_into_comba(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_comba(a, b, output);
}

void BigUnsigned::mul_into_fused(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_fused(a, b, output);
}

BigUnsigned::Limb BigUnsigned::accumulate_product_into(
    LimbView a, LimbView b, MutableLimbView output, bool subtract) {
    if (a.empty() || b.empty()) {
        return 0u;
    }
    if (output.size() < a.size() + b.size()) {
        throw std::length_error("BigUnsigned product accumulator too small");
    }
    return subtract ? accumulate_product<true>(a, b, output)
                    : accumulate_product<false>(a, b, output);
}

void BigUnsigned::mul_into_schoolbook(
    LimbView a, LimbView b, MutableLimbView output) {
    check_full_product_size(a, b, output);
    mul_low_into_schoolbook(a, b, output);
}

BigUnsigned mul_low(const BigUnsigned& a, const BigUnsigned& b,
                    std::size_t limb_count) {
    if (a.is_zero() || b.is_zero() || limb_count == 0u) {
        return BigUnsigned{};
    }

    const std::size_t result_size = std::min(limb_count, a._size + b._size);
    BigUnsigned result;
    result.resize_for_result(result_size);
    BigUnsigned::mul_low_into(
        a.limbs(), b.limbs(),
        BigUnsigned::MutableLimbView(result.mutable_data(), result_size));
    result.normalize();
    return result;
}

BigUnsigned mul(const BigUnsigned& a, const BigUnsigned& b) {
    if (a.is_zero() || b.is_zero()) {
        return BigUnsigned{};
    }

    // R14: self-product dispatch belongs to the unsigned magnitude
    // engine, not Integer. Preserve the exact B33/B37 platform and
    // >=8-limb selection for same-object inputs; distinct equal-valued
    // objects still take ordinary multiplication. This cannot recurse:
    // on the selected platforms square() has a dedicated >=8-limb
    // kernel, and its mul(a,a) fallback applies only below that bound.
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    if (a._size >= 8u && &a == &b) {
        return square(a);
    }
#elif defined(ARIADNE_BIG_UNSIGNED_ARM64) && defined(ARIADNE_BIG_UNSIGNED_ARM64) && \
    defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    if (a._size >= 8u && &a == &b) {
        return square(a);
    }
#endif

#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    // B72: B71's independent GMP-verified same-library-TU stack
    // construction was faster for short owning products on GCC x86-64,
    // especially four-limb inputs. Use the SAME selected fused kernel,
    // with bounded stack workspace. The returned BigUnsigned is fully
    // owned and normalized; the source buffers never escape.
    // Above four limbs, retain the previous heap and Karatsuba paths.
    if (a._size <= BigUnsigned::inline_capacity &&
        b._size <= BigUnsigned::inline_capacity) {
        std::array<BigUnsigned::Limb, 2u * BigUnsigned::inline_capacity> digits{};
        const std::size_t count = a._size + b._size;
        BigUnsigned::mul_into(
            a.limbs(), b.limbs(),
            BigUnsigned::MutableLimbView(digits.data(), count));
        return BigUnsigned(BigUnsigned::LimbView(digits.data(), count));
    }
#endif

    BigUnsigned result;
    result.resize_for_result(a._size + b._size);

#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    // B54: B35's balanced, large-size Karatsuba dispatch is
    // worthwhile for dense operands; B53 made sparse schoolbook
    // dramatically cheaper. Port ARM64 B39's exact density gate
    // so sparse powers skip unnecessary recursion and scratch.
    // Avoid multiplication in the size/balance comparison.
    const std::size_t smaller = std::min(a._size, b._size);
    const std::size_t larger = std::max(a._size, b._size);
    if (smaller >= 64u && smaller >= larger - larger / 4u) {
        const auto sufficiently_dense = [](BigUnsigned::LimbView words) {
            const std::size_t permitted_zeros = words.size() / 8u;
            std::size_t zeros = 0u;
            for (const BigUnsigned::Limb word: words) {
                if (word == 0u && ++zeros > permitted_zeros) {
                    return false;
                }
            }
            return true;
        };
        if (sufficiently_dense(a.limbs()) &&
            sufficiently_dense(b.limbs())) {
            constexpr std::size_t karatsuba_cutoff = 32u;
            const std::size_t scratch_limbs =
                BigUnsigned::karatsuba_scratch_limbs(
                    a._size, b._size, karatsuba_cutoff);
            std::vector<BigUnsigned::Limb> scratch(scratch_limbs);
            BigUnsigned::mul_into_karatsuba(
                a.limbs(), b.limbs(),
                BigUnsigned::MutableLimbView(
                    result.mutable_data(), a._size + b._size),
                scratch, karatsuba_cutoff);
            result.normalize();
            return result;
        }
    }
#endif
#if defined(ARIADNE_BIG_UNSIGNED_ARM64) && defined(ARIADNE_BIG_UNSIGNED_ARM64) && \
    defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    // B39: on ARM64, Karatsuba with cutoff 32 beats the dense B37
    // schoolbook for balanced owning 64-limb products in the user's
    // independent preallocated benchmark. Allocate private scratch
    // only when both magnitudes are large, balanced and substantially
    // dense. Sparse powers/products retain B38's zero-row kernel.
    const std::size_t smaller = std::min(a._size, b._size);
    const std::size_t larger = std::max(a._size, b._size);
    if (smaller >= 64u && smaller >= larger - larger / 4u) {
        const auto sufficiently_dense = [](BigUnsigned::LimbView words) {
            const std::size_t permitted_zeros = words.size() / 8u;
            std::size_t zeros = 0u;
            for (const BigUnsigned::Limb word: words) {
                if (word == 0u && ++zeros > permitted_zeros) {
                    return false;
                }
            }
            return true;
        };
        if (sufficiently_dense(a.limbs()) &&
            sufficiently_dense(b.limbs())) {
            constexpr std::size_t karatsuba_cutoff = 32u;
            const std::size_t scratch_limbs =
                BigUnsigned::karatsuba_scratch_limbs(
                    a._size, b._size, karatsuba_cutoff);
            std::vector<BigUnsigned::Limb> scratch(scratch_limbs);
            BigUnsigned::mul_into_karatsuba(
                a.limbs(), b.limbs(),
                BigUnsigned::MutableLimbView(
                    result.mutable_data(), a._size + b._size),
                scratch, karatsuba_cutoff);
            result.normalize();
            return result;
        }
    }
#endif

    BigUnsigned::mul_into(
        a.limbs(), b.limbs(),
        BigUnsigned::MutableLimbView(result.mutable_data(), a._size + b._size));
    result.normalize();
    return result;
}

// B71: short owning multiplication construction A/B control.
// Keep BOTH alternatives in the same library TU as production mul().
// They use a local 8-limb stack result for <=4-limb operands and then
// construct a canonical BigUnsigned. The only kernel difference between
// the two diagnostic variants is forced fused vs selected dispatch.
// No production selector, headers, ABI contract or arithmetic changes.
BigUnsigned mul_short_stack_selected_diagnostic(
    const BigUnsigned& a, const BigUnsigned& b) {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    if (a.size() <= 4u && b.size() <= 4u) {
        if (a.is_zero() || b.is_zero())
            return BigUnsigned{};
        std::array<BigUnsigned::Limb, 8u> output{};
        const std::size_t count = a.size() + b.size();
        BigUnsigned::mul_into(
            a.limbs(), b.limbs(),
            BigUnsigned::MutableLimbView(output.data(), count));
        return BigUnsigned(BigUnsigned::LimbView(output.data(), count));
    }
#endif
    return mul(a, b);
}

BigUnsigned mul_short_stack_fused_diagnostic(
    const BigUnsigned& a, const BigUnsigned& b) {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    if (a.size() <= 4u && b.size() <= 4u) {
        if (a.is_zero() || b.is_zero())
            return BigUnsigned{};
        std::array<BigUnsigned::Limb, 8u> output{};
        const std::size_t count = a.size() + b.size();
        BigUnsigned::mul_into_fused(
            a.limbs(), b.limbs(),
            BigUnsigned::MutableLimbView(output.data(), count));
        return BigUnsigned(BigUnsigned::LimbView(output.data(), count));
    }
#endif
    return mul(a, b);
}

// B32: x86-64 GCC's selected fused schoolbook kernel evaluates each
// off-diagonal product twice in a*a. For >=8 limbs a symmetric square
// requires each a[i]*a[j] (i<j) only once. The existing output buffer
// first collects these cross-products, doubles them, and finally adds
// the diagonal squares. The two carry passes are exact in radix 2^64.
// Keep the old selected kernel on ARM64, Clang, MSVC and non-fused
// GCC builds until their own native benchmarks justify dispatch.
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
namespace {
template<bool SkipZeroRows>
void square_limbs_symmetric_impl(
    BigUnsigned::LimbView a,
    BigUnsigned::MutableLimbView output) noexcept {
    using Limb = BigUnsigned::Limb;
    __extension__ using Wide = unsigned __int128;
    const std::size_t n = a.size();
    std::fill(output.begin(), output.end(), Limb{0});

    // Accumulate sum_{i<j} a[i]*a[j]*B^(i+j) with one wide product
    // per unordered pair. Slot i+n has not been touched by prior rows.
    for (std::size_t i = 0u; i + 1u < n; ++i) {
        const Limb ai = a[i];
        // B54/B38: skipped rows contribute zero. Earlier rows cannot
        // touch output[i+n], which was cleared at function entry.
        if constexpr (SkipZeroRows) {
            if (ai == 0u) {
                continue;
            }
        }
        Limb carry = 0u;
        for (std::size_t j = i + 1u; j < n; ++j) {
            const std::size_t k = i + j;
            const Wide sum = static_cast<Wide>(ai) * a[j] +
                             output[k] + carry;
            output[k] = static_cast<Limb>(sum);
            carry = static_cast<Limb>(sum >> 64u);
        }
        output[i + n] = carry;
    }

    // Every cross term occurs twice in a^2. The doubled cross sum
    // fits in 2*n limbs because it is <= a^2 < B^(2*n).
    Limb carry = 0u;
    for (std::size_t k = 0u; k < output.size(); ++k) {
        const Limb word = output[k];
        output[k] = (word << 1u) | carry;
        carry = word >> 63u;
    }

    // Add the diagonal squares in ascending digit order, preserving
    // the carry between consecutive two-limb diagonal products.
    carry = 0u;
    for (std::size_t i = 0u; i < n; ++i) {
        const Wide diagonal = static_cast<Wide>(a[i]) * a[i];
        const std::size_t k = 2u * i;
        const Wide low = static_cast<Wide>(output[k]) +
                         static_cast<Limb>(diagonal) + carry;
        output[k] = static_cast<Limb>(low);
        carry = static_cast<Limb>(low >> 64u);
        const Wide high = static_cast<Wide>(output[k + 1u]) +
                          static_cast<Limb>(diagonal >> 64u) + carry;
        output[k + 1u] = static_cast<Limb>(high);
        carry = static_cast<Limb>(high >> 64u);
    }
}

// B54: mirror ARM64 B40's adaptive square selection. The triangular
// part has n-1 active outer rows. For <=64 limbs skip the prescan;
// otherwise choose a branch-free dense variant unless the existing
// B53 zero-row classifier detects enough exact-zero rows. Doubling
// and all diagonal products are performed in BOTH variants.
void square_limbs_symmetric(BigUnsigned::LimbView a,
                            BigUnsigned::MutableLimbView output) noexcept {
    if (a.size() <= 64u ||
        use_sparse_fused_rows_x86_64(a.first(a.size() - 1u))) {
        square_limbs_symmetric_impl<true>(a, output);
    } else {
        square_limbs_symmetric_impl<false>(a, output);
    }
}
} // namespace
#endif

BigUnsigned square(const BigUnsigned& a) {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    if (a._size >= 8u) {
        BigUnsigned result;
        result.resize_for_result(2u * a._size);
        square_limbs_symmetric(
            a.limbs(), BigUnsigned::MutableLimbView(
                           result.mutable_data(), 2u * a._size));
        result.normalize();
        return result;
    }
#endif
#if defined(ARIADNE_BIG_UNSIGNED_ARM64) && defined(ARIADNE_BIG_UNSIGNED_ARM64) && \
    defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    // B37: native Apple Silicon uses a symmetric square instead of
    // computing a generic product twice for each off-diagonal pair.
    // Leave small inputs on the already-tuned carry-chain schoolbook.
    if (a._size >= 8u) {
        BigUnsigned result;
        result.resize_for_result(2u * a._size);
        Detail::square_into_symmetric_arm64(
            a.limbs(), BigUnsigned::MutableLimbView(
                           result.mutable_data(), 2u * a._size));
        result.normalize();
        return result;
    }
#endif
    return mul(a, a);
}

namespace {

using SqrtLimb = BigUnsigned::Limb;

// Single-limb fast path. Floating point only supplies an estimate;
// integer quotients enforce the exact floor, including near 2^64.
SqrtLimb sqrt_limb(SqrtLimb n) {
    // The public zero case returns before this nonzero-limb base case.
    SqrtLimb root = static_cast<SqrtLimb>(
        std::sqrt(static_cast<double>(n)));
    while (root > n / root)
        --root;
    // sqrt(uint64) is at most 2^32, so root+1 cannot overflow a limb.
    while (root + 1u <= n / (root + 1u))
        ++root;
    return root;
}

#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
// Exact 128-bit square root with a cheap binary64 seed and ONE 128-bit
// Newton refinement. The seed is approximate and is never trusted:
// full-width integer products correct its result to the exact floor.
// Using sqrt(double) avoids costly sqrt(long double) on x86, and one
// instead of two divisions is beneficial on both ARM64 and x86-64.
SqrtLimb sqrt_two_limbs(SqrtLimb low, SqrtLimb high) {
    __extension__ using Wide = unsigned __int128;
    const Wide wide = (static_cast<Wide>(high) << 64u) | low;
    // 2^64 is exactly representable as binary64, with no overflow
    // for any legal two-limb input. Guard the float->uint64 conversion.
    constexpr double radix = 18446744073709551616.0;
    const double estimate = std::sqrt(
        static_cast<double>(high) * radix +
        static_cast<double>(low));
    constexpr SqrtLimb maximum = std::numeric_limits<SqrtLimb>::max();
    SqrtLimb root = estimate >= radix ? maximum : static_cast<SqrtLimb>(estimate);
    // The high limb is nonzero, so the seed is at least 2^32.
    const Wide next = (static_cast<Wide>(root) + wide / root) >> 1u;
    root = next > maximum ? maximum : static_cast<SqrtLimb>(next);
    // The exact Newton average is >=sqrt(wide), hence its integer floor
    // (also after clamping to maximum) is >=floor(sqrt(wide)). The sum
    // fits Wide since root>=2^32. Only downward correction is needed.
    while (static_cast<Wide>(root) * root > wide)
        --root;
    return root;
}
#endif

#if !(defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__)))
// Select exactly 'width' bits from the borrowed canonical operand,
// beginning at 'offset', into a canonical BigUnsigned value.
// Small chunks stay in fixed stack storage; no temporary GMP objects.
BigUnsigned sqrt_chunk(const BigUnsigned& value,
                       std::size_t offset, std::size_t width) {
    if (width == 0u)
        return BigUnsigned{};
    const std::size_t count = width / 64u + static_cast<std::size_t>(width % 64u != 0u);
    const std::size_t first = offset / 64u;
    const unsigned shift = static_cast<unsigned>(offset % 64u);
    const unsigned rest = static_cast<unsigned>(width % 64u);
    const auto fill = [&](std::span<SqrtLimb> words) {
        for (std::size_t i = 0u; i < words.size(); ++i) {
            const SqrtLimb low = value.limb(first + i);
            words[i] = shift == 0u ? low : ((low >> shift) | (value.limb(first + i + 1u) << (64u - shift)));
        }
        if (rest != 0u) {
            words.back() &= (SqrtLimb{1} << rest) - 1u;
        }
    };
    if (count <= BigUnsigned::inline_capacity) {
        std::array<SqrtLimb, BigUnsigned::inline_capacity> words{};
        auto view = std::span<SqrtLimb>(words.data(), count);
        fill(view);
        return BigUnsigned(std::span<const SqrtLimb>(view.data(), count));
    }
    std::vector<SqrtLimb> words(count);
    fill(words);
    return BigUnsigned(std::span<const SqrtLimb>(words.data(), count));
}

#endif

} // namespace

#if !(defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__)))
BigUnsigned BigUnsigned::concat_sqrt_limbs(
    LimbView higher, LimbView lower, std::size_t lower_count) {
    // Used only when digit boundaries align with 64-bit limbs.
    // Lower is padded to exactly lower_count limbs before higher
    // is appended. No carry or shifted owning intermediate is needed.
    if (lower.size() > lower_count ||
        higher.size() > std::numeric_limits<std::size_t>::max() - lower_count) {
        throw std::length_error("BigUnsigned sqrt concatenation size overflow");
    }
    const std::size_t total = lower_count + higher.size();
    BigUnsigned joined;
    joined.resize_for_result(total);
    Limb* out = joined.mutable_data();
    std::fill_n(out, lower_count, Limb{0});
    std::copy(lower.begin(), lower.end(), out);
    std::copy(higher.begin(), higher.end(), out + lower_count);
    joined.normalize();
    return joined;
}

#endif

// Divide-and-conquer square root (radix 2^k), with an optional final
// remainder. This is an exact SqrtRem-style construction described by
// Brent and Zimmermann \cite BrentZimmermann2010. Split n = high*B^2 + mid*B + low and recursively form
// sqrtrem(high)=(s,r). The trial digit q=floor((r*B+mid)/(2*s))
// is at most B+1, and the true digit is < B. Clamp q to B-1,
// then correct downward at most once using the exact residual.
//
// Since s >= B/2 for this balanced split, q^2 < B^2 <= 2*s*B;
// a single correction suffices. All divisions are exact unsigned
// BigUnsigned operations. Recurse only on half-size inputs.
template<bool WantRemainder>
std::pair<BigUnsigned, BigUnsigned> BigUnsigned::sqrt_recursive(
    const BigUnsigned& value, [[maybe_unused]] Scratch& workspace) {
    if (value.is_zero())
        return {BigUnsigned{}, BigUnsigned{}};
    if (value.size() == 1u) {
        const SqrtLimb digit = value.limb(0u);
        const SqrtLimb root = sqrt_limb(digit);
        BigUnsigned remainder;
        if constexpr (WantRemainder) {
            remainder = BigUnsigned(digit - root * root);
        }
        return {BigUnsigned(root), std::move(remainder)};
    }
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    // Both public entry points dispatch all inputs larger than two limbs
    // to sqrt_buffered on wide-integer targets. Only the two-limb base
    // case remains after zero and single-limb inputs above.
    {
        const SqrtLimb root = sqrt_two_limbs(value.limb(0u), value.limb(1u));
        BigUnsigned remainder;
        if constexpr (WantRemainder) {
            __extension__ using Wide = unsigned __int128;
            const Wide n = (static_cast<Wide>(value.limb(1u)) << 64u) |
                           value.limb(0u);
            const Wide rem = n - static_cast<Wide>(root) * root;
            const std::array<SqrtLimb, 2u> words = {
                static_cast<SqrtLimb>(rem),
                static_cast<SqrtLimb>(rem >> 64u)};
            remainder = BigUnsigned(words);
        }
        return {BigUnsigned(root), std::move(remainder)};
    }
#else

    const std::size_t bits = value.bit_length();
    const std::size_t root_bits = bits / 2u + bits % 2u;
    const std::size_t k = root_bits / 2u;
    const bool aligned = (k % 64u == 0u);
    const std::size_t half_words = k / 64u;
    const auto input_limbs = value.limbs();
    const BigUnsigned high = aligned
                               ? BigUnsigned(input_limbs.subspan(2u * half_words))
                               : shift_right(value, 2u * k);
    auto [s, r] = sqrt_recursive<true>(high, workspace);
    // Non-overlapping radix fields need only concatenation. Avoid the
    // mid/low owning copies and shifted intermediate for aligned k.
    const BigUnsigned numerator = aligned
                                    ? concat_sqrt_limbs(
                                          r.limbs(), input_limbs.subspan(half_words, half_words), half_words)
                                    : add(shift_left(r, k), sqrt_chunk(value, k, k));

    // floor(N/(2*s)) == floor(floor(N/2)/s), with the exact Euclidean
    // remainder N mod (2*s) = 2*(floor(N/2) mod s) + (N & 1).
    // This avoids constructing the extra-bit-wide divisor 2*s. In
    // particular, 256-bit inputs often reduce an expensive two-limb
    // division to the tuned single-limb division kernel.
    const SqrtLimb low_bit = numerator.limb(0u) & SqrtLimb{1};
    const BigUnsigned half_numerator = shift_right(numerator, 1u);

    // Tight result lengths and a reused workspace avoid the generic
    // owning divrem() wrapper's oversized quotient allocation.
    const std::size_t q_size = half_numerator.size() < s.size()
                                 ? 0u
                                 : half_numerator.size() - s.size() + 1u;
    const std::size_t r_size = std::min(half_numerator.size(), s.size());
    BigUnsigned q, division_remainder;
    q.resize_for_result(q_size);
    division_remainder.resize_for_result(r_size);
    const auto scratch = workspace.acquire(
        divrem_scratch_limbs(half_numerator.size(), s.size()));
    divrem_selected_into<true, true>(
        half_numerator.limbs(), s.limbs(),
        MutableLimbView(q.mutable_data(), q_size),
        MutableLimbView(division_remainder.mutable_data(), r_size),
        scratch);
    q.normalize();
    division_remainder.normalize();

    // Recover the exact remainder for the original 2*s divisor with
    // an in-place low-bit insertion, avoiding a second owning addition.
    division_remainder = shift_left(division_remainder, 1u);
    if (low_bit != 0u) {
        if (division_remainder.is_zero()) {
            division_remainder = BigUnsigned(SqrtLimb{1});
        } else {
            division_remainder.mutable_data()[0u] |= SqrtLimb{1};
        }
    }
    if (q.bit_length() > k) {
        BigUnsigned max_digit = sub(
            shift_left(BigUnsigned(SqrtLimb{1}), k),
            BigUnsigned(SqrtLimb{1}));
        // Keep the rare over-large digit exact: if q is clamped to B-1,
        // restore (2*s)*(q-(B-1)) to the original division remainder.
        const BigUnsigned excess = sub(q, max_digit);
        division_remainder = add(
            division_remainder, shift_left(mul(s, excess), 1u));
        q = std::move(max_digit);
    }

    BigUnsigned candidate = aligned
                              ? concat_sqrt_limbs(s.limbs(), q.limbs(), half_words)
                              : add(shift_left(s, k), q);
    const BigUnsigned residual = aligned
                                   ? concat_sqrt_limbs(division_remainder.limbs(),
                                                       input_limbs.first(half_words), half_words)
                                   : add(shift_left(division_remainder, k), sqrt_chunk(value, 0u, k));
    const BigUnsigned q2 = square(q);
    if (compare(residual, q2) < 0) {
        // Trial root was one too large. Recover the new remainder
        // via n-(candidate-1)^2 = 2*candidate-1-(q2-residual).
        BigUnsigned remainder;
        if constexpr (WantRemainder) {
            remainder = sub(
                sub(shift_left(candidate, 1u), BigUnsigned(SqrtLimb{1})),
                sub(q2, residual));
        }
        candidate = sub(candidate, BigUnsigned(SqrtLimb{1}));
        return {std::move(candidate), std::move(remainder)};
    }

    if constexpr (WantRemainder) {
        return {std::move(candidate), sub(residual, q2)};
    } else {
        return {std::move(candidate), BigUnsigned{}};
    }
#endif
}

#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
namespace {

// These helpers explicitly allow the destination as the left operand.
// Arithmetic is modulo the destination width; the returned borrow marks
// a negative residual in the single downward root correction.
SqrtLimb sqrt_subtract(BigUnsigned::MutableLimbView lhs,
                       BigUnsigned::LimbView rhs) {
    SqrtLimb borrow = 0u;
    for (std::size_t i = 0u; i < lhs.size(); ++i) {
        const SqrtLimb right = i < rhs.size() ? rhs[i] : 0u;
        const SqrtLimb left = lhs[i];
        const SqrtLimb difference = left - right;
        lhs[i] = difference - borrow;
        borrow = static_cast<SqrtLimb>(left < right || difference < borrow);
    }
    return borrow;
}

void sqrt_add_multiple(BigUnsigned::MutableLimbView lhs,
                       BigUnsigned::LimbView rhs, SqrtLimb factor) {
    __extension__ using Wide = unsigned __int128;
    SqrtLimb carry = 0u;
    std::size_t i = 0u;
    for (; i < rhs.size(); ++i) {
        const Wide sum = static_cast<Wide>(rhs[i]) * factor + lhs[i] + carry;
        lhs[i] = static_cast<SqrtLimb>(sum);
        carry = static_cast<SqrtLimb>(sum >> 64u);
    }
    while (carry != 0u && i < lhs.size()) {
        const SqrtLimb old = lhs[i];
        lhs[i++] = old + carry;
        carry = static_cast<SqrtLimb>(old + carry < old);
    }
}

// The square-root divisor is already normalized. Divide in place,
// reusing one exact reciprocal for every trial quotient digit.
void sqrt_divide(BigUnsigned::MutableLimbView numerator,
                 BigUnsigned::LimbView divisor, BigUnsigned::MutableLimbView quotient) {
    const std::size_t h = divisor.size();
    const SqrtLimb top = divisor.back();
    const std::size_t k = quotient.size() - 1u;
    // r<=2*s and mid<B^k imply floor((r*B^k+mid)/2)/B^k<=s.
    // Thus upper never exceeds divisor; the high quotient digit is one
    // exactly when the two prefixes are equal.
    auto upper = numerator.subspan(k);
    std::size_t i = h;
    while (i != 0u && upper[i - 1u] == divisor[i - 1u])
        --i;
    quotient[k] = static_cast<SqrtLimb>(i == 0u);
    if (quotient[k] != 0u)
        sqrt_subtract(upper, divisor);
    if (h == 1u) {
        for (std::size_t j = k; j != 0u; --j) {
            const auto [digit, rem] = divide_wide(numerator[j], numerator[j - 1u], top);
            quotient[j - 1u] = digit;
            numerator[j - 1u] = rem;
            numerator[j] = 0u;
        }
        return;
    }
    const SqrtLimb inverse = divide_wide(
                                 ~top, std::numeric_limits<SqrtLimb>::max(), top)
                                 .first;
    for (std::size_t counter = k; counter != 0u; --counter) {
        const std::size_t j = counter - 1u;
        const SqrtLimb high = numerator[j + h], low = numerator[j + h - 1u];
        const auto estimate = high >= top ? std::pair<SqrtLimb, SqrtLimb>{std::numeric_limits<SqrtLimb>::max(), low + top} : divide_preinverted(high, low, top, inverse);
        SqrtLimb digit = estimate.first;
        SqrtLimb residual = estimate.second;
        if (h >= 8u && (high < top || residual >= low)) {
            __extension__ using Wide = unsigned __int128;
            while (static_cast<Wide>(digit) * divisor[h - 2u] >
                   ((static_cast<Wide>(residual) << 64u) | numerator[j + h - 2u])) {
                --digit;
                const SqrtLimb old = residual;
                residual += top;
                if (residual < old)
                    break;
            }
        }
        auto window = numerator.subspan(j, h + 1u);
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
        SqrtLimb carry = 0u;
        for (std::size_t limb_index = 0u; limb_index < h; ++limb_index) {
            SqrtLimb lo, hi, word = window[limb_index];
            const SqrtLimb factor = divisor[limb_index];
            __asm__ volatile(
                "mul %x[lo], %x[factor], %x[digit]\n\t"
                "umulh %x[hi], %x[factor], %x[digit]\n\t"
                "adds %x[lo], %x[lo], %x[carry]\n\t"
                "adc %x[hi], %x[hi], xzr\n\t"
                "subs %x[word], %x[word], %x[lo]\n\t"
                "cinc %x[hi], %x[hi], cc\n\t"
                : [lo] "=&r"(lo), [hi] "=&r"(hi), [word] "+&r"(word)
                : [factor] "r"(factor), [digit] "r"(digit), [carry] "r"(carry)
                : "cc");
            window[limb_index] = word;
            carry = hi;
        }
        const SqrtLimb old = window[h];
        window[h] = old - carry;
        bool negative = old < carry;
#else
        bool negative = subtract_digit_product<false>(window, divisor, digit);
#endif
        while (negative) {
            --digit;
            add_back_divisor(window, divisor);
            negative = window.back() != 0u;
        }
        quotient[j] = digit;
    }
}

void sqrt_shift_right(BigUnsigned::MutableLimbView words, unsigned shift) {
    if (shift == 0u)
        return;
    const std::size_t skip = shift / 64u;
    const unsigned bits = shift % 64u;
    const std::size_t count = words.size() - skip;
    for (std::size_t i = 0u; i < count; ++i) {
        const SqrtLimb high = i + skip + 1u < words.size() ? words[i + skip + 1u] : 0u;
        words[i] = bits == 0u ? words[i + skip] : (words[i + skip] >> bits) | (high << (64u - bits));
    }
    std::fill(words.begin() + static_cast<std::ptrdiff_t>(count), words.end(), 0u);
}

} // namespace

// n root limbs and 2*n input limbs, with at least one of the input's
// top two bits set. Recurse on the high 2*h words, leaving their exact remainder
// in value. Parent and child reuse the same workspace sequentially.
// For B=2^(64*k), write value=high*B^2+mid*B+low. Given high=s^2+r,
// q=floor((r*B+mid)/(2*s)) yields s*B+q, at most one above the root
// after clamping q to B-1. Normalization guarantees s >= B/2.
template<bool WantRemainder>
void BigUnsigned::sqrt_recursive_into(
    MutableLimbView value, MutableLimbView root, MutableLimbView scratch) {
    const std::size_t n = root.size();
    // Remainder-free evaluation is top-level only, with n>=2. Every
    // recursive call needs a remainder and uses the true specialization.
    if constexpr (WantRemainder) {
        if (n == 1u) {
            __extension__ using Wide = unsigned __int128;
            const Limb s = sqrt_two_limbs(value[0u], value[1u]);
            root[0u] = s;
            const Wide rem = ((static_cast<Wide>(value[1u]) << 64u) | value[0u]) -
                             static_cast<Wide>(s) * s;
            value[0u] = static_cast<Limb>(rem);
            value[1u] = static_cast<Limb>(rem >> 64u);
            return;
        }
    }

    const std::size_t k = n / 2u, h = n - k;
    auto s = root.subspan(k);
    sqrt_recursive_into<true>(value.subspan(2u * k), s, scratch);

    auto numerator = scratch.first(n + 1u);
    auto q = scratch.subspan(n + 1u, k + 1u);
    // Divide floor((r*B+mid)/2) by s, preserving the discarded bit.
    const Limb low_bit = value[k] & 1u;
    for (std::size_t i = 0u; i <= n; ++i) {
        const std::size_t j = k + i;
        // n>=2 and j<=n+floor(n/2)<2*n=value.size().
        const Limb low = value[j];
        const Limb high = j + 1u < value.size() ? value[j + 1u] : 0u;
        numerator[i] = (low >> 1u) | (high << 63u);
    }
    sqrt_divide(numerator, s, q);

    // Replace the high part with the division residual, in place.
    auto residual_high = value.subspan(k);
    Limb carry = low_bit;
    for (std::size_t i = 0u; i < h; ++i) {
        const Limb word = numerator[i];
        residual_high[i] = (word << 1u) | carry;
        carry = word >> 63u;
    }
    residual_high[h] = carry;
    std::fill(residual_high.begin() + static_cast<std::ptrdiff_t>(h + 1u),
              residual_high.end(), 0u);
    if (q[k] != 0u) {
        // q can only be B or B+1. Clamping adds 2*s or 4*s to
        // the residual, so that the following square check stays exact.
        sqrt_add_multiple(residual_high, s, 2u * (q[0u] + 1u));
        std::fill_n(q.begin(), k, std::numeric_limits<Limb>::max());
    }
    std::copy_n(q.begin(), k, root.begin());
    auto q2 = scratch.first(2u * k);
#if defined(ARIADNE_BIG_UNSIGNED_ARM64)
    if (k >= 8u)
        Detail::square_into_symmetric_arm64(root.first(k), q2);
    else
#endif
        mul_into(root.first(k), root.first(k), q2);
    bool negative;
    if constexpr (WantRemainder) {
        negative = sqrt_subtract(value, q2) != 0u;
    } else {
        // isqrt needs only the sign, avoiding an unused full subtraction.
        std::size_t i = value.size();
        while (i > q2.size() && value[i - 1u] == 0u)
            --i;
        if (i > q2.size())
            negative = false;
        else {
            while (i != 0u && value[i - 1u] == q2[i - 1u])
                --i;
            negative = i != 0u && value[i - 1u] < q2[i - 1u];
        }
    }
    if (negative) {
        // A negative residual requires q^2>0, so the low trial digit
        // is nonzero and decrement cannot borrow out of the root buffer.
        std::size_t root_index = 0u;
        while (root[root_index]-- == 0u) {
            ++root_index;
        }
        if constexpr (WantRemainder) {
            // n-(candidate-1)^2 = old_residual+2*new_root+1.
            sqrt_add_multiple(value, root, 2u);
            // The corrected remainder is <=2*root and fits the 2*n-word
            // buffer, so increment cannot carry out of it.
            std::size_t remainder_index = 0u;
            while (++value[remainder_index] == 0u) {
                ++remainder_index;
            }
        }
    }
}

template<bool WantRemainder>
std::pair<BigUnsigned, BigUnsigned> BigUnsigned::sqrt_buffered(const BigUnsigned& value) {
    const std::size_t n = value.size() / 2u + value.size() % 2u;
    // 2*n input + n root + (2*n+2) sequential division workspace.
    // Since value.size()<=SIZE_MAX/8 and n=ceil(value.size()/2),
    // 5*n+2 fits size_t. The destination vector checks its own max_size.
    const std::size_t count = 5u * n + 2u;
    std::array<Limb, 512u> local;
    std::vector<Limb> heap;
    if (count > local.size())
        heap.resize(count);
    auto storage = count <= local.size() ? MutableLimbView(local).first(count) : MutableLimbView(heap);
    auto input = storage.first(2u * n);
    auto root = storage.subspan(2u * n, n);
    auto scratch = storage.subspan(3u * n);
    const unsigned shift = static_cast<unsigned>(std::countl_zero(value.limbs().back())) / 2u +
                           (value.size() % 2u != 0u ? 32u : 0u);
    const std::size_t skip = (2u * shift) / 64u;
    const unsigned bits = (2u * shift) % 64u;
    std::fill_n(input.begin(), skip, Limb{0});
    Limb carry = 0u;
    for (std::size_t i = 0u; i < value.size(); ++i) {
        const Limb word = value.limb(i);
        input[i + skip] = (word << bits) | carry;
        carry = bits == 0u ? 0u : word >> (64u - bits);
    }
    // For even input lengths skip=0, for odd lengths skip=1; in both
    // cases value.size()+skip==2*n. Normalization consumes no extra word.
    sqrt_recursive_into<WantRemainder>(input, root, scratch);
    if constexpr (WantRemainder) {
        if (shift != 0u) {
            // If S is the scaled root and t its discarded low bits,
            // N-floor(S/2^shift)^2 = (R+2*S*t-t^2)/2^(2*shift).
            // Subtract t^2 and add S*(2*t) modulo the buffer width;
            // the nonnegative final sum fits and 2*t fits one limb.
            const Limb t = root[0u] & ((Limb{1} << shift) - 1u);
            __extension__ using Wide = unsigned __int128;
            const Wide t2 = static_cast<Wide>(t) * t;
            const std::array<Limb, 2u> square_t = {static_cast<Limb>(t2),
                                                   static_cast<Limb>(t2 >> 64u)};
            sqrt_subtract(input, square_t);
            sqrt_add_multiple(input, root, t * 2u);
            sqrt_shift_right(input, 2u * shift);
        }
    }
    sqrt_shift_right(root, shift);
    BigUnsigned result(root);
    if constexpr (WantRemainder) {
        return {std::move(result), BigUnsigned(input.first(n + 1u))};
    } else
        return {std::move(result), BigUnsigned{}};
}
#endif

BigUnsigned isqrt(const BigUnsigned& value) {
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    if (value.size() > 2u)
        return std::move(BigUnsigned::sqrt_buffered<false>(value).first);
#endif
    BigUnsigned::Scratch workspace;
    return std::move(BigUnsigned::sqrt_recursive<false>(value, workspace).first);
}

std::pair<BigUnsigned, BigUnsigned> sqrtrem(const BigUnsigned& value) {
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
    if (value.size() > 2u)
        return BigUnsigned::sqrt_buffered<true>(value);
#endif
    BigUnsigned::Scratch workspace;
    return BigUnsigned::sqrt_recursive<true>(value, workspace);
}

/** @brief Compute an exact unsigned power by exponentiation by squaring.
 *  @details The classical powering algorithm is described in \cite Knuth1997.
 *  Bounded limb buffers and architecture-dependent dispatch are Ariadne-specific.
 */
BigUnsigned pow(const BigUnsigned& base, std::uint64_t exponent) {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    // R15: retain B74's MSB-first buffered power algorithm unchanged
    // on the same fused GCC x86-64 builds as before.
    if (exponent == 0u)
        return BigUnsigned(std::uint64_t{1});
    if (exponent == 1u)
        return base;
    if (base.is_zero())
        return BigUnsigned{};

    // A conservative result bound, independent of exponent pattern
    // or input values. Division avoids overflow in bits*exponent.
    constexpr std::size_t bit_capacity = 1024u;
    const std::size_t bits = base.bit_length();
    if (bits <= bit_capacity && exponent <= bit_capacity / bits) {
        // ceil(x/64)+ceil(y/64) can be one larger than
        // ceil((x+y)/64). The extra limb admits the full kernel
        // output even when its high word normalizes away.
        constexpr std::size_t limb_capacity = bit_capacity / 64u + 1u;
        std::array<BigUnsigned::Limb, limb_capacity> first, second;
        auto current = base.limbs();
        bool use_first = true;
        const auto step = [&](bool squaring) {
            const auto right = squaring ? current : base.limbs();
            const std::size_t count = current.size() + right.size();
            auto& buffer = use_first ? first : second;
            auto output = BigUnsigned::MutableLimbView(buffer.data(), count);
            // Each selected kernel completely overwrites output;
            // the arrays need no initialization or intermediate copies.
            // Match square()'s existing >=8-limb symmetric selection.
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
            if (squaring && current.size() >= 8u) {
                square_limbs_symmetric(current, output);
            } else
#elif defined(ARIADNE_BIG_UNSIGNED_ARM64) && defined(ARIADNE_BIG_UNSIGNED_ARM64) && \
    defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
            if (squaring && current.size() >= 8u) {
                Detail::square_into_symmetric_arm64(current, output);
            } else
#endif
            {
                BigUnsigned::mul_into(current, right, output);
            }
            std::size_t used = count;
            while (used != 0u && buffer[used - 1u] == 0u)
                --used;
            current = BigUnsigned::LimbView(buffer.data(), used);
            use_first = !use_first;
        };
        for (std::uint64_t bit = std::bit_floor(exponent) >> 1u;
             bit != 0u; bit >>= 1u) {
            step(true);
            if ((exponent & bit) != 0u)
                step(false);
        }
        // Only this final result owns storage; no view escapes.
        return BigUnsigned(current);
    }

    // Arbitrary-size fallback: the same generic MSB-first schedule,
    // using the existing owning square/multiply and their dispatches.
    std::uint64_t bit = std::bit_floor(exponent) >> 1u;
    BigUnsigned result = square(base);
    if ((exponent & bit) != 0u)
        result = mul(result, base);
    for (bit >>= 1u; bit != 0u; bit >>= 1u) {
        result = square(result);
        if ((exponent & bit) != 0u)
            result = mul(result, base);
    }
    return result;
#else
    // R15: move B32's right-to-left unsigned schedule from Integer
    // to the magnitude layer. Preserve its first-factor copy elision,
    // its squaring/multiply ordering and its original size selection.
    // This branch is used on ARM64, Clang, MSVC and portable targets.
    BigUnsigned value(std::uint64_t{1});
    BigUnsigned current_base = base;
    auto remaining = exponent;
    bool has_factor = false;
    while (remaining != 0u) {
        if ((remaining & std::uint64_t{1}) != 0u) {
            if (!has_factor) {
                value = current_base;
                has_factor = true;
            } else {
                value = mul(value, current_base);
            }
        }
        remaining >>= 1u;
        if (remaining != 0u) {
            current_base = square(current_base);
        }
    }
    return value;
#endif
}

// B65: diagnostic-only GCC short symmetric square control.
// Reuse the B32 exact triangular/doubling/diagonal recurrence at 1..7
// limbs, where the production dispatcher still prefers schoolbook.
// A bounded stack output avoids inventing additional heap allocations.
// No production selector or public header is modified.
BigUnsigned square_short_symmetric_diagnostic(const BigUnsigned& input) {
#if defined(ARIADNE_BIG_UNSIGNED_GCC_FUSED) &&                            \
    defined(ARIADNE_BIG_UNSIGNED_X86_64) && defined(__SIZEOF_INT128__) && \
    defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
    if (!input.is_zero() && input.size() <= 7u) {
        std::array<BigUnsigned::Limb, 14u> digits{};
        const std::size_t count = 2u * input.size();
        square_limbs_symmetric(
            input.limbs(), BigUnsigned::MutableLimbView(digits.data(), count));
        return BigUnsigned(BigUnsigned::LimbView(digits.data(), count));
    }
#endif
    return square(input);
}

// Portable, allocation-free Karatsuba implementation (formerly separate TU),
// following Karatsuba and Ofman \cite KaratsubaOfman1962 and the
// multiprecision implementation treatment in \cite BrentZimmermann2010.
// Kept in the common arithmetic source alongside selected limb kernels.
namespace {

using Limb = BigUnsigned::Limb;
using Read = BigUnsigned::LimbView;
using Write = BigUnsigned::MutableLimbView;

// This is a recursion cutoff, not a proven performance crossover.
// Small cases use the current architecture-selected schoolbook kernel.
constexpr std::size_t karatsuba_default_cutoff = 8u;
constexpr std::size_t karatsuba_minimum_cutoff = 8u;

std::size_t checked_sum(std::size_t a, std::size_t b) {
    if (a > std::numeric_limits<std::size_t>::max() - b) {
        throw std::length_error("BigUnsigned Karatsuba size overflow");
    }
    return a + b;
}

bool should_split(std::size_t a, std::size_t b,
                  std::size_t cutoff) noexcept {
    const std::size_t half = std::max(a, b) / 2u;
    return std::min(a, b) > cutoff && a > half && b > half;
}

// Exact recursion-frame bound: sumA, sumB, cross product, plus the
// maximum of the three sequential recursive calls' workspaces.
// No nested frame overlaps the live parent sums or cross product.
std::size_t karatsuba_workspace(
    std::size_t a, std::size_t b, std::size_t cutoff) {
    if (!should_split(a, b, cutoff)) {
        return 0u;
    }

    const std::size_t half = std::max(a, b) / 2u;
    const std::size_t a0 = std::min(a, half);
    const std::size_t b0 = std::min(b, half);
    const std::size_t a1 = a - a0;
    const std::size_t b1 = b - b0;
    const std::size_t sa = checked_sum(std::max(a0, a1), 1u);
    const std::size_t sb = checked_sum(std::max(b0, b1), 1u);
    const std::size_t pair = checked_sum(sa, sb);
    const std::size_t frame = checked_sum(pair, pair);

    const std::size_t nested = std::max({karatsuba_workspace(a0, b0, cutoff),
                                         karatsuba_workspace(a1, b1, cutoff),
                                         karatsuba_workspace(sa, sb, cutoff)});
    return checked_sum(frame, nested);
}

// An extra high zero limb makes addition exact even when both halves
// are saturated. Arguments must not overlap the destination.
void sum_halves(Read a, Read b, Write output) noexcept {
    Limb carry = 0u;
    for (std::size_t i = 0u; i < output.size(); ++i) {
        const Limb left = i < a.size() ? a[i] : Limb{0};
        const Limb right = i < b.size() ? b[i] : Limb{0};
        const Limb sum = left + right;
        const Limb value = sum + carry;
        carry = static_cast<Limb>(sum < left || value < sum);
        output[i] = value;
    }
}

// The caller has proved lhs >= rhs as unsigned integers. Subtracting
// from lhs itself avoids an extra allocated intermediate buffer.
void subtract_in_place(Write lhs, Read rhs) {
    Limb borrow = 0u;
    for (std::size_t i = 0u; i < lhs.size(); ++i) {
        const Limb right = i < rhs.size() ? rhs[i] : Limb{0};
        const Limb left = lhs[i];
        const Limb difference = left - right;
        const Limb value = difference - borrow;
        borrow = static_cast<Limb>(left < right || difference < borrow);
        lhs[i] = value;
    }
    // Both callers subtract z0 or z2 from (a0+a1)*(b0+b1). The
    // intermediate and final cross term are nonnegative, so no borrow
    // can escape this exact-width unsigned subtraction.
}

// Accumulate the shifted cross term, touching only limbs affected by
// term or a propagated carry. In the no-carry case, the remaining output
// limbs are already correct and need not be read or rewritten.
// The term is a0*b1+a1*b0. It and every positive partial sum are bounded
// by the full product, which fits the caller's a.size()+b.size() limbs.
// Widened sum buffers can only contribute zeros beyond that width.
void add_shifted(Write output, Read term) {
    const std::size_t common = std::min(output.size(), term.size());
    Limb carry = 0u;
    std::size_t i = 0u;
    for (; i < common; ++i) {
        const Limb left = output[i];
        const Limb right = term[i];
        const Limb sum = left + right;
        const Limb value = sum + carry;
        carry = static_cast<Limb>(sum < left || value < sum);
        output[i] = value;
    }
    while (carry != 0u) {
        const Limb left = output[i];
        output[i] = left + carry;
        carry = static_cast<Limb>(output[i] < left);
        ++i;
    }
}

// output.size()==a.size()+b.size(); scratch size is precomputed.
// z0 and z2 occupy disjoint output slices, so no extra result buffer
// is required for either of them. Only sums and cross term use scratch.
void karatsuba_recursive(
    Read a, Read b, Write output, Write scratch,
    std::size_t cutoff) {
    if (!should_split(a.size(), b.size(), cutoff)) {
        BigUnsigned::mul_low_into(a, b, output);
        return;
    }

    // should_split() ensures both operands extend beyond half. Thus
    // a0.size()==b0.size()==half, z0 occupies [0,2*half) and z2
    // occupies [2*half,a.size()+b.size()). Their recursive base cases
    // overwrite every limb; clearing the entire parent is redundant.
    const std::size_t half = std::max(a.size(), b.size()) / 2u;
    const Read a0 = a.first(std::min(a.size(), half));
    const Read b0 = b.first(std::min(b.size(), half));
    const Read a1 = a.subspan(a0.size());
    const Read b1 = b.subspan(b0.size());

    karatsuba_recursive(
        a0, b0, output.first(a0.size() + b0.size()), scratch, cutoff);
    karatsuba_recursive(
        a1, b1, output.subspan(2u * half, a1.size() + b1.size()),
        scratch, cutoff);

    const std::size_t sa = std::max(a0.size(), a1.size()) + 1u;
    const std::size_t sb = std::max(b0.size(), b1.size()) + 1u;
    const std::size_t pair = sa + sb;

    Write sum_a = scratch.first(sa);
    Write sum_b = scratch.subspan(sa, sb);
    Write cross = scratch.subspan(pair, pair);
    Write nested = scratch.subspan(2u * pair);

    sum_halves(a0, a1, sum_a);
    sum_halves(b0, b1, sum_b);
    karatsuba_recursive(sum_a, sum_b, cross, nested, cutoff);

    // (a0+a1)(b0+b1)-a0*b0-a1*b1 = a0*b1+a1*b0.
    subtract_in_place(cross, output.first(a0.size() + b0.size()));
    subtract_in_place(
        cross, output.subspan(2u * half, a1.size() + b1.size()));
    add_shifted(output.subspan(half), cross);
}

} // namespace

std::size_t BigUnsigned::karatsuba_scratch_limbs(
    std::size_t a_limbs, std::size_t b_limbs) {
    return karatsuba_scratch_limbs(
        a_limbs, b_limbs, karatsuba_default_cutoff);
}

std::size_t BigUnsigned::karatsuba_scratch_limbs(
    std::size_t a_limbs, std::size_t b_limbs, std::size_t cutoff) {
    if (cutoff < karatsuba_minimum_cutoff) {
        throw std::invalid_argument("BigUnsigned Karatsuba cutoff must be >= 8");
    }
    (void)checked_sum(a_limbs, b_limbs);
    return karatsuba_workspace(a_limbs, b_limbs, cutoff);
}

void BigUnsigned::mul_into_karatsuba(
    LimbView a, LimbView b,
    MutableLimbView output, MutableLimbView scratch) {
    mul_into_karatsuba(
        a, b, output, scratch, karatsuba_default_cutoff);
}

void BigUnsigned::mul_into_karatsuba(
    LimbView a, LimbView b,
    MutableLimbView output, MutableLimbView scratch,
    std::size_t cutoff) {
    if (cutoff < karatsuba_minimum_cutoff) {
        throw std::invalid_argument("BigUnsigned Karatsuba cutoff must be >= 8");
    }
    if (a.empty() || b.empty()) {
        std::fill(output.begin(), output.end(), Limb{0});
        return;
    }

    const std::size_t count = checked_sum(a.size(), b.size());
    if (output.size() < count) {
        throw std::length_error("BigUnsigned Karatsuba output too small");
    }
    const std::size_t required = karatsuba_workspace(a.size(), b.size(), cutoff);
    if (scratch.size() < required) {
        throw std::length_error("BigUnsigned Karatsuba scratch too small");
    }

    // Recursion writes all count result limbs, including its base cases.
    // Only extra destination words need explicit clearing.
    const auto tail = output.subspan(count);
    std::fill(tail.begin(), tail.end(), Limb{0});
    karatsuba_recursive(
        a, b, output.first(count), scratch.first(required), cutoff);
}

} // namespace Ariadne
