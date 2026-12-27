# FloatDP — fixed-precision binary64 floating point

## Coverage contracts and activation refinement (3 November 2026)

The normal finite results of `sigmoid(-700)` and `softplus(-700)` require
more than the previous absolute 1024-bit dyadic refinement limit. Replace
that limit with progressive doubling and checked scalar overflow. For a
nonzero dyadic input both activations are non-dyadic (by linear independence
of exponentials of distinct algebraic numbers), so convergent outward
bounds eventually select a unique binary64 rounding. Resource exhaustion
remains an ordinary exception, without rejecting a fixed valid input range.
Frozen adjacent binary64 results at -700 were independently checked using
Python Decimal exp/log at 500 and 1000 decimal digits, for all four modes.

Remove two redundant finite-operand checks: an IEEE-754 normal sum already
implies finite operands. The FMA product-floor check is also redundant:
a sub-floor product with the already established result/addend floors would
put those two values within a factor of two, so the preceding Sterbenz
branch would have returned. Preserve the product-overflow fallback.
The private activation dyadic rounding helper only receives nonnegative
Taylor terms, sums, reciprocals and squares; remove its impossible negative
input check. Public invalid-input contracts are unchanged.

Add exact dyadic tests for small FMA cancellation, the failed Sterbenz
ratio, overflowing unfused products, infinity and exponent-17 powers.
AppleClang 21, Debug, COVERAGE=ON, WARNINGS_AS_ERRORS=ON,
BUILD_PYTHON_BINDINGS=ON: all 21 CTest entries pass, with FloatDP source
coverage 117/117 functions, 756/756 lines and 398/398 branch outcomes.
Regions remain a secondary metric (662/670). Other platforms require CI.


## Shared activation test naming fix (3 November 2026)

The common `test_sigmoid_softplus` fixture for FloatDP and FloatMP now
uses `logarithm_argument` instead of the local variable `two` when
checking `softplus(0)=log(2)` and the tiny-argument regression. This
avoids `-Wshadow` against the existing namespace constant
`Ariadne::two`. Assertions, test inputs and numeric algorithms are
unchanged. Build verification remains subject to CI.


## Sigmoid and Softplus centered fixed85 path (3 November 2026)

This increment reuses the **existing** `floatdp_certified_transcendental`
fixed85 kernel (including its compile-time exhaustive lattice checks)
for two scalar activations. Near `x=+1/2` or `x=-1/2`,
`sigmoid` and `softplus` use independently precomputed outward
85-bit dyadic values and first derivatives. The same integer-limb
slope-correction and final binary64 rounding infrastructure as
`tanh` now handles both functions. The near-half domain is
`|delta|<=2^-43`; `|sigmoid''(x)|<=1/4` and
`|softplus''(x)|<=1/4` bound the quadratic remainder, which is
covered by a conservative two-unit fixed85 margin.

The public scalar interface does **not** split into positive and
negative functions, and the shared benchmark has only six activation
rows (`sigmoid_nearest/down/up` and `softplus_nearest/down/up`).
Internal signed centers are an implementation detail. The existing
slower interval/rational certification path remains as the fallback
outside the certified near-half window; it is **not** a claimed
general-purpose performance solution. In particular, all 32 inputs
of the shared benchmark's 53-bit pool are near +1/2 and take the
fixed85 path.

The new regression oracles check binary64 bit-level values at
`+/-1/2` under the three benchmark rounding modes. The exhaustive
`static_assert` checks reuse the same certified-lattice structure
as the other transcendentals, and catch arithmetic regressions
during compilation. The outward constants must also retain their
independent numerical provenance; a compiler certificate alone does
not establish the mathematical correctness of an arbitrary table.

**Verification:** Implementation and oracle tests submitted; awaiting
compiler/CTest and full unchanged-workload benchmark evidence.
No benchmark speedup is asserted before measurement.


> **Current design perspective — 29 October 2026.** This is the living
> architecture, correctness and optimization journal for the `FloatDP`
> backend. FloatDP is implemented independently of `FloatMP`; the certified
> near-half transcendental kernel in `src/floatdp.cpp` has **no
> `BigUnsigned` dependency** as of D2. This is a documentation reorganization
> of existing history, not an additional numeric optimization.

Keep this file synchronized with subsequent **FloatDP-specific** changes.
For the native arbitrary-precision `FloatMP` implementation, D-series
optimizations, M148 compiler fix and shared dual-backend benchmarking,
see [`floatmp_design.md`](floatmp_design.md).
The shared benchmark is defined in
`benchmarks/benchmark_backend_workload.hpp` and its outputs require
same-machine/same-configuration comparisons before causal attribution.

## MSVC warning-as-error naming fix (3 November 2026)

The `src/floatdp.cpp` activation fallback used local names `upward`
(parameter in `activation_dyadic_round`) and `rounded` (temporary in
`certify_activation`) that shadow namespace symbols in `rounding.hpp`.
MSVC C4459 under `/W4 /WX` rejects the source. Rename them to
`round_up` and `certified_result`, including all references. No
algorithm, rounding semantics or test coverage changed. Build verification
is required before concluding the Windows failure is fixed.

## FloatDP directed-conversion nontermination fix (3 November 2026)

The actual non-progress loop was found in the pre-existing
`rounded_rational_value` and `rounded_dyadic_value` fallback conversion
paths. They adjusted a binary64 candidate by repeatedly adding or
subtracting `std::numeric_limits<double>::min()`. For ordinary numbers
around 0.5, that adjustment can be rounded away, so an exact comparison
remains unchanged indefinitely. The activation certification repeatedly
rounded rational bounds near 0.5 and exposed this defect.

Replace the adjustment with `std::nextafter` toward the corresponding
infinity. Each step now advances to the adjacent representable number.
No ambient processor rounding-mode mutation is needed. Retain the
existing short-rational fast path. A regression in
`test_float_rounding::test_sigmoid_softplus` constructs wide exact
rational values immediately above and below 0.5 and checks that directed
conversion returns the adjacent binary64 values.

This is distinct from the cost of unbounded exact-rational activation
series, addressed separately in the same corrective sequence. The
measured completion of the full original benchmark and the full CI
matrix remain mandatory validation criteria.

## Sigmoid/Softplus performance regression correction (3 November 2026)

The initial activation implementation caused an apparent hang in
`benchmark_compare_double_precision_backends`: 12 new operation rows
exercise the same repeated 32-element input pool over 20,000 iterations
and 31 timing samples by default. The binary64 fallback evaluated
long Taylor expansions as **unbounded exact rational products**;
their factorially growing denominators are unsuitable for repeated
primitive numeric operations. The original commit also broke build CI.

The replacement uses an explicitly outward-rounded fixed-dyadic
carrier for the exponential and logarithmic series: each intermediate
value is quantized to `2^-bits` via exact integer quotient/remainder.
The positive Taylor tail for reduced exponential arguments is
bounded, the logistic transform uses monotone rational endpoints,
and the logarithmic series uses a safe omitted-tail constant of
`3*z^(2*N+1)` for `0<=z<=1/2`, including dyadic rounding upward
above exactly 1/3. Refinement increases **working precision**, not
unbounded rational denominator size. A small-input sigmoid path
also respects directed rounding around 1/2.

This correction does not use `FloatMP`, alter the input pool,
remove operations, or reduce the benchmark sample counts. A focused
`test_activation_benchmark_inputs` reproduces the benchmark's
32 rational inputs (both signs and three rounding modes) as a
regression gate at each supported test precision.

**Verification state:** The previous commit failed all CI workflows;
the precise compiler diagnostics and runtime performance figures
have not been recovered in this environment. The new patch is
subject to compilation, correctness and runtime checks. Do not
interpret the intended complexity improvement as measured speedup.

## Sigmoid and Softplus: independent binary64 certification (3 November 2026)

**Implementation choice:** `sigmoid` and `softplus` are numeric scalar
operations, not neural-network-specific computations; ReLU is represented
by `max(x, 0)` in `neural`. The binary64 implementation in
`src/floatdp.cpp` does **not** construct or invoke `FloatMP`. It
first uses directed `FloatDP exp` enclosures and exact rational
transformations. When those endpoints do not decide one correctly rounded
result, it refines the exponential and logarithmic series using exact
`Rational` bounds, converts both endpoints in the selected rounding
direction, and accepts only when they agree.

The sigmoid identity uses `u=exp(-abs(x))` to avoid overflow.
The softplus identity is `max(x,0)+log(1+u)` and evaluates the
logarithmic correction via `z=u/(2+u)`, avoiding cancellation.
Extremal binary64 inputs use analytically bounded saturation or
subnormal rules. The fallback is deliberately correctness-first and may
be slower than ordinary libm; actual latency must be measured, not assumed.

The pre-existing, shared benchmark battery
`benchmarks/benchmark_backend_workload.hpp` now includes 6 extra
operation cases: sigmoid/softplus each with nearest, downward and
upward rounding, following the existing tanh benchmark convention. Both
`benchmark_compare_double_precision_backends` and `benchmark_floatmp`
run these operations without new benchmark executables.

**Tests:** `test_float_rounding` and `test_float_bounds` cover
symmetry, special values, directed output ordering, interval endpoints,
saturation, and extreme subnormal cases. CMake/CTest build and CI evidence
remain pending until a completed run validates the revision. Do not
treat a benchmark result as a numerical correctness certificate.

## Journal scope and chronology

The following historical sections were moved here from
`floatmp_design.md` without changing their technical content:
the 17 October FloatDP-related benchmark maintenance,
the D123 FloatDP exact-binary64 test-construction fix,
the 25 October independent certified transcendental kernel,
and all optimization interventions **D1–D6** with their measured
follow-ups. Their original identifiers, dates, verification caveats
and per-operation benchmark measurements are retained.
Historical descriptions of shared limb multiplication or
`BigUnsigned` in the FloatDP implementation record its *former*
state; D1/D2 supersede that runtime dependency.

The `FloatMP` M148 and M148.2 changes are deliberately retained in
[`floatmp_design.md`](floatmp_design.md). Any results comparing
the two backends are preserved here when they measure a FloatDP
optimization; shared benchmark infrastructure and FloatMP-only
algorithm changes remain in the FloatMP journal.

## FloatDP benchmark: omit redundant ALL row (17 October 2026)

The FloatMP/FloatDP benchmark is limited to binary64/53-bit precision, so its `53 bits` summary
already represents every one of the 27 operation ratios. Remove the redundant `ALL` summary row
**only** from `benchmark_compare_double_precision_backends.cpp`. Retain the aggregated slowdown
accumulator for `--max-slowdown` validation and keep all 27 timing rows, CLI flags and the
1000-iteration/11-sample defaults unchanged. This is an output-only change; no numerical backend,
operation or measurement method is modified.

## FloatDP certified transcendental decoupling (25 October 2026)

**Architecture correction.** The binary64 `FloatDP` transcendental fast path must not construct
`FloatMP` values or initialize its coefficient cache through the `FloatMP` transcendental
engine. The two public floating-point specializations may share exact low-level integer primitives,
but one floating-point type must not be used as the implementation substrate of the other.

`FloatDP` now owns a binary64-specific near-half fixed-point kernel in `src/floatdp.cpp`.
Its centers are outward dyadic enclosures at scale `2^-85`, derived from the repository's
independently generated exact transcendental oracle data. Runtime evaluation uses only binary64 bit
decomposition, two-limb fixed-point coefficients, the shared `BigUnsigned::mul_into` primitive,
explicit remainder/error margins, and final binary64 rounding. No `FloatMP` object, precision tag,
adaptive `FloatMP` series, or `FloatMPShortTranscendentals` cache is involved.

The centered derivatives use exact identities where possible: `tan' = 1+tan^2`,
`atan' = 4/5`, `asin' = -acos' = 2/sqrt(3)`, and `tanh' = 1-tanh^2`.
At binary64 precision this reproduces the original `53+32=85` certification scale and its `|delta| <= 2^-43` centered window. The fast path is accepted only when the lower and upper certified fixed-point endpoints round to
the same binary64 value in the requested rounding mode; otherwise evaluation falls back to the
existing general `FloatDP` implementation.

**Verification before integration.** A direct simulation of the candidate fixed-point kernel against
all versioned 53-bit independent oracle rows for `sin`, `cos`, `tan`, `atan`, `asin`,
`acos`, `tanh`, centered `exp`, and centered `log` produced 289 fast-path decisions with
zero mismatches. Rows outside the certified near-half window, or whose enclosure did not decide a
unique rounded result, remained on the fallback path. Repository CI, especially MSVC Debug, is the
integration gate; no performance result is inferred until those jobs complete.


## D1 — FloatDP native fixed-point correction without BigUnsigned multiplication (29 October 2026)

**Naming policy and incremental plan.** Optimization interventions
after M148 are numbered D1, D2, D3, etc. The user requests that
three proposed FloatDP changes be **implemented and benchmarked one
at a time** and that FloatDP ultimately use **no BigUnsigned**.
D1 changes only multiplication for the near-half fixed-point
correction; D2 will replace the remaining BigUnsigned calls for
applying an endpoint displacement; D3 will replace the final
std::ldexp-based conversion with direct IEEE-754 binary64 bit
assembly. No D2 or D3 implementation is included in this commit,
so latency changes can be attributed to a single local operation.

**D1 scope and invariant.** In src/floatdp.cpp,
floatdp_correction previously called BigUnsigned::mul_into on
a 2-limb derivative bound and a 1-limb exact offset. The existing
compile-time certificate proves the slope is <2^87, the offset
is <=2^11, and the input denominator shift is 53 or 54. Replace
the generic multiplication call with native unsigned 64-bit
arithmetic on two 32-bit partial products of the lower word
plus the derivative's upper word and carry:
bottom=(slope.low&0xffffffff)*offset;
top=(slope.low>>32)*offset+(bottom>>32);
low=(top<<32)|(bottom&0xffffffff);
high=slope.high*offset+(top>>32).
Here low/high are the exact low 128 product bits; by the
certificate the product has fewer than 98 significant bits and
there is no missing third limb. The same exact right shift,
discarded-bit test, and optional outward increment are preserved.
This is strictly integer arithmetic, needs neither a compiler
128-bit extension nor an additional library, and is portable
across GCC, Clang/AppleClang and MSVC.

**Independent arithmetic verification.** An isolated C++20
differential program using boost::multiprecision::cpp_int as
an independent exact full-product oracle completed **614,700**
floor/ceil correction comparisons with GCC and separately
**614,700** with Clang, with zero mismatches. Cases cover
shift=53 and 54, offsets 0..2048, randomized bounded slopes,
zero/highest coefficient words, all-one lower words, exact
products and nonzero discarded remainders. These checks
were run independently of the numeric repository; they do
not constitute a complete build, CI pass, or timing result.

**Regression extension.** The existing frozen
FloatDP/FloatMP shared transcendental golden-oracle checks
now additionally compare IEEE-754 encoded bits of the
actual FloatDP result with the exact dyadic oracle's binary64
encoding, not only Rational value equality. Current floating
rounding mode preservation remains checked. No changes to
oracle source data, certified windows, coefficient tables,
or comparison benchmark.

**Temporary BigUnsigned usage.** D1 does *not* yet remove the
BigUnsigned include or its use inside floatdp_endpoint and
floatdp_round_fixed; those belong to D2. D1 removes only the
hot-path multiplication dependency in order to preserve
one-change-at-a-time performance attribution. The requirement
that FloatDP have **no BigUnsigned** is an explicit acceptance
criterion for completion of D2; D3 is independent of that
cleanup. Until then, the file still uses BigUnsigned.

**Performance gate and future work.** Baseline for D1 is the
user's post-M148 53-bit paired run: FloatMP/FloatDP total_time
0.947x, geomean 1.273x, worst 8.098x. Independently sum
FloatDP transcendental medians and compare to 479.018 ns.
Rerun identical 53-bit inputs, 20,000 iterations and 31 samples
on the same machine; do not infer a speedup from compilation or
the mathematical proof. Run the full FloatDP source-keyed
oracles, Unix/Windows/MSVC, Sanitizers and Coverage before
regarding D1 as validated. D2 and D3 must only be implemented
after observing the D1 benchmark independently.


### D1.1 — user-measured p=53 benchmark after D1 (29 October 2026)

The user supplied a complete same-configuration 53-bit benchmark
(20,000 iterations, 31 samples, 56 paired operations). After D1:
**FloatMP/FloatDP total_time=1.106x**, **geomean=1.651x**,
**worst=8.105x** (fma_nearest). Previous post-M148, pre-D1
measurement: total_time=0.947x, geomean=1.273x, worst=8.098x.
The FloatMP measurements themselves stayed broadly similar, but
the FloatDP certified transcendental operations became much faster.
Summing the 27 separately measured FloatDP transcendental medians
(exp/log/sin/cos/tan/tanh/atan/asin/acos in nearest/down/up) gives
**305.266 ns after D1**, down from **479.018 ns pre-D1**
(36.27% lower). Summing the 18 directed (down/up) entries gives
**137.645 ns after D1** versus **257.387 ns pre-D1**
(46.52% lower). Representative paired FloatDP timings:
exp_down 13.994 -> 7.765 ns; log_down 13.140 -> 6.860 ns;
sin_down 14.558 -> 8.035 ns; cos_down 14.281 -> 7.223 ns;
tan_down 14.562 -> 8.012 ns; atan_down 14.850 -> 7.996 ns.
These are per-operation medians supplied by the user, not
internally executed or independently controlled runs. The
measured acceleration strongly supports continuing incremental
optimization; no claims of broad input-domain speedups beyond
the certified near-half kernel follow from the benchmark.

## D2 — FloatDP native certified endpoint arithmetic, no BigUnsigned (29 October 2026)

**Purpose and one-change isolation.** Following successful D1
measurements, replace only the remaining native-word endpoint
arithmetic in src/floatdp.cpp; retain the D1 slope multiplication,
D1 exact-binary64 oracle checks, the 85-bit fixed-point scale,
the 53/54-bit denominator restrictions, and all compile-time
center-certification conditions. Leave the final
std::ldexp-based double construction UNCHANGED for the separate
D3 experiment. No unrelated FloatMP or benchmark modifications.

**Before D2.** floatdp_endpoint took a FloatDPFixed85 center
(two 64-bit words), created a two-element BigUnsigned::Limb
array, applied one signed displacement with BigUnsigned::add_into
or sub_into, and returned another two-word array. The rounder
floatdp_round_fixed consumed that array. This occurred once
per certified transcendental call. It did not require arbitrary
precision, because D1 and the existing exhaustive consteval
certificates already bound the center and correction to <128 bits.

**After D2.** floatdp_endpoint now returns the existing plain
FloatDPFixed85 struct and applies a signed one-word correction
via portable uint64_t addition/subtraction, comparing the
original/new low words to propagate a 0/1 carry or borrow to
the high word. Absolute displacement is computed with unsigned
modular subtraction to handle even INT64_MIN without signed
overflow. The existing exact compile-time 85-bit certificate
guarantees that actual supported arguments cannot overflow or
underflow the full two-word positive endpoint. The rounder
accesses magnitude.low and magnitude.high instead of array
indices, with its bit extraction, mode-dependent rounding,
ldexp scaling and sign unchanged. Remove the now-unused
numeric/big_unsigned.hpp and <array> includes. The text
BigUnsigned does not appear anywhere in src/floatdp.cpp as
of this change: this completes the stated no-BigUnsigned
requirement for the concrete FloatDP implementation file.
The shared independent frozen oracles, 56-operation benchmark
and compiler-time center proofs are unchanged.

**Correctness checks.** Add five compile-time static_asserts
in src/floatdp.cpp for carries, borrows and a zero resulting
low word. A standalone C++20 differential model compared
the portable two-word operation against the full signed
cpp_int result for **900,000** randomized and adversarial
in-range endpoint/displacement cases with GCC 14.2 and
**900,000** with Clang; no mismatches. Samples included
zero/all-one/high-bit lower words, positive and negative
displacements, boundary carries/borrows and INT64_MIN
subtraction. This verifies the mathematical kernel in
isolation, not the repository's compilation or CI. The
frozen FloatDP transcendental bitwise-oracle checks added
in D1 remain active. CI, the full tests, MSVC and a user
same-machine benchmark are still required.

**D2 performance baseline.** Use D1's independently measured
FloatDP p=53 transcendental sums: 305.266 ns for all 27
medians, and 137.645 ns for the 18 directed operations.
The paired FloatMP/FloatDP total_time ratio is 1.106x,
geomean 1.651x. Assess absolute FloatDP operation latency
and relative paired results after D2, including changes
outside the nine near-half kernels. Do not attribute
small global changes to this patch without controlled
repeated measurements.

**Next: D3, intentionally NOT in D2.** Once D2 performance
is measured, construct the normal IEEE-754 double directly
using std::bit_cast of the exponent/sign/fraction fields,
under the existing strict compile-time no-carry/no-tie
certificate. Compare output bit patterns against frozen
binary64 source-keyed oracles; retain all other floating-point
operations in FloatDP unchanged.


### D2.1 — user-measured 53-bit performance after D2 (29 October 2026)

A new user-supplied paired run at p=53, 20,000 iterations and
31 samples for 56 operations gives **FloatMP/FloatDP
total_time=1.183x**, **geomean=1.949x**, **worst=8.105x**
(fma_nearest); the previous D1 run reported 1.106x,
1.651x and 8.105x. The FloatMP medians were essentially
unchanged on this pair of runs. The 27 FloatDP transcendental
nearest/down/up medians sum to **246.292 ns after D2**,
compared with **305.266 ns after D1** (19.32% lower). Their
18 directed/down-up medians sum to **94.852 ns after D2**,
versus **137.645 ns after D1** (31.09% lower). Representative
FloatDP downward values in ns, D1 -> D2:
exp 7.765 -> 6.579; log 6.860 -> 4.281;
sin 8.035 -> 5.254; cos 7.223 -> 4.771;
tan 8.012 -> 5.473; atan 7.996 -> 5.438.
This is a user measurement on the actual benchmark workload,
not a local CI/build result. The stable FloatMP timings and
the consistent FloatDP improvements across modes support
D2's intended optimization, without proving improvements for
arbitrary transcendental argument ranges.

## D3 — IEEE-754 bitwise FloatDP result construction (29 October 2026)

**Scope and sequencing.** After D1's fixed-point multiplication
and D2's exact two-word endpoint arithmetic, the only requested
remaining intervention is constructing the certified near-half
FloatDP transcendental result directly as its binary64 encoding.
This patch does NOT change D1 or D2, the center tables, compile-
time certificates, input decoder, exact endpoint displacements,
retained-significand calculation, any rounding decisions, or
the public FloatDP APIs. It changes only the final conversion
in floatdp_round_fixed, formerly a double conversion followed
by std::ldexp and application of the sign.

**Correctness argument.** The exhaustive consteval proofs
floatdp_verify_certificates cover *every binary64 input*
inside the certified near-half 53/54 denominator window for
the nine supported transcendental operations and both signs.
For all such inputs, the rounded magnitude has a normalized
53-bit significand, never reaches an exact halfway case,
never carries beyond 53 bits, and has a finite normal
binary64 exponent. In this kernel the fixed-point scale is
B=85; width is within [84,87], giving the unbiased output
exponent 'highest=width-1-B' within [-2,+1]. Conversion
of any 53-bit unsigned significand to double is exact,
and scaling by 2^(highest-52) is exact throughout this
normal exponent range. Constructing the binary64 bit
pattern with sign bit 63, biased exponent (highest+1023)
in bits 62..52 and the low 52 significand bits is therefore
mathematically and bitwise identical to the previous
std::ldexp(static_cast<double>(retained),highest-52).
This holds in every ambient rounding mode and preserves
negative results. Any input outside the certified window
still uses the existing non-certified fallback, unchanged.

**Implementation.** Introduce one internal constexpr
floatdp_normal_bits(bool,int,uint64_t) mapper. Ensure the
platform has IEEE-754 binary64 via static_assert of the
standard double properties. Add constexpr asserts for
the exact encodings of +1.0, -0.5, +0.375 and +2.5,
covering sign, fractional significand and exponent limits.
Call std::bit_cast<double>(floatdp_normal_bits(...)) in
the last step of floatdp_round_fixed. Do NOT replace
the separate FloatDP(TwoExp) constructor's use of ldexp:
that API supports a different argument domain and is
outside this single-change D3 optimization. D3 introduces
no BigUnsigned; D2's no-BigUnsigned invariant stays true.

**Independent validation.** An isolated C++20 test using
-O2 -Wall -Wextra -Werror -frounding-math compared the
former ldexp output (including negative sign) against
the new integer encoding bit-for-bit for 4,000,000
random, normalized, non-overflowing 53-bit significands
covering width=84,85,86,87 and both output signs in
each of the four ambient hardware rounding modes.
All **4,000,000 cases passed on GCC 14.2** and all
**4,000,000 on Clang 17**, with four constexpr encoded
reference-value assertions. This is a standalone
bit-identity check of the conversion, NOT the entire
Numeric repository build, platform CI or a timing result.
The existing D1 source-keyed frozen FloatDP oracles now
also verify exact output bit patterns and remain unchanged.

**Release gate.** After committing, benchmark D3 alone
with the user's p=53, 20,000-iteration/31-sample paired
setup. D2 baselines: FloatDP sum of 27 transcendental
medians 246.292 ns; 18 directed transcendental medians
94.852 ns; paired total_time 1.183x, geomean 1.949x.
Compare individual operation absolute latencies rather
than inferring a gain from the ratio alone. Confirm
bitwise frozen-oracle checks, full source tests,
Windows/MSVC, GCC/Clang/AppleClang, Sanitizers and
Coverage. Do not claim any D3 speedup or integrated CI
status until those measurements and checks are available.

**Next work is separate from D3.** If more improvements
are desired, scope new D4 work only after observing
D3's isolated benchmark. In particular avoid adding
multiprecision facilities to the FloatDP centered
kernel or changing the strong consteval certification
without corresponding exhaustive independent tests.


### D3.1 — user-measured p=53 performance after D3 (29 October 2026)

The user supplied the paired 56-operation benchmark at 53-bit precision
with 20,000 iterations and 31 samples after D3, the IEEE-754
bit-assembly optimization. FloatMP/FloatDP **total_time=1.188x**,
**geomean=2.033x**, and **worst=8.056x** (fma_nearest). The
preceding D2 run measured 1.183x, 1.949x and 8.105x. The very small
change in total_time is not strong evidence of a change in aggregate
performance; per-operation measurements show a more informative
pattern. The FloatMP timings remain broadly stable.

For the nine transcendental functions in the comparison benchmark
(exp, log, sin, cos, tan, tanh, atan, asin, acos), the unweighted
sum of all 27 FloatDP per-operation medians changed from
**246.292 ns (D2)** to **234.770 ns (D3)**, a reduction of
**11.522 ns / 4.68%**. For the 18 directed (downward/upward)
entries, the sum changed from **94.852 ns (D2)** to
**85.397 ns (D3)**, a reduction of **9.455 ns / 9.97%**.
Nearest-mode entries collectively changed from 151.440 ns to
149.373 ns (approximately 1.36% lower). These are sums of
independent median measurements, not measured sequential elapsed time.

Representative individual FloatDP downward measurements (ns),
D2 -> D3:
* exp: 6.579 -> 6.419 (2.4% lower);
* log: 4.281 -> 3.265 (23.7% lower);
* sin: 5.254 -> 4.379 (16.7% lower);
* cos: 4.771 -> 4.258 (10.8% lower);
* tan: 5.473 -> 4.871 (11.0% lower);
* tanh: 5.331 -> 4.804 (9.9% lower);
* atan: 5.438 -> 4.708 (13.4% lower);
* asin: 5.252 -> 4.460 (15.1% lower);
* acos: 5.450 -> 5.169 (5.2% lower).

The results are consistent with removing std::ldexp and integer-to-double
conversion from the certified short path, but do not constitute an
isolated instruction-level causal proof. They reflect one
user-supplied run per version, without cross-run variance or
interleaved A/B trials. D1, D2 and D3 together reduced the
27-operation FloatDP transcendental median sum from
**479.018 ns after M148 (before D1)** to **234.770 ns after D3**
(about 51.0% lower), and the 18 directed median sum from
**257.387 ns to 85.397 ns** (about 66.8% lower). Over that sequence
the paired FloatMP/FloatDP total_time ratio moved from 0.947x
to 1.188x. These comparisons use the actual fixed
near-half-heavy benchmark pool, not arbitrary input distributions.

**Final D1–D3 scope statement.** The three agreed incremental
optimizations are complete and independently benchmarked by the user.
src/floatdp.cpp contains no BigUnsigned dependency. Its certified
near-half path now uses portable native-word multiplication (D1),
portable native-word endpoint carry/borrow (D2), and IEEE-754
binary64 bit assembly (D3), preserving all static consteval
certificates. No D4 implementation is authorized or included by
this benchmark entry. Full repository builds, independent frozen
oracle execution, Windows/MSVC checks, sanitizers, coverage and
additional controlled host repetitions remain outstanding as
verification tasks; nothing here asserts those tests were executed.


## D4 — correctly rounded native binary64 square root (29 October 2026)

**User observation and optimization target.** The post-D3 user benchmark
at 53 bits (20,000 iterations, 31 samples, 56 paired operations) reports
FloatDP sqrt_down=95.900 ns and sqrt_up=96.781 ns, whereas FloatMP
takes 25.873 ns and 37.644 ns, respectively. The corresponding
FloatDP/FloatMP latency ratios are about 3.71x (down) and 2.57x (up).
FloatDP sqrt_nearest=27.158 ns; FloatMP sqrt_nearest=34.560 ns.
The entire post-D3 FloatMP/FloatDP benchmark reported total_time
1.188x, geomean 2.033x and worst 8.056x (fma_nearest).
The aim of D4 is to remove a demonstrably expensive, obsolete
binary64 square-root algorithm; improvements are to be established
in a new user benchmark, not assumed from this analysis.

**Root-cause analysis.** The explicit FloatDP sqrt(mode,x) adapter in
include/numeric/floatdp.hpp calls _apply_rnd(&sqrt_rnd,mode,x), which
uses RoundingSession<FloatDP> to set and restore the requested hardware
rounding mode. src/double.cpp::sqrt_rnd previously implemented square
root via frexp normalization, an unbounded Newton iteration involving
division and averaging until two consecutive approximations compared
equal, and ldexp reconstruction. The repeated division operations
make it costly, especially under directed rounding; the equality
termination also does not itself provide a proof of a correctly
rounded IEEE-754 result. This is not the certified transcendental
path improved in D1--D3; it is an independent primitive.

**D4 implementation.** Keep the existing NaN forwarding and the
nonnegative-domain precondition. Replace only the Newton/frexp/ldexp
body of src/double.cpp::sqrt_rnd with std::sqrt(x). Under the
repository's strict floating-point compiler policy, CMake applies
-frounding-math to GNU/Clang/AppleClang and /fp:strict to MSVC.
On IEC-60559-conforming implementations, the hardware/native
sqrt operation rounds to the ambient rounding direction, which
_apply_rnd has already selected. The existing special-value path
remains, and native sqrt preserves the sign of negative zero
(previously the x==0 branch returned +0 for both signs).
Explicit FloatDP mode selection and restoration remain unchanged.
No BigUnsigned dependency is added to FloatDP; neither D1--D3
nor any 53--64-bit FloatMP kernel is modified.

**Correctness tests added to Numeric.** Extend the existing
test_float_rounding.cpp arithmetic regression with
DoublePrecision-only exact Rational checks over sqrt(2), sqrt(3),
exact squares, powers and adjacent binade endpoints, smallest
subnormal, smallest normal and largest finite binary64. For
each test input, verify directed lower/upper output squared
against the exact positive input; prove lower and upper outputs
are equal or adjacent binary64 values; verify toward-zero equals
downward; derive nearest output from the *exact rational squared
midpoint* and tie-to-even encoding. Verify preservation of the
ambient rounding mode after the four explicitly rounded calls,
negative-zero sign, positive infinity and NaN.

**Independent external arithmetic validation.** A standalone
C++20 differential test compiled and run with GNU GCC 14.2 and
Clang 17, -O2 -frounding-math -fno-fast-math, exercised 39,991
finite positive nonzero binary64 inputs per compiler, including
2,364 subnormals, exact squares, exponent extremes and values
near binade boundaries, for all four runtime rounding modes.
Exact dyadic decode and boost::multiprecision::cpp_int square
comparisons checked directed lower^2<=x<=upper^2 and adjacency.
Exact rational midpoint-squared comparisons tested nearest-even,
including the tie rule, independently of the candidate's
approximation. There were no mismatches on either compiler.
The test also checked std::sqrt(-0) sign and infinities/NaNs.
This is an independent host arithmetic check, NOT a compiled
build of the Numeric repository, not a macOS/Windows check,
and not a user timing measurement.

**Integration and release checks.** Run Numeric's complete
test suite, the new exact reference assertions, and tests
of CurrentRoundingMode and explicit FloatDP sqrt adapters
on Unix/AppleClang, GCC, Windows/MSVC and Sanitizers.
The result depends on conforming runtime rounding semantics:
validate compiler, libm, build flags and fenv interaction
on the target architecture. Reject any compiler/target pair
that uses an erroneously round-to-nearest-only sqrt despite
the explicit rounding mode. Preserve source-keyed golden
oracles and 100%-coverage behavior: do not adapt expected
answers merely to make tests pass. Compare p=53 sqrt_down,
sqrt_up and sqrt_nearest absolute timings to the D3 baselines
95.900, 96.781 and 27.158 ns; compare overall paired
total_time=1.188x and geomean=2.033x without attributing
other-operation noise to D4.

**Scope boundary.** This is D4 alone. Do not conflate the
native binary64 square root with FloatMP's integer sqrtrem
algorithm or D1--D3's certified centered transcendental
interventions. No D5 changes or new dependencies are included.


### D4.1 — user-provided p=53 results after D4 (29 October 2026)

The user supplied the 56-operation comparison benchmark after D4,
at p=53, 20,000 iterations and 31 samples. The measured
FloatMP/FloatDP ratio is **total_time=1.430x**,
**geomean=2.207x**, with worst=**11.385x**
for sqrt_nearest. The pre-D4 (post-D3) run reported
total_time=1.188x, geomean=2.033x and worst=8.056x
(fma_nearest). These metrics are sums and geometric means of
per-operation median latencies, not whole-program elapsed time.

The primary D4 target improved substantially, in ns:

| binary64 operation | pre-D4 | D4 | reduction |
| --- | ---: | ---: | ---: |
| sqrt_nearest | 27.158 | 3.140 | 88.4% |
| sqrt_down | 95.900 | 29.967 | 68.8% |
| sqrt_up | 96.781 | 30.369 | 68.6% |

The sum of the three FloatDP square-root medians decreased from
219.839 ns to 63.476 ns (approximately 71.1% lower). The
corresponding FloatMP measurements in this latest benchmark are
35.746 ns nearest, 25.627 ns downward, and 37.721 ns upward.
FloatDP's nearest square root is therefore about 11.385x faster
than FloatMP's; the worst reported FloatMP/FloatDP ratio now
occurs at this operation. The FloatMP square-root values and
the other FloatMP operations remained broadly stable.

**Interpretation and next bottleneck.** The native IEEE-754 sqrt
primitive has removed the Newton-loop overhead. Its
nearest-mode result now costs only about 3.140 ns, whereas
the directed modes still cost around 30 ns. Inspection of
include/numeric/floatdp.hpp confirms that sqrt(mode,x) goes
through _apply_rnd(&sqrt_rnd,mode,x), which constructs a
RoundingSession<FloatDP>, reads the ambient rounding mode,
sets the requested mode if different, and restores the
original mode on destruction. This also explains the
~30-ns directed arithmetic latencies visible for unrelated
FloatDP add/sub/mul/div/fma operations. Thus rounding-mode
save/set/restore is the leading **hypothesis** for the
remaining ~27-ns directed sqrt difference; this was not
confirmed by instruction-level profiling, and the hardware
rounding mode may already equal the requested mode in
other call patterns.

**Measurement caution.** Relative total_time changed
substantially but still reflects both backends and unrelated
run-to-run noise. The strong and targeted absolute square-root
improvement is the meaningful D4 result. To attribute the
remaining difference to fenv overhead, separately benchmark
native sqrt with CurrentRoundingMode in a single batched
RoundingSession and with per-operation save/set/restore,
using the same inputs. Any future D5 attempt that avoids
changing the hardware rounding mode must independently
prove correctly rounded directed results for all finite
normal/subnormal binary64 values, exact squares, tie cases,
signed zero and exceptional inputs. Do not assume a
round-to-nearest sqrt followed by nextafter is sufficient
without an exact comparison and underflow analysis.

**Status.** D4 was compiled and timed by the user to obtain
these values; this entry does not imply that GCC/Clang/MSVC
CI, the full independent source-keyed numeric oracle suite,
sanitizers, or coverage are passing. The preceding M148
GCC-13 -Werror=shadow repair remains a separate, unverified
CI fix. No D5 source modification is included in this
documentation-only update.


## D5 — enable certified nearest rounding for FloatDP log, tan and atan (29 October 2026)

**Observation and root cause.** The user-measured post-D4 FloatDP
p=53 benchmark (20,000 iterations, 31 samples, 56 operations)
reported:
- log_nearest=24.633 ns vs log_down=3.269 ns, log_up=3.398 ns;
- tan_nearest=40.606 ns vs tan_down=4.871 ns, tan_up=4.981 ns;
- atan_nearest=36.348 ns vs atan_down=4.704 ns, atan_up=4.754 ns.

These three nearest operations were *explicitly excluded* by the
initial guard in floatdp_certified_transcendental in
src/floatdp.cpp: even when their binary64 argument was in the
certified near-half window, nearest returned false and invoked
the much slower general transcendental implementation in
src/double.cpp. By contrast, the already certified directed
modes used the D1/D2/D3 all-native fast path. This is a path
selection discrepancy, not a consequence of an inherently
harder nearest-even rounding operation.

**Proof supporting the change.** Existing compile-time
floatdp_verify_certificates<Function>() static_asserts already
cover *all* near-half binary64 inputs admitted by the 53/54
denominator decoder, both input signs where defined, and all
nine supported transcendental centers. The exhaustive
certificate explicitly checks equality of truncated endpoints,
nonzero discarded remainder, no half-ULP ties for either
endpoint, and identical nearest-increment decisions. The
runtime floatdp_round_fixed already implements nearest
rounding by testing the exact half-bit, relying on the
compile-time proof to exclude ties. Thus the same
mathematical and binary64 enclosure already used for
downward/upward also certifies nearest for log, tangent and
arctangent. No new Taylor constants, tolerances, heuristic
thresholds or approximation algorithms are introduced.

**D5 source change.** Replace the initial five-function
allowlist for nearest with a deliberate exclusion of *only*
FloatDPTranscendental::exponential in nearest mode.
Consequently log, tan and atan now share the verified
certified near-half path with their directed modes and
with sin, cos, asin, acos and tanh nearest. Preserve the
original exponential-nearest exception as an independent
future candidate (no benchmark attribution mixing).
The log input sign check remains: negative x cannot use
log's positive-only near-half center. Out-of-window
arguments retain the unchanged fallback transcendental
implementations. The D1 fixed-point multiplication, D2
native endpoint arithmetic, D3 direct IEEE encoding,
D4 hardware sqrt, and all source-keyed oracle fixtures
remain untouched. No BigUnsigned dependency returns
to src/floatdp.cpp.

**Independent regression coverage.** In the existing
DoublePrecision golden-oracle verification block of
tests/test_float_rounding.cpp, switch the log, tan and
atan records from check_nearest=false to
check_nearest=true. The tests use the existing independently
generated FloatMP transcendental golden-oracle data and
verify both exact dyadic Rational value and complete
binary64 encoding, together with preservation of the
caller's active rounding mode. Leave the exp-nearest
oracle flag false to isolate D5. The existing exhaustive
consteval certificate tests remain active and unchanged.
Do not remove or weaken any independent-oracle checks.

**Benchmark gate.** The anticipated improvement is
specific to 53-bit inputs near one-half. Re-run the user's
unchanged 56-operation paired benchmark with 20,000
iterations and 31 samples. Compare FloatDP log_nearest,
tan_nearest and atan_nearest against 24.633, 40.606
and 36.348 ns, respectively; compare their directed
counterparts to detect any regressions and exp_nearest
to confirm it remains unchanged. Report FloatMP/FloatDP
total_time and geomean, but compare absolute per-operation
times as primary evidence of the intervention. No speedup,
full repository compile or CI success is asserted at
commit preparation. In particular, confirm the frozen
nearest golden oracles, GCC/Clang/AppleClang, MSVC,
sanitizers and coverage before considering this stable.

**Scope boundary.** D5 is only a removal of an unnecessary
nearest-mode fast-path exclusion for three operations.
Do not conflate it with the separate previously suggested
rounding-session optimization; that work remains
unimplemented and would require additional correctness
proofs for directed arithmetic.


## D6 — enable certified nearest for FloatDP exponential (29 October 2026)

**Scope and remaining exclusion.** After D5 allowed log, tan and atan
nearest into the short certified FloatDP transcendental kernel, the
initial guard in src/floatdp.cpp still excluded only
FloatDPTranscendental::exponential in ROUND_TO_NEAREST mode. The
same near-half fast path already served exp_down and exp_up. D6 removes
that last operation-specific nearest exclusion and leaves the
precisely bounded input decoder and general fallback untouched.
Consequently, *all nine existing certified operations* are now
eligible in nearest mode when their input lies inside the already
certified near-half window. This is not an extension to inputs
outside that window and does not alter unsupported domains.

**Correctness basis.** The existing consteval
floatdp_verify_certificates<FloatDPTranscendental::exponential>()
static_assert rigorously verifies every admitted binary64 input
in the two 53/54-denominator windows, both signs and the
rounding behavior of both error-bounded interval endpoints.
The proof includes nonzero discarded fractions, absence of
halfway cases, equality of retained significands and agreement
of the two endpoints' nearest increment decisions. The
D1/D2/D3 native-word fixed-point evaluator already supports
ROUND_TO_NEAREST via floatdp_round_fixed; only the dispatch
guard prevented its use. D6 changes no coefficients, derivative
bounds, rounding formula, binary64 encoding, input windows,
or special-case fallbacks. It introduces no BigUnsigned to
FloatDP. Outside the short certified domain, exp_nearest uses
the original general path unchanged.

**Independent regression coverage.** Switch the existing
independent source-keyed exp golden oracle invocation in
tests/test_float_rounding.cpp
(ARIADNE_FLOATMP_CENTERED_EXP_ORACLE_PATH, 568 rows)
from check_nearest=false to true. For the admitted
p=53 near-half arguments, the test already compares exact
dyadic Rational results, exact IEEE-754 binary64 encodings,
and the preservation of ambient rounding mode. This adds
coverage that was intentionally skipped for exp nearest
without regenerating, weakening or reinterpreting any
oracle fixture. The already-active consteval exhaustive
certificates remain unchanged.

**Baseline and measurement isolation.** In the latest
user-supplied D4 benchmark at 53 bits (20,000 iterations,
31 samples, 56 operations), FloatDP exp_nearest took
**22.935 ns** while exp_down and exp_up took respectively
**6.421 ns** and **6.544 ns**. The last reported paired
FloatMP/FloatDP total_time was **1.430x** and geomean
**2.207x**, but D5 was committed subsequently and its
own benchmark has not yet been supplied in this session.
Therefore those aggregate values are *pre-D5/pre-D6*
references, not a controlled baseline uniquely for D6.
A new run should compare absolute exp_nearest latency
against ~22.9 ns and the directed exp times against
~6.4–6.5 ns; additionally verify that log_nearest,
tan_nearest and atan_nearest exhibit the expected
D5 behavior. As D5 and D6 were not benchmarked in between,
a new global aggregate ratio measures the cumulative D5+D6
effect, not D6 alone.

**Verification status and release gates.** Checked the
source conditions and the presence of the unmodified
exponential static_assert, the original near-half
window restriction, the independent golden-oracle
harness, and absence of BigUnsigned from FloatDP.
This does *not* constitute an integrated Numeric build
or successful CI. Re-run GCC 13 strict -Wshadow/-Werror,
Clang/AppleClang, MSVC with strict floating point,
the complete independent binary64 oracle tests, all
modes and exceptional argument fallbacks, sanitizers,
and coverage checks. In particular avoid changing
the source-keyed fixtures or replacing the strong
consteval proof with benchmark-specific assumptions.

**Next work.** No F7 optimization is included. This
concludes the operation-specific nearest exclusions
of the existing FloatDP short transcendental certifier.


### D6.1 — user-measured combined D5/D6 nearest improvements (29 October 2026)

The user supplied the complete 56-operation FloatDP/FloatMP paired
benchmark at p=53 after both D5 and D6, using 20,000 iterations
and 31 samples. Relative FloatMP/FloatDP results:
**geomean=2.670x, total_time=1.761x, worst=11.054x**
(sqrt_nearest). The last user benchmark before D5 (after D4)
reported geomean=2.207x, total_time=1.430x and worst=11.385x
(sqrt_nearest). There is no intermediate measurement after
D5 but before D6, so the new global result includes both
changes and any concurrent benchmark-host variation.

Absolute FloatDP nearest latencies in nanoseconds, previous
post-D4 -> new post-D6, with reduction relative to the
earlier measured value:
- exp_nearest: 22.935 -> 6.815 ns (70.3% lower, D6 target).
- log_nearest: 24.633 -> 3.154 ns (87.2% lower, D5 target).
- tan_nearest: 40.606 -> 5.065 ns (87.5% lower, D5 target).
- atan_nearest: 36.348 -> 4.429 ns (87.8% lower, D5 target).

Their sum of four separate medians changed from **124.522 ns**
to **19.463 ns** (84.37% reduction); log/tan/atan alone
changed from **101.587 ns** to **12.648 ns** (87.55% reduction).
Those sums are not a contiguous combined benchmark duration,
but they provide a transparent absolute-latency comparison.
The corresponding directed operations in the new run remain
fast (exp_down/up 6.294/6.465 ns,
log_down/up 3.421/3.321 ns,
tan_down/up 4.754/4.717 ns,
atan_down/up 4.369/4.485 ns), broadly matching their
nearest-mode performance. This is strong workload-specific
evidence that D5/D6 removed the previous dispatch overhead.

**Important cross-run confounder.** Some operations not changed
by D5/D6 also shifted materially: for example FloatDP
construct_rational 37.175 -> 20.546 ns and copy 0.631 ->
0.417 ns, while FloatMP construct_rational moved 28.800 ->
30.065 ns. Changes of this scale can reflect a different
runtime machine, compiler, build, OS, thermal/frequency,
measurement setup, or other uncontrolled factors. Therefore
do NOT claim that the entire global total_time ratio change
from 1.430x to 1.761x is causally explained by D5/D6.
The four specifically targeted operations improved by much
larger, consistent factors and now have nearest latencies
comparable to their own directed modes in the *same run*.

**Verification and next step.** The user-supplied benchmark
is a timing result, not evidence of completed full test
execution, CI, independent source-keyed oracle success,
GCC/Clang/MSVC compatibility, or sanitizers/coverage.
Confirm all the nearest source-keyed oracles activated in
D5/D6, retain their existing rigorous compile-time fixed85
certificates and re-run the paired benchmark on a controlled
same-host/same-binary setup for final attribution. The
FloatDP near-half code still has no BigUnsigned usage.
No F7 optimization or changes to numeric sources are
included in this journal update.

## D7 — certified residual-directed FloatDP arithmetic (29 October 2026)

**Problem and frozen baseline.** The user-supplied 53-bit integrated
20,000-iteration/31-sample comparison after D6 measures (ns):

| operation | nearest | down | up |
| --- | ---: | ---: | ---: |
| add | 3.281 | 32.192 | 31.646 |
| sub | 3.285 | 31.348 | 31.492 |
| mul | 3.383 | 31.625 | 31.354 |
| div | 3.292 | 33.788 | 33.527 |
| fma | 3.381 | 31.352 | 30.433 |
| sqrt | 3.396 | 31.212 | 30.340 |
| pow7 | 5.548 | 41.702 | 42.604 |

The slowdown was not arithmetic complexity: the explicit-mode
FloatDP adapters previously constructed an RoundingSession per call,
including get/set/restore of the hardware fenv. The benchmark evaluates
one **independent public API call per measured operation**, so batching
or pre-setting the mode in the benchmark would change the workload
and is **not** a valid optimization of these results.

**Implementation.** Preserve all original session-backed adapters as
fallbacks, and preserve the exact nearest-mode public dispatch. For
upward/downward when the *ambient* hardware mode is nearest-even, try
a residual-certified direct binary64 operation without changing fenv:
- add/sub: Knuth's TwoSum error of the hardware nearest sum, with
  subtraction represented as addition of the negated operand.
- mul: exact product residual `fma(a,b,-rounded_product)`.
- div: exact sign of `fma(-rounded_quotient,denominator,numerator)`,
  reversed for a negative denominator.
- sqrt: exact sign of `fma(-rounded_root,rounded_root,radicand)`.
- fma: nearest fused result, compared against the separately rounded
  product-plus-addition; only when these nearest values agree is the
  combined exact residual `fma(a,b,-rounded_product)+TwoSumError(product,c)`
  used. Otherwise fall back to the native fused session (not multiply+add).
- pow: for positive finite bases and bounded nonnegative exponents,
  perform precisely the original per-multiplication directed repeated-
  squaring sequence, replacing each rounded multiplication with the
  certified residual path. Fallback restarts the original complete
  operation if any intermediate is outside the certification domain.

The sign of the exact residual selects either the nearest result or
its immediately adjacent binary64 neighbor in the requested direction.
The cutoff `2^-400` on relevant operands/intermediates guarantees any
nonzero residual of multiplication/division/FMA/sqrt has binary exponent
no lower than -904 (53-bit significands, at most two exact products),
avoiding the otherwise unsafe inference of exactness from an underflowed
zero residual. Add/sub uses exact TwoSum and requires a normal finite
sum. All exceptional cases, signed-zero cancellation, overflow,
subnormals not covered by the proof, ambient non-nearest fenv and
uncertifiable FMA cases delegate to the old hardware-rounded functions.
There is no change to public signatures, decimal or transcendental
kernels, FloatMP, test input corpus, or benchmark timing procedures.

**Differential checks.** A separate standalone C++20 harness, compiled
with GCC and Clang under `-O2 -frounding-math -fno-fast-math`, compared
directed nearest-residual candidates against actual FE_DOWNWARD/
FE_UPWARD reference operations, restoring RN between calls. Across
900,000 input/mode cases per operator (7 operators), including random
bit patterns, cancellation, exponent extremes, signed zero and special
values, *no mismatch occurred among the candidates accepted by the
proof gates*. This is 6.3 million inputs tested per compiler but does
**not** replace a built Numeric test or independent high-precision
oracle. `test_float_rounding` adds explicit public-vs-current-hardware
bitwise comparisons over deterministic edge/randomized inputs and
checks ambient-mode restoration, including the non-nearest fallback.

**Acceptance gates.** Build and execute the complete Numeric test
suite and source-keyed oracles on AppleClang ARM64, GCC/Clang x86-64
and MSVC with strict floating point; do not weaken a failing oracle.
Measure the unchanged 20,000x31 user benchmark on the same host.
Compare each of the 14 directed medians above in absolute nanoseconds;
watch nearest timings, all transcendental controls and rounding-mode
preservation. A new speedup is *not* claimed before this measured
regression and cross-platform CI. The retained fenv paths remain the
authoritative fallback on architectures with incompatible compiler
rounding/FMA behavior.


## D8 — faster directed FMA residual and exact pow loop cleanup (29 October 2026)

**User measurement after D7.** At 53 bits, 20,000 iterations and 31
samples on the user's host: FloatDP `fma_down/up` = 12.079/11.571 ns,
`pow7_down/up` = 9.069/18.227 ns. Previous pre-D7 values were
31.352/30.433 and 41.702/42.604 ns respectively. Other FloatDP
arithmetic is now near 4–7 ns, so these two groups are the next targets.
Nearest, transcendental and FloatMP code and the frozen workload are
controls, not targets of D8.

**FMA mathematical contract.** Let `r=RN(a*b+c)` (one fused result).
If `r` and `c` have the same strict sign and their magnitudes are
within a factor of two, Sterbenz's lemma guarantees that `c-r` is
an *exact* floating-point subtraction. The correctly rounded
`fma(a,b,c-r)` then preserves the sign of the exact residual
`a*b+c-r`, provided any nonzero residual remains representable.
D7's existing 2^-400 gates on `a,b,c,r` ensure nonzero residual
magnitude cannot fall below the representable subnormal threshold.
Therefore returning `r` or its adjacent binary64 neighbor based
on that residual's sign provides the requested directed result with
no hardware rounding-mode switch. Where the Sterbenz condition is
not satisfied, retain D7's exact product error + TwoSum error
certification, then the original hardware mode session on an
uncertifiable input. Do not substitute multiply-plus-add for FMA,
weaken signed-zero handling, or assume the Sterbenz criterion on
opposite signs or zero.

**Power.** The D7 certified repeated-squaring loop multiplied its
initial accumulator by exact 1.0 and calculated one final unused
square. Elide only those mathematical no-ops; preserve the ordering
and results of every consequential directed multiplication, the
same >16 exponent fallback, and all domain/fenv gates. For exponent
zero the result remains exactly 1. If any step is uncertifiable,
restart through the unchanged original `pow_rnd` adapter.

**Independent validation.** An isolated C++20 differential probe,
compiled under `-O2 -frounding-math -fno-fast-math
-ffp-contract=off`, ran the Sterbenz FMA fast path on GCC and
Clang against native FE_UPWARD/FE_DOWNWARD FMA: 4,000,000 source
triples, over 3,097,000 accepted mode/case combinations per
compiler, zero mismatches. It accepted all 32 source inputs of
the frozen FMA benchmark. Another isolated differential probe
tested the optimized directed pow loop, random exponents 0..16
and positive IEEE-754 boundary/random values: over 619,000
accepted mode/case combinations per compiler, zero mismatches.
These probes are finite tests, not full Numeric CTest, native
AppleClang/MSVC verification, or proof of a speedup.

**Acceptance.** Preserve the existing test_float_rounding public-vs-
hardware bitwise comparisons, all 20 CTests and golden oracles.
Require cross-platform strict-fenv CI and an unchanged same-host
20,000x31 run, specifically checking both FMA and pow7 directed
absolute ns (including the anomalous pow7_up), plus unaffected
nearest and transcendental controls. No D8 timing improvement is
claimed before that measurement.


## D9 — allocation-free small Rational to FloatDP construction (29 October 2026)

**Measured starting point.** User-host 53-bit benchmark, 20,000
iterations and 31 samples after D8: `construct_rational` =
35.702 ns on ARM64 and 53.225 ns on x86-64. The hosts differ, so
these absolute times must not be interpreted as an architecture-only
comparison.

**Root cause.** The old constructor invokes `Rational::get_d()`,
which truncates the exact fraction, creates a new `Rational` from
that binary64 value, compares it with the source rational and
temporarily changes the hardware rounding mode for a possible ULP
correction. That work is unnecessary for canonical numerator and
denominator magnitudes each occupying one 64-bit limb.

**Implementation.** D9 borrows the canonical numerator and denominator
without copying. Compute the exact binary exponent by word bit lengths
and one 128-bit comparison, shift either operand to obtain the 53-bit
integer significand using exact unsigned 128-bit integer division and
its remainder, and increment once only if directed rounding is
requested away from zero and the remainder is nonzero. This uses no
floating-point estimate, temporary Rational object or hardware fenv
changes. The 64-bit/64-bit ratio is always normal binary64 (exponent
between -63 and +63); all scaled operands fit in 128 bits. On x86-64
with GCC/Clang, the common 128/64 division uses a single DIVQ for
both quotient and remainder; all other supported GNU/Clang
architectures use unsigned 128-bit arithmetic. Portable/MSVC and
large/special/zero rationals retain the previous general path.
The inexact nearest and toward-zero behavior is deliberately
unchanged: the previous Rational conversion truncates in those modes;
this optimization must not silently change that contract.

**Independent sanity check.** A standalone C++20 GCC and Clang probe,
under `-O3 -frounding-math -fno-fast-math -ffp-contract=off`, compared
the exact integer division method with independently certified
floating-division estimates on six million randomized 64-bit ratios,
in both directed modes and under all four ambient rounding modes:
no mismatches. On the available x86-64 host, a standalone 32-input
microbenchmark measured approximate GCC medians 10.3 ns for the
128-bit division method and 19.7 ns for the estimate-and-certificate
alternative (Clang 14.4 vs 20.4 ns). These are not measurements of
the Numeric public constructor, nor the user's host.

**Regression and acceptance.** Add public constructor edge tests
for signs, dense one-limb 64-bit boundaries and all four ambient
and requested rounding modes. The exact rational comparisons test
the direction of the output and preservation of the caller's fenv.
Keep the unchanged source-keyed 32-rational benchmark and all existing
rounding test oracles. Require full Unix, Windows, Sanitizers and
Coverage CI and the same-host user benchmark before claiming an
end-to-end FloatDP performance improvement.


## D10 — remove nextafter overhead in certified binary64 rounding (29 October 2026)

**User benchmark.** At 53 bits (20,000 iterations, 31 samples),
the post-D9 ARM64 results for `pow7_down/up` were 7.706/15.706 ns;
on x86-64 they were 18.488/39.940 ns. Thus upward is about twice
as expensive as downward, not vice versa.

**Root cause from exact source input reconstruction.** The shared
benchmark uses the 32 rational inputs
`(2^53+13+2*i)/(2^54+17+3*i)`. The FloatDP constructor returns
their binary64 truncation in the requested nearest mode (the existing
historical conversion contract). With these inputs D8's directed
pow7 kernel uses four necessary multiplications per input. Their
nearest-product residuals require an adjacent-value correction in
128 of 128 UP multiplications and zero of 128 DOWN multiplications.
The D7/D8 certified `adjusted()` helper invokes `std::nextafter`
for each such correction, giving the UP path four library calls
versus none for DOWN.

**Implementation.** Every caller of `adjusted()` already certifies
that the nearest binary64 result is finite and normal. For these
values, the adjacent IEEE-754 binary64 encoding is obtained by a
single integer increment/decrement of its 64-bit bit pattern,
reversing the direction for negative values. Replacing the
`std::nextafter` call with `std::bit_cast<std::uint64_t>` plus
this one-word arithmetic preserves the exact neighbor, including
normal exponent crossings, normal/subnormal transitions and finite
overflow to infinity. Signed zero and NaN never reach this
adjustment because the normal-result certification excludes them.
The residual-sign comparisons, fallback to original fenv arithmetic,
multiply sequencing and all public contracts are unchanged.
The shared helper can also improve other certified directed
operations.

**Independent validation.** A standalone strict-FP C++20 test on an
x86-64 host compiled under GCC and Clang with
`-O3 -frounding-math -fno-fast-math -ffp-contract=off
-Wall -Wextra -Wpedantic -Wshadow -Werror` compared the direct
adjacent encoding bit-for-bit against `std::nextafter` for
2,997,086 finite normal values per compiler, including signed
exponent boundaries: zero mismatches. All 32 pow7 inputs produced
bitwise identical results with both implementations. Isolated
pow7 UP median times changed from 33.2 to 15.2 ns (GCC) and
31.3 to 14.1 ns (Clang), versus DOWN near 14-16 ns. These
are *not* integrated Numeric or user-host timing claims.

**Integrated verification gates.** Extend
`test_float_rounding::test_directed_residuals` with the same
32 benchmark input fractions and compare public directed pow7
bitwise with the original `CurrentRoundingMode` hardware
arithmetic, also checking ambient-mode restoration. Preserve all
existing oracles and every benchmark input, operation and timing
setting. Require complete Unix, Windows, Coverage and Sanitizers
CI followed by same-host 20,000x31 user benchmark measurements.


## D11 — runtime-selected native FMA3 kernels on x86-64 (29 October 2026)

**Post-D10 measurements from user (ns, 20,000 iterations / 31 samples).**
The directed FloatDP operations remain more expensive on x86-64
than their corresponding nearest operations. At 53 bits:

| operation | nearest | down | up |
| --- | ---: | ---: | ---: |
| mul | 4.862 | 10.828 | 10.523 |
| div | 4.909 | 15.050 | 10.680 |
| fma | 6.835 | 14.536 | 14.605 |
| pow7 | 6.161 | 18.043 | 19.379 |

These are x86-64 measurements; the ARM64 profile is not a paired
same-machine baseline. The remaining directed overhead cannot be
ascribed to the numerical operation alone: D7-D10's certified
residual approach calls `std::fma` one or more times per operation.

**Verified x86-64 code-generation bottleneck.** An isolated
GCC/Clang compilation at `-O3 -frounding-math -fno-fast-math
-ffp-contract=off` with generic x86-64 target emitted
`call fma@PLT` for `std::fma`, rather than a fused FMA3
instruction. A function marked `__attribute__((target("fma")))`
and using `__builtin_fma` instead emitted a native scalar
`vfmadd*sd` instruction. Merely wrapping the individual
`std::fma` calls with an architecture dispatcher was not
consistently faster; call overhead needs to be amortized.

**Implementation.** Keep the four original portable certified
kernels and fallback rounding sessions completely intact.
On GNU/Clang x86-64 only, add individually FMA3-targeted copies
of the complete `mul`, `div`, `fma` and bounded `pow`
kernels. They retain all numerical gates, residual signs,
adjacent-ULP adjustments, D8 Sterbenz certification, exact
fallback conditions and D10 repeated-squaring order; only their
`std::fma` primitives change to `__builtin_fma`.
A cached `__builtin_cpu_supports("fma")` check selects the
FMA3 version once per public operation; for a build already
compiled with `__FMA__`, no runtime detection is necessary.
On x86 systems without FMA3, and on ARM64, MSVC or other
targets, the original portable path is retained. No project-wide
`-mfma` option or minimum CPU requirement is introduced.
The benchmark, input generator and its timing procedure are
untouched. This change does not target FloatMP.

**Independent checks before integration.** A standalone
strict-floating-point C++20 differential executable compiled
on x86-64 under GCC and Clang, with `-Wshadow -Werror`,
compared the original kernels against their native-FMA3
counterparts for 1,500,000 generated operand triples in both
directions per compiler. There were zero differences in
accepted/fallback outcomes or the exact bits of accepted
results for all four kernels. A separate check compared direct
FMA3 and libc `std::fma` on 800,000 inputs under each of four
ambient rounding modes per compiler: zero differing results.
An isolated 32-input 20,000-iteration microbenchmark of
complete operation kernels gave local improvements of
approximately 1.3-1.7x for mul/div/fma and 1.6-2.4x for pow7
(depending on compiler/direction). These are **not** user-host
or integrated Numeric performance measurements.

**Integrated regression/acceptance.** Extend the D10 exact
benchmark-input regression to exercise the original 32
`FloatDP` operand pairs for `mul`, `div` and `fma`
alongside `pow7`, each compared bit-for-bit against the
`CurrentRoundingMode` hardware path with ambient mode
restoration checks. Preserve existing 20 CTests, original
oracle expectations and the x86-64 non-FMA3 fallback.
Require all Unix/Windows/Coverage/Sanitizers workflows to
pass, and compare unchanged 53-bit 20,000x31 benchmark
medians on the user's x86-64 and ARM64 hardware before
attributing real speedups.


## D12 — inline FMA3 arithmetic without out-of-line kernel calls (29 October 2026)

**User D10 versus D11 x86-64 data (20,000 iterations, 31 samples).**
D11 improved `pow7_down/up` from 18.043/19.379 ns to
13.254/13.918 ns and `div_down` from 15.050 to 12.222 ns.
However, `mul_down/up` regressed from 10.828/10.523 ns to
12.816/12.607 ns, and `div_up` moved 10.680 -> 11.438 ns.
FMA directed only improved from 14.536/14.605 to 14.212/13.594 ns.
The single-run changes may include host noise, but they show D11
was not uniformly better. ARM64 was deliberately unaffected by
the D11 platform specialization; its modest fluctuations are
not attributable to an ARM kernel change.

**Root-cause hypothesis and design.** D11's target("fma")
functions cannot be inlined into baseline-ISA callers, which
requires an extra function call and FMA3 runtime dispatch even
for one multiplication. With GCC/Clang on non-Windows x86-64,
a local inline-assembly primitive
`vfmadd231sd source2, source1, accumulator` computes the
single correctly rounded fused binary64 operation without
changing MXCSR and without a target attribute. Use it inside
the same complete certified kernels as D11, marked
`always_inline`, so the compiler can inline the whole
kernel into the caller and avoid the target-function call.
The `__builtin_cpu_supports("fma")` check remains outside
the execution of all such instructions; portable kernels
retain their exact previous behavior on x86 without FMA3,
ARM64, MSVC/Windows and other architectures. Do not globally
add `-mfma` or allow FMA3 to execute before the runtime check.
The original D7/D8 rounding acceptance gates, exact-residual
sign, ULP adjustment, FMA Sterbenz branch and pow sequencing
are unchanged; the only numerical primitive substitution is
a native FMA3 instruction with the same IEEE-754 operation.

**Independent compiler / differential checks.** On a local
x86-64 host, a C++20 replica of the D11 kernels with this
inline FMA3 primitive compiled under both GCC 14 and Clang 17
at -O0/-O3 with -frounding-math, -fno-fast-math,
-ffp-contract=off, -Wsign-conversion, -Wswitch-default,
-Wshadow and -Werror. A separate random/edge differential
test across all four ambient rounding modes compared the
old target("fma") kernels and the inline-asm variants on
5.6 million mode/input cases per compiler: zero differences
in certification accept/reject status or any accepted binary64
result. A strict-FP isolated 31-sample, 20,000-iteration
microbenchmark gave representative GCC D11-target versus
D12-inline results (ns): mul 2.81-2.89 -> 2.34-2.54,
div 3.21-3.85 -> 2.74-2.85, fma 3.55-3.76 ->
3.12-3.23, pow7 7.04-9.21 -> 6.77-8.12.
Clang likewise improved in the isolated runs.
These values exclude the Numeric public wrapper, are subject
to measurement noise, and are **not** claims for the user's host.

**Regression and acceptance.** Extend the existing source-keyed
32-rational benchmark-input CTest with exponents 0, 1, 2, 3,
8, 15 and 16 as well as 7; compare every public directed pow
result bitwise to the hardware `CurrentRoundingMode` reference,
evaluating the public result while the ambient mode is nearest
and checking restoration. Existing mul/div/fma tests and all
other original oracles remain unchanged. The shared benchmark,
its input pool, repetitions, operation list and timing method
remain frozen. Require full Unix/Windows/Coverage/Sanitizers
CI and same-host x86-64 and ARM64 benchmark before claiming
any integrated improvement; keep architecture-independent
correctness ahead of speed.


## D13 — GCC x86-64 specialization for pow7 directed repeated squaring (29 October 2026)

**Motivation from the user benchmark.** With D12 at 53 bits,
20,000 iterations and 31 samples on the user's x86-64 host,
`pow7_down` costs 15.371 ns and `pow7_up` costs 13.174 ns,
versus nearest 6.369 ns. The arm64 measurements are
7.429/8.367 ns. The D12 x86-64 improvement in `mul/div`
does not imply the general degree-seven loop is optimal:
the public `pow` adapter receives a runtime `Nat` exponent
and contains repeated-squaring control flow.

**Isolated native FMA3 diagnosis.** Under the project's strict
rounding settings (`-O3 -frounding-math -fno-fast-math
-ffp-contract=off`) the complete FMA3 residual-corrected
`pow7` loop generated by GCC 14.2 includes additional
branches and state handling compared with an explicit
four-product sequence. Its isolated object-code sizes were
766 bytes (loop) versus 599 bytes (four products). Clang
17 compiled both variants to the same 618-byte size, suggesting
it already optimized away the expensive loop control.

**Algorithm.** The original D8/D12 repeated-squaring
arithmetic for exponent 7, after eliding multiplication by
1 and the last discarded square, performs these four
directed multiplications in *this exact order*:
`square=mul(x,x)`,
`cube=mul(x,square)`,
`fourth=mul(square,square)`,
`seventh=mul(cube,fourth)`.
Each multiplication retains the identical native FMA3
exact residual, one-ULP correction, and acceptance gates.
A failure of any multiplication still returns false so
the calling adapter restarts the entire operation using
the same original hardware-rounding fallback.
Only for GNU GCC (excluding Clang) x86-64 with FMA3
is `Nat(7)` dispatched to this explicit sequence.
All other exponents, non-FMA3 x86-64, Clang, MSVC,
ARM64 and other architectures remain unchanged.

**Isolated testing.** GCC 14.2 and Clang 17 were run on a
separate x86-64 host using the strict-FP flags above and
`-Wall -Wextra -Wpedantic -Wshadow -Werror`. The
exact general and explicitly sequenced kernels agreed on
the accepted/fallback status and accepted-result bits over
1,000,094 input/mode combinations per compiler, including
32 benchmark-style values and signed zero, negative
inputs, very small/large exponents, infinity and NaN.
In the 31-sample 20,000-iteration *isolated kernel*
microbenchmark, GCC degree-seven DOWN measured ~7.45 ns
(loop) versus ~5.42 ns (explicit), and UP measured
~8.8-10.5 ns versus ~7.3 ns. Clang's DOWN was
approximately neutral or slightly worse with explicit
unrolling; hence the special case is intentionally
GCC-only. These are not end-to-end Numeric benchmark
results and do not establish a same-host speedup.

**Regression and acceptance.** Retain all D12
32-input source-keyed `mul/div/fma/pow7` comparisons
and the original 20 CTests/oracles. Add explicit
degree-seven comparisons against the authoritative
hardware-directed `CurrentRoundingMode` path for
13 finite boundary inputs, including positive/
negative zero, negative base, underflow and overflow.
Require successful Unix, Windows, Coverage and
Sanitizers workflows followed by an unchanged
same-host 20,000x31 x86-64 benchmark. Do not
change the benchmark or weaken expected results.

## Unified activation benchmark entries (3 November 2026)

The common benchmark workload follows the same per-operation naming pattern as
`tanh`: `sigmoid_nearest`, `sigmoid_down`, `sigmoid_up`,
`softplus_nearest`, `softplus_down`, and `softplus_up`. There are **no**
`pos`/`neg` operation variants. Both original benchmark executables continue
to use the identical 32-element input pool and unchanged timing harness.
Backend-specific sign optimizations are internal implementation details.
The shared operation count is 62 (56 original plus 6 activations).

## Python activation parity (17 December 2026)

Expose existing C++ tanh, sigmoid and softplus operations in Numeric's
Python module. The Function certified-approximation tutorial exposed the
missing free tanh binding (NameError); the numeric implementation itself
already exists. Add the common wrappers and register unary operations
only where the native C++ overload exists. In particular sigmoid and
softplus support raw DP/MP (returning Bounds without rounding argument),
Bounds and Approximation; tanh additionally supports Real, generic Number,
Ball, directed bounds/numbers and RoundedFloat. All three expose explicit
rounding modes on raw DP/MP. Do not invent C++ overloads or replace native
kernels with Python arithmetic. ReLU remains max(x,0), per the earlier
activation design. Non-activation FMA and rounding-function export parity
is a separate audit item, not changed here.

Python tests check return types, directed endpoints, independent dyadic
brackets, exact zero cases, both precisions and the small interval used by
Function. Extend the Numeric Python tutorial with all three activations.
Existing C++ kernels, tests and dependencies are unchanged; no local build
or apply-format. Propagate only after the functional gate, in order
Numeric -> Interval -> Algebra -> Geometry -> Function, to resolve the
Function Python regression without weakening its original test or tutorial.

## Native activation parity across numeric representations (17 December 2026)

Extend sigmoid and softplus to the same concrete and generic numeric
representations as tanh. RoundedFloat delegates to the current native
rounding mode, Ball encloses through Bounds while retaining error precision,
and directed Lower/UpperBound evaluates the appropriate endpoint with
directed rounding. Real uses native interval evaluation of its lazy
expression at the requested precision. Generic Number and directed numbers
use a dedicated UnaryActivationOperator dispatch preserving the concrete
representation; exact algebraic scalars may be promoted to Real as with
other transcendental operations. Unsupported algebraic-bound backends
remain explicit dispatch errors, not approximate fallbacks.

Append SIGMOID and SOFTPLUS operator codes without renumbering existing
codes. Keep the shared UnaryElementaryOperator and UnaryTranscendentalOperator
variants unchanged: Algebra, Function and Symbolic visitors do not acquire
new mandatory operators in this numeric-only increment. The NumberInterface
virtual table grows, so dependent binaries require recompilation. No changes
to the raw DP/MP kernels, approximation algorithms, symbolic expressions,
or dependency pins. Python exposes all native overloads and keeps the
representation-specific return types. Tests cover directed endpoints,
uncertain balls, mixed MP value/DP error precision, lazy Real and generic
Number dispatch at both precisions; existing activation tests are retained.
No local build or apply-format.

## Shared activation operator variants (17 December 2026)

The maintainer explicitly extended the activation parity campaign to
Algebra, Function and Symbolic. Supersede the preceding Numeric-only
isolation: Sigmoid and Softplus now belong to UnaryElementaryOperator and
UnaryTranscendentalOperator, alongside Tanh. Remove the temporary
UnaryActivationOperator and its extra virtual NumberInterface entry;
Number, UpperNumber and LowerNumber use the ordinary elementary dispatch.
Preserve the operator codes, native DP/MP implementations, all directed
rounding guarantees and existing Python overloads. Reject algebraic
bounds in the same dispatch guard as tanh. Tests cover code/name/kind,
both general variants, native generic dispatch and analytic derivatives
at zero. No gitlink changes or apply-format. The general variants require
corresponding updates to higher-level visitors; propagate through Interval,
then implement Algebra series/graded/differential/polymorphic operations,
Geometry dependency, Function formulas/procedures/models/certificates,
and Symbolic expressions, with C++/Python tests and tutorials. Do not
claim compatibility of unadapted consumers or begin polynomial F3 until
the Function gate is restored.

## Elementary operator derivative audit (EOP-01, 18 December 2026)

The polynomial certificate audit found that Asin and Acos are missing
from UnaryTranscendentalOperator even though their native numeric kernels,
Python overloads and UnaryElementaryOperator membership already exist.
Add them to the transcendental variant without changing operator codes.
Existing consumers of the variant will require a corresponding audit.
Correct their scalar derivatives to +/-1/sqrt(1-sqr(a)), Hlf to the
constant 1/2, and the zero-exponent Pow derivative without evaluating
pow(a,-1) (also avoid unsigned underflow). Add/Sub partials use the same
precision-preserving zero-plus-unit construction as Pos/Neg rather than
requiring a concrete create method.
Abs must propagate the supplied derivative with the active sign, not
return the absolute value of the argument. Abs, Max and Min now require a
strict active smooth branch; ties and unresolved comparisons reject the
derivative with a domain error, not a silently chosen branch. Approximate
comparisons retain their approximate decision paradigm; validated and
effective comparisons require definite truth. This is a conservative
classical derivative contract, not a generalized derivative or a refusal
to approximate continuous nonsmooth functions. Those certificates are
separate work in Function.

The previous test_operators cases exercised metadata, values and no-throw
calls, but not these derivative contracts. Add DP and MP128 tests of all
smooth unary derivatives and chain rules at analytic points, both sides
of zero for the inverse trigonometric identities, binary partials and
chain rules, Fma, zero/negative/positive Pow, strict and overlapping
nonsmooth branches, and dynamic inverse-trigonometric dispatch in the
new variant. Tight enclosure checks use exact dyadic tolerance. No
existing tests weakened; no raw kernels, Python binding, workflow or
Gitlink changes. This increment does not claim complete higher-level
operator parity or coverage-report line counts. CI and the maintainer's
apply-format checkpoint are mandatory before propagation.

## Remove global dyadic tags (EOP-02, 18 December 2026)

The EOP-01 Clang sanitizer build failed with -Werror,-Wshadow because
its local Bounds<F> variable two collides with Ariadne::two in twoexp.hpp.
The maintainer requests removal of that global constant after an audit
of its actual consumers. Remove both redundant global instances two and
_2; retain the Two and TwoExp types, all exact overloads, and exp2(Int).
Keep the EOP-01 local variable and assertions unchanged: remove the
source of the collision rather than renaming valid local identifiers.
Replace global-tag uses in Numeric tests with explicit Two{} so the
constructor, exponentiation and exact division overloads remain tested.
Use qualified Ariadne::exp2 in the C++ tutorial. The Python attribute
module.attr("two") = Two() is independent and remains compatible.

This is an intentional C++ source compatibility change authorized by the
maintainer. Consumer migration is tracked by exact file and line in the
campaign plan: use Ariadne::exp2 for exact powers of two, explicit Two{}
for tag-specific exact division, and ordinary multiplication by integer
2 only where the existing conversion already has that meaning. Leave
consumers pinned to their old Numeric dependency until the corresponding
migration and dependency gates. No local build, apply-format, Gitlink
changes, or modifications to the EOP-01 numerical tests. The previous
CI has six failed workflows including Format; only the supplied shadow
error has been diagnosed, so the new functional CI remains mandatory.


## Correct cosine reduction near pi (EOP-32, 19 December 2026)

Algebra EOP-31 exposed a violated MP256 enclosure at sin(4), radius
zero, after centring the normed Taylor polynomial correctly. At zero
radius the normed result is its scalar constant coefficient. The
pinned Bounds sine computes cos(x-pi/2), whose DP raw cosine reduces
to the negative cosine of pi-y for the final quadrant. Since y is
rounded oppositely to the requested result, pi-y must use pi and
subtraction both rounded in the requested direction: -cos(w) is
increasing on this quadrant. The old sub_opp(pi_opp,y) instead used
the opposite direction for both.

A standalone host reproduction of the n=0, q=3 arithmetic from
src/double.cpp with fenv and contraction disabled confirmed that
cos(down,0x1.36f0255dde974p+1) returned -0x1.837b9dddc1eaep-1,
above the exact mathematical value. The corrected branch gave
-0x1.837b9dddc1ebp-1. Independent exact rational alternating Taylor
sums through term indices 35 and 36 prove the adjacent binary64
bracket [-0x1.837b9dddc1eafp-1,-0x1.837b9dddc1eaep-1] for both
that cosine and sin(4). The other two cosine brackets in the new
regression were certified the same way. Keep the existing near-half
certificate path, native DP arithmetic and previous tests unchanged;
no FloatMP fallback, tolerance inflation, or MPFR dependency. Test
raw directed cosine for both signs, Bounds cosine and Bounds sin(4),
and ambient rounding-mode preservation. The isolated host reproduction
is not a full Numeric build. Other legacy reduction branches and
small-series Taylor remainder issues are not certified by this fix.
No Gitlinks, workflows, local full build or apply-format changes.
Reopen the Numeric gate and require its maintainer format checkpoint
before propagating Numeric through Interval back to Algebra. Preserve
the failing Algebra EOP-31 test exactly until the repaired dependency
has been validated; no propagation beyond Algebra.


## Independent oracle for scalar and singleton sine (EOP-33, 19 December 2026)

EOP-32 406a1dd restores the directed cosine endpoint, but the maintainer's
Numeric test_float log reports a failure at test_float.cpp:692:
FloatDP operations, sin(vx) same sin(FloatBounds<PR>(vx)), with vx=-3/2.
The old assertion compares endpoint bit patterns of two different
algorithms: the raw-point overload uses directed sin, whereas Bounds
sine shifts by an interval for pi/2 and evaluates directed cos.
A standalone host reproduction of the relevant branches at -3/2 with
fenv and contraction disabled gave the scalar bracket
[-0x1.feb7a9b2c6d8bp-1,-0x1.feb7a9b2c6d8ap-1], the old interval
bracket identical to it, and the repaired interval bracket
[-0x1.feb7a9b2c6d8cp-1,-0x1.feb7a9b2c6d8ap-1]. Independent exact
rational alternating sine sums through term indices 35 and 36 prove
that the scalar bracket is the adjacent binary64 bracket of sin(-3/2).
Both corrected enclosures are therefore valid; the extra lower ULP
from the interval algorithm is conservative, not a wrong rounding.
Replace only the DP bitwise same assertion with two independent
containment checks against this frozen exact bracket and two tightness
checks (at most three additional binary64 steps at either endpoint).
Keep the MP same assertion, all other comparisons, EOP-32 direct
cosine and sin(4) regressions, and the Algebra EOP-31 test unchanged.
No production code, Gitlink or workflow changes. This checks the actual
validated contract, rather than reverting a correct bound or permitting
unlimited interval growth. This isolated reproduction is not a full
Numeric build. At preparation, EOP-32 Format passed, six Release jobs
passed, seven Debug jobs and Ubuntu Coverage failed; four functional
jobs were pending. Full EOP-33 CI and formatted Numeric gate required
before Interval and Algebra dependency propagation. No apply-format.


## General binary64 oracle coverage (EOP-34 / N0.1, 19 December 2026)

EOP-33 d31d94e completed all 18 functional jobs and Format, but the
maintainer requested a preventive audit before propagating Numeric.
The standalone audit found 132 directed enclosure violations on 1,464
ordinary inputs, plus an extreme exp conversion defect. The existing
extensive independently certified FloatMP golden tables are reused for
FloatDP only within the fixed85 near-half window in the existing
adapter regression (apart from the separate tanh checks). The historical
rounded_float_directed table covers just 24 exp/log/atan source inputs.
This was a coverage gap, not an oracle-generation defect.

Add nine separate general binary64 oracle cases to test_float_rounding.
Keep the existing fixed85-specific selection and all MP and tanh tests.
Reuse the independent exact source-to-nearest-even binary64 conversion
helper. Verify every 53-bit row of the existing exp, centered exp, log,
sin, cos, tan, atan, asin and acos tables in all four rounding modes.
An independent integer audit of the table keys and expected rationals
confirmed all selected rounded inputs and outputs are representable in
binary64; these tables do not cover the full IEEE exponent range.
Freeze expected row counts and near-half/outside counts per dataset to
prevent accidental silent filtering; 1,376 dataset rows in total, 980
outside |abs(x)-1/2| <= 2^-43 (overlapping sources across datasets are
counted separately). Check valid directed bounds independently of
correct rounding; require the latter against the frozen results,
including exact IEEE encodings for nonzero results. Verify ambient
rounding preservation and report source, input, mode, region and oracle
on mismatches. No signed-zero claim from rational zero.

This test-first increment intentionally exposes existing failures in
ordinary CI; no expected-failure flags or tolerance changes. Do not
interpret a red CI as a newly introduced production regression without
reviewing the diagnostics. Production code, fixtures, Gitlinks and
workflows unchanged. Next extend the general suite to the independently
certified ordinary grid, IEEE extremes and Bounds (N0.2 onward), then
repair each mathematical defect. No local full build or apply-format;
Numeric gate remains open and Interval/Algebra propagation suspended.


## Ordinary logarithm oracle grid and diagnostic census (EOP-35 / N0.3, 19 December 2026)

EOP-34 e8f2e61 compiled and executed: the maintainer's test_float_rounding
log has 47 passed, 9 failed, 7 skipped, no errors. All nine new oracle
families fail. The first displayed failure of each is exact downward
rounding, with actual < oracle (valid but nonoptimal downward result);
e.g. exp(-256) is 366 binary64 steps below the correct downward result.
This truncated report cannot quantify invalid directed bounds. Retain all
assertions and add per-mode complete counters for nonfinite outputs,
finite wrong roundings and invalid downward/upward bounds, with separate
ambient-mode and out-of-window mismatch counts. This distinction is
essential for prioritizing mathematical enclosure repairs.

Add the 127 positive ordinary-grid arguments k/16, k=1..127, to a new
508-row independent logarithm TSV in all four rounding modes. Reuse the
existing standalone integer-only log generator and its CMake registration;
leave existing fixture data and generation paths unchanged. Bound the
512-term atanh expansion at B=2^1800, with y<=15/17. The omitted log tail
is bounded by 2*y^1025/(1025*(1-y^2)) <= y^1025. Both endpoints must
round identically; all rows certified using a separate integer recurrence
at preparation, with 28 matching shared 53-bit log fixture rows.
The committed generator itself still requires native --verify execution.
Register the grid in ordinary CTest via the general binary64 checker.
Cumulative general references: 1,884 rows, 1,484 outside fixed85.
Other grids, extreme values and Bounds still pending. No production code,
Gitlinks or workflows changed; failures intentionally visible. EOP-34
Format failed; defer maintainer apply-format until the Numeric gate.
No local full build or apply-format. Propagation remains suspended.


## Ordinary trigonometric oracle grids (EOP-36 / N0.3, 19 December 2026)

The maintainer's EOP-35 macOS log reports 19/20 CTest executables
passed, with 47 passed, 10 failed and 7 skipped float_rounding cases.
The 1,884 general oracle rows exhibit 935 finite nonoptimal roundings,
including one invalid upward cosine bound, no nonfinite result and no
ambient-mode leak. On this platform all 508 log grid rows have valid
directed enclosures, although 368 are nonoptimal. This does not refute
the earlier isolated fallback counterexamples; the executed wrapper,
compiler and rounding semantics must be checked before interpreting
cross-platform differences.

Add ordinary exact dyadic sin/cos/tan grids, each with 255 arguments
k/16 for -127<=k<=127 and four rounding modes. Use the existing
independent integer generators on fresh instances to keep previous
fixture bytes unchanged, with direct 240-term alternating series
valid up to |x|<=8 and first omitted term remainder; tangent divides
signed enclosures with a nonzero denominator. All 3,060 rows resolved
by a separate integer recurrence at preparation; shared original
53-bit oracle rows agree (80, 80, 88 for sin, cos, tan).
Register all three in ordinary CTest. Total general references 4,944,
of which 4,520 outside the fixed85 window; dataset overlaps counted
separately. Rational zero does not certify signed-zero encodings.
No production code, existing tests, existing fixtures, Gitlinks or
workflows changed. Generator C++ --verify remains required before
closing Numeric. Exp grid, IEEE extremes and Bounds audit remain
pending. No local full build or apply-format. Propagation suspended.


## Ordinary exponential oracle grid and integrated trigonometric failures (EOP-37 / N0.3, 19 December 2026)

EOP-36 CI completed: seven Release jobs passed, seven Debug C++ test
jobs, two sanitizer jobs and two coverage jobs failed; Format failed.
The maintainer's macOS Debug log identifies test_float_rounding as the
only failed CTest executable (19/20 passed; 47 cases passed, 13 failed,
7 skipped, no errors). All 4,944 oracle rows executed, with 3,360 wrong
roundings, including 140 invalid directed bounds (sin grid 10 upward,
cos grid 59 downward and 69 upward, original cos 1 upward, tan grid 1
upward). No nonfinite outputs or ambient-mode leaks. The standalone
132-input containment census remains separate; in particular, neither
integrated log fixture has invalid directed bounds on macOS. All 13
new general oracle cases fail; do not weaken the rounding assertions.

Add the 1,020-row exp ordinary grid for k/16, -127<=k<=127, in all four
modes. Reuse the standalone exp generator with outward Taylor bounds,
four squarings and inversion; original fixture and CMake registration
are unchanged. Independently certify the grid with a direct 400-term
integer Taylor recurrence at B=2^1800 and compare with the scaled
recurrence; all endpoints agree. 48 and 40 overlapping p=53 rows agree
with the original exp and centered exp fixtures respectively. The
ordinary suite now contains 5,964 references, 5,532 outside fixed85.
Native C++ generator --verify and integrated CI remain pending; no
production code or Gitlinks changed. Next: IEEE extremes and Bounds,
then certified production repairs. No apply-format or propagation.


## Exponential extreme inputs and tiny arguments (EOP-38 / N1.1, 19 December 2026)

The EOP-37 macOS Debug log reports 19/20 CTest executables passing,
47 cases passed, 14 failed, 7 skipped, no errors. Of 5,964 general
oracle rows, 4,251 are incorrectly rounded, including 140 invalid
directed bounds (unchanged from EOP-36). The new exp grid contributes
891 mismatches (N=172, D=240, U=241, Z=238), no invalid bound.
All previous per-family counts are unchanged. No nonfinite or
ambient-mode anomaly in the general grids. At the observed CI
checkpoint 7 Release jobs passed, 10 jobs failed, TSan was running;
Format failed. The general gate remains open.

Correction to the earlier standalone log diagnosis: the original
EOP-33 source d31d94e and current double.cpp both define
_sqrt2_approx = 0.70710678118654757 (approximately 1/sqrt(2)),
not sqrt(2). The frexp comparison is not always true. Withdraw the
assertion that this comparison invalidates the reduction and do not
attribute the 46 isolated log violations to the integrated dispatcher.
The isolated 132-input census remains historical; its log transcription
requires re-audit. The integrated log tests independently show 410
wrong roundings, no invalid directed bound on macOS; the absence of an
explicit directed tail certificate remains an open issue.

Repair exp_rnd at the low-level entry point so finite arguments with
abs(x)>=1024 never reach the unsafe quotient-to-long conversion.
Since e>8/3, e^3>16, e^1024>2^1364: positive finite inputs in this
region overflow to infinity for N/U and max finite for D/Z; negative
finite inputs round to +0 for N/D/Z and least subnormal for U.
For nonzero abs(x)<=2^-55, exp(t)-1<2*t and 1-exp(-t)<t prove
nearest rounds to 1 while directed modes select the appropriate
adjacent representable value. Preserve the existing exact handling
of zero, NaN and infinities and the fixed85 dispatcher. The interval
between these conservative cutoffs still uses the original fallback;
the exact IEEE overflow and underflow transitions and general
correct rounding require independent certification.

Add a separately registered test with 17 input classes/values in
all four modes (68 checks plus ambient restoration). Expected values
are analytical and bit-exact (except NaN payload, which is not a
contract); no TSV or production arithmetic is used as an oracle.
No change to the original 5,964-row test suite, existing fixtures,
generators or Gitlinks. Build, sanitizer and native generator
verification remain pending. No apply-format or propagation.


## Exponential regression fixture compilation (EOP-39, 19 December 2026)

The maintainer's macOS ARM64 AppleClang Debug build log for EOP-38
reports one error in test_float_rounding.cpp:3909: the local double
variable inf shadows Ariadne::inf (ExactDouble in numeric/builtin.hpp),
and -Wshadow is fatal under -Werror. Rename only that local variable
and its references to positive_infinity. All 17 input cases, all four
rounding modes, expected bit patterns, NaN handling and ambient-mode
checks are preserved. No production code, existing oracle fixture,
generator, Gitlink or workflow changes. This is a compilation fix,
not a new mathematical repair. CI and native generator verification
remain pending; no apply-format or propagation.


## Certified general exponential fallback (EOP-40, 19 December 2026)

The maintainer's EOP-39 macOS Debug log confirms the EOP-38 extreme
exponential test passes: 48 passed, 14 failed, 7 skipped, no errors;
19/20 CTest executables pass. The original exp fixture drops from
40 to 38 wrong roundings (D 12->11, U 14->13); all other counts
remain unchanged. Total 4,249 wrong roundings among 5,964 references,
including 140 invalid directed bounds. No ambient-mode or nonfinite
anomalies in the ordinary oracle suite. The mathematical gate is open.

Replace the uncertified exp_rnd Padé/Horner fallback on the remaining
finite domain (2^-55 < |x| < 1024) with outward BigUnsigned fixed-point
Taylor evaluation. The existing EOP-38 special cases and fixed85
dispatcher remain intact. Exact power-of-two reduction gives t<1/2;
the existing tanh term and square helpers bound each positive term
and reconstruction. Once the upper term is one fixed-point unit,
the omitted tail is less than two units. Invert endpoints for negative
x, selecting reciprocal scale from the upper magnitude width to retain
relative precision. Encode both dyadic endpoints directly into binary64
using nearest-even or directed rounding, including subnormals and
overflow. Refine by 64 bits starting at 128 until the two results
coincide. Nonzero dyadic x has transcendental exp(x), so there is no
exact dyadic rounding-boundary ambiguity. No FloatMP or MPFR fallback,
no change to tanh arithmetic.

Independent exact-integer model of the proposed algorithm agrees with
all 80+120+1020 = 1,220 existing p=53 exponential rows. Add 12
adjacent input cases (48 mode checks) near IEEE transitions; expected
bit patterns independently certified using 4,200 positive Taylor
terms at fixed scale 2^2600, with outward reciprocal for negative
inputs. All 48 agree with the model. The exp extreme test now checks
29 inputs in four modes. This is model-level validation, not native
C++ execution. Existing TSVs and tests preserved, no Gitlinks changed.
Native build/CI, sanitizers, generator verification, Bounds and
remaining elementary functions are still pending. No apply-format or
propagation.


## Certified trigonometric fallback (EOP-41, 19 December 2026)

The EOP-40 macOS Debug log confirms the native exponential repair:
all 1,220 exp oracle rows pass in all modes and the extreme test passes.
51 cases passed, 11 failed, 7 skipped, no errors; 19/20 CTest binaries
pass. Remaining general oracle mismatches: 3,277 of 5,964, including
140 invalid directed bounds (sin 10, cos 129, tan 1), unchanged in
non-exp families. No nonfinite or ambient failures. This verifies
the supplied macOS run, not the entire CI matrix.

Replace the uncertified sin_rnd, cos_rnd and tan_rnd dispatch bodies by
a common BigUnsigned integer fixed-point kernel. Machin's identity
certifies pi/2 using alternating rational arctan sums. Certify the
quadrant by agreement of two integer quotients and retain the full
multiprecision quotient, including for DBL_MAX. Outward reduction
and alternating Taylor interval sums yield sin/cos magnitudes; apply
quadrant mapping and odd symmetry. For tan use outward division only
when the denominator lower endpoint is positive. Reuse EOP-40's
binary64 encoding, reversing directed modes for negative values.
Adaptive refinement starts at 128 bits plus positive input exponent,
increments by 64 and accepts only identical rounded endpoints.
Tiny arguments, signed zero, NaN and infinity are handled explicitly.
Legacy externally linked series helpers are left unchanged but are
no longer used by these entry points. Fixed85 and FloatMP untouched.

The exact-integer JS model agrees with all 144+1020+144+1020+208+1020 = 3,556
existing p=53 trigonometric rows. Add 14 finite nonzero
inputs (including least subnormal, smallest normal, tiny cutoff,
adjacent values around pi/2, 2^52, +/-1e20 and +/-DBL_MAX), all three
functions and four modes. Expected encodings use an independent
pi identity pi/2=2*(atan(1/2)+atan(1/3)) at 1800 bits and direct
Taylor term recurrence; tiny cases follow analytic inequalities.
Also test +/-zero, +/-infinity and NaN. Total 228 new mode checks.
No TSV, generator, Gitlink or workflow changes. This is model-level
validation only; native build, CI, sanitizers and performance remain
pending. Log, inverse functions, Bounds and native generator
verification remain open. No apply-format or propagation.


## Certified general logarithmic fallback (EOP-42, 19 December 2026)

The EOP-41 macOS Debug log confirms the native trigonometric repair:
all 3,556 trigonometric rows and all 1,220 exponential rows pass in
every mode. The IEEE extreme cases pass. 58 cases passed, 5 failed,
7 skipped, no errors; 19/20 CTest binaries pass. No invalid directed
bounds remain among the 5,964 general oracle rows. The remaining
626 wrong roundings are log 410, atan 104, asin 59 and acos 53.
No nonfinite or ambient failures. This verifies the supplied macOS
run, not the complete CI matrix.

Replace log_rnd's truncated, unproven Horner fallback by an exact
dyadic normalization x=2^n*y, 1<=y<2 and outward BigUnsigned
evaluation of log(y)=2*atanh((y-1)/(y+1)). The argument lies in
[0,1/3). Bound each positive term with integer floor/ceil
recurrences and the omitted tail by two fixed-point units after a
term <= one unit. Compute log(2) with the same certified series
at 1/3. Form n*log(2)+log(y) with outward endpoints and explicit
sign reflection. Reuse the EOP-40 bit encoder and refine from 128
bits by 64 until both endpoints round identically; cancellation
near one is handled by refinement. For x>0 dyadic, x!=1,
log(x) is transcendental and hence cannot be an exact dyadic
rounding boundary. No FloatMP or MPFR fallback. The fixed85 path
is preserved. Remove the now-unused private approximate constants
and next_rnd/next_opp helpers. Handle NaN by propagation, +infinity
by +infinity, either zero by -infinity and one by +zero. Preserve
the existing negative-domain exception, including -infinity
(the existing test_double_runtime explicitly requires it); do not
silently change the established raw DP contract to the FloatMP
negative-domain NaN policy.

The exact-integer JS model of the proposed kernel agrees with all
100+508 = 608 existing p=53 log rows. Add 19 positive finite
inputs (including subnormal/normal boundary, neighbors of 1/2,
the historical reduction threshold, 1, 2, 7/4 and maximum finite).
Independent expected values are computed with exact rational
powers instead of the production fixed-point power recurrence,
starting at 256 bits. Model and certificates agree in all four
modes. Also test both signed zeros, +infinity, NaN, negative one,
negative least subnormal and -infinity in all modes with ambient
restoration. Total 104 new mode checks. No new TSV; existing fixtures,
generators, Gitlinks and workflows are unchanged. Model-level
validation only; native build, CI, sanitizers, generator verification,
inverse circular functions and Bounds remain pending. No apply-format
or propagation.


## Certified inverse circular fallback (EOP-43, 19 December 2026)

The EOP-42 macOS Debug log confirms the native logarithmic repair:
608/608 log references and the extreme case pass; all previously
repaired exp/sin/cos/tan families remain correct. 61 cases passed,
3 failed, 7 skipped, no errors; 19/20 CTest binaries pass. Only 216
general mismatches remain (atan 104, asin 59, acos 53), no invalid
directed bounds, nonfinite results or ambient-mode failures among
5,964 references. This verifies the supplied run, not the full matrix.

Replace atan_rnd, asin_rnd, acos_rnd and the restricted atan_rnd_series
helper with a shared certified BigUnsigned kernel. Preserve the latter
helper's strict abs(x)<0.5 precondition. Exact rational reduction by
reciprocal and the pi/4 subtraction identity bounds atan series
arguments by 1/2; outward alternating sums and remainder bounds.
Reuse certified pi/2 and binary64 encoding from EOP-40/41.
For asin, bracket sqrt(1-x^2) with integer square root of the scaled
exact rational and its successor, evaluate atan at both ratio
endpoints, and use monotonicity. For acos use pi/2 minus signed asin
before rounding, with no intermediate binary64 rounding. Refine
by 64 bits starting at 128 until both endpoints round identically.
Tiny signed arguments, zero, +/-infinity for atan, and +/-1 endpoints
are handled explicitly. NaN propagates; preserve the raw DP
exception for asin/acos outside [-1,1], which previously arose in
sqrt_rnd. FloatMP and fixed85 are unchanged.

Exact-integer JS model agrees with all 268+156+156 = 580 existing
p=53 inverse circular rows. Add 22 shared inputs and
8 atan-only inputs including signed zero/subnormals,
normal boundary, tiny cutoff neighbors, 1/2 and 1 neighbors, huge
finite inputs and infinities. Alternate certificates use
pi/2=2*(atan(1/2)+atan(1/3)), atan(1/2) addition reduction and exact
rational power multipliers at 256 bits (refine as needed); both
models agree on all finite/special encodings. Also check NaN and
out-of-domain exceptions with ambient restoration: 340 new
mode checks. No new TSV, existing fixtures, generators, Gitlinks
or workflows unchanged. Native build, full CI, sanitizer, generator
verification, performance, Bounds audit and the prior standalone
audit reconciliation remain pending. No apply-format or propagation.


## Inverse circular MSVC compilation (EOP-44, 20 December 2026)

The maintainer's Windows x64 MSVC 14.52 Release build for EOP-43
reports C4459 at src/double.cpp:1039 (C2220 under /WX): the local
double rounded in inverse_trig_certified hides Ariadne::rounded
declared in numeric/rounding.hpp:264. Rename the local and its two
uses to tiny_result; verify the change is solely an identifier rename.
No numerical expression, branch, expected result, test, fixture,
Gitlink or workflow changes. This is a compilation fix, not a new
mathematical repair. EOP-43/44 native correctness and complete CI
remain pending. No apply-format or propagation.


## Certified FloatDP trigonometric interval hulls (EOP-46, 20 December 2026)

EOP-44 Numeric Ubuntu workflow 50604456501 succeeded (four Release
builds and four Debug jobs including C++ and Python tests). This
confirms the scalar oracle suite on Linux ARM/x86 GCC/Clang, including
the inverse circular repair; other workflows remain pending at this
checkpoint. EOP-45 Interval Ubuntu and Sanitizers workflows succeeded,
Windows running and macOS/Coverage/Format queued.

The Bounds layer still reduced cosine with a binary64 approximate
period, shifted sine through a rounded pi/2 interval and computed
tangent as independent sine and cosine interval division. The latter
is unnecessarily wide even on an ordinary pole-free interval; the
cosine reduction also assumes the reduced interval lies near a
single period although uncertainty can span many periods at huge
arguments. Scalar correctness alone does not establish interval
correctness.

For Bounds<FloatDP>, classify critical points j*pi/2 by exact
BigUnsigned floor quotients certified with outward Machin pi/2
bounds. A nonzero finite dyadic cannot equal a nonzero critical point;
zero is included explicitly, and negative sectors are reflected.
Only sector masks are narrowed, never the quotient. Use original
directed endpoint values and insert exact extrema +/-1 when present.
For tangent return the whole-real hull if any odd sector occurs,
otherwise use the monotone directed endpoint hull. Unbounded input
intervals receive conservative full-range hulls. Preserve the existing
ordered-input precondition, scalar kernels and FloatMP Bounds path.

Reuse the 14 independent existing TSV fixtures for all eight
functions: 2,982 singleton D/U endpoint comparisons. For ordinary
trig intervals use the certified rational pi bracket and existing
endpoint oracles to check 254 adjacent dyadic intervals plus six
wide intervals per function (780 interval images), also huge
adjacent binary64 endpoints and unbounded hulls. No new TSV or
generator, no weakening of existing tests, no Gitlinks/workflows
changed. C++ execution and additional independent extreme singleton
and monotone interval tests remain pending. The FloatMP interval
range reduction and domain policy remain separate audit items.
No apply-format or propagation.


## Trigonometric Bounds MSVC compilation (EOP-47, 20 December 2026)

The maintainer's Windows x64 MSVC 14.52 Debug build of EOP-46
reports C4702 (unreachable code, C2220 under /WX) in
float_bounds.tpl.hpp:107,123,182 and the legacy cosine body.
The FloatDP if constexpr branches return on all paths, but the
FloatMP fallback bodies were written after them rather than in
discarded else branches. Place the existing fallback of each of
_sin, _cos and _tan in an explicit else block. For FloatDP the
legacy code is now discarded during instantiation; for FloatMP
the existing body remains selected. Verified by reversing the
structural edit and indentation to recover the exact prior
source of all three functions. No mathematical expression,
precondition, test, oracle, Gitlink or workflow changes.
Native MSVC compilation and EOP-46 Bounds tests remain pending.
No apply-format or propagation.


## Independent monotone and extreme FloatDP Bounds audit (EOP-48, 20 December 2026)

EOP-47 CI is complete: all 18 functional jobs succeeded (Ubuntu 8,
Windows 4, macOS 2, Sanitizers 2, Coverage 2). The seven platform
Debug jobs passed C++ and Python tests, including the 5,964 scalar
oracle rows and EOP-46 Bounds tests. Format alone failed and remains
the maintainer's responsibility. Interval EOP-45 all six workflows
succeeded, including Windows and Format; its Numeric pin is EOP-44,
not EOP-47.

Extend independent Bounds coverage without changing production
arithmetic. Reuse eight existing monotone oracle families (602
p=53 downward input keys, with matching upward keys). Test each
adjacent pair in exact source order and the full span of each
family: 594 adjacent and eight wide interval images. Distinct
rational source keys may map to the same binary64 input; retain
those pairs as singleton checks. For decreasing acos reverse
endpoint selection. Expected bounds come directly from the
independent fixtures, not from scalar production evaluations.
Also check six partially/fully clipped inverse circular intervals,
four empty images outside the domain, and three extended monotone
hulls (exp, log, atan). Preserve the existing domain policies.

Reuse the certified extreme encodings already in the scalar
fixtures to check 163 additional singleton images: 28 exp
(excluding NaN), 42 circular trig, 19 positive log and 74 inverse
circular images. Compare real endpoint values rather than requiring
a particular sign of zero for Bounds. Check ambient rounding
restoration throughout. Existing scalar checks and prior Bounds
checks are preserved. No production source, TSV, generator,
Gitlink or workflow changes. Native execution of the new tests
is pending. FloatMP interval reduction, log/sqrt domain policy,
historical standalone audit reconciliation, native generator
verification and performance remain open. No apply-format or
propagation.


## Certified FloatMP trigonometric interval hulls (EOP-49, 20 December 2026)

EOP-48 functional CI completed successfully: 18/18 jobs, including
seven Debug C++ and Python test jobs, both sanitizer jobs and both
coverage jobs. Format alone failed. The 778 additional FloatDP Bounds
images are therefore confirmed by native tests.

Replace the legacy FloatMP Bounds trigonometric reduction with the
same endpoint/extremum hull logic already used for FloatDP. Compute
floor(2*x/pi) for positive finite FloatMP endpoints using exact
Fraction ratios and integer quotients against the existing certified
pi_interval; refine until the quotients agree. No binary64 conversion
or machine-integer narrowing of quadrant indices. Reflect negative
sectors and include zero explicitly. A downward width >=8 proves all
sectors are present and avoids huge quotient materialization. A
singleton requires no quadrant calculation. Tiny magnitudes below one
also bypass exact rational materialization. Sine/cosine insert exact
extrema; tangent uses directed endpoints on a pole-free branch and
the whole-real hull at a pole. Retain the ordered-input precondition
and conservative unbounded convention. FloatDP hull expressions and
all scalar kernels remain unchanged. Existing scalar FloatMP resource
limits (including the 4096-halving guard) are not removed by this work.

Add three independently registered FloatMP Bounds oracle cases,
using all 844 D/U pairs across the existing sin/cos/tan TSVs (270,
270, 304 singleton images) and 844 adjacent/full-span images at
the fixture precisions (7 through 1024 bits, including 97-bit
near-pole tangent cases). Critical-point oracle uses the independent
identity pi/2=2*(atan(1/2)+atan(1/3)) with outward integer sums at
2^1400; exact-rational nearest-input model verified that the bracket
classifies every interval without ambiguity. Add nine huge reflected
or unbounded images. Expected endpoints come from independent TSVs
and exact extrema, not scalar production results. Ambient mode checks
throughout. Total 1,697 images. No TSV/generator/Gitlink/workflow
changes. Native execution, performance and extreme FloatMP resource
behavior remain pending; log/sqrt domain policy, historical audit
reconciliation and native generator verification remain open.
No apply-format or propagation.


## Logarithm and square-root Bounds domain intersection (EOP-50, 20 December 2026)

EOP-49 functional CI completed successfully: 18/18 jobs (Ubuntu,
Windows, macOS, Sanitizers, Coverage), including seven Debug C++
and Python test jobs. The 1,697 FloatMP trigonometric interval
images are confirmed by native tests. Format alone failed.

Audit: raw FloatDP sqrt/log reject negative arguments with a
precondition; raw FloatMP returns NaN. Both preserve the existing
extended log(0)=-infinity and positive infinity conventions.
The previous Bounds sqrt/log blindly evaluated both endpoints,
so an interval crossing zero threw in DP and produced a NaN
endpoint in MP despite containing valid arguments. Align the
Bounds domain-intersection policy with asin/acos: clip the lower
endpoint to zero, return canonical empty [1,-1] if the
intersection is empty (including reversed input), propagate
NaN bounds explicitly. Preserve log(0)=-infinity, including
the singleton zero and intervals ending at zero; this is an
extended-real endpoint convention, not a claim that the real
logarithm is defined at zero. Preserve raw scalar contracts
and all positive-domain arithmetic. No change to scalar
overloads, PositiveBounds, or higher-level interval packages.

Add separate DP and MP domain tests covering clipping, empty
and NaN images, unbounded and singleton endpoints, raw
negative/NaN/zero policy in all four modes, precision and
ambient restoration. DP additionally checks four exact
power-of-two sqrt images including least subnormal input.
Reuse the independent D83 sqrt oracle: 75 MP singleton and
75 adjacent/full-span images at five precisions; 13 DP
singleton and 13 adjacent/full-span images (p=53 normal
inputs only, excluding the two MP-only exponent +/-2000
cases). All 176 oracle images compare both endpoints directly
to the fixture. The input keys are already exact rounded
dyadics; assert exact reconstruction. No new TSV, generator,
Gitlink or workflow changes. Native execution pending.
Remaining: historical standalone audit reconciliation,
native generator verification, resource limits and performance.
No apply-format or propagation.


## Historical EOP-33 audit reconciliation (EOP-51, 20 December 2026)

EOP-50 functional CI completed successfully (Ubuntu 50620094854,
macOS 50620094844, Windows 50620094830, Sanitizers 50620094855,
Coverage 50620094934); Format 50620094846 failed. Domain and sqrt
Bounds tests are confirmed by the native matrix.

Historical log diagnosis: re-extracted the exact EOP-33 log_rnd
arithmetic and four helper bodies from d31d94e into a standalone
GCC harness (-O2 -frounding-math -ffp-contract=off -fno-fast-math).
For k=1..128 except 8, compared D/U against independent exact
Fraction atanh sums (160 terms and geometric tail). With the
actual constant _sqrt2_approx=0.70710678118654757 all 127
intervals contain the reference, zero violations/inconclusive.
At 7/4 the actual-source replay returns
[0x1.1e85f5e7040cep-1,0x1.1e85f5e7040d2p-1].
Changing ONLY that constant to sqrt(2)=1.4142135623730951
reproduces exactly the historical 81/46 split and the reported
upper 0x1.1e85f5e70407ap-1 at 7/4. The 46 log violations
therefore cannot be attributed to the actual historical source
on this replay; the transcription error is strongly supported,
not proven from the unavailable original ZIP. Preserve the
historical report as such; do not claim 132 actual-source defects.
The 86 other historical violations remain a reported standalone
census, not a new replay of the old source. The integrated
140 invalid directed bounds and 410 log rounding mismatches
remain separately confirmed historical observations.

The existing fixtures covered 1,170 of the original 1,464
operation/input pairs (missing 8 exp/sin/cos/tan endpoints,
242 atan, 22 asin and 22 acos). Add seven fixture files:
four 8-row +/-8 supplements and complete inverse grids
(1020 atan, 124 asin, 124 acos rows). Existing generators
emit these separately; original files and counts unchanged.
Independent JS integer intervals at 512 bits certify every
new row, with direct positive exp and alternating sin/cos
series, alternative atan addition identity and pi/2 identity,
and integer sqrt bracket for asin. All 124
overlapping inverse fixture rows agree. Native C++ generator
verification is still pending.

Register eight separate historical audit cases over exactly
k/16, k=-128..128 except +/-8, with log positive only and
asin/acos restricted to [-1,1]. For each of 1,464 pairs
check four modes at the actual raw double entry point and
FloatDP dispatcher, plus both singleton Bounds endpoints,
against independent fixture values (14,640 value comparisons).
Require all keys, exact counts, finite results and ambient
restoration. No production arithmetic, prior tests, existing
TSVs, Gitlinks or workflows changed. This closes the coverage
gap in the historical grid, not the native validation gate:
EOP-51 CI and generator verification remain pending. The
original standalone ZIP was unavailable; no claim of recovering
its per-input trig list. Resource limits and performance remain
open. No apply-format or propagation.


## Historical logarithm oracle registration fix (EOP-52, 20 December 2026)

The maintainer's EOP-51 macOS Debug log reports 19/20 CTest
executables passing; float_rounding has 81 passed, zero failed,
seven skipped and one error in historical EOP-33 audit / log:
map::at key not found. All 5,964 existing general scalar rows
remain correct, with no invalid directed bounds, nonfinite
results or ambient-mode failures. The other seven historical
audit cases passed.

Root cause: the EOP-51 coverage inventory correctly counted
log(8) in floatmp_log.tsv, but the historical test registration
loaded only floatdp_log_grid.tsv (k=1..127). The historical
grid requires k=128 as well and excludes k=8 (x=1/2).
Load the existing 452-row FloatMP log fixture as a supplement.
Allow overlapping keys only when their exact rational expected
values agree; reject conflicts. Add a preflight for all required
keys with a diagnostic naming the fixture, k/16 and mode.

An independent exact-rational inventory of the actual committed
TSVs verifies all 5,856 required mode keys across the eight
historical cases (1,464 operation/input pairs). The 28 overlapping
log keys agree, including all modes of each overlapping input.
The four log(8) references are present in the existing fixture.
No test point, assertion, expected value, production code,
fixture, generator, Gitlink or workflow changed. This is a
test registration correction, not a numerical repair.
Native EOP-52 CI and generator verification remain pending.
No apply-format or propagation.


## Native independent generator verification in CI (EOP-53, 20 December 2026)

EOP-52 macOS, Ubuntu and Windows workflows completed successfully
(14/14 platform jobs, including seven Debug C++ and Python test
jobs). This confirms all eight historical audit cases on those
platforms. At this checkpoint ASan+UBSan and macOS Coverage also
passed; TSan and Ubuntu Coverage were running (16/18 functional
jobs passed). Format failed, as expected until maintainer formatting.

Ordinary CTest does not execute the independent generators.
The existing tests/CMakeLists.txt registers 45 standalone C++20
generator executables, excluded from the default build, and the
non-destructive verify-data target runs every generator with
--verify --data-dir tests/data. The local execution environment
cannot clone GitHub (DNS/network unavailable), so do not claim
native reproducibility from the integer model or the ordinary CI.

Add a single required verification step to the existing Ubuntu
24.04 x86 GCC 13 Release job, after the release tutorial and
uninstallation checks. Build and execute the existing verify-data
target, then require no tracked tests/data diff. Use the optimized
configuration to avoid duplicating expensive generator work across
the eight Ubuntu matrix jobs. No changes to the existing generator
implementations, fixtures, target definitions, production arithmetic,
Gitlinks or other CI steps. No generate-data/--write. The new
verification must complete successfully before the reproducibility
gate is closed. Native result pending; resource limits and
performance remain open. No apply-format or propagation.


## Standalone generator GCC 13 compilation (EOP-54, 20 December 2026)

The maintainer's EOP-53 Ubuntu x86 GCC 13 Release verify-data build
fails in generator_floatmp_directed_bounds.cpp:71,79. GCC reports
-Werror=array-bounds from the vector copy constructor inlined
through Nat::shl at oracle_exact_integer.hpp:119 (memmove offset 8
outside [0,8]). The diagnosed path is the zero/zero-shift early
return by value, not a reported failing numerical comparison.
The source is consistent with a GCC optimizer false positive for
canonical Nat values; the diagnostic alone does not establish that.

Avoid the problematic copy: return a default empty Nat for zero
and use the existing limb-shift loop for all nonzero inputs,
including shift zero. At shift zero the offset and bit count are
zero, the carry branch is not entered, and the trailing zero limb
is removed by the existing constructor. Positive shifts are
unchanged. No warning suppression, optimization change, generator
fixture change, production arithmetic or Gitlink change.

Local extracted-method harness (canonical Nat, original and revised
shl bodies) passed 16,480 exact comparisons per run, against both
the old method and an independent bit-by-bit oracle: GCC 14.2
and Clang 17 at -O3 with warnings as errors, and GCC 14.2 UBSan.
Includes zero, single/multiple limbs, zero shift, word boundaries
and shifts up to 4096. This is not a full native generator build
or a reproduction under GCC 13; CI must confirm the warning is
gone and all 45 generators reproduce the existing fixtures.
No apply-format or propagation. Resource/performance audits remain
open.


## Preserve historical decimal fixture headers (EOP-55, 20 December 2026)

EOP-54 compiled the standalone generators and verify-data reached the decimal generator after 12 successful generators. The first mismatch is byte 2 of big_unsigned_b131_decimal_random.tsv, with regenerated length one byte longer. The committed headers retain A20, A21 and A22, whereas the generator emits B131, B132 and B133. Restore the three historical header literals only; the one-byte length difference is consistent with the first mismatch. No data rows, random streams, arithmetic, fixtures or verification policy changed. Full byte-for-byte verification remains pending; the log does not establish equality of the remaining bytes. No apply-format or propagation.


## Preserve historical views fixture headers (EOP-56, 20 December 2026)

EOP-55 verify-data reached the views generator and failed at byte 2 of big_unsigned_b134_views_0.tsv (regenerated length one byte longer). Checked all 16 committed views/shifted fixture headers: five retain A23 and eleven retain A24. Restore these historical labels in the three generator header literals only. No fixture, arithmetic, input stream or verification policy changes. Full native verification remains pending; remove the temporary CI verify-data step only after complete success.


## Historical power/division fixture headers (EOP-57, 20 December 2026)

EOP-56 verify-data reached power/division and reported a byte-2 mismatch with two extra bytes in div128by64. Restore historical A-series header labels in the power/division generator, based on nine representative committed headers and the sequential randomized family numbering. No data rows or fixture changes. Full verification remains pending; remove temporary CI step only after success.


## Aggregate native oracle verification (EOP-58, 20 December 2026)

EOP-57 reached remaining division; byte-2 mismatch in b140. Restore historical A29--A34 header labels after checking one committed header per family. Replace fail-fast verify-data orchestration with a Numeric-local CMake script executing every generator, reporting each failure and returning failure if any generator fails. Preserve --verify, dependencies, generate-data and all fixtures. Keep this aggregate target permanently; remove its temporary CI invocation only after full success. No changes outside Numeric, no Gitlinks or production arithmetic changes. Native verification pending.


## Remaining oracle header mismatches (EOP-59, 20 December 2026)

EOP-58 aggregate verification executed all 45 native generators:
42 passed, 3 failed. The remaining failures are integer_structural
(integer_i66.tsv, byte 2, equal lengths 235202), big_unsigned_mul
(big_unsigned_b136_b52.tsv, byte 2, lengths 774359/774360) and
integer_random (integer_i17.tsv, byte 2, equal lengths 190919).
All elementary-function generators, including the historical audit
supplements, verified byte for byte. All previous header repairs
are confirmed. Inspect all 19 not-yet-verified fixture headers
from these three generators, including all six B138 segments.
Restore historical B66/B41/B33, B17/B18, A25--A28 and A1 header
labels (12 literals), with reversible source-only edits. Existing
data rows, random streams, fixtures and verification policy unchanged.
No changes outside Numeric, no Gitlinks or production arithmetic.
Native verification of the remaining three generators is still
pending; matching headers do not yet prove matching data. Retain
the temporary CI step until the first complete success, then
remove only its automatic invocation; preserve aggregate verify-data.
No apply-format or propagation.


## Native oracle reproducibility checkpoint (EOP-60, 20 December 2026)

EOP-59 commit 642aada913acb5b4dc1a6344df43e9c87930246b passed all
five functional workflows (Ubuntu 50637379214, Windows 50637379275,
macOS 50637379198, Sanitizers 50637379209, Coverage 50637379212).
The Ubuntu x86 GCC 13 Release job explicitly reports success for
"Verify independent oracle fixtures". The aggregate target requires
every registered generator to succeed, so all 45 are verified
byte for byte and the subsequent tracked-fixture diff check passed.
Format 50637379220 remains failed in the observed remote metadata.

As agreed with the maintainer, remove only the temporary verify-data
invocation from ubuntu.yml and update the generator documentation.
Keep the aggregate CMake target, its script, all 45 registrations,
generator sources and fixtures unchanged. Run verify-data explicitly
when generator or fixture content changes. All changes remain inside
Numeric; no production arithmetic, Gitlinks or other workflow changes.
EOP-60 CI pending. Resource-limit and performance audits remain open;
the overall mathematical and propagation gates are not closed.
No apply-format or propagation.


## Native FloatMP resource audit: domain and reduction preflight (EOP-61, 20 December 2026)

EOP-60 functional Ubuntu, Windows, macOS, Sanitizers and Coverage workflows
passed; Format remains failed. The resource audit found that unary
sin/cos/tan/asin/acos/atan imported every finite nonzero argument into
an exact Rational before testing inverse-trig domain or the 4096-halving
limit. FloatMP::max has a compact p-bit significand and INT64_MAX
exponent; such a conversion can attempt enormous allocation.
Move asin/acos domain and exact +/-1 dispatch to the native comparison,
and move the existing sin/cos/tan magnitude guard ahead of import.
For nonzero dyadic x, 4096 halvings suffice iff |x| <= 2^4096;
the strict greater-than test preserves the accepted range and
overflow_error contract, and shares the same limit with the kernel.
No new numerical cutoff, oracle data, or relaxation of certification.
The existing same-precision native comparison compares exponents before
significands, without constructing Rational. Regressions cover both
signs, all four modes, 53/128 bits, native max and next(2^4096).
These are domain and exception contracts, not new numerical TSVs.

Audit remains open: tiny native exponents in sin/cos/tan/atan/asin/acos
and exp; huge atan and exp inputs; exponent-limit predecessor in tanh;
quadrant-index materialization for narrow large Bounds; negative powers
and mixed exact arithmetic; explicit Rational conversion (output size is
inherently exponent-dependent). Log already normalizes the significand.
Do not claim universal termination or full resource safety. Native
regression execution pending; no apply-format, propagation or Gitlinks.


## EOP-62: Native tiny transcendental arguments (20 December 2026)

For normalized nonzero FloatMP x=s*2^e with p-bit s, use the conservative
metadata predicate e<=-2p-4, i.e. y=|x|<2^(-p-4), additionally requiring
e<-4096 to retain the existing kernel on ordinary tiny inputs, including
the fixed-point threshold regressions. This is a shortcut threshold,
not an input-domain limit. The unsigned comparison
avoids INT64_MIN negation and multiplication overflow. For 0<y<1/2,
0<y-sin(y)<y^3, 0<y-atan(y)<y^3, 0<tan(y)-y<2y^3
(tan(t)<2t on [0,1/2], integrate tan(t)^2), and
0<asin(y)-y<2y^3 (integrate 1/sqrt(1-t^2)-1<2t^2).
The smallest ordinary adjacent spacing at y is >= y*2^(-p-1),
including a binade boundary; 2y^3 is strictly below half that spacing
in the chosen window. The minimum positive value has a larger gap to zero.
Thus nearest returns x and directed modes return x or its appropriate
native neighbor, respecting odd symmetry and signed zero. For cosine,
0<1-cos(y)<y^2/2; for exp, 0<|exp(x)-1|<2y, both below half the smaller
spacing at 1. No Rational import, no new approximation without proof.
The existing tanh tiny branch now uses next toward zero, which handles
INT64_MIN rather than decrementing the exponent below its range.

Tests cover native min, its next positive neighbor and 2^-8192, both signs,
all four modes, p=2,53,65,128, for seven functions; existing moderate
tiny and full independent fixtures are unchanged. Expectations follow
the inequalities and already-tested native adjacency contract, not
another transcendental implementation. No new TSV required.
EOP-61 Ubuntu, macOS, Windows and Coverage successful at inspection;
Sanitizers still running; Format failed. EOP-62 native tests pending.
Tiny acos, huge atan/exp, Bounds quadrant resource handling, negative
powers, mixed exact arithmetic, explicit Rational conversion and
performance remain open. No apply-format or propagation.


## EOP-63: Native perturbations of half pi (20 December 2026)

EOP-62: all five functional workflows completed successfully; Format failed.
For nonzero tiny acos inputs in the EOP-62 native window, x=s*2^e
with p-bit significand, |asin(x)|<2|x|<2^(e+p+1), and asin has the
sign of x. Enclose acos(x)=pi/2-asin(x) by extending the certified
half-pi enclosure on the appropriate side. Compute k=-(e+1)+1-p-1
with unsigned magnitude arithmetic, valid even at INT64_MIN.
For finite atan inputs with e>4096, atan(|x|)=pi/2-atan(1/|x|),
and 0<atan(1/|x|)<1/|x|<=2^-e; use k=e and reflect the entire
enclosure for negative x before rounding.

At each working precision w=p+extra, if w<=k, enlarge the half-pi
interval by the one-sided dyadic radius 2^-w. Return only if both
endpoints round identically in the requested mode. Otherwise refine
with checked arithmetic. If w>k, fall back to the existing general
kernel rather than assuming an unproved separation from a rounding
boundary. At that point the input scale is bounded by working
precision plus p. The fast path does not allocate in proportion to
the native exponent; no universal resource or termination guarantee
is asserted. Ordinary inputs and previous tests remain unchanged.

New regression: p=2,53,65,128, both signs, four modes, native minimum
and successor, native maximum and predecessor, plus 2^(-8192) and
2^8192 (192 evaluations). Expected values are independently derived
by halving the existing frozen 384-bit pi bracket and widening by
2^-4096; exact rational comparisons certify the neighboring values
and midpoint side for each precision. No new fixture or generator.
Native CI pending. Huge exp, Bounds quadrant resources, negative
powers, mixed exact arithmetic, explicit Rational conversion and
performance remain open. No apply-format or propagation.


## EOP-64: Native exponential reduction preflight (20 December 2026)

The general exp certifier first uses work=p+32. For its existing
reduction_bits=min(16,max(6,work/32)), the cap of 2048 halvings
rejects precisely |x|>2^(2048-reduction_bits). With a positive
stored binary exponent, |x|>=2^p>=4; the centered half shortcut
cannot apply. Share the reduction parameter and halving cap with
the kernel, and compare the argument against the exact native
power of two before Rational import. Preserve the overflow_error
and its message, strict comparison at the cap, short path, and
existing precision checks. This is a resource preflight, not
IEEE overflow/underflow saturation and not a new domain restriction.

Add 96 regressions for both signs, four modes, p=53,128,512:
successor of the exact first-work cap, 2^2050, native max and
its predecessor. The original computational-limit assertion is
preserved. The equality boundary is intentionally not evaluated:
the existing unscaled reconstruction can require prohibitive
resources even below the halving limit. This remaining issue
requires a bounded-significand reconstruction with a separate
binary scale, and a distinct audit of the native exponent range
and rounding contract. Do not claim that all huge exp inputs
are now supported. Native CI for EOP-64 pending. No new fixture,
apply-format, dependency changes or propagation.


## EOP-65: Scaled exponential reconstruction (20 December 2026)

For |x|>=1024 use the same exact argument reduction and certified Taylor
enclosure as exp_interval, with the original 2048-halving cap. Each
outward endpoint is represented by a fixed-working-precision native
FloatMP mantissa in [1,2) and an exact signed Integer binary scale.
Normalize by exact shifts; at every square round lower downward and
upper upward, double the scale, and normalize again. Positivity and
monotonicity preserve the enclosure. The mantissa stays bounded by
working precision plus the halving count and guard bits; the scale
requires O(halvings) bits rather than space proportional to exp's
exponent. The adaptive work loop returns only when both outward endpoints
have the same target rounding or both prove the same checked exponent
range failure. An exponent already out of range retains the checked
native ratio error; a rounding carry at the upper limit retains infinity.
Different endpoint classifications cause refinement. The existing
resource cap, centered paths and ordinary |x|<1024 kernel are unchanged.
No universal termination or resource guarantee is asserted.

Tests: 48 independently certified target roundings for x=+/-2^20
and +/-2^40 at p=2,53,128; exact lower significand, exponent, midpoint
side and rounding carry are checked without materializing huge Rational
results. Independent 400-bit integer log(2) enclosure (180 terms of
the atanh(1/3) series, outward term divisions and tail), exact quotient
binade selection, and 150 outward Taylor terms on the reduced residual
plus tail <2^-400 determine these references. Sixteen additional checks
for +/-2^64, p=53,128 and four modes assert the checked native exponent
range error rather than a reconstruction allocation. No test removed.
CI pending; no apply-format, propagation, or Gitlink changes. The
native exponent boundary deserves further targeted independent fixtures.
Bounds quadrants, negative powers, mixed exact arithmetic, explicit
Rational conversion and performance remain open.


## EOP-66: Independent exponential exponent-boundary audit (20 December 2026)

For output precision p, the normalized stored exponent is
floor(x/log(2))-(p-1). The upper transition is x=(2^63+p-1)*log(2);
the lower transition is x=(-2^63+p-1)*log(2). For p=65 and 128,
construct the last positive argument magnitude below each absolute
transition and its immediate successor. Both have highest binary
exponent 62, hence input grid spacing 2^(63-p). All four modes must
return a positive finite normalized value at the inside input, with
stored exponent INT64_MAX or INT64_MIN, respectively. All four modes
must report "FloatMP exponent overflow" at the adjacent outside input,
preserving the checked native exponent contract rather than a reduction
resource exception. Neither inside reference carries into a new binade.

Independent derivation (Python exact Fraction and integer arithmetic):
L=sum_{i=0}^{199} 2/((2i+1)*3^(2i+1)), U=L+9/(4*3^401);
round L down and U up on the grid B=2^512. This bounds log(2).
For each positive absolute transition coefficient K, floor(K*L*2^(p-63))
and floor(K*U*2^(p-63)) agree, fixing the last inside input significand.
For each signed input x, both endpoint quotients x/L,x/U give the same
floor E. For the inside input, bound r=x-E*log(2) by both endpoint
substitutions; 0<r<1. Round r outward on the B grid. With integer
t_0=s_0=B, use 160 Taylor steps t_i=floor/ceil(t_(i-1)*r_scaled/(B*i)),
sum each outward recurrence, and add ceil(2*B/161!) to the upper
sum for the tail. Scaling by 2^(p-1)/B determines the same integer
floor significand and strict midpoint side at both endpoints. These
derive all four reference rows without using Numeric. The same 512-bit
oracle independently rechecked all twelve EOP-65 reference rows,
including exponent and nearest decision, with complete agreement.

Add 32 evaluations (16 finite roundings and 16 checked errors);
no production algorithm, previous assertions, TSV, generators or
Gitlinks changed. This does not exercise a rounding carry exactly at
INT64_MAX; the adjacent representable inputs tested do not hit that
narrow region. CI pending. No apply-format or propagation. Next:
audit Bounds quadrant resource handling, negative powers, mixed exact
arithmetic, explicit Rational conversion and performance.


## EOP-67: Native trigonometric interval critical masks (20 December 2026)

EOP-66 completed all five functional workflows; Format failed.
The global rounded subtraction used to test the interval width could
fail even on a valid finite interval: adjacent minimum-exponent
arguments have a width below the normalized native range; a sum of
opposite extreme magnitudes need not be representable. Neither the
critical mask nor the exact range hull requires that width as a float.

Replace subtraction by exact comparison/metadata preflight on each
nonnegative segment (negative segments are reflected as before).
Below 1 there is no nonzero critical point. From zero to b>=8,
two distinct endpoints with stored exponents >=3 (the integer 8-grid),
or b>=16 with a<=b/2, the width is >=8>2*pi and all sectors occur.
The exact half of b>=16 is representable. If b>=16 remains, a>b/2
and at least one stored exponent is <3, hence b<2^(max(p_a,p_b)+4).
So any remaining integer quadrant index has size bounded by input
precision plus a constant, rather than an independent native exponent.
The existing index certifier bypasses Rational import below 1;
at or above 1 any negative stored exponent has magnitude at most p-1.
Keep the exact adaptive pi quotient test and sector counting for
remaining inputs. For intervals crossing zero, combine the reflected
and positive masks, which is exact and avoids overflow in the width.

The public sin/cos/tan Bounds already skip endpoint evaluations when
their extrema/poles are established. Tests cover eight full-mask
intervals (including adjacent maxima, opposite extremes, and ordinary
intervals), four tiny intervals and five ordinary/degenerate masks,
at p=53 and 128, including all three public hulls for wide/tiny inputs.
No previous tests removed. Resource guarantee is relative to input
precision; no universal pi refinement cap or extension of the raw
trigonometric argument domain is claimed. Narrow huge inputs whose
raw endpoints exceed the existing trigonometric reduction limit may
still raise that established exception. CI pending. No apply-format,
propagation or Gitlink changes. Next: negative powers and mixed exact
arithmetic, explicit Rational conversion and performance.


## EOP-68: Certified scaled negative integer powers (20 December 2026)

EOP-67 functional CI 5/5 green after two compilation-only shadowing fixes;
Format failed. Replace the signed negative-power Rational import with
a native scaled enclosure. For finite nonzero x, normalize |x| to m in
[1,2), and form exact Integer k=e+p-1. Then |x|^(-n)=(1/m)^n*2^(-kn).
Compute n=-(exponent+1)+1 in uint64_t, including the minimum signed Int.
At working precision p+32+bit_width(n), obtain outward reciprocal
endpoints, normalize, and perform binary powering with outward products
and exact Integer scales. The significand size depends on working
precision, not on the native exponent or n*p; each pass uses O(log n)
products and O(log n+64+log p) scale bits. Apply the result sign before
destination rounding. Share normalization, scaled multiplication and
checked destination exponent finalization with EOP-65 exp. The latter
retains its previous reduction, guard precision and certification policy.
Return only when both endpoint roundings agree or both certify the same
native exponent-range error. For powers of two every intermediate is
exact; otherwise the exact reciprocal power has an odd denominator >1
and cannot equal a dyadic rounding boundary. Refinement is not capped
and no universal resource guarantee is asserted. Preserve NaN, signed
zero, infinity and natural-power dispatch. Positive-power scale-overflow
fallback remains a separate issue.

Tests: p=2,53,65,128, both signs and four modes; exact reciprocal of
native min (stored exponent INT64_MAX-(2p-3)), checked exponent errors
for min^(-2) and max^(-1), +/-1 to minimum signed Int, and moderate
dyadic inputs with exact Rational reference powers -1,-2,-3,-17.
At p=192, n=|INT_MIN|, d=2^-191, the exact result (1+d)^(-n)
is strictly above 1-n*d by less than n(n+1)d^2/2<2^-193, below half
an ulp. This checks huge degree without an exact enormous denominator,
including nearest and all directed modes. Existing fixtures unchanged.
CI pending; no apply-format, propagation or Gitlink changes. Next:
audit positive-power scale fallback, mixed exact arithmetic, explicit
Rational conversion and performance.


## EOP-69: Certified scaled positive integer powers (20 December 2026)

EOP-68 functional CI 5/5 green after test-only fix 33536c0 (5/4 is
not exactly representable at p=2; retain exact inputs and add p=3).
Format failed. Replace the positive-power scale-overflow Rational
fallback with the scaled outward powering introduced by EOP-68.
Keep existing exact integer paths for n<=64 when the raw scale fits;
the 64-degree cutoff bounds exact temporary width by 64*p and
preserves the short-degree optimizations. This cutoff is an engineering
choice, not a measured performance crossover. Use uint64_t degree
throughout, avoiding a host unsigned-long narrowing. Normalize the
input and carry its exact Integer scale, including e+p-1 outside
int64_t. Share binary powering with negative powers and preserve
the same checked destination exponent/carry contract.

Positive powers can be exactly dyadic or exactly halfway. Write the
significand as odd*2^t and let w be the odd part's bit width. For
w=1 every product is exact. For w>=2, if n*(w-1)>p, odd^n has
width >=p+2 and cannot coincide with a p-bit rounding boundary
(exact representable values and midpoints have odd width <=p+1).
Otherwise n*w<=2p, so at least 2p working bits make all products
exact, including ties. Test the condition by division, avoiding
overflow. Start with p+32+bit_width(n) or at least 2p in that
exactness case, and refine until both endpoint roundings agree or
both prove the same checked exponent failure. No universal resource
or refinement cap asserted. Ordinary exact paths and previous
regressions remain unchanged.

Tests cover exact sqrt(min)^2 at odd p=53,65,129, where the raw
scale product is below INT64_MIN but normalization recovers the
minimum; min^2/max^2 checked errors, both signs and four modes.
Compare degrees 64,65,66 with exact Rational at p=2,53,103,104,
105,106 for 3/2 and 3/4, including halfway odd/even retained parity
(3^65 has 104 bits, mod 4=3; 3^66 has 105 bits, mod 4=1).
At p=192 use the maximum Nat and its predecessor with +/-1 and
+/-next(up,1). For d=2^-191, n<=2^64-1, binomial coefficients
are <=n^j/j!, so the positive remainder after 1+n*d is less
than (n*d)^2<2^-254, below half an ulp. This determines all four
roundings without enormous exact powers. CI pending. No apply-format,
propagation or Gitlink changes. Next: mixed exact arithmetic,
explicit Rational conversion and performance.


## EOP-70: Native mixed exact comparisons (20 December 2026)

The mixed FloatMP/Rational comparison previously exported the FloatMP
to Rational even for comparisons with small exact values, potentially
allocating an enormous numerator or denominator. Compare signs and
special values first. For positive magnitudes s*2^e and n/d compare
(s*d)*2^e with n. The native cross product needs at most p+width(d)
bits. Compare leading bit positions by subtracting existing widths
and comparing the unsigned magnitude of e to the gap, without signed
overflow even at INT64_MIN. Shift only when the leading positions
coincide; the shifted object then has the same width as the other
already-materialized operand. No allocation proportional to e alone.
Reverse the resulting ordering for two negative operands, and use one
shared implementation for the reverse public overload, retaining
incomparability. Zero/infinity conversion is bounded and retains
Rational's established ordering. Mixed FloatDP comparisons already
delegate to this overload. No approximate conversion or rounding.

Tests exercise native min/max, both signs and operand orders, zero,
infinities and NaN, FloatDP comparisons, and ordinary exact Rational
oracle comparisons including equality, unequal equal-width cross
products and 257-bit numerator/denominator ratios, p=2,53,65,128.
No prior test removed. This is the comparison portion of the mixed
exact arithmetic audit, not a claim that mixed arithmetic is fixed:
add/sub/mul/div with FloatDP and ExactDouble still materialize Rational.
Explicit Rational export and set_precision also remain open, as do
performance and the residual exp carry boundary. No apply-format,
propagation or Gitlink changes. Native CI pending.


## EOP-71: One-rounded mixed FloatMP/binary64 arithmetic (20 December 2026)

EOP-70 functional CI 5/5 green, Format failed. The sixteen directed
FloatMP/FloatDP and FloatMP/ExactDouble arithmetic overloads no longer
export finite nonzero FloatMP operands to Rational. Import the bounded
binary64 operand exactly at 53 bits (including subnormals). For addition
and subtraction, use native add_sub at the FloatMP operand's precision,
not the minimum of the operand precisions. Preserve canonical positive
zero on exact cancellation, as in the former Rational path. For
multiplication/division use an exact integer ratio with an independent
Integer scale; compare the numerator/denominator leading positions to
obtain the unrounded destination exponent and check its native range.
Round the ratio once at scale zero, then restore the scale exactly;
a carry above the maximum normalized exponent returns signed infinity.
This avoids raw scale overflow before normalization (including min*1
and max/1). For special values preserve the former Rational semantics:
use a bounded sign representative of a finite nonzero FloatMP operand
only when the magnitude is irrelevant to the result; addition or
subtraction of exact zero returns the original nonzero operand (or its
negation). No arbitrary Rational operand arithmetic API is introduced.

Regression: p=2,53,65,128, four rounding modes, both native exponent
limits and signs, exact identity operations, scale adjustments,
reciprocal, sticky rounding near 1 and max, and exact Rational
reference comparisons with ordinary values, binary64 subnormals,
signed zeros, infinities and NaN. Both binary64 public operand types
and both operand orders are exercised. No prior test removed.
CI pending. Remaining: explicit conversion and precision changes,
residual mathematical boundaries, performance and closure. No
apply-format, propagation or Gitlink changes.


## EOP-72: Native precision and compact exact conversions (20 December 2026)

EOP-71 functional CI 5/5 green; Format failed. Reuse the native
FloatMP precision-changing constructor in set_precision; preserve
nearest-even, signed specials and strong exception safety. Reject
nonintegral cast_integer inputs using the significand and unsigned
exponent distance before allocating a denominator. Integral export
materializes only the necessary Integer, preserving its exact sign.

Dyadic has a compact size_t denominator exponent. Export negative
FloatMP exponents by unsigned magnitude, including INT64_MIN when
size_t permits it. Import Dyadic directly from its coefficient and
denominator metadata, with one native rounding; if the denominator
exponent exceeds INT64_MAX, compute the normalized exponent using
Integer and check the range before restoring the scale. Exact
construction tests discarded coefficient bits rather than converting
to Rational and comparing. Preserve special values and exactness
exceptions. Explicit Rational export necessarily materializes
numerator/denominator and retains its checked shift and allocation
failure behavior; no arbitrary resource cap or approximation is added.
Positive-scale Integer/Dyadic export likewise has intrinsic output cost.

New regressions cover p=2,53,65,128, both signs, compact export/import
at minimum and successor, precision changes at min/max, strong
exception safety on widening minimum, early noninteger rejection,
ordinary Rational exports, and exact versus rounded Dyadic imports.
No existing test removed. CI pending. Remaining: targeted residual
mathematical boundaries, benchmark and closure. No apply-format,
propagation or Gitlink changes.


## EOP-73: Native upper-exponent rounding-carry audit (20 December 2026)

EOP-72 functional CI 5/5 green after fix d49edec routed the Dyadic
constructor through the compact conversion operator; Format failed.
The residual exp carry boundary is covered indirectly by its shared
round_scaled_endpoint finalizer, also used by scaled powers. For
(p,s,n,k,e)=(3,5,239,552,38591514798555545),
(5,19,137,577,67323883480691790),
(5,19,250,1057,36893488147419099), exact integer powering gives
bit_length(s^n)=p+k, floor(s^n/2^k)=2^p-1, nonzero remainder,
and n*e+k=INT64_MAX. The remainder is respectively above, below,
above the midpoint. Test both operand signs and all four modes;
the exact normalized exponent is representable, but a rounded
carry must yield signed infinity. Construct input through native
division/multiplication and check the exact significand and exponent.
The fixtures also cover odd/even degree.

Independently exercise the EOP-71 mixed ratio finalization at p=2:
in units of 2^INT64_MAX, exact magnitudes 27/8,15/4,7/2,24/7,48/13
straddle or hit the midpoint 7/2, within the last binade. Nearest
ties carry to even; directed modes depend on sign. Magnitude 9/2
is already outside the native binade and must throw the checked
exponent error in every mode. These are exact arithmetic references,
not results of Numeric itself. 72 new evaluations, plus input checks.
No previous tests or production algorithms changed. Direct exp
inputs producing a rounded carry at this extreme remain unexercised:
their spacing is roughly 2^63 times the width of the output carry
window expressed in the input domain. This is a declared coverage
limitation, not a proof of an unreachable case. CI pending.
Next: measured performance comparison and final audit, without
expanding scope absent observed defects. No apply-format or propagation.


## EOP-74: Reproducible comparative FloatMP performance audit (20 December 2026)

Compare the pre-resource-audit EOP-60 revision 5d4bc0844d3ea0effbe3271af17b58279a2607f9
with the candidate on the same Ubuntu x86 GCC 13 Release runner, without
Python bindings. The benchmark driver, workload, CMake configuration and
all four Gitlinks are identical at both revisions; enforce these conditions
before building. Use the existing 62-operation battery at p=53,128,256,1024:
256 operations per sample, seven samples, two warmups, two independent
process runs per revision in ABBA order. Validate all 248 rows per run,
matching operation sets and sample counts. Record the raw output, compiler,
CPU, revisions, per-operation medians/MAD and ratios, and unweighted sums
of medians. Screening flags require both comparisons to exceed 20%, 50 ns
and twice the larger MAD; these are review thresholds, not a statistical
significance test or a hard timing gate. The dedicated workflow runs on
its own/script changes or manual dispatch, not every ordinary push.
No production algorithm, benchmark workload or Gitlink changed. Synthetic
parser/report tests verified locally; actual benchmark execution and
performance assessment remain pending. The ordinary battery does not
separately measure the new mixed/large-degree paths or extreme exponents;
those resource/correctness properties are covered by targeted regressions.
No apply-format or propagation. Review measured results before closure.


## EOP-75: Restore short trigonometric dispatch before native preflight (21 December 2026)

EOP-74 candidate 22198c0 completed all five functional workflows;
Format failed. Comparative run 50681886947 used the identical
EOP-60 workload and dependency pins. At p=53 the unweighted sum
of medians rose by 39.53% with 14 repeated slowdown flags, all in
sin/cos/tan/asin/acos; p=128,256,1024 had no flags. The EOP-61
preflight builds temporary FloatMP domain/reduction limits before
attempting the short centered evaluator. This is the suspected
cause, not yet isolated by a measured intervention.

Move the existing short evaluator ahead of the domain and native-scale
preflights, after NaN, infinity and zero dispatch. Its accepted input
window requires p<=64, -64<=e<0, and |abs(x)-1/2|<=2^-ceil((p+32)/2)
(including the exact center). Thus 0<abs(x)<1; it cannot reach either
inverse-domain endpoint, the trigonometric reduction limit 2^4096,
the tiny-native predicate e<-4096 or the huge-atan predicate e>4096.
No rejected or uncertified short evaluation skips the existing checks.
The short certifier, general kernels, rounding modes, domain/resource
checks and all prior regressions remain unchanged. Extend the existing
computational-limits test with 32 NaN checks just outside +/-1 at p=53
and 64, in all four rounding modes. No test removed. No local build;
functional CI and repeated performance audit remain necessary.

A comment-only change to the dedicated performance workflow triggers a
fresh same-runner ABBA audit with the same baseline, workload, compiler,
options and flag criteria; no permanent trigger on ordinary source
changes. No apply-format, propagation or Gitlink changes.


## EOP-76: Certified scaled negative FloatMP activations (21 December 2026)

EOP-75 functional CI 18/18 green; Format failed. Repeated performance
comparison 50755767117 has no screening flags at any tested precision.
The remaining activation resource defect was identified statically:
negative sigmoid/softplus below -64 invert the old unscaled exp(|x|)
enclosure. At x=-2^40 a single endpoint can require about 198 GB despite
a compact representable FloatMP result. Do not execute that old path.

For -2^64<x<=-1024 reuse the existing scaled outward exp(x) reconstruction.
All ordinary and centered paths, positive inputs, specials, and the
existing extreme negative saturation remain. At work=p+extra, if |x|>work,
0<u=exp(x)<2^-work since e>2. Both u/(1+u) and log(1+u) lie strictly
between u*(1-u) and u. Multiply the lower normalized mantissa downward
by the exact work-bit predecessor of 1 (1-2^-work), widened exactly to
its precision; renormalize the separate Integer scale. The upper endpoint
is unchanged. Round both endpoints only at the destination and refine
until they agree. When |x|<=work use the full existing rational activation
enclosure at that work precision: the exponential scale cost is O(work),
and the nonlinear correction need not be negligible. No arbitrary
precision cap or universal resource/termination guarantee is asserted.

For positive activation enclosures below FloatMP::min(p), round upward to
the minimum, downward/toward zero to zero, nearest by the exact half-min
boundary (choose zero for an endpoint exactly at half). The scaled
comparison uses the exact leading exponent min_exponent+p-1 and normalized
mantissa; the rational fallback uses the native FloatMP/Rational comparison
without exporting the minimum. Zero lower bounds remain zero. Both endpoint
rounding maps are monotone. Above the minimum, reuse the native finalizer.
This extends the existing activation saturation contract through the lower
range, without changing the checked exponent contract of exp or pow.

New independent reference checks: p=2,53,128 at -2^20/-2^40; p=53 at
-1024 and its two neighbors; p=65,128 at both adjacent inputs bracketing
the minimum and half-minimum transitions; p=2,53,128 at -2^64, its
predecessor in magnitude, and negative native maximum; p=1536 at -1024
with different retained sigmoid and softplus significands. All four modes
and both activations (216 evaluations). Independent exact integer oracle:
work W=max(512,p+512), N=floor(W/3)+40 atanh(1/3) terms with outward
integer division and upper tail 9/(4*3^(2N+1)); exact quotient binade
selection; outward exp residual Taylor terms until 2/(N+1)!<2^-W.
For enormous negative scales use relative factor 1-2^-W; for the wide
reference use exact rational sigmoid endpoints and alternating two/three
term log(1+u) bounds. All finite references certify the floor and strict
midpoint side, and underflow references certify strict threshold separation.
No previous assertions, fixture files, or dependency pins changed. Local
oracle verified; native build/test and ordinary benchmark pending. The
workflow change is comment-only to trigger the identical ABBA audit.
No apply-format or propagation.


### EOP-76 follow-up: fix member lookup in scaled activation product (21 December 2026)

All five functional workflows and the performance audit failed at the
EOP-76 revision f03c8dd; Format also failed. The maintainer's Ubuntu
Clang 16 Release log identifies a compilation error at floatmp.cpp:4897:
inside FloatMP::scaled_negative_activation, member lookup finds the
four-argument static FloatMP::mul and hides the three-argument friend
wrapper. Explicitly call the static member with the same two operands,
the lower mantissa's working precision and ROUND_DOWNWARD. The factor
has already been widened exactly to that precision, so this is precisely
the product the friend wrapper would select. The enclosure, normalization,
underflow policy and refinement are unchanged. No test expectations or
other production code changed. Independently rechecked the frozen
finite and minimum/half-minimum reference rows with exact integer
outward log(2)/exp residual bounds, including the two 1536-bit results;
all match. The comment-only audit workflow change retriggers the same
comparison after the compilation fix. Native CI and performance are
pending. No apply-format or propagation.


### EOP-76 follow-up: make double.hpp self-contained after formatting (21 December 2026)

The maintainer's Apply format commit a1b2590 reordered includes in
src/double.cpp, placing its own header first. The header declares
pow_rnd(double, Nat) but did not include the definition of Nat.
The pinned Utility typedefs.hpp defines Nat; add that direct dependency
to the header instead of restoring the accidental transitive include
order. The maintainer's macOS AppleClang Release log confirms the error
at double.hpp:58 (unknown type name Nat). Format succeeded at a1b2590
but all five functional workflows failed. Full CI must confirm whether
any further issues remain. No mathematical implementation, test, API
signature or Gitlink changes. Keep the maintainer's formatting.
No apply-format or propagation.


### General activation performance diagnosis — N1 (27 December 2026)

Standalone STL's local DP/MP53 comparison exposed a large inversion in smooth
monitoring performance. A macOS ARM64 sampling profile of the approximate DP
segment placed 12,582 of 12,629 samples inside FloatDP softplus, including 5,018
exclusive samples in BigUnsigned::gcd_bounded. The existing Numeric paired
benchmark only exercises near-half operands and therefore the narrow certified
fast path. Add an opt-in general activation workload to the existing paired
executable, preserving the original default battery and its operation order.
The new workload shares the exact same scalar operation callables, distinguishes
negative and positive groups, uses exact dyadic inputs with equal 53-bit
representation, and includes exp/log controls and all three existing rounding
modes. This is a representative synthetic pool, not a capture of exact STL
arguments or an exhaustive extreme-tail correctness workload. No production
numerical kernel, rounding contract, dependency, or CI execution step changed.
Measure the pre-optimization baseline locally before modifying the activation
certificate. Preserve special cases, directed and nearest rounding, and the
adaptive certification fallback when optimizing. Do not optimize STL by
substituting DP/MP conversions or uncertified approximations. No propagation to
Evolution or Reasoning is planned for this campaign.


### General activation performance — N2a: integer fixed-point log1p certificate (27 December 2026)

N1 local general-activation baseline (32 iterations, five samples, one warmup):
negative softplus nearest/down/up DP 389688.812/395825.500/389544.281 ns,
MP53 8401.062/8295.562/8252.594 ns; positive softplus DP
216812.500/220451.812/221108.062 ns, MP53 8291.656/8627.594/8627.625 ns.
Negative sigmoid DP 138506.500/114962.250/99259.125 ns versus MP53
5380.188/5260.406/5070.312 ns. The gap is reproduced outside STL.

Replace log1p_rational with log1p_fixed, retaining the same absolute dyadic
scale S=2^bits, initial directed z=u/(2+u), term count, rounding direction,
positive series and upper tail bound. For u=n/d, compute floor/ceil(S*n/(2*d+n))
by integer division; scaled products are floor/ceil(A*B/S), and division by
2*k+1 uses the existing one-limb division. Same-scale addition is exact.
The upper endpoint 2*sum+3*power is already on the grid. These are precisely
the old outward-rounded dyadic recurrences without intermediate Rational
normalizations. Convert to Rational only at the two output endpoints for
existing unique rounding and addition of the positive original argument.
No change to the adaptive exp enclosure, sigmoid transform, fixed85 fast
path, special cases, term count, or destination rounding. No FloatMP
production conversion. This is the first scoped N2 increment; the remaining
exp recurrence and sigmoid certificate can be assessed separately.

Add general signed DP softplus regression cases, including near-zero,
moderate and deep-tail values, checking nearest/down/up/toward-zero against
both directed endpoints of the independent existing MP256 implementation
projected to binary64. Require both endpoints to agree, not merely overlap.
This is a cross-backend regression reference, not a new independent formal
proof of the MP kernel. All previous tests retained. No CI performance
execution, dependency propagation or apply-format. Local matched benchmark
and native CI pending.


### General activation performance — N2b: integer fixed-point exp refinement (27 December 2026)

N2a has 13 successful functional checks and five pending, with Format red at
inspection; no functional failures. Convert the shared exp(-abs(x)) adaptive
refinement to the same exact unsigned fixed-point arithmetic as log1p_fixed.
Reduce the exact rational magnitude n/d by doubling d until 2*n<=d. For the
scale S=2^bits, initial term and sum are S. The next scaled Taylor term is
floor/ceil(T*n/(d*j)); sum additions are exact. The previous positive tail
bound is preserved by adding ceil(2*T_upper*n/(d*(N+1))). Reciprocals use
floor(S*S/sum_upper) and ceil(S*S/sum_lower). Repeated outward squaring
uses the N2a scaled product helper, converting to Rational only at the two
endpoint boundaries. The previous rational recurrence gives exactly these
same grid endpoints. Remove the now-unused rational-to-grid helper; no
production FloatMP conversion or changes to the first directed exp attempt,
term count, adaptive precision sequence, final rounding or activation special
cases. Both sigmoid and softplus share this refinement. Extend the existing
N2a cross-backend regression to sigmoid, using MP256 outward endpoints and
all four DP modes on the identical 14 signed and tail inputs. No earlier
assertions removed. A separate exact Python Fraction/integer model compared
old and new recurrence endpoints for 24 magnitudes (including 2^-1074,
near-half neighbors, 700, 799 and 800) at each of 128, 256, 512, 1024 and
2048 bits: all 120 comparisons matched exactly. This verifies the algebraic
model, not execution of the C++ implementation. Native CI and local benchmark
pending. No dependency propagation, CI timing or apply-format.


### General activation performance — N1 extension: tanh (27 December 2026)

At the maintainer's request include tanh in the signed general activation
workload, in all three existing rounding modes. Move the existing tanh
operation callables into the shared activation helper; the historical
62-operation battery retains its original operation names, order and
operands. The general workload retains all previous 24 operations and adds
six signed tanh measurements (30 in total). The same exact dyadic input
pools are used in both backends. Compare the earlier 24 operations by name;
the 30-operation aggregate is not directly comparable with the previous
24-operation aggregate. No tanh implementation, rounding contract,
production kernel or CI execution step changed. Assess tanh's general
performance before deciding whether it needs optimization. The N2a local
measurement shows a large reduction in DP softplus cost (negative nearest
389688.812 -> 106731.781 ns; positive nearest 216812.500 -> 26584.656 ns).
N2b was published separately to improve the common exp refinement; its
local measurement and complete functional qualification remain pending.


### General activation performance — N2c: exact quotient rounding (27 December 2026)

N2b and the tanh extension were measured locally: nearest DP softplus
negative/positive 31016.938/14798.188 ns, sigmoid 25666.656/7914.062 ns.
The tanh DP/MP53 median ratio is below one in every measured mode. The
preceding correctness repair restores genuine nearest-even activation
endpoint rounding and independently projects the MP256 test enclosure via
FloatMP::get_d. At inspection its available functional checks are green;
remaining checks pending, Format red.

Replace activation endpoint conversion with a shared exact unsigned ratio
rounder. For nonnegative finite n/d below 64, bit lengths and an exact
shifted comparison select its binade; divide n*2^(-scale) by d, with
scale=max(floor(log2(n/d))-52,-1074). The quotient is the truncated
significand. Nonzero remainder increments in upward mode; in nearest mode
compare twice the remainder to d, resolving exact ties by quotient parity.
Downward and toward-zero retain the quotient. A strict below-half-subnormal
shortcut preserves upward rounding. The resulting ldexp is exact, with
at most 2^53 significand, including carry and subnormals. No ambient-mode
change, FloatMP production conversion or unrelated Rational API change.
Sigmoid endpoints now round n/(d+n) or d/(d+n) directly, without constructing
normalized Rational quotients. The common adaptive driver still requires
both endpoints to round identically; softplus uses the same ratio rounder.
The exponential/logarithmic recurrence and fixed85/saturation paths are
unchanged. Retain all 14 general cross-backend regression inputs and add
11 cases covering subnormal output, underflow, tiny threshold and saturation.
Independent Python integer model checked 5030 nonnegative ratios in all
four modes against Python Fraction to nearest-even binary64 plus exact
directed corrections (20120 comparisons, all pass). Includes exact ties,
subnormal and binade boundaries, and deterministic random wide ratios.
This is a mathematical model check, not execution of the C++ kernel.
Native CI and matched local benchmark pending. No propagation or CI timing.


### General activation performance — N2d: one adaptive certificate and bounded series work (27 December 2026)

N2c has 18/18 functional jobs green, Format outstanding. Remove the initial
pair of directed binary64 exp calls and the separate sentinel transform
pass. The general path now uses one adaptive exact integer certificate
starting at 96 grid bits; for negative input add ceil(3*ceil(abs(x))/2)
bits to account for exponential decay (e^2<8). The starting grid is a
performance choice, not a precision guarantee: acceptance still requires
the two exact enclosure endpoints to round identically, and ambiguity
still doubles the working width without a new cap. The exact magnitude
is computed once. The existing fixed85 fast path and special cases stay.
Stop the exp series when its retained upper term is at most one grid
unit, bounding the whole omitted tail by twice the next term at the
actual retained index; the log series stops when the first omitted upper
power is at most one grid unit and retains the same 3*power tail bound.
The upper endpoints remain outward; the lower sum discards only positive
terms, and rounding every further tiny positive term upward would merely
accumulate grid units. Reuse the same quotient rounder and transforms.
No alternate backend, production MP conversion, or public API change.

Executed a separate Python integer/Fraction model comparing early and full
series on 145 magnitudes at six widths (96,128,256,512,1024,2048): all 1740
exp/log enclosure-containment checks pass. On 67 signed general and deep
tail inputs, 536 final values (both activations, four modes) agree with the
full-series model, all 67 certify in one joint pass. Model median retained
terms 22 exp and 12 log. This is evidence about the mathematical model,
not execution or timing of the C++ implementation. Extend the existing
MP256 regression input list from 25 to 33, including small/medium signed
arguments, tails and points just outside the narrow fixed85 window. No
previous cases or assertions removed. Native CI and matched local timing
pending. No CI benchmark execution or downstream propagation.


### General activation performance — N2e: dyadic reduction and limb division (27 December 2026)

N2d has 18/18 functional checks green, Format outstanding. Maintainer's
local N2d general benchmark completed: DP nearest negative/positive
softplus 19979.156/13872.406 ns, sigmoid 19662.781/7394.531 ns.
MP53 remains faster in these four rows; tanh DP remains faster.
The ordinary activation exp series receives an exact finite binary64
magnitude, with a power-of-two rational denominator even after sign
reflection. Represent range reduction by the denominator exponent instead
of constructing successively doubled integer denominators. Select the
number of halvings from the exact bit length of twice the numerator and
whether its lower bits are nonzero. For a scaled product P and divisor
j*2^k, use P=2^k*H+L: floor(P/(j*2^k))=floor(H/j), and a nonzero
remainder is exactly (L!=0 or H%j!=0). This preserves both directed
endpoints of every recurrence term and the existing certified tail, while
eliminating repeated construction of general multiprecision divisors.
Use the shared BigUnsigned one-limb division and allocation-free sticky-bit
query; the latter also replaces the shift-back/compare in the shared
fixed-point product. No change to public arithmetic, adaptive grid policy,
term stopping rules, certificates, rounding modes, or fixed85 fast path.
Extend the MP256 four-mode activation regression with eight signed dyadic
inputs whose reduced denominators straddle a limb boundary. The 33 earlier
arguments are retained. The exact Python integer model independently
checked 7776 floor/ceil results for the decomposed division across 18 shift
sizes, 12 divisors, exact remainder boundaries and deterministic wide
random products. This checks the arithmetic identity, not native execution.
CI and local timing of N2e pending. No new CI timing or propagation.


### General activation performance — N2f.1: retain the integer grid through final rounding (27 December 2026)

N2e has 18/18 functional jobs green, Format outstanding. Before adding a
separate fixed-capacity arithmetic specialization, eliminate the remaining
Rational materialization at the boundaries of the common activation engine.
Decode the finite binary64 argument exactly into a significand and implicit
dyadic denominator; preserve the sign in the driver. The exp and log1p
recurrences now return integer endpoints at the existing common scale,
without Rational import/export. Sigmoid uses n/(S+n) or S/(S+n) directly.
Softplus adds a positive original exactly by aligning both operands to the
finer grid. Round dyadic endpoints by shift and shared guard/sticky-bit
logic, without general division. The cut is max(width-53, bits-1074, 0),
with ties to even and upward increment on any discarded bit. The ordinary
workload can reuse BigUnsigned's existing inline storage; no new parallel
arithmetic implementation, no promise of allocation-free execution for
all inputs, and no separate static-width kernel yet. Adaptive precision,
series, rigorous tails, final endpoint agreement and special cases remain
unchanged. No production FloatMP conversion or unrelated API change.

Executed a Python exact integer/Fraction model: 2000 finite binary64
magnitudes below 800 including subnormals, with exact decoding and range
reduction comparisons; 3070 dyadic rounding cases, 12280 comparisons across
all four modes versus independent Fraction-to-binary64 nearest and exact
directed corrections; exact positive grid alignment at six widths. All
assertions passed. Model checks do not qualify the C++ implementation.
Extend the MP256 four-mode regression from 41 to 49 arguments and add
independent binary64 log(2) neighbor assertions for softplus on both signs
of the least subnormal. Preserve all earlier cases. Local N2e/N2f timing
and native CI pending. The next fixed-capacity optimization should be
chosen using actual measurements, with shared recurrence and limb kernels
rather than an additional numerical engine. No downstream propagation.


### General activation performance — N2g.1: reuse the certified log(2) enclosure (27 December 2026)

The maintainer's N2f.1 benchmark (32 iterations, five samples) shows DP
faster than MP53 in every one of the 18 signed tanh/sigmoid/softplus rows.
Nearest DP negative/positive sigmoid 4411.469/2710.938 ns and softplus
6161.438/4717.438 ns. All 30 paired operation medians sum to 148714.875 ns
for DP and 174423.187 ns for MP53. The 12 activation rows for sigmoid and
softplus alone sum to 52634.126 and 98028.656 ns, respectively. Absolute
control and MP timings vary between runs. Defer a separate fixed-capacity
activation specialization: the observed inversion is resolved on this
workload without duplicating an arithmetic engine. Retain the option if
later profiling establishes a need. N2f.1 CI had 10 successful functional
checks, eight pending and Format red at initial inspection.

The remaining general DP exp/log controls are slower than MP53 in all
12 rows. In src/double.cpp the existing log_certified_positive evaluates
log_ratio_fixed(1,3,work) anew for every nonzero range-reduction exponent.
This is the same certified enclosure of log(2) for every argument at the
same grid width. Cache its immutable 128-bit first-pass interval using a
function-local static; thread-safe initialization and exact integer-only
construction do not depend on the caller's floating rounding mode. Higher
adaptive widths still use the existing series at their own width. Keep
both endpoints (not a rounded scalar), the same initial grid, range
reduction, series, tail bound, final rounding, and fallback. Extend the
existing frozen log oracle test with four cases (both signs, near one,
and largest finite) under every combination of ambient and requested
rounding modes: 64 additional exact bit-pattern checks plus ambient-mode
preservation. No changes to exp or tanh, no new benchmark executable or
CI timing. Actual native qualification and performance measurement are
pending. Next investigate exp's negative tail reconstruction and shared
limb recurrence cost, without assuming the control timing fluctuations
are regressions. Evolution and Reasoning remain deferred.


### General activation performance — N2g.2: shared exact dyadic recurrence for exp (27 December 2026)

N2g.1 available functional checks green, remainder pending; Format red.
The general exp certificate formerly materialized a grid-padded reduced
argument and multiplied each Taylor term by it. The exact reduced
argument already has a binary64 significand of at most 53 bits and an
implicit power-of-two denominator. Move the N2e quotient-by-limb-times-
power-of-two helper into numeric/detail/fixed_point.hpp and reuse it in
both the existing activation engine and the existing general exp engine.
Multiply by the one-limb significand, then apply the directed shift and
limb division. At equal working width, floor and ceiling are exactly
the same as before, including the composition of two upward roundings.
Start exp at 96 rather than 128 bits, retaining the existing 64-bit
refinement increment and endpoint acceptance criterion. No precision cap,
change to remainder bound, squaring, reciprocal reconstruction, extreme
input cases, tanh, or public API. The smaller first grid is a heuristic,
not a claim of lower elapsed time for every argument. No static-width
parallel engine. Negative-tail reconstruction is left unchanged pending
measurements rather than optimizing an unmeasured bottleneck.

Executed a Python exact integer model on 768 signed finite inputs
(boundaries around powers of two and deterministic random arguments).
All 2,304 equal-grid enclosure/term-count comparisons at 128/192/256
bits match the previous recurrence. All 3,072 final binary64 mode
comparisons match the previous adaptive model; 725 of 768 inputs certify
at the new 96-bit first grid, 43 require refinement. Separately derived
12 signed exact binary64 oracle cases using the direct positive Fraction
Taylor series on abs(x), no range reduction, a geometric upper bound of
twice the first omitted term, and reciprocal endpoints for x<0. Both
endpoints agreed in all four rounding modes, and the new model matched.
Add those 12 cases to test_floatdp_exp_extremes, including bounds wrapper
and ambient-mode preservation checks through the existing test helper.
These are executed independent model comparisons, not native C++ execution
or measured timing. Native CI and matched maintainer timing pending.
