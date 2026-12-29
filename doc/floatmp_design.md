# FloatMP — multiple-precision floating point

## Coverage and centered-kernel invariants (3 November 2026)

Share the generic/native short-word rounding policy and their finite
certificate/construction. Both paths retain the same nearest-even,
downward, upward and toward-zero semantics, including exact discarded
words. Shared policy tests now include hardware sqrt with all 16
requested/ambient rounding-mode combinations, and exact FMA cases with
zero addend or equal-width product smaller than the opposite addend.

The centered slope correction receives B=p+32<=96, denominator shift
in [1,64], strictly positive slope <=2+2^-B and offset
n<=2^(shift-ceil(B/2)). Therefore its exact product is <2^114 and fits
two native limbs. Retain the original portable multiplication under
`#else`; architecture-neutral p=32 tests exercise one-limb slopes and
two-limb endpoints. Frozen tanh(1/2+2^-32), tanh(1/2-2^-33) and
exp(1/2) outputs were independently checked with Decimal at 150 and
300 decimal digits in all four requested modes.

For p>=53, all adjusted center magnitudes are positive, occupy two limbs,
and remain in their binade when rounded. The displacement is less than
3*2^ceil(B/2)+9 while the center is >=2^(B-2). The following conservative
intervals have denominator 1024; each contains the exact center magnitude
and stays more than 17/1024 from the binade boundaries. This margin also
dominates rounding for p>=8. For p=2..7 every nearest carry midpoint is
more than 1/1024 away from these intervals; the short-window displacement
is <=2^-17 (and for p<32 only the exact center is representable).
Consequently both rounded endpoints share an exponent, including portable
short evaluations. Wide tanh endpoints stay strictly within (1/4,1/2).

| Center | Lower numerator | Upper numerator |
| --- | ---: | ---: |
| exp(+1/2) | 1688 | 1689 |
| exp(-1/2) | 621 | 622 |
| log(2) | 709 | 710 |
| tanh(1/2) | 473 | 474 |
| sigmoid(+1/2) | 637 | 638 |
| sigmoid(-1/2) | 386 | 387 |
| softplus(+1/2) | 997 | 998 |
| softplus(-1/2) | 485 | 486 |
| sin(1/2) | 490 | 491 |
| cos(1/2) | 898 | 899 |
| tan(1/2) | 559 | 560 |
| atan(1/2) | 474 | 475 |
| asin(1/2) | 536 | 537 |
| acos(+1/2) | 1072 | 1073 |
| acos(-1/2) | 2144 | 2145 |

These invariants remove unreachable representation/overflow fallbacks,
without admitting uncertified rounding. Unequal short significands and
unequal wide magnitudes still decline to the adaptive certifier.

For sqrt at p<=53, the scaled radicand has <=53 significant bits and
converts to binary64 exactly. On IEC-60559 doubles, sqrt rounded in any
ambient mode lies between the exactly representable integer floor root
and that integer plus one. One decrement if its square is too large is
therefore sufficient. Other double formats and targets without native
128-bit arithmetic retain the general integer square-root path.

The tiny sigmoid predicate now compares precision to the magnitude of
its exponent without overflowing either type. Tiny softplus uses the
shared adaptive certifier: if |x|<2^-(work+16), widen a log(2) interval
by that radius using the derivative bound 0<softplus'(x)<1. Otherwise
import x exactly; at that point the import fits the current working
scale. This replaces a separate loop with unreachable resource guards
and preserves correctness if additional refinement makes x significant.
Tests cover both signs around this cutoff, at exponent -1000000 and at
the minimal signed exponent, including LLP64-safe exponent magnitude
arithmetic. Nested test scopes identify requested/ambient modes and input
exponents.

**Verification:** AppleClang 21, Debug, COVERAGE=ON,
WARNINGS_AS_ERRORS=ON, BUILD_PYTHON_BINDINGS=ON, all 21 CTest entries
pass. The complete measured source set has 3044/3044 functions,
12368/12368 lines and 4815/4815 branch outcomes; FloatMP contributes
298/298 functions, 3168/3168 lines and 1382/1382 outcomes. Regions
remain a secondary metric. A separate build with __SIZEOF_INT128__
undefined verifies the portable arithmetic paths on the same host;
this is not a claim that Windows or Linux CI has completed.


## Shared activation test naming fix (3 November 2026)

The common `test_sigmoid_softplus` fixture for FloatDP and FloatMP now
uses `logarithm_argument` instead of the local variable `two` when
checking `softplus(0)=log(2)` and the tiny-argument regression. This
avoids `-Wshadow` against the existing namespace constant
`Ariadne::two`. Assertions, test inputs and numeric algorithms are
unchanged. Build verification remains subject to CI.


## Sigmoid and Softplus short-centered kernel (3 November 2026)

Reused `FloatMPShortTranscendentals` as introduced for `tanh`
rather than requiring fresh `Fraction`/Taylor evaluation on every
call. Cached, outward dyadic centers for `sigmoid(+/-1/2)` and
`softplus(+/-1/2)` are constructed once per precision and thread;
the derivative enclosures are computed from sigmoid and its
complement. Runtime evaluations in the existing short window use
native `BigUnsigned` slope correction, endpoint rounding and
the existing `certified_endpoints` equality test.

The mathematical derivatives satisfy
`0<sigmoid'(x)<=1/4`,
`|sigmoid''(x)|<=1/4` and
`0<softplus''(x)<=1/4`. A two-unit dyadic error allowance
encloses the quadratic remainder and directed slope rounding in
the centered region. Other arguments continue to use the earlier
general certified-refinement logic; this is a deliberate **fast
specialization**, not an assertion of uniformly low latency.

Public API and benchmark labels remain unified by function
(`sigmoid`, `softplus`), with one operation per rounding mode.
The old 32-point near-half input pool should now exercise the fast
kernel after its initial cached-center construction. MP performance
at wider precisions and off-center inputs still requires measurement.

**Validation:** Existing special-value and interval tests remain,
plus the shared 32-point operation regression. Build, CTest and
unchanged default benchmark completion remain to be verified.


> **Current design perspective — October 2026.** This journal treats each native arithmetic component as an autonomous implementation. Progress is measured by exact, independently generated oracles, cross-platform regression tests, absolute operation latency, and speedups between revisions of the *same* algorithm. Historical cross-backend performance ratios and retired adapter details are omitted; mathematical proofs and native implementation decisions are retained.

This is the living design and implementation journal for the native `FloatMP`
backend. Keep this document synchronized with every **FloatMP** change.
For `FloatDP` architecture, the independent certified binary64 kernel,
D1–D6 optimizations and their benchmark results, see the separate
[`floatdp_design.md`](floatdp_design.md).
The shared unsigned-limb arithmetic development is tracked on `remove-gmp`; see
[`big_unsigned_design.md`](big_unsigned_design.md) for the shared unsigned limb core,
[`integer_design.md`](integer_design.md) for signed Integer and
[`rational_design.md`](rational_design.md) for Rational.

## Activation regression: shadow warning and benchmark parity (3 November 2026)

Renamed the local multiple-precision `two` variable in the
near-zero softplus certification branch to `logarithm_argument`,
avoiding shadowing the existing namespace-level `Ariadne::two`
constant reported with `-Wshadow`.

The shared 62-operation benchmark suite is deliberately unchanged:
the issue lies in per-call activation cost rather than sample count
or measurement infrastructure. The new regression test exercises
all 32 existing benchmark inputs for both signs (in correctness tests, not separate benchmark rows) and all three
measured rounding modes, including FloatMP. FloatDP's corrected
certification remains independent of FloatMP.

Validation through CI and timing remain pending; do not claim the
reported hang solved until the benchmark completes on representative
builds with its original workload.

## Sigmoid and Softplus: native correctly rounded activations (3 November 2026)

Two independent scalar operations were added using the existing
`FloatMP` certified exact-rational interval refinement. Sigmoid is
`1/(1+exp(-x))`; softplus is `log(1+exp(x))`. The implementation
avoids the unstable direct formulas: an outward exponential enclosure
is transformed using monotonic rational expressions, and softplus
uses `max(x,0)+log(1+exp(-abs(x)))`. Its logarithmic correction is
bounded using the native rational `log_series` and the inequality
`u-u*u/2 <= log(1+u) <= u` for small nonnegative `u`.

Special-value and saturation branches preserve the stated rounding
direction. A bound derived from the derivative of softplus controls
extremely small arguments without generating an enormous dyadic
rational. Validation must separately cover exponents far beyond common
neural-network inputs; resource limits and performance are not proof.

The shared `benchmark_backend_workload.hpp` battery grows from 56 to
62 cases and supplies both original benchmark executables. The 6 new
cases cover sigmoid and softplus, each with nearest/down/up rounding; timings are comparable only
under matched machine, build and workload conditions.

**Tests:** `test_float_rounding` exercises FloatDP and FloatMP at 64
and 192 bits, including special values, directed monotonicity and tiny
arguments. `test_float_bounds` checks FloatDP and FloatMP (53 and 128
bits) enclosure endpoints. Status: code and tests prepared; no local
Ariadne build was possible in the current runtime because GitHub DNS
resolution is unavailable. CI compilation/results remain unverified.

## Active implementation policy — architecture-specific substrate (18 October 2026)

**CURRENT, superseding earlier architecture-neutrality restrictions
ONLY for the internal native multiprecision substrate:**
independently developed, explicitly documented ARM64/AArch64 and
x86-64 fast paths are now **permitted**. Keep a fully correct
portable C++20 implementation and test it as a first-class
reference, not merely as a rarely compiled fallback.
This is the user's deliberate exception to the original
"no hardware-architecture-specific implementation" rule
recorded earlier in this journal. Earlier historical
commit notes remain historical, not current prohibitions.

No third-party multiprecision engine may be integrated or copied.
**The low-level unsigned limb substrate is SHARED** across
the future GMP-free `Integer` (replacing `mpz_t`),
`Rational` (replacing `mpq_t`) and `FloatMP`:
it belongs to the common internal numeric arithmetic layer
described in `big_unsigned_design.md`, `integer_design.md` and `rational_design.md`, NOT solely
inside `FloatMP`. Shared generic primitives may have
their own properly documented internal source files.
**Only FloatMP-specific** representation, rounding,
fixed-point certification and floating-point algorithms
must stay inside the existing `FloatMP` class and its
`floatmp.hpp`/`floatmp.cpp` implementation.
No independent third-party engine, public backend abstraction,
or duplicated FloatMP-specific source files.
The optimization boundary is **shared limb primitives**,
not architecture-dependent floating-point semantics:
one exact mathematical and rounding contract for all
implementations.
Architecture-specific code must pass the detailed documentation,
dispatch, correctness, and performance requirements in
"Architecture-specific limb kernels: mandatory engineering
contract" later in this document.

## Public types and precision contract

- **`FloatMP = Float<MultiplePrecision>`** provides native, correctly
  rounded multiple-precision arithmetic.
- `MultiplePrecision` counts significant **bits**, not multiples of
  machine-double precision. Supported examples include 7, 53, 113,
  127, 256 and 1000 bits.
- The floating-point value has an explicit precision and exponent
  with no per-operation backend dispatch.

The name 'multiple precision' describes user-selectable significance,
not an infinite exponent range or unlimited resources.

## Representation

A finite nonzero number is represented as

```
value = (-1)^negative * significand * 2^exponent
```

with an integer significand and explicit precision in bits. A normalized
nonzero value has exactly the requested number of significant bits.
The exponent is a signed 64-bit integer in the initial kernel; checked
overflow raises an exception. Separate flags represent positive/negative
zero, positive/negative infinity, and NaN.

For the first implementation, GMP `mpz_t` supplies integer storage.

## Rounding contract

Supported initial modes: nearest-even, toward negative infinity,
toward positive infinity, and toward zero. A rational numerator /
denominator is converted by:

1. determining the binary magnitude/exponent;
2. scaling to a `p`-bit significand;
3. integer quotient and remainder;
4. comparing twice the remainder with the divisor for nearest-even;
5. applying directed rounding according to sign;
6. normalizing on significand carry and adjusting the exponent.

Exact values should remain exact. Special-value rules must follow
the floating-point contract (including signed zeros, NaN, infinities,
and cancellation). The implementation must not round twice; `fma`
requires one rounding after exact multiply-and-add.

## Performance roadmap

The exact-integer baseline is deliberately simple and may allocate
large temporaries. Optimization must preserve **correctly rounded**
results under all four supported rounding modes, including difficult
cases; no optimization may silently weaken the enclosure/certification
contract.

Priority based on the 16 October 2026 same-host benchmark:

1. **Transcendentals first:** replace repeated exact `mpq_t` Taylor
   operations with fixed-point `mpz_t` series evaluation and explicitly
   propagated outward errors; accelerate argument reduction and the
   `atan`/`asin`/`acos` dependency chain.
2. Evaluate binary/rectangular splitting, reusable certified constants
   (particularly `pi` and `log(2)`), and efficient argument reduction
   *after* obtaining reliable per-operation profiles. Reuse must not
   depend on mutable global rounding state.
3. Optimize `add`, `mul`, `div`, `fma`, conversion, and comparison
   using limb-oriented fast paths, bounded exponent alignment,
   preallocated scratch integers, and fewer temporary allocations.
4. Profile separately at 53, 128, 256, and 1024 bits, including
   exceptional, exact, boundary, and hard-to-round cases.

The first fixed-point step for `log` is implemented, but an observed
speedup is **not** yet established; see the decision record below.
The long-term objective is to remove GMP from the native arithmetic
implementation while retaining all certified rounding guarantees.

## Verification and performance methodology

FloatMP is validated as a standalone implementation. Independent,
source-keyed exact oracles certify four rounding modes, signed zeros,
exceptional values, boundary inputs and hard-to-round transcendental cases.
The numerical test suite also checks that rounding state is preserved.
CI runs Debug/Release, platform checks and sanitizers.

Benchmark evidence is recorded as **absolute latency per operation and
precision**, together with within-FloatMP improvements between successive
revisions. Identical input pools, warmed runs, separate correctness checks,
and explicit sample counts are necessary before making performance claims.
The native integer substrate is profiled independently by operation and
architecture; benchmark outcomes never justify weakening exact tests.

## Status and limitations (updated 16 October 2026)

- `FloatMP = Float<MultiplePrecision>` is a direct, usable public specialization with native basic
arithmetic, conversions, square root, exponential, logarithm, trigonometry and `pi`, along with
substantial compatibility with Ariadne's shared Float suites.
- Implementation now resides in **one translation unit**: `src/floatmp.cpp`. The former
`floatmp_exp_log.cpp` and `floatmp_trigonometric.cpp` were merged and removed from CMake. The
transcendental code shares one exact `Fraction` and `Interval` representation while retaining
function-specific internal namespaces.
- The original kernel is based on GMP integers; most transcendental series are still based on
expensive GMP rational intermediates. The first exception is the new fixed-point `log_series`.
Extreme exponents, range conventions, correctness of directed conversions and hard-to-round behavior
need continued verification.
- Initial native-operation profiling identified logarithm, inverse trigonometry,
  and rational intermediate allocation as the dominant costs. The fixed-point
  redesign is assessed against the native baseline at each precision; older
  cross-implementation ratios are not a useful measure of native progress.
- CI for commit `8eb5c97` has succeeded on the listed Linux and macOS configurations, but Windows
Release and Codecov checks are failing; full cross-platform validation is **not** complete.
- Historical sections below describe decisions *at the date made*. A historical statement that an
operation was absent or lived in a separate file must not be mistaken for current implementation
status.

## Changing the architecture

Update this manual whenever representation, rounding, exponent limits, allocation strategy, tests,
benchmark methodology, or public names change.

## Coverage-driven regression tests

The macOS LLVM coverage report dated 2026-10-15 identified untested
integer conversion, exact halfway rounding, negative denominators,
invalid rounding modes, exceptional rational conversion, assignment,
swap, signed zeros, and NaN/infinity arithmetic. These are now exercised
by the dedicated `test_floatmp_edge_cases` C++ executable, alongside
`test_floatmp` (randomized exact arithmetic).

The implementation is declared in the sole `numeric/floatmp.hpp` header;
there is no `detail` directory and no separate kernel header. The
public `FloatMP` class remains distinguishable from the
not-yet-implemented public specialization `Float<MultiplePrecision>`.

In an isolated Clang/LLVM instrumented build with both C++ test
executables, `src/floatmp.cpp` achieved 100% line coverage and about
98.7% branch coverage. These figures do not describe the entire Ariadne
project, and some infeasible platform-dependent overflow branches remain.

## Coverage integration

The internal implementation is compiled into `NUMERIC_SRC` unconditionally; `test_floatmp` and
`test_floatmp_edge_cases` are in the normal CTest test list, so the CI `coverage` target exercises
and instruments `src/floatmp.cpp`.

Build and run the kernel test:

```sh
cmake --build build --target test_floatmp
ctest --test-dir build -R '^test_floatmp$' --output-on-failure
```

The kernel is a prototype using GMP limbs. Comparison with and hard-to-round transcendental
validation are still pending.

## Coverage report of 15 October 2026, 21:32

The attached LLVM report `Archivio 74(1).zip` confirms:

| Source | Functions | Lines | Branches |
| --- | --- | --- | --- |
| `src/floatmp.cpp` | 16/16 (100%) | 118/118 (100%) | 152/154 (98.70%) |
| `include/numeric/floatmp.hpp` | 23/27 (85.19%) | 63/75 (84%) | 19/26 (73.08%) |

The four uncovered header functions are the `MultiplePrecision`
constructors, `bits()` accessor and equality operator. The
`precision_tag()` checks in `test_floatmp_edge_cases` now exercise both
constructors, equal and unequal instances, and non-power-of-two bit counts.
The new tests require a fresh coverage run to confirm their effect.

Remaining uncovered kernel paths concern checked exponent arithmetic, oversized shifts and integer
size limits. Forcing extraordinary memory allocation just to exercise platform-specific overflow is
not a correctness test. Coverage is not evidence of fully correct arithmetic: additional independent
boundary and independent exact-oracle checks remain necessary.

## Coverage report of 15 October 2026, 21:37

The next uploaded coverage report, `Archivio 75(1).zip`, confirms
that the new precision-tag tests cover all 27/27 functions in
`include/numeric/floatmp.hpp`. Header lines improved from 63/75
(84%) to 69/75 (92%), while branch coverage stayed at 19/26
(73.08%). The remaining six uncovered header lines are checks for
exceptional 64-bit exponent/shift and huge-operand bounds that are
unreachable or resource-intensive via the ordinary public kernel API.

`src/floatmp.cpp` remains 118/118 covered lines, 16/16 functions,
and 152/154 branches. The uncovered branch in `fma` involving two
infinities with the same sign can be tested without artificial inputs;
one other reported branch is related to the zero-remainder rounding
path. Coverage alone does not establish correct rounding or stability.

## Follow-up coverage tests (15 October 2026)

The updated `test_floatmp_edge_cases` exercises same-sign infinite FMA,
classification of finite nonzero/zero/NaN, precision validation and
positive/negative exponent overflow. These represent genuine arithmetic
contracts, not fabricated coverage hooks.

An isolated Clang coverage run of the equivalent test cases together with
the randomized tests gave 100% line coverage and 99.35% branch coverage
for `src/floatmp.cpp`, versus 98.70% previously. Header branch coverage
improved from 73.08% to about 80.77%; the remaining paths include
`checked_sub` with the minimum signed exponent, shifts outside the
supported type range and bit lengths exceeding 2^63-1. Some of those
conditions cannot arise with feasible inputs on 64-bit builds; they must
be distinguished from missing tests, not bypassed merely for coverage.
The CI report on this commit has not yet been run.


## Coverage report of 15 October 2026, 21:51

The attached `Archivio 76(1).zip` reports 100% line/function coverage for
`src/floatmp.cpp` and 153/154 covered branches (99.35%).
For `include/numeric/floatmp.hpp`, coverage is 27/27 functions,
69/75 lines (92%) and 21/26 branches (80.77%).

A missing branch in `checked_sub` is reachable through a finite,
normalized `FloatMP` value with exponent `INT64_MIN`.
`test_floatmp_edge_cases` now tests construction of that value, correct
finite division yielding an exponent near `INT64_MAX`, and exceptional
cases when exact rational conversion or another division would overflow.
These cases require only tiny GMP significands, not enormous allocations.

The uncovered source branch inside `if (mpz_sgn(r))` is shown twice
by LLVM's instrumentation at the same source location. The reported
zero-count arm may be a duplicate branch region; ordinary exact and
inexact quotients are already exercised extensively. We do not mutate
correct arithmetic solely to increase the reported percentage.

The shift-bound and bit-length guards cannot be triggered with feasible
operands on the current 64-bit target: `mp_bitcnt_t` spans at least the
entire nonnegative int64 exponent range, and an actual GMP integer with
more than `INT64_MAX` bits would require unattainable storage.


## Coverage report of 15 October 2026, 21:59 (Archivio 77)

Source-based LLVM coverage from the provided archive:

| Source | Functions | Lines | Regions | Branches |
| --- | --- | --- | --- | --- |
| `src/floatmp.cpp` | 16/16 (100%) | 118/118 (100%) | 254/255 (99.61%) | 153/154 (99.35%) |
| `include/numeric/floatmp.hpp` | 27/27 (100%) | 71/75 (94.67%) | 74/77 (96.10%) | 22/26 (84.62%) |

This confirms the `INT64_MIN` tests added previously increased
header coverage from 69/75 to 71/75 lines, and from 21/26 to
22/26 branches. The uncovered locations have been inspected in the
LLVM-generated HTML and `branches.txt`:

- `floatmp.hpp:64-66` — `shift_amount()` throws for negative values
  or values exceeding `mp_bitcnt_t`. Its callers pass nonnegative
  checked exponent differences. On the 64-bit target `mp_bitcnt_t`
  can represent the full nonnegative signed-int64 range, so neither
  exception arm has a feasible caller through the tested API.
- `floatmp.hpp:71-73` — `bit_length()` would throw only if a GMP
  integer had more than `INT64_MAX` binary digits. Such an operand
  is not practicable in memory. These are the **only four uncovered
  executable header lines**.
- `floatmp.hpp:114` — two coverage records for the same `is_zero()`
  expression show the zero case absent in one instrumented instance
  but present **40 times** in another. This is not an untested
  arithmetic case: zero classification is exercised.
- `floatmp.cpp:23` — two coverage records exist for the same
  `if (mpz_sgn(r))` expression. One reports 0 true hits; the other
  reports approximately **134,000 true** and **21,700 false** hits.
  The true/false cases of the implemented rounding condition are
  demonstrably covered; the missing record appears to be a
  multi-instance instrumentation artifact.

**Decision:** Keep these safety checks and do not introduce impossible
huge operands or weaken invariants to satisfy instrumentation counters.
The realistic kernel correctness tests and coverage pass are now ready
for the next development stage. This does **not** certify the unimplemented
public `Float<MultiplePrecision>` interface or correctly rounded
transcendental functions.

## Direct class integration (October 2026)

The temporary kernel class was removed. `Float<MultiplePrecision>` now owns GMP significand
storage, precision, exponent, sign and special-value state directly; `FloatMP` aliases the
specialization. The existing tests exercise its elementary arithmetic methods and special values
without a wrapper. Public constructors for integers/rationals, exact rational conversion and
comparisons have been introduced. The old coverage numbers describe the pre-refactor kernel, so a
fresh report is required. Final goal remains 100% line, function and branch coverage without
weakening safety checks.


## Coverage report 78 (15 October 2026, 22:27)

After replacing `FloatMPKernel` with `Float<MultiplePrecision>`, the
uploaded `Archivio 78(1).zip` reports:

| File | Functions | Lines | Branches |
| --- | --- | --- | --- |
| `src/floatmp.cpp` | 23/25 (92.00%) | 150/175 (85.71%) | 165/194 (85.05%) |
| `include/numeric/floatmp.hpp` | 29/46 (63.04%) | 73/113 (64.60%) | 22/46 (47.83%) |

This is an expected coverage drop from adding API entry points, not
evidence that earlier randomized arithmetic tests ceased running. The
new `public_comparisons()` and `public_rounding()` C++ tests exercise
ordered and unordered `cmp`, all six comparison operators, ADL-visible
value classifiers, precision-tag NaN/infinity constructors, and explicit
rounded add/sub/mul/div/fma with both operand precision orderings.
The numbers above describe the **incoming** report, not coverage after
this change. The next report must confirm actual changes.

The remaining unrealistically-large shift/bit-length branches need
careful review, and cannot be made reachable through ordinary API inputs
without allocating impossible memory. A final 100% functions/lines/
branches target is recorded, but no current result is being called 100%.


## Coverage report 79 and integer-constructor cleanup (15 October 2026)

The received `Archivio 79.zip` measures:
- `src/floatmp.cpp`: functions 25/25, lines 169/175, branches 192/194.
- `include/numeric/floatmp.hpp`: functions 46/46, lines 109/113, branches 42/46.

The six uncovered source lines belong to the `int64_t` constructor's
impossible decimal parse failure and its manual cleanup exception path.
The constructor now imports the binary magnitude using GMP, with RAII
cleanup and sign treatment that safely handles `INT64_MIN`. This
eliminates unnecessary string conversion and redundant error handling,
rather than manufacturing test failures just to boost coverage.
Tests exercise zero, `INT64_MIN` and `INT64_MAX` as exact rationals.

The remaining header guards reject impractically large shifts and
significands on 64-bit targets. They are preserved until an appropriate
testability/design solution is established. The requested **100% function,
line and branch** coverage is still the final acceptance criterion,
not a currently achieved measurement. Existing numbers require a fresh
coverage run after the change.

## Windows MSVC and GMP predicate portability

On Windows x64, C++ `long` is 32 bits, whereas `std::int64_t` is 64 bits.
The GMP function `mpq_cmp_si` takes a `long`, so passing `INT64_MIN`
or `INT64_MAX` loses information and triggers MSVC C4244 under `/WX`.
The boundary tests now compare exact rationals against independently
parsed decimal values via `mpq_cmp`, without narrowing. The source also
uses `mpz_cmp_ui(..., 0)` to test nonnegative GMP remainder and
significand for zero. This is equivalent under the current representation
invariant, avoiding incidental sign checks from the `mpz_sgn` macro.
The change requires a new Windows build and coverage run to confirm.


## Coverage report 81 (16 October 2026, 09:43)

The uploaded `Archivio 81(1).zip` contains the following LLVM coverage
figures for the FloatMP files:

| Source | Functions | Regions | Lines | Branches |
| --- | --- | --- | --- | --- |
| `src/floatmp.cpp` | 27/27 (100%) | 265/265 (100%) | 337/340 (99.12%) | 196/197 (99.49%) |
| `include/numeric/floatmp.hpp` | 46/46 (100%) | 162/166 (97.59%) | 119/124 (95.97%) | 43/47 (91.49%) |

**Important:** The table columns follow LLVM's output order: functions,
regions, lines, branches. Both files have 100% function coverage.
The source has 100% region coverage but still **three uncovered lines**
within a macro expansion; the exact meaning of the counters is determined
from the LLVM HTML, not the previous summary table.

The last missing source branch is an internal implementation path in
`mpz_cmp_ui(remainder, 0)`. Likewise, `is_zero()` in the header
has a duplicate macro expansion branch. Both the zero and nonzero
conditions are already exercised by the tests. They are changed to
`mpz_size(value)` tests, which are equally exact for GMP zero
classification and have no internal signed-comparison branch. The
operation is O(1); it reads the number of limbs. A small Clang
coverage instrumented C++ program confirms both zero/nonzero outcomes
and compilation with warnings as errors. CI coverage on the updated
repository is pending.

Remaining uncovered header lines correspond to the exception guards in
`shift_amount` and `bit_length`. Their safety checks are preserved:
negative/oversized shifts and integers with more than `INT64_MAX` bits
cannot be produced by normal tested paths on 64-bit macOS. Achieving
100% functions/lines/branches must never require weakening these guards
or allocating impossible operands. A separate design review for testing
the checked conversions will be needed.


## Review of coverage 82 and meaningful bounds checks (16 October 2026)

The attached `Archivio 82(1).zip` reports:

| File | Functions | Lines | Branches |
| --- | --- | --- | --- |
| `src/floatmp.cpp` | 27/27 (100%) | 333/333 (100%) | 194/194 (100%) |
| `include/numeric/floatmp.hpp` | 46/46 (100%) | 115/117 (98.29%) | 41/44 (93.18%) |

The three remaining header branches all concern `shift_amount()` or
`bit_length()`. Their safety arguments are **not** interchangeable:

- The shift helper is called with nonnegative values as an invariant of
  the arithmetic and checked exponent differences. The negative-input
  check was redundant. The check that the nonnegative shift fits
  `mp_bitcnt_t` matters only when that type has fewer value bits than
  the signed exponent. It is now conditional at compile time.
- GMP's `mpz_sizeinbase` yields an unsigned `size_t` length. On 64-bit
  targets this value can exceed `INT64_MAX` in type semantics even
  though allocating an actual integer that large is unrealistic.
  The narrowing protection remains and is extracted into
  `floatmp_exponent_from_bit_length(size_t)`, exercised directly by C++
  boundary tests without allocating a giant GMP integer.

This is a correctness-driven simplification, not a blanket removal of
checks to satisfy coverage. The next full CI report must verify the
updated totals on macOS and Windows. The goal remains 100% for
functions, lines, and branches across the completed FloatMP implementation.


## First comparable benchmark slice (16 October 2026)

These run at 53, 128, 256 and 1024 bits and use the same operand pool for each backend. The C++
benchmark emits per-operation timings and geometric-mean/weighted slowdown.

The differential conformance test similarly compares the two backends on exact rational results for
elementary arithmetic and four rounding modes.

This benchmark is a baseline for optimization, **not a claim of parity for transcendentals or the
entire floating-point interface**.

Build:

```sh
cmake -S . -B build-dual -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_PYTHON_BINDINGS=OFF \
    -DBUILD_NUMERIC_MIGRATION_BENCHMARKS=ON \
    -DBUILD_FLOATMP_COMPARISON=ON
cmake --build build-dual --target benchmark_compare_multiple_precision_backends test_float_multipleprecision_backends
ctest --test-dir build-dual -R '^test_float_multipleprecision_backends$' --output-on-failure
./build-dual/benchmarks/benchmark_compare_multiple_precision_backends 300 7 --summary-only
```

The dual configuration is not yet verified against the full Ariadne
CMake environment by this development session; CMake must not compile
`src/floatmp.cpp` twice. After building, recheck all coverage metrics
because every added source branch must eventually be covered.


## Native square root and integer powers (16 October 2026)

After the preceding all-green 100% test and coverage report, the next
implementation block introduces native `sqrt(rounding_mode, FloatMP)`
and `pow(rounding_mode, FloatMP, Nat)`:

- `sqrt` constructs exact dyadic lower/upper bounds using GMP integer division and `mpz_sqrt`. It
increases working precision until both certified endpoints round identically to the destination
format. It never uses or an unverified `double` result. A bounded resource guard throws rather than
returning an uncertain result.
- `pow` computes the exact numerator and denominator powers with GMP and rounds the resulting
rational once; zero/infinity/NaN and signed zero have explicit cases.

These two operations are included in the dual-backend differential
test and benchmark slice alongside elementary arithmetic. More
advanced transcendentals (`exp`, `log`, trigonometric functions, π)
are **not implemented or benchmark-comparable yet**. The
`BUILD_FLOATMP_COMPARISON` option remains temporary until those
native implementations and tests exist. Consequently benchmark
measurements cannot yet be described as the complete set requested.

Coverage must be re-established for the newly added functions; the
previous 100% result covered the earlier implementation only.


## Coverage 83 and exact square-root algorithm (16 October 2026)

The uploaded `Archivio 83(1).zip` shows `floatmp.hpp` at 100%
functions (47/47), lines (113/113) and branches (40/40). For
`src/floatmp.cpp`, functions are 35/35 (100%), lines 402/406
(99.01%), and branches 220/228 (96.49%). The uncovered cases arise
principally from the first iterative implementation of `sqrt` and
additional special-value combinations in `pow`.

The iterative rational enclosure square root was replaced with direct
`mpz_sqrtrem` on a suitably shifted positive normalized significand.
Its remainder gives exact information about whether the root is integral;
nearest-even is decided by comparing `4*N` with `(2*q+1)^2`. The
midpoint equality cannot occur for integral `N`, since the right side
is odd. Upward increments for nonzero remainder, while downward and
toward-zero truncate; any significand carry is normalized. Exponent
halving uses mathematical floor and checked integer arithmetic. Signed
zero, infinity, NaN and negative input cases remain explicit.

An independent standalone C++ GMP property harness executed 237,000 normalization and
directed-enclosure cases across 2..80-bit precision. It is not a substitute for the complete Ariadne
build or full independent exact-oracle regression. The previous arbitrary 2048-bit iteration limit,
convergence failure and excessive precision guard are no longer part of the algorithm. Edge tests
now include multiple rounding modes and signed special-value cases. The full coverage result must be
regenerated for this updated version.


## Coverage report 84 (16 October 2026, 10:58)

The uploaded `Archivio 84(1).zip` reports full function coverage for
`FloatMP`. `include/numeric/floatmp.hpp` reaches 47/47 functions,
113/113 lines and 40/40 branches. The new `src/floatmp.cpp` has
32/32 functions, 356/361 lines and 241/246 branches covered.

The missing executable lines are the invalid square-root rounding-mode
exception and the significand carry normalization. The new edge-case
tests exercise both, together with inexact rounding toward zero. In
particular, sqrt(255) at eight bits rounds upward to 16, necessitating
the carry and exponent normalization; the precise boundary was verified
with a standalone C++/GMP integer-square-root check. Three additional
uncovered branch records in the Rational constructor were duplicated
LLVM counters with zero executions while the corresponding other
instances already demonstrate both sides (NaN, infinities and signs).
No production code is altered merely to inflate such duplicate counters.
A fresh full CI coverage run must confirm the new totals.


## Native exp/log with exact rational enclosures (16 October 2026)

The first transcendental block adds native `exp` and `log` in `src/floatmp_exp_log.cpp`, registered
in `NUMERIC_SRC`. They do not invoke and do not use floating-point approximations to determine the
rounding bit. Taylor sums and their rigorous remainder bounds are represented by GMP rationals.

For `exp(x)`, repeatedly halve the argument until `|x| <= 1/2`;
the Taylor remainder is bounded by twice the first omitted term.
Positive interval squaring then reverses the argument reduction.
For `log(x)`, scale the positive argument by powers of two into
`[1/2,2]` and use the exact atanh series
`log((1+z)/(1-z)) = 2 sum(z^(2n+1)/(2n+1))` for `|z| <= 1/3`,
combining an enclosure for `log(2)` when necessary.

Working precision increases until both interval endpoints round to the
same `FloatMP` at the requested precision and rounding mode. This
makes the result certifiably correctly rounded whenever the procedure
terminates. Certain extreme inputs are intentionally rejected by
resource guards instead of returning an uncertified value. This first
correctness-oriented implementation allocates large GMP rationals and
is **not yet performance optimized**.

The differential oracle test now includes `exp` and `log` for four rounding modes and the benchmark
includes both operations. `sin`, `cos`, `tan`, `atan`, `asin`, `acos` and `pi` remain missing, so
the dual-backend opt-in must not yet be removed. Newly added branches will need a fresh coverage
report.


## Permanent native benchmark configuration (16 October 2026)

No CMake variables `BUILD_FLOATMP_COMPARISON` or `BUILD_NUMERIC_MIGRATION_BENCHMARKS`, and no
`ARIADNE_NUMERIC_ENABLE_FLOATMP` preprocessor macro, are used by the benchmark or the dedicated
differential test. The configuration submodule registers `benchmarks/` once.

The C++20 compile-time `HasTrigonometricOperations<FloatMP>`
capability check is a **temporary completeness gate**, not a
build-configuration flag. Until native `sin`, `cos`, `tan` and
`atan` exist, the benchmark measures both implementations on
the same common operation set (including `sqrt`, `exp`,
`log`, and integer `pow`), and emits a diagnostic explaining that
the complete trigonometric comparison is not yet available.
When those native signatures exist, the benchmark automatically
includes the operations for **both** backends. The differential
test uses the analogous `HasAdvancedFunctions` check for
`sin`, `cos`, `tan`, `asin`, `acos`, `atan`, and π.

This change does not claim that missing transcendental functions have been implemented.

Typical build, without any benchmark/comparison option:

```sh
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release --target benchmark_compare_multiple_precision_backends test_float_multipleprecision_backends
ctest --test-dir build-release -R '^test_float_multipleprecision_backends$' --output-on-failure
./build-release/benchmarks/benchmark_compare_multiple_precision_backends 300 7 --summary-only
```

Historical references to build flags in earlier sections describe
prior states of this development branch, not the current build contract.


## Complete native trigonometric interface and certification (16 October 2026)

The native `Float<MultiplePrecision>` specialization now implements the entire set of operations
requested by the comparison benchmark: `sin`, `cos`, `tan`, `atan`, `asin`, `acos`, and `pi`, in
addition to the existing `sqrt`, `exp`, `log`, `pow`, elementary arithmetic, conversions and
comparisons. The benchmarks and differential tests no longer have temporary capability gates: they
instantiate **both** backends and exercise the full operation set.

Native trigonometry uses GMP rational enclosures and certified remainders:
- Taylor series for sine and cosine on `[-1, 1]`, with error bounded by
  the first omitted alternating term. Larger arguments are halved and
  reconstructed by double-angle identities with interval arithmetic.
- Arctangent is reduced to `[-1/2, 1/2]` with the exact identities
  `atan(x) = pi/4 + atan((x-1)/(x+1))` and
  `atan(x) = pi/2 - atan(1/x)`; each reduced series has a rigorously
  bounded alternating remainder.
- Pi uses Machin's identity
  `pi = 16 atan(1/5) - 4 atan(1/239)`.
- Inverse sine uses `asin(x) = 2 atan(x/(1+sqrt(1-x^2)))`, where
  the rational square-root interval is computed by integer division
  and `mpz_sqrt`. Inverse cosine uses `pi/2 - asin(x)`.
- Tangent divides certified sine/cosine intervals, explicitly rejecting
  an unresolved denominator enclosure containing zero.

For every finite nontrivial input, the implementation increases its
internal precision until **both** endpoints round to the same FloatMP
under the requested mode. No approximate final result is accepted if
the enclosure straddles a rounding boundary. Domain errors and special
values are treated explicitly; `atan(±inf)`, `asin(±1)`, and
`acos(-1)` use the same certified pi/2 or pi enclosures, not large
finite surrogates. Resource guards may throw for extremely large inputs
rather than return uncertified values.

This initial algorithm is correctness-oriented, with expensive rational temporaries and an adaptive
precision loop. It is not optimized for benchmark speed, and does not promise termination for every
theoretical hard-to-round input. The previously achieved 100% coverage applies only to the earlier
implementation; all newly introduced functions, lines and branches must be covered in subsequent
reports.


## Independent FloatMP test targets (16 October 2026)

The explicit dual-backend *performance* comparison remains the benchmark's responsibility.

Clang compilation failures in `test_floatmp_edge_cases.cpp` caused by
unqualified `16_bits` literals were fixed by explicitly constructing
`MultiplePrecision(std::size_t{16})`. Missing default handling for
new `half_pi` and `negative_half_pi` switch cases in
`floatmp_trigonometric.cpp` was fixed as well.


## Benchmark-driven optimization: direct binary comparison (16 October 2026)

The previous implementation converted both operands to GMP rationals and compared their canonical
numerators and denominators. This is unnecessary because FloatMP stores signed binary significands
and exponents directly.

The optimized comparison now classifies NaN/infinities/signed zeros, compares signs, then compares
the most significant binary positions from the significand bit lengths and exponents. Matching
positions are resolved by truncating the lower-exponent significand and examining any discarded
nonzero low bits; otherwise no GMP temporary is required. The exponent-gap calculation uses unsigned
subtraction, avoiding signed overflow across the full int64 range, and large exponent gaps never
trigger enormous shifts. The result is inverted for negative operands. This is independent of and
does not convert to `Rational`.

An independent GMP rational oracle test compares thousands of
randomized mixed-sign, mixed-scale, mixed-precision operands against
the new direct comparator, including signed zeros and equality.

This addresses one measurable overhead only. The remaining large
slowdowns in `exp`, `log`, `atan`, `asin` and `acos` come
primarily from full-precision `mpq_t` operations within each Taylor
series iteration. The next optimization stage should use bounded
fixed-point `mpz_t` arithmetic with certified interval error,
binary-splitting / faster convergence, and caching reusable constants
such as pi (without sacrificing rounding correctness).
No post-change benchmark improvement or full coverage is claimed
until verified by a fresh build and run.


## Broad precision-regression suite and GCC namespace portability (16 October 2026)

The uploaded coverage report 86 shows that the earlier 100% goal is not
yet achieved after the transcendental implementation. In LLVM's report,
the fields are functions, regions, lines, and branches respectively:

| File | Functions | Lines | Branches |
| --- | --- | --- | --- |
| `src/floatmp.cpp` | 31/33 | 446/480 | 267/290 |
| `src/floatmp_exp_log.cpp` | 27/27 | 113/136 | 39/58 |
| `src/floatmp_trigonometric.cpp` | 43/43 | 189/219 | 94/122 |
| `include/numeric/floatmp.hpp` | 47/47 | 113/113 | 40/40 |

A dedicated `test_floatmp_precision` executable covers precisions 2, 7, 24, 53, 113, 256, and 1024
bits for elementary operations under all four rounding modes, with independently constructed
exact-rational answers. It also checks selected transcendental results at 7, 24, 53, and 113 bits
for ordered directed rounding and exact identities. Directed rounding ordering alone is *not* a
proof of correctly rounded transcendentals; more independent reference vectors remain necessary.

The enum class values are renamed to `ToNearest`, `Downward`, `Upward`, `TowardZero` and `Finite`,
`Infinity`, `NaN`. The public `ROUND_*` constants retain their names and behavior. The change is a
source API rename for clients who used the nested enumerators directly; benchmark calls through
`ROUND_*` are unaffected.

The full CI build and a fresh coverage report are required to
validate this expanded test suite and renaming. The final 100%
coverage and full-precision correctness targets remain outstanding.


## Reusing the existing Ariadne Float test suites (16 October 2026)

The authoritative behavioral contract for the independent exact oracles replacement is the
unchanged, macro-based `tests/test_float.cpp` and `tests/test_float_rounding.cpp`
(`ARIADNE_TEST_*`). New, smaller FloatMP-only tests supplement these suites but are **not
substitutes** for instantiating the historical `TestFloat<MultiplePrecision>` and
`TestFloatRounding<MultiplePrecision>` classes. The existing `ARIADNE_NUMERIC_ENABLE_FLOATMP`
guards in those legacy files cannot simply be enabled yet: the native specialization still lacks
some constructors, global rounding-mode overloads, mixed arithmetic, `RawFloat` registration,
bounds/balls, and conversion/streaming APIs. Do not remove or skip assertions to obtain a green test
run.

The first API-compatibility block introduces exact conversions from
`Dyadic`, `ExactDouble`, and `TwoExp`, mutable precision with
round-to-nearest semantics, raw access, a thread-local current rounding
mode, stream insertion, exponent shifts and elementary unary helpers.
These methods exist to satisfy contracts already expected by Ariadne,
not as special test shims. They require compilation and regression
verification on macOS, Ubuntu, and Windows. The historical tests have
**not yet been enabled**; the complete API parity task remains open.

The shared `test_float.cpp` now also contains direct `ARIADNE_TEST_*` checks for this first
compatibility block. These checks are **not** presented as full test parity: the generic
`TestFloat<MultiplePrecision>` and `TestFloatRounding<MultiplePrecision>` instantiations still
require more production APIs. No test is marked passed merely because its instantiation is not yet
enabled.


## Correcting class-scope lookup in rounded helper methods (16 October 2026)

The first API-parity block introduced inline hidden friends
`sqr(mode,x)`, `rec(mode,x)`, `med(mode,a,b)`, and
`rad(mode,a,b)`. The original unqualified calls to
`mul(mode,...)`, `div(mode,...)`, `add(mode,...)`, and
`sub(mode,...)` mistakenly resolved to class-static implementation
functions, which require four parameters, rather than to the desired
namespace-scope hidden friends. The error prevented compilation of
every translation unit including `floatmp.hpp`.

These helpers now explicitly invoke the class-static four-parameter
kernels with the appropriate destination precision and rounding mode.
For mixed-precision operands, `med` and `rad` retain the minimum
operand precision used by the public three-argument arithmetic friends.
All original tests remain unchanged; the Ariadne-macro compatibility
checks in `test_float.cpp` are extended for the four helpers.

In the same new test block, the invalid two-integer `Dyadic`
constructor was replaced with a `Dyadic` constructed from
`ExactDouble(1.25)`. Full build and the historical templated
`TestFloat<MultiplePrecision>` and
`TestFloatRounding<MultiplePrecision>` parity checks are still
outstanding; the new helpers alone do not establish API parity.


## Removing the noncanonical compatibility test (16 October 2026)

The ad-hoc `test_floatmp_compatibility()` block has been removed
from `tests/test_float.cpp`: it was not the established Ariadne
behavioral contract and introduced expectations inconsistent with
finite binary precision. No historical `TestFloat<...>` assertions
were modified. The existing templated suites
`TestFloat<MultiplePrecision>` and
`TestFloatRounding<MultiplePrecision>` are the only acceptable
end-to-end compatibility criterion; they are still gated off because
current `FloatMP` does not yet meet their constraints.

In particular, `IsARawFloat<FloatMP>` is not yet specialized in
`numeric/float.decl.hpp`, and the three-way rounded arithmetic
and bounds/ball integration are not complete. Activating the whole
suite before those implementation changes would introduce a known
build failure, not meaningful test coverage. Implement the missing
APIs in production sources, then instantiate the unchanged legacy
suites unconditionally and confirm them by actual CI.


## Historical Float test activation (16 October 2026)

The existing `tests/test_float.cpp` and
`tests/test_float_rounding.cpp` instantiate their **original**
`TestFloat<MultiplePrecision>` and
`TestFloatRounding<MultiplePrecision>` templates unconditionally,
with all `ARIADNE_TEST_*` assertions untouched. The former
`ARIADNE_NUMERIC_ENABLE_FLOATMP` test guards are removed, including
the previously guarded cross-precision conversion specialization.
`FloatMP` is registered as an `ARawFloat` in `float.decl.hpp`
so the existing Ariadne generic floating-point abstractions can
participate in overload resolution.

This change **enables the historical suites but does not establish that they compile or pass**. Each
missing API must be implemented rather than excluding or weakening a test. The full build and CI
results are the criterion for completing this integration.


## First compilation failures with the historical suites (16 October 2026)

The user-supplied Clang/macOS build log shows that enabling the unmodified
`TestFloat<MultiplePrecision>` and
`TestFloatRounding<MultiplePrecision>` template instantiations reveals
genuine missing production interfaces. Among the first errors are:
rounding tags (`down`, `up`, `near`, `approx`, `rounded`) not
convertible to FloatMP's private rounding abstraction; missing
constructors from `FloatDP` and from `FloatMP` at a different precision;
missing exact comparisons with `Dyadic` and `Rational`, integer
casting, assignments, and `operator Dyadic`. Compiler diagnostics are
truncated to 20 errors per translation unit, so the full remaining
interface gap is not yet known.

The first integration pass introduces a small FloatMP-specific rounding
value type that accepts Ariadne's existing tag classes while retaining
the native GMP kernel's four rounding choices. Current-rounding tokens
read the thread-local rounding state; explicit rounding-tag operations
do not change it. It also adds exact cross-precision constructors,
`FloatDP` conversion, assignments, exact cross-type comparisons and
integer/Dyadic casts. Dyadic conversion uses a sufficiently precise
GMP `mpf_t`, not `double`, so finite large or high-precision values
remain exact.

The existing tests and CMake selection remain untouched. This pass
is deliberately limited to the compile errors actually identified;
it does **not** claim that the full historical tests compile or pass.
Later diagnostics will likely involve the still-missing validated
bounds/ball operations and float exponent-range API. No test gates
or weakened assertions were reintroduced.


## Consolidation into the original Float test suites (16 October 2026)

The test assertions for generic behavior have not been disabled.

`tests/test_float_rounding.cpp` shares the cross-precision conversion test using `Float<PR>` for
both multi-precision backends. Its original templated classes, and every original rounding
assertion, remain enabled. Coverage-only tests of internal implementation details are not
substitutes for this shared mathematical contract.

The four dedicated test targets and their source files are removed
from CMake and the branch. The only primary float tests are the
original `test_float` and `test_float_rounding`, which keep the
historical DoublePrecision and MultiplePrecision instantiations as well
as the MultiplePrecision instantiations.

This changes the test arrangement but does not assert a passing build:
`FloatMP` still lacks parts of the historic API, including formatting,
input parsing, certain mixed operations, and round-tag helpers. The
original tests should continue to expose these as compile failures
until the production API is implemented. Do not restore gated or
weakened assertions for an artificially green regression.


## Performance redesign: certified fixed-point logarithm (16 October 2026)

**Change:** `8eb5c97722fa41532174470022cc9cddeae454af`, `src/floatmp.cpp`. Earlier `log_series`
iterations used `mpq_t` for every Taylor term and sum; each rational multiplication/addition could
grow numerator and denominator and require canonicalization.

**Decision:** keep the externally visible `FloatMP` representation,
all four rounding modes, the certified-enclosure refinement loop,
and the reduction `x = 2^k y` with `y in [1/2, 2]`. Replace only the
internal evaluation of

```text
log((1+z)/(1-z)) = 2 * sum(n=0..infinity) z^(2n+1)/(2n+1)
z = (y-1)/(y+1), |z| <= 1/3
```

with **bounded fixed-point GMP integer arithmetic**. Work at
`B = work + 32 + bit_width(N)` fractional bits with
`N = floor(work/3) + 4` terms. Enclose the nonnegative magnitude
`|z|` between directed floor/ceiling scaled integers; maintain
lower/upper fixed-point enclosures for its odd powers using directed
squaring, multiplication, and integer division. Sum the nonnegative
terms with directed division, apply the factor of two, and restore
the sign by swapping/negating endpoints for negative `z`.

**Remainder argument:** for `|z| <= 1/3`, the omitted part of the
doubled atanh series after `N` terms is bounded by

```text
2 * sum(n=N..infinity) |z|^(2n+1)/(2n+1)
    <= (9/4) * 3^(-2N-1)
    < 2^(-work), when N = floor(work/3) + 4.
```

The implementation adds `2^(-work)` to its fixed-point upper
endpoint; the directed integer operations enclose the included
terms. A zero argument returns an exact zero enclosure. The outer
`certified` loop still refines until **both** endpoints round to the
same requested result, rather than accepting an approximate answer.

**Trade-offs and current limits:** the series is now linear in a bounded count of fixed-point steps,
rather than manipulating exact rational denominators at each step. This does **not** yet add fast
argument reduction, binary splitting, reuse of `log(2)`, or a scratch allocator. The `log_interval`
reconstruction still handles powers of two and `log(2)` using rational enclosures; other
transcendentals still use the exact rational prototype.

**Performance baseline supplied before this change** (median ns,
300 iterations, seven samples, identical benchmark operations):

| Operation | Bits | FloatMP (ns) |
| --- | ---: | ---: |
| add, nearest | 53 | 335.28 |
| log, nearest | 53 | 232180.14 |
| log, nearest | 128 | 2309173.75 |
| log, nearest | 256 | 24007044.58 |
| atan, nearest | 53 | 232492.08 |
| atan, nearest | 128 | 2245674.17 |

These timings justify prioritizing the transcendental algorithms;
they are **not** measurements of `8eb5c97`. Retain the original
same-backend, same-input and same-rounding benchmark methodology,
and validate output equivalence before claiming an optimization.

**First post-change benchmark (16 October 2026).** These are user-supplied same-workload median
timings with 300 iterations and seven samples.

| Bits | Old FloatMP log (ns) | New FloatMP log (ns) | Speedup |
| --- | ---: | ---: | ---: |
| 53 | 232180.14 | 3870.00 | 60.0x |
| 128 | 2309173.75 | 6245.14 | 369.8x |
| 256 | 24007044.58 | 10135.28 | 2368.7x |

The baseline FloatMP `atan` times remain approximately 237687 ns
at 53 bits and 2262583 ns at 128 bits; `asin`/`acos` remain even
more expensive. These were **not** modified by the logarithm change.
The subsequent fixed-point arctangent decision is recorded below.
No speedup should be inferred for other functions from this table.

**Cross-platform correction:** commit `aa31f47` guards the series
index in `exp_series` by explicitly comparing unsigned indices to
a safely converted signed maximum minus one; this avoids MSVC
C4389 under `/WX` and ensures that `n+1` can be converted to
`long`. The compile and regression result of this commit must
still be confirmed on Windows.

**Next investigations:** replace `small_atan` and the
`asin`/`acos` dependency chain with rigorously bounded fixed-point
methods; examine Machin/pi caching, fast angle reduction and
rectangular/binary splitting; then optimize the ordinary arithmetic
kernel's GMP allocations and repeated `from_ratio` path.
Every future algorithmic change must update this decision record
with its proof obligations, measurements, and regressions.

## Performance redesign: certified fixed-point arctangent (16 October 2026)

**Change:** `src/floatmp.cpp` function `small_atan`. Following the
successful fixed-point logarithm redesign, replace the previous
`mpq_t` Taylor sum, which repeatedly constructed and reduced exact
rational terms, with fixed-point GMP integer lower and upper bounds.

**Contract and scope:** for `|x| <= 1/2`, including the Machin
arguments `1/5` and `1/239`, evaluate

```text
atan(x) = x - x^3/3 + x^5/5 - ...
```

using the magnitude `|x|` with `B = work + 32 + bit_width(N)`
fractional bits, where `N = floor(work/2) + 4` is an iteration
bound. Form `floor(|x| 2^B)` and `ceil(|x| 2^B)` once, then
propagate both bounds through the squared argument and odd powers
using GMP fixed-point multiplication with outward truncation.
For each positive term, take the floor and ceiling of the scaled
power divided by its odd denominator. Alternate subtraction and
addition in **opposite directions** so that cancellation never
narrows the enclosure spuriously.

**Certified alternating remainder:** after accumulating terms
`n = 0, ..., k`, the exact tail has the sign of term `k+1`,
and its magnitude is bounded by
`|x|^(2k+3)/(2k+3)`. The algorithm obtains a conservative scaled
integer upper bound from the upper power and uses it to widen
**only the appropriate endpoint**. It stops early when the bound
is at most `2^(-work)`, or after `N` terms with the actual
certified tail (even if this still exceeds the target width).
The sign of a negative argument is restored by negating and
reversing the endpoints. Integer outward rounding guarantees
inclusion independently of the number of guard bits; the guard
precision serves efficiency, not correctness.

The existing `certified` refinement loop remains unchanged: it returns only after both enclosure
endpoints round identically in the requested rounding mode.

**Expected propagation:** `pi_interval` uses two calls to
`small_atan` in Machin's identity; `atan_interval` uses it
after argument reduction; `asin_interval` calls `atan_interval`
twice on the endpoints of its rational square-root enclosure;
`acos` depends on `asin` and `pi`. All therefore benefit
without changing their identities. This update does **not**
accelerate the rational Taylor evaluation of `exp`, `sin`,
or `cos`, and does not cache `pi`.

**Pre-commit verification:** a standalone arithmetic check compared the enclosing interval against
high-precision arctangent values for 208 rational arguments, including `+/-1/2`, `1/5`, `1/239`, and
very small values, with work precision 32, 53, 85, 128, 256, and 512 bits. This is an
algorithm-level cross-check, **not** a complete Ariadne build or independent exact-oracle
regression. Numerical speedup and the final cross-platform regression remain to be measured.

Investigate reducing transformed arguments to below `1/16`, caching certified Machin constants at
appropriate working precision, and rectangular/binary splitting when iteration cost dominates.
Retain hard-to-round and all-mode differential comparisons as acceptance criteria.


## Performance redesign: certified fixed-point exponential (16 October 2026)

**Decision:** replace the per-iteration GMP `mpq_t` Taylor sum in
`FloatMPExpLogDetail::exp_series` by bounded fixed-point `mpz_t`
arithmetic. Leave the outer argument-halving and interval-squaring
strategy, special-value handling, all four rounding modes, and the
`certified` endpoint agreement loop intact.

For `|x| <= 1/2`, compute `exp(|x|)` from its **positive-term**
series `sum(a^n/n!, n >= 0)` at fixed-point scale
`Q = 2^B`, with `B = work + 32 + bit_width(N)` and a conservative
iteration cap `N = floor(work/2)+64`. Enclose `a` once using
`floor(aQ)` and `ceil(aQ)`, and propagate floor/ceiling bounds
through each multiplication and division by `n`. The lower and
upper accumulators enclose the included partial sum. For
`0 <= a <= 1/2`, the infinite positive tail after term `n`
is bounded by **twice the first omitted term**
`2 a^(n+1)/(n+1)!`. The implementation computes an outward-rounded
upper bound of this next term and adds twice that bound to its
upper accumulator. It can stop when this certified remainder is
at most `2^(-work)`; it also stops at the conservative cap using
the *actual* certified remainder rather than assuming it is small.

For negative input, form the exact reciprocal interval
`[1/upper, 1/lower]` of the positive result. Positivity makes
this order reversal sound, and repeated interval squaring after
argument reduction remains monotone. The final endpoints are
rounded only by the preexisting certification loop. Consequently,
fixed-point truncation does **not** reduce the correctness contract;
the guard bits affect efficiency, not the validity of the enclosure.

**Independent algorithm check:** 209 rational arguments in `[-1/2,1/2]`, including `+/-1/2`, tiny
arguments and randomized fractions, were checked against high-precision reference evaluations for
`work = 8, 32, 53, 85, 128, 256, 512, 1024`. All evaluations were enclosed. This is not a substitute
for the C++ independent exact-oracle suites or a full cross-platform regression.

These are baseline figures measured *before this change*, not achieved speedups.

**Follow-up:** apply a jointly evaluated certified fixed-point sine/cosine series; then optimize
argument reduction and the rational interval squaring operations. Arb/FLINT documents fixed-point
Taylor/rectangular-splitting exponential methods (`_arb_exp_taylor_naive`, `_arb_exp_taylor_rs`) and
more aggressive reduction of small exponential arguments: https://flintlib.org/doc/arb.html . The
implementation uses native arithmetic and exact certification.


## Performance redesign: certified simultaneous sine and cosine (16 October 2026)

**Implementation:** `src/floatmp.cpp`, `small_sine_cosine`.
Replace the rational GMP Taylor iteration by a **single pair of
outward-rounded fixed-point integer series** for both functions. The
previous `mpq_t` approach created and normalized exact fractions
at every step, causing a steep increase in cost with precision.

**Series and argument domain:** the current argument-halving path
reduces to `|x| <= 1` before invoking the kernel. Evaluate the
positive magnitudes of both Taylor series simultaneously:

```text
sin(a) = sum(k >= 0) (-1)^k a^(2k+1)/(2k+1)!
cos(a) = sum(k >= 0) (-1)^k a^(2k)/(2k)!,   0 <= a <= 1
```

Use a binary fixed-point scale `Q = 2^B`, with
`N = floor(work/2)+48` and `B = work+32+bit_width(N)`.
Enclose `a = |x|` by floor/ceiling integers and its square
by directed integer multiplication and division by `Q`.
Maintain **both** lower/upper bounds for the nonnegative sine
and cosine term magnitudes; generate successive terms by the
factor `a^2 / ((2k+2)(2k+3))` and
`a^2 / ((2k+1)(2k+2))`, respectively, always rounding outward.
The loop accumulates signed terms using the proper opposite
endpoints for subtraction. The only rational conversions happen
at the end, not in the Taylor loop.

**Error certification:** for `0 <= a <= 1`, each of the
alternating sine and cosine series has monotonically decreasing
positive term magnitudes. Following term `k`, the exact
remaining tail has the sign of term `k+1` and its absolute
value does not exceed the **first omitted term**. The upper
fixed-point bound of that term therefore widens only the
appropriate endpoint of each interval. Stop once both first
omitted upper bounds are at most `2^(-work)` (or at
the conservative maximum, still including the actual
enclosure of the remainder). For negative arguments, negate and
swap the sine endpoints; cosine is even. A zero argument
returns the exact pairs `(0,1)`.

The original argument-halving, double-angle interval propagation, `tan = sin/cos` enclosure, all
four rounding modes, and endpoint-agreement refinement remain unchanged. The implementation uses
native arithmetic and exact certification. It handles `|x| > 1` via the existing reduction, although
large argument reduction remains an important independent limitation.

**Validation:** a standalone exact-rational/fixed-point implementation was checked on **219 rational
arguments**, at work precisions 8, 32, 53, 85, 128, 256, 512, 1024 bits, against high-precision sine
and cosine references; all intervals contained their reference results. This is a useful check of
the interval recurrence, not a substitute for the Ariadne regression suite.

**Performance baseline (user benchmark before this change):**

| Bits | FloatMP sin (ns) | FloatMP cos (ns) |
| --- | ---: | ---: |
| 53 | 19531.67 | 19196.11 |
| 128 | 66202.36 | 64755.83 |
| 256 | 252700.97 | 251945.56 |
| 1024 | 11626473.33 | 11562120.00 |

These are **pre-change measurements**, not demonstrated speedups. The outer `tan` operation was
28.94 ms at 1024 bits versus 6.77 us for, motivating the joint kernel. Rebenchmark identical inputs
and verify bit-exact results under every rounding mode before claiming the optimization is accepted.

**State of the art and next steps:** FLINT/Arb provides
a pair of fixed-point Taylor kernels and a rectangular-splitting
variant, as well as higher-performance argument reduction:
https://flintlib.org/doc/arb.html .
Once these fixed-point series are validated and benchmarked,
the next priorities are certified constant caching (especially
`pi`), improved reduction for large arguments, fewer
rational interval temporaries during double-angle formulas,
and limb-level arithmetic fast paths.


## Performance redesign: cached certified pi (16 October 2026)

**Benchmark motivation:** after fixed-point sine/cosine, `pi_nearest` became the largest *relative*
discrepancy: repeated calls to `FloatMP::pi` took approximately 5.9, 8.2, 12.7, and **84.3 us** at
53, 128, 256, and 1024 bits, versus 49, 49, 50, and 51 ns for, respectively. The benchmark calls
`pi` 300 times per sample after warm-up, so it measures a **hot constant**, not one-off computation.
FLINT's Arb `arb_const_pi` also caches constants: https://flintlib.org/doc/arb.html .

**Decision:** implement two independent, bounded **thread-local** caches, without delegating any
numeric work to independent exact oracles:

1. `FloatMPTrigonometricDetail::pi_interval(work)` retains the
   most recently constructed certified Machin interval at the
   **largest requested work precision** on each thread. It may
   safely return a tighter interval when a caller subsequently
   requests fewer bits. `atan_interval` and `acos` also use
   this shared interval, avoiding redundant evaluations.
2. `FloatMP::pi(mode, precision)` retains the already correctly
   rounded `FloatMP` value keyed by the **exact requested
   precision and rounding mode** (four cache slots for the
   most recently requested precision). Returning a copy
   preserves value semantics. A different precision invalidates
   the four slots; each rounding mode has its own entry.

**Safety and correctness:** no cached approximation is treated
as exact pi. The interval cache contains lower/upper rationals
that are certified by the existing Machin series and interval
arithmetic; the rounded-value cache is populated **only after**
the existing endpoint-agreement refinement certifies the requested
rounding mode. A higher-precision interval is a valid enclosure
for a lower-precision request. Thread-local state avoids races
and cross-thread mutations, with memory bounded by one interval
and four rounded values **per thread** (largest attained interval
precision may grow). Both caches are independent of the mutable
default rounding mode. Invalid rounding modes are rejected
before indexing the slots.

A repeated same-key call tests the hot cache. The existing `atan`/`asin`/`acos` tests also exercise
pi-dependent paths.

**Benchmark interpretation:** the next repeated-pi benchmark
should speed up markedly, but that result measures **cache
hits**. Measure first-call cost separately if relevant, as
well as mixed precision, concurrency, and allocation overhead.
The current benchmark timings are pre-cache baseline only.
All-mode numerical equivalence and CI must pass before
the cache is considered validated. Future work should speed
cold pi generation (e.g. Brent-Salamin/AGM) when profiling
demonstrates a need.

## Performance redesign: direct FloatMP-to-double conversion (16 October 2026)

The earlier `FloatMP::get_d()` constructed a full `Rational` and called GMP `mpq_get_d`: for
negative binary exponents this allocates a power-of-two denominator and canonicalizes an exact
rational that is not otherwise needed.

**Decision:** convert the native positive GMP significand and signed binary exponent directly to a
hardware `double`. GMP `mpz_get_d_2exp` extracts a normalized, **truncated** double significand with
at most 53 significant bits without building a quotient or denominator. The original stored
significand remains available for exact guard, tie, parity, and sticky-bit tests via
`mpz_tstbit`/`mpz_scan1`. The converter supports nearest-even, upward, downward, and toward-zero
using the **current FloatMP rounding mode**.

**Boundary correctness:** determine the binary exponent from
the exact stored significant-bit count, guarding signed overflow.
For normal doubles, compute the 53-bit integer significand
and scale by an exact power of two. For subnormal doubles,
discard the additional bits below the `2^-1074` quantum;
ties are rounded to even, including the half-min-subnormal
case. A carry out of the significand adjusts the exponent or
causes overflow; directed modes return the finite maximum
where appropriate rather than indiscriminately returning
infinity. A nonzero underflow rounds to signed zero or the
minimum subnormal according to the direction. NaN,
signed infinity, and signed zero are handled without GMP
conversions. All finite results are exactly representable
scalings, avoiding a second rounding in `ldexp`.

**Independent verification:** the integer-extraction and rounding recurrence was compiled with GMP
and compared against an exact GMP rational oracle on **54,880 cases**, spanning 14 significand
widths from 2 to 1024 bits, 14 exponent categories (including subnormals and normal boundaries),
positive/negative values, and all four modes. Each compared the full 64-bit double representation.
This is a standalone algorithm check, not a complete C++/independent exact oracles regression. The
benchmark speedup remains to be measured.

The implementation uses native arithmetic and exact certification. The mode-aware numerical behavior
is an intentional compatibility correction and must be validated against the shared regression suite
under all rounding modes. Benchmark normal, subnormal, overflow, and exact-conversion workloads
separately; do not infer cold or worst-case latency from the normal-input microbenchmark alone.


## Performance redesign: adaptive log series and log2 cache (16 October 2026)

The benchmark's rational inputs are near `1/2`, so the old reduction interval `[1/2,2]` left them
near `1/2` and the series argument `z=(x-1)/(x+1)` near `-1/3`. The previous fixed-point
implementation always evaluated `floor(work/3)+4` terms, even for inputs whose transformed argument
was tiny.

**Decisions:**

1. Normalize `x=2^k y` into **`3/4 <= y <= 3/2`**.
   Consequently `z=(y-1)/(y+1)` lies in `[-1/7,1/5]`.
   Inputs close to powers of two now have a very small `z`,
   reducing the work needed for the Taylor series.
2. At the end of each iteration, `power_hi` is an outward-rounded
   fixed-point upper bound for `|z|^(2N+1)`, where `N`
   terms have been included. Since `|z| <= 1/3` both for
   the reduced main input and for `log(2) = 2 atanh(1/3)`,
   the positive doubled tail obeys
   `tail <= (9/4)|z|^(2N+1) <= 3*power_hi/2^B`.
   Stop as soon as `3*power_hi <= 2^(B-work)`, or at
   the original conservative maximum count. Add the
   **actual certified tail bound** to the upper endpoint;
   no assumption of negligible error is required.
   The signed result uses interval negation and reversal.
3. Keep the highest-work **certified interval** for
   `log(2)` in a bounded, thread-local cache. It is valid
   for subsequent lower-work requests without changing its
   interval endpoints. Cache entries are independent of
   rounding mode; the existing `certified` loop still
   performs the final correctly rounded conversion.
   This is not a cache of approximate scalar values.

**Correctness invariants:** the fixed-point term and power
bounds are always outward-rounded. Early termination uses
an analytic bound on the complete omitted tail, including
the factor of two in `log((1+z)/(1-z))`. Neither the
normalization nor constant caching changes the exact
identity `log(x)=log(y)+k*log(2)`. The constant is never
treated as exact. The same monotone endpoint arithmetic
continues to support all four rounding modes.

This is a test addition, not a claim that the CI has passed.

**Performance status:** the stated times are the *pre-change*
baseline. Future measurements must distinguish cold versus
warm `log(2)` and mixed-precision calls; expected hot
speedups must not be presented as measured results. This
targets both series complexity and redundant evaluation
of the same transcendental constant.

**State-of-the-art context:** FLINT/Arb uses table-based log
argument reduction and fixed-point Taylor evaluation via
rectangular splitting for low/medium precision:
https://flintlib.org/doc/arb.html . The present reduction
and cache are simpler, conservative improvements. More
aggressive log argument tables and rectangular splitting
remain possible future steps, after this regression.

## Arithmetic optimization: integer-denominator rounding (16 October 2026)

Both arithmetic kernels assemble an **exact binary integer** and invoke the general
`from_ratio(numerator,denominator,scale,precision,mode)` routine with `denominator = 1`. Previously,
that routine allocated five additional temporary GMP integers, normalized the rational and performed
a general quotient/remainder division.

**Decision and invariant:** detect the **positive unit denominator**
in `FloatMP::from_ratio`, and round the signed integer significand
directly. Copy its magnitude into the output `mpz_t`; use the exact
integer bit length to calculate the normalized binary exponent and
required shift. If the integer has fewer than the requested precision
bits, left-shift it exactly. Otherwise, inspect the discarded bit
pattern with `mpz_tstbit` and `mpz_scan1`, truncate directly with
`mpz_tdiv_q_2exp`, and increment for the requested mode when
necessary. Nearest uses **ties-to-even**: increment for a guard bit
and either nonzero lower discarded bits or an odd retained LSB.
Directed modes increment only for a nonzero discarded portion and
the appropriate result sign. If increment creates a carry beyond
the target precision, shift the significand right one bit and
increment the stored exponent.

The exact stored value remains
`(-1)^negative * significand * 2^exponent`. Preserve signed-zero
handling, overflow-checked exponent arithmetic, the original
general-rational division path (for genuine nonunit denominators),
all four rounding modes and all special-value handling. This is a
**single fast path**, not a change to the public `FloatMP` API.

**Verification before publication:** a standalone native GMP C++ harness compared the new
integer-specialized path with the old general denominator-one routine in **318,400 directed-rounding
cases**, covering precision from 2 to 2048 bits, significand lengths below, at and above the target,
signed operands, rounding carries, and all four modes. Both normalized significand and exponent
matched. Neither the harness nor the additional tests imply that full CI has passed.

**Performance status:** the reference benchmark provided on 16 October 2026 measured 53-bit
`add_nearest` at 346.39 ns for FloatMP versus 74.45 ns for, and 53-bit `mul_nearest` at 294.03 ns
versus 67.22 ns. At 1024 bits `add_nearest` took 392.36 ns versus 70.55 ns, and `mul_nearest` 472.50
ns versus 177.22 ns. These measurements are **before** this change. A same-host post-change
benchmark is needed to quantify the benefit and detect any new bottlenecks.

**Next options:** avoid constructing a temporary unit denominator even at the call sites, and
specialize ordinary direct limb addition and multiplication where profiling justifies the
complexity.

## Interval quotient optimization: sign-aware extrema (16 October 2026)

The original certified trigonometric interval division built two rational reciprocals and four
rational cross-products, then selected their minimum and maximum, even though endpoint signs
determine the extrema in advance.

**Decision:** preserve exact rational enclosures, but choose the
extremal endpoint pair using the signs of both intervals. For a
positive denominator `[c,d]` and numerator `[a,b]`, return
`[a/d,b/c]` if `a>=0`, `[a/c,b/d]` if `b<=0`,
and `[a/c,b/c]` if the numerator straddles zero. For a
negative denominator, return `[b/d,a/c]`, `[b/c,a/d]`,
or `[b/d,a/d]` for the same three numerator cases.
The computation now requires only **two exact rational divisions**,
rather than two reciprocals and four cross-products.

The old domain check is unchanged: a denominator touching or
straddling zero is rejected. This matters for tangent poles.
Because the two selected quotients are exactly the minimum and
maximum of all four endpoint combinations, no rounding or
enclosure quality is sacrificed. The improvement also applies
to other certified trigonometric paths using interval division,
including arcsine.

**Validation:** an independent exact-arithmetic enumeration checked 240,426 valid interval
configurations over rational endpoints, including negative denominators and numerators crossing
zero; the optimized pair matched the old four-candidate extrema in every case. Negative arguments
and arguments with negative cosine are explicitly included.

**Performance status:** the benchmark values above precede this
change; a new run is needed to measure actual speedup and detect
any trade-offs. FLINT/Arb's interval arithmetic design remains
a useful reference for rigorous error propagation:
https://flintlib.org/doc/arb.html . Further performance work
should profile the exact-rational endpoint construction and
conversion overhead before undertaking more intrusive changes.

## Selective fixed-point trigonometric evaluation (16 October 2026)

The fixed-point Taylor kernel previously evaluated both the sine and cosine recurrence on every
call, even when the public request only required one result. Each unused recurrence performed two
GMP multiplications, shifts, directed divisions and accumulator updates per iteration.

**Decision:** add a private `TrigOutputs` selector to the
fixed-point kernel and propagate it from the trigonometric
evaluation dispatcher. When the reduced argument is already
in `[-1,1]`, a request for `sin` skips the entire cosine
Taylor recurrence, and vice versa. This avoids building an
unused series and converting its interval endpoints to
rationals. For `tan`, always evaluate both functions.
If the original argument requires one or more halvings,
**both** series remain necessary: the double-angle identities
`sin(2x) = 2 sin(x) cos(x)` and
`cos(2x) = cos(x)^2 - sin(x)^2` must be propagated
using certified intervals. No change is made to the
existing argument-reduction threshold or identities.

**Certification:** the active recurrence retains its original
outward-rounded GMP fixed-point endpoints and the alternating
Taylor remainder bound. The stopping condition only consults
the bounds of the requested series (or both when necessary).
Thus a single-output evaluation may finish sooner without
changing the mathematical enclosure guarantee.
The unrequested element of the private return pair is a
placeholder and **must not** be used by callers; the public
dispatcher accesses only the requested result. The
double-angle and tangent paths always request both intervals.
No rounding mode or public interface is changed.

**Regression:** extend the differential sine/cosine/tangent suite comparing FloatMP with independent
exact oracles at 53, 128, 256, and 1024 bits under all four rounding modes. New arguments include
exactly +1/-1 and +7/8/-7/8, in addition to values above 1 and negative-cosine cases. These tests
exercise both the selective and joint kernel paths; correctness of the rounded results is the
acceptance criterion.

**Measurements:** the reported 41.82 us cosine and 41.92 us sine at 1024 bits are the **pre-change**
reference. Do not attribute inter-run changes exclusively to algorithmic modifications without
same-environment controls. Rebenchmark identical inputs, including `tan`, and measure cold and warm
cases before recording any speedup.

**Relation to the state of the art:** FLINT/Arb explicitly
supports evaluating sine alone or both sine and cosine in
its rectangular-splitting Taylor kernel (the `sinonly`
option). See https://flintlib.org/doc/arb.html .
The present change removes clearly unnecessary computations;
it does not yet implement rectangular splitting, advanced
argument reduction, or limb-level intermediate reuse.


## Exponential reduction with bounded fixed-point reconstruction (16 October 2026)

At 53 bits, it took 4.66 us versus 1.66 us. The existing `exp_series` already uses rigorous GMP
fixed-point Taylor intervals but reduces its argument only to `|x| <= 1/2`. More aggressive halving
reduces the number of series terms, but the old *exact-rational* interval squaring doubled the
denominator bit length after each squaring. Thus simply reducing to `1/2^16` would make
reconstruction slower, not faster.

**Decision:** select a target `|x| <= 2^(-d)` with
`d = min(16, max(6, floor(work/32)))`. Compute
`exp(x/2^k)` using the existing outward-rounded fixed-point
series with `work + k + 8` working bits. Convert the resulting
strictly positive rational enclosure once to **B-bit scaled
integers**, using floor for the lower endpoint and ceiling for
the upper, with `B = work + k + 64`. Recover `exp(x)` by
`k` interval squarings in the integer domain:

```text
L' = floor(L*L / 2^B)
U' = ceil (U*U / 2^B)
```

As squaring is monotone for nonnegative operands, the new
`[L', U']` encloses the exact squared interval. There are no
growing rational denominators in the reconstruction loop;
only the two final endpoints become `Fraction` objects.
The reduction is a general algorithmic choice based on
requested precision, **not** a branch for benchmark inputs.

**Rounding guarantee:** the reduced exponential series already
provides an outward certified enclosure. Converting to integers
rounds outward; every reconstruction step also rounds outward.
These are closed supersets of the mathematical result regardless
of whether `B` proves sufficient for a particular hard-to-round
case. The outer `certified` loop continues increasing precision
until both endpoints give the same rounded FloatMP value for the
requested rounding mode. Existing special cases, positive and
negative inputs, and all four rounding modes retain their
contracts. Overflow checks guard the working bit count and
GMP shift conversion.

**Prototype verification:** a standalone GMP C++ program compared
bounded fixed-point reconstruction with exact rational squaring
of **the same** certified reduced-series enclosure. On **1,040
cases** across 53, 128, 256, and 1024 bits, reduction limits
`1/2`, `1/4`, `1/8`, `1/16`, random rational inputs and
both signs, the new lower/upper endpoints enclosed the exact
reference endpoints in every case. This tests reconstruction
independently, not the full Ariadne build. Differential C++
tests have also been added for `exp` on positive/negative
dyadics, in all four modes at those four precisions.

**Prototype performance, not an Ariadne benchmark:** on a Linux
GMP C++ harness at 1024 working bits and an argument near 1/2,
the original half-reduced series and exact-rational squaring took
approximately 78 us; bounded reconstruction with a `1/2^16`
reduction took approximately 35 us. These figures are
environment-specific, useful to choose the algorithm, and are
**not** asserted to be the speedup of the committed code.
At 53 bits, aggressive reduction has a weaker benefit, hence
the precision-dependent reduction schedule.

**Further improvements:** optimize `exp` with rectangular
splitting or bit-burst at sufficiently high precision, and
profile fixed-point series iterations separately from argument
reduction and endpoint conversion. FLINT/Arb implements
`_arb_exp_taylor_naive`, `_arb_exp_taylor_rs`, and more
aggressive argument reduction:
https://flintlib.org/doc/arb.html .

## Trigonometric performance: derive cosine from a certified sine interval (16 October 2026)

Although the preceding selective-Taylor change roughly halved the time of separate `sin` and `cos`,
tangent still requested **both** complete fixed-point Taylor recurrences.

**State of the art:** FLINT/Arb's `sin_cos.c` deliberately computes
only sine and derives cosine by an integer square root when the
Taylor term count is sufficiently large; see the code path described
as "Compute cos(a) from sin(a) using a square root" in
https://fossies.org/linux/flint/src/arb/sin_cos.c and the
`_arb_sin_cos_taylor_rs` `sinonly` option documented at
https://flintlib.org/doc/arb.html . The technique is especially
attractive for rigorous fixed-point arithmetic.

**Decision:** for the **private** `TrigOutputs::both` mode,
evaluate only the certified sine recurrence; obtain a certified
cosine enclosure using `cos(a)=sqrt(1-sin(a)^2)`.
This is valid for the already reduced argument `|a|<=1`,
where sine is nonnegative and cosine is strictly positive.
Individual sine-only and cosine-only calls keep their current
selective Taylor implementations. All reduction/double-angle
and tangent callers retain their original interfaces and
continue requesting both results where needed.

**Exactly directed integer-square-root enclosure:** let the
fixed-point scale be `Q=2^B`, and let the original outward
sine enclosure be `[Slo/Q, Shi/Q]` for `sin(|a|)`.
Intersect the bounds with the proven `[0,1]` range,
giving integer endpoints `0<=L<=U<=Q`. Since
`sqrt(1-s^2)` decreases on `[0,1]`, the exact cosine
obeys

```text
floor(sqrt(Q^2 - U^2))/Q <= cos(a) <=
ceil(sqrt(Q^2 - L^2))/Q.
```

Compute both radicands **exactly in GMP integers**.
Use `mpz_sqrt` for the lower root and `mpz_sqrtrem`
for the upper root, incrementing the upper result only
when the integer remainder is nonzero. Thus the new
interval uses only exact integer operations, introduces
no additional unquantified error, and cannot silently
truncate cosine. Negative arguments negate only sine;
cosine remains even. The existing correctly-rounded
`certified` refinement is unchanged in every rounding
mode. The same procedure also applies before existing
double-angle reconstruction for larger arguments.

**Independent verification:** 7,344 cosine enclosures were
checked at eight fixed-point precisions (7, 24, 53, 113,
128, 256, 512, 1024 bits) against high-precision
`mpmath.cos` values, including input zero, one, 7/8,
1023/1024, tiny arguments, 300 random arguments in
`[0,1]` per precision and three choices of endpoint
slack. All intervals contained the reference value.
This validates the cosine-reconstruction inequality,
not the full C++ numerical kernel. The shared Ariadne
differential tests now include positive and negative
inputs near 1, very small arguments, arguments requiring
double-angle reconstruction, all four rounding modes,
and 53, 128, 256, 1024-bit target precisions.

The expected improvement concerns `tan` and trigonometric calculations requiring both outputs. The
separate `cos_nearest` kernel is not changed by this optimization, and no improvement is claimed
until measured. The mathematical guarantee does not depend on performance.


## Inverse trigonometric optimization: single arctangent enclosure (16 October 2026)

At the same precision, `asin_nearest` took 155.04 us versus 23.40 us. The common `asin_interval`
routine obtained an interval for `z=x/(1+sqrt(1-x^2))` and computed `atan(z.lower)` **and**
`atan(z.upper)` separately with the certified fixed-point arctangent series. The endpoints differ by
only the previous outward square-root uncertainty, so the second arctangent is largely redundant.

**Decision:** replace the two independent arctangent calls with
**one** certified arctangent interval and an exact rational
width correction. For the certified transformed interval
`a <= z <= b`, with `w=b-a >= 0`, the arctangent is
monotone and globally **1-Lipschitz** because
`0 < atan'(t) = 1/(1+t^2) <= 1`. Therefore, given
`atan(a) in [L,U]`, all exact values of `atan(z)`
lie in `[L,U+w]`. Alternatively, from `atan(b) in [L,U]`,
all values lie in `[L-w,U]`. Select the endpoint with the
smaller absolute value, which is cheaper for the alternating
arctangent Taylor series, then double both interval endpoints
to obtain the rigorous enclosure for `asin(x)`.

**Mathematical and numerical invariants:** no approximation is
substituted for an exact input endpoint. All widths and bound
enlargements use GMP rational arithmetic with no rounding.
The derivative bound holds for **all real inputs**, so it is
also valid for negative `x` and near both ends of the
arcsine domain. The prior domain checks, signed behavior
and correctly-rounded final certification remain unchanged.
`acos(x)=pi/2-asin(x)` automatically benefits from the same
change; its `pi` interval remains certified and cached.

**Verification:** an independent 425-decimal-digit mpmath check exercised **7,464** rational
intervals across widths corresponding to 7, 24, 53, 128, 256, and 1024 bits, with both endpoint
choices and positive/negative inputs. The new intervals contained arctangent at each endpoint and at
the midpoint in all cases. This is numerical corroboration; the rigorous guarantee follows from the
analytic derivative bound, not from finite testing.

**Expected performance:** this eliminates one arctangent
series evaluation from each ordinary `asin`/`acos` call.
The width correction introduces a small number of exact
rational operations and may very occasionally require more
working precision in the existing certified endpoint-agreement
loop; correctness is independent of the extra iterations.
The measurements above are **before** the optimization.
A same-environment post-change benchmark and a full CI pass
are required before any speedup is claimed. More extensive
changes to `atan` argument reduction remain a separate,
higher-risk opportunity.

## Exponential optimization: single certified fixed-point Taylor recurrence (16 October 2026)

The previous `exp_series` evaluated independent lower and upper Taylor-term recurrences with two GMP
big-integer products, directed shifts, and divisions per term, as well as another upper
multiplication/division to bound the first omitted term.

**Decision:** compute only the downward-rounded positive Taylor
recurrence at fixed-point scale `Q=2^B`, with
`B=work+32+bit_width(floor(work/2)+64)`.
For `0 <= x <= 1/2`, define
`a=floor(Q*x)`, `t_0=Q`, and
`t_n=floor(t_(n-1)*a/(Q*n))`.
Every `t_n` is a lower bound for the exact scaled Taylor term
`T_n=Q*x^n/n!`; the two successive GMP floor operations are
equivalent to the single floor in this definition.

**Rigorous bound for *all* intermediate rounding errors:**
Write `e_n=T_n-t_n`. Because `0 <= Q*x-a < 1` and
`t_(n-1) <= Q*exp(x) < 2Q`,
the recurrence satisfies

```text
0 <= e_n < e_(n-1)*x/n + t_(n-1)/(Q*n) + 1
          < e_(n-1)/(2*n) + 2/n + 1.
```

Since `e_0=0`, induction gives `e_n<6` for **every**
`n>=1`, independently of target precision or Taylor length.
After including `n` terms, their aggregate downward error
is less than `6*n`. Furthermore, for `x<=1/2`,
the complete omitted tail satisfies
`sum_{k>n} T_k <= 2*T_(n+1) <= T_n <= t_n+6`.
Consequently, with `S=sum_{k=0}^n t_k`, the entire exact
exponential satisfies

```text
S / Q <= exp(x) <= (S + t_n + 6*(n+1)) / Q.
```

The upper bound is constructed in exact GMP integers; computing
`6*(n+1)` with GMP also avoids native unsigned overflow.
Termination uses `t_n <= 2^(B-work)` or the existing
conservative maximum-terms limit. All certified endpoint
rounding and extra-precision refinement stay unchanged.
Negative inputs use `exp(-x)=1/exp(x)` with swapped rational
interval endpoints. The subsequent bounded fixed-point
squaring reconstruction, introduced earlier, is unaffected.

**Independent verification:** a standalone compiled GMP C++ harness tested 360 positive and negative
rational arguments with precisions 53, 128, 256, and 1024 bits, comparing the resulting rational
intervals against lower/upper exact rational Taylor bounds. All 360 certificates enclosed the
reference. The proof above provides the general guarantee, not the finite test count.

**Prototype benchmark (not the Ariadne benchmark):** on the local Linux GMP harness with a
benchmark-like input near 1/2 and 32 extra working bits, the single-recurrence exponential completed
in approximately 2.57 us at 128 bits and 17.1 us at 1024 bits. The earlier two-recurrence benchmark
measured approximately 4.1 us at 128 bits and over 30 us at 1024 bits.

The additional interval width is deliberately conservative; the existing certified loop retries at
higher work precision if both endpoints do not round to the same target value. No special-value
semantics, public API, or functional test expectations are relaxed.

## Trigonometric optimization: one certified fixed-point recurrence (16 October 2026)

FloatMP's sin/cos Taylor kernel still calculated both lower and upper outward-rounded sequences of
positive term magnitudes, performing two big-integer products and two divisions for every Taylor
term. The existing tangent path already avoids evaluating cosine's Taylor series, reconstructing
positive cosine from a certified sine interval using integer square roots.

**Decision:** compute only a **downward-rounded fixed-point
recurrence** for the positive magnitudes of the alternating
sine or cosine Taylor terms at the reduced argument `|x|<=1`.
Let `Q=2^B`, `a=floor(Q*|x|)`,
`b=floor(a*a/Q)`, and

```text
t_0 = a                 for sine
t_0 = Q                 for cosine
t_(n+1) = floor(t_n*b/(Q*d_n)),
d_n = (2n+2)(2n+3)      for sine,
d_n = (2n+1)(2n+2)      for cosine.
```

The two sequential GMP divisions by `Q` and `d_n` implement
the same floor as the combined rational quotient because all
intermediate quantities are nonnegative. The remaining
alternating sum uses the standard `+,-,+,-` signs of sine
and cosine. For a tangent request, compute only the sine
recurrence; reconstruct cosine with the existing exact integer
square-root bounds. Negative inputs negate only the resulting
sine interval. The existing halving/double-angle mechanism is
unchanged.

**Certification proof:** let `T_n` be the exact positive Taylor
term scaled by `Q`, and `e_n=T_n-t_n`. The initial error
is less than one for sine and zero for cosine. Since
`|x|<=1` and `a=floor(Q*|x|)`, we have

```text
0 <= Q*x^2 - b < 3,
0 <= t_n <= T_n <= Q,
0 <= e_(n+1) < e_n/d_n + 3/d_n + 1.
```

Every `d_n>=2`, so induction yields `0<=e_n<8`
for all `n`. After accumulating `n+1` terms with
alternating signs, the difference between the exact partial
sum and the integer sum `S_n` is bounded in magnitude by
`8*(n+1)` fixed-point units. The alternating-series
remainder has the sign of the **first omitted term** and
magnitude at most `T_(n+1)<t_(n+1)+8`. Consequently,
with `E=8*(n+1)` and `R=t_(n+1)+8`,

```text
n even: [S_n - E - R, S_n + E] / Q
n odd:  [S_n - E,     S_n + E + R] / Q
```

contains the exact sine or cosine of the positive reduced
argument, regardless of when the adaptive series terminates.
All error budgets use GMP integer arithmetic and avoid
native integer overflow. For a tangent request, intersect
the positive-sine enclosure with the mathematically known
`[0,1]` range and compute the cosine bounds as

```text
floor(sqrt(Q^2-U^2))/Q <= cos(x) <=
ceil(sqrt(Q^2-L^2))/Q.
```

This retains correct rounding in all modes via the existing
endpoint-agreement refinement. Certification does not rely
on testing or on a heuristic estimate of discarded bits.

**Independent numerical checks:** a Python exact-integer and
`mpmath` harness tested 160 nonzero arguments at each of
8, 53, 128, 256, and 1024 working bits, for a total of
**800 argument/precision combinations**. Both sine and
cosine enclosures contained the high-precision reference
values in all cases. The cosine-from-sine integer-square-root
reconstruction also enclosed the reference for all cases.
Arguments included +/-1, +/-1023/1024, +/-1/2, random
rationals across [-1,1], and values as tiny as +/-2^-1050.
These finite tests corroborate the mathematical argument;
they are not a replacement for the proof.

New arguments include +/-31/32, +/-17/16 and +/-2^-128. The test also exercises the separately
rounded cosine series and the sine-derived cosine path. No previous expectations were relaxed.

**Performance:** all timings above are a **pre-change**
baseline. The new kernel removes half of each active
fixed-point Taylor term recurrence and associated GMP
division work; however, actual impact must be measured
in the same-host benchmark after CI passes. If the
remaining bottleneck is factorial division or GMP
allocation overhead, additional improvements should
be driven by profiling rather than assumptions.

## Shared GMP kernel for addition and subtraction (16 October 2026)

The old implementation copied and negated the second operand before calling add; add then aligned
two independent signed GMP temporaries. This caused unnecessary allocations, copying and sign
changes.

**Design decision:** represent subtraction as a logical inversion
of the sign bit of the second operand, sharing the `add_sub`
kernel. Select the operand with larger binary exponent and
shift only its positive significand down to the smaller exponent.
Then perform a single GMP `mpz_add` or `mpz_sub` on unsigned
magnitudes and apply the effective sign of the larger-exponent
operand. The resulting integer numerator and binary scale are
algebraically identical to the former algorithm. The existing
exact normalization, nearest-even and directed rounding in
`from_ratio` are unchanged, including signed cancellation zero.
The exponent-gap fast path uses effective (possibly inverted)
operand signs. NaN, infinity and zero handling remains explicit.

**Standalone validation:** 200,000 pseudorandom signed GMP integer
alignments with variable exponent differences and significand
sizes up to 1024 bits exactly matched the previous kernel.
On the same Linux executable, the isolated GMP alignment
microbenchmark decreased from 41-45 ns to 11-12 ns per call.
This is **not** an Ariadne benchmark and excludes final rounding.

CI and the same-environment benchmark must verify the integrated implementation before attributing
an end-to-end speedup.

## Logging integration and benchmark reporting (16 October 2026)

**Dependency:** add `ariadne-cps/logging` under `ss/logging` as a
Git submodule. The pinned logging revision is
`3df461f6aabe6e87eb7cabfbabc5e93e0f5be87c`.
Reuse the existing `utility` dependency, with identical
upstream revisions of `configuration` and `utility` across
the numeric/foundation/logging submodule graph. The CMake
benchmark targets link to `ariadne-logging` and `logging`;
the numeric library's public API does **not** acquire a
logging dependency.

**Output conventions:** human-readable benchmark output uses `LOGGING_PRINTLN` with aligned columns,
wide separators, and whitespace between precision groups and benchmark phases, in the style of the
integration project's benchmarks. Machine-readable CSV is retained behind `--csv` or `--format=csv`,
with the same column names as before and without logger prefixes or mixed summary data.

**Command-line configuration:** comparison benchmark accepts
the old positional `iterations odd_samples` arguments as
well as `--iterations N`, `--samples N`,
`--bits 53,128,256,1024`, `--summary-only`,
`--details`, and `--max-slowdown RATIO`.
The arithmetic benchmark accepts the existing positional
exponents and runs plus `--vector-exponent N`,
`--repetition-exponent N`, and `--runs N`, including
`--help`. Defaults remain backward compatible.
The CSV option is intended for scripted performance
regressions and spreadsheet comparison.

Remove the shortcut and always compute the exact signed integer before performing the **single final
rounding**. The differential tests remain intact, so this fixes the production implementation, not
the test expectations. A conservative exact path is preferable to a faster but numerically incorrect
shortcut; later optimizations must prove directed-rounding behavior over large exponent gaps.

**Verification requirements:** the uploaded Release logs compiled successfully on Linux GCC, Linux
Clang and AppleClang but failed the FloatMP/independent exact oracles subtraction differential
checks. The ThreadSanitizer build completed, but a full TSAN test outcome was not established.
Neither post-fix correctness nor logging-integrated CMake builds are claimed until CI completes.

## Benchmark reporting via the Ariadne logger (16 October 2026)

Following `ariadne-cps/integration`, both numeric benchmarks explicitly
set `Logger::instance().configuration().set_verbosity(1u)` on entry:
logging defaults to verbosity zero, which suppresses every
`LOGGING_PRINTLN` call. All comparison measurements, headings,
separators, progress notifications, slowdown summaries, help and error
messages now pass through the logger. **There is no CSV mode**: the
previous `--csv` and `--format=csv` options and the direct
`std::cout` output have been removed. This requirement supersedes the
earlier CSV-output design recorded above. Progress is reported before
and after each precision group so long benchmark runs are not silent;
the formatted result table and aggregate slowdown are emitted after
all requested groups complete. The timed operations and sample
aggregation are unchanged.

## Benchmark command-line parsing via Utility (16 October 2026)

Numeric benchmarks use the shared Ariadne `utility/command_line_interface.hpp`
API, matching `ariadne-cps/integration`: `CommandLineInterface`,
`CommandLineContribution`, `make_valued_argument_parser` and
`make_unvalued_argument_parser`. The former ad hoc per-benchmark argument
scanning was removed. Numeric's existing foundation -> utility dependency
provides both the interface and its compiled implementation; no new
dependency or private copy of the command-line parser is introduced.

The common `benchmarks/benchmark_command_line.hpp` adapter translates
the previous positional invocations (comparison: iterations, samples;
arithmetic: vector exponent, repetition exponent, runs) into named arguments
before calling the same parser. The adapter does not parse values and cannot
bypass normal CLI validation or duplicate-option detection. `--help` and
`-h` use the built-in CLI help, as in integration, including its built-in
diagnostics. Explicit options are `--iterations/-i`, `--samples/-s`,
`--bits/-b`, `--summary-only`, `--details`, `--max-slowdown`,
`--vector-exponent/-v`, `--repetition-exponent/-e`, and `--runs/-r`
(as relevant to each executable). Invalid values are rejected before any
measurements run. Measurement reports continue to use the Ariadne logger,
not CSV or standard output.

## Built-in logging CLI options (16 October 2026)

Both benchmarks now add the upstream `logging_command_line()` contribution
from `logging/command_line.hpp` to the common Ariadne
`CommandLineInterface`, as the kernel CLI does. Consequently `--scheduler/-s`
(immediate, blocking, nonblocking), `--theme/-t` (none, light, dark), and
`--verbosity/-v` are available and appear in standard `--help` output.
The benchmark-specific short names have been made non-conflicting:
comparison samples use `-n`, arithmetic vector exponent uses `-x`.
The long option names are unchanged. The argument normalization adapter
preserves logging option values, including `--scheduler immediate`.

The logging scheduler requires an attached thread registry when changed;
standalone numeric benchmarks attach a long-lived registry that reports
no additional application threads, then set the default report verbosity
of 1 before CLI acquisition. The logging contribution can override this
with `--verbosity 0` to mute reports. The numeric library itself has no
logging dependency; this concerns the benchmark executables only.

## Signed-exponent-gap arithmetic at the native range limits (16 October 2026)

**Observed regression:** the user-supplied CI logs for PR #28 at
`3ffefc11` report `test_float_rounding` failing in both
`TestFloatRounding<MultiplePrecision>` instantiations (64 and 192 bits)
on Linux GCC 13, Clang 16, AppleClang 21, and Linux ThreadSanitizer.
The existing assertion `add(up,max,min)==inf_` throws
`FloatMP exponent overflow` instead. `FloatMP::max` and
`FloatMP::min` use `INT64_MAX` and `INT64_MIN` respectively;
subtracting their exponents in the exact-addition alignment exceeds
the signed exponent type before numeric rounding occurs.

**Design:** keep exact GMP alignment for ordinary exponent gaps.
When the unsigned, overflow-safe difference of two exponents exceeds
the sum of both significand widths, the destination precision, and two
bits, the smaller operand
cannot cross any noncoincident rounding boundary at the public result
precision (which may be the destination precision for in-place addition).
Its sign alone
selects the appropriate side of an exactly representable value or a
tie. Instead of making a GMP integer with billions of bits, substitute
a signed one-bit perturbation `2^(-high_precision-result_precision-2)` relative to the
larger significand and perform **one** correctly directed rounding via
`from_ratio` with a power-of-two denominator. Unlike the former
large-gap shortcut, this preserves both directed results and nearest-even
tie breaking for opposite-sign operands. A rounded significand carry
beyond `INT64_MAX` now yields the correctly signed infinity; other
checked-exponent arithmetic still throws on nonrepresentable exponents.

**Regression:** extend the historical `test_limits()` for FloatMP at
both 64 and 192 bits, covering positive/negative maximal finite values,
both signs of the minimum positive finite operand, overflow, adjacent
finite results, higher-precision in-place addition, and
round-to-nearest/downward/upward behavior. The
existing shared assertion remains unchanged. Independent exact
rational models checked 116,000 comparisons between direct and substituted
rounding, including halfway and endpoint significands and cases where the
requested result precision exceeds the dominant operand precision. This is not a
full Ariadne build, and no new CI pass or coverage percentage is claimed
until the published commit is tested on the requested branch.

## Native-precision FloatMP rescaling at extreme exponents (16 October 2026)

**CI follow-up:** the attached `logs_105616396908.zip` for PR #28
(checkout merge `11c9323` incorporating `f1c78c18`) shows that the
original `add(up,max,min)==inf_` regression and all other new
far-exponent arithmetic checks now pass. Nevertheless,
`test_float_rounding` fails on AppleClang 21, GCC 13, Clang 16 and
ThreadSanitizer. The TSAN stack identifies GMP's
`__gmp_overflow_in_mpz -> __gmpz_mul_2exp` via
`FloatMP::to_rational()`, `operator Rational()`, and
`FloatMP(FloatMP const&, RoundingModeType, MultiplePrecision)`.
The triggering expression is `FloatMP wide_high(max,wider)` in the
new historical limits test. This is a production bug, not an invalid
test expectation: exponent `INT64_MAX` must not be expanded into a
`Rational` merely to change FloatMP precision.

**Design fix:** when the precision is unchanged, copy the representation;
otherwise handle nonfinite/signed-zero values directly and rescale a
finite significand using `from_ratio(signed_significand, 1,
original_exponent, target_precision, rounding_mode)`. GMP now works
only with the existing bounded significand and its destination-precision
rounding bits rather than allocating `2^INT64_MAX` limbs. Using a
signed significand retains directed-rounding behavior for negative
operands. Keep the existing exponent representability checks.

**Regression:** extend `test_limits()` to verify exact widening and
narrowing at `INT64_MAX`, preservation of sign, and the already present
in-place wider-precision addition. Tests compare FloatMP values directly;
they do not convert extreme values to Rational for their assertions.
The incoming logs are not a successful test report. A fresh build,
CI execution and coverage report for the published correction are needed.

## Coverage 91: Rational-left FloatMP comparisons (16 October 2026)

**Incoming baseline:** The user-supplied `Archivio 91.zip` is the source-based LLVM coverage report
for the `initial native arithmetic development` work. It reports for `src/floatmp.cpp`: 181/199
functions, 1476/1753 lines, 695/978 branches; for `include/numeric/floatmp.hpp`: 84/102 functions,
197/252 lines and 56/110 branches. The related Coverage workflow #358 at `d2a0e0d0` is green, but
does not assert complete coverage. Regions are secondary and not the acceptance criterion.

**Observed, per-source gap:** In `include/numeric/floatmp.hpp`, all
six `Rational`-left comparison overloads (`==`, `!=`, `<`, `>`,
`<=`, `>=`, lines 417-436 of this baseline) have zero execution
counts. Both outcomes of both branch records at lines 431 and 435
also have zero counts. By contrast, `FloatMP`-left comparisons already
run. In `src/floatmp.cpp`, the unordered return path of both
`cmp(FloatMP,Rational)` and `cmp(Rational,FloatMP)` is also unexecuted
(the conditions have false counts but no true counts).

**Classification and hypothesis:** These are reachable public operations,
not impossible implementation branches or compiler-only artifacts.
Testing finite rational operands strictly below, equal to and strictly
above the FloatMP operand exercises the six left-hand overloads and both
short-circuit outcomes of `<=` and `>=`. Testing a NaN on either
side of each `cmp` verifies the unordered outcome without converting
nonfinite values to exact rationals.

**Test-only intervention:** Extend the existing
`TestFloatRounding<MultiplePrecision>::test_comparison()` with
explicit observable assertions for each ordered outcome and for the
four operand-order/NaN combinations. Do not change production arithmetic,
weaken expectations, or add arbitrary template instantiations.
The next user-supplied coverage report must establish actual changes
in official per-file counters and confirm the report's base commit.
No new coverage improvement or new CI success is claimed for this change
until measured. This is the first coverage hypothesis for Archive 91.

## Coverage report 92 and FloatMP/FloatDP mixed comparisons (17 October 2026)

**Baseline and measured delta:** The user-supplied `Archivio 92.zip` contains the LLVM coverage
report following `02fca0f4`. The published `initial native arithmetic development` branch remains at
that commit before this new intervention. The official per-file counters are:

| File | Archive 91 functions / lines / branches | Archive 92 functions / lines / branches |
| --- | --- | --- |
| `src/floatmp.cpp` | 181/199, 1476/1753, 695/978 | 181/199, 1478/1753, 699/978 |
| `include/numeric/floatmp.hpp` | 84/102, 197/252, 56/110 | 90/102, 207/252, 64/110 |

Thus the preceding Rational-left comparison intervention added six
covered functions, twelve covered lines and twelve covered branch
outcomes across the two files. Archive 92's per-line records show
`floatmp.hpp:417-436` executing six times per operator; at lines
431 and 435 both true and false outcomes are now covered on both
short-circuit comparisons. The unordered paths in the two
FloatMP/Rational `cmp` functions account for the source delta.
A green CI is not a 100% coverage claim.

**Next per-symbol gap:** Archive 92's `src/floatmp.cpp` records show
the dedicated `cmp(FloatDP, FloatMP)` function unexecuted at
lines 1013-1015; of the twelve mixed-comparison operators at
1017-1039, only `operator==(FloatMP,FloatDP)` has executions (four).
The four compound `<=`/`>=` expressions at 1022, 1026, 1034,
1038 therefore contain eight branch records with zero true/false
counts. The corresponding `FloatMP`-left `cmp` function does run,
but that does not exercise the other public operators.

**Classification and targeted test:** These are valid public,
statically distinguished overloads, not impossible invariants.
In the existing `test_comparison()` function, only for
`MultiplePrecision`, compare a FloatMP holding -1.25 against
FloatDP values -2.25, -1.25 and +1.25. Exercise all six operator
families in both operand orders and assert their mathematical truth
values in each of the three ordered outcomes. The operands are exact
in binary, so the test has no rounding-dependent assumptions.
The predicted effect is execution of eleven previously unused
mixed-operator functions and `cmp(FloatDP,FloatMP)`, plus true and
false outcomes for all eight short-circuit branch records.
The actual aggregate effect must be verified in the next LLVM report;
no coverage improvement or new CI success is claimed yet.

**Delivery rule:** The only source modification is to the test; no FloatMP production code or shared
assertions have been weakened. Keep the journal and test together on `initial native arithmetic
development`.

## New-machine performance baseline and direct GMP result rounding (17 October 2026)

**Reference:** the user changed benchmark machines; therefore the provided `Markdown
incollato(20261017-185756).md` is the ONLY performance baseline for this optimization cycle. It
contains 300 iterations and 7 timed samples per operation at 53, 128, 256, and 1024 bits, with 27
operation classes per precision. The total 108-point geometric-mean slowdown is **2.160x**,
time-weighted ratio **2.771x**, and worst case **7.367x** (`atan_nearest`, 53 bits). 70 of 108
ratios are >=2x. All before/after timings must be collected on the same host, Release configuration,
inputs, iterations and sample count. Older machine timings are not comparable.

**Evidence and bottleneck:** FloatMP's add/sub kernel previously
constructed two independent GMP temporaries (`exact` and `one`),
aligned and combined them, then invoked `from_ratio(exact,1,...)`,
which allocated its own FloatMP and copied the exact integer a
second time into the result significand. The multiplication kernel
followed the same pattern. On the new machine, `sub_nearest` is
4.11x, 4.73x, 4.40x, 3.85x slower at the four precisions.
Nearest addition is 2.68x, 3.68x, 3.21x, 3.42x; nearest
multiplication is 2.79x, 2.15x, 1.64x, 1.41x.
The old general-rational path is not needed for these exact binary
integer intermediates.

**Optimization hypothesis:** split the existing integer-denominator
rounding into `round_scaled_integer(FloatMP&,Exponent,Rounding)`.
This helper works directly on a nonzero, already-owned positive GMP
significand, with its sign stored as a separate bit; it retains
the same guard/sticky/tie-to-even checks and checked exponent arithmetic.
`from_ratio(n,1,...)` calls this same helper after copying the
numerator exactly once, preserving all other call sites.
`add_sub` and `mul` instead construct the output first, do the
GMP accumulation directly inside its significand and round in-place,
eliminating the extra `mpz_t` temporaries and one integer copy.
The very-large-exponent signed-sticky branch remains unchanged.
Exact cancellation preserves the pre-existing signed-zero rule
(downward yields negative zero). For opposite-sign additions, the
sign is adjusted if the subtraction of magnitudes underflows.
NaN/infinity/zero cases, exception checks and precision propagation
are untouched.

Rebuild the full project and run all affected tests/CI before accepting this production refactor.
Use a fresh same-machine 300x7 benchmark to record per-operation and aggregate deltas, including
possible regressions in the already-fast operations. The hypothesis predicts improvement primarily
in add/sub/mul; no result or attainment of <2x is claimed until measured. Treat transcendental,
division, and square root as separate follow-up algorithmic work, not as effects of this change.

## Warmed-up benchmark and non-unit quotient storage (17 October 2026)

**Benchmark replacement:** The user provided a further same-machine
measurement `Markdown incollato(20261017-190359).md` after the prior
warm-up run `Markdown incollato(20261017-190253).md`. This latest
report is the performance reference for subsequent improvements.
It measures 27 operations x 4 precisions, 300 iterations and 7
samples. Previous tables remain historical, not calibration targets.

| Bits | New geometric mean | New time-weighted ratio | Worst case |
| --- | ---: | ---: | --- |
| 53 | 1.202x | 2.088x | 3.851x (`atan_nearest`) |
| 128 | 1.938x | 2.857x | 4.290x (`exp_nearest`) |
| 256 | 1.600x | 2.013x | 3.674x (`exp_nearest`) |
| 1024 | 1.471x | 2.948x | 3.663x (`acos_nearest`) |
| ALL | **1.530x** | **2.698x** | **4.290x** |

Across 108 operation/precision pairs, **45** remain >=2x and **18** are >=3x (computed from reported
median times). Compared to the 19:02 warmed-up measurement, the geometric mean decreased from 1.816x
to 1.530x and 15 additional cases fell below 2x; however, the worst-case ratio remained above 4x.
Notable FloatMP absolute changes: 53-bit `add_nearest` 127.223->62.780 ns, `sub_nearest`
125.557->51.667 ns, 128-bit `mul_nearest` 76.250->37.363 ns, 256-bit `sub_nearest` 118.887->53.333
ns, and 1024-bit `add_nearest` 100.557->63.057 ns. Do not treat the differences as a controlled
performance attribution. The current success criterion remains all 108 ratios **strictly below 2x**
with mean as close to 1x as feasible.

The general `from_ratio` path (nonunit denominator) previously made separate GMP absolute-value
copies of numerator and denominator and a temporary quotient, then copied that quotient into the
return value. Unlike the denominator=1 path, division still used five GMP temporaries. The new
nonunit path reuses positive operands directly, builds an absolute-value scratch only for a negative
operand, computes the quotient directly in `result._significand`, and compares the exact remainder
against the active divisor. Both quotient normalization, nearest-even tie handling, directed
rounding and exponent carry checks remain algebraically identical. The same behavior applies to
Rational construction and signed division; negative denominators remain supported at the internal
helper level.

This does not relax any old assertion. CI and the next same-host benchmark must verify both
correctness and any actual speedup. No performance delta is claimed for this nonunit-quotient change
before measurement. Follow-up needs separate work on exp, acos/asin, and general trigonometric
certification.

## Benchmark 19:08 and dyadic certified-arithmetic fast path (17 October 2026)

**New reference:** the warmed-up user report `Markdown incollato(20261017-190811).md` replaces the
19:03 measurement for subsequent experiments. It has 27 operations at 53/128/256/1024 bits, each
measured at 300 iterations and seven samples.

| Bits | Geomean | Time-weighted | Worst |
| --- | ---: | ---: | --- |
| 53 | 1.134x | 2.001x | 3.799x (`atan_nearest`) |
| 128 | 1.852x | 2.717x | 4.019x (`exp_nearest`) |
| 256 | 1.532x | 1.967x | 3.601x (`exp_nearest`) |
| 1024 | 1.438x | 2.936x | 3.653x (`acos_nearest`) |
| ALL | **1.467x** | **2.661x** | **4.019x** |

Across all 108 pairs, 42 ratios are >=2x, 13 >=3x and 1 >=4x. The 19:03 report had 1.530x geomean,
2.698x total-time ratio, 4.290x worst, 45 ratios >=2x and 18 >=3x. Selected FloatMP division
improvements: nearest at 53 bits 231.250 -> 176.803 ns; at 128 bits 229.860 -> 188.057 ns; at 1024
bits 365.000 -> 312.917 ns. 53-bit construction from rational 314.167 -> 226.390 ns. These
observations are consistent with the nonunit-rational change in `c2a0db3d`, but neither report
independently records the measured commit; CPU warm-up/frequency and independent exact oracles
variation also matter.

**Cross-cutting optimization:** Certified endpoints returned by
exp/log/trigonometric algorithms are often exact dyadic rationals.
Previously `FloatMP::from_rational` treated their denominator as
general and performed GMP quotient/remainder. For a canonical
dyadic `n/2^k`, the same exact value is `n * 2^-k`, so
detect the single-set-bit denominator and reuse the
already-tested `round_scaled_integer` path for the signed
integer numerator and scale `-k`. A shift larger than the
representable Exponent falls back to the existing path.
The existing nearest-even, directed rounding, carry-overflow and
special-value contracts are unchanged; non-dyadic denominators
still use the general division implementation.

**Argument reduction:** Repeated `x = x / Fraction(2)` in
`exp_interval`, `log_interval`, and `sine_cosine_intervals`
creates temporary rationals and invokes general division.
Replace only these operations with a new in-place
`Fraction::halve()` that uses `mpq_div_2exp`. It is exact,
including negative inputs, and leaves all argument thresholds,
Taylor recurrences, certified error bounds and reconstruction
formulas unchanged. A standalone GMP harness compared 961 canonical
signed rational cases divided by powers of two to denominator scaling,
confirming identical exact fractions. Standalone exploration of
different exponential reduction limits yielded workload-dependent
results, so the reduction thresholds remain unchanged.

The existing shared differential exp/log/trigonometric suite must pass. Full CI and a fresh 300x7
benchmark on the warmed-up user's machine are required before accepting a measured speedup. None is
claimed. Global target: worst <2x, geomean approaching 1x.

## Benchmark 19:16 and one-recurrence arctangent (17 October 2026)

**New benchmark:** `Markdown incollato(20261017-191618).md`, same new
machine, 300 iterations, seven samples and four precision groups.
Latest result: geomean **1.463x**, time-weighted **2.617x**, worst
**4.121x** (`atan_nearest`, 53 bits). By precision: 53 bits
1.204x / 2.143x / worst 4.121x; 128 bits 1.753x / 2.631x /
worst 3.924x (`tan_nearest`); 256 bits 1.506x / 1.880x /
worst 3.574x (`tan_nearest`); 1024 bits 1.441x / 2.871x /
worst 3.612x (`acos_nearest`), where each row lists geomean,
time-weighted, and worst. Out of 108 points **49** are >=2x,
**11** >=3x, and **1** >=4x; the prior 19:08 report had 42,
13, and 1 respectively. Aggregate geomean and weighted ratio
improved very slightly from 1.467x and 2.661x, but the global
worst worsened from 4.019x. The dyadic/halving change in
`f93538c3` is consistent with a reduction in measured
`exp_nearest` FloatMP time by 25%, 17%, 20% and 14%
at 53/128/256/1024 bits respectively; benchmark metadata does
not include measured commit identity. Unix and Coverage CI for
`f93538c3` passed at this inspection; Windows was still running.

The previous `small_atan` maintained upper and lower fixed-point power recurrences separately,
requiring two independent GMP multiplications and directed shifts for each Taylor term. The same
kernel is used by atan, pi interval computation, and inverse-trigonometric functions.

**Certified single-recurrence replacement:** for `|x|<=1/2`,
set `Q=2^B`, `a=floor(Q|x|)`, `b=floor(a*a/Q)`,
`p_0=a`, and `p_(n+1)=floor(p_n*b/Q)`.
Let `P_n=Q|x|^(2n+1)`, `e_n=P_n-p_n`. Since
`0<=Q*x*x-b<2` and `p_n/Q<=|x|<=1/2`,
`0<=e_(n+1)<e_n/4+2` with `e_0<1`, and thus
`0<=e_n<4` for all n. The exact scaled Taylor term
`P_n/(2n+1)` exceeds the truncated integer
`floor(p_n/(2n+1))` by less than 5 units. Therefore an
alternating partial sum of n+1 such integer terms differs
from the exact corresponding sum by at most `5*(n+1)`.
The complete alternating tail has the sign of the next
term and magnitude at most `P_(n+1)/(2n+3)`,
which is below `p_(n+1)+4`. Subtract/add the
term-error bound to both endpoints and the tail to the
appropriate endpoint depending on parity. Divide endpoints
by Q. For negative x, negate and reverse the endpoints.
These are rigorous inequalities, not heuristic truncation
error estimates; the original guard bits and stopping rule
are retained.

**Independent check:** 595 pseudo-random and boundary rational
arguments across work=48,85,160,288,1056 were compared
against high-precision mpmath evaluations; every generated
interval enclosed the numerical reference. This is numerical
support, NOT a formal proof of containment; the inequalities
above establish mathematical correctness. A standalone GMP
microbenchmark has not been used to claim a speedup.

The new single-recursion algorithm and test expectations must pass Unix, Windows and Coverage CI.
The performance effect awaits a fresh same-host benchmark: neither a <2x worst ratio nor a new
speedup is claimed yet.

## Benchmark 19:22 and one-root certified cosine for tangent (17 October 2026)

**Latest warmed-up same-machine measurement:** `Markdown incollato(20261017-192212).md`,
300 iterations, 7 samples, 27 operations at 53/128/256/1024 bits.
This report replaces 19:16 as the performance reference for subsequent
work. The 108-pair geometric mean is **1.398x** (previous 1.463x);
time-weighted ratio is **1.805x** (previous 2.617x); global worst is
**3.719x**, `tan_nearest` at 128 bits (previous 4.121x).
42/108 ratios remain >=2x and 10/108 >=3x, versus 49 and 11
previously. By precision (geomean, time-weighted, worst):
53 (1.145x,1.963x,3.292x atan), 128 (1.765x,2.293x,3.719x tan),
256 (1.440x,1.496x,3.561x tan), 1024
(1.314x,1.806x,3.138x tan). Measurements do not embed an exact
code revision, so do not claim an isolated causal attribution.
Comparing the 19:16 and 19:22 FloatMP times suggests the
single-recurrence atan change greatly helped atan (19-52%),
asin (13-47%) and acos (14-46%). Unix and Coverage on
`bd412a26` succeeded; Windows was in progress on inspection.

**Discarded optimization:** A fast tangent ratio computed by
outward-rounded integer division of dyadic rational endpoints
was investigated first. An independent GMP harness verified its
enclosure across 120,000 random dyadic interval divisions.
However, native GMP microbenchmarks showed that it was slower
than the existing exact `mpq_div`, particularly at 1024 bits
(roughly 462ns versus 141ns for one representative ratio).
No such dyadic-quotient shortcut was merged.

**Next targeted kernel:** `small_sine_cosine(...,both)` is used
by `tan` and by double-angle reconstruction. It currently computes
both cosine bounds from two large integer square roots, even when
the sine enclosure is very tight.

**Certified one-root construction:** Let `Q=2^fixed_bits` and
`[L,U]` be the already certified scaled sine magnitude interval,
clamped to `[0,Q]`. For `U<=8Q/9`, define
`f(s)=sqrt(Q^2-s^2)`. Its derivative magnitude satisfies
`|f'(s)|=s/sqrt(Q^2-s^2) <= 8/sqrt(17) < 2`
on `[0,U]`. Therefore
`f(U) <= Q*cos(|x|) <= f(L) <= f(U)+2*(U-L)`.
With `c=floor(f(U))`, the integer interval
`[c, c+1+2*(U-L)]` rigorously encloses `Q*cos(|x|)`,
including exact-square cases. It needs only one `mpz_sqrt`
rather than two square roots and a remainder. When
`U>8Q/9`, keep the original exact two-root construction.
The guard is an exact GMP integer comparison (9U<=8Q),
not a floating-point heuristic. Sine, tangent pole handling,
rounding decisions, Taylor error bounds and argument reduction
are unchanged. This is an *outward* enclosure, never an
uncertified cosine approximation.

**Independent check:** A standalone native GMP harness generated
80,000 integer sine intervals at scales corresponding to
53,128,256,1024 bits, including near-sin(1) values, and verified
the new cosine interval always contains the previous exact
two-root interval; the lower endpoints agreed. In that
isolated harness, computing the cosine bounds was roughly
1.5-2x faster with one root. This is not an end-to-end
Ariadne speedup claim.

No historical test or exception contract was weakened. Run Unix, Windows and Coverage CI, then
compare a fresh warmed-up 300x7 benchmark on the user's machine to this 19:22 report. The numerical
and performance outcome of this new commit is not yet established in Ariadne. Global objective:
worst strictly <2x, with geometric mean near 1x.

## Rejected one-root tangent experiment: controlled 1000x11 results (17 October 2026)

The same-host 1000-iteration, 11-sample measurements compare the
one-root cosine experiment `368348c0` with its earlier implementation
`bd412a26`. The source reports do not embed commit SHAs;
the code identities were identified by the user.

| Metric (108 pairs) | Before | One-root experiment |
| --- | ---: | ---: |
| Worst FloatMP/FloatDP ratio | 4.666x (atan, 53 bits) | 4.742x (atan, 53 bits) |
| Ratios >= 2x | 36/108 | 36/108 |
| Ratios >= 3x | 13/108 | 13/108 |
| Ratios >= 4x | 1/108 | 1/108 |

| Bits | FloatMP tan_nearest before (ns) | After (ns) | Reduction |
| --- | ---: | ---: | ---: |
| 53 | 2592.750 | 2537.250 | 2.14% |
| 128 | 3524.166 | 3420.083 | 2.95% |
| 256 | 4785.541 | 4671.333 | 2.39% |
| 1024 | 18061.542 | 17363.250 | 3.87% |

**Decision: rejected / reverted.** The improvement was marginal
(about 2–4% for tangent) and insufficient to address the global
worst-case slowdown. The previous implementation was restored;
retain the mathematical idea as an unselected experiment, not an
accepted production optimization. Higher-value targets included
53-bit atan and 128-bit tan.
## Certified atan(1/2)-centered argument reduction (17 October 2026)

**Starting point:** CI-green source at `b1602707` (same numerical
implementation as `b3a5522d`). The latest user-supplied benchmark
is `Markdown incollato(20261017-192855).md`, using 1000 iterations,
11 samples on the warmed-up new machine. It reports 108 paired
observations, geomean **1.389x**, time-weighted **1.818x**, worst
**4.742x** (`atan_nearest`, 53 bits) and 36 ratios >=2x.
This is the pre-intervention baseline; no new timing is yet available.

They cluster just *above* 1/2. The previous `atan_interval` switches at 1/2 to `atan(x) = pi/4 +
atan((x-1)/(x+1))`; the reduced argument is near -1/3. An independent GMP implementation of the
existing fixed-point recurrence found 27, 50, 91, 333 Taylor steps for the 32 exact benchmark
operands at 53,128,256,1024 bits, respectively (work=bits+32), even after pi is cached. Centering
instead at 1/2 reduces these to **one step each**. These are recurrence iteration counts, not
end-to-end timings.

**General exact transformation:** For positive
`x in [1/4,5/7]`,
`atan(x) = atan(1/2) + atan((2*x-1)/(x+2))`.
The reduced argument is monotone in x, taking values in
`[-2/9,3/19]`, hence safely within the domain `|r|<=1/2`
of the existing certified single-recurrence Taylor kernel.
The atan addition identity has no branch ambiguity for
positive x in the chosen interval. For negative x use oddness,
negating and reversing the certified interval. Values with
`|x|<1/4` use the prior direct Taylor series; positive
`x>5/7` uses the unchanged pi/4 or pi/2 reduction.
All interval operations remain exact.

**Certified reusable constant:** Add `atan_half_interval(work)`
with a `thread_local` cache of the *interval*, not a rounded value,
recomputing only if the requested work precision exceeds the cached
precision. Its endpoints are obtained from the already validated
`small_atan(1/2,work)` kernel; reusing a higher-precision enclosure
at lower precisions is always safe. Summing both certified intervals
preserves outward bounds. The outer `certified` loop retains
exactly the previous test: rounded lower and upper endpoints must
agree in the requested mode, otherwise increase work precision.
This preserves correctly rounded results and all four modes,
including ties, directed rounding and NaN/infinity handling.

**Independent checks:** A GMP C++ harness verified 50,000 exact
rational reduction identities (including the boundaries), and
the bound on the reduced magnitude. A separate GMP C++ probe
reproduced the 32 benchmark arguments and old-versus-new Taylor
iteration counts at all four advertised precisions.
Neither check replaces an end-to-end Ariadne build or a controlled
performance benchmark.

**Ariadne regression:** Extend the historical shared `test_precision_regressions()` for
`MultiplePrecision` with operands just below, equal to and just above 1/4, 1/2 and 5/7, plus low
magnitudes and the existing reduction region; both signs; six requested precision steps
(53,7,128,1024,256,53) to exercise a cache upgrade and reuse; and all four IEEE rounding modes.
Construct FloatMP inputs via explicit rounding to avoid violating the exact Dyadic constructor, then
give the oracle the identical binary input. The existing sine/cosine/tan/asin/acos and pi tests
remain unchanged.

**Acceptance:** Validate Unix, Windows and Coverage CI, then
collect a same-machine, same-build, fully warmed-up benchmark with
1000 iterations and 11 samples; compare all 108 ratios, especially
`atan_nearest` 53/128/256/1024 and derived
`asin`/`acos`. The aspirational global target is worst
strictly below 2x and geomean near 1x. No improvement is claimed
until the new benchmark is measured; if regressions occur, classify
implementation, test and environment causes explicitly.

## Benchmark 19:48: atan acceleration and inverse-trigonometric regression (17 October 2026)

**Incoming measurement:** `Markdown incollato(20261017-194856).md`
is the first warmed-up 1000-iteration/11-sample benchmark after
`53f00b55`. Its pre-change comparator is
`Markdown incollato(20261017-192855).md` (same protocol and host).

| Metric (108 operation/precision pairs) | Before | After |
| --- | ---: | ---: |
| Worst | 4.742x atan@53 | **4.043x acos@53** |
| Ratios >=2x | 36/108 | **36/108** |
| Ratios >=3x | 13/108 | **13/108** |

The new half-centered `atan` reduction is highly effective for standalone `atan_nearest`: FloatMP
times at 53/128/256/1024 bits changed from 2601.000/3792.208/5639.750/36879.416 ns to
1718.750/2080.542/2223.834/2572.000 ns, reductions of 33.9%/45.1%/60.6%/93.0%.

**Unacceptable unintended costs:** `asin` became slower by
27.8%/24.0%/16.0% at 53/128/256 bits, and `acos` by
23.4%/22.1%/14.2%; both improve slightly at 1024 bits.
The latest global worst is therefore `acos` at 53 bits.
Unix, Windows and Coverage CI on `53f00b55` all passed, so
this is a measured performance regression, not a known
numerical-correctness failure.

**Root-cause hypothesis:** `asin(x)=2*atan(x/(1+sqrt(1-x*x)))`
passes an argument close to `2-sqrt(3)=0.267949...` for
`x` near 1/2, the current 32-input benchmark pool. The
centered atan identity activates for this argument because
`1/4 < 2-sqrt(3) < 1/3`. A standalone GMP fixed-point
iteration probe compared the direct kernel and the centered
reduced kernel at 53/128/256/1024 bits (using work=bits+32):
direct requires 22/42/76/278 iterations, whereas the
centered reduced kernel needs 19/35/63/231. The savings
at moderate work precision are insufficient to compensate
for interval-cache combination, extra fraction arithmetic
and certified-constant handling; at 1024 bits, the saved
iterations outweigh the overhead. This is a strong inference
from source and measurements, not an instrumented per-function
profile.

**Next hypothesis: precision-sensitive crossover.** Prefer the
existing direct certified Taylor kernel for `|x|<1/3`
when `work<=512` bits, retaining the current `|x|<1/4`
direct region for higher work precision. In the centered
region `[1/3,5/7]`, the transformed argument lies in
`[-1/7,3/19]`, narrower than before. The standalone atan
benchmark operands near 1/2 stay on the fast centered branch
at every precision. `asin`/`acos` operands near 1/2
should return to the direct branch at moderate precision,
without special-casing the benchmark or changing certified
interval semantics. The 512-bit crossover is a performance
hypothesis to be validated, not a numerical threshold.

Add signed inverse- trigonometric checks immediately around 1/2 to the existing asin/acos suite. No
previous assertions are removed. All extrema are still computed as outward-certified intervals and
the final equality-of-rounded-endpoints criterion is unchanged. The next CI and warmed-up 1000x11
benchmark must validate the precision-sensitive dispatch and any performance claim; do not attribute
a speedup to this patch in advance.

## Benchmark 19:54: validated 1000x11 baseline and centered sine/cosine trial (17 October 2026)

**Latest usable baseline:** `Markdown incollato(20261017-195459).md`
is the user's rerun on the same warmed-up machine with the CPU no
longer occupied by Coverage. It is the valid **after-`e9eeb095`**
measurement (1000 iterations, 11 samples, 27 operations at each of
53/128/256/1024 bits). **Discard** the immediately preceding
`Markdown incollato(20261017-195337).md` for quantitative performance
decisions: Coverage was simultaneously using the CPU, as the user
explicitly confirmed. The valid pre-`e9eeb095` comparator is the
19:48:56 1000x11 measurement.

| Aggregate | 19:48 before | 19:54 after |
| --- | ---: | ---: |
| Time-weighted ratio | 1.580x | **1.541x** |
| Worst slowdown | 4.043x (acos 53) | **3.538x (cos 128)** |
| Ratios >=2x | 36/108 | **44/108** |
| Ratios >=3x | 13/108 | **13/108** |

`asin` FloatMP median reductions versus 19:48 were 22.4%, 17.7%, 12.3% at 53/128/256 bits (2.6%
slower at 1024); `acos` decreased 19.1%, 16.7%, 10.9% (5.4% slower at 1024). **Unix, Windows and
Coverage on `e9eeb095` are all green.**

**Next bottleneck:** cos@128 remains 3.538x, tan@128 3.507x,
tan@256 3.357x and log@53 3.333x. All are much larger than
the 2x worst-case target. The current trigonometric kernel
evaluates the sine/cosine Taylor series around zero on the
benchmark's 32 arguments clustering near 1/2; for tangent,
it derives cosine from sine via one exact integer root.
The new approach exploits a *general mathematical neighborhood*
of +/-1/2, never matching preselected benchmark indices.

**Certified local sine/cosine transformation:** Store certified
intervals `S = sin(1/2)`, `C = cos(1/2)` in a thread-local cache,
recomputing them when greater precision is requested. For
`y=|x|=1/2+d`, Taylor's theorem and the global bounds
`|sin''(t)|<=1`, `|cos''(t)|<=1` give

    sin(y) in S + C*d + [-d*d/2,+d*d/2]
    cos(y) in C - S*d + [-d*d/2,+d*d/2].

Each interval operation is performed with exact GMP rational
arithmetic, including sign-aware multiplication by d.
For a requested work precision `work`, take the shortcut
only when `|d|<=2^-ceil(work/2)` and there were no previous
halvings. Then `d*d/2<=2^(-work-1)`; center enclosures are
computed at `work+16` and certified, so the local error is
smaller than the requested work unit. For other inputs, and
whenever certified refinement increases work sufficiently that
the condition no longer holds, use the old kernel unchanged.
For negative x, sine is odd and cosine even. Crucially, this
is an *outward* interval, not an approximation rounded to the
requested result. No correct-rounding criterion is relaxed.

**Independent check and limits:** A standalone rational-bound
test of the linearized intervals over 600 near-center positive
and negative deviations at 53/128/256/1024-bit scales enclosed
365-digit mpmath references for both sin and cos. The guarantee
comes from Taylor's theorem, not the numerical sample. No end-to-end
speedup is claimed for the shortcut. It may make low-precision
operations slower due to exact-rational overhead; the next 1000x11
benchmark must test all 108 cases and the per-operation absolute
timings before accepting it. A bad result warrants rollback.

Revisit a precision after updating the cache to check its reuse. Keep the historical tests and
one-root tangent implementation. Run Unix, Windows and Coverage CI for this commit before relying on
it. The global target remains worst strictly <2x and geomean approaching 1x.

## Benchmark 20:00: isolate the centered trigonometric fast path (17 October 2026)

**Measured report:** `Markdown incollato(20261017-200024).md`
is the user's new same-host 1000-iteration, 11-sample benchmark
after `4c75d3a7`, compared with the valid 19:54:59 report
before `4c75d3a7`. The prior 19:53 run remains invalid for
comparison because concurrent Coverage occupied the CPU.

| Aggregate metric | Before 4c75d3a7 | After 4c75d3a7 |
| --- | ---: | ---: |
| Geometric mean (108 ratios) | 1.375x | **1.300x** |
| Total-time ratio | 1.541x | **1.455x** |
| Worst-case ratio | 3.538x (cos@128) | **4.934x (tan@128)** |
| Ratios >=2x | 44/108 | **35/108** |
| Ratios >=3x | 13/108 | **13/108** |

**Direct FloatMP timing effects of 4c75d3a7:**

| Precision | sin_nearest | cos_nearest | tan_nearest |
| --- | ---: | ---: | ---: |
| 53 | +21.3% | +12.0% | **+36.1%** |
| 128 | +5.9% | -0.9% | **+34.0%** |
| 256 | **-14.3%** | **-18.0%** | **+30.4%** |
| 1024 | **-67.5%** | **-67.9%** | -1.8% |

A negative percentage means a faster absolute FloatMP time.
The local cached sin/cos enclosure therefore provides a major
high-precision benefit, but the `TrigOutputs::both` tangent
path is an unacceptable regression. The likely reason is that
combining cached dyadic enclosures with a small exact rational
`delta` and the exact `delta^2/2` remainder enlarges
intermediate denominators. `tan` divides two such endpoints
as general GMP rationals, whereas the previous full Taylor
kernel delivered compact fixed-point dyadics and used one
integer square root for cosine. This is a source-grounded
performance hypothesis, not yet a per-function profiler
trace. On the measured host, the effect is clearly negative
for tangent from 53 to 256 bits.

**Targeted follow-up:** Keep the certified centered
sin/cos fast path ONLY when `halvings==0`,
`work>=256` and a single result (`sine` or `cosine`)
is requested. For `TrigOutputs::both`, retain the
previous Taylor kernel and one-root cosine construction
at every precision; this both prevents expensive local
rational interval division and preserves the same behavior
for trigonometric double-angle reconstruction. The
`work>=256` threshold avoids small-precision cache/rational
overhead and corresponds approximately to precision
>=224 bits at the initial 32-guard-bit call. These
thresholds affect only computational cost, never output
semantics or certification. All existing certified bounds
and final rounded-endpoint equality rules are unchanged.

**Acceptance:** The performance hypothesis predicts
preserving most of the 256/1024-bit sin/cos benefit while
returning tangent to roughly the pre-`4c75d3a7`
timings (subject to machine variation). Never claim
the predicted measurements as facts until a new
warmed-up, unloaded, same-machine 1000x11 report is
available. In the differential rounding test matrix,
include widths 192 and 224 bits around the dispatch
crossover, retaining all existing precisions, signs and
four rounding modes. The previous tests are not weakened.
Confirm Unix, Windows and Coverage CI for the follow-up
commit. Later, optimize tangent independently, potentially
by outward rounding its interval endpoints to compact
dyadics before exact division, subject to a rigorous
error-width analysis and an isolated microbenchmark.

## Controlled 20:06 benchmark: centered tangent cache selection (17 October 2026)

The same-host 1000-iteration, 11-sample reports compare `4c75d3a7`
with `5116d004`. The earlier 19:53 measurement coincided with
other machine activity and is excluded from performance attribution.

| Measure | Parent | Selected cache policy |
| --- | ---: | ---: |
| Geometric mean | 1.299815x | **1.300768x** |
| Time-weighted total | 1.454818x | **1.419272x** |
| Worst slowdown | 4.934x (tan@128) | **3.702x (tan@128)** |
| Slowdowns >= 2x | 35/108 | **34/108** |
| Slowdowns >= 3x | 13/108 | **8/108** |
| Slowdowns >= 4x | 3/108 | **0/108** |

| Precision | FloatMP tangent before (ns) | After (ns) | Change |
| --- | ---: | ---: | ---: |
| 53 bits | 3431.209 | 2518.917 | **-26.6%** |
| 128 bits | 4714.917 | 3478.375 | **-26.2%** |
| 256 bits | 6289.458 | 4744.625 | **-24.6%** |
| 1024 bits | 17708.375 | 17037.167 | **-3.8%** |

**Selection:** limit centered sin/cos caching to single-output
evaluation with `work>=256`. This avoids unnecessary cache
initialization in short tangent operations while keeping the
certified numerical algorithm unchanged.
## Cached certified tan(1/2) with local tangent evaluation (17 October 2026)

**Starting state:** `5555f262`, which passed all three GitHub Actions
workflows (Unix run 39065677444, Windows run 39065677386, Coverage
run 39065677381). The user-confirmed valid 1000-iteration/11-sample
baseline is `Markdown incollato(20261017-200644).md`, taken after
`5116d004` and before this new change:

| All 108 operation/precision pairs | Current |
| --- | ---: |
| Time-weighted ratio | **1.419x** |
| Worst slowdown | **3.702x** (`tan_nearest` at 128 bits) |
| Slowdowns >=2x | **34/108** |
| Slowdowns >=3x | **8/108** |

Another significant outlier is `cos_nearest` at 128 bits (3.660x). Earlier attempts to compute
tangent from local cached sine and cosine independently caused ~25-35% slowdown at low/medium
precisions because their general rational endpoints were divided exactly on every call. The verified
`5116d004` therefore restricts the local sine/cosine path to single-output functions. This tangent
improvement is **independent** of that route.

**New, general identity for values very near 1/2:** Let
`y=|x|=1/2+delta` and `T=tan(1/2)`. Then by Taylor's
theorem,
`tan(y)=T+(1+T^2)*delta+R`. For
`|delta|<=2^-ceil(work/2)` with `work>=32`,
`y in [1/4,3/4]`. Over that interval
`|sin(y)|<=3/4` and
`cos(y)>=1-y*y/2>=23/32>1/2`.
Consequently `0<=tan(y)<=3/2`,
`sec(y)^2<=4`, and
`|tan''(y)|=|2 tan(y) sec(y)^2|<=12`.
Therefore the rigorous remainder bound is
`|R|<=6 delta^2`. Negative arguments use oddness,
with reversed endpoints. This is not a heuristic
approximation; it certifies an entire open neighborhood
around the center and is independent of benchmark inputs.

**Cached certified endpoint construction:** The existing
`half_trigonometric_intervals(work+48)` gives proven sine
and cosine enclosures at `1/2`, both with positive cosine.
Perform their exact interval division once per thread and
precision upgrade to enclose `T`. Quantize both endpoints
**outward** to dyadics with denominator `2^(work+32)`
using `mpz_fdiv_q` for the lower endpoint and
`mpz_cdiv_q` for the upper endpoint. Cache both T and the
outward-rounded derivative interval
`[1+T.lower^2, 1+T.upper^2]`; its monotonicity is valid
because `T>0`. The resulting per-call operations are
limited to cached exact dyadic additions/multiplications
by delta and the explicit rational remainder interval.
No division of separately reconstructed sine/cosine
intervals occurs on repeated calls. A precision upgrade
recomputes the cache; a tighter cached interval is valid
for lower work precisions. The existing `certified` loop
still compares BOTH outward endpoints rounded in the
requested mode and refines if they differ. Outside the
neighborhood, retain all existing trigonometric paths
and exception contracts, including pole detection.

**Independent numerical check:** An external Python
fraction-arithmetic + mpmath model tested 1,550
containments across 7/53/128/256/1024 bits and both
signs, checking interval enclosure at the requested
working precision. The proof is the derivative bound
above, not the finite numerical sample. The repository
C++ suite and Windows CI have not yet been run for this
new commit.

Revisit 53 bits after a 1024-bit cache upgrade to test reuse. No old tests or rounding conditions
are relaxed.

**Acceptance:** Require Unix, Windows and Coverage success.
Rebenchmark on the user's warmed-up unloaded host with
1000 iterations, 11 samples, same input pool and Release
flags. Expect a major reduction in `tan_nearest`, but
no actual speedup is claimed until measured. Quantify
all 108 ratios and inspect any shifts in the worst case;
the hard objective remains worst <2x with geomean near 1x.

## Benchmark 20:19 and dyadic fixed-point centered sin/cos endpoints (17 October 2026)

**User-measured result:** `Markdown incollato(20261017-201956).md`,
1000 iterations, 11 median samples, warmed-up and unloaded same host.
Compare solely with the immediately preceding
`Markdown incollato(20261017-200644).md` at `5555f262`.
The new report measures the certified centered tangent cache
introduced at `4ae35e8c`; all 108 operation/precision pairs are
present. The new latest baseline is:

| Statistic | Before 4ae35e8c | After 4ae35e8c |
| --- | ---: | ---: |
| Total-time ratio | 1.419272x | **1.294434x** |
| Worst-case | 3.702x (tan@128) | **3.613x (cos@128)** |
| Pairs >=2x | 34/108 | **31/108** |
| Pairs >=3x | 8/108 | **7/108** |

The new tangent kernel delivered dramatic reductions in
absolute FloatMP `tan_nearest` time:
53 bits 2518.917->1415.083 ns (-43.8%, ratio 1.732x);
128 bits 3478.375->1759.375 ns (-49.4%, ratio 1.805x);
256 bits 4744.625->1879.917 ns (-60.4%, ratio 1.347x);
1024 bits 17037.167->3169.375 ns (-81.4%, ratio **0.553x**).
All four tangent ratios are now <2. The benchmark shift
also exposes `cos_nearest` at 128 bits (3.613x) as the
new worst; `exp_nearest` at 128 bits is 3.272x,
`acos_nearest` at 53 bits 3.255x, `atan_nearest`
at 53 bits 3.165x, and `pow7_nearest` at 53 bits 3.103x.
The aggregate objective worst <2x is NOT attained.
GitHub Unix run 39066193945, Windows run 39066193956,
and Coverage run 39066193962 all ultimately succeeded
for commit `4ae35e8c` (status verified during this intervention).

**Performance source inspection:** The 128-bit cosine still
takes the direct fixed-point Taylor kernel: the old
centered sin/cos cache was enabled only for `work>=256`,
while the initial requested work is `precision+32=160`.
Earlier use of exact GMP `Fraction` arithmetic to center
cosine at this precision had only marginal benefit.
The expensive path performs exact dyadic-rational
multiplications, endpoint additions, repeated canonicalization
and construction. The latest tangent optimization demonstrated
that a cache of *outward-rounded dyadic integer* endpoints
can avoid this overhead.

**New proposed local kernel:** For `y=|x|=1/2+d` and
`|d|<=2^-ceil(work/2)`, use the unchanged certified Taylor
bounds
`sin(y) in S+C*d+[-d²/2,+d²/2]` and
`cos(y) in C-S*d+[-d²/2,+d²/2]`.
On a canonical dyadic `d=n/2^k`, quantize cached
certified half-angle intervals outward to a common
`Q=2^(work+16)` using floor/ceiling integer division.
Store four scaled center endpoints per thread and
upgrade them only when `work` increases. Evaluate
`Q*C*d` and `Q*S*d` with signed GMP integer
multiplication and directed floor/ceiling shifts by k,
choosing reversed coefficient endpoints when n<0.
Since `|d|<=2^-ceil(work/2)`,
`d²/2 <= 2^(-work-1)`; at this scale a
conservative certified remainder is the exact integer
`2^(Q_bits-work-1)`. Add/subtract it outward.
Construct each final interval endpoint as a dyadic
`Fraction(scaled_integer,Q_bits)`. Negative inputs
negate the sine interval, cosine remains even.
This is a rigorous entire-neighborhood enclosure:
there is NO weakening of the rounded-endpoint
agreement test. Keep the previous exact-rational
centered code for non-dyadic offsets and the old
general Taylor kernel for all other inputs.
Do not affect the `TrigOutputs::both` path
or the separately cached centered tangent kernel.

**Dispatch:** Lower the single-output centered-kernel
threshold from `work>=256` to `work>=128`,
thereby exercising it at 128-bit target precision
(initial `work=160`) while leaving 53-bit
(initial `work=85`) on the older, measured-faster path.
The 96/128/192/224/256/1024-bit regressions
cover the threshold and precision-cache upgrades.
The threshold is solely a performance hypothesis,
not a change of function semantics.

**Independent checks (not a substitute for Ariadne CI):**
A high-precision Python/mpmath dyadic fixed-point
model checked 1260 combinations across working
precisions 85,128,160,224,256,288,1056;
both sine and cosine outward intervals contained
the high-precision evaluation for signed dyadic
offsets. The mathematical Taylor bound above
provides the proof, not these finite samples.
A standalone GCC/GMP microbenchmark comparing
the local rational and integer endpoint routines,
including GMP allocations and final rational
canonicalization, measured 550 vs 250 ns at
work=160, 567 vs 272 ns at work=288, and
1014 vs 444 ns at work=1056, for ~2.1-2.3x
local-kernel speedups on the runner. These are NOT
end-to-end FloatMP results and were not measured
on the user's macOS benchmark host.

**Validation and review:** No prior test is relaxed.
Require Unix, Windows and Coverage CI, including
all four rounding modes and cache-upgrade order,
before claiming correctness on supported platforms.
Require a new 1000x11 benchmark on the same
unloaded host; compare all 108 ratios and
FloatMP absolute medians, especially cos/sin at
128,256,1024 and prior-fast tangent. If the
global maximum does not improve or 1024-bit
sin/cos regress, re-evaluate or revert this
isolated change. Do not mistake the standalone
microbenchmark for an official improvement.

## Benchmark 20:25 and signed division without GMP numerator copying (17 October 2026)

**New 1000x11 warmed-up baseline:** user-supplied
`Markdown incollato(20261017-202537).md` is the first full measurement
after the cached fixed-point centered sine/cosine optimization
`04e1b6f3`, compared against
`Markdown incollato(20261017-201956).md` before that commit.
All 108 operation/precision pairs are included. The results are:

| Statistic | Before | After |
| --- | ---: | ---: |
| Total-time ratio | 1.294x | **1.248x** |
| Worst-case | 3.613x (cos@128) | **3.364x (div_up@128)** |
| Cases >=2x | 31/108 | **32/108** |

**Measured sin/cos FloatMP times (ns):**

| Bits | sin before -> after | cos before -> after |
| --- | --- | --- |
| 53 | 1321.167 -> 1384.834 | 1408.458 -> 1454.750 |
| 128 | 1852.541 -> 1275.292 | 1928.292 -> 1269.500 |
| 256 | 2098.375 -> 1350.292 | 2092.459 -> 1345.791 |
| 1024 | 3434.209 -> 1499.209 | 3349.917 -> 1500.417 |

The 128/256/1024-bit sine and cosine gains range from approximately 31% to 56% in absolute FloatMP
time, consistent with the fixed-point centered interval path. The 53-bit initial work precision is
below its dispatch threshold, so the 3-5% slower reported times at that precision cannot be directly
attributed to the new path. Tangent remains below 2x at all four precisions. The remaining slowdowns
>=2x number 32 (53:8, 128:13, 256:9, 1024:2). New top outliers are `div_up` 128 bits
146.333/43.500=3.364x, `acos_nearest` 53 bits 4150.417/1263.292=3.285x, `atan_nearest` 53 bits
1783.625/548.917=3.249x, `exp_nearest` 128 bits 2812.208/881.459=3.190x and `div_down` 128 bits
133.958/43.042=3.112x. At inspection of `04e1b6f3`, Unix and Coverage workflow runs `39066603650`
and `39066603557` had passed; Windows run `39066603660` was still running. Check Windows before
claiming three-platform success.

**Next cross-cutting optimization:** `FloatMP::div` has separate
sign metadata in both operands and strictly nonnegative stored
significands. Nonetheless it previously allocated a fresh
`mpz_t`, copied `a._significand`, and negated this copy
if the result was negative. It then passed the temporary to
`from_ratio`, which may allocate another absolute magnitude.
Eliminate the copy by letting the existing private
`from_ratio` helper accept a defaulted `invert_sign`
boolean (default false for EVERY unchanged call site).
Compute the result sign from numerator and denominator signs,
then XOR with `invert_sign`. Pass the original immutable
positive significands directly from `div` with
`invert_sign = a._negative != b._negative`. The entire
quotient, remainder, exact nearest-even and directed rounding,
exponent normalization, exceptional operand handling and
signed zero cases are left unchanged. This is internal
API plumbing, not a new division algorithm or an external
signature change. The bit-exact behavior follows from
moving the sign operation from integer magnitude to
metadata before the same existing rounding operation.

Expand the signed-divisor matrix from {3,7,16} to {-16,-7,-3,3,7,16}, preserving every existing
test. The generated C++ CI and a new unloaded same-machine 1000x11 benchmark are needed before
accepting the change as correct and faster. Predict fewer GMP allocations and copies, especially for
signed division, but DO NOT claim a measured division speedup yet. The user objective remains every
worst-case <2x and geometric mean near 1x.

## Benchmark 20:28: division mixed results and Windows Build blocker (17 October 2026)

**Benchmark identity:** `Markdown incollato(20261017-202844).md`
is the latest user-provided warmed-up, same-host 1000-iteration,
11-sample report, following `89d93735`. Compare it only to the
20:25:37 1000x11 report measured before that commit. Each contains
27 operations at 53,128,256,1024 bits (108 operation/precision
pairs).

| Metric | 20:25 prior | 20:28 current |
| --- | ---: | ---: |
| Total-time ratio | 1.248318x | **1.281647x** |
| Worst slowdown | 3.364x (`div_up`, 128) | **3.446x (`acos`, 53)** |
| Cases >=2x | 32/108 | **34/108** |
| Cases >=3x | 9/108 | **6/108** |
| Cases >=4x | 0/108 | **0/108** |

**Direct division observations:** The sign-metadata refactor in
`89d93735` removed a GMP numerator copy. Its FloatMP
absolute timings improved in 10/12 division/precision pairs.
In nanoseconds (before -> after):
- 53 bits: nearest 122.208 -> 114.000 (-6.7%);
  downward 95.625 -> 79.625 (-16.7%);
  upward 97.500 -> 81.959 (-15.9%).
- 128 bits: nearest 181.541 -> 168.709 (-7.1%);
  downward 133.958 -> 137.625 (+2.7%);
  upward 146.333 -> 140.417 (-4.0%).
- 256 bits: nearest 213.041 -> 206.459 (-3.1%);
  downward 162.458 -> 167.208 (+2.9%);
  upward 177.209 -> 170.334 (-3.9%).
- 1024 bits: nearest 313.625 -> 292.250 (-6.8%);
  downward 275.042 -> 266.708 (-3.0%);
  upward 276.750 -> 268.541 (-3.0%).

The 128-bit ratios for nearest/downward/upward improve to
2.754x/2.799x/2.888x, but all remain above the 2x objective.
The modest regression in overall aggregates involves timing
variation across operations not changed by this commit, so
it does not establish a causal global slowdown. Retain the
sign-plumbing optimization pending a repeated controlled run.
High-priority 20:28 ratios also include
`atan_nearest`@53 3.426x, `exp_nearest`@128 3.297x,
`pow7_nearest`@53 3.279x, `log_nearest`@53 3.252x,
and `cos_nearest`@53 3.236x.

**CI blocker:** Both `04e1b6f3` and `89d93735`
pass Unix and Coverage but FAIL Windows 2025 Release at
GitHub Actions **Build** step 13:
`04e1b6f3` Windows run 39066603660, job 117495485037;
`89d93735` Windows run 39066824427, job 117496125176.
The last confirmed fully green numerical commit was
`4ae35e8c`. These observations locate the first failure
to the fixed-point centered sin/cos change or its tests in
`04e1b6f3`, not the later division sign refactor.
The available connector does not expose the MSVC diagnostic.
Do NOT assert the exact root cause, suppress warnings,
or weaken the tests without that diagnostic.

**Potential next algorithmic direction (NOT merged):**
The current `asin_interval` evaluates
`sqrt(1-x*x)`, a rational interval division and
`atan`, and `acos` subtracts the result from
`pi/2`. For inputs very near +/-1/2, exact center
identities can bypass this chain:
`asin(1/2)=pi/6`, `acos(1/2)=pi/3`,
`acos(-1/2)=2*pi/3`, and the slope magnitude is
`D=2/sqrt(3)`. For `y=|x|=1/2+delta`
with `|delta|<=2^-ceil(work/2)` and work>=39,
the entire segment lies inside [1/4,3/4], where
`|asin''(y)|=y/(1-y*y)^(3/2)<=24/7<4`.
Thus `|R|<=2*delta*delta`, giving certified
`asin(y) in pi/6+D*delta +/-2*delta*delta`,
`acos(y) in pi/3-D*delta +/-2*delta*delta`,
and `acos(-y) in 2*pi/3+D*delta +/-2*delta*delta`.
For negative asin use oddness. Cached outward dyadic
intervals at work+24, sourced from existing certified pi
and sqrt3 routines at work+40, could make per-input
cost low. The general evaluator would remain the
fallback for all other values. A 500-digit independent
mpmath probe checked 1500 signed evaluations with only
numerical-evaluation tolerance; the analytic derivative
bound, not that sample, supplies the proof. A candidate
implementation and differential-test changes were prepared
but deliberately **NOT committed** because the parent
Windows Build remains broken. This avoids stacking an
independent feature over an unvalidated platform baseline.

**Next acceptance gate:** Obtain the Windows Build diagnostic
for run 39066824427 (and if necessary 39066603660),
classify the actual MSVC error, and restore a passing
Unix/Windows/Coverage matrix first. Only then introduce
the centered asin/acos experiment, with precision/boundary/
sign/directed-rounding differential tests and a controlled
new 1000x11 benchmark. The numerical target is unchanged:
worst MP/MP strictly <2x over all 108 pairs with
geometric mean approaching 1x; never trade away exact
rounding or historical test coverage to meet that target.

## Certified half-centered inverse trigonometric fast path (17 October 2026)

**Verified green starting point.** Commit `86901ead` passed Unix (run 39067423601), Windows (run
39067423650), and Coverage (run 39067423654). The MSVC C4459 issue from the local `upward` lambda
parameter is resolved without relaxing /WX. The latest user-measured warmed-up, unloaded same-host
1000x11 benchmark is `Markdown incollato(20261017-202844).md` (after `89d93735`, before this
change): geomean **1.237x**, weighted **1.282x**, worst **3.446x (acos_nearest@53)**, and **34/108
>=2x**. At 1024 bits they take about 40.7/42.1 us, despite the fast centered atan kernel. The
existing general `asin_interval` computes a certified `sqrt(1-x*x)`, divides two rational intervals,
and evaluates atan of one quotient endpoint; `acos` also subtracts from certified `pi/2`. These
operations remain appropriate outside a small well-defined neighborhood.

**New mathematical reduction, applicable to any real input
in the neighborhood (not benchmark-index matching).** For
`y=|x|=1/2+d`, and
`|d|<=2^-ceil(work/2)`, work>=4,
the entire segment from 1/2 to y lies in [1/4,3/4].
On this segment
`|asin''(t)|=t/(1-t*t)^(3/2) <24/7<4`:
`t<=3/4`, `1-t*t>=7/16`, and
`sqrt(1-t*t)>1/2`. Thus Taylor's theorem gives the
**rigorous outward remainder** `|R|<=2*d*d`.
The exact center identities and derivative are
`asin(1/2)=pi/6`, `acos(1/2)=pi/3`,
`acos(-1/2)=2*pi/3` and
`D=asin'(1/2)=2/sqrt(3)`. Accordingly,
`asin(y) in pi/6 + D*d +/-2*d*d`,
`asin(-y)=-asin(y)`,
`acos(y) in pi/3 - D*d +/-2*d*d`, and
`acos(-y) in 2*pi/3 + D*d +/-2*d*d`.
All interval operations preserve exact outward bounds.
Outside the precision-dependent neighborhood, the old
general inverse-trigonometric logic remains unchanged.

**Implementation:** Compute certified `pi` at work+40 and `sqrt(3)` at work+40 once per
thread/cache-precision upgrade. Form exact intervals for `pi/6`, `pi/3`, `2*pi/3` and `2/sqrt(3)`
(positive denominator). Quantize these four endpoint pairs **outward** to dyadics at work+24 using
the existing `outward_dyadic_interval` helper, not ordinary rounded floats. A cached interval
computed at higher precision remains valid for lower work. Per call, multiply the certified slope
interval by the exact signed offset, add/subtract the certified center, then widen both endpoints by
exactly `2*d*d`. Only accept a final FloatMP result when *both* outward endpoints round to the same
result in the selected mode; otherwise refine work as before. The implementation uses native
arithmetic and exact certification. The general arcsine/arccosine paths, NaN/domain/pole handling,
signed zero and existing external APIs are left unchanged.

For each precision check both signs, exact +/-1/2 and several ULP-scale offsets, plus
out-of-neighborhood points 1/4,3/4,1/3,2/3. Check both asin and acos, nearest, downward, upward and
toward-zero using the *same rounded FloatMP input* as the oracle. All 3 CI workflows must succeed,
including MSVC /WX on Windows. A new warmed-up, unloaded same-host 1000x11 benchmark is needed
before reporting *any* new speedup. The global target remains worst strict <2x for all 108 cases and
geomean approaching 1x.

## Benchmark 20:43 and next general certified-center candidates (17 October 2026)

**User-supplied benchmark:** `Markdown incollato(20261017-204344).md` is the
1000-iteration/11-sample warm benchmark on the same host, following `ecc13dcc`. The matching
pre-`ecc13dcc` baseline is `Markdown incollato(20261017-202844).md`.

| Statistic | 20:28 baseline | 20:43 with centered asin/acos |
| --- | ---: | ---: |
| Worst ratio | 3.446x (acos@53) | **3.335x (exp@128)** |
| Cases >=2x | 34/108 | **25/108** |
| Cases >=3x | 6/108 | **6/108** |
| Geomean at 1024 bits | 0.992x | **0.809x** |

**Measured local inverse-trig gains** in absolute FloatMP runtime:

| Bits | asin before -> after (ns) | acos before -> after (ns) |
| --- | --- | --- |
| 53 | 3727.209 -> 1658.833 | 4431.208 -> 1667.458 |
| 128 | 5080.542 -> 2081.750 | 5844.000 -> 1984.834 |
| 256 | 7800.833 -> 2071.458 | 8662.667 -> 2071.833 |
| 1024 | 40680.791 -> 3453.292 | 42136.875 -> 3451.417 |

The single largest relative improvements (approx. 12x) were
at 1024 bits. Crucially, this benchmark pools 32 values
near 1/2; it demonstrates strong speed on that input
distribution, **not** an all-domain speedup. All certified
local paths must maintain mathematically proven bounds,
exact rounding, and the previous general fallback.

**Outstanding MP/MP slowdowns >=3x (2026-10-17 20:43):**
`exp_nearest`@128 3.335x;
`pow7_nearest`@53 3.332x;
`cos_nearest`@53 3.229x;
`atan_nearest`@53 3.151x;
`log_nearest`@53 3.050x;
`div_up`@128 3.011x.
These set sensible engineering priorities beyond global
geomean, since the hard objective remains every ratio <2x.

**Next certified-center candidate 1: exp near +/-1/2.**
For `x=c+delta`, `c=+/-1/2`,
`|delta|<=2^-ceil(work/2)`, `work>=4`,
the entire segment lies inside [-3/4,3/4].
`exp(x) = E_c*(1+delta)+R`,
`E_c=exp(c)`. Since `exp''(t)=exp(t)<=exp(3/4)<3`,
Taylor gives the conservative rigorously outward remainder
`|R|<=2*delta^2`. Compute the certified center
`E_+=exp_interval(1/2,work+40)` using the unchanged
general algorithm, and `E_-=1/E_+` using monotone
endpoint reversal. Cache outward dyadic enclosures
at `work+24` per thread and precision upgrade.
For each call, `1+delta>=3/4>0` permits just two
interval-endpoint products plus the remainder. Keep the
current range-reduced Taylor/squaring path for all other
inputs. This targets the current worst at 128 bits and
exp outliers at 256 and 1024 bits without weakening
the rounded-endpoint agreement rule.

**Candidate 2: log near +1/2.** The existing `log2_interval`
already caches an outward interval for ln2.
For `x=1/2+delta` in [1/4,3/4],
`log(x)=-ln2+2*delta+R`. As
`|log''(t)|=1/t^2<=16`, the certified remainder is
`|R|<=8*delta^2`. Reuse the cached certified ln2
(or an outward dyadic endpoint cache) and return directly
without reconstructing `z=(x-1)/(x+1)` or evaluating
the general log series. Keep all the old cases outside
the local neighborhood and preserve the existing
NaN/negative/zero/one/infinity behavior. This directly
targets `log_nearest`@53 (3.05x).

**Candidate 3: atan near +/-1/2.** Reuse the already
certified cached `atan(1/2)` interval. The derivative
`atan'(1/2)=4/5` is EXACT rational, with no second
nontrivial constant to compute.
`atan(1/2+delta)=atan(1/2)+(4/5)*delta+R`.
On [1/4,3/4],
`|atan''(t)|=2t/(1+t*t)^2<=3/2`,
so `|R|<=delta^2` is a certified bound.
Apply oddness on negative arguments and retain the
existing Möbius argument reduction elsewhere.
This could remove fraction reduction and a tiny
Taylor kernel from `atan_nearest`@53 (3.15x).

**Other avenues:**
- The new integer/dyadic centered sin/cos path is only
  enabled at work>=128. A controlled small-precision
  crossover experiment may assess activating it at
  the initial 53-bit work=85, where cos@53 is 3.23x.
  The old *fraction-based* small-precision centered
  path regressed, so activation must not be assumed
  faster without measured isolated comparisons.
- `pow(mode,x,Nat)` still converts the finite dyadic
  operand to a generic Rational, exponentiates both its
  numerator and denominator, then divides and rounds.
  Instead directly compute `mpz_pow_ui` on the exact
  nonnegative significand, multiply the binary exponent
  by the integer degree with checked overflow, retain
  the odd-power sign bit, and call the existing
  `round_scaled_integer` ONCE. This removes unnecessary
  large denominator/exact-rational work without
  intermediate rounding. Carefully test exponent range,
  signed zero/infinity/NaN, degree 0/1 and sign, every
  rounding mode, and values near round-to-even ties.
  This is a complementary **architectural** optimization,
  not a Taylor-center trick. It targets pow7@53=3.332x.
- Division@128, compare@1024 and exp outside center
  require independent profiling and input-distribution
  testing; avoid replacing rigorous one-round behavior
  with successive rounded operations.

**Verification and release gate:** A standalone 4000-bit mpmath check validated the local exp/log
Taylor remainder inequalities on 105 cases at work=39,85,160,288,1056, both exp center signs, and
positive log offsets. The *proof* is the global second-derivative bound, not the numerical probe. An
implementation of exp/log centered paths with a shared exact GMP offset predicate, outward dyadic
caches, and matching independent exact-oracle tests for signs, local inclusion thresholds, 7/53/128/
256/1024 bits and four modes has been prepared as UNMERGED candidate source/test blobs. Do not claim
any benchmark benefit or CI success for this candidate.

**Blocking issue:** `ecc13dcc` passes GitHub Unix
(run 39067889123) and Coverage (run 39067889148),
but its Windows 2025 [Release] run 39067889104
(job 117499230326) FAILED at **Build step 13**.
The GitHub connector cannot retrieve the detailed MSVC
compiler log, so no exact Windows root cause is established.
Do not stack the independent exp/log candidate on top of
an unresolved Windows build failure or suppress /WX.
Obtain the Windows compiler diagnostic, fix the actual
cause, verify all three workflows, then introduce
the candidates in separately measurable commits.
Separately, Codecov patch check on ecc13dcc reported
79.60% diff coverage versus a 99.20% threshold; this
is not the same as the successful Coverage workflow,
and tests must be extended semantically rather than
adjusted just to make a metric pass.

## Certified centered exponential near +/-1/2 (17 October 2026)

**Validated starting commit:** `f75a4548`, which passed GitHub Unix run `39068524458`, Windows run
`39068524529`, and Coverage run `39068524358`. The MSVC C4267 test-only narrowing issue is resolved
without weakening `/WX`. The most recent measured benchmark is `Markdown
incollato(20261017-204344).md`, 1000 iterations, 11 samples on the same unloaded host: MP/MP
geometric mean **1.090x**, time-weighted **0.591x**, worst **3.335x** (`exp_nearest` at 128 bits),
and **25/108** operation/precision ratios >=2x. This is the **pre-optimization** benchmark, not an
outcome.

**Certification proof:** For `x=c+delta` with
`c` exactly +1/2 or -1/2, take the local route only when
`work>=4` and `|delta|<=2^-ceil(work/2)`.
Then `|delta|<=1/4`, so the entire segment from c
to x lies in [-3/4,3/4]. Here
`exp''(t)=exp(t)<=exp(3/4)<e<3`.
Taylor's theorem therefore gives
`exp(c+delta)=E_c*(1+delta)+R` with
`|R|<=2*delta*delta`; this uses the exact center
derivative `exp'(c)=E_c`.
Because `1+delta>=3/4>0`, multiplying a certified
interval of E_c by 1+delta preserves endpoint order.
Then subtract/add `2*delta^2` from/to the result.
The condition is checked with exact GMP integer
comparison, with overflow-safe `mp_bitcnt_t` handling.
Inputs outside this mathematically defined window
retain the exact prior `exp_interval` algorithm;
it does not key on benchmark array position.

**Certified caching:** One thread-local cache per work
precision maximum holds BOTH `E_+=exp(1/2)` and
`E_-=exp(-1/2)` intervals. At a cache miss/precision
increase, evaluate existing certified
`exp_interval(1/2,work+40)`; the negative center is
the exact outward reciprocal interval
`[1/E_+.upper,1/E_+.lower]`.
Convert both intervals to dyadic endpoints at
`work+24` using exact outward GMP floor/ceiling,
including negative-value handling in the helper.
Cache enclosures, **never caller-rounded constants**:
all four rounding modes share a thread-safe local
cache. If work decreases, use the tighter existing
bounds. The enclosing `certified` refinement loop
still requires both endpoints to round to the same
target result, otherwise it increases precision.
No approximation or different rounding criterion
is introduced.

Exercise +/- one ULP, +/- four ULPs, the exact `2^-ceil(work/2)` window boundary and +/- twice the
boundary, and fallback values 1/4, 3/4, 1/3, 2/3, 1, 2. Preserve tests for all four rounding modes
and all earlier scenarios. No previous test assertions are removed.

**Measurement and acceptance:** This commit isolates
exponential optimization only: `log`, `atan`,
`pow` and trigonometric kernels are unchanged.
Do not claim any speedup until Unix/Windows/Coverage
CI pass and a same-machine, CPU-idle, warmed-up
1000/11 benchmark reports all 108 cases.
Track both MP and MP absolute medians, overall
geomean, time-weighted ratio, worst pair and >=2x.
If newly expensive cache startup dominates
short-lived workloads, investigate that separately
without tuning solely to the 32-value benchmark pool.
The separately proven local log and atan reductions
and integer-power refactor remain future *independent*
experiments, not part of this commit.

## Benchmark 20:58 and exact integer-significand pow optimization (17 October 2026)

**Latest controlled baseline:** `Markdown incollato(20261017-205819).md`
was measured on the same host with the established 1000 iterations,
11 median samples, 27 operations and four precisions (53,128,256,
1024 bits), immediately after commit `1d5adf8c`.
Compare with the preceding valid benchmark
`Markdown incollato(20261017-204344).md` after `ecc13dcc`.
The 19:53 benchmark with simultaneous coverage remains excluded.

| Aggregate | 20:43 before exp | 20:58 after exp |
| --- | ---: | ---: |
| Total-time ratio | 0.591x | **0.492x** |
| Worst slowdown | 3.335x (exp@128) | **3.302x (pow7@53)** |
| Geomean, 1024 bits | 0.809x | **0.765x** |

**Measured FloatMP exponential gains:** 53 bits: 1979.417->1101.333 ns (-44.4%), 128 bits:
2872.625->1387.375 ns (-51.7%), 256 bits: 3678.167->1478.625 ns (-59.8%), 1024 bits:
12275.709->2591.083 ns (-78.9%). The centered exponential therefore achieved the predicted strong
improvement *on this near-1/2 workload*. The worst-case now occurs in integer power: pow7@53
262.916/79.625=3.302x; the next high ratios include div_up@128 132.875/47.375=2.805x,
div_nearest@128 170.459/63.291=2.693x and sqrt@53 144.916/49.125=2.950x. The user hard objective all
108 ratios <2x is NOT met. Keep measuring all operations, not only the improved exp.

**Starting CI:** GitHub Unix run `39068877587`, Windows run
`39068876991`, and Coverage run `39068877551` all
completed successfully on `1d5adf8c`. The 20:58 report is
the last measured baseline before the present power change.

**New architectural power path:** A FloatMP finite nonzero value
is represented exactly as
`(-1)^negative * significand * 2^exponent` with nonnegative
GMP integer significand. Thus an integer power n>=0 has exact
magnitude `significand^n * 2^(exponent*n)` and sign
`negative && (n odd)`. There is no need to build a generic
GMP `mpq_t`, canonicalize a huge dyadic denominator, compute
numerator and denominator powers separately, and pass their
quotient to `from_ratio`. Instead, take a single
`mpz_pow_ui` of the stored significand; use exponentiation
by doubling with `checked_add` to calculate exponent*n
without signed overflow; then call the existing
`round_scaled_integer` once. This has the same exact
mathematical input to the single rounding step as the old
rational division. For n=1 return the existing FloatMP
value unchanged. Keep the entire original rational path
as a fallback only if the intermediate exponent product
does not fit Exponent: its normalization can exceptionally
cancel an enormous negative intermediate exponent,
so changing that case to an overflow exception would be
a semantic regression. Preserve the previous ordering
of n=0, NaN, infinity and signed-zero checks.

Add separate explicit signed-zero, signed-infinity, NaN and exponent-zero assertions. Do not modify
any previous test. A preexisting round-to-even test covers integer powers indirectly; new cases
increase semantic coverage for exact vs inexact results and directed rounding on both signs.

**Next validation:** The change is algorithmic and has not yet been benchmarked or passed CI. The
power optimization is general to any finite input, not a shortcut keyed to the benchmark's 32
near-half arguments. If a latency improvement comes with changed rounding behavior, treat that as a
bug rather than removing or tailoring the failing test. Other planned log/atan-centered
optimizations remain independent.

## Benchmark 21:01 and certified half-centered atan (17 October 2026)

**New measured 1000x11 baseline:** User-supplied `Markdown incollato(20261017-210150).md` is the
unloaded warmed-up same-host report after commit `aa2b61c8`, versus `Markdown
incollato(20261017-205819).md` before it.

| Statistic | 20:58 pre-pow | 21:01 post-pow |
| --- | ---: | ---: |
| Time-weighted total ratio | 0.492x | **0.488x** |
| Worst slowdown | 3.302x (pow7@53) | **3.257x (atan@53)** |
| 53-bit geometric mean | 1.046x | **0.972x** |
| Cases >=2x | count not recorded here | **27/108** |

**Direct measured power latency (FloatMP ns):**

| --- | ---: | ---: | ---: | ---: |
| 53 | 262.916 | 60.250 | -77.1% | 0.735x |
| 128 | 392.042 | 97.292 | -75.2% | 0.421x |
| 256 | 476.750 | 152.917 | -67.9% | 0.341x |
| 1024 | 1912.417 | 1408.000 | -26.4% | 0.385x |

This verifies substantial speedups on the tested
`pow7` workload, without changing the single-round
contract. Do not generalize the timings to all exponents.
The measured worst cases are now `atan_nearest`@53
1772.750/544.333=3.257x, `log_nearest`@53
2088.208/643.833=3.243x, `cos_nearest`@53
1470.292/454.417=3.236x, `div_up`@128
146.291/46.041=3.177x, and `sqrt_nearest`@53
146.459/49.500=2.959x. The 27 ratios >=2x
split 4/12/8/3 across 53/128/256/1024 bits.
The global acceptance goal worst strictly <2x
is NOT yet met. Unix and Coverage workflows for
`aa2b61c8` passed; Windows was still in progress
when this follow-up was prepared.

**Certified local atan improvement (independent change).**
For `y=|x|=1/2+delta` with
`|delta|<=2^-ceil(work/2)` and `work>=4`,
the entire Taylor segment lies in [1/4,3/4],
where `atan'(1/2)=4/5` exactly and
`|atan''(t)|=2t/(1+t*t)^2<=3/2`.
Taylor's theorem gives the rigorous
`atan(y) in atan(1/2)+(4/5)*delta+[-delta^2,+delta^2]`.
For negative inputs, use oddness and reverse bounds.
This works for *any* input in a mathematical neighborhood,
not just the benchmark's sequence, and the old
argument reduction/Taylor and infinity paths remain
the fallbacks elsewhere.

**Interval cache and rounding:** Reuse the existing
`atan_half_interval` certified core at `work+40`,
then quantize its endpoints OUTWARD to a dyadic scale
`work+24`. Cache those enclosures thread-locally,
upgrading work as needed. The per-call linear term
`(4/5)*delta` and `delta^2` remainder are computed
as exact GMP rationals. The `certified` loop still
accepts a result only if BOTH bounds round to the
same value in the selected rounding mode; otherwise
it increases work. This is an independent first
implementation with a likely strong speedup on
near-half inputs but no measured benefit yet.
Check if exact rational operations dominate at
53 bits before attempting an integer-only variant.

Cover both signs, exact 1/2, +/-1 or 4 input ulps, exact initial-work threshold and +/-2x threshold
(the old general fallback), and wider inputs 1/4,3/4,5/7,1/3, 2/3,1,2. Compare the identical rounded
FloatMP input and all four modes, preserving every old test. No failure scenarios are removed or
altered to make CI pass.

**Acceptance:** Require Unix/Windows/Coverage success
on the new commit plus an unloaded warmed-up
1000-iteration/11-sample benchmark on the same
machine. Report all 108 ratios, FloatMP absolute
timings, geomean, weighted ratio and worst ratio;
revert/adjust if the small-precision rational
kernel increases latency. Future isolated
opportunities include cached certified log around
1/2, smaller-work fixed-point sin/cos, and
128-bit division/compare/add paths. A green
Coverage workflow is NOT the same as the
Codecov patch coverage check, which should be
reviewed separately.

## Independent FloatMP / FloatDP binary64 benchmark (17 October 2026)

Add a separate benchmark executable `benchmark_compare_double_precision_backends` comparing FloatDP
(the existing hardware-double backend) against FloatMP at exactly 53 significand bits. Both
executables use the SAME templated 27-operation pool: construct_rational, copy, compare; nearest and
directed add, multiply and divide; nearest subtract, FMA, sqrt, exp, log, sin, cos, tan, atan, asin,
acos, pi, pow7 and both conversions. The deterministic 32-input exact-Rational pool, same
preconstructed input strategy, median-per-operation code and one unmeasured warm-up sample are now
in `benchmarks/benchmark_backend_workload.hpp`. Changes to these workloads therefore affect both
comparators together rather than subtly diverging.

Both executables now DEFAULT to `--iterations 1000 --samples 11` (previous comparison defaults were
300/7); explicit flags and the legacy positional counts continue to work.

Build:
```sh
cmake --build build --target benchmark_compare_double_precision_backends benchmark_compare_multiple_precision_backends
./build/benchmarks/benchmark_compare_double_precision_backends --summary-only --details
./build/benchmarks/benchmark_compare_multiple_precision_backends --summary-only
```
Use the real local build directory as configured. Run Release
on an unloaded machine; timing results are not generated by
adding source code, and no speculative slowdown ratios are
claimed. Compare identical binary64 arithmetic semantics with
care: FloatDP is backed by hardware double and library
transcendentals, and the purpose here is speed on the same
battery, NOT to infer correctly rounded transcendental
equivalence from performance alone. Preserve existing tests
and require Windows/Unix/Coverage CI. The preexisting FloatMP
design/performance journal remains the source of truth.

## Benchmark 21:11 and certified half-centered log optimization (17 October 2026)

The previous comparable 21:01 report is `Markdown incollato(20261017-210150).md`.

| Metric | 21:01 before centered atan | 21:11 after centered atan |
| --- | ---: | ---: |
| Worst slowdown | 3.257x (atan@53) | **3.181x (log@53)** |
| Pairs >=2x | 27/108 | **20/108** |

The 20 pairs >=2x split across precisions as 4 at 53, 10 at 128, 5 at 256 and 1 at 1024 bits. The
53-bit `atan_nearest` median decreased 1772.750->1353.792 ns (~23.6% faster) and its slowdown fell
to 2.505x. Other 53-bit outliers are `cos_nearest` 3.073x and `sqrt_nearest` 2.836x. The worst at
128 is `div_up` 3.164x, at 256 `div_nearest` 2.220x, and at 1024 `compare` 2.190x. The time-weighted
0.483x ratio is for the synthetic benchmark operation distribution, not a general application-wide
claim.

**Release status:** Commit `3a4993da` introducing the
centered atan algorithm was green on Unix (run
39069436882), Windows (39069436958), Coverage
(39069436892). Commit `1513659f` adding the separate
FloatMP/FloatDP benchmark was likewise green on all
three workflows (Unix 39069736274, Windows
39069736273, Coverage 39069736336).
At the start of this log work, the next output-only
commit `f6b19da7` was still executing all 3 CI
workflows. No output or correctness claim about it is
made beyond the source changes.

**New certified logarithm reduction:** For positive
`x=1/2+delta`, require `work>=4` and
`|delta|<=2^-ceil(work/2)` using the already proven
exact GMP predicate `exp_inside_half_window`.
Then x and the entire segment from 1/2 to x lie in
[1/4,3/4]. Taylor's theorem with
`log'(1/2)=2` (EXACT) and
`|log''(t)|=1/t^2<=16` proves
`log(x)=-log(2)+2*delta+R`,
`|R|<=8*delta*delta`.
The constant -log(2) comes from the already existing
certified thread-local cache `log2_interval(work+40)`,
which computes an interval using the proven
`log_series(1/3)` kernel. Negate and reverse its
endpoints and round them OUTWARD to dyadics at
`work+24` using `exp_outward_dyadic` (which
performs floor for the lower endpoint and ceiling
for the upper endpoint, including negatives).
Cache the result thread-locally, upgrading whenever
work increases. Computing the per-call linear term
and the exact symmetric Taylor remainder requires
no series, argument scaling, or rational
Mobius reduction. On arguments outside this exact
neighborhood, preserve `log_interval` unchanged.
No other operation (including exp, atan, pow, sin,
cos or the comparison benchmark) changes.

**Rounding and regression:** The main certified loop still compares both outward bounds in the
requested rounding mode and refines work whenever needed. No intermediate result is rounded to a
FloatMP. Keep the existing NaN, sign/domain, signed-zero, infinity and exact-log(1)=0 branches
unchanged. All nearest/down/up/ toward-zero modes are retained and 53-bit cache reuse is checked
after a 1024-bit upgrade. No existing test is removed or weakened.

**Acceptance:** The mathematical remainder proof guarantees enclosure; the differential tests and
new GitHub Unix/Windows/Coverage CI must additionally validate implementation portability and
historical correctness. DO NOT claim any runtime benefit until another same-host idle-CPU warmed-up
1000x11 report compares all 108 pairs with the 21:11 baseline. The global target remains all 108
ratios <2x and a geomean approaching 1x. Re-evaluate the center if its 53-bit cost does not beat the
general log path, especially outside the benchmark pool. ## Benchmark 21:31 and GMP-independent
optimization priorities (17 October 2026)

It follows `20187a89` (certified log around 1/2); the immediately preceding 21:11 benchmark is
recorded in the previous section. The 21:31 times are external measured results, not a benchmark
rerun performed by this document-only change.

| --- | ---: | ---: | --- | ---: |
| 53 | 0.961x | 1.481x | cos_nearest 3.163x | 3/27 |
| 128 | 1.332x | 1.120x | div_nearest 2.902x | 10/27 |
| 256 | 1.035x | 0.579x | div_nearest 2.275x | 6/27 |
| 1024 | 0.759x | 0.250x | compare 2.104x | 1/27 |
| ALL | **1.001x** | **0.451x** | **cos_nearest@53 3.163x** | **20/108** |

The measured sum of per-operation medians (MP vs, ns): 53: 12229.165 vs 8256.917; 128: 14633.414 vs
13068.625; 256: 15394.955 vs 26570.290; 1024: 25717.373 vs 102807.790. The preceding 21:11 global
geomean/total/worst were 1.014x, 0.483x and 3.181x (log@53); this run improves them to 1.001x,
0.451x and 3.163x (cos@53). Ratios >=2x remain 20/108, but their distribution moves from 4/10/5/1 to
3/10/6/1. In particular, log@53 drops from 2109.875 ns at 21:11 to 1102.541 ns (approximately 47.7%
less MP time) and from 3.181x to 1.675x. This is consistent with the new half-centered log dispatch,
not isolated causal proof for all operation changes between benchmark runs.

The global aggregates are additional diagnostics, not substitutes for the per-precision constraints.
This release still fails (1) at all precisions, (2) at 128 and 256 bits, and (3) at 53 and 128 bits.
No performance improvement may sacrifice correctly rounded results in nearest-even, downward, upward
or toward-zero mode.

**Performance budgets and impact of previous work.**
At 53 bits the net excess is 3972.248 ns; only 850.79 ns
would be saved by capping the current >=2x outliers at
exactly 2x, so reaching the total-time goal requires another
3121.46 ns of savings beyond that (slightly more for strict
inequalities). The six sin/cos/tan/atan/asin/acos cases alone
contribute a net +3899.3 ns; exp+log another +568.3 ns,
offset by faster nontranscendental operations. At 128 bits,
the net excess is 1564.789 ns; correcting only the >=2x
ratios to 2x saves about 279.91 ns, still leaving 1284.88 ns.
The 128-bit excess is distributed across trigonometry
(+570.2 ns), exp/log (+761.4 ns) and basic arithmetic
including sqrt (+578.7 ns), offset by faster conversions
and other operations. Thus improving only the worst-ratio
division will not fix the 128-bit total-time objective.

**Historically high-leverage commits, with attribution limits.**
The comparable new-host cycle started at a 300x7 baseline
of geomean 2.160x, total 2.771x, worst 7.367x and 70/108
pairs >=2x (documented at 18:57). This is evidence of the
direction of progress, NOT a controlled 300x7 to 1000x11
speedup measurement. The direct-result rounding series
(`5bbfd92e`, `c2a0db3d`, `aa2b61c8`) removes intermediate
copies/denominator work; the 19:03 benchmark showed reductions
in add/sub/mul, though that comparison was not perfectly
commit-isolated. The fixed-point elementary kernels and
cached constants (16 October series of commits) chiefly
address the former multi-microsecond transcendental bottleneck.
The certified centered asin/acos change (`ecc13dcc`) has
stronger direct before/after evidence at 20:28 versus 20:43:
asin@1024 40680.791 -> 3453.292 ns and acos@1024
42136.875 -> 3451.417 ns, on this near-half workload.
The direct integer power change (`aa2b61c8`) reduced
pow7@53 262.916 -> 60.250 ns and pow7@128
392.042 -> 97.292 ns in the recorded 20:58/21:01
measurements. The centered atan change (`3a4993da`)
reduced atan@53 1772.750 -> 1353.792 ns in the
21:01/21:11 reports. The subsequent centered log change
(`20187a89`) has the measured reduction above.
These are workload-local observations; do not generalize
center optimizations to arbitrary arguments without
an independent corpus.

**Proposed optimization sequence (NOT implemented here).**

1. **M0 — remove trivial comparison overhead.** In
   `cmp(FloatMP,FloatMP)` the input significands are
   normalized to exactly their declared bit precision.
   After special values, signed zeros and signs have been
   checked, if the precisions agree but the binary exponents
   differ, the exponent order alone determines positive
   magnitude order. This allows an allocation-free return
   before the current `mpz_sizeinbase`/shift machinery.
   Keep the generic differing-precision and equal-exponent
   paths. Test signs, equal/different precision, extreme
   exponent gaps and exact equal magnitudes. Current
   compare ratios are 2.140x@128, 2.245x@256 and
   2.104x@1024, albeit only ~2.7-3.0 ns excess each.
   This is an inexpensive worst-case-ratio improvement,
   not an important total-time fix. It makes less
   reliance on GMP, rather than more.

2. **M1 — remove exact-square threshold construction in sqrt.** For
`mpz_sqrtrem(root,remainder,scaled)`, write `scaled=root^2+remainder` with integer
`0<=remainder<=2*root`. In nearest-even mode, the existing condition `4*scaled > (2*root+1)^2` is
exactly equivalent to `remainder > root` because the remainder and root are integers and equality at
the half-integer threshold is impossible. The current code constructs `threshold`, doubles and
increments the root, squares it, shifts `scaled`, and compares; replace just that branch with the
integer remainder/root comparison, without touching directed rounding or normalization. Verify the
identity and independent exact-oracle behavior at 7/53/128/256/1024 bits, rounding modes, exact
squares, small/large exponents and carry. The four-limb scratch allocation and the integer square
itself still need profiling. Present sqrt ratios: 2.828x@53, 1.948x@128, 2.039x@256 and 1.738x@1024.
This is a simple, generic speed opportunity before considering a replacement integer-root algorithm.

3. **M2 — division on one/two machine limbs.** The
   `FloatMP::from_ratio` non-unit path is still
   generic GMP: four initialized scratch integers,
   normalization shifts, `mpz_tdiv_qr`, remainder
   comparisons and result finalization. Measured division
   at 128 is 176.791/60.917=2.902x nearest,
   126.584/44.083=2.871x downward, and
   128.458/44.625=2.879x upward; all three at
   256 bits also exceed 2x. Design a portable fixed
   one-/two-limb quotient/remainder kernel with exact
   guard, remainder, ties-to-even, signed directed rounding
   and exponent carry. A 53-bit division may need up to a
   128-bit intermediate; 128-bit division may need a
   four-limb numerator. Do not require GCC/Clang
   `__int128` on MSVC: use portable limb algorithms or
   conditional accelerated primitives plus portable tests.
   Keep the large-precision fallback while designing the
   limb API to outlive GMP. Avoid another GMP-only
   micro-optimization as the primary architectural fix.

4. **M3 — shared small-limb storage for add/sub/FMA and
   construction.** At 128 bits, add nearest/down/up are
   2.209x/2.321x/2.475x, sub 2.239x, FMA 2.106x;
   at 256 bits FMA is 2.004x. `add_sub` still creates
   a general `mpz_t` result and performs full alignment,
   while `fma` produces a scratch `product`, copies it
   into a temporary exact FloatMP, then calls `add`.
   Replace per-call heap allocation for <=1/2/4 limbs
   with inline significand and stack scratch capacity.
   Construct a single exact product-plus-addend accumulator
   and round once; DO NOT compute separately rounded
   multiply followed by add. Refactor behind reusable
   unsigned-integer limb helpers (shifts, add/sub,
   mul, divrem, sticky/guard, bit length), not new
   GMP-specific APIs. Preserve mixed precision, cancellation,
   signed zero, huge exponent gaps and FMA semantics.
   An eventual full GMP removal should reuse this work.

5. **M4 — reduce rational/interval overhead in the
   certified transcendental hot paths.** The 32 inputs
   in `benchmark_backend_workload.hpp` are specifically
   near 1/2 (operand a) and 1/3 (operand b), with
   almost all transcendental tests operating on a.
   They naturally exercise the exact half-centered
   caches and do not represent arbitrary-domain costs.
   The 53-bit trig entry work is 85 bits
   (`bits+32`), whereas `sine_cosine_intervals`
   currently enables the dyadic center optimization
   only for `work>=128` and single-output calls.
   Therefore cos@53 (1441.791 vs 455.833 ns, 3.163x)
   and sin@53 (1339.541 vs 674.125 ns, 1.987x)
   still use the general Taylor kernel initially.
   Experiment with a measured crossover at 53 bits,
   but DO NOT reenable the earlier slower fractional
   centered path blindly. At 128 bits the center path
   already exists, yet cos is 2.184x, so dispatch
   threshold alone cannot be the full solution.
   The broader bottleneck is repeated conversion
   `FloatMP -> Rational -> Fraction`, creation of
   rational intervals, and two independent
   `FloatMP::from_rational` conversions in `certified`.
   Introduce a read-only dyadic significand/exponent
   view, outward fixed-point interval endpoints,
   and direct agreement-to-rounded-result from those
   endpoints. Use precomputed certified constants,
   preserve Ziv-style refinement and all four modes,
   and retain the general correctly rounded evaluator.
   The same design should accelerate cos, atan, tan,
   exp/log and near-half inverse trigonometry without
   baking 1/2 into the architecture.

Benchmark operations on the same unloaded Release host; pair repeated A/B runs or alternate backend
order to detect frequency, cache and thermal drift. Instrument heap allocations, temporary integer
sizes, Ziv refinement counts, cached-center hits, time spent in rational conversion and exact
division versus kernel work. Add an independent domain-diverse corpus (signs, large/small exponents,
away from 1/2, hard-to-round cases, both cold and warm certified constants); never redefine the
existing 27-operation corpus just to obtain favorable ratios. A 53-bit FloatDP comparison is a
separate speed reference, not a correct-rounding oracle for every libm function.

The implementation branch at `20187a89` had successful
Unix, Windows and Coverage workflow runs
39070083926, 39070083947 and 39070083939.
A passing Coverage workflow does not itself
certify the separate Codecov patch-coverage status.
This section is a **design/analysis-only** journal
addition: none of M0-M4 is merged, no source
regressions are altered, and no new CI or
benchmark speedups are claimed for proposed changes.

## M0 implemented: normalized equal-precision comparison (17 October 2026)

The implementation of `cmp(FloatMP,FloatMP)` now returns immediately
when both finite nonzero operands have matching precision but distinct
binary exponents. A normalized positive significand always occupies
exactly its declared precision in bits, so exponent order is magnitude
order for equal precision; an already-checked negative sign reverses it.
Special values, signed zeros, opposite-sign operands, equal exponents
and mixed precisions retain their existing paths.

Regression tests in the canonical `test_float_rounding` suite compare
FloatMP ordering with exact Rational ordering across all pairings of
positive/negative same- and differing-exponent values at
7/53/128/256/1024 bits, together with reversed mixed-precision
comparisons and comparisons at extreme representable exponents.
This does not require or introduce any additional GMP API.

**Validation state at authoring:** source/tests reviewed and committed;
a complete CI run and same-host benchmark must be checked before
claiming correctness on Unix/Windows or any measured speedup.
The 21:31 benchmark above remains the last measured baseline.

## M1 implemented: sqrt remainder-based nearest rounding (17 October 2026)

For the exact integer square root `mpz_sqrtrem(root,remainder,scaled)`
with `scaled=root*root+remainder`, the old nearest-rounding
criterion `4*scaled>(2*root+1)^2` simplifies algebraically to
`4*remainder>4*root+1`. Since both values are integers,
this is equivalent to `remainder>root` (the half-integer
tie is impossible). The nearest branch now uses a direct
`mpz_cmp(remainder,root)`: no temporary threshold, threshold
square, or quadrupled `scaled`. The zero-remainder case,
directed rounding, result carry, exponent checks, sign and
special values are unchanged. The scratch allocations shrink
from four to three initialized `mpz_t` objects.

A separate integer model checked the old/new predicates on about 60,000 root/remainder boundary
samples as a sanity check; the algebra above, not the sample count, provides the proof. The shared
precision regression adds FloatMP/independent exact-oracle sqrt tests at 7,53,128,256,1024 bits and
in nearest-even, downward, upward and toward-zero modes. Inputs include exact squares, non-squares,
low-scale fractions, both sides of 1 and 4 and large positive/negative exponent shifts. The
reference evaluates the exact same rounded FloatMP input.

**Validation state at authoring:** code and regression added as an independent M1 commit after the
M0 commit. Unix/Windows/Coverage status must be checked and a new unloaded same-host 1000x11
measurement performed before attributing any speedup. The original 21:31 benchmark is still the
performance baseline. No or GMP dependency has been added; the long-term independent-limb design
remains the intended route for M2/M3.

## M0/M1 benchmark evaluation and independent M1 re-run (17 October 2026)

**Measured reports and identification:** The original `Markdown incollato(20261017-213109).md`
precedes M0. `Markdown incollato(20261017-214146).md` is the first full 1000-iteration, 11-sample
report after M0 commit `d9e9b348`. `Markdown incollato (2).md` is the initial analogous report after
M1 commit `bb38b4b1`. The independent repeat after M1 is `Markdown incollato(20261017-214445).md`.
These are user-supplied, not benchmarks run by this journal change. Do not change the workload to
target particular ratios.

| Bits | Metric | Before M0 | After M0 | First M1 | Repeat M1 |
| --- | --- | ---: | ---: | ---: | ---: |

The MP/MP ratios >=2x per precision are, in this
same run order:
53: 3/3/4/3; 128: 10/9/10/8;
256: 6/4/6/3; 1024: 1/0/0/1;
ALL: 20/16/20/15. The second M1 run therefore has
15 of 108 pairs >=2x, but the stable <2x target is
not achieved. In particular, the 1024-bit worst
moves from just under to just over 2x, showing why
a small-margin pass should not be treated as robust.

**M0 and M1 intended kernels have independently clear latency improvement, unlike aggregate
variation.** FloatMP `compare` before M0 -> first M0, in ns: 53 4.958->2.750; 128 5.083->2.792; 256
5.333->2.750; 1024 5.083->2.959, decreases of 41.8-48.4%. These gains persist after M1: in the
repeated M1 run, compare takes 2.750, 2.792, 2.750, 2.750 ns respectively. The FloatMP
`sqrt_nearest` latency after M0 -> first M1 -> repeated M1, ns: 53 138.959->100.167->97.833, 128
203.083->133.292->127.125, 256 244.292->165.000->161.917, 1024 514.708->362.750->334.250. The M1
repeat ratios for sqrt are 53 1.995x, 128 1.343x, 256 1.438x, 1024 1.210x. Preserve both
observations.

**The suspicious 128-bit `log`/`sin` slowdown is
not reproduced.** Their FloatMP medians (ns):

| Operation @128 | After M0 | First M1 | Repeat M1 |
| --- | ---: | ---: | ---: |
| log_nearest | 1430.042 | 3205.166 | 1439.041 |
| sin_nearest | 1259.709 | 1831.708 | 1236.875 |

The initial M1 run had a 2389.334 ns rise in the sum of all 27 FloatMP @128 medians; log (+1775.124
ns) and sin (+571.999 ns) explained 98.2% of it despite neither kernel being changed by M1. The
repeat puts the FloatMP sum back near the post-M0 baseline: M0 14068.414 ns; first M1 16457.748 ns;
repeat M1 14084.247 ns. Thus the 128-bit aggregate 1.301x to 1.138x recovery has a concrete
explanation in non-reproduced log/sin outliers. It does not identify their root cause; CPU load,
clock and cache effects, or measurement noise remain unverified hypotheses. Never attribute this
difference automatically to M1.

**Additional single-run comparator anomaly @53.** The M1 repeat global worst is `div_nearest`@53 =
108.792 / 32.542 = 3.343x. FloatMP division, by contrast, was 109.875, 109.875, 97.709 and 108.792
ns across the four runs. This mismatch may be measurement noise or benchmark effects, NOT proven
speed regression.

**Verified CI status.** Both implementation commits passed Unix, Windows and Coverage: M0
`d9e9b348`: Unix 39071901197, Windows 39071901178, Coverage 39071901183; M1 `bb38b4b1`: Unix
39071981314, Windows 39071981324, Coverage 39071981337. The separate Codecov patch status has not
been verified here.

**Decision:** Keep M0 and M1. Neither of the anomalous 128-bit log/sin results reappeared, and the
target operation latencies improve. Do not alter or roll back correctly rounded source code to chase
unisolated benchmark variance. M2 (portable, GMP-independent interface for small-limb division and
exact quotient/remainder) is still the next important architectural optimization, especially for 128
and 256 bits. M4 (dyadic fixed-point certification to reduce rational allocations) remains important
for the 53-bit time-total objective.

## M2 phase 1: portable small-limb exact division at <=64 bits (17 October 2026)

**Implementation.** New internal `src/floatmp_small_division.hpp` defines fixed-capacity unsigned
integers in 32-bit little-endian limbs. It provides bit length, compare, shifts, increment and a
Knuth-style normalized quotient/remainder implementation with a 64/32 single-divisor-limb fast path.
It uses only standard C++20 `uint32_t`/`uint64_t` and stack arrays; NO, GMP or mandatory `__int128`
is involved in the integer arithmetic. The only GMP bridge, `import_small_magnitude`, extracts up to
64 bits of magnitudes from existing `mpz_t` storage on both 32- and 64-bit GMP limb configurations.
Results are imported into the final `FloatMP::_significand` once. Every other configuration retains
the original exact GMP division. No FloatMP public API, precision semantics or benchmark workload is
changed.

The `from_ratio` dispatch is deliberately restricted to
`precision <= 64`, numerators and denominators with <=64-bit
magnitudes and supported GMP limb layouts. Exact binary magnitude
normalization is followed by aligned integer division, remainder
comparison (including nearest-even parity ties), sign-aware
directed rounding and a single carry adjustment. The original
checked exponent combination with the dyadic scale remains
in force. If the fast path is inapplicable or scratch capacity
is insufficient, the existing GMP path remains the fallback;
zero/one denominator special handling is unchanged.

**Why not enable 128-bit here?** The pure 32-bit-limb prototype
passed local quotient/remainder and rounding tests up to
128-bit inputs, but isolated Linux x86-64 timing with the
same workload shape indicated ~80 ns versus ~135-165 ns
for an existing-GMP-style 53-bit nearest/directed ratio,
whereas at 128 bits it was ~190-215 ns versus
~178-208 ns for the GMP-style path. These microbenchmarks
include harness-side allocation/rounding and are NOT
a full library performance result or the user's Apple-host
1000x11 benchmark. Activating 128 bits before proving a
faster algorithm would risk regressions in the worst area.
The portable primitive may be reused in a faster wide-limb
implementation (or on future GMP-free storage), but 128-bit
dispatch stays unchanged in this commit.

**Independent arithmetic validation:** Standalone locally compiled C++20/GMP oracle test passed
300000 random full multi-limb divrem cases, 100000 random shifts, and 500000 positive/negative ratio
roundings at 7/24/53/113/128 bits, across all four rounding modes, including varied operand-length
ratios. These exercise the shared pure header and integration-equivalent normalization/rounding
algorithm. Previous tests remain intact.

**Release/performance gate:** This is a M2 *partial* implementation, not completion of 128/256-bit
division specialization. Require Unix/Windows/Coverage success (including compiler warning-as-error
checks) and a same-host unloaded 1000x11 user report before claiming a FloatMP timing benefit. The
future M2 wide-limb kernel should remain GMP-independent and must *earn* its 128-bit dispatch with
isolated measurements, not optimistic extrapolation.

## Correctness audit of the performance comparison (17 October 2026)

**Critical measurement limitation identified in source review.** The current
`benchmarks/benchmark_backend_workload.hpp` constructs 32 exact Rational inputs independently as and
FloatMP at nominal precision 53/128/256/1024 bits. The `report` lambda only calls `median_ns`; each
operation's return value is kept alive but never numerically compared with the other backend.
`benchmark_compare_multiple_precision_backends.cpp` pairs only the **timing** records. Consequently
all previous speed ratios, including the 21:44 M1 repeat, are **timing-only evidence**, NOT
confirmation that every benchmark operation computes the same correctly rounded numerical value. Nor
do they prove that the nominal target precision is achieved on all inputs.

**Distinguish representation from mathematical accuracy.** The FloatMP invariant is a p-bit
normalized integer significand for finite nonzero values, along with a signed power-of-two exponent.
This representation alone does not guarantee p bits of accuracy: a low-accuracy result padded with
trailing zeros might also have a p-bit representation. For transcendental functions, the
certified-enclosure/Ziv-refinement algorithm *is intended* to guarantee correctly rounded p-bit
results IF every computed interval really encloses the mathematical value and the rational endpoint
rounding is correct. These premises require independent validation.

**Mandatory next validation gate, before further optimization.**
Introduce a correctness preflight into
`benchmark_compare_multiple_precision_backends`, reusing
the exact same shared workload's operations and 32 inputs.
Outside ALL timed regions, compare at each requested precision:

- All 32 converted `a` and `b` input values across backends as exact dyadic `Rational` values.
- Float outputs compare through exact `Rational` conversions (no conversion to `double` and no
tolerance); comparison outcomes compare directly; `to_double` compares the exact binary64 bit
patterns, including sign bits; `to_rational` compares exactly.
- Assert the requested precision in both floating backends and the p-bit significand normalization
for each nonzero finite FloatMP output. This is a structural invariant check, *not* a substitute for
numerical agreement.
- Fail explicitly with precision, operation, input index, rounding mode and exact differing values.
No benchmark slowdown aggregates are valid on a failed preflight.
- Run the preflight *before* measurements, preferably in a separate phase for BOTH backends, and
ensure all expensive conversions/checks lie outside `median_ns`. Preserve the 1000x11/27-operation
timing workload, one warm-up sample and the independent FloatDP-vs-FloatMP speed benchmark.
- Keep the complete four-mode differential test suite and extend domain-diverse/hard-rounding tests
independently of the 32-element benchmark pool; a successful benchmark preflight establishes
equality only on that finite pool.

There are 27 * 32 * 4 = 3456 operation/precision/index
comparisons, plus 2 * 32 * 4 = 256 input comparisons,
before any special-value or adversarial expansion.
This numerical preflight is REQUIRED before treating
<1x or <2x performance objectives as meaningful
correct-rounding comparisons.

**Independent CI blocker on M2.** As checked after commit
`4e23c5db`, Unix run 39072784107 (GCC/Clang/macOS
and sanitizer jobs), Windows run 39072784090, and
Coverage run 39072784093 all have conclusion FAILURE,
with the named Build step failing. The GitHub connector
does not expose the detailed build diagnostic through
its allowed job-log endpoints, so the exact compiler
error is NOT known. Do not guess a root cause or claim
M2 functional correctness, portability or speedup.
Resolve the actual compiler diagnostics first, rerun
Unix/Windows/Coverage and separately review Codecov
patch coverage. M0/M1 precede this failed M2 commit
and were green. The validator design above is not yet
implemented: this journal change makes no new source,
test or benchmark performance claims.

## Independent correctly-rounded literal oracles (17 October 2026)

The precision regression now includes **fixed exact expected dyadic literals**, not values computed
by or by FloatMP. Twelve rows cover `sqrt(2)`, `exp(1/2)`, `log(2)` and `pi` at 128, 256 and 1024
bits. Each row contains the exact nearest-even integer significand and binary exponent plus
independently certified integer offsets for downward and upward rounding (toward zero equals
downward for these positive values). The test checks exact Rational equality for all four modes as
well as reported result precision.

The source constants were generated offline using Python's standard library `fractions.Fraction` and
integer arithmetic ONLY: `sqrt(2)` by floor integer square root of `2*2^(2*1300)`; `exp(1/2)` by a
positive Taylor series with an explicit geometric tail bound after decreasing terms; `log(2)` by the
positive atanh series `2*atanh(1/3)` with a bounded remainder; `pi` from the Machin identity
`16*atan(1/5)-4*atan(1/239)`, using rational alternating-series bounds. Each lower and upper
rational endpoint, rounded separately by an independently implemented integer quotient/remainder
nearest-even and directed rounding routine, yielded the SAME target dyadic literal at 128, 256 and
1024 bits. Thus the constants assert the expected mathematically correctly rounded result for the
chosen arguments; they are NOT merely comparisons with, p-bit significand width, or assertions that
an answer lies between directed endpoints.

This is strong but finite coverage, not a proof of universal correct rounding for all transcendental
inputs. The previously existing independent exact-oracle tests remain valuable auxiliary regression
checks, without constituting the source of truth for these fixed oracles. The benchmark still lacks
a numerical preflight and no benchmark performance number is affected by this test-only addition.

## M2 — New-host 1000x11 performance (17 October 2026, 22:14)

**Source and validity.** The user-provided
`Markdown incollato(20261017-221453).md` is the first
1000-iteration, 11-sample report after the M2 small-limb division
change (`4e23c5db`) with the same optimized arithmetic,
with final implementation HEAD `272b6f59`. Its timing measurements
are from the user's benchmark host, not an execution here.
The immediately preceding baseline is the *repeated M1* report
`Markdown incollato(20261017-214445).md`, with HEAD `bb38b4b1`
(no M2 fast path). Same four precisions, 27 workloads per precision,
both backends and original exact-rational input generator.


| Bits | M1 repeat geomean | M2 geomean | M1 repeat total | M2 total | M1 repeat worst | M2 worst | M2 ratios >=2x |
| --- | ---: | ---: | ---: | ---: | --- | --- | ---: |
| 53 | 0.937x | **0.860x** | 1.462x | **1.436x** | 3.343x div_nearest | 3.714x cos | 3 |
| 128 | 1.299x | **1.268x** | 1.138x | **1.117x** | 2.930x div_up | 2.902x div_down | 7 |
| 256 | 1.012x | **0.999x** | 0.588x | **0.579x** | 2.192x div_nearest | 2.185x div_nearest | 4 |
| 1024 | 0.739x | **0.723x** | **0.248x** | 0.251x | 2.024x add_nearest | **1.940x add_nearest** | 0 |
| ALL | 0.977x | **0.942x** | 0.451x | 0.454x | 3.343x div_nearest | 3.714x cos | 14 |

The first post-M2 report satisfies all three constraints at
1024 bits. At 256 bits, the geomean 0.999x has an
approximately 0.1% margin: this is a *borderline*
single-run pass, not yet a stable achievement. At
128 bits neither mean nor total target is achieved;
at 53 bits the total is still substantially too slow.
At 53/128/256 bits individual operations remain >=2x.

**M2 intended-path timings (FloatMP, nanoseconds):**

| 53-bit operation | M1 repeat ns | M2 ns | Change |
| --- | ---: | ---: | ---: |
| construct_rational | 157.625 | 123.667 | -21.5% |
| div_nearest | 108.792 | 78.709 | -27.7% |
| div_down | 74.958 | 74.750 | -0.3% |
| div_up | 82.625 | 74.083 | -10.3% |

The elapsed-time reductions in construction and nearest division are evidence of the M2 small-limb
dispatch helping those measured paths. It does **not** provide a consistent ~30% improvement to all
division modes. There is no new 128/256/1024 fast-path dispatch: the changes to ratios at those
precisions should not be assigned to M2. In particular the 128-bit division ratios after M2 remain
2.794x nearest, 2.902x downward, 2.869x upward, and at 256 bits 2.185x nearest, 2.043x downward,
2.059x upward.

Hence its ratio rises 3.079x -> 3.714x largely due to the reference variation, not a comparably
large MP slowdown. The new 53-bit `sin_nearest` is 2.011x and `atan_nearest` 2.462x. Accordingly the
improved **relative** total ratio 1.462x -> 1.436x does not mean absolute MP total fell. The 128-bit
log/sin outlier of the first M1 report does not recur in the new run (log 1438.625, sin 1280.458
ns). Retain raw absolute measurements and rerun near-threshold cases.

Reducing these *certified transcendental* costs is essential to meeting the <1x **total** objective
at 53 bits. At 128 bits the excess is +1520.209 ns, led by `tan` (+793.166), `cos` (+705.458), `sin`
(+531.083), `exp` (+508.458) and `log` (+222.834), although faster atan, asin and acos partly offset
these. Meanwhile division remains the clear short-latency worst-ratio issue at both 128 and 256
bits.

**Next work, contingent on the correctness gate.**
Keep the original M2 <=64-bit fast path and
portable GMP-free unsigned-limb kernel.
Do not raise the 128-bit fast-path threshold:
the earlier isolated 32-bit-limb prototype was
not faster than GMP there. Design a better
portable wide-limb algorithm with fallback and
measure it before dispatching. In parallel,
the M4 fixed-point interval/certified-rounding
work for 53 and 128 bits is now more important
for *total-time* acceptance than additional
53-bit division micro-optimizations. Preserve
the independent exact expected-literal test
approach for correctly rounded results, extend
hard-to-round/transcendental domains and
add a correctness preflight to the benchmark
outside all timed regions. No kernel or test
source is modified by this journal-only entry.
## M4 phase 1: remove duplicate exact-rational argument materialization (18 October 2026)

**Change.** The shared transcendental input adapter previously performed
`FloatMP -> Rational -> Fraction`: `FloatMP::operator Rational()`
allocates/canonicalizes an `mpq_t`, after which `Fraction(mpq_srcptr)`
allocates another pair of GMP integers and copies the numerator and
denominator. A new `Fraction(FloatMP const&)` instead calls the existing
`FloatMP::to_rational(mpq_ptr)` once into the owned `mpq_t`.
`rational_argument()` uses this constructor, eliminating one rational
instance and its deep copy for **exp, log, sin, cos, tan, atan, asin,
acos**, without changing the exact dyadic value, the interval
algorithms or the certified Ziv-refinement criterion.
This remains an incremental allocation improvement, NOT the complete
GMP-independent interval backend; the new code adds no GMP calls or
persistent dependencies beyond those already used by FloatMP.

**Independent expected-literal extension.** The shared `test_float_rounding` suite also checks
explicit dyadic integer significands for `sin(1/2)` and `cos(1/2)`, at 53, 128, 256, and 1024 bits
in all four rounding modes. Expected values were generated offline, without or FloatMP: exact
`fractions.Fraction` terms of the alternating sine/cosine Taylor series at x=1/2, with the first
omitted signed term as the rigorous interval bound. For each result and rounding mode, **both
rational interval endpoints independently round to the same dyadic literal** using exact
quotient/remainder and nearest-even parity. All values are compared exactly as rationals; tests do
not accept loose tolerances, rounding-direction containment alone, or arbitrary zero padding. The
direct-argument change also remains subject to the unchanged existing independent exact-oracle and
domain-diverse suites.

**Acceptance gate.** The source/expectations have not been timed
on the user's benchmark host yet. Check Unix, Windows, Coverage and
all literal oracles first, then repeat the canonical unchanged
1000x11 benchmark at 53/128/256/1024 bits. Examine absolute
times (particularly 53-bit cos/sin/atan/tan and 128-bit cases)
and report all geomean/total/worst ratios. A CI pass proves only
the exercised cases, not correctness over every transcendental input.
Do not claim a speedup or prematurely dispatch centered algorithms
at lower work precision without an A/B measurement.

## M4 phase 1, first same-host 1000x11 measurement (17 October 2026, 22:20)

**Source and reproducibility.** User-supplied
`Markdown incollato(20261017-222054).md` reports
27 operations, 53/128/256/1024 bits, 1000 iterations and
11 median samples per backend. It follows M4 commit
`72659ca7` (one exact FloatMP-to-Fraction materialization,
without intermediate Rational deep copy), and is compared
to the immediately preceding M2 measurement
`Markdown incollato(20261017-221453).md`
(implementation `272b6f59`). The report is a measured
timing comparison, **not a check of benchmark outputs**.
The independent literal-oracle tests are a separate
functional correctness gate.

| Bits | M2 -> M4 worst | M2 -> M4 count >=2x |
| --- | ---: | ---: |
| 53 | cos 3.714x -> cos 2.966x | 3 -> 2 |
| 128 | div_down 2.902x -> div_nearest 2.907x | 7 -> 9 |
| 256 | div_nearest 2.185x -> div_down 2.262x | 4 -> 4 |
| 1024 | add_nearest 1.940x -> add_up 1.964x | 0 -> 0 |
| ALL | cos 3.714x -> cos 2.966x | 14 -> 15 |

**All eight affected transcendental kernels become faster in
absolute FloatMP time at all four precisions** (32 of 32
operation/precision comparisons in this first report):

| Function | 53 bits change | 128 bits change | 256 bits change | 1024 bits change |
| --- | ---: | ---: | ---: | ---: |
| exp | -6.1% | -6.9% | -6.2% | -4.3% |
| log | -9.1% | -5.7% | -5.7% | -4.8% |
| sin | -5.4% | -5.5% | -8.0% | -6.2% |
| cos | -5.5% | -5.3% | -6.2% | -4.6% |
| tan | -6.7% | -8.1% | -4.7% | -4.6% |
| atan | -5.0% | -9.0% | -4.6% | -3.0% |
| asin | -5.6% | -10.0% | -4.5% | -2.9% |
| acos | -4.0% | -6.4% | -4.3% | -4.1% |

Sum of the *eight affected* FloatMP medians, M2 -> M4:
53: 11244.584 -> 10593.750 ns (-5.79%);
128: 12951.665 -> 12003.666 ns (-7.32%);
256: 13760.958 -> 13027.045 ns (-5.33%);
1024: 21012.999 -> 20148.415 ns (-4.11%).
The remaining 19 MP medians in aggregate are approximately
+1.34%, -2.47%, -1.78%, +0.14% respectively.
This affected/unaffected contrast is consistent with the
removed rational deep copy reducing fixed overhead; it
is *evidence*, not a controlled statistical proof of
causality from a single run.

The sums of all 27 MP medians M2 -> M4 are: 53 12184.251 -> 11546.002 ns (-5.24%); 128 14489.835 ->
13503.831 ns (-6.80%); 256 15557.417 -> 14791.462 ns (-4.92%); 1024 25162.207 -> 24303.540 ns
(-3.41%). Thus worsening 53/128/1024 geometric ratios does NOT mean the transcendental MP kernels
grew slower.

Consequently the large ratio drop 3.714x -> 2.966x is not solely attributable to M4. The current >2x
53-bit cases are cos 2.966x and atan 2.385x. At 128 bits the >2x cases include all three divisions
(2.863-2.907x), add nearest/down/up (2.309-2.392x), sub nearest 2.267x, cos 2.293x and
construct_rational 1.625x is **not** >2x; 9 measured operations total are >=2x. At 256 bits the
ratios >=2x include all three divisions (2.160-2.262x) and add_nearest 2.021x. At 1024 bits all 27
ratios are <2x, though add_up 1.964x is near the boundary.

The direct Rational-copy removal helps but cannot by itself achieve the 53-bit <1x total objective.
The next M4 changes should target the certified interval representation and decision-to-round paths,
measuring the cost of `Fraction` endpoint construction, exact-rational arithmetic, cached
half-center operations, and two independent endpoint `FloatMP::from_rational` calls per refinement.
Keep outward enclosure proofs and independent exact literal expectations: do not replace them with
less accurate fixed-precision approximations. For 128-bit worst ratios, a separate portable
wide-limb M2 division algorithm and arithmetic add/sub optimization are still necessary.

**CI status when recorded:** For `72659ca7`,
Unix run 39074633880 SUCCESS and Coverage
39074633895 SUCCESS; Windows 39074633860 was
still IN PROGRESS on last check. No claim of
all-three-green or separate Codecov patch
coverage is made. Re-run the same-host 1000x11
workload before accepting small geometric/worst
margin changes. This entry changes **only**
the design journal; it does not alter test
workloads or numerical kernels.

## Final post-timing correctness check in the FloatMP benchmark (18 October 2026)

**Motivation and contract.** The timing benchmark previously
did NOT compare calculated numbers. As requested, it now
reruns the precise same workload **after completing all timing
loops** and asserts exact result agreement, *before* printing
aggregate slowdown ratios or accepting `--max-slowdown`.
There is no validation code inside `median_ns`, so the timing
samples themselves have no additional comparisons, allocations
or exact-rational conversions.

**No workload drift:** `benchmarks/benchmark_backend_workload.hpp`
defines one `BackendPool<Float>` constructor (same 32 exact
Rational pairs and same nearest-rounded backend input
construction) and one `for_each_backend_operation` visitor
(same 27 operation names and lambda definitions). Both
the original `run_backend` timing and the new verifier call
these helpers. The unchanged median warmup and 1000x11
default iteration/sample settings remain in effect.
FloatDP/FloatMP shares the same visitor and input pool;
it must continue to compile and benchmark unchanged.

**Exact comparisons:** On each selected 53/128/256/1024-bit precision the verifier compares all 32
pairs of constructed inputs and 27*32 operation results. The default four-precision run therefore
makes **256 paired input value checks and 3456 paired operation-result checks**. Finite float
results, including `construct_rational`, copy, arithmetic, transcendentals and `pi`, are compared
using exact `Rational` values; `to_rational` also compares exactly. `compare` uses the returned
comparison outcome directly. `to_double` compares all 64 bits of IEEE binary64 via
`std::bit_cast<uint64_t>`, not an epsilon tolerance. First mismatch throws with precision,
operation, input index and, where applicable, both exact values or double bit patterns. Successful
execution logs a clear numerical PASS and retains the original report.

**Scope/limitations:** This agreement checks the exact
measured *input pool* and the specific nearest/down/up
operation modes present in the 27-op battery. It is
additional differential evidence, NOT an independent
oracle for mathematical correct rounding. The hard-coded
independently certified expected dyadic literals at
53/128/256/1024 bits, plus boundary/property tests,
remain necessary. Other domains, extreme exponents,
special values and unexercised rounding modes require
separate semantic tests. The verifier currently runs
once at the end of a timing invocation, not within
the timed loop, to avoid changing performance results.
CI/build and the user's benchmark run must validate
the refactor; no timing advantage is claimed from
this instrumentation.

## M4 phase 2: certify and enable centered sin/cos at 53 bits (18 October 2026)

**Motivation:** M4 phase 1 removed unnecessary Rational materialization from all eight
transcendental functions. The 22:20 report still has 53-bit cosine about 2.97x, with an MP absolute
median of ~1363 ns. The existing centered half-angle dyadic algorithm was only enabled when `work >=
128`; the first 53-bit refinement requests `work=85` (`bits + 32`) and therefore *always* fell back
to a full sine/cosine Taylor series, even for dyadic arguments within 2^(-43) of 1/2.

**Change:** Lower the guard for the already-existing standalone
sine/cosine centered optimization from `work >= 128` to
`work >= 64`. No formula, truncation bound, rounding decision,
certified interval or fallback is weakened. The rigorous
`|delta| <= 2^(-ceil(work/2))` test is unchanged, so only arguments
very near +/-1/2 enter the cached outward-dyadic Taylor
linearization. Values outside this window, inputs requiring
argument halving, and tangent (which needs both results and its
separate certified path) still execute their original algorithms.
Cache entries are always outward intervals, never a rounded
approximation. This is a *precision-independent mathematical*
special case, not a shortcut returning a cached low-accuracy
floating number.

**Independent oracle coverage:** A new static set of **32** mathematically certified dyadic literal
entries checks sin/cos on both sides of +/-1/2 at 53/128/256/1024 bits, all four rounding modes,
including sign-dependent directed rounding and exactly representable arguments. These expectations
were produced offline using rational-arithmetic alternating Taylor series with the exact first
omitted term as a rigorous bound. At every precision and mode, rounding both interval endpoints
independently produced the same integer mantissa/exponent. Every test checks exact Rational equality
to that fixed literal and verifies the requested precision. Both the existing half-center literal
suite and the unchanged independent exact-oracle checks suite remain.

**Release gate and caveats:** CI must pass Unix, Windows and
Coverage, and the 1000x11 benchmark's new 3456-result
post-timing equality verification must pass. Then compare
actual absolute sine and cosine latency at 53 bits with
the 22:20 report and assess all four per-precision
geomean/total/worst values. The improvement is expected
but not yet measured. Because the benchmark inputs
concentrate near 1/2, retain separate tests for
non-centered inputs and do not infer general-purpose
trigonometric gains outside the certified window.
The most recent independently attached report in this
conversation is still `Markdown incollato(20261017-222054).md`;
the user's message "Ultimo risultato" did not provide
a new accessible benchmark attachment at commit time.

## Post-comparison benchmark: exact value agreement and measured ratios (17 October 2026, 22:29)

The subsequently accessible user-pasted `Markdown incollato(20261017-222901).md` contains an actual **numerical verification PASS**: 256 paired input values and 3456 paired operation results, including exact dyadic Rational equality, comparison outcomes, and 64-bit double conversion bit patterns. This is the first explicitly logged success of the new checker on the canonical 4-precision, 27-operation, 32-input 1000x11 workload. It confirms agreement **on those inputs**; it does not replace the fixed independently certified mathematical literal oracles or establish correctness on all inputs. Its measurements precede M4 phase 2 commit `a8290e20`, whose focused 53-bit centered trig optimization was committed separately after this report was produced.

| Precision | 22:20 M4 geomean -> 22:29 | 22:20 total -> 22:29 | 22:29 worst |
| --- | --- | --- | --- |
| 53 | 0.941x -> 0.883x | 1.431x -> 1.442x | cos_nearest 3.166x |
| 128 | 1.271x -> 1.260x | 1.068x -> 1.043x | div_up 3.098x |
| 256 | 0.984x -> 0.980x | 0.551x -> 0.558x | div_up 2.245x |
| 1024 | 0.733x -> 0.724x | 0.244x -> 0.244x | add_down 1.966x |
| ALL | 0.964x -> 0.943x | 0.436x -> 0.438x | cos_nearest 3.166x |

At 53 bits FloatMP sine changes 1283.709 -> 1299.417 ns and cosine 1362.916 -> 1407.333 ns between
these two timing-only runs, despite no further mathematical kernel edit in that interval. These
numbers **must not** be interpreted as the performance of the next centered sine/cosine threshold
adjustment, which has no user benchmark yet. At 128 bits overall weighted ratio 1.043x is a further
marginal improvement but still fails <1x. 1024-bit meets all three constraints on the supplied
measurement; 256-bit worst still exceeds 2x.

As separately checked, commit `94c3cce1` (benchmark linking repair) passed Unix and Coverage; Windows workflow 39075150674 is recorded as FAILURE. We do not have the Windows failure diagnostic and must not claim it was green. A later commit `a8290e20` has Unix/Windows/Coverage workflows started but was still pending at time of this journal entry. The Windows error, if still present, requires diagnosis before considering M4 phase 2 portable. Further benchmark comparisons must preserve correct rounding and all exact expected literals.

## M4 phase 2: first measured 53-bit centered sin/cos improvement (17 October 2026, 22:34)

**Measured source:** User-supplied `Markdown incollato(20261017-223420).md`,
1000 iterations, 11 samples, 27 operations at each of 53, 128,
256 and 1024 bits. Compared to `Markdown incollato(20261017-222901).md`
taken before centered-trigonometric dispatch threshold was lowered
from 128 to 64 work bits (implementation commit `a8290e20`).
The latest source journal commit `104f9f02` does not alter arithmetic.
The new report explicitly prints:

```
Numerical verification PASS: 256 paired inputs and 3456 paired
operation results (exact values, comparison outcomes and binary64 bits).
```

Independently certified dyadic expected-literal tests for sin/cos near +1/2 and -1/2, at
53/128/256/1024 bits in all four rounding modes, remain part of the regression suite.

**Targeted 53-bit gain in absolute FloatMP latency:**

| Operation | 22:29 ns (pre-M4 phase 2) | 22:34 ns (post-M4 phase 2) | Change |
| --- | ---: | ---: | ---: |
| sin_nearest | 1299.417 | 1009.458 | -22.31% |
| cos_nearest | 1407.333 | 1010.875 | -28.17% |
| tan_nearest | 1440.541 | 1437.167 | -0.23% |
| atan_nearest | 1331.541 | 1329.750 | -0.13% |

The sum of sine and cosine medians improves by 686.417 ns; the full 53-bit sum of 27 FloatMP medians
improves by 666.544 ns, from 11843.751 to 11177.207 ns (-5.63%). Thus the intended kernels explain
essentially all the absolute MP saving, with the other operations net +19.873 ns. The speedup is
measured on this concentrated near-1/2 workload and should not be extrapolated to arbitrary trig
arguments.

| Bits | M4 phase 1 -> phase 2 total | M4 phase 2 worst | Phase 2 >=2x count |
| --- | ---: | ---: | ---: |
| 53 | 1.442x -> **1.330x** | 2.419x atan_nearest | 2 |
| 128 | 1.043x -> 1.068x | 2.969x div_up | 8 |
| 256 | 0.558x -> **0.547x** | 2.101x div_nearest | 2 |
| 1024 | 0.244x -> 0.245x | 1.940x add_nearest | 0 |
| ALL | 0.438x -> **0.434x** | 2.969x div_up | 12 |

53-bit cosine slowdown is substantially reduced from 3.166x to 2.203x but remains above the strict
2x ceiling; atan is now worst at 2.419x. The most important remaining positive excesses include atan
(+779.958 ns), tangent (+639.042 ns), cosine (+552.084 ns), logarithm (+415.250 ns), acos (+373.583
ns), asin (+307.499 ns) and sine (+313.458 ns). Thus reaching <1x weighted total at 53 bits needs
broader certified-kernel improvements, not another tiny arithmetic primitive optimization.

128-bit total becomes 1.068x in this run,
versus 1.043x immediately before; absolute
FloatMP total rises from 13595.208 to
13860.167 ns (+264.959 ns), chiefly from
asin/acos/tan timing changes, NOT the changed
53-bit centered trig dispatch. No persistent
128-bit regression is established from one run.
256-bit worst remains above 2x, though only
two division modes exceed the threshold.
1024 bits passes all three current performance
goals for this run (worst 1.940x).

**CI:** GitHub Actions for source commit
`a8290e20` (Unix 39075450493,
Windows 39075450467, Coverage 39075450477)
all finished SUCCESS. The immediately
following journal-only commit `104f9f02`
also completed Unix 39075496983, Windows
39075496973 and Coverage 39075496977
SUCCESS. As requested by the user,
the unrelated proposed Windows Ninja
link-pool/CMake workaround was **not applied**.
This entry changes only design documentation,
and no new performance numbers are claimed
without an additional host benchmark.

**Next algorithmic target:** 53-bit
`atan` (largest remaining worst ratio and
large absolute excess); then investigate the
certified `tan` path and fixed-point rounding
from certified endpoints. For 128-bit worst
ratio, retain separate work on portable
division and exact add/sub. Expand
independent hard-to-round/domain-diverse
literals before extending an optimized
shortcut. Keep the exact benchmark
post-timing equality verifier enabled.

## M4 phase 3: fixed-point certified centered atan near +/-1/2 (18 October 2026)

The existing `centered_atan_half_interval` already uses `atan(1/2)` and a certified first-order
Taylor enclosure, but it computes the linear term `4*delta/5`, remainder `delta*delta` and endpoint
additions in full rational arithmetic on every invocation.

**Change.** Keep the same exact neighborhood gate
`|delta| <= 2^-ceil(work/2)`, work >=4, and the same
mathematically certified half-center interval. Cache
outward integer bounds of `atan(1/2)` on scale
`Q=2^(work+24)` (upgrading the thread-local cache only
when greater work precision is requested). For dyadic
`delta=n/2^k` with k <= scale_bits+2, obtain the
exact *outward* fixed-point linear-term bounds using
`floor(n*2^(scale_bits+2-k)/5)` and
`ceil(n*2^(scale_bits+2-k)/5)`, including for negative n.
Bound the quadratic Taylor remainder by the integer
`2^(scale_bits-work)`, as
`|R| <= delta^2 <= 2^-work` follows rigorously from
the preexisting neighborhood test and the second-derivative
bound on [1/4,3/4]. Add/subtract these certified
integer bounds, then convert the two final integer
endpoints to dyadic Fraction objects. Preserve the
original exact rational implementation as fallback
when the denominator is not a power of two or its
scale exceeds the cached fixed-point capacity.
Return the negated enclosure for negative x, exactly
as before; do not approximate the center with a
rounded floating scalar.

For eventual GMP removal, the arithmetic is designed as quotient by small unsigned 5, exact shifts
and directed integer rounding: a portable limb implementation can replace the temporary GMP bridge
later.

**Independent mathematical oracle tests.** 16 fixed exact dyadic result literals now cover
atan(+/-[1/2 +/- 2^-(p-3)]) for p=53,128,256,1024 and nearest-even, downward, upward, toward-zero
modes, including signed directed rounding. The certified rational enclosure for atan(1/2) comes from
an alternating Taylor sum (terms through n=599 give the lower bound; including n=600 gives the upper
bound, interval width < 2^-1200). The exact angle-addition identity
`atan(y)=atan(1/2)+atan((2*y-1)/(y+2))` reduces each offset to a tiny rational r. The alternating
bound between `r` and `r-r^3/3` provides exact lower/upper rational bounds for the small correction.
Each pair of rational endpoints was independently rounded to all four target modes using integer
quotient, remainder and parity; the endpoints agreed on every literal. Test comparisons are exact
Rational equalities, not comparisons to or coarse tolerances. Existing domain-diverse tests and
benchmark 3456-result post-timing verifier are unchanged.

**Performance/acceptance gate.** No user-host timing
has yet been obtained for this M4 phase 3 change.
Unix, Windows and Coverage must pass first.
Then rerun the exact 1000x11 four-precision
benchmark and confirm 256 input / 3456 result
equality, plus absolute atan time and all per-precision
worst/geomean/total ratios. No CMake/Windows build
settings or benchmark workload are changed.

## Companion GMP-free core design (18 October 2026)

This journal is retained as the authority for FloatMP precision, correct rounding, independently
certified literals and per-precision performance. On branch `remove-gmp`, it is maintained
**alongside** [`big_unsigned_design.md`](big_unsigned_design.md), which owns the shared
`BigUnsigned`, signed `Integer`, finite/extended `Rational`, the transition away from
`mpz_t`/`mpq_t`, and planned Integer-vs-`mpz_t` and Rational-vs-`mpq_t` benchmarks. The branch was
forked from the all-green `initial native arithmetic development` commit `9823a3b1`.

Shared-limb changes that alter FloatMP behavior, runtime cost, rounding certification, or its
benchmark must update **both journals in the same commit**. GMP may remain in testing/benchmark
backends during the migration; no GMP-independent FloatMP status is claimed until its production
representation and algorithms cease to call GMP.

## M11 FloatMP-first: initial native unsigned significand kernel (18 October 2026)

**User priority change:** Complete the GMP removal from **FloatMP first**;
only afterwards examine whether the implementation can be refactored
to serve `Integer` and `Rational`. The earlier shared
`BigUnsigned`-first migration roadmap is **superseded**.
Do not impose a general-purpose numeric facade or shared allocator
on FloatMP's critical paths to manufacture reuse.

**Initial isolated implementation:** `src/floatmp_native_unsigned.hpp` introduces
`Ariadne::FloatMPNative::Unsigned`, a private, GMP-free little-endian unsigned integer with 32-bit
limbs, four inline limbs, dynamic growth, canonical zero, bit manipulation, bit length, comparison,
add/sub with carry and borrow, shifts, multiplication, and exact base-2^32 long division returning
quotient and remainder. All arithmetic uses standard `uint32_t`/`uint64_t`, not GMP or
compiler-specific `__int128`. The type has arbitrary size rather than the fixed 18-limb ceiling of
the earlier `FloatMPSmallDivision::Unsigned` optimization. This initial version is **not** yet used
by FloatMP itself; its numerical representation, arithmetic and benchmark performance remain
unchanged. In particular, FloatMP still stores its significand in `mpz_t` and still uses `mpq_t` for
certified intervals and exact conversions. No GMP-free FloatMP claim.

**Correctness tests:** add the functional CTest target
`test_floatmp_native_unsigned` with fixed independent literal
oracles (32-bit carry, 64-bit boundary product, shifts, quotient/
remainder, zero, underflow and >1024-bit growth), plus 120
deterministic unsigned operand pairs up to 2048 bits cross-checked
against GMP `mpz_*` for add/sub/mul, multiple shifts and divrem.
These use a GMP backend **only as a test oracle**, outside
the header implementation. The test explicitly checks
`a=q*b+r` and `0<=r<b`. The benchmark targets remain separate
from CTest. Respect Ariadne GPL headers, test macros and formatting.

**Next stage:** after Unix, Windows and Coverage are green,
introduce a small, explicit GMP import/export adapter and
migrate a carefully selected FloatMP hot path to the native
significand, measuring absolute timing, the 53/128/256/1024-bit
worst/geomean/sum ratios and exact 3456-result benchmark check.
For the full removal, FloatMP construction from legacy
`Integer`/`Rational`, output `Rational` conversions and
certified transcendental `Fraction` intervals also require
GMP-free replacements or appropriate boundary adapters.
The old GMP-backed `Integer` and `Rational` may remain
temporarily in production outside FloatMP while the FloatMP
kernel is migrated. Do not conflate source independence
with removing GMP from every linked object.
## M11 FloatMP-native unsigned MSVC identifier correction (18 October 2026)

The first native unsigned kernel built and passed the Unix and Coverage
jobs at `dcab9609`, but its Windows/MSVC build failed in
`src/floatmp_native_unsigned.hpp`, starting at the declaration
`std::array<Limb,inline_capacity> _inline{}` (line 57). Microsoft's
compiler supports `_inline` as a nonstandard synonym of the
`inline` keyword; use of that spelling as a field name conflicts
with the MSVC parser and cascades into errors in the member functions.
Rename the private array field consistently from `_inline` to
`_small_limbs`. No arithmetic, layout capacity, algorithm, test
cases, benchmark workload, public interface or rounding behavior
is changed. Recheck Unix, Windows and Coverage before claiming
portable build success.

## M11 FloatMP-native exact ratio path above 1024 bits (18 October 2026)

The newly introduced `floatmp_native_ratio.hpp` implements GMP-free
quotient/remainder rounding for strictly positive unsigned magnitudes,
with correct nearest-even and directed modes, explicit binary exponent,
and a separate carry flag to preserve FloatMP's max-exponent infinity
behavior. `floatmp.cpp` now imports legacy GMP values to
`FloatMPNative::Unsigned` and exports the rounded significand only
at its boundary, and **executes the native exact ratio calculation
when precision > 1024 bits**. The standard 53/128/256/1024-bit
benchmark paths and all other GMP-backed FloatMP operations remain
unchanged. This is a first integration milestone, **not yet removal
of GMP from FloatMP**; tests and same-host performance must be
verified before broadening the replacement. Exact unsigned ratio
oracles cover 1/3 at 2,53,128,1024,1100,1536 bits in four modes
and both signs, plus half-way nearest-even carry cases. The core
has no GMP references; conversion adapters do, temporarily.
## FloatMP-first consolidation: implementation in floatmp.cpp (18 October 2026)

At the user's direction, the experimental unsigned arithmetic and
correctly-rounded rational division are **implementation details of
`floatmp.cpp`**, not separate headers or an additional public numeric
type. Consolidated the old `floatmp_small_division.hpp`,
`floatmp_native_unsigned.hpp` and `floatmp_native_ratio.hpp`
into private translation-unit namespaces, and deleted the three
standalone headers. `floatmp.hpp` remains the sole FloatMP API/header.
This is a structural correction preparing for a direct future
replacement of `_significand` and the remaining GMP calls.

Removed `test_floatmp_native_unsigned.cpp`, which depended on the private representation, from the
test tree and CTest. These exercise FloatMP's *public* API and avoid coupling the test suite to the
internals. The 53/128/256/1024-bit benchmark remains unchanged, and all four Integer/Rational
benchmarks remain separate from CTest. The earlier 645b2ed9 changes failed compilation on all CI
platforms, so CI validation is required for this consolidation before extending the native
implementation. No claim of total GMP independence is made.

## M11 FloatMP native division at all precisions (18 October 2026)

The verified baseline for this step is `ae165e0b`, green on Unix,
Windows and Coverage. Replaced the generic GMP
`mpz_tdiv_qr` division and rational rounding fallback in
`FloatMP::from_ratio` with the GMP-free
`FloatMPNative::round_ratio` unsigned algorithm for **all** precisions.
Keep the existing allocation-free `FloatMPSmallDivision` fast path
for inputs that fit its <=64-bit optimization; its capacity failures
now fall through to the unrestricted native unsigned algorithm,
not GMP division. Keep the denominator=1 scaled-integer fast
path unchanged. GMP `mpz_import`/`mpz_export` still bridge the
legacy significand and input Integer/Rational representation;
`FloatMP` is not yet GMP-independent as an object or as a whole.

Extended public-API regression of exactly rounded ±1/3 from only 1100/1536 bits to precisions
2,7,31,32,33,53,64,65,127,128,129,255,256,257,1023,1024, 1100 and 1536 bits, with four rounding
modes and both signs. Added explicitly expected 5/4, 7/4, -5/4 and -7/4 tie-to-even and
directed-rounding cases at 2 bits, including significand carry. Keep the existing independent
certification tests, benchmark input workload, the 256 input/3456 operation post-timing equality
checks and all other tests unchanged. Benchmarks stay outside CTest.

This change may affect native division performance at 53/128/256/1024 bits; do not claim an
improvement without same-host measurements, and do not change the benchmark workload to hide a
regression. CI status and MacBook timing are not yet established for this commit.

## M11 wide-limb native division specialization (18 October 2026)

The user's first MacBook 1000x11 report after the all-native `from_ratio` conversion (`96d571e4`)
verifies the full 256-input / 3456-result post-timing comparisons but reveals material regressions
in division. In absolute FloatMP times, `div_up` at 128 bits increased from 129 to 289 ns, at 256
bits from 158 to 435 ns, and at 1024 bits from 244 to 1654 ns. `construct_rational` similarly slowed
because it uses the same exact quotient/remainder routine. The ALL slowdown worsened from 0.951x
geomean / 0.404x weighted total / 2.971x worst at the beginning-of-branch MacBook baseline to 1.019x
/ 0.459x / 9.739x.

**Follow-up implementation:** keep all arithmetic in
`floatmp.cpp`. On GCC/Clang with compiler-supported 128-bit
intermediates, dispatch large denominators to a native
base-2^64 Knuth quotient/remainder loop to halve the
number of quotient and divisor limbs. It stores exact
multiplication/subtraction in `unsigned __int128` and
corrects overestimates before returning an exact quotient
and remainder. GCC/Clang pedantic warnings are suppressed
only on the extension typedef; the implementation remains
portable by preserving the existing base-2^32 fallback
for MSVC and small denominators. No general-purpose
`BigUnsigned` class or new header is added.

**Independent validation before integration:** the isolated wide division algorithm passed 16,640
deterministic GMP cross-checks spanning 1–4096-bit numerators and 1–2048-bit denominators with exact
quotient/remainder equality, under strict Clang C++20 warning flags. A local x86 Linux microprobe
gave around 730 ns for 1024-bit wide divrem; this cannot be compared quantitatively with the ARM
MacBook benchmark, so no MacBook speedup is claimed yet. Benchmark workload and CTest separation are
unchanged.

**Next validation:** cross-platform Unix/Windows/Coverage,
then the identical MacBook 1000x11 comparison. Do not
change the numerical workload, precision groups, or
rounding certification to improve timings. The production
FloatMP class still stores `mpz_t`; this is only a
division performance milestone, not complete GMP removal.

## M11 wide-division scratch optimization: one GMP-free path at a time (18 October 2026)

**Scope and checkpoint.** Continue optimizing the already-introduced
GMP-free `FloatMPNative::round_ratio` / `divrem_wide` path before
replacing the next FloatMP arithmetic operation. Do not treat removal
of GMP from the division **kernel** as removal from `FloatMP` as a
whole: `mpz_t` remains the owning significand, and import/export
still bridges legacy `Integer` / `Rational`.

**Frozen benchmark comparison supplied by the user (same 1000 iterations,
11 samples, 27 operations x 4 precisions).** The *better* supplied
report is the comparison baseline; its SHA was not supplied. The
*worse* supplied report is attributed to parent commit
`8f488f593f7e8f5d701cf85c00c9695a5172b457`.
Do not confuse this baseline with the earlier beginning-of-branch
baseline 0.951/0.404/2.971 documented above.

| FloatMP measurement | Better baseline | Worse parent commit |
| --- | ---: | ---: |
| ALL sum-weighted slowdown | 0.407x | 0.448x |
| ALL worst slowdown | 2.994x | 7.471x |
| 128-bit div_up (ns) | 129.375 | 339.625 |
| 256-bit div_up (ns) | 154.083 | 467.250 |
| 1024-bit div_up (ns) | 256.875 | 1188.334 |
| 128-bit construct_rational (ns) | 266.959 | 535.916 |
| 256-bit construct_rational (ns) | 291.583 | 598.375 |
| 1024-bit construct_rational (ns) | 484.375 | 1203.500 |

Both reports state PASS on 256 paired inputs and 3456 paired results.
They do **not** establish that this change restores baseline performance.

**Implementation.** The 64-bit Knuth `divrem_wide` previously built
packed `a` and `b`, normalized `u` and `v`, and separate
`q` and remainder dynamic word arrays (six vector objects with
dynamic buffers for these operand sizes). The optimized implementation
packs directly into normalized `u` and `v`, uses a single quotient
buffer, and denormalizes the remainder in place in `u`.
Each of the three buffers uses 64 inline 64-bit words with vector
fallback for larger operands. The exact quotient estimation,
correction, remainder and rounding semantics are unchanged;
the portable base-2^32 kernel on MSVC is unchanged.
No new public type or header, global scratch, hidden precision cap
or GMP dependency is introduced.

**Completed isolated validation (NOT integrated Ariadne validation).**
Using Clang 17/C++20 `-O3 -Wall -Wextra -Wpedantic` and GMP as
an independent oracle, a standalone kernel probe passed 35,000
deterministic randomized exact quotient/remainder comparisons among
the old kernel, new kernel and `mpz_tdiv_qr`. Input divisors ranged
from 4 to 259 32-bit words; dividends had 0 to 256 additional
32-bit words, exercising both inline and dynamic fallback buffers.
A local x86_64 Linux kernel-only timing run (not the user's Mac)
observed the following **non-portable and noisy** examples:

| Input family | Old wide kernel (ns) | Reduced-scratch kernel (ns) |
| --- | ---: | ---: |
| 128-bit divisor | 120-138 | 65-69 |
| 256-bit divisor | 147-150 | 93-116 |
| 1024-bit divisor | 505-516 | 439-473 |
| 2048-bit divisor | 1294-1363 | 1306-1414 |

These samples are only a reason to try the integration, not a
FloatMP speedup claim: they exclude the public API, rounding,
`mpz_import`, `mpz_export`, and real workload distribution.
No complete CTest/CI or same-host MacBook 1000x11 report has been
run at this checkpoint. The source change therefore **remains
unvalidated as a baseline recovery**.

**Rejected alternatives at this checkpoint.** An exploratory two-64-bit-division quotient estimator
and a normalized single-limb reciprocal quotient estimator were each tested against 35,000 GMP
divisions. Neither was a consistent gain at 1024-4096-bit divisors on x86_64, so neither is
integrated. Such architecture-sensitive tuning needs an Apple arm64 measurement rather than
assumptions about the compiler's 128/64 division code generation.

If 1024-bit division remains materially below the baseline, profile quotient-digit estimation vs.
`Unsigned` import/export and scratch traffic on Apple arm64; investigate preinversion and native
64-bit owning significands on measured evidence. Do not proceed to a different GMP-free substitution
until this division gate has been assessed, or a quantified exception is documented.

## M11 capacity tuning after same-Mac scratch optimization benchmark (18 October 2026)

**Measured checkpoint supplied by the user.** Commit
`a944c9814aba106b40e7f9bc55dc1571cd7c0d91` (three local
wide-division scratch buffers instead of six heap buffers) has now
been measured with the unchanged `1000 11` benchmark. It passes
verification of 256 paired inputs and 3456 operation results.
The following are **FloatMP absolute medians in nanoseconds**;
the first column is the previously supplied better baseline,
the second is its worse pre-scratch successor `8f488f5`,
and the third is the measured `a944c981` result.

| Operation | Bits | Baseline | Pre-scratch | Scratch optimized |
| --- | ---: | ---: | ---: | ---: |
| div_up | 128 | 129.375 | 339.625 | 246.417 |
| div_up | 256 | 154.083 | 467.250 | 384.042 |
| div_up | 1024 | 256.875 | 1188.334 | 1094.542 |
| div_nearest | 1024 | 289.375 | 1226.667 | 1121.958 |
| construct_rational | 128 | 266.959 | 535.916 | 444.000 |
| construct_rational | 256 | 291.583 | 598.375 | 511.042 |
| construct_rational | 1024 | 484.375 | 1203.500 | 1086.209 |
| ALL geomean slowdown | -- | 0.912x | 1.010x | 0.985x |
| ALL cost-weighted slowdown | -- | 0.407x | 0.448x | 0.437x |
| ALL worst slowdown | -- | 2.994x | 7.471x | 6.580x |

These measurements demonstrate a real recovery, **not** restoration
of baseline. Large division and rational construction are still the
dominant *regressed* operations at 128/256/1024 bits; elementary
functions mostly remain close to their earlier medians.
Checks for `a944c981`: Windows release, AppleClang/macOS release
and coverage, GCC/Clang/Linux release and coverage, and Linux
ThreadSanitizer reported success; Codecov project and patch checks
reported failure (do not silently describe the entire CI as green).

**Next isolated change: native `Unsigned` inline capacity 4 -> 16.**
The old four 32-bit inline limbs cover only up to 128-bit magnitudes.
Normalizing and shifting the numerator in `round_ratio` frequently
increases the number of words, triggering allocation even when the
original inputs are small. Raise only the private inline capacity
to sixteen 32-bit limbs (512 bits); preserve `_large` for all
other sizes. All arithmetic, rounding decisions, exponent handling,
portable 32-bit Knuth division and 64-bit wide division are unchanged.

**Exploratory same-host kernel-adapter microprobe, not Ariadne.**
A locally compiled synthetic `Unsigned`-plus-GMP-import/export
probe ran repeatable 120,000-iteration cases and indicated
(with substantial platform/workload limitations):

| Input bits | Four inline limbs | Sixteen inline limbs | Sixty-four inline limbs |
| --- | ---: | ---: | ---: |
| 53 | 138.79 ns | 111.09 ns | 127.98 ns |
| 128 | 165.59 ns | 134.88 ns | 158.45 ns |
| 256 | 242.71 ns | 216.25 ns | 201.07 ns |
| 1024 | 619.96 ns | 645.10 ns | 602.62 ns |

This probe is **not a complete `round_ratio` test or performance
claim**; especially at 1024 bits, the sixteen-limb choice may
regress performance. Sixteen is a deliberately smaller and more
conservative first experiment for 53/128/256, avoiding wide-object
copy overhead. Re-run the identical MacBook 1000x11 public benchmark
before keeping or adjusting the capacity.

**Additional algorithm investigation not integrated:** a
normalized-leading-limb reciprocal computed once per wide division
can replace many 128/64 estimates by products and small corrections,
as in Granlund-Montgomery preinversion. An independent C++/GMP
prototype matched 80,000 full quotient/remainder cases and
10,000,000 isolated quotient digit cases. Isolated x86 timings
favored preinversion for large quotients only, and penalized
128-bit divisors. This remains a **candidate for a separately
measured follow-up**, not part of this change. The Apple arm64
behavior may differ because compiler-rt implements 128/64
division in software; reference:
https://github.com/llvm/llvm-project/blob/main/compiler-rt/lib/builtins/udivmodti4.c
and Granlund & Montgomery (PLDI 1994):
https://doi.org/10.1145/178243.178249

**Gate:** obtain standard CTest/CI results, then per-operation
same-Mac timing. Accept only improvements in reproducible aggregate
and critical division/rational cases, with explicit monitoring of
53-bit latency and 1024-bit regressions. If sixteen limbs is not
beneficial, revert rather than carry an unmeasured capacity choice.
Continue optimizing this GMP-free ratio path before moving to a
different GMP removal milestone.

## M11 portability decision: defer architecture-specific division optimization (18 October 2026)

**Decision requested by project owner.** Do **not** introduce an
ARM64-only or x86-only performance path while restoring the GMP-free
FloatMP ratio/division implementation to the frozen baseline.
Specifically, the proposed Apple ARM64-only preinverted
quotient-digit dispatch has **not been merged**, and must not be
added as a separate algorithm merely to improve Mac timing.
Keep the same high-level division/rounding algorithm across
architectures. Compiler-feature fallbacks already required for
portability (e.g. the portable 32-bit limb divider when a native
128-bit intermediate type is unavailable) are a different concern
from microarchitecture-targeted tuning; document their impact.

**Why.** A universal source algorithm alone cannot prove parity of speed between ARM64 and x86_64.
Benchmark both architectures with the *same deterministic workload* and identical precision groups
before making performance claims. The supplied historical baseline and subsequent measurements are
from the same Mac; there is **no comparable historical x86_64 baseline supplied**. Do not compare
absolute nanosecond figures across hosts.

**Acceptance gate before another GMP removal milestone:**
1. At 53, 128, 256 and 1024 bits, every operation affected by the current GMP-free ratio/division
transition (at minimum `construct_rational`, `div_nearest`, `div_down`, `div_up`) must reach or beat
the frozen same-Mac FloatMP absolute median, allowing only explicitly measured noise.
2. Preserve all rounding modes, exact quotient/remainder, special-value behavior,
256-input/3456-result benchmark verification, public regression tests and cross-platform CI.
3. The same portable implementation should be benchmarked on x86_64 as well as ARM64, with a
separately recorded local x86_64 baseline and explicit analysis of any architecture gap. Missing x86
measurements must be reported, not inferred from Mac results.

**Next algorithm priorities (proposals, not implementations).**
Profile ratio scaling, `Unsigned` normalization/import/export,
quotient digit estimation, multiply-subtract, and allocation
overheads. Explore architecture-neutral normalization and rounding
that avoid unnecessary full-size quotient/remainder materialization;
consider reciprocal estimation only if applied to *both* x86_64
and ARM64 and proven beneficial in the targeted precision bands.
Prefer size/precision-based algorithm selection over CPU-target
selection. Avoid extra code paths without clear, reproducible
cross-platform evidence.

**Status:** The 16-limb experiment at `9343c309` remains the branch
head before this documentation-only decision. The supplied Mac
benchmark has not reached the gate, especially at 1024 bits.
No new division performance optimization is introduced here.

## M11 portable preinverted quotient digits, first complete integration candidate (18 October 2026)

**Target and policy.** The project owner requires *at least* reaching
the frozen better FloatMP baseline for all affected operations at
53/128/256/1024 bits before moving to any other GMP-free substitution.
Use ARM64 Mac as the primary benchmarking host until this gate is met;
only then assess x86-64-specific performance issues. **Do not**
introduce ARM64-only optimizations: the algorithm and its
operand-size-based threshold must be the same across CPU families.

**Current measured checkpoint, immediately before this experiment.**
The unchanged Mac 1000 iterations x 11 samples, 27 operations in four
precision groups, on `9343c309` reported PASS for 256 inputs and
3456 operation outputs. The all-operations geomean slowdown was
0.963x versus a frozen baseline 0.912x; time-weighted slowdown was
0.435x versus 0.407x; worst slowdown 6.542x versus 2.994x.
At 1024 bits: `div_nearest` was 1120.750 ns (baseline 289.375),
`div_up` 1092.833 ns (baseline 256.875), and
`construct_rational` 1088.583 ns (baseline 484.375).
The latest benchmark is **not** evidence of baseline recovery.

**Algorithm change, with no architecture-specific dispatch.**
The existing base-2^64 long divider repeatedly estimates each
quotient digit by dividing a 128-bit prefix by the normalized
leading divisor limb. When the quotient has at least four 64-bit
digits, compute the exact reciprocal
`floor((2^128-1)/top_divisor_limb)` once, and estimate each digit
using a high-half multiplication, additions, and two corrections.
For shorter quotients, retain exact built-in wide division.
The unusual case where the high dividend limb is at least the
top divisor limb uses an exactly saturated digit estimate as
before. Knuth quotient correction, full subtraction, exact
remainder and all rounding modes are unchanged.
Both x86-64 and ARM64 take the same branch for identical operands
when their toolchains support `__int128`, while the longstanding
base-2^32 fallback remains the portability path elsewhere.

**Local independent verification (Linux x86-64, not a Mac performance
measurement).** A standalone algorithm probe ran 80,000 deterministic
complete division cases: both previous and preinverted long
division returned identical exact quotient/remainder, independently
checked against GMP `mpz_tdiv_qr` (divisor 128-3840 bits, numerator
up to 4480 bits). A separate probe tested 3,000,000 normalized
128/64 digit cases plus 150 hand-picked boundary combinations,
with exact quotient/remainder matching built-in `__int128`.
The full-division probe also passed with Clang/ASan+UBSan.
Standalone (GCC 14 `-O3`) approximate timing with equally sized
dividend and divisor-plus-quotient bit widths:
512-bit divisor: old 291 ns, preinverse 259 ns;
1024-bit divisor: old 800 ns, preinverse 730 ns.
At 128/256-bit divisors the probes were approximately tied.
These numbers exclude FloatMP adapters, public rounding, and
Apple ARM64, so they do **not** demonstrate the requested recovery.

**Pending gates.** Validate integration with cross-platform CI
and exhaustive FloatMP public tests. Then benchmark
`1000 11` on the *same ARM64 Mac* with unchanged operands
and all modes. Compare every affected FloatMP operation against
the frozen absolute baseline medians, not merely the aggregate.
If insufficient (especially 1024 bits), profile quotient loop,
remainder construction, normalization, GMP boundary
import/export, and investigate a single-pass rounded-quotient
kernel that avoids materializing a full remainder, while
retaining correct nearest-even, directed rounding and ties.
Do not initiate a different GMP-free substitution while this
baseline gate remains open.

## M11 no-allocation ratio exponent comparison (18 October 2026)

**Frozen performance gate.** Continue optimizing only the existing
GMP-free native ratio/division kernel until affected absolute FloatMP
operation medians on ARM64 meet or beat the user's *better* original
baseline at each precision, within reproducible measurement noise.
Do not introduce architecture-targeted branches; cross-architecture
benchmarking is postponed until the ARM64 performance gate is met.

**New user-supplied same-host benchmark for preinversion commit
`4b517d3b25952cfb32f3cab697d7a2c7ee141f1f`.** 1000 iterations, 11 samples, 27 operations at
53/128/256/1024 bits; numerical verification PASS on 256 input pairs and 3456 results. The
preinversion reduced the 1024-bit FloatMP division costs by 16.7-18.9% relative to its parent, but
the larger benchmark still falls substantially short of the original baseline:

| FloatMP operation / bits | Original baseline ns | Previous ns | New report ns |
| --- | ---: | ---: | ---: |
| construct_rational / 128 | 266.959 | 294.834 | 300.709 |
| div_up / 128 | 129.375 | 189.167 | 188.750 |
| construct_rational / 256 | 291.583 | 396.791 | 407.542 |
| div_up / 256 | 154.083 | 297.250 | 271.750 |
| construct_rational / 1024 | 484.375 | 1088.583 | 1178.917 |
| div_nearest / 1024 | 289.375 | 1120.750 | 933.041 |
| div_down / 1024 | 260.167 | 1049.959 | 853.250 |
| div_up / 1024 | 256.875 | 1092.833 | 886.833 |

The change is worth independently measuring.

**This experiment.** In `FloatMPNative::round_ratio`, determining
`floor(log2(n/d))` compared one input with a newly allocated,
shifted full-size temporary operand, even though only the
comparison was needed. Introduce `compare_shifted`, which
computes the shifted words of the positive operand on demand
and compares directly against the other operand without
allocation, copy, or mutation. The logic handles arbitrary
positive shift lengths, 32-bit word boundaries and equal/
unequal bit lengths; `shift=0` forwards to `compare`.
After determining the exponent, quotient/remainder division,
rounding and the final native/GMP adapter are exactly unchanged.
No architecture-specific dispatch or public API change.

**Independent local correctness evidence, not integrated tests.**
A C++20/GMP deterministic randomized probe exercised 140,000
shifted comparisons with arbitrary shifts and 140,000 complete
quotient / remainder-rounding status cases, comparing against
GMP. Both passed. The fused remainder-rounding alternative was
**not included**: isolated timing was mixed and sometimes
slower at 1024 bits even though it was correct.
A vector-limb microprobe suggested shifted comparison is much
cheaper than materializing a shifted vector (usually ~2 ns
versus ~15-55 ns for the synthetic cases); this is an *isolated*
probe, not a FloatMP or ARM64 speed claim.

**Pending gate.** Run full cross-platform compile/test CI.
Then run unchanged `1000 11` benchmark on the same Apple
ARM64 host. Keep the experiment only if affected operations
progress towards their **absolute** original baselines
without a material slowdown elsewhere. In particular, the
1024-bit division and ratio construction require substantially
more than this memory allocation improvement. Do not
proceed to another GMP removal substitution yet.

## M11 architectural correction: native arithmetic belongs to FloatMP (18 October 2026)

**User architecture requirement.** All production FloatMP arithmetic
must be owned by the existing `FloatMP` class
(`Float<MultiplePrecision>`), using only its existing header
`include/numeric/floatmp.hpp` and source `src/floatmp.cpp`.
No parallel `FloatMPNative` or `FloatMPSmallDivision` namespace,
no extra header or CPP. Private implementation details are allowed,
but they are private nested types and static member functions,
not an independently maintained backend.

**Structure-only change.** Transform the two namespace-level
arithmetic groups into `FloatMP` private implementation members:
`FloatMP::SmallUnsigned`, `FloatMP::Unsigned`,
`FloatMP::WideScratch`, `FloatMP::RoundedRatio`,
`FloatMP::RatioRounding`, and their import/export, bit and
limb arithmetic, quotient/remainder, and rounding utilities.
The private types are only forward-declared in
`include/numeric/floatmp.hpp`, with all definitions and
arithmetic implemented in the existing `src/floatmp.cpp`.
Algorithms, public API, existing benchmark, precision thresholds,
and rounding semantics are intended to remain unchanged.

**Crucial distinction.** This refactoring does **not** make
FloatMP wholly GMP-free: the public class still owns
`mpz_t _significand`, `Integer`/`Rational` conversions
still import/export GMP magnitudes, and other basic operations
still execute GMP calls. Do not present namespace removal
as performance progress or completion of the original migration.

**Validation gate.** Compile on macOS/AppleClang, GCC, Clang,
MSVC and execute existing public FloatMP tests, rounding
oracles, sanitizer and benchmark equality checks. This
is a structural candidate subject to that validation;
no baseline performance benefit is asserted.
After structural regression checks, resume the same
ARM64-first, architecture-neutral speed recovery gate,
particularly for `construct_rational` and `div_*`
at 128, 256 and 1024 bits. No new GMP-free path before
those medians have recovered the frozen original baseline.

## M11 fused numerator scaling into wide division scratch (18 October 2026)

Its ALL geomean is 1.001x (original better baseline 0.912x), ALL weighted slowdown is 0.434x
(baseline 0.407x), and ALL worst is 5.657x (baseline 2.994x). Absolute FloatMP medians at 1024 bits:
`div_nearest` 977.625 ns (baseline 289.375 ns), `div_up` 935.000 ns (baseline 256.875 ns),
`construct_rational` 1288.291 ns (baseline 484.375 ns). The checkpoint therefore **fails the
recovery gate**. At this checkpoint macOS/Linux build-test jobs on `bfe1426` succeeded; Windows was
in progress at the last check; Codecov project and patch checks failed.

**Bottleneck targeted.** Prior `round_ratio` built an
arbitrarily large `shift_left(n,shift)` temporary, then packed
that temporary into `divrem_wide`'s normalized `u`
scratch buffer. For precision 1024, scaling the numerator
often grows a 1024-bit input to around 2048 bits, so this
duplicates the significant digits across two objects,
incurring allocation, initialization, and copy overhead.

**Implementation.** Keep `FloatMP`'s private wide division
kernel in the existing `src/floatmp.cpp` and extend its
private signature with `numerator_shift`. For nonnegative
ratio shifts and denominators with at least four 32-bit
limbs, calculate the normalized dividend directly into
the existing zero-initialized base-2^64 `WideScratch u` by
combining the public ratio's numerator shift and the
divisor's normalization shift. No shifted native numerator
is allocated or imported twice. The exact base-2^64
Knuth digit estimate, correction, borrow, quotient,
denormalized remainder and rounding decisions remain
unchanged. On small divisors, retain the old portable
base-2^32 divider with a shifted temporary; on negative
ratio shifts, shift the denominator as before. Compilers
without `__SIZEOF_INT128__` retain the complete prior
division code path. Dispatch depends on data size /
compiler integer capabilities, never ARM64 versus x86-64.

**Independent isolated validation.** A synthetic C++20
wide-limb (64-bit) probe implemented this combined
normalization and compared exact `q,r` against
`mpz_tdiv_qr` on 100,000 deterministic random input
pairs, with arbitrary divisor bit-length and shifts
including shifts not divisible by 64. All passed.
The same probe passed Clang ASan+UBSan. On the
available x86-64 host, its unsanitized GCC -O3
synthetic division results for a 1024-bit divisor
and approximately 1024-bit quotient were
old 1109.5 ns vs combined 665.8 ns
(128 bits 146.1 vs 107.5;
256 bits 183.7 vs 152.7).
**These are NOT benchmarked FloatMP or ARM64 timings**:
the probe uses `std::vector<uint64_t>`, omits
GMP import/export, construction, precision-aware rounding
and the real Ariadne benchmark's distributions.
A large speedup here does not prove the integrated
FloatMP gate is satisfied.

**Acceptance gate unchanged.** Compile and test on
macOS, Linux, Windows; verify mathematical edge
cases (especially shifted division, nearest-even,
inexact directed rounding, huge precisions) and
3456 benchmark results. Rerun the unchanged
1000x11 workload on the same ARM64 machine.
Retain only if all affected absolute FloatMP medians
move toward the better original frozen baseline.
Do not advance to any other GMP-free substitution
until `construct_rational` and all `div_*` reach or
beat the baseline at each precision; an aggregate
geomean alone cannot meet this criterion.

## Stable benchmark defaults: 20000 iterations and 31 samples (18 October 2026)

**User-requested benchmark-only configuration change.** Increase the
default measured iterations per sample from `1000` to `20000`
and the number of measured samples from `11` to `31`, in all
six backend comparison / exact arithmetic benchmark executables:
`benchmark_compare_multiple_precision_backends`,
`benchmark_compare_double_precision_backends`,
`benchmark_compare_integer_backends`,
`benchmark_compare_rational_backends`,
`benchmark_integer`, and `benchmark_rational`.
Their defaults are declared in the respective two floating
comparison sources and the shared exact arithmetic report header.
Explicit `--iterations/-i` and `--samples/-n` arguments,
including historical positional arguments, continue to override
these defaults. This change does **not** alter workloads,
operands, operation lists, arithmetic algorithms, reference
backends, verification, or reported median computation.
The prior `1000 11` results remain historical records and
should not be directly used as the performance baseline for
new default runs.

**Rebased Apple ARM64 baseline.** The user has measured three commits on the same host with the new
`20000 31` settings: the beginning-of-branch baseline, previous `bfe1426`, and current `ba2ef1a`.
The reports passed numerical verification (256 paired inputs, 3456 paired results). The 1024-bit
FloatMP `div_nearest` absolute median was 292.404 ns (baseline), 945.806 ns (previous), and 893.652
ns (current); `construct_rational` was 508.450 ns, 1198.633 ns, and 1157.854 ns respectively. The
latest optimization improved the affected cases but **did not reach** the required absolute
baseline.

**Acceptance gate unchanged:** match or beat the measured
`20000 31` baseline at every affected operation/precision
before proceeding to another GMP-free substitution. Measure
on idle Apple ARM64 first; investigate x86-specific
performance afterward. Do not loosen numerical oracles.

## M12: sparse divisor products in FloatMP wide division (18 October 2026)

**Problem and scope.** The 20000-iteration, 31-sample Mac ARM64
baseline still outperforms native FloatMP quotient/remainder at
128/256/1024 bits. Many large rationals have sparse divisors
(e.g. 2^(p+1)+small) after normalization. The existing Knuth
64-bit quotient-digit loop multiplies every divisor limb even
when the limb and pending product carry are zero.

**Change.** Inside the existing private FloatMP::divrem_wide
method, select the sparse algorithm when the normalized
divisor contains at least eight 64-bit limbs and at most
one third are nonzero. In that case, when the divisor
limb and multiplication carry both equal zero, skip the
128-bit product and propagate any subtraction borrow
by decrementing the dividend limb; its borrow continues
iff its old value was zero. The general loop, quotient
estimate, corrections, add-back and rounding remain
unchanged. This is data-size and sparseness based,
not architecture-specific. No other GMP paths changed.

**Validation before integration.** A standalone C++20 64-bit Knuth division implementation with the
identical sparse check and borrow handling matched GMP mpz_tdiv_qr on 100000 deterministic
randomized cases, with both dense and sparse divisors. Clang ASan+UBSan on the same random cases
passed. Synthetic, x86-64 GCC -O3 sparse 1024-bit divisor kernel-only timing decreased from 1177.04
to 544.21 ns, and at 2048 bits from 4318.08 to 1649.24 ns. These are not Ariadne or ARM64
measurements; dense cases showed no systematic improvement.

**Acceptance criterion unchanged.** Run CI on macOS/Linux/Windows and the unchanged benchmark with
20000 iterations and 31 samples on idle Apple ARM64. Check and unaffected FloatMP controls for CPU
contention before acting. Require absolute baseline recovery for every construct_rational and
div_nearest/down/up precision before attempting any additional GMP substitution.

## M13: separate sparse/dense Knuth subtract loops (18 October 2026)

**Motivation.** User-supplied, comparable Apple ARM64 20000x31 benchmarks for the M12 sparse-divisor
fast path (`9e5ff09`) versus `ba2ef1a` showed that sparse `construct_rational` at 1024 bits improved
from 1157.854 ns to 997.198 ns (13.9% faster), whereas the dense FloatMP divisions regressed:
`div_nearest` 893.652 to 939.519 ns, `div_down` 829.712 to 871.923 ns and `div_up` 870.975 to
914.373 ns (approximately 5% slower). and unaffected FloatMP timing controls were stable; all 3456
numerical checks passed. The M12 implementation tested the runtime `sparse_divisor` flag on every
inner-loop limb, even for dense divisors.

**Change.** In the existing private
`FloatMP::divrem_wide` method, move the runtime
sparse/dense decision to the quotient-digit level.
Use one local C++20 templated lambda instantiated
as two independent inner loops. `if constexpr (Sparse)`
compile-time-elides all zero-limb condition checks
from the dense specialization; the sparse version
retains the exact M12 zero-product/borrow optimization.
A shared body preserves exact product carry, subtraction
borrow, quotient correction, addback and remainder
behavior. No changes to thresholds, divisor
normalization, GMP adapters, rounding modes, work
inputs, public types, or any other arithmetic paths.
This is fully architecture-independent and stays
within the existing `FloatMP` class source.

**Verification.** The existing FloatMP regression
cases for both sparse and dense ratios across limb
boundaries, signed inputs, four rounding modes,
and independent exact mathematical oracles are
unchanged. Repository CI and an independent
Apple ARM64 `20000 31` benchmark are required
before accepting any performance claim for M13.
The goal is to keep M12's `construct_rational`
benefit and recover its roughly 5% division
regression, not to claim recovery of the original
baseline.

**Frozen acceptance gate.** The original `20000 31` Apple ARM64 baseline still must be matched or
beaten in **absolute median ns** for all of `construct_rational`, `div_nearest`, `div_down`, and
`div_up` at each precision 53, 128, 256, 1024 bits before any additional GMP-free substitution.
Check and unchanged FloatMP controls for anomalous CPU contention and stop for user feedback if
those show widespread regressions.

## Architectural division research and revised performance strategy (18 October 2026)

### Why the preceding work is insufficient

On the comparable idle-host Apple ARM64 workload (20000 iterations,
31 median samples), the beginning-of-branch 1024-bit reference
FloatMP medians were 508.450 ns for construct_rational,
292.404 ns for div_nearest, 255.475 ns for div_down and
260.046 ns for div_up. At M12 (commit 9e5ff09),
the respective measurements were 997.198 ns,
939.519 ns, 871.923 ns and 914.373 ns.
M13 (5a66ee2) currently has no validated ARM64 performance
report; do not extrapolate its gain.
The native division remains roughly 3.2 to 3.5 times
slower than the initial baseline at 1024 bits, regardless
of small loop-level improvements. Stop optimizing the
same quadratic kernel incrementally without evidence
of a viable path to baseline parity.

### Source-informed alternatives

1. **GMP-style short/medium-length pre-inverted schoolbook kernel.**
   GMP's basecase long division uses a quotient estimate based
   on normalized high limbs and precomputed inverse, plus a
   dedicated fused multiply-and-subtract primitive. GMP
   mpn_tdiv_qr dispatches according to limb-count thresholds:
   schoolbook below DC_DIV_QR_THRESHOLD, recursive division
   above it, and blockwise inverse/Barrett only at much
   larger sizes. Reference: GNU MP 6.3.0 manual,
   https://gmplib.org/manual/Basecase-Division ,
   https://gmplib.org/manual/Division-Algorithms ,
   and https://fossies.org/dox/gmp-6.3.0/mpn_2generic_2tdiv__qr_8c_source.html .
   Candidate native kernel for 2-32 64-bit limbs: proven
   3-by-2 quotient estimate/preinverse (including its
   initialization cost), full-width 64x64 -> 128 multiply,
   tight fused mulsub with exact carries and add-back,
   normalization and scratch reused for an entire operation.
   Inspect compiler-generated assembly first. The current
   quotient-digit variable has type WideUInt: explicitly
   verify whether its multiplication by divisor words
   produces unnecessary 128-bit arithmetic rather than
   true 64x64->128 word multiplication. A type fix
   alone is not the architectural goal. Use a C++20
   implementation inside FloatMP, no target-CPU branches.

2. Research the representation-specific problem Q=floor((N << shift)/D) for p-bit FloatMP output:
compute a candidate Q from high limbs or a reciprocal at p+guard-bit precision, with an explicit
*integer* bound on the error. Then obtain a mathematically certified decision using exact residual
comparisons R = scaled_N - Q*D or a provably sound sticky/guard test. Correct the candidate until 0
<= R < D. Nearest-even requires comparing 2R to D, including exact ties and parity; directed modes
require sign and R!=0. If a short certification is inconclusive, fall back to exact full division;
never use a probabilistic rounding assertion or change the existing numerical oracle. Evaluate the
cost of rare fallback cases separately. This is a new output-specific algorithm, not another local
Knuth-loop tweak.

3. **Burnikel-Ziegler / divide-and-conquer for larger operands.**
   Dividing 2n by n through recursive blocks reduces
   complexity using Karatsuba or higher multiplication,
   but the GMP manual explicitly notes that the
   crossover is *above* the limb count at which
   Karatsuba helps. Consequently this must not be
   presumed faster for the 16-limb divisor typical
   of 1024-bit FloatMP workloads. References:
   https://gmplib.org/manual/Divide-and-Conquer-Division ;
   Burnikel and Ziegler, Fast Recursive Division (1998),
   https://www.mpi-inf.mpg.de/departments/algorithms-complexity/publications/reports .
   Prototype and measure crossover with operand length
   and quotient length, without architecture-specific
   routing.

4. **Newton reciprocal / blockwise Barrett for high precisions.**
   GMP's blockwise Barrett computes a reciprocal of a
   selected divisor segment and uses multiplication
   to generate quotient blocks. It is reserved for
   its largest divisions, not automatically for
   128-1024 bits. Reference:
   https://gmplib.org/manual/Block_002dWise-Barrett-Division .
   Research an integer fixed-point reciprocal with
   controlled error and final exact quotient/remainder
   correction. Avoid floating heuristics that break
   exact rounding. Prototype at 1024, 2048, 4096,
   8192+ bits to measure when the inverse cost is
   amortized. Use Karatsuba multiplication only when
   the measured operand-length crossover warrants it.

5. **Data movement and FloatMP adapter costs.**
   Isolate time in mpz_export for two operands,
   mpz_import for the result, normalization, reciprocal
   setup, the quotient-digit kernel, remainder
   handling and rounding. A GMP-compatible transient
   read-only representation may remove copies during
   the migration, but cannot be mistaken for the
   eventual GMP-free owning significand.
   Never change the existing FloatMP public type or
   benchmark workload just to improve measured scores.

### Execution protocol

A. Benchmark these as *independent algorithmic candidates* in an isolated harness implementing the
same mathematical division and rounding contract. Record dense, sparse, carry-intensive,
exact-quotient, half-way, and adversarial inputs at 53/128/256/1024 and beyond. Include operation
setup/import/export cost, not only kernel throughput. Sanitizers and platform CI are mandatory.

B. First prototype the full **GMP-style 3-by-2 preinverted, fused-mulsub basecase** as the realistic
short/medium competitor. Do not spend further commits on single-digit percentage loop tweaks. Retain
the best exact algorithm per *operand/quotient limb-length* threshold once measured on Apple ARM64,
with platform-independent behavior. BZ and Barrett are research candidates for sizes where their
setup amortizes.

C. A candidate is not considered successful merely because a standalone x86-64 microbenchmark
improved. A significant widespread control regression invalidates the performance run and requires
user feedback before further coding. The hard gate remains *baseline parity or better in absolute
median nanoseconds for construct_rational and all three division rounding modes at all
53/128/256/1024 bits*. No further GMP-free substitutions until that gate passes.

**Scope of this note:** research and algorithm selection only.
No production source modifications, claimed ARM64 speedups
or widened benchmark coverage are introduced here.

## M14: fused multiply/subtract carry recurrence (18 October 2026)

**Algorithmic improvement.** After researching GNU MP's
`mpn_submul_1` primitive, replace the two separate
product-carry and subtract-borrow chains in
`FloatMP::divrem_wide` with one exact limb recurrence:
`product = digit * divisor_limb + carry`,
`result_limb = old_limb - low(product)`, and
`carry = high(product) + (old_limb < low(product))`.
The returned carry is directly subtracted from the
top dividend limb, followed by the unchanged Knuth
quotient correction/add-back. This is not a
mere sparse-data shortcut: every quotient-digit
multiply/subtract on every wide dense divisor benefits.
The mathematical invariant is that the incoming carry
equals the prior high product word plus the prior
subtraction borrow. No information is lost by merging
them. The carry fits a 64-bit word: its maximum high
product word B-1 is attainable only with product low
word zero, which precludes a subtraction borrow.
Sparse and dense versions remain separate compile-time
specializations inside the existing private FloatMP
method; in sparse mode a zero divisor limb is skipped
only if the *combined* carry equals zero.
No architecture-specific code, new production
files, changed public API, or GMP calls are added.

**Independent pre-integration experiments.** A standalone division kernel implemented the identical
combined carry recurrence and passed 100000 deterministic randomized exact quotient/remainder
comparisons with GMP `mpz_tdiv_qr`, including dense and sparse divisors at varying limb lengths. The
same kernel passed 100000 randomized divisions under Clang AddressSanitizer +
UndefinedBehaviorSanitizer. Kernel-only dense 1024-bit x86-64 GCC -O3 experiment: approximately
1225.71 ns before and 498.47 ns after (2.46x faster). Clang -O3: approximately 774.40 ns before and
552.57 ns after (1.40x faster). These isolated results are **not** the public FloatMP benchmark nor
evidence of Apple ARM64 parity. See GNU MP 6.3.0 Low-level Functions manual:
https://gmplib.org/manual/Low_002dlevel-Functions , especially `mpn_submul_1`, whose documented
output is the product high word plus borrow-out from the subtraction.

**Acceptance gate.** Check Linux/macOS/Windows CI; run unchanged 20000x31 benchmark on idle Mac
ARM64. Compare absolute medians against the beginning-of-branch frozen 20000x31 baseline for
construct_rational and div_nearest/down/up at 53/128/256/1024 bits. Examine and untouched FloatMP
controls first, flag wide environmental regressions and await user feedback before further code
changes. Do not consider GMP-free migration at parity until *all* these cases meet baseline.

## G5: end-to-end division-stage feasibility study (18 October 2026)

**Status: diagnostic experiment, not a new algorithmic change in
production.** Following the 20000x31 ARM64 result at `efc8293`,
where 1024-bit absolute FloatMP medians remained 949.810 ns
(`construct_rational`), 881.790 ns (`div_nearest`),
803.321 ns (`div_down`), 842.252 ns (`div_up`) against
the original 508.450, 292.404, 255.475, and 260.046 ns,
stop loop-level micro-optimization. Compiler- and
end-to-end-aware algorithm selection is now required.

A standalone C++20/GMP simulation on x86-64 reproduces
the general *shape* of the benchmark's 64 deterministic
rational input pairs and paired significand divisions.
It implements fused native 64-bit Knuth limbs, tests
integer quotient and remainder exactly against GMP
for every case, and compares nine medians of 10000
operations. At 1024 bits, GCC 14.2 kernel-only division
takes 400.9 ns for rational inputs and 418.7 ns for
significand inputs; full simulated native operations
take 541.6 and 517.5 ns, vs. GMP simulations
393.7 and 293.4 ns. Clang 17 kernel-only results
are 355.9 and 424.6 ns; full native results
448.4 and 509.7 ns, vs. GMP 395.6 and
302.1 ns. Each operand pair's GMP export cost is
about 48-54 ns, considerably less than the cost of
native division itself in these simulations.
These experiments **do not measure built FloatMP**,
have an extra materialized numerator shift compared
with `divrem_wide`, and are on x86-64, not Apple
ARM64. Do not compare their absolute ns to
the frozen 20000x31 Mac baseline. Stage measurements
overlap and are not additive.

Also see Harvey and Zimmermann, *Short Division of Long Integers*, ARITH-20 2011.

**Next experiment (separate from production):**
build a portable C++20 short-division prototype
with rigorously derived integer bounds on its own
approximate quotient. Form an exact enclosing
interval for the quotient at the target precision
plus guard bits and use the specified rounding mode
on *both* endpoints; accept the result only when
they agree. For nearest-even, preserve parity and
exact-halfway semantics; for directed modes,
preserve inexactness and sign. Fall back to
existing exact `divrem_wide` otherwise.
Record certificate success fraction, exact fallback
rate, end-to-end time including preparation and
correction, and exact oracle conformance on dense,
sparse, and adversarial cases. Short division is a
candidate, not an assumed win at 128-1024 bits.
Separately study tuned basecase quotient-digit
estimation, and measure Burnikel-Ziegler/Newton
crossovers only when justified by operand size.
No new GMP paths, platform-specific implementation
or independently owned FloatMP code.

**Gate:** keep `efc8293` as production
reference until an independently validated
algorithmic improvement appears. No speculative
production edits or changed benchmark inputs.
Only a trustworthy idle Apple ARM64 run at
20000 iterations / 31 samples can establish
baseline recovery. Flag widespread controls
regressions and stop for user feedback.

## G6: exact-residual truncated-limb division feasibility (18 October 2026)

**Outcome: reject for the original 128–1024-bit performance gate;
no production changes.** The standalone
`floatmp_exact_residual_short_division_probe.cpp` (research
artifact retained outside the repository) uses the
identity `A=q0*D+E` after truncating `t` low
base-2^64 limbs from both operands. Let
`A=Ah*B^t+Al`, `D=Dh*B^t+Dl`,
`(q0,rh)=divrem(Ah,Dh)`. Then reconstruct
`E=rh*B^t+Al-q0*Dl` with native limbs,
and recover an exact quotient and remainder:
for E>=0 add `floor(E/D)` to q0; for E<0
subtract `ceil((-E)/D)` from q0, with
the exact appropriately adjusted remainder.
All `A=QD+R`, `0<=R<D` invariants hold,
so existing exact rounding can be reused.
GMP is an isolated test oracle only.

**Verification.** 10000 deterministic random GMP
quotient/remainder comparisons on GCC -O3,
10000 on Clang -O3, and 20000 under Clang
ASan/UBSan (two cut policies per case): PASS.
All 64 benchmark-shaped rational and 64
significand-divisor inputs at each of 128,
256, 1024, 2048, 4096, 8192 bits agreed
exactly with the existing native divider
before timing. No claim is made of completed
public FloatMP tests for this prototype.

**Measurements** (standalone x86-64, medians of
7 samples x 5000, not Apple ARM64 FloatMP;
speedup = original fused limb divider / new
adaptive exact-residual divider):
at 1024 bits, rational construction
GCC **0.68x** / Clang **0.73x**;
significand division GCC **0.45x** /
Clang **0.42x**. All are significant
regressions and *not* attributable to
host CPU noise because comparisons were
repeated under both compilers and the
operation-specific pattern is consistent.
Sparse rational construction at 4096 bits
GCC **2.58x** / Clang **2.23x** and
8192 bits GCC **5.94x** / Clang **3.73x**.
This suggests a possible high-precision
sparse-data crossover, but does NOT
justify integration into FloatMP now.

Cutting the divisor below the p-bit target invalidates that small-error assumption. A faithful
certified-rounding implementation must carry its own proof and boundaries.

**Next technical priority.** To address
128–1024-bit dense significand division,
prototype the full GMP-style 3-by-2
preinverse quotient-digit estimator and
fused `submul` with benchmarked scratch
and conversion overhead. For precision
far above 1024, separately prototype
Harvey–Zimmermann/Mulders short division.
Avoid implementing the rejected low-limb
truncation in production. Keep the
original frozen 20000x31 ARM64 baseline
and CPU-noise sentinel gates unchanged.

## Architectural reset: independently implemented algorithms, not engines (18 October 2026)

**User constraint.** No integration or source-code copying from external multiprecision engines
(GMP/Arb/FLINT or equivalents) as replacements for FloatMP. Mathematical algorithms and published
techniques may be studied and independently implemented, subject to appropriate checks for any
patent or other applicable intellectual-property constraints. A software license attached to an
existing implementation must not be mistaken for a restriction on a mathematical idea, nor does
citing a paper authorize verbatim copying of its pseudocode or source. All FloatMP-specific
implementation remains inside its existing class and source files; no new engines or independently
owned helpers.

**Reject incremental search.** The 1024-bit FloatMP division baseline
gap still exceeds 3x after several standalone kernel trials. Small
(roughly 3-10 percent) or compiler-specific changes to quotient-digit
estimation, including the independently tried 3-by-2 preinverse
candidate, are not the acceptance target. Do not keep running tiny
GCC/Clang optimization comparisons when they cannot plausibly
recover the required full-operation baseline. No G7 arithmetic
production integration.

**Promising GENERAL-PURPOSE mathematics from published literature.** Fredrik Johansson, *Efficient
implementation of elementary functions in the medium-precision range*, ARITH 22 (2015),
https://arxiv.org/abs/1410.7176 , studies 53 through about 4096-bit exp, sin, cos, log and atan
using low-overhead *fixed-point* operations, functional-equation / table argument reduction and
Smith-style **rectangular splitting**, with multiple Taylor denominators combined into single-word
operations. This demonstrates a portable *algorithm family* worth independently investigating, not a
predicted gain for our existing atan which already has input-centered special cases and certified
bounds.

Rectangular splitting reduces the number of full-precision
multiplications needed for an N-term suitable series from
O(N) to O(sqrt(N)), exchanging them for cheaper
single-limb operations. For example, at a reduced
atan argument |x|<=1/16 and about 1024 output bits,
a direct alternating Taylor series may require
roughly 128 terms; rectangular splitting reduces
the order of magnitude of full multiplications,
although initialization, argument reduction,
tables, and rigorous error bounds must be counted.
The same mathematical core can serve atan, exp,
log via atanh, sin and cos. Larger precision may
justify **binary splitting and bit-burst** with
functional-equation argument decomposition,
while modern computer arithmetic provides
Karatsuba/Toom/reciprocal methods for big operands.
Source: Brent & Zimmermann, *Modern Computer
Arithmetic*, Cambridge 2010,
https://arxiv.org/abs/1004.4710 .
For bit-burst atan see
https://fredrikj.net/blog/2014/12/faster-high-precision-arctangents/ .

**Where FloatMP is today.** Its general `FloatMPTrigonometricDetail::small_atan` already computes an
outwardly certified fixed-point Taylor sum, but obtains limbs and operations through GMP `mpz_t`
objects and updates powers/terms successively. `Fraction` uses `mpq_t`, and the interval/refinement
wrappers are already mathematically rigorous. The major architectural candidate is a **single
native, size-adaptive fixed-point limb substrate** (multiplication, squaring, truncation, scaled
add/sub, single-limb scaling, exact outward error accounting) internal to FloatMP, plus a reusable
certified rectangular-splitting series evaluator. This targets multiple functions together instead
of individually patching division, atan and exp.

**Acceptance before production integration.** Derive fresh, independent formulas and error bounds;
prototype one representative general (not specially centered) atan/exp workload at 53/128/256/1024
bits, with full argument reduction + evaluation + round certification + allocation included. Only
integrate if improvement is **substantial and repeatable on full operations** while preserving
correctness; otherwise leave production code unchanged. Table contents, if introduced, must be
independently generated and certified, not copied. The existing mandatory 20,000-iteration /
31-sample idle-ARM64 baseline gate on construct_rational, div_nearest/down/up at 53/128/256/1024
bits remains in force before other GMP substitutions. If unaffected controls show significant
regressions, stop for user feedback before coding or committing.

## G8: independent, certified rectangular-splitting atan prototype (18 October 2026)

**Result: mathematically verified, but REJECTED for production.** An independent stand-alone C++20
implementation was constructed without copying or integrating a third-party multiprecision engine.
The candidate implements base-2^32 native unsigned integers, fixed-point intervals with outward
floor/ceiling arithmetic, and rectangular splitting for general `atan(x)` where `0 < |x| <= 1/2`.
GMP are used only inside an explicitly separate reference/test harness; they are not called by the
candidate algorithm. No FloatMP production code was changed.

**Certificate.** With `t=x^2`, `y=x^4`,
`P_N = sum(y^k/(4k+1))`, `M_N = sum(y^k/(4k+3))` for
`0<=k<N`,
`atan(x) = x*(P_N-t*M_N)+R` with
`0<=R<=x^(4N+1)/(4N+1)` for nonnegative x up to 1/2.
All fixed-point interval multiplications, scalar divisions
and subtractions round outward; `4N*r>=W+8`
for an integer `r>=1` satisfying `x<=2^-r` bounds
the omitted tail by one unit of the `W`-bit fixed-point
scale. At a requested precision and rounding mode, the
result is accepted only if both interval endpoints round
to the same significand/exponent; otherwise the working
precision doubles. Oddness handles negative arguments.
Rectangular grouping by roughly `sqrt(N)` reduces
full multiprecision interval multiplications from 544
to 54 at 1024 bits for input 1/3; scalar divisions
remain 540 per evaluation.

**Correctness:** 112 deterministic inputs (100 randomized fractions), 53/128/256/1024 bits, positive
and negative signs, all four rounding modes: **3584 certified and exactly matching independent exact
reference results**, with the native direct-series implementation independently agreeing. Clang
AddressSanitizer and UndefinedBehaviorSanitizer passed the same 3584 cases. Scope is restricted to
finite nonzero arguments of magnitude at most 1/2; this is not a FloatMP public test-suite
replacement.

**Paired cost, including input scaling, fixed-point
interval propagation, allocations, and certification.**
A stand-alone GCC -O3 x86-64 run used 31 interleaved
and order-rotated median samples of 32 calls per
candidate. At p=1024 and x=1/3:
native direct Taylor 1222.6 microseconds;
native rectangular splitting 339.5 microseconds;
a GMP fixed-point Taylor comparator mirroring the
existing `FloatMP::small_atan` recurrence 64.1
microseconds. At 53,128,256 bits for the same
argument, native rectangular vs existing-style
comparator was respectively 10.9/1.57,
18.6/2.87 and 33.9/5.86 microseconds.
For p=1024, x=1/2 it was 360.1/110.5
microseconds, while existing FloatMP additionally
has a centered cached atan(1/2) fast path.
The standalone GMP comparator is **not**
a built FloatMP end-to-end benchmark; no raw
timings here may be compared with the frozen
Apple ARM64 20000x31 performance baseline.

**Conclusion.** The 2-4x relative improvement
against our *own naive native direct-series kernel*
is misleading: this independently implemented
rectangular approach is roughly 3-7x slower
than the existing-style fixed-point comparator
at the precisions of interest. The bottleneck
is the unspecialized heap-allocated native
multiprecision limb substrate, not merely
the number of Taylor terms. Johansson's
large historical performance gains combine
argument-reduction tables, efficient low-level
integer multiplication and rectangular splitting;
rectangular splitting alone does not reproduce
those wins. Reject this production integration
and avoid further 5-10 percent micro-tuning.
A different, substantially more efficient common
native arithmetic architecture would need to
prove broad **actual FloatMP operation-level**
wins before any implementation attempt proceeds.

The source and detailed repeatable report were
delivered as conversation artifacts
`floatmp_rectangular_atan_prototype_20261018.cpp`
and `floatmp_rectangular_atan_report_20261018.md`;
no new production files are introduced. The
previous 20000x31 ARM64 gate for
construct_rational and the three division
rounding modes remains binding.

## Architecture-specific limb kernels: mandatory engineering contract
### Decision and scope (18 October 2026)

The user explicitly authorized separately tuned **ARM64/AArch64**
and **x86-64** implementations for the native multiprecision
substrate, with especially clear documentation. This supersedes
earlier implementation notes that prohibited CPU-specific
code; it **does not** authorize an external arithmetic engine
or weaken any correctness or performance requirement.

**Separation of layers.** Public FloatMP representation,
special values, signed exponent handling, exception behavior,
IEEE-directed rounding and exact-certification rules remain
architecture-independent. Only private low-level limb
operations may differ by ISA. Candidate operations include
full-width 64x64->128 multiplication, multiply-add/subtract
with incoming/outgoing carries, add-with-carry,
subtract-with-borrow, shifts, normalization, short/long
multiplication, squaring, and later division and
fixed-point interval operations. These are prospective
candidates, not implemented features.

**Portable reference.** Each optimized primitive MUST have
a portable C++20 implementation with specified operand
limb ordering, widths, integer overflow/wrap semantics,
carry/borrow outputs and normalized-result invariants.
Retain the portable implementation as an always-buildable,
directly testable baseline. An ARM64/x86 optimized kernel
must implement the **identical mathematical contract**,
including aliasing restrictions, zero lengths, exact
overlap behavior, scratch ownership, and error cases.
Never create two floating-point rounding specifications.

**ISA-specific exploration, not premature assumptions:**
- ARM64/AArch64: evaluate `MUL`/`UMULH` for the low/high
  halves of a 64x64 product and `ADCS`/`SBCS`
  where carrying arithmetic benefits. Verify exact
  instruction semantics and emitted assembly against
  authoritative ISA documentation before enabling.
- x86-64: evaluate baseline integer `MUL`/`ADC`/
  `SBB` and optional BMI2 `MULX` and ADX
  `ADCX`/`ADOX`. BMI2 and ADX are separate
  CPU capabilities and MUST NOT be assumed for
  generic x86-64 or based solely on CPU vendor/name.
- SIMD/NEON/AVX, inline assembly and compiler intrinsics
  are possible only where a real end-to-end advantage
  is demonstrated and the contract remains rigorous.
  Do not assume vectorization speeds carry-dependent
  arithmetic. Review compiler support and possible
  calling-convention constraints separately for
  GCC, Clang/AppleClang and MSVC.
- Other CPUs, unsupported compilers and unsupported
  feature combinations MUST select the portable path.

### Architecture dispatch and portability rules

**Document every supported feature and selection mechanism.**
Prefer compile-time dispatch where the target flags and ABI
guarantee the instructions are available. Optional x86-64
features require reliable feature detection or a
properly isolated feature-target build plus compatible
runtime selection; mere architecture detection is not
feature detection. If runtime selection is used, cache
the immutable decision rather than adding repeated
CPUID checks in inner loops. Do not introduce virtual
backend interfaces or per-scalar dynamic dispatch.
Provide a test-controllable way to force the portable
path and individual supported optimized paths.
No unsupported ISA instruction may execute on a
fallback CPU. Explain minimum supported macOS/Windows/
Linux configurations, compiler flags and link/build
constraints, and how unsupported targets behave.

**One shared arithmetic ownership layer.** Place reusable unsigned magnitudes, owning storage, limb
views, scratch, portable arithmetic and the optional ARM64/x86-64 primitives in the **internal
shared numeric core**, for eventual consumption by `Integer`, `Rational` and `FloatMP`. Such
genuinely generic code is **not FloatMP-specific**, and may use new internal source/header files
following Ariadne conventions. Do not create multiple private multiprecision engines. Keep
FloatMP-specific representation, IEEE rounding, dyadic interval certification and transcendental
algorithms inside `include/numeric/floatmp.hpp` and/or `src/floatmp.cpp`, within the existing
class/private implementation. Avoid the generic `Rational` canonicalization cost on FloatMP hot
paths. The current `mpz_t` owning significand remains until a separately validated migration
decision.

### REQUIRED per-kernel documentation record

Each architecture-specific kernel MUST have a
clear section **in this journal**, a matching
nearby source comment explaining assumptions,
and a concise table comparing it with the
portable reference. Record **all** of the following:

1. **Kernel identifier and use sites:** semantic
   contract, calls, exact inputs/outputs, little-
   endian *limb order* independent of byte order,
   limb width and edge cases.
2. **Architectures and features:** ARM64 or x86-64,
   baseline/optional instruction sets, required
   compiler versions if any, intrinsics or assembly,
   flags and runtime detection. Explain why every
   selected instruction is legal on the target.
3. **Proof obligations:** carry/borrow recurrence,
   maximum accumulator bounds, overflow behavior,
   exact quotient/remainder or product invariants,
   conditions for addback, rounding certification,
   permitted source/destination aliasing, scratch
   initialization and lifetime.
4. **Storage behavior:** temporary buffer layout,
   stack/heap ownership, alignment, maximum sizes,
   in-place cases, failure handling, thread safety,
   and exception guarantees.
5. **Dispatch:** exact selection predicate and
   fallback path, what happens on unsupported
   instruction sets and how to force each path
   in testing; no hidden performance switches
   based on benchmark operand identities.
6. **Correctness evidence:** independent arithmetic
   oracle, exhaustive small cases where feasible,
   randomized/adversarial carry/borrow and
   limb-boundary tests, every FloatMP rounding
   mode and pathological arguments, ASan/UBSan,
   relevant Windows/Linux/macOS CI configurations.
   Verify bit-identical results across paths.
7. **Performance evidence:** host CPU model,
   OS and compiler/version/flags, selected ISA
   path, warmed-up and otherwise controlled run,
   sample counts, absolute ns (not only ratios),
   setup/import/export/certification overhead,
   sizes and data distributions, portable-vs-
   optimized AND original frozen ARM64 baseline.
   Explain crossover thresholds and regressions
   rather than hiding weak cases in a geomean.
8. **Maintenance:** limitations, fallback
   guarantees, tests that fail when variants
   disagree, links to authoritative ISA/algorithm
   sources, journal section and commit that
   introduced the implementation. Do not copy
   external library source or instruction
   sequences blindly; independently derive
   and explain the implementation.

### Implementation sequence and acceptance gates

Build the common limb representation, allocation
and scratch-buffer discipline **first** and retain
a portable, provable arithmetic reference.
Implement/test one end-to-end meaningful
ARM64 and x86-64 kernel family, starting with
high-product + fused multiply/subtract and
small/medium multiplication. Only then assess
adaptive multiplication (e.g. Karatsuba) and
division/rounded fixed-point operations using
complete FloatMP workloads. Choose different
crossover thresholds per architecture **only if
documented and backed by repeatable measurements**.
Do not multiply code paths without substantial,
full-operation benefit.

The strict existing benchmark gate is unchanged: on an idle Apple ARM64 host, 20000 iterations, 31
samples, verify stable and untouched FloatMP controls before comparing **absolute** FloatMP median
ns for `construct_rational`, `div_nearest`, `div_down`, `div_up` at 53, 128, 256, 1024 bits to the
original baseline. Do not accept small improvements that leave the large baseline gap untouched.
Significant broad control regressions require STOP and user input before any further code changes.
No further GMP operation removal until that gate passes. Once the architecture-aware substrate is
validated, transcendental algorithms can reuse it without introducing a second multiprecision
engine.

**Documentation rule is a merge/commit gate:**
no ARM64/x86-64 optimized production code may
be published without updating this document
in the same change and supplying its complete
per-kernel record. The present commit changes
**documentation only**: no architecture-specific
implementation is claimed yet.

### Shared-core clarification (18 October 2026)

The user's new instruction explicitly requires that ARM64/x86-64
kernels and the common multiprecision storage be reusable for
replacing both `mpz_t` and `mpq_t`. The active architecture is

```text
             native unsigned arithmetic core
        (portable + ARM64/x86-64 limb implementations)
                   /       |       \
            Integer     Rational    FloatMP
            signed      exact       significand /
            integer     fraction    certified dyadics
```

`Rational` uses signed integers, exact numerator/denominator,
GCD and canonicalization; `FloatMP` uses the low-level
unsigned operations directly with its own exponent and
rounding rules. SIMD/assembly tuning does not alter
signed-integer division conventions, exact fraction
normalization or FloatMP rounding. This clarification
**supersedes** the earlier restriction confining all
primitive development to the FloatMP source pair.
That restriction continues to apply to
**FloatMP-specific** code only. The user has not
requested immediate production migration of
`Integer`/`Rational`; the initial performance
and correctness target remains FloatMP. Shared-core
changes update this journal and
`big_unsigned_design.md` in the same commit.

## G9: restore beginning-of-`remove-gmp` ratio division (18 October 2026)

**Decision.** Before implementing the jointly owned and architecture-optimized numeric limb
substrate, restore exactly the original wide-ratio/division execution path from
`9823a3b127712ee39e44b634dbaba49e50ea0054`, the `initial native arithmetic development` baseline
from which `remove-gmp` began. The source of truth is that historical `FloatMP::from_ratio`
function, not a rollback of the entire branch. `FloatMP::div` still calls `from_ratio` with positive
significands and sign metadata.

**Active division policy.** `denominator == 1` continues
to use the optimized in-place integer rounding.
For `precision <= 64` and sufficiently small numerator
and denominator (up to 64 bits), retain the
original stack-only `SmallUnsigned` divide-and-round
fast path. For all other nontrivial ratios, use the
historical signed-magnitude-aware **GMP
`mpz_tdiv_qr` quotient/remainder** path with exactly
the original magnitude classification, binary scaling,
nearest-even tie handling, directed rounding by sign,
and carry/exponent overflow handling. In particular,
`construct_rational` and all three division rounding
modes at 128/256/1024 bits now use the historical
wide GMP algorithm. 53-bit inputs may use either the
unchanged small fast path or GMP fallback according
to their actual magnitudes, as they did originally.

**Code scope and cleanup.** Replace only the `FloatMP::from_ratio` implementation with the
historical function, adapting `FloatMPSmallDivision::Unsigned` to the current nested private
`SmallUnsigned` spelling (the initial experimental header has already been removed on this branch).
Remove the now-unused FloatMP-private large `Unsigned`, `RoundedRatio`, `WideScratch`, native long
division and GMP import/export adapters and declarations, rather than leaving dead alternate
kernels. Existing public rounding tests exercising those operations remain active. The previous
experiments and their measurements are retained as historical journal entries, **not** descriptions
of current code.

**Next phase remains unchanged.** A generic shared
portable unsigned core with separately documented
and independently implemented ARM64/x86-64
specializations will eventually serve
`FloatMP`, `Integer`, and `Rational`.
The restored GMP division is temporary; this
commit makes **no claim of completed GMP removal**.

**Verification gate.** Check all GCC/Clang/ AppleClang/Windows jobs and numerical oracles, then
rebuild and measure the unchanged ARM64 20,000 x 31 suite. A previous reference report from the
beginning of the branch contained 1024-bit FloatMP median ns values `construct_rational=508.450`,
`div_nearest=292.404`, `div_down=255.475`, `div_up=260.046`. These are historical values, not
measurements of this rollback. If previously untouched or FloatMP controls regress materially, STOP
and request user review before further implementation.

## BigUnsigned B0 cross-reference (18 October 2026)

The common portable `BigUnsigned` class and first
`compare`/`add`/`sub`/shift methods have been added
in `include/numeric/big_unsigned.hpp` and
`src/big_unsigned.cpp` with independent CTest
and GMP test oracle. This is the shared
`Integer`/`Rational`/`FloatMP` substrate,
not an additional FloatMP-specific engine.
**No FloatMP code paths changed.** Its current
GMP wide-ratio division and the original
20,000x31 ARM64 performance acceptance gate
are unchanged; ARM64 and x86-64 optimized
kernels have **not** been implemented yet.
The authoritative storage and arithmetic
contracts for phase B0 are recorded in
`big_unsigned_design.md`.

### Approved conditional architecture files (18 October 2026)

The user approves, **when separate implementations
become warranted**, the exact filenames
`src/big_unsigned_arm64.cpp` and
`src/big_unsigned_x86-64.cpp`. The portable
reference stays in `src/big_unsigned.cpp`,
with the common `BigUnsigned` API in
`include/numeric/big_unsigned.hpp`.
Neither CPU-specific file is currently created.
Their eventual introduction requires the
full per-kernel documentation, independent
testing and meaningful end-to-end performance
evidence specified in the contract above.
The same generic kernels remain available
to `FloatMP`, `Integer` and `Rational`;
no parallel FloatMP-only engine is authorized.
This naming decision makes no functional change.

### B0 portability correction (18 October 2026)

The portable `BigUnsigned` inline-limb member
is renamed from `_inline` to `_inline_limbs`
to address MSVC 14.51 parsing failures.
Whitespace in the new files is brought closer
to Ariadne style. This is not a new arithmetic
algorithm or performance claim; see
`big_unsigned_design.md` for diagnostics.

### Shared BigUnsigned B1 multiply contract (18 October 2026)

Portable `BigUnsigned::mul`, `mul_low`, and `square` are available to the eventual FloatMP migration without linking external GMP in this shared arithmetic module. `mul_low` returns the exact low `k` 64-bit limbs, not an approximation or a rounded FloatMP result. `square` currently reuses `mul`. No FloatMP production code or frozen benchmark inputs have changed. The carry bound, independent GMP test oracle and B1 testing are documented in `big_unsigned_design.md`.

### BigUnsigned B2 low-level reusable buffers (18 October 2026)

The shared core now defines non-owning read-only/writable 64-bit limb views, per-instance reusable scratch, and `add_into`, `sub_into`, `mul_low_into` kernels for disjoint buffer inputs/outputs. `assign` supports self-referential limb subspans with canonical normalization. Scratch acquisitions invalidate earlier views and zero the acquired range. FloatMP code and its existing GMP wide division are unchanged; the detailed contracts and GMP-based tests live in `big_unsigned_design.md`. No ISA specializations are implemented in B2.


### BigUnsigned B3: optional x86-64 wide products (18 October 2026)

The shared unsigned limb layer adds full-product `mul_into` and explicitly callable portable `mul_into_portable`/`mul_low_into_portable` entry points. A separately compiled `src/big_unsigned_x86-64.cpp` may use baseline x86-64 wide multiplication (conditional GNU/Clang 128-bit unsigned type or MSVC `_umul128`), while `src/big_unsigned.cpp` retains the correct portable four-32x32 reference. Both compute the same exact schoolbook result, support modular low truncation, prohibit output/source overlap and allocate no workspace. No BMI2/ADX assumption or runtime ISA probing is introduced. The x86 code is compiled only for supported CPU/compiler pairs; other targets automatically use portable C++20. Explicit portable entry points make forced-path differential tests possible, without modifying FloatMP. No ARM64 kernel or FloatMP end-to-end improvement is claimed. Design proof, testing record, historic preallocated-kernel timings and validation gate are in `big_unsigned_design.md`.


### BigUnsigned B4 optional Comba multiplication experiment (18 October 2026)

Experimental `mul_low_into_comba`/`mul_into_comba` entry points expose a column-wise unsigned multiprecision multiplication kernel on x86-64; other architectures retain the portable schoolbook fallback. The ISA-specific source remains `src/big_unsigned_x86-64.cpp`, using baseline wide integer multiplication only, not BMI2/ADX. All three-word Comba accumulator/carry bounds, no-aliasing, exact low/full output contracts, no-allocation behavior, differential GMP checks and benchmark CLI are recorded in `big_unsigned_design.md`. The existing B3 selected production path, public `BigUnsigned::mul` and all FloatMP/GMP-wide operations are unchanged. Optional `--include-comba` measures the alternative only after the four frozen B3 benchmark modes; it is not evidence of any end-to-end FloatMP speedup. Full CI and comparable same-host performance evidence remain prerequisites before introducing any new dispatch threshold.


### BigUnsigned B5 forced fused-product diagnostic (18 October 2026)

The shared BigUnsigned arithmetic core now offers `mul_into_fused` and `mul_low_into_fused` as **experimental explicit-only** kernels on x86-64, for measuring a schoolbook inner step expressed as one exact unsigned 128-bit product-plus-destination-plus-carry. The bound `(2^64-1)^2+2(2^64-1)<2^128` guarantees mathematical exactness. GCC/Clang (including AppleClang) can compile the optional conditional `__int128` expression; MSVC x64 uses its existing B3 native kernel, and unsupported architectures use the portable C++20 reference. No new ISA extensions or changes to production dispatch, FloatMP's GMP wide division, operand pools, rounding contracts, or performance baselines. The optional `--include-fused` benchmark mode runs after the established four B3 modes and compares against GMP. Isolated GCC/Clang oracle and performance diagnostics show compiler-dependent results; detailed data and required acceptance gates are in `big_unsigned_design.md`.


### BigUnsigned B6 compiler-specific selected multiply (18 October 2026)

Following the B5 user-reported integrated Ubuntu results, the shared BigUnsigned selected production `mul_low_into` uses the exact fused 64x64->128 product-plus-accumulator kernel on **GCC x86-64 only**, with `NUMERIC_BIG_UNSIGNED_GCC_FUSED_MULTIPLY=ON` (default); setting the option `OFF` restores B3 selected schoolbook. Clang/AppleClang/MSVC x86-64 retain B3 selected, and ARM64/other platforms retain portable C++20. No runtime dispatch or nonbaseline x86 ISA assumption. Forced B3 entry points `mul_into_schoolbook`/`mul_low_into_schoolbook` and `--include-schoolbook` in the benchmark allow precise same-build comparisons; explicit Comba/fused tests remain. The immutable input/no-output-alias/full-or-low/zeroed-output/no-internal-allocation contract, exact carry bound and GMP differential oracle continue to apply. User-reported 1024-bit selected B3/fused preallocated medians were 323.861/205.060 ns, compared to 136.262 ns for direct GMP; **this is not an end-to-end FloatMP speedup**. No FloatMP production code, rounding or historical benchmark workload changed. Further gates and full numerical table live in `big_unsigned_design.md`.


### BigUnsigned B8 experimental portable Karatsuba (18 October 2026)

A separate portable C++20 `src/big_unsigned_karatsuba.cpp` provides an **explicit-only** Karatsuba full multiply with caller-owned output and caller-owned reusable scratch; it does not replace GCC x86-64 fused production schoolbook or change any FloatMP code. For `min(n,m)>8` limbs and both upper halves nonempty, split at `floor(max(n,m)/2)`, calculate z0/z2 directly into disjoint result slices and use scratch for two exact half-sums and the cross term `(a0+a1)(b0+b1)-z0-z2`. The scratch recurrence and bounds, no-aliasing/no-internal-allocation contracts, GMP differential tests and benchmark controls are in `big_unsigned_design.md`. The optional `--include-karatsuba` reports `prealloc_karatsuba`; isolated GCC/Clang probes found the implementation slower than fused schoolbook through 4096 bits and modestly faster near 8192 bits. No measured performance improvement for FloatMP, Integer or Rational may be inferred. No production selection threshold is enabled.


### B8.1: Karatsuba cutoff diagnostic (18 October 2026)

Integrated Ubuntu B8 results were slower than GCC fused schoolbook at 1024 through 8192 bits, with Karatsuba/selected ratios 1.680x, 1.576x, 1.413x and 1.079x. B8.1 adds opt-in recursion cutoff selection (minimum 8, unchanged default 8) and matching workspace sizing, plus --karatsuba-cutoff N with --include-karatsuba. The production selector and FloatMP remain unchanged. See big_unsigned_design.md for evidence and test gates.


### BigUnsigned B8.1 Ubuntu cutoff measurements (18 October 2026)

The complete user-run GCC x86-64 balanced-operand sweep of Karatsuba recursion cutoffs 8/16/32/64 found **32 limbs** to be the strongest of these candidates: 2629.425 ns versus selected fused 2971.200 ns at 4096 bits, and 8461.684 ns versus selected fused 12257.133 ns at 8192 bits, measured within the same respective runs. At 2048 bits cutoff 32 gave 815.782 versus selected fused 805.034 ns, so a practical crossover is not yet demonstrated below 4096 bits. The original fused production path stays selected, and no FloatMP performance claim or dispatch change follows. Full four-cutoff table, measurements, CI status and limitations are documented in `big_unsigned_design.md`.


### B9 ARM64 fused kernel experiment (18 October 2026)

ARM64 receives an explicit native fused `BigUnsigned::mul_into_fused` kernel, built in `src/big_unsigned_arm64.cpp` using baseline AArch64 multiply-high and fused 128-bit C++ arithmetic. The native ARM64 kernel is initially benchmark-only: `NUMERIC_BIG_UNSIGNED_ARM64_FUSED_MULTIPLY` defaults OFF until real macOS ARM64 benchmark evidence; ON explicitly selects it for production evaluation. Existing GMP differential multiplication tests exercise the native forced fused path, `--include-fused` is accepted on ARM64, x86-only candidates remain x86-only. GCC x86-64 production selection and FloatMP are unchanged. Details and validation conditions are in `big_unsigned_design.md`.


### B9 Apple Silicon ARM64 integrated measurement (18 October 2026)

The user measured the native ARM64 fused kernel with production dispatch still **portable** (CMake option OFF) and 20,000x31 original benchmarks. At 256/1024/2048 bits `prealloc_selected` took 26.977/349.917/1379.546 ns; explicit `prealloc_fused` took 16.592/180.819/802.565 ns (1.63x/1.94x/1.72x faster). GMP reused-output took 13.463/95.004/312.606 ns. The 128-bit GMP reused-output measurement appeared unusually high and merits rerun. This is a real user macOS integrated BigUnsigned measurement, **not** proof of FloatMP performance. The next experiment is a correctness-tested ARM64 CMake-option-ON build to measure actual selected owning behavior. See `big_unsigned_design.md` for full rows, caveats and gates. No ARM64 default or FloatMP code change yet.


### B9 ARM64 fused dispatch ON: measured owning gains (18 October 2026)

With `NUMERIC_BIG_UNSIGNED_ARM64_FUSED_MULTIPLY=ON`, the user verified that `selected kernel=fused` is reported on Apple Silicon, and that the owning public `new_selected` operation improves relative to the earlier OFF build: 256 bits 44.527 to 32.946 ns, 1024 bits 368.960 to 202.990 ns, 2048 bits 1396.992 to 836.858 ns. Forced/preallocated fused measured 16.592/180.544/802.896 ns at those sizes, and selected preallocated 16.600/180.769/805.240 ns, corroborating the dispatch. The 2048-bit owning GMP `new_mpz` remains faster (336.356 ns). This confirms a shared BigUnsigned improvement on Apple Silicon, **not** a FloatMP end-to-end speedup. macOS ARM64 CTest verification in the option-ON build is still pending; the ARM64 default remains OFF. The full five-size measurements and comparative limitations are in `big_unsigned_design.md`.


### B9.1: native ARM64 fused kernel is the default without a toggle (18 October 2026)

Following user-confirmed green macOS ARM64 project tests and integrated owning/preallocated speedups, the ARM64 fused BigUnsigned multiply becomes the unconditional native default on supported GNU/Clang/AppleClang builds. The original `NUMERIC_BIG_UNSIGNED_ARM64_FUSED_MULTIPLY` CMake option and `ARIADNE_BIG_UNSIGNED_ARM64_FUSED` selection macro are removed entirely. The historical B9 OFF/ON sections above are superseded, but the explicitly callable portable reference remains. x86-64 dispatch and FloatMP source code are unchanged; the shared BigUnsigned improvement does not establish a FloatMP end-to-end performance win.


### B10 ARM64 carry-chain candidate (18 October 2026)

BigUnsigned adds an experimental explicit carry-chain ARM64 kernel, exposed to the integrated benchmark with `--include-arm64-carry`, leaving selected fused ARM64 and FloatMP code unchanged. GMP oracle coverage extended; no production promotion or FloatMP speedup is claimed. Details in `big_unsigned_design.md`.


### B10.1: shared BigUnsigned source layout (18 October 2026)

Karatsuba (including recursion, workspaces and cutoff APIs) is moved into `src/big_unsigned.cpp`; the separate `src/big_unsigned_karatsuba.cpp` is removed from disk/build. Fused GCC/Clang `unsigned __int128` schoolbook code formerly duplicated in both x86-64 and ARM64 files is now implemented once in `big_unsigned.cpp`. Only genuinely architecture-specific kernels stay in `big_unsigned_x86-64.cpp` (B3/Comba, MSVC native fallback) and `big_unsigned_arm64.cpp` (explicit carry-chain assembly candidate). This refactor does not intentionally alter production kernel selection, Integer/Rational/FloatMP integration, tests or benchmark semantics; CI and native macOS rerun are still required and performance equivalence must be measured rather than assumed.


### B10.1 Apple Silicon ARM64 explicit carry results (18 October 2026)

In the user-run integrated benchmark following source-layout consolidation, the ARM64 carry-chain candidate (`--include-arm64-carry`) measured 154.744 ns at 1024 bits and 571.048 ns at 2048 bits, versus selected fused 182.898 ns and 806.990 ns within the same run (1.18x and 1.41x throughput improvement). Reused-result GMP measured 95.062/320.725 ns. The selected owning BigUnsigned path is still fused; these numbers do **not** measure the effect of switching the public owning path or FloatMP end-to-end performance. Native macOS differential CTest on B10.1 is pending; the ARM64 dispatch remains unchanged. The exact data and acceptance gate are in `big_unsigned_design.md`.


### Second B10.1 Apple Silicon carry benchmark (18 October 2026)

In the user-run 256/1024/2048/4096-bit integrated BigUnsigned benchmark, the explicit ARM64 carry kernel took 17.831/153.998/570.777/2263.667 ns versus fused selected 22.617/179.512/796.533/3673.671 ns in the same run. The 1024/2048-bit speedups were reproduced across two user runs; the 256-bit result varied, and 4096 bits newly showed a 1.62x throughput gain versus the currently selected fused kernel. GMP reused-destination at 4096 bits took 986.669 ns. These results do not imply FloatMP end-to-end speedup and do not yet justify dispatch promotion without a reported native macOS ARM64 GMP-oracle CTest. No FloatMP source or production dispatch was modified. See `big_unsigned_design.md` for the full measurements.


### B10.2: default ARM64 BigUnsigned multiplication selects explicit carry chain (18 October 2026)

Following two integrated Apple Silicon measurements and user-confirmed native GMP-differential `ctest` green in the prior build, the ARM64 selected BigUnsigned multiply now calls the existing architecture-specific `MUL/UMULH/ADDS/ADC` carry kernel. The shared `__int128` fused implementation and portable reference remain explicitly callable; no CMake flag or extra source file is introduced. x86-64 behavior and FloatMP code stay unchanged. A newly built ARM64 selected-path `ctest` and owning benchmark comparison remain pending; do not claim an end-to-end FloatMP speedup. See `big_unsigned_design.md`.


### B10.2 measured selected ARM64 carry in public owning BigUnsigned multiply (18 October 2026)

The user benchmarked a newly compiled B10.2 selected ARM64 carry build. Compared with the previous native ARM64 fused dispatch, owning `new_selected` at 1024 bits improved 202.990 to 172.594 ns (~1.18x) and at 2048 bits improved 836.858 to 605.933 ns (~1.38x); the 53/128/256-bit ownership times did not show clear changes. The new owning BigUnsigned/GMP ratios were 1.580x (1024) and 1.800x (2048) with matched result lifecycle. Forced and selected ARM64 carry matched at 256+ bits, supporting the dispatch; unusually different timings at 53/128 bits merit checking benchmark effects. User native macOS GMP differential CTest was green **before** the selected-kernel switch, with carry forced, but has not been reported anew after promotion. This is BigUnsigned-only benchmark evidence and does not demonstrate FloatMP end-to-end performance. Detailed measurements are in `big_unsigned_design.md`.


### B10.2 selected ARM64 carry validation closed (18 October 2026)

The user confirmed the updated **post-dispatch-change** macOS ARM64 `ctest --output-on-failure` fully green. GitHub Actions Unix/Windows/Coverage on the functional ARM64 carry default commit `d01c505` also completed successfully. These results close the previously pending validation gate for production BigUnsigned ARM64 selected carry. The earlier native owning BigUnsigned benchmark and remaining GMP gap are recorded in `big_unsigned_design.md`; no FloatMP end-to-end speedup is claimed.


### B11 x86-64 explicit carry-chain experiment (18 October 2026)

BigUnsigned adds a **non-production** x86-64 GNU/Clang `MULQ/ADDQ/ADCQ` schoolbook specialization in the existing architecture-specific source file, with a GMP-differential test and opt-in `--include-x86-64-carry` benchmark. MSVC keeps the native B3 fallback and no new file or CMake flag is introduced. GCC x86-64 selected fused, ARM64 selected carry and FloatMP code are unchanged. An isolated GCC/Clang x86-64 correctness check passed 1.5 million random/edge tuples; project-level CI and user Ubuntu integrated measurements are still pending. See `big_unsigned_design.md` for algorithm, constraints and acceptance criteria.


### B11.1 portable BigUnsigned fallback in dedicated backend source (18 October 2026)

Source layout now uses `big_unsigned_fallback.cpp` for the portable C++20 reference kernel; `big_unsigned_x86-64.cpp` and `big_unsigned_arm64.cpp` remain the sole architecture-specialized sources. `big_unsigned.cpp` retains common BigUnsigned methods, Karatsuba, public dispatch, and the unduplicated GCC/Clang `__int128` fused algorithm shared across native targets. The fallback translation unit is **always compiled** for GMP-differential control and benchmarking, while CMake selects at most one native architecture file. This is strictly organizational: selected x86-64 and ARM64 multiplication dispatch and FloatMP operations are unchanged, no algorithm-specific extra .cpp files or CMake flags. CI and host benchmarks must confirm regression-free behavior.


### B11 x86-64 integrated carry benchmark outcome (19 October 2026)

The user benchmarked the B11 opt-in x86-64 `MULQ/ADDQ/ADCQ` multiply against the selected GCC fused kernel on the same Ubuntu machine at 53/128/256/1024/2048/4096 bits (20,000 iterations, 31 samples). Explicit assembly was slower at five widths (the remaining 128-bit case effectively tied), including 939.067 vs 761.449 ns at 2048 bits (+23.3%) and 3156.871 vs 2975.414 ns at 4096 bits (+6.1%). Therefore keep GCC fused selected and explicit x86 carry experimental, without modifying FloatMP. Both the B11 experiment commit and B11.1 three-backend source split passed GitHub Unix/Windows/Coverage CI. Full measurements and caution about owning GMP comparisons are in `big_unsigned_design.md`.


### B12 experimental Karatsuba write optimization (19 October 2026)

The existing common-source opt-in Karatsuba kernel was adjusted to avoid redundant output clearing and high-word scanning on shifted cross-term accumulation. Exact arithmetic and public API contracts are unchanged, and new GMP-oracle tests exercise prefilled outputs, odd/asymmetric recursive splits, workspace sentinel guards and cutoffs 8/16/32/64/128. GCC x86-64 fused and native ARM64 carry remain the selected production kernels; FloatMP code and design are not modified. New B12 test/CI and integrated performance measurements remain pending. Full rationale and suggested crossover experiment are in `big_unsigned_design.md`.


### B12 Ubuntu integrated cutoff-32 Karatsuba results (19 October 2026)

The user's post-B12 balanced-operand x86-64 benchmark found opt-in preallocated Karatsuba with cutoff 32 faster than selected GCC fused at 2560/3072/3584/4096/8192 bits, but approximately tied at 2048. At 4096 bits Karatsuba measured 2582.760 ns vs fused 3023.645 ns (14.6% less time), and at 8192 bits 8264.658 vs 12387.829 ns (33.3% less time). CI (Unix, Windows, Coverage) for functional B12 commit `014eedd` passed. The opt-in Karatsuba benchmark excludes scratch allocation/sizing and does not model owning public `mul`; no default dispatch change or end-to-end FloatMP speedup can yet be justified. See `big_unsigned_design.md` for complete data and fairness qualification.


### B13 shared unsigned primitive benchmark (19 October 2026)

Introduced a benchmark-only `benchmark_big_unsigned_arithmetic` executable (no new arithmetic/backend source): add/sub with both preallocated and owning destinations, compare as nonallocating read-only, and two left/right shifts as owning operations, all against matching GMP lifetimes and independently checked exact results. Production `BigUnsigned`, `FloatMP`, `Integer` and ISA dispatch are unchanged. This prepares measurement before implementing the common unsigned division/remainder kernel. See `big_unsigned_design.md` for the benchmark contract and CLI; CI and native measurements pending.


### B14 single-limb division and fallback-source rule (19 October 2026)

The user clarified that generic arithmetic with **no native x86-64/ARM64 specialized counterpart** belongs in `src/big_unsigned.cpp`. Only portable alternatives to ISA-specialized algorithms belong in `big_unsigned_fallback.cpp`. Thus the pure C++20 unsigned single-limb quotient/remainder implementation and tests are in the common source; `big_unsigned_fallback.cpp` is unchanged. GMP differential tests cover 6000 cases, normalization and exceptions. A general multiprecision-divisor division is still needed before native Integer/Rational migration. Production multiplication dispatch and FloatMP remain unchanged.


### B14.1 Windows GMP 64-bit remainder oracle correction (19 October 2026)

The B14 Windows Release build succeeded, but the single-limb division
test compared a 64-bit native remainder against `mpz_get_ui`, whose
`unsigned long` result is only 32 bits on Windows x64. The test now
uses full-width `mpz_import` plus `mpz_cmp` and explicitly covers a
remainder above 32 bits; all existing randomized GMP-differential
checks remain unchanged. Production `BigUnsigned`, `FloatMP`,
architecture dispatch and backend source placement remain unchanged.
Windows and other CI results for this correction are pending. See
`big_unsigned_design.md` for the detailed B14.1 record.


### B15 multi-limb shared BigUnsigned division (19 October 2026)

Implemented exact owning and caller-buffer unsigned `divrem` in shared `src/big_unsigned.cpp`, using normalized radix-2^64 quotient-digit estimation with full-product correction, B14 single-limb delegation, and explicit scratch sizing. No change to selected architecture multiplication, portable ISA fallback or FloatMP. Six thousand GMP-differential project test cases and error/buffer regression checks are added. A standalone Linux prototype passed 90,000 GMP comparisons; Windows/Unix/Coverage CI for the integrated changes are pending. See `big_unsigned_design.md` B15 for detailed contracts and validation limits.


### B16 shared BigUnsigned GCD and decimal IO (19 October 2026)

B15.1 cross-platform CI was green. Shared `src/big_unsigned.cpp` gains Euclidean unsigned `gcd`, strict ASCII decimal parsing and canonical unsigned decimal formatting, using existing division and portable 32-bit half-product operations without GMP dependencies. No change to FloatMP, ISA dispatch or fallback source placement. An isolated warning-clean Clang harness passed 5000 limb-format GMP comparisons, 5000 decimal input GMP comparisons and 1100 GCD GMP comparisons. Project CTest and CI for B16 are pending. Consult `big_unsigned_design.md` for the contracts and migration sequencing.


### I17 isolated signed-magnitude Integer substrate (19 October 2026)

Following B16 CI green, the native `SignedInteger` class is added
as a separate shared-core consumer of `BigUnsigned`. It implements
canonical sign/magnitude, decimal conversions, signed arithmetic,
truncation-toward-zero divrem with dividend-sign remainder, powers,
shifts and checked 64-bit casts, and has its own GMP-differential
tests. Legacy `Integer::_mpz` and its GMP-dependent consumers remain
unchanged while integration is staged. See `integer_design.md`
for the migration boundaries; I17 CI is pending.


### I17.1 clarification: transient SignedInteger test stage (19 October 2026)

Keep I17 `SignedInteger` for cross-platform GMP-differential verification; do not revert it before transferring validated operations to the existing `Integer`. After the direct `Integer` storage and dependency migration, delete the temporary `SignedInteger` header, source, CTest target and dedicated test (migrating coverage into `test_integer.cpp`). The final architecture must expose only the existing `Integer` as the signed multiprecision type; `BigUnsigned` remains its GMP-free magnitude engine. See `integer_design.md` I17.1 for mandatory completion gates.


### I18 native Integer replacement without modifying FloatMP arithmetic (19 October 2026)

The existing `Integer` class has been refactored in place to canonical `BigUnsigned` magnitude plus
sign, removing its permanent GMP storage. `SignedInteger` stays only as temporary GMP-differential
verification and must be deleted once tests/benchmarks validate the migrated Integer. The
benchmark's signed quotient/remainder GMP control now uses truncation toward zero to match the
coherent Integer division identity. Integrated Unix/Windows/Coverage and benchmarks for I18 are not
yet verified. See `integer_design.md` I18 for implementation and testing details.


### B19 shared decimal throughput and Integer benchmark correction (19 October 2026)

I18 native ARM64 and x86-64 measurements showed `to_decimal` dominating total time. In the shared `BigUnsigned` decimal conversion only, divide each radix-`2^64` word by `10^9` through two 32-bit halves using portable 64-bit arithmetic, avoiding 64-step bitwise division. Preserve `BigUnsigned::divrem_limb` and general `divrem` unchanged. The Integer-vs-GMP benchmark now compares one native `cmp` against one GMP `mpz_cmp` and adds separate nontrivial signed quotient/remainder rows without changing the original workload. All new values are verified exactly against GMP outside timing. A standalone 800,000-case mathematical oracle passed, but integrated CI and performance outcomes are pending. 4096-bit measurement remains available, though the next developer runs can temporarily specify `--bits 53,128,256,1024,2048`. See big_unsigned_design.md B19.


### B19.2 BigUnsigned comparison access and benchmark count correction (19 October 2026)

Following B19.1 green cross-platform CI and ARM64/x86-64 user
benchmarks, the shared `BigUnsigned::compare` now chooses its
inline/heap limb views once and compares direct digits instead of
repeated `limb()` calls, retaining its exact value ordering and
`noexcept`. A 64-limb equal-high-prefix regression was added.
The benchmark's extra 32-pair division-input check was moved outside
the original 32-element loop so the reported number of distinct
inputs is accurate; all prior comparisons and timed operations
remain intact. No FloatMP algorithm or architecture-specific kernel
changes. Cross-platform CI and measured speedups pending; see
`big_unsigned_design.md` B19.2.


### B20 shared 128/64 quotient-digit acceleration (19 October 2026)

From the B19.2 ARM64/x86-64 six-size GMP-differential benchmarks,
nontrivial division is now the dominant common slowdown. B20
modifies the shared `BigUnsigned` 128/64 helper only: use plain
64-bit division for `high==0`; direct `unsigned __int128`
division for GCC/Clang; the MSVC x64 `_udiv128` intrinsic
with `<immintrin.h>`; and retain the pure C++20 bitwise
fallback elsewhere. The helper is confined to `namespace
Ariadne` and serves single-limb division and long-division
quotient estimation. Keep long division, Integer signed semantics,
FloatMP algorithms and the benchmark corpus unchanged. Add
focused GMP oracle boundaries for maximum quotients and all
64 divisor normalization shifts without removing prior cases.
An independent GCC/Clang isolated reference check passed
1,200,252 selected-vs-fallback cases on each compiler.
Integrated Unix/Windows/Coverage CI, native performance and
MSVC verification remain pending; consult `big_unsigned_design.md`.


### I21 removal of transient signed-magnitude migration scaffold (19 October 2026)

Following successful B20 cross-platform validation, the I17 temporary independent signed integer
type is retired. Its header, implementation and dedicated CTest executable are deleted, with their
respective CMake source/test registrations removed. The historical I17 2500-case GMP-differential
corpus, boundary and signed shift semantics are moved to the production `test_integer`, preserving
its I18 1700 independent cases. Signed shifts are checked using the shared native magnitude shifts
plus sign, and GMP; this does not add an `Integer` shift API or change FloatMP arithmetic. Project
cross-platform CI remains pending for I21; see `integer_design.md`.


### B22 recursive decimal formatting for large Integer magnitudes (19 October 2026)

Based on I21's cross-platform green CI and native ARM64/x86-64
benchmarks, optimize only `BigUnsigned::to_decimal` for large
magnitudes. Retain the existing portable two-64/32 radix-10^9
formatter up to 16 limbs; for larger values recursively divide
by balanced cached exact powers `10^(9*2^i)`, padding each
low-order decimal chunk to its fixed width. All helpers live
inside `namespace Ariadne`. The powers are local to one
conversion (no shared cache), and the recursion reuses shared
native `divrem`. Preserve `Integer` signed-magnitude,
the retired signed-class state, FloatMP and rational internals,
GMP boundary adapters, parsing and benchmark workloads.
Add 50 direct GMP-oracle power-of-ten and zero-run boundary
cases to `test_big_unsigned` without removing any existing
randomized validation. An isolated alternative Boost-based
algorithm passed 6058 GMP differential cases, but integrated
Unix/Windows/Coverage and native ARM64/x86-64 speedup evidence
remain pending. See `big_unsigned_design.md` B22.


### B23 single-output division after B22 (19 October 2026)

B23 makes `Integer::quot` and `Integer::rem` use new
single-output native `BigUnsigned` primitives backed by one
templated internal division core, while preserving the public
two-output `divrem_into` contract and the identical long-division
quotient-digit correction. Unrequested quotient/remainder object
allocation, final unnormalization or quotient stores are skipped
as appropriate; single-limb remainder avoids quotient storage.
No FloatMP, Rational, Dyadic, GMP adapter, arithmetic algorithm,
benchmark definition or B22 decimal-formatting change. Existing
GMP-randomized division tests are extended with single-output
comparisons and boundary checks. Cross-platform CI and measured
performance remain pending. Details: `big_unsigned_design.md`.


### B23.1 report label clarification (19 October 2026)

Rename original trivial Integer division benchmark results to
`quotient_trivial` and `remainder_trivial`; use the canonical
`quotient` and `remainder` for the additional meaningful
division workload previously suffixed `_nontrivial`. This alters
only reporting labels in `benchmark_exact_arithmetic_workload.hpp`,
not sample inputs, benchmark order, GMP verification, production
arithmetic or FloatMP. When comparing B23.1 with older reports,
map both old names to their new counterparts; see
`big_unsigned_design.md`. B23.1 CI remains pending.


### B24 decimal parsing with optional 128-bit accumulation (19 October 2026)

B24 introduces a wide-radix path only in native
`BigUnsigned::from_decimal` for decimal strings exceeding
309 characters on GCC/Clang targets with `unsigned __int128`.
Parse groups of up to 18 decimal digits and propagate full
64-bit limb carries with one exact 128-bit intermediate.
The prior portable 9-digit base converter, input validation,
and <=309-digit path are unchanged, with portable/MSVC
fallback for all sizes. It does not change decimal output,
signed Integer semantics, FloatMP/Rational/Dyadic algorithms,
GMP boundary bridges, or the integer benchmark workload.
Add 45 independent GMP oracle parsing boundaries and four
long malformed-input cases while retaining all existing tests.
An isolated GCC/Clang/GMP probe passed and suggested possible
large-input performance gains; integrated CI and native
two-host benchmarks are pending. See `big_unsigned_design.md`.


### B25 optional radix-10^18 leaf decimal output (19 October 2026)

The B25 change applies only to `BigUnsigned::to_decimal`:
on GCC/Clang with exact `unsigned __int128`, leaf values
of 9 or more 64-bit limbs use repeated 128-bit quotient and
remainder by the constant `10^18`, emitting 18-digit padded
blocks. The unmodified portable base-`10^9` implementation
remains for values of at most 8 limbs and on non-`__int128`
toolchains such as MSVC. B22 recursive split powers and cutoff,
B24 decimal parsing, GMP boundary adapters, Integer sign
semantics, Rational/Dyadic/FloatMP, and the benchmark corpus
are untouched. Add 50 direct GMP-oracle decimal formatting
checks across the 8/9-limb selector and large-number boundaries,
preserving all earlier test coverage. An isolated GMP-validated
x86 leaf-conversion probe suggested improvements but integrated
cross-platform CI and native ARM64/x86-64 benchmark results
are pending. See `big_unsigned_design.md` B25.


### B25.1 compiler-native ARM64 decimal-format selector, no CMake flags (19 October 2026)

B25 was beneficial for large `to_decimal` on ARM64, but the
radix-10^18 128-bit leaf division regressed substantially
on x86-64. B25.1 gates the B25 implementation using the
compiler predefined `__aarch64__` target macro plus
`__SIZEOF_INT128__` and GCC/Clang, retaining the B19
radix-10^9 path on x86-64, MSVC, other architectures
and small ARM64 values. This requires **no additions or
changes to CMake, flags or build definitions**. No
FloatMP/Rational/Dyadic, GMP adapter, parsing, recursive
decimal-split or benchmark behavior changes. Add 18
independent GMP-oracle radix-power boundary cases and
retain all preceding tests. Cross-platform CI and host
performance benchmarks for B25.1 remain pending;
see `big_unsigned_design.md`.


### B26 baseline x86-64 DIVQ for shared unsigned division (19 October 2026)

To address the measured x86-64 general quotient/remainder
slowdown relative to GMP, B26 specializes the internal
128/64 `divide_wide` helper in `src/big_unsigned.cpp`
for GNU/Clang x86-64 using a single baseline `divq`.
The quotient/remainder input/output registers and
hardware nonoverflow precondition are explicit. Keep
the 64-bit direct path, MSVC `_udiv128`, non-x86
`unsigned __int128` and portable fallback unchanged.
Preserve all arithmetic semantics, normalization,
allocation, correction logic, `FloatMP`, `Rational`,
`Dyadic`, decimal formatting/parsing, GMP bridges and
benchmark workloads. Do not alter CMake or build flags.
Add 2048 exact constrained 128/64 GMP-oracle cases
without removing existing division tests. A standalone
GCC/Clang/GMP checker passed 500072 cases against the
wide C++ implementation and checked an independent
GMP sample; GitHub CI and native performance measurements
for B26 remain pending. See the B26 entry in
`big_unsigned_design.md`.


### B27 fused long division and smaller scratch (19 October 2026)

The native multiprecision divider now calculates each
quotient digit by a single pass that multiplies the
normalized divisor by the estimated digit and subtracts
the resulting low limb from the working dividend,
propagating the high product plus borrow. A negative
result triggers decrement/add-back corrections (at most
two for normalized long division). This eliminates
the previously allocated per-digit product buffer and
reduces `divrem_scratch_limbs(n,m)` from
`n+2*m+2` to `n+m+1` for n>=m>=2.
The kernel uses GCC/Clang unsigned 128-bit products,
MSVC `_umul128` or a portable 32-bit half-product
fallback as appropriate, with no new CMake flags
or ISA requirements. Preserve the B26 x86-64 DIVQ
estimate, B23 selective outputs, all Integer semantics,
FloatMP/Rational/Dyadic, GMP adapters, and benchmark
operands. Add 2050 exact GMP-oracle regression fixtures
including two independent double-correction cases;
do not remove older cases. Three independent local
GMP stress configurations (GCC wide, GCC portable
and Clang wide), each with 256400 divisions, passed.
Integrated Unix/Windows/Coverage CI and native
two-host benchmarks remain pending. See B27 in
`big_unsigned_design.md`.

### B28 equal-leading-limb exact division shortcut (19 October 2026)

The shared `BigUnsigned` divider now has an exact fast path for
equal-length (at least two limbs), normalized operands with equal
leading limbs. Their quotient is mathematically 0 or 1; quotient-only
compares limbs, and remainder/joint modes use one subtraction with
borrow to obtain the exact result. B27's multiply-subtract divider,
other length cases, signed Integer behavior, FloatMP algorithms,
Rational/Dyadic, GMP adapters, selected outputs and B27 scratch
contract are unchanged. No architecture-specific instruction,
feature dispatch, CMake change or new API is introduced.
A standalone GMP differential stress probe passed 25,000 constrained
randomized cases for all output modes under the GCC/Clang paths,
including a Clang ASan/UBSan run. The production test suite gains
2048 additional equal-leading-limb GMP-oracle cases. The near-equal
subset is measurably faster on the isolated x86-64 GCC and Clang
microprobes, but production ARM64/x86-64 benchmark benefits remain
unverified, and full-mix timings can fluctuate. See B28 in
`big_unsigned_design.md`; GitHub CI/Codecov checks are deferred
at user request.

### B29 selected sparse-divisor multiply/subtract kernel (19 October 2026)

The reusable `BigUnsigned` normalized division now selects an
optional C++20 compile-time zero-limb specialization only for at
least eight divisor limbs, eight quotient digits, and at least half
zero limbs after normalization. Multiplication by a zero divisor
limb is replaced with an exactly equivalent carry/borrow update.
The dense B27 multiply-subtract kernel and B28 quotient-0/1
shortcut remain unchanged; all three output modes use the same
mathematical division. No extra platform or build requirements,
CMake modifications, ABI/API changes, or FloatMP/Rational/Dyadic
algorithm changes. A 32000-case standalone differential GMP stress
test passed both GCC and Clang ASan/UBSan variants; production
tests add 1024 targeted sparse/dense-mixed oracles without removing
previous fixtures. Isolated x86-64 GCC/Clang profiling indicates
a benefit for sparse half-width divisors; integrated ARM64/x86-64
results remain pending. See B29 in `big_unsigned_design.md`.

### B30 x86-64 DIVQ-based decimal output for shared BigUnsigned (19 October 2026)

B30 accelerates only the shared `BigUnsigned::to_decimal`
radix-10^18 leaf formatter on GNU/Clang x86-64, selecting it
for >=9 limbs using B26's preexisting 128/64 hardware `DIVQ`
helper, not B25's regression-prone compiler-generated
`unsigned __int128` division. The 128/64 precondition
follows from the decimal remainder being strictly below
10^18. B25.1 ARM64 wide formatting, B19 portable/MSVC
radix-10^9 formatting and the <=8-limb path remain
unchanged, as do recursive splitting, FloatMP algorithms,
Integer/Rational/Dyadic contracts, B29 division, GMP
adapters, benchmarks, compiler flags and CMake.
Standalone x86-64 GCC/Clang experiments (including
a recursive proxy with GMP internal splitting) indicate a
speedup, but integrated performance is **not** established.
A 30,000-case independent GMP differential formatter
stress test passed GCC and Clang ASan/UBSan; add 128
focused decimal GMP fixtures while preserving previous
tests. See B30 in `big_unsigned_design.md`.
GitHub CI and Codecov remain deferred by user request.

### B30.1 restore B29 x86-64 decimal conversion after measured regression (19 October 2026)

B30's official x86-64 native Integer benchmark disproved the
isolated GNU/Clang DIVQ-radix-10^18 win: 1024/2048/4096-bit
`to_decimal` regressed from B29's 2247.362/5736.002/14893.242 ns
to 3715.747/7599.686/18242.587 ns. Numerical verification
passed on both ARM64 and x86-64, and the unchanged ARM64
wide-radix path exhibited only small run-to-run differences.
Because 1024-bit decimal conversion is nonrecursive, the
x86-64 leaf change itself is sufficient to explain the
observed regression. B30.1 restores the entire B29
`src/big_unsigned.cpp` byte-for-byte, thereby restoring
radix-10^9 output on x86-64 while preserving B25.1 ARM64
radix-10^18 output, portable/MSVC compatibility, B27-B29
arithmetic, parsing, APIs and benchmarks. B30's 128 GMP
decimal regression cases are kept and their architecture
comment updated. No FloatMP algorithm or representation
changes. A new integrated B30.1 run is still needed;
the B29 performance data are historical, not new
measurements. See B30.1 in `big_unsigned_design.md`.
GitHub CI and Codecov are excluded by user request.

### B31 decimal leaf string rendering without temporary blocks (19 October 2026)

The shared `BigUnsigned` radix-10^9 leaf formatter
now pre-reserves its decimal blocks and assembles
the output into a single exactly sized string,
writing each lower nine-digit block backward as
four fixed-width base-100 digit pairs plus one
high digit from a constexpr 200-character table.
The most significant block retains variable width.
Arithmetic division by 1e9 is **unchanged**,
as are ARM64 B25.1 radix-10^18 leaves, B22
recursive splitting, B27-B29 division, GMP adapters,
all FloatMP algorithms and public numeric semantics.
A standalone 30000-case direct GMP differential
formatter test passed both GCC and Clang
ASan/UBSan; additional GMP fixtures target two-digit
zero padding and radix carry boundaries. GCC/Clang
isolated x86-64 leaf benchmarks favored the new
string assembly at <=16 limbs, but integrated
Integer and ARM64 effects remain unverified.
See B31 in `big_unsigned_design.md`.
GitHub CI and Codecov are not consulted by user request.

### B32 GCC-selected symmetric BigUnsigned square and pow cleanup (19 October 2026)

Only GCC x86-64 fused-multiply builds select a new
symmetric `BigUnsigned::square` at >=8 limbs,
computing unordered cross products once and
adding diagonal squares. No additional scratch
allocation is needed. All other configurations,
including ARM64, Clang and portable/MSVC,
retain their previously selected `square`
multiplication kernel. `Integer::pow` now copies
its first selected power instead of multiplying
by the accumulator one, preserving exact
arbitrary-exponent and signed semantics.
Neither `FloatMP` nor `Rational` algorithms,
GMP adapters, build options, ABI/APIs or
benchmark workload are changed. An independent
x86-64 arithmetic proxy passed large random,
saturated and sparse GMP-oracle squares under
GCC and Clang ASan/UBSan, with significant
isolated GCC kernel speedups for >=8 limbs.
Add targeted GMP differential squares and
130 signed Integer power cases. Integrated
B32 benchmark and repository suite execution
remain pending; consult B32 in
`big_unsigned_design.md`.
GitHub CI and Codecov are excluded by user request.

### I33 Integer alias-self multiplication uses existing B32 square (19 October 2026)

When the same Integer object is passed twice to
`Integer::mul`, a GCC x86-64 fused build with
at least eight magnitude limbs now dispatches to
B32's symmetric `BigUnsigned::square` rather than
generic `mul`. This is semantically valid for
ordinary `a*a` and `a*=a` expressions and does
not use value equality, benchmark-specific data,
or new public APIs. All distinct operands and all
ARM64 M2/M4, Clang, MSVC and portable configurations
retain their previous multiply path. Negative
self-products have canonical positive signs.
Add 144 deterministic GMP-oracle fixtures covering
aliases, equal-but-distinct copies, in-place squaring,
zeros and saturated/large magnitudes. All FloatMP
algorithms, shared BigUnsigned kernels, GMP adapters,
build definitions and official benchmark workloads
remain unchanged. An isolated x86-64 symmetric kernel
speedup is known, but I33's integrated `Integer::square`
benefit has **not yet been measured**. See I33 in
`integer_design.md`. GitHub CI and Codecov
remain unconsulted at user request.

### I34 alias-dispatch diagnosis without arithmetic changes (19 October 2026)

The official I33 x86-64 integrated benchmark measured large
`square` improvements via the B32 symmetric kernel, but
apparently slower generic `mul` for 53/128/256 bits.
Synthetic same-host GCC A/B probes did not reproduce a
stable gain from guard reordering or branch hints; the
measured incremental alias guard cost was generally about
0-1 ns. No algorithmic/ABI/API change is justified.
Add a separate production-linked GMP-verified executable,
`benchmark_integer_alias_dispatch`, comparing actual
public Integer multiplication on distinct, equal-but-
separate and identical objects against explicit generic
BigUnsigned multiplication and direct square controls.
Keep the established Integer/GMP benchmark and its corpus
unchanged. This auxiliary diagnostic has not yet been
compiled/executed against the repository; cross-platform
ARM64 Apple M2/M4 timing comparisons remain separate.
See I34 in `integer_design.md`. Neither
GitHub CI nor Codecov was consulted.

### I34.1 — Alias-dispatch diagnostic measurements (19 October 2026)

The I34 production-linked diagnostic ran on Apple ARM64
(`fused=false`) and GCC x86-64 (`fused=true`), with 20,000
iterations and 31 samples, and passed its exact GMP verification.
GCC x86-64 aliased `Integer` self-multiplication improved over
generic `BigUnsigned::mul` by 7.4% at 512 bits, 28.6% at
1024 bits, 37.8% at 2048 bits and 39.8% at 4096 bits.
Distinct x86-64 operands had native/reference gaps of about
1.5/2.2/2.0 ns at 53/128/256 bits; these gaps are not a
pure measure of alias-guard overhead. ARM64 paths were close.
**Decision:** retain the I33 selected alias optimization.
### B35 selective large owning Karatsuba on GCC x86-64 (19 October 2026)

For GCC x86-64 fused builds only, shared
`BigUnsigned::mul` now chooses the existing
GMP-independent Karatsuba implementation with
cutoff 32 when both operands have >=64 limbs
and their lengths are within 25% of the larger.
The output remains normally owned and normalized;
one private correctly sized scratch vector supports
the existing recursive kernel. All smaller or
unbalanced inputs, Apple ARM64 M2/M4, Clang,
MSVC/portable and fused-selector-OFF builds
retain I33's schoolbook behavior. B32/I33
symmetric square and aliased Integer multiplication,
`BigUnsigned::mul_into`, rational/FloatMP
algorithms, APIs, GMP adapters and the official
benchmark workload are unchanged.
An independent x86-64 GCC/Clang+sanitizer
8000-case GMP/fused differential check passed.
The isolated owning sparse 64-limb kernel improved
about 15.6%, but production performance remains
unmeasured. Add 448 focused GMP differential
pairs, including the 63/64 threshold and
unbalanced cases; see B35 in
`big_unsigned_design.md`. GitHub CI and
Codecov remain unconsulted by user request.

### B35.1 — Integrated B35 benchmark confirmation (19 October 2026)

The user's two x86-64 4096-bit integrated `Integer::mul`
measurements of 2752.212 and 2750.796 ns confirm approximately
10.3% improvement over I33, with exact numerical verification
passing. This is consistent with the BigUnsigned B35 measurements.
### B36 equal-length exact quotient-0/1 high-limb shortcut (19 October 2026)

The shared BigUnsigned long division extends the exact
B28 equal-high-limb fast path: for same-length canonical
values with `a.high<b.high`, return quotient zero and
remainder a; with `b.high<a.high<2*b.high`, return
quotient one and remainder a-b using one subtraction.
The comparison uses overflow-safe subtraction of
high limbs. Equal top limbs retain B28 behavior,
and every other case retains the existing
architecture-independent B27/B29 normalized division.
No Integer/Rational/FloatMP semantic change, ABI/API,
GMP adapter, scratch contract, benchmark workload or
architecture selection changes. A 70,000-case independent
big-integer check passed, and 1,280 focused
GMP-oracle cases for all quotient/remainder public
modes were added to production tests.
The integrated performance and suite outcomes
remain pending on the new commit. The user's
authorization now permits monitoring GitHub Actions
CI; note Codecov's external status separately.
See B36 in `big_unsigned_design.md`.

### B37 ARM64 dedicated symmetric square for Integer and pow (19 October 2026)

The shared GMP-independent BigUnsigned ARM64 kernel now
offers an exact symmetric square for >=8 limbs using
the same baseline MUL/UMULH/ADDS/ADC instructions as
the native selected carry-chain multiplier. Each
off-diagonal limb pair is multiplied once, doubled,
and combined with diagonal squares, reducing
wide products from n*n to n*(n+1)/2. No public API,
new architecture requirement, CMake option, shared
scratch or FloatMP algorithm changes are introduced.
On ARM64, identical-object `Integer::mul` can use
the square; distinct-but-equal values retain the
original generic multiply. In `Integer::pow`,
the existing internal `square(base)` uses the new
kernel without changing exponentiation semantics.
x86-64 and all other architectures keep their
old selection and benchmarking behavior.
An 8160-case local GMP/ASan/UBSan recurrence test
and AArch64 assembly cross-compilation passed.
Production tests add 1248 unsigned GMP fixtures
and 216 signed GMP power fixtures. Actual native
Apple M2 speedups and the full B37 CI run are
pending; see B37 in `big_unsigned_design.md`.

### B38 exact-zero ARM64 row elimination for generic multiplication/powers (19 October 2026)

Shared BigUnsigned's existing ARM64 carry-chain
schoolbook and B37 symmetric-square kernels now
skip outer rows whose limb equals zero, preserving
all nonzero-row MUL/UMULH/ADDS/ADC instructions,
carry math, output initialization, and diagonal
square accumulation. For signed `Integer::pow`,
this accelerates the **general** multiplication
and squaring operations with zero-limb runs;
no `pow3` specialization or API/ABI/FloatMP
algorithm change was introduced. x86-64,
Windows and non-ARM64 paths are untouched,
as are GMP oracles and the 14-operation
benchmark corpus.

Independent x86-64 C++ GMP differential probes
passed 16,000 truncated/full multiplication cases
and 16,000 ASan/UBSan symmetric-square cases.
The proxy's large sparse-operand speedups do not
establish an Apple M2 production speedup.
The production test suite adds 336 asymmetric/
dense/sparse GMP multiplication fixtures,
six low-width checks in both operand orders
for each, and 120 signed GMP power-three cases.
Actual CI and M2 integrated B38 measurements
remain outstanding; see B38 in
`big_unsigned_design.md`.

### B39 architecture-selective ARM64 dense/sparse multiplication dispatch (19 October 2026)

B39 retains the mathematically exact B38 zero-row
skip for sparse ARM64 powers and multiplications,
while restoring a compile-time branch-free
B37-like native schoolbook loop for sufficiently
dense rows. Dispatch scans active outer limbs at
most linearly with early exit, using a 1/8-row
zero-density threshold and preserving small
B38 inputs. The ARM64 symmetric square uses
the same dense/sparse specialization without
modifying the diagonal addition.

For dense balanced >=64-limb *owning* products
only, ARM64 may choose the pre-existing B8
Karatsuba algorithm with cutoff 32 and a private
scratch vector. GMP independence, all API and
preallocated-output contracts, signed-power
algorithms, x86-64 paths and the official
benchmark pool are unchanged. The B37/B38
M2 dense 4096-bit schoolbook regression
(2284.963 -> 2548.485 ns) and Karatsuba
preallocated advantage (1972.463 ns in B38)
motivate the dispatch but do not prove that
owning multiplication with allocation wins.
Add 380 GMP-oracle mixed-size and zero-density
threshold tests; native B39 benchmarks and
CI remain pending. See B39 in
`big_unsigned_design.md`.

### B40 reduce ARM64 adaptive kernel prescans under 64 limbs (19 October 2026)

B39's ARM64 prescan imposed noticeable cost
on dense 1024/2048-bit products and on the
32/33-limb base cases invoked by Karatsuba
with cutoff 32. B40 dispatches directly to
the B38 exact-zero-row native carry kernel
whenever either active outer rows or the
multiplier is below 64 limbs. At and
above 64x64 limbs the B39 density-adaptive
choice remains unchanged. The ARM64
symmetric square likewise uses B38's
sparse-aware variant directly up to 64
limbs (63 off-diagonal rows) instead of
scanning those rows twice. The B39
large balanced dense owning Karatsuba
gate remains unchanged. These choices
do not change Integer, pow, FloatMP,
GMP oracles, public APIs, scratch/output
contracts, x86-64 or benchmark workloads.

Add 288 GMP-oracle boundary/crossover
fixtures covering product order,
low-truncated multiplication, squares
and explicit cutoff-32 Karatsuba bases.
Full project CI and same-host M2
benchmark measurements remain pending;
see B40 in `big_unsigned_design.md`.

### I41 direct signed subtraction and high-prefix cancellation (19 October 2026)

I41 removes the temporary negated
`Integer` allocation/copy from
`Integer::sub(a,b)`: direct dispatch on
operand signs adds unsigned magnitudes
for differing signs, or subtracts the
smaller magnitude from the larger for
matching signs. The resulting signed
integer is canonical, including zero
and `x-=x`. Separately,
`BigUnsigned::sub` removes the equal
leading-limb prefix for same-width
operands before allocating and
subtracting the actual low result
range. This is exact for arbitrary
canonical unsigned magnitudes and
preserves underflow and public
`sub_into` contracts. In the official
Integer benchmark, half of signed
subtractions are actually magnitude
additions; the other half have
high-prefix cancellation, explaining
the optimization split.

No FloatMP, Rational, x86-64/ARM64
architecture selection, GMP boundary,
CMake setting, API/ABI or benchmark
corpus changes are introduced. An
independent 18,000-case GMP/ASan/UBSan
subtraction probe passed; production
regression additions comprise
1536 unsigned direction checks and
768 signed sign-pair GMP comparisons
with assignment/alias checks.
CI and native performance results are
pending; see I41 in
`integer_design.md`.

### I41.1 — Measured native subtraction speedups (19 October 2026)

The Apple M2 official 31-sample I41 benchmark measured 1024-, 2048-
and 4096-bit subtraction improvements of 71.156 -> 27.744 ns
(61.0%), 97.917 -> 44.462 ns (54.6%) and
159.254 -> 73.335 ns (54.0%), respectively.
The benchmark and exact subtraction semantics were unchanged.
### B42 decimal leaf formatting without temporary strings (19 October 2026)

B42 leaves the multiple precision arithmetic and recursive decimal conversion unchanged. On ARM64 only, the radix-10^18 leaf formatter now reserves quotient blocks, creates one exactly sized output string, and writes the leading block with `to_chars` and the other blocks as zero-padded digit pairs, eliminating individual `std::to_string` temporaries. The 128/64 wide division and all other platforms remain untouched; no workload or oracle alterations. A standalone 1800-case GMP/ASan/UBSan decimal verification passed. Add 208 production GMP decimal cases around the relevant boundary sizes. Full B42 CI and native timing results are pending. See the B42 entry in `big_unsigned_design.md`.

### B43 shared recursive decimal output accumulator (19 October 2026)

B43 retains the exact B22 decimal power selection and
quotient/remainder recursion, but no longer constructs and
concatenates separate high/low `std::string` objects at every
recursive node. A single output string is reserved once using
an integer-only upper bound based on bit length, and both
recursion branches append to it; inherited minimum widths
are propagated to preserve every required zero of the low
decimal partition, including nested zero remainders.
B42 ARM64 wide leaves and B31 x86-64 radix-10^9 leaves
are **unchanged**, so both architectures exercise the same
new shared assembly and their established optimized leaves.
FloatMP algorithms, GMP independence, arithmetic kernels,
division, API/ABI, CMake configuration, and the official
benchmark are unchanged. A standalone 880-case GMP-oracle
recursion probe passed Clang ASan/UBSan. The production
suite adds 80 explicit nested-padding GMP decimal cases.
No native M2 or x86 performance claim is made before
comparative benchmarks; see the B43 design journal.


### B44 independent decimal conversion stage benchmark (19 October 2026)

The standalone benchmark_integer_decimal_profile C++ diagnostic
measures the exact production to_decimal call and independent
same-input replays of power-table square, recursive divrem, leaf
conversion and append/zero-padding, on the official 32-input
GMP-verified Integer magnitude pool. It is registered as an
additional benchmark target. Existing 84-operation Integer/GMP
comparison, FloatMP algorithms, shared arithmetic, and CMake
architecture selection are unchanged. Stage results are explicitly
non-additive diagnostic proxies, not production call-stack
percentages. See B44 in big_unsigned_design.md. Native timings
are pending.


### B44.1 benchmark report honors standard logging options (19 October 2026)

The standalone `benchmark_integer_decimal_profile` had wired
`logging_command_line` (including `-t/--theme` and `-v/--verbosity`)
but mistakenly sent stage reports directly to `std::cout`.
B44.1 routes normal stage and verification output through
`LOGGING_PRINTLN` without touching the timings, production code,
official benchmark, workload, or GMP-oracle checks. The user-supplied
B44 stage measurements show leaf conversion is the largest replay at
2048 bits (1649.181 ns of a 2942.338 ns full conversion), whereas
recursive `divrem` is the largest at 4096 bits (4440.488 ns of
an 8236.562 ns full conversion). Replays are non-additive.
See the B44.1 record in `big_unsigned_design.md`.


### B45 exact whole-zero limb factoring in shared division (19 October 2026)

General BigUnsigned divrem detects k>=1 zero low divisor limbs
and divides canonical high views, reconstructing the discarded
low dividend limbs in the exact remainder. This preserves quotient,
remainder, scratch/output and aliasing contracts across all three
public division modes. It accelerates a possible source of cost
in B22's decimal-power division without modifying decimal recursion,
ISA selection, FloatMP algorithms, GMP independence, official
benchmarks or public APIs. Independent GMP regressions cover
arbitrary shifted divisors and B22 powers of ten. No native
performance claim is made until same-host measurements. See B45
in big_unsigned_design.md.


### B46 ARM64-only exact constant-divisor reciprocal in decimal leaves (19 October 2026)

The BigUnsigned wide radix-10^18 leaf formatter replaces its native
unsigned 128-bit constant quotient/remainder division with an exact
fixed reciprocal and at most one correction. This avoids compiler
__udivti3 calls on ARM64 Clang without changing the decimal radix,
B43 recursive splitting, B45 general division, portable/x86-64
leaf formatting, public interface, or FloatMP arithmetic. Correctness
is established for the recurrence by over 2.6 million independent
ASan/UBSan exact wide-division pairs and 9000 whole-formatter GMP
comparisons; integrated tests additionally check 352 GMP boundaries.
The user must still compare the untouched official benchmark and
standalone stage diagnostic on Apple M2 to establish performance.
See B46 in big_unsigned_design.md.


### B47 wide radix-10^18 decimal input at 32+ digits (19 October 2026)

The shared BigUnsigned::from_decimal previously chose its wide
unsigned-128 radix-10^18 input loop only above 309 digits, excluding
the official 1024-bit Integer construction workload (308 digits).
B47 enables that existing exact path at 32+ digits on GCC/Clang
targets supporting unsigned __int128, reserves a conservative
whole-limb output capacity once, and processes the first short
decimal group before repeated constant-radix 18-digit groups.
Other toolchains retain the portable 9-digit input path; all
targets preserve exact decimal parsing, sign handling, validation,
FloatMP semantics, and the unchanged Integer/GMP benchmarks.
8400 independent GMP/ASan/UBSan standalone checks passed, plus
181 new GMP parsing regressions included in production tests.
Native same-host speedups remain to be verified; see B47 in
big_unsigned_design.md.


### B48 ARM64 native 64-bit steps for small-divisor wide division (19 October 2026)

The common BigUnsigned::divide_wide helper uses two exact native
64-bit quotient/remainder steps on native GCC/Clang ARM64 when
0<high<divisor<=2^32-1, avoiding the compiler's unsigned-128
arithmetic runtime helper. This serves quotient, remainder and
divrem modes and leaves the existing x86-64 DIVQ, MSVC, larger
ARM64 divisors and fallback paths unchanged. GMP-differential
tests were extended by 896 shape/divisor cases, including the
official single-limb division shapes. No public API, FloatMP
algorithm, benchmark workload, or GMP production dependency is
changed. See B48 in big_unsigned_design.md. Same-host
performance measurements are pending.


### B49 ARM64 quotient-specific pre-inverted 32-bit divisor (20 October 2026)

For dividend lengths >=8 limbs, the existing BigUnsigned::divrem_limb_into
uses one precomputed exact floor(2^64/divisor) reciprocal to generate
each 64-bit quotient limb from two 32-bit half steps. Each estimate
needs at most one correction and avoids the repeated ARM64 UDIV of
B48 when 2<=divisor<=2^32-1. This changes quotient-producing
single-limb division only; remainder-only, larger divisors, x86-64,
Windows/MSVC, public arithmetic contracts, portable paths and
FloatMP algorithms are unchanged. GMP-differential production tests
were extended by 784 boundary/adversarial cases; the isolated
recurrence passed 1.2 million 128-bit checks and 5000 full
multi-limb GMP checks under Clang ASan/UBSan. All performance
comparisons must use the SAME Apple M4; earlier B42-B47 M2
timings cannot be directly compared with the M4 results.
See B49 in big_unsigned_design.md.


### B50 19-digit radix decimal-input parsing (20 October 2026)

The shared BigUnsigned::from_decimal wide Horner parser on
unsigned-128-capable Clang/GCC hosts now packs 19 digits rather
than 18 per 64-bit chunk. Since 10^19<2^64, the full
multiply-and-carry step remains exact in unsigned 128-bit.
This reduces passes while preserving B47's >=32-digit
selection, canonical magnitude, validation, signed Integer
handling, FloatMP semantics and the portable radix-10^9
fallback on MSVC/other toolchains. Independent GMP + ASan/UBSan
checks passed for 12000 adversarial/random strings, and 234
additional GMP parsing cases cover production boundaries.
The unchanged official benchmark must be rerun on the
same Apple M4 for a causal B49/B50 performance comparison;
no speedup is claimed before that measurement.
See B50 in big_unsigned_design.md.


### B51 x86-64 integer-decimal output campaign (20 October 2026)

Retarget the existing B46 exact radix-10^18 reciprocal output
formatter to x86-64 GCC/Clang for BigUnsigned leaves >8 limbs.
This revisits x86-64 10^18 output only because the earlier
B25/B30 DIVQ variant has since been replaced by multiplication
plus at most one exact remainder correction. Keep ARM64 behavior,
portable/MSVC 10^9 fallback, x86 multiplication and division
dispatch, GMP-free production and official benchmark unchanged.
288 new x86-focused GMP boundary tests were added. Isolated
GCC/Clang 17/14 x86-64 comparison favors the reciprocal version
but native integrated speedup is not yet established.
Follow-on x86 tuning must first compare existing mulq/adcq,
Comba, fused, Karatsuba and baseline kernels on the target
CPU/compiler. See B51 in big_unsigned_design.md.


### B52 native x86-64 GCC mixed 32-limb multiply dispatch (20 October 2026)

The existing x86 GNU MULQ/ADDQ/ADCQ full-product kernel is
selected only for 32x32-limb full products. This is supported
by the user's same-host benchmark showing 810.044 ns for
explicit carry-chain versus 954.267 ns for fused at 2048
bits (15.1% lower), but the same asm loses at 128/256/
1024/4096 bits; all those selectors remain unchanged.
This impacts general GMP-free BigUnsigned/Integer/FloatMP
products and Karatsuba's 32-limb leaves. No optional CPU ISA,
benchmarks or public contracts change; Clang/MSVC/ARM64 remain
unchanged. GMP differential tests add 288 operand pairs
covering 31/32/33-limb boundaries, zero/saturated/sparse
and randomized data, full/truncated/oversized destinations.
Integrated same-host B52 performance and CI remain pending.
B51 decimal formatting was confirmed on the user's x86 host
as 59.9%, 27.5% and 19.8% faster at 1024, 2048 and 4096
bits respectively (full 84-operation total_time 2.052x
to 1.842x). See B52 in big_unsigned_design.md.


### B53 ARM64 sparse multiplication lessons on x86-64 (20 October 2026)

B53 ports B38/B40's general sparse-row elimination
and adaptive dense/sparse template selection to the
GCC x86-64 fused multiplication and GNU/Clang
MULQ/ADDQ/ADCQ assembly kernels. Exact-zero outer
limbs skip whole schoolbook rows, retaining the
original mathematical result, with no public API,
extra allocation, optional CPU ISA, dependency or
FloatMP algorithm change. Products of >=64 active
outer limbs and >=64 multiplier limbs use a bounded
density prescan; smaller products select the zero-row
guard directly. B52's 32x32-limb assembly dispatch is
preserved. Clang default, Windows/MSVC, ARM64, and
portable behavior are unchanged. Standalone GCC,
Clang and Clang ASan/UBSan GMP checks passed 8000
full/truncated comparisons each; 384 integrated
GMP-oracle operand pairs with six destination
lengths exercise 31/32/33, 63/64/65 and sparse
threshold boundaries. On-target performance and CI
remain to be measured; compare B52/B53 on the same
x86-64 host, especially pow3 and dense-product
regressions. See big_unsigned_design.md B53.


### B54 transfer ARM64 square and Karatsuba density policy to x86-64 (20 October 2026)

On GCC x86-64 the B32 symmetric square now follows
ARM64 B38/B40 by skipping exact-zero off-diagonal
rows, with a branch-free dense template selected
by a B53-style prescan only for >64 limbs.
The owning B35 Karatsuba cutoff-32 selection now
follows B39 and requires both large, balanced
operands to have at most floor(size/8) zero limbs,
so sparse powers use B53's ordinary row-skipping
schoolbook rather than unnecessary Karatsuba
recursion. B52's special 32x32 assembly dispatch
is suspended in the B54 experiment because the
new sparse-aware fused kernel measured 801.142 ns
against carry ASM 858.091 ns on dense 2048-bit
inputs in the user's B53 x86 benchmark. The
dedicated ASM entrypoint remains accessible for
comparison. ARM64, Windows/MSVC, Clang's default
kernel, GMP-free production and all public
arithmetic/scratch contracts are unchanged.
A standalone square reproducer passed 13312 GMP
and B32-equivalence checks per build on GCC and
Clang ASan/UBSan; 1376 extra integrated GMP test
fixtures cover the selectors and carry boundaries.
User-host B54 performance and full CI are pending;
the official benchmark is unchanged. See B54 in
big_unsigned_design.md.


### B55 baseline x86-64 multiply/subtract fused division step (20 October 2026)

B55 selects a GMP-proved x86-64 GNU/Clang
MULQ/ADDQ/ADCQ/SUBQ/ADCQ digit-product subtraction
kernel for multi-limb integer denominators
with >=8 limbs, preserving the original
B27/29 fused arithmetic and sparse-normalized-
divisor semantics. Smaller denominator sizes,
ARM64, MSVC, other architectures and
BigUnsigned/FloatMP public APIs remain unchanged.
The B49 small-divisor reciprocal was evaluated
on AMD EPYC GCC/Clang but deliberately NOT enabled
on x86: native DIVQ was faster in independent
same-host tests. An isolated exact arithmetic
probe verified 32768 products/borrows against
GMP under GCC, Clang and Clang ASan/UBSan,
with 432 additional full division fixture pairs
added to production tests across 7/8/9,
16/32/64-limb divisor and 3 dividend sizes.
B54 on-target benchmark is the baseline;
B55 integrated x86 performance remains
pending, and all official benchmarks are unchanged.
See B55 in big_unsigned_design.md.


### B56 x86-64 division-case diagnostic (20 October 2026)

Two consecutive on-target B55 official GMP benchmark
runs reproduced 4096-bit quotient at 1103.046/1106.378
ns and 4096-bit remainder at 1114.359/1114.473 ns;
full-suite total_time/GMP 1.117x/1.115x.
No production Integer/FloatMP algorithm changes in B56.
New benchmark_big_unsigned_division_profile uses 12
deterministic divisor shapes, each with 32 independent
GMP-verified operand pairs, to separate 1-limb small/
wide, 2/8-limb short, quarter/half/long dense, half
sparse, near-equal quotient zero/one, low-zero shifted
divisor and power-of-two. It reports separate native
and GMP owning quot/rem/divrem and preallocated joint
divrem timings, with oracle verification before and
after timing. Original 84-case workload remains
untouched. Same-host diagnostic results and CI are
pending before any further x86 ISA or division change;
see big_unsigned_design.md B56.


### B57 x86-64 selective normalized pi1 and power-of-two division (20 October 2026)

The B56 category-resolved division profile
identified one-limb small and wide divisors as
costly on the user's GCC x86-64 host. B57
experiments with an exact normalized 64/64 pi1
reciprocal for quotient-producing
BigUnsigned::divrem_limb_into ONLY on GNU GCC
x86-64 when input has >=64 raw limbs; Clang,
MSVC, ARM64, short inputs and remainder-only
division retain their earlier paths. A single
B26 DIVQ precomputes the exact reciprocal,
avoiding an extra 128-bit runtime helper;
no BMI2/ADX required. Separately, division
by any exact power of two uses right shifts
and masks for one- or multi-limb divisors,
including remainder-only/joint outputs, on
ALL architectures without scratch allocation.
The official Integer/GMP workload is unchanged.
Standalone exact GMP checks passed 32768
one-limb quotient/remainder pairs under
GCC/Clang and 6534 power-of-two multi-limb
pairs under GCC plus Clang ASan/UBSan.
The production test suite extends these to
1440 + 2160 cases with size/contract guards.
On-target integrated performance remains
pending; use the B56 diagnostic and B55
official timing baseline to accept or revert.
See big_unsigned_design.md B57.


### B57.1 — Single-limb division results and tradeoffs (20 October 2026)

The B57 numerical GMP verification passed. The 4096-bit quotient
improved 1106.378 -> 707.983 ns versus B55, but aggregate
total_time/GMP worsened from 1.115x to 1.149x and unrelated decimal
construction timings increased. The B56 profile showed substantial
single-limb quotient and power-of-two remainder improvements, not
general remainder-only improvements. **Decision:** treat quotient
and remainder as distinct optimization targets.
### B58 diagnostic cutoff and recursive division costs (20 October 2026)

Production to_decimal and its 16-limb cutoff are unchanged.
B58 adds a separate internal benchmark-only cutoff-32 path
using production leaf formatting, square and divrem, plus
GMP-verified recursive split depth timings in the B44
diagnostic. The official 84-operation Integer/GMP workload,
production arithmetic, FloatMP and public APIs are unchanged.
Same-host CI, correctness and performance measurements are
still required before promoting any experiment. See integer journal B58.

### B59 measured x86 GCC decimal cutoff-32 selection (20 October 2026)

The user's B58 GMP-verified native x86-64 profile established
35.1% lower to_decimal latency at 2048 bits and 22.0% lower
at 4096 bits with a 32-limb instead of 16-limb leaf cutoff.
B59 promotes that cutoff only for GCC x86-64 with __int128.
ARM64, x86 Clang, MSVC and all other targets retain 16.
The two diagnostic cutoff implementations are consolidated
with production into one compile-time-templated formatter;
both 16 and 32 remain independently timed and GMP-verified.
Extra GMP-oracle tests cover 15/16/17, 31/32/33 and
63/64/65-limb boundaries. The official Integer/GMP benchmark,
FloatMP arithmetic and public APIs remain unchanged.
Integrated B59 performance and CI are pending; see integer journal.

### B60 x86-64 rem-only pi1 diagnostic after aggregate parity (20 October 2026)

B59 user-provided GMP-verified official 84-operation x86 benchmark
measured total_time/GMP 0.977x, crossing the aggregate parity
goal, though geomean remains 1.162x and division slower than
GMP. All B59 Unix/Windows/Coverage workflows passed. The
B59 profile confirmed the production cutoff-32 decimal
selection at 2048/4096 bits, with GMP PASS.

B60 is strictly diagnostic: add a separately named owning
single-limb remainder candidate to the B56 profiler on GCC
x86-64, using B57's exact normalized pi1 recurrence without
writing quotient digits. Compare to the existing owning rem()
and GMP mpz_tdiv_r on exactly the same 32 small/wide divisor
inputs, with independent GMP correctness checks. The original
production rem dispatch, Integer/FloatMP arithmetic, decimal
cutoff, public APIs, official 84-case benchmark and diagnostic
fixture generation remain unchanged. No B60 integrated
timings or CI verification yet; see integer journal B60.

### Integer benchmark acceptance criteria after B59 (20 October 2026)

The x86-64 campaign now requires every one of the six
53/128/256/1024/2048/4096-bit official Integer/GMP
total_time ratios to be strictly <1.000x AND the
worst of all 84 operation/size ratios to be <2.000x
in the same GMP-verified, unchanged official workload.
The global aggregate total (B59: 0.977x) is not sufficient
by itself. Current x86 failed total sizes are
53=1.295x, 128=1.493x, 256=1.423x, 1024=1.074x;
the 2048/4096-bit totals pass at 0.945x/0.922x.
The global worst is quotient 2048 bits at 3.319x.
ARM64 reference already satisfies worst<2x (1.944x)
but misses 4096-bit total<1x (1.018x). Do not
regress ARM64 while tuning x86. The 84-case GMP
oracle and inputs remain unchanged. These are targets
and user-reported baselines, not new performance results;
see the big_unsigned_design.md acceptance section.

### B60.1 correct diagnostic forward-declaration namespace (20 October 2026)

The B60 division-profile build on the user's x86-64 GCC host failed:
the candidate's declaration was nested in an anonymous namespace's
`Ariadne` instead of global `::Ariadne`, hiding `BigUnsigned` and
the candidate symbol. Move the declaration ahead of the anonymous
namespace; no numerical, GMP benchmark, production arithmetic or
FloatMP changes. The integrated build and timing require revalidation.

### B61 measured GCC x86-64 single-limb remainder pi1 promotion (20 October 2026)

B60.1 on-target division profiles compared identical GMP-verified
inputs and found rem-only normalized pi1 4.13-5.52x faster
than the existing DIVQ path for 1024/2048/4096-bit single-limb
small/wide divisors; diagnostic worst pi1/GMP was 1.206x.
B61 selects the same shared exact kernel in production only
for >=8-limb non-power-of-two rem-only division on GCC x86-64.
ARM64, Clang, Windows, quotient and joint division remain
unchanged. The benchmark preserves its 32-pair input corpus,
the rem_pi1 comparator, and a separate old rem_divq baseline.
GMP-oracle test coverage grows at 7/8/9, 63/64/65 and 128
limbs. The immutable 84-operation official benchmark and
FloatMP APIs/semantics remain unchanged. Verify CI and all
six per-size <1x/worst <2x acceptance gates before claiming
success. See integer journal B61.

### B62 single-limb quotient pi1 threshold diagnostic (20 October 2026)

B61 user-host GMP-verified official benchmark reports
ALL total_time/GMP=0.999x, worst=3.386x (2048-bit
quotient); 4096-bit remainder is now 1.968x after
rem-only pi1 selection. The 1024/2048-bit quotient
path still uses DIVQ below B57's 64-limb threshold.
B62 adds two caller-owned GMP-verified comparator rows
(pi1 versus DIVQ) for the original B56 32-pair
small/wide single-limb divisor categories. Full
quotients and remainders are checked against GMP,
with reusable output storage; it is deliberately not
an owning `quot()` comparison. No production dispatch,
FloatMP algorithms, APIs or original 84-case workloads
change. Integrated CI and on-target timings are still
pending; see integer journal B62.

### B63 GCC x86-64 quotient pi1 16-limb production threshold (20 October 2026)

B62's user-host independent GMP-verified preallocated
single-limb quotient comparisons measured pi1 3.33-4.85x
faster than DIVQ at 1024/2048/4096 bits. B63 promotes
the GCC x86-64 `BigUnsigned::divrem_limb_into`
normalized pi1 threshold from 64 to 16 input limbs,
without modifying the recurrence, B61 rem-only path,
power-of-two dispatch or other architectures. The official
integer division workload includes 16 of 32 single-limb
divisors, so the promotion can affect the official
quotient score but does not address all multi-limb cases.
Additional independent GMP checks cover 15/16/17,
31/32/33 and 63/64/65 input limb boundaries. The
unchanged B62 comparator keeps its exact old DIVQ
reference. Public APIs, FloatMP arithmetic, official
84-operation workload and numerical oracle are unchanged.
Integrated B63 CI and same-host official <1x per-size,
<2x worst performance gates remain to be verified.

### I64 short-width Integer power/square diagnostic (20 October 2026)

The B63 official GMP-verified x86-64 results pass both
acceptance limits at 1024 and 2048 bits, but 53/128/256
bit total-time ratios remain 1.434x/1.468x/1.423x.
Worst operation remains pow3 at 128 bits, 2.476x;
256-bit square is 2.087x and 4096-bit compare 2.067x.
I64 adds a standalone same-official-input diagnostic
for owning generic lazy-copy exponentiation, the
unchanged production pow(z,3), diagnostic direct-cube
chaining, production z*z and direct signed-magnitude
square, all checked against independent GMP power
and multiplication oracles (including exponents
0-9 as selected and signed/zero identity cases).
No production arithmetic, FloatMP semantics, public
APIs, original 84-case input pools or official
benchmark code is changed. User-host I64 benchmark
and integration/CI verification remain pending.
See integer_design.md I64.

### I65 ARM64 lessons: short square and MSB-first power diagnostics (20 October 2026)

ARM64 B37 triangular symmetric square, B38 sparse zero-row
elision and B39/B40 adaptive dense/sparse selection have
already been transferred to x86 GCC as B32/B53/B54;
both architectures use the symmetric square only for
>=8-limb owning inputs. User I64 GMP-verified owning
timings showed direct cube 12-43% faster than production
pow(z,3), while generic lazy exponentiation saves
only 3-10%. I65 therefore adds diagnostic generic
MSB-first exponentiation, which naturally produces
square(x)*x at exponent 3 with no cube-only special
case, and a forced 1..7-limb symmetric square
comparison on GCC x86-64. Both are independently
GMP-verified (including additional signed powers and
0..8-limb random/sparse/saturated square inputs).
No Integer, FloatMP or other production arithmetic,
dispatch, ABI, original 84-case workload or official
benchmark code changes. Same-host measurements/CI
are pending; see integer journal I65.

### I66 GCC x86-64 generic MSB-first Integer power (20 October 2026)

The user's I65 GMP-oracle benchmark measured a consistent
generic MSB-first signed pow(z,3) improvement of 8.0-34.5%
across 53/128/256/1024/2048/4096-bit inputs; direct cube
was faster still but is not a general exponentiation policy.
A forced short symmetric square produced only ~5.5% at
53 bits, negligible benefit at 128 and slight regression
at 256, so the existing >=8-limb square selection remains.
I66 selects the already oracle-verified generic MSB-first
pow only on GCC x86-64 fused builds and preserves the
old B32 schedule on ARM64, Clang/MSVC and other compilers.
The general Nat exponent works including 0, 1, sparse
bit patterns and sign parity, with 1080 additional
GMP-oracle combinations in integrated tests. No FloatMP
production or the official 84-case arithmetic benchmark
changes. Same-host full benchmark and CI remain necessary
to validate actual production improvements; consult
integer_design.md I66.

### I67 owning Integer versus primitive magnitude profile (20 October 2026)

I66's 84-case user-host x86 GCC benchmark passed the
independent GMP oracle and reported overall total
0.979x, worst pow3 at 128 bits 2.447x; every
53/128/256-bit total still exceeds 1x and
1024-bit total is 1.029x. Power improved relative
to B63, but unrelated construction/division
times drifted, so aggregate movement does not
establish an MSB-first regression. I67 introduces
a new standalone benchmark reusing exactly the
official integer and division input pools,
with owning GMP, owning signed Integer and
owning BigUnsigned magnitude-only controls
for construction, copy, compare, multiplication,
square, quotient, remainder, power3 and decimal
output. The unsigned core is independently
GMP-oracle-checked before/after timing, and
is a non-additive control rather than a precise
signed-wrapper attribution. No production
FloatMP/Integer arithmetic, original 84-case
inputs, test or API changes are included.
Run on the user's machine before selecting a
53/128/256-bit production optimization.

### I68 isolate signed decimal adapters and small owning arithmetic (20 October 2026)

I67's GMP-verified x86-64 53/128/256-bit results show
apparent integer/unsigned-core ratios of 1.395/1.250/1.146x
for decimal construction and 1.533/1.391/1.231x for
decimal output; unsigned is not an exact signed-wrapper
cost attribution. I68 extends the same standalone I67
diagnostic with GMP-verified equal-semantics owning
signed alternatives for String-based construction,
String-returning decimal output, nonaliased product
and self-alias square on exactly the existing signed
32-case official input pools. The original I67
unsigned-core reference, FloatMP/Integer production
arithmetic, source APIs and 84-operation official
benchmark remain unchanged. A/B measurements and
complete CI are pending. See integer journal I68.

### B69 evaluate ARM64 carry-chain lessons on short GCC x86-64 (20 October 2026)

The user's latest ARM64 GMP-verified official benchmark passes
all per-size <1x totals except 4096 bits (1.008x), with
global worst 1.805x. The I68 GCC x86 signed same-semantics
A/B finds 11-28% lower formatter time and 7-23% lower
signed decimal parser time at 53/128/256 bits, but
manual multiply and square signed wrappers rarely help.
B69 adds standalone 1..4-limb diagnostics comparing
existing forced x86 fused and x86 carry-chain
multiplication and square on matched official input
pairs, both preallocated kernel and fully owning signed
Integer results. All variants are independently GMP
verified on the unchanged 32-case pool and extra
short random/sparse/saturated/zero values. No production
Integer/FloatMP math, other architecture selectors,
official benchmark cases or public APIs change.
See big_unsigned_design.md B69. CI and on-target
B69 timing must be verified before any selector switch.

### I70 x86 fused production overhead diagnostic (20 October 2026)

B69 x86 GCC same-host GMP-verified short benchmarks found
forced fused faster than carry-chain in all 53/128/256
bit preallocated and owning signed comparisons, so
do not transfer the ARM64 carry selector to x86.
B69 forced fused signed owning was about 19-21%
faster than production despite both using the same
fused primitive; production crosses out-of-line
Integer/BigUnsigned functions and constructs output
differently. I70 extends the existing optional B69
profile with production-selected and forced fused
kernel/owning A/B rows and a noinline wrapper control
on exactly the original official GMP-verified 32-input
corpus and 300 extra short stress pairs. No Integer,
FloatMP, ABI, public headers, original 84-operation
benchmark or arithmetic production dispatch changes.
No speedup is claimed before I70 host measurements.
See integer_design.md I70.

### B71 same-library-TU owning short product diagnostics (20 October 2026)

The I70 user-host GMP-verified x86 benchmark again found
no consistent selected versus forced fused difference in
preallocated or owning arithmetic; the inline/noinline
whole-result controls incurred 6-10% call-hint overhead,
and the residual production/forced ownership difference
remains unresolved. B71 adds two diagnostic owning
BigUnsigned short-multiply functions physically
compiled in src/big_unsigned.cpp next to production mul():
one uses the selected kernel, one forces fused.
The same standalone profile compares them to production
owning multiplication, squared inputs and noinline
signed Integer wrappers. GMP-verifies the original
32 signed input pairs and additional 300 zero/dense/
sparse/random limb pairs before/after timing.
This is not a production dispatch or benchmark
workload change; FloatMP/Integer public arithmetic
and ARM64 native carry remain unchanged.
See big_unsigned_design.md B71. CI and user-host
B71 performance are pending.


### B72 GCC x86-64 short owning stack product selection (20 October 2026)

B71 on-target independent GMP-verified comparisons
showed same-library-TU stack selected multiplication
advantage of 5% at 53 bits, 2% at 128 bits and 7%
at 256 bits, with signed-owning gains up to 7.5%
for multiplication and 9.8% for quadrature at
256 bits. A GMP-verified eight-limb stack buffer
construction is now selected in owning production
BigUnsigned::mul only on GCC x86-64 and only for
nonzero operands of at most four 64-bit limbs each.
The previously chosen fused kernel is unchanged,
as are all ARM64/Clang/MSVC algorithms, large-input
Karatsuba selection and public APIs. Additional
1152 independent GMP-oracle short-boundary test
cases cover lengths 0..5 on both sides, zero,
saturation, sparse patterns, carries and aliases.
No original 84-case workload/weights, FloatMP
arithmetic, ABI or user-facing features change.
Native compilation/CI and official performance
must be measured before claiming a production win.
See big_unsigned_design.md B72.


### I73 shared decimal temporary storage and Integer result ownership (20 October 2026)

I73 removes temporary ownership in Integer/shared-core conversions:
move the formatter buffer into the existing String return value,
remove one private by-value signed-magnitude constructor move,
parse at most 77 digits into four inline result limbs, build longer
parses in the result's own vector, and use stack work/block buffers
for radix-10^9 leaves of at most eight limbs. The same existing
19-/9-digit parsing recurrences are instantiated for inline and heap
storage; radix thresholds, full input validation, recursive/wide
formatting, signed semantics, selected ISA multiplication/division
kernels and public object layouts remain unchanged. See I73 in
integer_design.md for bounds, lifetime and ownership details.
No new FloatMP algorithm, rounding path or GMP production dependency.

Local Apple M2 Ultra / AppleClang 21 Release warnings-as-errors:
20/20 CTest pass, including FloatMP tests; full Integer and BigUnsigned
Debug ASan/UBSan suites pass. The complete GCC 16.2 ARM64 BigUnsigned
suite passes. In the unchanged six-size 20000x31 Integer/GMP benchmark,
all 768 paired inputs and 2688 results verify. Repeated I73 ARM64
per-size totals are 0.404..0.441x / 0.685..0.687x / 0.816..0.817x /
0.847x / 1.001..1.002x / 0.994..0.995x. These do not certify the
x86-64 target; ARM64 2048 still misses <1x, and its decimal parsing
is about 7% slower than the single B72 reference run. No unmeasured
x86-64 improvement or unchanged FloatMP performance is claimed.

Both original FloatMP and Integer workloads/oracles are retained.
Native GCC x86-64 and MSVC CI, repeated x86-64 per-size totals <1x
and every worst <2x, and FloatMP native performance verification
remain required before treating the performance campaign as complete.

Forced-portable decimal ASan/UBSan validation (without __int128 or a
native backend) additionally passes 3923 independent GMP and malformed
input checks through 10000 decimal digits. The unchanged FloatMP
1000x11 benchmark at 53/128/256/1024 bits verifies all 256 paired
inputs and 3456 operation results. This is a numerical verification,
not a before/after FloatMP performance acceptance result.


### B74 short owning arithmetic and bounded generic powers (20 October 2026)

B74 follows the user's GMP-verified post-I73 x86-64 official run:
total/GMP 1.009/1.250/1.256/0.992/0.893/0.915x; worst
2.003/2.125/2.025/1.982/1.918/1.943x at the six Integer widths.
Only 53/128/256 still fail. Shared scalar add/cancelled subtraction
and <=4-limb owning quot/rem avoid generic result/workspace setup;
other short divisions retain the same selected kernel with four
output and nine scratch limbs. Low-level division contracts, joint
divrem, >4-limb division and ISA kernels remain unchanged.

New unsigned generic MSB-first power alternates two 17-limb local
buffers for conservative result bounds <=1024 bits and constructs
one final owning magnitude. The spare limb admits full kernel
products whose canonical high word vanishes; no exponent-three
specialization, approximation, global state or input mutation.
Larger powers retain owning MSB-first arithmetic. Only the existing
GCC x86-64 fused Integer path delegates to this engine; signed
ARM64/Clang/MSVC power schedules are unchanged. See B74 in the
Integer journal for bounds, ownership and exact dispatch contracts.

AppleClang 21 Release warnings-as-errors: 20/20 CTest pass.
Complete native Integer/BigUnsigned Debug ASan/UBSan and GCC 16.2
ARM64 BigUnsigned suites pass. Targeted actual power/division/
boundary tests also pass forced-portable ASan/UBSan without native
kernels or __int128. Two unchanged 20000x31 ARM64 Integer runs verify
all 768 paired inputs and 2688 results. Same-signed owning buffered
power profiling is GMP-verified before and after all measurements;
its 256-bit control improves from 90.904 to 56.292 ns locally,
without predicting x86-64 timings. ARM64 2048/4096 strict total
acceptance is not established; see absolute times/GMP drift in the
companion journal. No benchmark workload or numerical oracle changes.

Saved I73 and B74 libraries both pass the unchanged FloatMP 1000x11 53/128/256/1024 numerical check
(256 paired inputs, 3456 results). Neither run satisfies the existing short-width FloatMP
performance gates, and no performance acceptance or stable before/after nonregression is claimed. No
FloatMP arithmetic or rounding algorithm is changed. Native GCC x86-64/MSVC validation and repeated
six-size Integer totals <1x/every worst <2x remain required.


### I75 inline ownership and limb-adaptation definitions (20 October 2026)

The user's post-B74 x86-64 official run verifies all 768 paired
inputs and 2688 results. All 84 cases are below 2x (global worst
1.989x). Per-size totals are 0.750/1.091/1.120/0.942/0.854/0.900x;
128/256 still need 44.529/83.410 ns off their native sums.

I75 relocates unchanged small ownership/accessor bodies into the
BigUnsigned/Integer class headers: scalar/move/limb adapters and
signed result construction/copy/move/destruction. This gives callers
visibility to optimize transfers and temporary lifetimes; no ISA,
arithmetic, buffer/precision, object layout, rounding algorithm or
benchmark changes. It does not establish a particular cause for the
GCC overhead or guarantee compiler inlining. See the Integer journal
for exact scope and measured limits. Library and clients/benchmarks
must be rebuilt together; old precompiled shared-library symbol
compatibility is not promised for formerly out-of-line definitions.

AppleClang 21 Release warnings-as-errors: complete C++ everything
rebuild and 20/20 CTest pass; full Integer/BigUnsigned Debug ASan/UBSan,
GCC 16.2 ARM64 BigUnsigned and forced-portable targeted tests pass.
No existing test or oracle was modified. Two unchanged 20000x31
ARM64 Integer runs verify all inputs/results; local native sums
improve at 128/256, but do not predict x86 target timings. ARM64
4096 totals are 1.001/1.005x, so its strict gate remains unproven.

Matching saved B74 and rebuilt I75 FloatMP clients/libraries both
pass the unchanged 1000x11 53/128/256/1024 numerical check (256
paired inputs, 3456 results). I75 total/worst are 1.513/2.764x,
1.070/2.620x, 0.588/2.047x, 0.246/1.719x, compared with B74
1.600/4.317x, 1.021/2.975x, 0.586/2.071x, 0.254/1.865x.
These mixed single-run timings do not establish FloatMP performance
acceptance; its existing short-width limits remain unmet. Native
GCC x86-64 and MSVC validation and the six strict Integer per-size
<1x totals/every case <2x remain pending.


### R1 — native finite and extended Rational (20 October 2026)

The user accepted Integer as complete after the I75 x86-64 run:
per-size total/worst ratios at 53/128/256/1024/2048/4096 bits were
0.535/1.296, 0.898/1.555, 0.987/1.597, 0.951/1.928,
0.887/1.881 and 0.914/1.930x. Numerical verification passed
768 paired inputs and 2688 results. R1 starts the explicitly requested
Rational migration on remove-gmp; Integer and BigUnsigned are unchanged.

**Representation and invariants.** Rational now privately owns an Integer
numerator, a BigUnsigned denominator and an explicit finite/positive
infinity/negative infinity/NaN kind. Every finite value is reduced, its
denominator is positive and zero is 0/1. Special accessors retain the
mathematically useful 0/0 or +/-1/0 conventions, but classification uses
the explicit kind, never a GMP field. Public _mpq, get_mpq(), the mpq_t
constructor and the unrelated raw-mpz stream helper are removed.
This changes source interfaces for GMP-specific clients and the binary
layout; rebuild the library and all clients together. Ordinary rational
constructors, arithmetic, numerator/denominator accessors, streams and
number/Python integration retain their mathematical interfaces. Builtin
unsigned construction now uses Integer directly, including UINT64_MAX.

**Finite arithmetic.** Addition/subtraction first computes g=gcd(b,d)
for a/b and c/d, forms n=a*(d/g)+/-c*(b/g), and reduces only by
h=gcd(abs(n),g). The denominator is (b/g)*(d/h); no other common
factor can remain because both inputs were reduced. Multiplication
cancels gcd(abs(a),d) and gcd(abs(c),b) before either product; division
cancels numerator and denominator pairs before multiplying and handles
the resulting sign explicitly. Same-object multiplication and sqr use
squares of the already-coprime components. Halving cancels a factor of
two from the numerator or shifts the denominator. Reciprocal exchanges
coprime magnitudes. A private Reduced constructor is used only where
these operations prove coprimality; it still canonicalizes zero.
Powers use shared unsigned powering without repeated fraction gcds;
negative exponents, including Int minimum, do not negate an unrepresentable
signed minimum. Exact fma is implemented as exact multiply then add.
Comparisons use canonical equality or exact cross-products. Floor, ceil
and half-away-from-zero round share one unsigned quotient/remainder.

**Extended semantics and explicit decisions.** Existing ExtendedOperations continues to dispatch
finite versus special arithmetic, comparisons, min/max, sign, abs and reciprocal. NaN remains
unequal to itself and named cmp returns INCOMPARABLE. No Rational signed zero is introduced. Finite
division by zero is explicitly defined as signed infinity for nonzero numerators and NaN for 0/0;
reciprocal zero is positive infinity. These cases no longer call GMP on an invalid denominator.
Decimal text accepts signed integers or n/d, ignoring ASCII whitespace, and raises runtime_error on
malformed input; textual denominator zero has the same explicit extended meaning as the integer-pair
constructor. Equal infinities in Rational/ExactDouble comparisons now compare equal rather than
taking the old unconditional less/greater branch; NaN remains incomparable.

**Exact binary64 conversion.** ExactDouble import decomposes a finite binary64 into an integer
significand and power of two and cancels trailing zero bits. get_d computes the binary exponent with
exact comparisons, then truncates an exact scaled integer quotient to at most 53 bits. Subnormal
spacing is 2^-1074; overflow yields signed infinity. Underflow returns +0, including negative tiny
fractions, matching the old GMP conversion rather than introducing an observable negative zero.
Results are independent of the active host rounding mode. No GMP or floating approximation is used
to decide rounding. The public rational header passes an include-only compilation without GMP
headers, and its arithmetic object has no undefined GMP symbols.

It is never a Rational member, arithmetic backend or cache. Export rejects nonfinite values rather
than passing denominator zero to GMP. FloatMP's Rational conversion imports its significand through
the existing Integer boundary and uses native shifts and normalization; Rational-to-MP and MP
decimal formatting retain explicit transitional GMP exports. FloatMP's internal GMP significand,
Fraction class and fixed-point arithmetic remain separate future migration work. The production
library as a whole therefore still links GMP: R1 does not claim complete link independence. There
are no remaining _mpq/get_mpq call sites in numeric sources, public headers, tests, Python or
benchmark callers. Direct GMP test/benchmark oracles and FloatMP's independent internal mpq
operations are retained.

**Verification and measurements.** After the R1a test-only corrections
documented below, the complete AppleClang 21 Release warnings-as-errors
everything build and all 20 C++ CTest suites pass on
Apple M2 Ultra, macOS 26.6.2. New TestRational cases cover fixed independent
expected fractions, large cancellation, zero/special cases, parsing,
copy/move/self-aliasing, signed minimum exponents, 2000 deterministic
binary64 round trips, 1200 independent random GMP-oracle pairs up to
17 limbs, canonical result gcd/sign checks, floor/ceil and bit-exact
binary64 differential checks at normal/subnormal/overflow boundaries
under all four host rounding modes. Integer, BigUnsigned, Rational,
Float and FloatRounding Debug ASan/UBSan suites pass (5/5).
GCC 16.2 ARM64 passes the native Rational/Integer/BigUnsigned suites
with normal project warnings-as-errors. A complete default GCC build
encountered -Wdisabled-optimization in the existing very large
TestFloat/TestFloatRounding template functions; full-build validation
passes everything and all 20 CTest suites with the larger local GCC
--param=max-gcse-memory=1000000 budget, without changing project CMake
rules or suppressing warnings. Native x86-64 and MSVC are not
available on this host and are not claimed as tested.

The unchanged six-size Rational benchmark (20000 iterations, 31 samples)
passes 384 paired inputs and 2880 operation results. Initial ARM64
per-size total/worst ratios are 1.198/2.211, 1.203/5.643,
2.562/3.567, 2.005/3.066, 1.351/3.435, 0.991/3.890x.
These measurements overlapped compiler/test activity and are diagnostic
only, not performance acceptance or an x86-64 prediction. Rational normalization/GCD, comparison and division
remain optimization work. No fixture, operation weight, GMP oracle,
timing barrier or compiler/ISA selector was changed.

Both saved I75 and rebuilt R1 FloatMP benchmarks pass the unchanged
1000x11 numerical check (256 inputs, 3456 results). Initial reference
versus candidate total/worst ratios at 53/128/256/1024 bits are
1.759/3.953 -> 1.694/4.063, 1.067/2.859 -> 1.068/2.750,
0.600/2.079 -> 0.581/2.140, 0.245/1.628 -> 0.250/1.735x.
These single runs do not establish performance acceptance or blanket
nonregression; the existing short-width MP gates are still unmet.
No FloatMP arithmetic, precision or rounding algorithm was changed.

Rebuild library and clients, then measure native x86-64 from the build directory:
  cmake --build . --parallel --target benchmark_compare_rational_backends
  ./benchmarks/benchmark_compare_rational_backends -t dark --bits 53,128,256,1024,2048,4096 --iterations 20000 --samples 31


### R1a — compile the complete native Rational regression suite (20 October 2026)

Rename the local and explicitly cast the temporary boundary expression to void. No Rational
arithmetic, representation, exception expectation or oracle changes. Earlier incremental CTest
output had used the previous executable after a failed rebuild; it is superseded by the following
validation, which checks a successful build exit before starting CTest.

AppleClang 21 Release warnings-as-errors everything including Python
bindings succeeds; all 21 CTest entries pass (20 C++ suites plus the
Python numeric suite with Python 3.14.7). GCC 16.2 ARM64 everything with
the documented local optimization-memory budget succeeds and all 20 C++
suites pass. Rebuilt Debug ASan/UBSan Rational/Integer/BigUnsigned/Float/
FloatRounding suites pass (5/5), including the corrected new tests.
Native x86-64 and MSVC still require remote CI/runtime confirmation.


### R1b — retain division alias coverage on Clang 16 (20 October 2026)

Clang 16 rejects the intentional destination/=destination test under
-Wself-assign-overloaded. Use the existing reference alias as the right
operand, preserving exactly the same object-aliasing case and expected
value without suppressing any warning. AppleClang 21 rebuild and the
complete Rational suite pass. The previous R1a CI already passed macOS
Release/Coverage, Ubuntu GCC 13 x86-64 Release/Coverage and Windows 2025
Release; Clang 16 Release/ThreadSanitizer requires this test spelling fix.
The optional local Clang 15 syntax experiment could not compile against
the installed newer macOS SDK/libc++ combination and is not validation.
Rational arithmetic and Integer/BigUnsigned remain unchanged.

The separate Codecov status thresholds already failed on I75 (project
92.96%, patch 92.56%, target 99.20%). R1a reports project 92.94% and
patch 93.07%; workflow Coverage success is not Codecov gate acceptance.

### R21 shared GCD implementation contract (21 October 2026)

The paired `rational_design.md` R21 entry specifies a bounded, borrowed-view Euclidean GCD
using disjoint stack buffers and the existing remainder-only shared division kernel. It changes no
FloatMP algorithm, rounding contract, ISA requirement or kernel selector. Inputs beyond 128 limbs
retain the unlimited owning path. AppleClang 21 Release on macOS 26.6.2 ARM64 passes all 20 C++
suites; Debug ASan/UBSan passes the five Integer/BigUnsigned/Rational/Float/ FloatRounding suites.
The unchanged native FloatMP 1,000x11 comparison passes 256 paired inputs and 3,456 exact results
for both R20 and R21. These single sequential runs do not establish a blanket speedup; the existing
short-width deficits remain. No FloatMP arithmetic changed. R21's Rational conversion through the
shared native GCD can benefit, including FloatMP-to-Rational conversion. Native x86-64/MSVC and
remote CI validation remain pending at publication. Full contracts, absolute Rational timings and
regression coverage are recorded in the paired R21 entry.

### R22 shared exact scalar quotient contract (21 October 2026)

The paired rational_design.md R22 entry specifies an exact single-limb quotient using a
modular inverse, disjoint caller storage, unsigned carry proofs and existing compiler-wide/portable
products. There is no new ISA requirement, FloatMP rounding change or arithmetic backend. Rational
conversions can use the primitive when a GCD proves exact divisibility. The implementation passes
AppleClang 21 Release (20/20 C++ suites), Debug ASan/UBSan (5/5), GCC 16.2 ARM64 (3/3), and the new
exact kernel's 2,048-case portable-wide-product differential check. The unchanged 1,000x11 FloatMP
benchmark passes 256 paired inputs and 3,456 exact results. Final ARM64 R22 total/worst ratios at
53/128/256/ 1024 are 1.654/3.431, 1.079/2.697, .593/2.069, .247/1.611. No universal
speedup/nonregression or short-width gate acceptance is claimed. R22's complete Rational
measurements and exact-division proofs are in the paired journal. Remote CI and native x86-64
measurements remain pending at publication.

### R23 shared product accumulation and Rational result ownership (21 October 2026)

The paired rational_design.md R23 entry specifies the new
unsigned accumulate_product_into primitive, disjoint accumulator
contract, exact overflow/borrow recurrence, and compiler-wide/MSVC/
portable fallback products. Existing FloatMP arithmetic, ISA selection
and rounding are unchanged. Rational uses this to fuse bounded signed
cross sums in one buffer and moves completed canonical components into
its result without another Rational temporary. Signed interpretation
stays in Rational; all scalar/unit/long paths and public move semantics
remain. AppleClang 21 Release passes all 20 C++ suites; Debug ASan/UBSan
passes five suites; GCC 16.2 ARM64 passes three suites. A standalone
portable-wide-product build passes 4,096 GMP accumulation comparisons.
Sequential native R22/R23 FloatMP 1,000x11 measurements on the same M2
Ultra pass 256 paired inputs/3,456 exact results in both revisions.
Total/worst at 53/128/256/1024 bits is 1.345/2.443 -> 1.403/2.568,
1.043/2.644 -> 1.067/2.635, .588/2.044 -> .589/2.021,
.247/1.570 -> .250/1.608. Existing short-width deficits remain; single
sequential runs do not establish universal nonregression. The workload,
precision and correctness gates are unchanged. Integer 20,000x31 also
passes 768 inputs/2,688 results; ALL total/worst .955/1.651 ->
.949/1.667, with 4096-bit total still above 1x. Rational ARM64 passes
all per-width total/worst gates, with 256-bit add/sub about 10%/9% faster
and total .869 -> .851. Full native measurements and proofs are in the
paired R23 journal. Native x86-64 reports and remote CI remain pending
at publication; no x86-64 performance acceptance is inferred.

### M57.1 — native multiple-precision access throughout Number and Real (21 October 2026)

Implement native MultiplePrecision overloads of NumberInterface and NumberWrapper for all six
paradigm-specific results (ball with double error, ball with arbitrary error, bounds, lower, upper,
approximation), and convenience metrics/validated getters. Extend Real's compute_get, get,
compute_using, LowerReal and UpperReal computation, and ValidatedReal's direct bounding access to
return native FloatMP values. Compute rigorous Real enclosures first as DyadicBounds using the
existing effort-based computation and then round the two exact endpoints directly outward via
FloatMP, never via or double. Local compilation and CI remain prerequisites to calling the new
overload set validated.

### M59 — complete FloatMP virtual dispatch in NumberGetterMixin (21 October 2026)

All instantiated `NumberWrapper<X>` classes therefore became abstract. M59 installs the matching six
`override` methods in the existing mixin and routes them through the existing typed `_get_as`
constructors, preserving both metric precisions and exact outward enclosure semantics. This is a CI
build fix; full Unix, Windows and Coverage verification is required.

### M60 — link native FloatMP generic conversion overloads (21 October 2026)

M59's six previously abstract virtual methods now compile, but native
macOS/ARM64 linking fails because preexisting templated constructors
for FloatMP specializations were never instantiated or exported.
Supply the omitted native `LowerBound<FloatMP>(Real,MultiplePrecision)`
and `UpperBound<FloatMP>(Real,MultiplePrecision)` instantiations, plus
`Bounds<FloatMP>(ValidatedNumber,MultiplePrecision)`,
`Approximation<FloatMP>(Real/ApproximateNumber,MultiplePrecision)`,
and `Ball<FloatMP,FloatDP>` / `Ball<FloatMP,FloatMP>` constructors
for generic numbers and exact values. Define their public
`class_name` specializations and native ball output.

The implementation uses native arithmetic and exact certification. The upper-bound source-conversion
template must round **upward** rather than downward. Do not change Numeric's storage or test
expectations. The compilation and link of Unix, Windows and Coverage runs must still be checked;
this journal entry does not assert CI success.

### M61 — complete missing FloatMP precision getters at the link boundary (21 October 2026)

After M60, macOS ARM64 links report two missing API families:
`NumberInterface::_get(ValidatedTag,MultiplePrecision)` and `Real::get(MultiplePrecision)`. Both
declarations were introduced with M57 but had no out-of-line definitions. Define the NumberInterface
validated getter by delegating to the existing native OrderTag virtual method; also define its
one-precision MetricTag convenience method. Define all remaining M57-declared Real API functions in
the existing `src/real.cpp`: Real get/compute_using/compute_get, LowerReal and UpperReal
compute_get, plus ValidatedReal, ValidatedLowerReal and ValidatedUpperReal get at arbitrary
precision. Real computes a rigorous DyadicBounds enclosure at the requested effort and converts its
exact endpoints outward via the native FloatMP get, retaining rounding direction. Add regression
assertions for Exact and ValidatedReal at multiple precision and both directed real computation
paths. Tests and native linker/CI remain required before treating this as validated.

### M62 — instantiate native bound-from-bounds constructors and complete FloatMP umbrella include (21 October 2026)

A macOS ARM64 build after M61 reported exactly two missing linker
symbols: `LowerBound<FloatMP>::LowerBound(Bounds<FloatMP> const&)` and
`UpperBound<FloatMP>::UpperBound(Bounds<FloatMP> const&)`.
Both constructors are already correctly defined in the existing
`float_lower_bound.tpl.hpp` and `float_upper_bound.tpl.hpp`;
explicitly instantiate them in their respective original translation
units. The rigorous FloatMP enclosure computed by Real is preserved:
lower uses `lower_raw()` and upper uses `upper_raw()`.

The same build showed incomplete `FloatMP` and `MultiplePrecision` types in `test_real.cpp`,
causing a large cascade of irrelevant ostream errors. Exercise both bound-from-bounds constructors
in the Real conversion regression. A complete Unix, Windows and Coverage build must still validate
M62.

### M63 — prevent recursive generic lower/upper conversions and check Windows precision (21 October 2026)

An ARM64 `test_float` run segfaulted directly after the FloatMP Real-enclosure checks, before the
first generic lower/upper conversion assertion. The upper-bound path is symmetric.

In the existing lower/upper wrapper headers, add a direct, typed cross-backend constructor for
source types whose raw values are exactly convertible to Rational, used only when direct raw-float
conversion is unavailable. It constructs `FloatMP` from the source's exact Rational value using
downward/upward rounding respectively. Keep all the existing tests, and explicitly compare direct
and virtual converted endpoints to prevent recurrence.

On Windows, `MultiplePrecision::bits()` is size_t whereas the
`Effort` constructor accepts Nat. Explicitly reject values beyond
Nat's representable range in `Real::get(MultiplePrecision)`,
then cast to Nat, removing MSVC C4267 under /WX without silently
truncating. ARM64 and Windows compilation and tests must still verify
the fixes.

### M64 — replace FloatMP's private 32-bit limb kernel and GMP ratio division (22 October 2026)

Migration-first change, not a performance milestone. Remove the entire FloatMP::SmallUnsigned 32-bit
limb representation, its custom Knuth division and GMP-based import/export fast path. Replace both
that <=64-bit kernel and the larger GMP quotient/remainder fallback in from_ratio with one exact
native implementation using the project's optimized BigUnsigned (64-bit limbs,
divrem/shift_left/compare/add). Preserve all four IEEE rounding modes, round-to-nearest
ties-to-even, separate sign and signed zero, exponent adjustment and carry overflow. The temporary
mpz_srcptr-facing from_ratio adapter converts input values to native Integer; after the calculation
only the existing mpz_t significand storage is written through the transitional Integer GMP bridge.
GMP storage, printing, transcendental internals, and other paths are NOT removed by this commit and
require explicit successive migrations. Do not benchmark this intermediate boundary cost or claim
FloatMP is GMP-free until the final grep and runtime regression are clean.

### M66 — enable five-precision FloatMP comparison (22 October 2026)

The benchmark comparison accepts an explicit 2048-bit precision along
with 53, 128, 256 and 1024 bits via `--bits`. Replace the four-value
`BackendPool::precision_at` conditional, whose final branch silently
returned 1024 bits for every other width, with exact construction from
the requested bit count. This is shared with the FloatDP/FloatMP
comparison: FloatDP remains restricted to 53 bits by its existing guard.
Keep the default four-precision selection unchanged to avoid silently
increasing the cost of existing benchmark invocations. The full
five-precision command is:

```sh
./build-bench/benchmarks/benchmark_compare_multiple_precision_backends \\
  300 7 --bits 53,128,256,1024,2048 --summary-only --details
```

The timing loop is unchanged; exact cross-backend validation still checks
all 27 operations and 32 deterministic inputs per precision after timing.
These measurements must be labeled *transitional*: M64 still converts
through GMP bridges, and several FloatMP paths retain GMP arithmetic.
A full optimized build and runtime regression are required before making
quantitative 2048-bit performance claims.

### M67 — extend dual-backend benchmark to 4096 bits (22 October 2026)

Accept an explicit 4096-bit group alongside 53, 128, 256, 1024 and
2048 bits in `benchmark_compare_multiple_precision_backends`, without
changing its four-precision default. `BackendPool::precision_at` already
constructs the exact requested precision (M66); only the CLI whitelist,
help text and benchmark documentation require a functional update.
The full six-precision command is:

```sh
./build-bench/benchmarks/benchmark_compare_multiple_precision_backends \\
  300 7 --bits 53,128,256,1024,2048,4096 --summary-only --details
```

The 27-operation, 32-input exact-result cross-backend comparison is
unchanged, now covering 5184 operation results over six precision groups.
4096-bit transcendental operations may be prohibitively expensive;
benchmark times, correctness and compiler/platform support must be
validated with a full optimized build and actual runs. These numbers
remain transitional while FloatMP retains GMP storage and adapters.

### M68 — retain full FloatMP differential coverage on Windows CI (22 October 2026)

The captured output has no failed numerical assertion in that test; it is a timeout, not evidence of
a wrong rounding result. Its full regression body is retained without skips or reductions. Set a
Windows-only CTest TIMEOUT of 120 seconds for exactly `test_float_rounding`; leave other tests on
the existing default 30-second limit. The per-test CTest timeout property overrides the CLI default
`--timeout` (verified with a small local CMake/CTest smoke test; Windows CI still needs
confirmation).

The Windows CI's `ctest -LE python -V` also generated ~241 MB of test
output for that job, obscuring useful failures. Switch its C++ phase to
`--output-on-failure`, preserving diagnostics for failures while
suppressing per-assertion success logs. Do not alter numerical tests,
workload sizes, algorithms, or precision selections. If the 120-second
limit also fails, profile the actual slow operation before widening it.

### M69 — revert Windows test timeout workaround; investigate regression (22 October 2026)

Revert the M68 increase of the `test_float_rounding` Windows CTest
limit to 120 seconds and restore the pre-M68 Windows workflow's C++
CTest invocation. The 30-second timeout remains in effect. Raising a
time limit without identifying a newly introduced slowdown conceals a
potential arithmetic regression and is not an acceptable fix.

No numerical failure was reported before the timeout, but the log does not establish which native
routine consumes the time. Preserve all differential test cases and diagnose with focused per-phase
timing and/or a pre-M64 versus post-M64 comparison. No performance root cause or resolution is
claimed by this revert.

### M70 — remove verbose CTest output from Unix and Windows CI (22 October 2026)

The Windows Release C++ workflow still passed `ctest -V` on every run,
streaming millions of successful test assertions to GitHub Actions
(the uploaded failing run #681 has 4,245,873 lines and roughly 241 MB
in its C++ test step). Recent Windows outcomes with the default 30s
limit vary: #677 and #680 passed; #679, #681 and #683 did not. The
separate #682 pass used the temporary 120s limit and cannot be treated
as evidence of completion under 30s.

Remove `-V` and use `--output-on-failure` for Windows C++ and Python CTest steps, and remove the
redundant `-V` from the Unix Python CTest step. Unix C++ and sanitizer CTest steps already use
`--output-on-failure` without verbose mode. Leave every suite, test body, precision, workload and
timeout unchanged (Windows stays at 30 seconds per test).

This is a controlled CI-output experiment, not a diagnosed arithmetic
fix: CTest still captures the child process output internally, and
failure output remains available. Compare multiple same-commit Windows
runs, especially the durations of `test_big_unsigned` and
`test_float_rounding`. If a timeout persists, instrument the test
phases and distinguish computation from stdout/capture overhead
before altering tests or arithmetic.

### M71 — pinpoint intermittent Windows FloatMP rounding timeout with phase timings (22 October 2026)

After the M70 nonverbose CTest change, uploaded Windows Release logs from run #? (artifact
`logs_107726866508.zip`) show a genuine remaining timeout at 30.01 seconds in `test_float_rounding`
(19/20 passed). In contrast, `test_big_unsigned` completed in 6.12 seconds, versus 29.97 seconds in
the earlier verbose run. The failure log is 6.54 MB for its C++ step, mostly emitted because CTest
prints a failing test's buffered output. Because failure output is replayed when the test
terminates, timestamps on those assertion lines do NOT measure how long the assertions themselves
took.

Add diagnostic-only wall-clock BEGIN/END checkpoints (stderr) around
the existing native ratio, power and selected transcendental
differential test blocks, labeled with the outer suite precision. These
checkpoints identify incomplete sections and provide section durations on
the next timeout. No test body, cases, oracle, expected result, rounding
mode, cache access order, timeout, workflow, or numeric implementation is
changed. The checkpoint overhead should be negligible but remains to be
confirmed in the Windows CI run. Do not claim a performance fix from M71:
use checkpoint evidence to isolate the slow section and then profile
native computational kernels versus test output overhead.

### M72 — route FloatMP Integer/Rational construction through native values (22 October 2026)

Start preparing to replace the FloatMP `mpz_t _significand` member
without breaking the several hundred still-GMP call sites in
`floatmp.cpp`. The public constructors from `Integer` and `Rational`
previously exported the already-native inputs into `GmpIntegerBoundary`
or `GmpRationalBoundary` and re-imported them in
`FloatMP::from_ratio`. They now call the M64
`from_native_ratio` kernel directly. Nonfinite Rational cases still
follow the preexisting NaN/infinity paths.

Preserve the essential dyadic fast path in `from_native_ratio`: detect an exact power-of-two
denominator directly from `BigUnsigned::limbs()` using `std::has_single_bit`, then round the
numerator with the checked negative binary denominator exponent. Denominator one is included.
Non-dyadic inputs continue to use the shared BigUnsigned quotient/remainder kernel and unchanged
rounding modes. No new large-number arithmetic engine or GMP helper is introduced. Existing FloatMP
GMP storage remains the explicit output boundary of this stage; only input-side GMP conversions are
eliminated.

Full GMP removal is NOT achieved: storage, round_scaled_integer,
transcendental fixed-point, Fraction and other legacy call sites still
use GMP. Keep all existing differential tests unchanged; build and
numerical validation are required on supported platforms before
declaring M72 tested. Proceed with native storage only after its
dependent operations are converted coherently, not by changing the
field type in isolation.

### M73 — replace legacy native precision Rational conversion tests with FloatMP (22 October 2026)

No change to production code, benchmarks, CTest timeouts, or the rounding regression oracle.

Full removal must replace those checks with independent exact rounding and certified interval
expectations, and then remove the old instantiations. These edits have not yet been built or tested
in CI.

### M74 — flat golden fixtures, inline reader (22 October 2026)

Place the oracle reader directly in `tests/test_float_rounding.cpp`,
not separate hpp/cpp files. Place immutable TSV data directly under
`tests/data/floatmp_rounding.tsv` with no extra floatmp subdirectory.
CMake injects the source path so both out-of-source and Windows CTest
runs can read the data. Missing, malformed, duplicate and wrong-count
data cause failures rather than skipped assertions.

Freeze 232 exact rational rounding cases: 18 bit widths, both signs of one third, the wide rational
ratio, four rounding modes, and four signed halfway cases at precision two. Values were
independently derived from integer quotient/remainder with ties-to-even; they are not generated by
FloatMP, GMP, and do not yet certify transcendental results. No change to numeric implementations,
test timeouts or benchmark loops.

Build and cross-platform CI still need to validate the new parser and
fixture semantics before treating this increment as completed.

### M75 — correct CMake source-path expansion for flat oracle data (22 October 2026)

Remove an accidental CMake escape before `CMAKE_CURRENT_SOURCE_DIR` in the compile definition for `test_float_rounding`; the path must expand during configuration. A standalone quoted-path CMake compile passed; full project CI remains to be checked.

### M77 — preserve size_t bit precision in golden-oracle lookup (22 October 2026)

MSVC v14.51 on Windows failed `test_float_rounding.cpp` with three
C4267 warnings under /W4 /WX: each call to `floatmp_golden(p.bits(),...)`
narrowed `MultiplePrecision::bits()` (`std::size_t`, 64-bit on the
runner) into `unsigned long` (32-bit on Windows). Use
`std::size_t` consistently for `FloatMPGoldenRow::bits`, the TSV
parser's local bit count and the lookup function parameter. Add a
direct `<cstddef>` include. This preserves the full precision type,
does not introduce unchecked casts and does not modify fixture data,
test inputs, expected outputs, modes, or timeouts. The source-level
fix still needs Windows CI build and runtime validation.

### M78 — freeze arithmetic quotient oracles and remove three native precision differential groups (22 October 2026)

Extend `tests/data/floatmp_rounding.tsv` from 232 to 1064
exact-rational references, still flat under `tests/data/` and
loaded exclusively inside `test_float_rounding.cpp`.
Add 832 new references covering every original case of three
additional `test_precision_regressions` groups:

- Broad non-dyadic quotient rounding around limb boundaries:
  5 precisions x 4 offsets x 2 signs x 4 modes = 160 references.
- Sparse-denominator quotient rounding:
  4 precisions x 3 offsets x 2 signs x 4 modes = 96 references.
- Carry/borrow and quotient correction boundaries:
  12 precisions x 3 offsets x 2 operand orders x 2 signs
  x 4 modes = 576 references.

The expected rational results are generated with independent BigInt quotient/remainder arithmetic
and exact ties-to-even comparison. Check the sign and the directed-rounding ordering against the
exact input for all generated rows before publication; detect duplicate (precision, mode, rational
input) keys. Each reference is a canonical signed numerator / positive denominator, not a value
computed by FloatMP, GMP.

Preserve the existing inputs, sign variations, precision order, all four modes and assertion count
per group. Update the loader's exact expected row count to 1064. No change to production
arithmetics, benchmark configuration, test timeout or CI.

The committed fixtures and C++ edits are not a tested performance
fix: full optimized builds and complete Windows/Unix/macOS test runs
are required. The previously reported Windows 30-second
`test_float_rounding` timeout may or may not improve after removing
the full legacy oracle; do not assume its resolution.

### M79 — freeze rounded-input arithmetic oracles and remove four more native precision groups (22 October 2026)

Extend the existing flat `tests/data/floatmp_rounding.tsv` from
1,064 to 4,794 DISTINCT exact-rational reference rows. Generate the
expected values using independently implemented multiple-precision
signed integer quotient/remainder, binary exponent alignment and
ties-to-even/directed-rounding rules. Across all four test groups,
3,960 existing checks request a golden value: 3,730 newly distinct
keys and 230 correct reuses of a previously generated key. During
generation, verify every existing TSV row against exact arithmetic,
check signed directed-rounding order and reject conflicting keys.

- Portable small-limb division: the direct Rational constructor is checked on the original signed
exact input; division is checked against a frozen reference indexed by the EXACT rational quotient
of the two already-nearest-rounded FloatMP inputs, not by the original two unrounded rationals.
- Signed small rational numerator/denominator cases: both `div` and the Rational constructor are
checked against the same exact frozen rounded fraction (including negative denominators).
- Direct dyadic Rational construction with powers-of-two denominators and all four modes.
- Integer construction and arithmetic: verify the Integer-to-FloatMP rounding first; for add, sub,
mul and fused multiply-add, index the reference on the mathematical exact operation applied to the
ALREADY ROUNDED first operand and exact -3 and +1. This preserves the intended single-round FMA
semantics.

To keep the larger golden file efficient, replace the old O(N^2)
duplicate-checking loader and O(N) query scan with an ordered
`std::map` indexed by (precision bits, rounding mode, exact Rational
input). Its comparator is total for these finite rationals and catches
mathematically equivalent duplicate keys. The returned Rational value
still comes solely from the frozen file. The reader remains INSIDE
`test_float_rounding.cpp`; no new headers/sources or data subdirs.

This is a test-oracle migration, NOT GMP elimination from FloatMP or the full suite, and NOT a
confirmed Windows timeout fix. CI compilation and numerical execution on all targets are needed. All
old independent exact oracles-dependent transcendental and further arithmetic checks not listed
above remain untouched for future independent oracles.

### M80 — freeze cancellation and exponent-gap add/sub references (22 October 2026)

Move the existing oracle for addition/subtraction of ten exactly representable binary inputs at 7,
53, 128, 256, and 1024 bits into the flat `tests/data/floatmp_add_sub.tsv`. Preserve all ten ordered
operands, 100 ordered pairs per precision, both operations, all four rounding modes, and
signed-zero/NaN special-case assertions. The 4,000 existing arithmetic comparisons map to 1,780
unique (precision, rounding mode, exact result before rounding) keys.

To avoid mixing unrelated datasets, reuse the inline golden reader
with two separately loaded, exactly size-checked maps: 4,794
construction/division rows and 1,780 addition/subtraction rows.
CMake defines a second absolute path to the flat data file.
Keep the reader in `tests/test_float_rounding.cpp` without adding
oracle headers or implementation files, per the agreed layout.

The exact input for each lookup is the rational sum or difference of the operands AFTER their
existing FloatMP construction, ensuring the fixture represents the original operations. Test count,
precision, input selection, operation and rounding-mode order, and 30-second Windows timeout remain
unchanged. No production arithmetic changes.

During preparation, Windows #693 at M79 was observed failing in
the C++ CTest step even though its build passed; GitHub job metadata
alone cannot determine whether the failure is timeout or a numerical
mismatch. M80 is not a fix for that unidentified failure; obtain
the full CTest failure log to diagnose it. Compilation and numerical
execution of M80 remain unverified.

### M81 — certify and freeze the exponential rounding oracle (22 October 2026)

Keep the original 18 signed Dyadic inputs, four precisions (53, 128, 256, 1024 bits), all four
modes, operation order, and all 288 assertions. The original input is exactly representable at every
tested precision; the lookup uses `static_cast<Rational>(a)` for the actual binary input.

Store the 288 six-column golden rows directly in
`tests/data/floatmp_exp.tsv`, with no subdirectory or separate
C++ oracle source/header. Reuse the common loader and its ordered
`std::map` in `test_float_rounding.cpp`, and inject the third
absolute source-tree fixture path using CMake.

CERTIFICATION (offline, without FloatMP, GMP, or floating-point transcendental functions): Represent
each positive Taylor term and sum as outward-rounded integers scaled by B=2^1400. For t=abs(x)/16 <=
7/16, compute S=sum(t^k/k!,k=0..165), with lower terms floored and upper terms ceiled at every
nonnegative integer division. The exact positive remainder after term 165 is bounded by twice term
166: the following term ratios are t/(k+1) < 1/2. Add twice the UPPER estimate of term 166 to the
upper sum only. Both sums are positive enclosures of exp(t). Square the two bounds four times using
outward floor/ceil fixed-point multiplication to enclose exp(abs(x))=exp(t)^16. For negative
arguments, invert the positive bounds with outward floor/ceil fixed-point division. Finally, accept
a fixture entry ONLY when rounding the lower and upper endpoint to the requested binary precision
and mode gives exactly the same canonical rational. All 288 results passed this exact-arithmetic
interval agreement test; 72 downward/zero pairs also match as expected for positive exp.

The output values are precomputed constants in a separate flat TSV. This is a rigorous oracle for
the specified `exp` cases, not an assumption that the implementation under test is correct.
Cross-platform build and runtime testing still required.

### M82 — freeze one-round integer-power oracles (22 October 2026)

Preserve the five tested precision widths (7, 53, 128, 256, 1024 bits), eight magnitudes, both
signs, eight nonnegative integer powers (0, 1, 2, 3, 7, 8, 13, 31), and four rounding modes. These
are 2,560 assertions. The separate existing signed-zero, infinities, and NaN tests remain untouched.

Store 2,400 distinct reference keys in the flat
`tests/data/floatmp_pow.tsv` (negative and positive exact zero
produce the same Rational key, accounting for 160 repeated checks).
The file records precision, mode, ORIGINAL exact signed Rational input,
integer degree, and expected exact rounded Rational result. Input
rounding is independently computed to nearest/even once, the rounded
dyadic numerator/denominator are each raised to the given nonnegative
integer power EXACTLY, and the final rational is rounded only once in
the requested direction. In particular, zero to the zeroth power
remains one. Directed results were checked against their exact
pre-rounding values during offline fixture generation.

Using the original source Rational as a lookup key, rather than
`static_cast<Rational>(ap_input)`, keeps the golden reference
independent even if FloatMP's input constructor regresses.
A dedicated typed map key additionally stores the power; this
avoids constructing high-degree, up-to-tens-of-thousands-bit rational
powers during TEST execution merely to find the expected value.
All fixture-reading code remains inside `test_float_rounding.cpp`
and the CMake definition points directly to `tests/data/floatmp_pow.tsv`.
Missing, malformed, or duplicate reference keys fail immediately;
the total count is checked strictly.

The golden generator used only native multiple-precision integer arithmetic, no FloatMP, GMP, or
transcendental routines. This change is not a numerical speedup to FloatMP itself; it only removes
repeated oracle evaluation in the selected test block. Build and test validation are pending after
commit.

### M83 — freeze correctly rounded integer square-root oracles (22 October 2026)

Preserve all five precision widths (7, 53, 128, 256, 1024 bits), the fourteen source Rational values
including boundaries near one/four and perfect squares, all four large and small binary shifts of
FloatMP(5/4), and all four rounding modes. The original 5 x 18 x 4 = 360 assertions remain, with no
timeout or production change.

Store 300 distinct golden rows directly in `tests/data/floatmp_sqrt.tsv`
(60 repeated checks correspond to distinct sources rounding to the
same binary input). Format: precision, mode, exact input Rational after
nearest/even rounding to the tested precision, expected rounded square
root Rational. All original test calls still execute.

Offline generation uses ONLY signed multiple-precision integer arithmetic; no FloatMP, GMP. For
positive input n/d: compute k=floor(log2(n/d)), sqrt exponent e=floor(k/2)-p+1, and exact rational
A/B=(n/d)*2^(-2e). Let q=isqrt(floor(A/B)), and verify the strict integer bounds q^2*B <= A <
(q+1)^2*B. For nearest rounding compare 4*A versus (2q+1)^2*B, resolving equality by even q.
Downward/toward-zero choose q; upward increments iff q^2*B!=A. Normalize any p-bit mantissa carry
and save the exact canonical rational output. Verify for each distinct positive input that DOWN <=
NEAREST <= UP and ZERO == DOWN. These integer inequalities certify each golden result.

Reuse the existing finite-rational map loader directly inside `tests/test_float_rounding.cpp`; add
only a new CMake absolute source-path definition. All other independent exact oracles-dependent
regressions, including logarithm and trigonometric tests, remain unchanged. A successful CI build
and numerical run are still required before declaring the change regression tested.

### M84 — certify centered logarithm golden results (22 October 2026)

Preserve all six precision visits (53,7,128,256,1024,53), fifteen source Rational arguments per
visit including cutoff boundaries, and four directed modes: 360 unchanged assertions. Inputs are
first rounded nearest/even to the tested precision exactly as before. After canonicalizing duplicate
rounded values and revisited precision 53, this yields 284 distinct immutable references in
`tests/data/floatmp_log.tsv` in the same flat directory as all other oracle datasets.

Offline certification computes positive |log(x)| as 2*atanh(y), y=|x-1|/(x+1)<=3/5, using the
nonnegative series sum(y^(2k+1)/(2k+1), k=0..1100). Each intermediate is represented with B=2^1800
fixed-point integers. Multiplication/division and sum operations round lower terms down and upper
terms up. The omitted tail is conservatively bounded by 4 times the upper estimate of the following
odd-power term before multiplying by 2. Use sign reversal for x<1. Each reference was accepted ONLY
after both certified rational interval endpoints rounded to the IDENTICAL signed value at the
requested bit precision and mode, including nearest/even ties. x=1 is handled exactly as zero. No
GMP, FloatMP, or floating-point transcendental evaluation was used in generating the fixture.

The test loads and validates the 284-row golden file through the
existing inline map reader, using a new absolute CMake path;
no external hpp/cpp oracle units or data subfolders are added.
Other logarithm blocks and transcendental checks remain unchanged.
No timeout adjustments or numerical production-code modifications.
Windows at M83 compiled and passed; Unix M83 was still in progress
when preparing this patch. CI and runtime verification of M84 are
still outstanding.

### M85 — certify the centered exponential oracle (22 October 2026)

Preserve six precision visits (53, 7, 128, 256, 1024, 53 bits), fifteen source Rational magnitudes,
both signs, all four rounding modes, and all 720 original assertions, including window-boundary and
cache-revisit probes. The exact source arguments are independently nearest-even rounded to the
binary input of the tested precision using integer arithmetic. Deduplication of rounded arguments
and the repeated 53-bit visit yields 142 signed input keys and 568 distinct rounding references.

Store the results in the flat `tests/data/floatmp_centered_exp.tsv`
file, add its absolute source path from CMake, and reuse the existing
strict six-column inline oracle loader (malformed, duplicate, missing
and incorrect row-count entries are errors). No added C++ oracle helper
source/header or nested data directory.

The offline generator uses only multiple-precision integer arithmetic. For positive a=abs(x),
reduce to t=a/16<=1/8; use outward fixed-point integer interval operations with B=2^1800. Starting
from t^0/0!=1, bound Taylor terms 1..166 via floor/ceil of exact integer products and quotients, sum
terms 0..165, and bound the positive remainder by twice the upper bound of term 166 (successive term
ratios < 1/2). Four outward-rounded squarings enclose exp(a)=exp(t)^16. For negative x, invert the
positive enclosure by outward floor/ceil division. Every fixture is emitted ONLY when both certified
rational interval endpoints round to the identical canonical binary rational in the specified mode,
including nearest-even ties. All 568 entries passed this test. No GMP, FloatMP, or floating-point
exponential oracle was used.

Production code, precision ordering, numerical coverage, timeout settings, and remaining independent
exact oracles-dependent tests are unchanged. M84 Unix, Windows and Coverage workflows passed; M85 CI
and build validation are pending.

### M86 — certify centered arcsine and arccosine oracles (22 October 2026)

Preserve precision visits 53, 7, 128, 256, 1024, 53, all 13 magnitudes (including the centered
threshold and exterior fallback), both signs, both inverse-trigonometric functions and four rounding
directions: 1,248 original assertions unchanged.

Two operation-specific flat fixtures, `tests/data/floatmp_asin.tsv`
and `tests/data/floatmp_acos.tsv`, each contain 520 immutable
certified results. Keys use the ORIGINAL exact signed Rational,
so accidental FloatMP constructor regressions cannot choose another
fixture. Offline nearest-even input rounding is performed exclusively
with multiple-precision integer quotient, remainder, and midpoint
comparisons; the repeated 53-bit visit reuses existing keys.
The existing strict six-column inline reader rejects missing,
malformed, duplicate or unexpected-count entries. Two absolute
CMake fixture paths are added, with no extra C++ helper files.

For independently certifying each reference, let a=abs(rounded x)
and B=2^1800. All |x|<=3/4. From a=n/d, compute
q=isqrt(floor((d*d-n*n)*B*B/(d*d))), giving a certified enclosure
sqrt(1-a*a) in [q/B,(q+1)/B]. Outward rational/integer arithmetic
bounds t=a/(1+sqrt(1-a*a))<1/2. The identity
asin(a)=2 atan(t) uses the alternating atan series, tracking lower
and upper fixed-point powers and sums for k=0..1149 inclusive,
with the first omitted term enclosing the alternating tail.
For negative x reverse the sine-inverse bounds. Independently
certify pi/2 via Machin's identity
pi/2=8 atan(1/5)-2 atan(1/239), using the same rigorously
bounded series. Finally, acos(x)=pi/2-asin(x) is bounded outward.
Each fixture is accepted only if BOTH exact rational interval
endpoints round to the identical p-bit value in the specified
direction, including nearest/even midpoint handling.
All 1,040 entries passed certification; the maximum final
interval width was 13826/2^1800.

M85 Unix, Windows and Coverage workflows all passed before M86.
M86 build and regression/CI status are pending. No production
source, timeouts or unrelated tests were modified.

### M87 — certify centered arctangent golden oracle (22 October 2026)

Preserve six precision visits (53, 7, 128, 256, 1024, 53 bits), all sixteen source Rational
magnitudes (including four near-centre ULP probes, four exact cutoff and exterior probes, and
fallback arguments), both signs and four directed modes: all 768 original assertions remain. The
original exact signed Rational, NOT the FloatMP-rounded binary argument, is the lookup key, with
nearest/even input rounding performed independently by integer quotient and midpoint comparisons.
This detects FloatMP constructor regressions, rather than selecting a correspondingly shifted golden
result. The second 53-bit visit reuses the same references.

Add 640 independently certified distinct golden entries to the
flat `tests/data/floatmp_atan.tsv` file. This is the shared
per-operation atan oracle and can be expanded for subsequent atan
regressions. Add the CMake absolute source path and reuse the
existing strict six-column inline golden reader with exact row
count, malformed, missing and duplicate detection. No helper
sources or new data subdirectory are introduced.

Generate the oracle using multiple-precision native integer arithmetic only (without GMP, FloatMP,
or floating transcendental evaluations). With B=2^1800, use outward fixed-point floor/ceil bounds on
positive atan arguments y<=1/2. Sum the alternating atan series with outward-rounded terms
k=0..1149, bounding the signed remainder by the next nonnegative term. For x in [0,1/2], evaluate
directly. For x in (1/2,1], use atan(x)=pi/4-atan((1-x)/(1+x)); for x>1 use atan(x)=pi/2-atan(1/x).
The needed pi/4 interval is derived from Machin's certified exact identity
pi/4=4*atan(1/5)-atan(1/239). Negative arguments use oddness. Each signed interval's endpoints must
independently round to the same exact canonical binary Rational for the requested precision and
direction, including nearest/even ties. All 640 references passed this certification (widest
interval 12668/2^1800).

M86 Unix, Windows and Coverage jobs passed before this change.
M87 compilation, regressions and CI validation remain pending.
No timeouts, production code or unrelated tests are modified.

### M88 — certify single-recurrence arctangent oracles (22 October 2026)

Retain the original precision order (7, 53, 128, 256, 1024 bits), all sixteen signed dyadic
arguments spanning the |x|=1/2 and |x|=2 transition boundaries, and the four directed rounding
modes: 320 unchanged test assertions. The original exact Dyadic as Rational is the oracle key, not
the rounded FloatMP value, so constructor rounding errors cannot shift the oracle to the wrong row.

Extend the EXISTING `tests/data/floatmp_atan.tsv` rather than
creating a per-block fixture. Exactly 120 of 320 requested references
already occur in M87 (the ±1/2, ±1 and ±2 probes at each precision),
and all 120 were independently recomputed and matched exactly.
Append 200 additional certified references, for a new total of
840 rows; update the strict fixture row-count check accordingly.
All the original centered atan checks remain unchanged.

For each source Rational independently construct the nearest-even
p-bit binary input using integer midpoint tests. Compute rigorously
outward-rounded atan bounds using native integer arithmetic
with B=2^1800 and alternating Taylor series through k=1149,
plus the first omitted term. For |x|<=1/2 use the direct series.
For 1/2<|x|<=1 reduce by atan(x)=pi/4-atan((1-x)/(1+x)).
For 1<|x|<=3 use atan(x)=pi/4+atan((x-1)/(x+1)),
which also handles values just BELOW 2 without exceeding the
series convergence restriction |y|<=1/2. For |x|>3 use
atan(x)=pi/2-atan(1/x). Pi/4 comes from the independently
certified Machin identity 4 atan(1/5)-atan(1/239).
Apply oddness for negative inputs, and accept each result only if
both rational interval endpoints round to the IDENTICAL binary
value in the specified direction including nearest/even ties.
All 320 generated comparisons passed the independent rounding
certificate, with maximum new interval width
6911/2^1800.

No GMP or FloatMP oracle was used in fixture generation. No production code, timeouts, existing test
cases or other test blocks were changed. The M87 commit had no GitHub Actions runs available when
M88 was prepared; M88 build/CI verification is also pending.

### M89 — certified atan-cache and centered reduction regression (22 October 2026)

Retain six precision visits (53, 7, 128, 1024, 256, 53), all twenty magnitude inputs around 1/4,
1/3, 1/2, 5/7, plus 0, 1, 2 and 3, both signs and four directed rounding modes. All 960 original
assertions execute unchanged, including duplicate visits of signed zero and the revisited 53-bit
precision.

Extend, rather than duplicate, the existing flat
`tests/data/floatmp_atan.tsv` oracle from 840 to 1340
certified distinct rows. Of 800 comparisons over the five
distinct precisions, 300 used existing or newly inserted
identical keys, including the second zero-sign visit at each
precision. The remaining 500 references were new.
The original source Rational is used as the oracle lookup key,
not the FloatMP-rounded input; 76 of the 200 input
visits required nontrivial independent nearest-even rounding.
The strict row-count validation is updated accordingly.

Offline certified evaluation uses only multiple-precision native integer arithmetic, B=2^1800
outward fixed-point intervals and the alternating atan series through k=1149 with the first omitted
term as a rigorous signed tail bound. The recurrence identities are: atan(x)=pi/4-atan((1-x)/(1+x))
when 1/2<x<=1, atan(x)=pi/4+atan((x-1)/(x+1)) when 1<x<=3, and atan(x)=pi/2-atan(1/x) for x>3.
Values <=1/2 use the direct series. Pi/4 is independently bounded from Machin's formula 4
atan(1/5)-atan(1/239), and negative arguments use oddness. Every result is included only when both
exact rational enclosure endpoints round to the IDENTICAL binary value for the selected precision
and mode. All 800 generated comparisons passed this certification, with widest enclosure
6911/2^1800. No GMP, FloatMP or floating-point transcendental oracle was used to derive results.

No source code outside the selected test block and atan fixture
loader row count changed; production, other tests and timeouts
are untouched. Merge conflict currently blocks CI visibility,
so M87/M88/M89 executable regressions remain unverified.
Only `remove-gmp` is updated.

### M90 — certify shared asin/acos enclosure and endpoint tests (22 October 2026)

Keep all four precision visits (53, 128, 256, 1024), seventeen original signed Rational arguments
including ±1, values 2^-40 from ±1, zero, and the 1/2 branch transition, both functions, and four
directed rounding modes: all 544 original assertions remain unchanged.

Extend the existing `tests/data/floatmp_asin.tsv` to 728
entries and `tests/data/floatmp_acos.tsv` to 728,
adding 208 and 208
independent correctly rounded reference values respectively.
Reuse 64 asin and 64 acos results
from M86, independently recertifying every overlap and detecting
any disagreement. No additional fixture files, CMake path changes,
external C++ oracle utilities or new subdirectories. The golden
lookup key is the exact ORIGINAL Rational input, even when that
input must first be binary nearest/even rounded.

The offline independent generator uses native multiple-precision integers, no GMP, FloatMP or
floating-point transcendental oracle. Nearest/even input rounding and the final four directed
roundings use exact integer quotient and midpoint tests. With B=2^1800 fixed-point integer
arithmetic, sqrt is enclosed rigorously using an integer isqrt and a one-unit outward bound. For
|x|<=3/4 use asin(a)=2 atan(a/(1+sqrt(1-a*a))) with a=|x|; the inner atan argument lies below 1/2.
For 3/4<|x|<1 use acos(a)=2 atan(sqrt((1-a)/(1+a))), whose atan argument is below 1/2 even
arbitrarily near 1, then asin(a)=pi/2-acos(a). At |x|=1, acos(1)=0 is handled exactly, and
asin(1)=pi/2. Negative sources use asin(-a)=-asin(a) and acos(-a)=pi/2+asin(a). Pi/2 is
independently enclosed with Machin's identity 8 atan(1/5)-2 atan(1/239). Each atan uses outward
integer fixed-point alternating Taylor summation k=0..1149, with a rigorous next-term remainder
bound. All 544 signed function/mode/precision references were admitted ONLY after both exact
enclosure endpoints rounded to the identical binary Rational. The largest fixed-point interval width
was 25338/2^1800. Exact |x|=1 was visited 8 times including signs/precisions.

Only the selected tests, strict loader cardinalities, the two
existing TSV datasets and this journal were changed.
The unresolved merge conflict continues to prevent CI execution;
this commit is offline-certified but NOT yet build/regression
validated. Keep the branch `remove-gmp`.

### M91 — certify centered sine/cosine exact golden oracles (22 October 2026)

Retain all seven precision visits (96, 128, 192, 224, 256, 1024, 128 bits), seven positive source
Rational magnitudes near the exact +/-1/2 cache/guard thresholds and at 1/4 and 3/4, both signs,
four directed rounding modes and both functions: all 784 original test assertions remain. The
repeated 128-bit visit still tests cache upgrades and reuse.

Add one operation-specific reusable golden TSV each:
`tests/data/floatmp_sin.tsv` and `tests/data/floatmp_cos.tsv`,
with 336 certified entries apiece for 84 signed source inputs
at six distinct precisions. Keep flat data layout; add only
two CMake absolute paths, two strict inline loader accessors and
the existing duplicate/missing/malformed/exact-count checks.
The fixture key is the ORIGINAL exact Rational input; independent
nearest/even integer conversion precedes the oracle calculation,
so a FloatMP constructor regression cannot silently shift keys.
Exactly 84/84 source inputs are already p-bit
binary-representable; no source cases were discarded.

Offline certification uses ONLY multiple-precision native integers, no GMP or FloatMP and no
floating-point transcendental oracle. For 0<abs(x)<1 use B=2^1800 and outward floor/ceil fixed-point
bounds for x and x^2, followed by alternating sine/cosine Taylor series k=0..239. Each term is
propagated by outward floor/ceil integer multiplication and factorial-quotient division (term
recurrence x^2/((2k+2)(2k+3)) for sine, x^2/((2k+1)(2k+2)) for cosine), and partial sums are bounded
outward by their signed term intervals. Since 240 terms were included, the first omitted positive
term bounds the remaining alternating tail above, while zero bounds it below. Use sin(-x)=-sin(x)
and cos(-x)=cos(x) to recover signs. Every one of the 672 certified source/mode/function rows is
accepted ONLY when both rational interval endpoints independently round to the identical exact
binary Rational, including nearest/even ties. The maximum interval width was 240/2^1800.

No production code, timeout settings, test order or other test
blocks were changed. The existing merge conflict prevents CI
runs from being observed; M91 compilation/regression remains
unverified despite independent offline numerical certification.
Continue exclusively on the `remove-gmp` branch.

### M92 — certify local sine, cosine, tangent regression oracles (22 October 2026)

All 1944 original assertions remain, including the 53-bit cache revisit, work>=256 performance
dispatch and outside-fast-path probes.

Extend the existing `tests/data/floatmp_sin.tsv` to 792
entries and `tests/data/floatmp_cos.tsv` to 792 entries,
reusing and independently rechecking 120 and 120
preexisting M91 references. New references number
456 and 456, respectively. Add only
`tests/data/floatmp_tan.tsv`, with 576 certified results,
as the reusable operation-wide tangent dataset. CMake gains the
single absolute source path for tangent; the current inline strict
six-column loader is reused for all three operations, with
duplicate/missing/malformed/exact-row-count checks. Keys use each
ORIGINAL signed rational source argument, not a value from FloatMP.

Offline oracle generation uses multiple-precision native integer arithmetic exclusively, without
GMP, FloatMP, or floating-point transcendental evaluations. Perform independent nearest/even binary
rounding on each input, using integer quotients and midpoint comparisons. Using B=2^1800 and outward
fixed-point floor/ceil arithmetic, compute sin and cos enclosures for |x|<=3/4 from 240 terms
(k=0..239) of the alternating Taylor series. Recurrence multiplies by the outward-enclosed x^2 and
divides by exact factorial ratios; the next positive term bounds the remaining signed tail. Then
enclose tan(x) as the outward quotient of sin(x)/cos(x), after strictly verifying that the certified
cosine lower bound is POSITIVE. Apply oddness to sine/tangent and evenness to cosine. Every interval
endpoint is independently rounded to the p-bit binary rational in each requested directed rounding
mode. All 1728 distinct function/mode/source/precision results successfully certified, with maximal
fixed-point interval width 631/2^1800. 0 of the 144 distinct source/precision inputs required
nontrivial nearest/even input rounding; 240 overlapping references agreed exactly with M91.

No changes to production, other test blocks, test order or
timeouts. The unresolved merge conflict still prevents CI from
running on M87-M92, so compilation/regression remains unverified;
the offline numerical oracle certification is complete.
All work is committed ONLY on `remove-gmp`.

### M93 — certify centered tangent enclosure regression (22 October 2026)

Preserve all six precision visits (53, 7, 256, 128, 1024, 53 bits), nine magnitudes including the
exact cutoff and fallback around 1/2, both signs, all four rounding modes, and the second 53-bit
cache-reuse visit. All 432 original test assertions remain.

Extend the existing `tests/data/floatmp_tan.tsv`, not a second
tangent dataset. Five distinct precisions times 18 signed inputs
times four modes require 360 references, of which 120 overlapped
the M92 dataset and were independently recalculated and checked
to agree exactly. Append 240 new certified golden rows, yielding
816 TSV records. Update only the existing strict row-count
validation. The fixture key uses the ORIGINAL exact signed source
Rational and performs the nearest/even p-bit input conversion
independently of FloatMP, so erroneous constructor rounding
cannot select a misleading golden result. 12 of
the 90 distinct precision/source combinations required actual
input rounding.

The offline oracle generator uses exclusively multiple-precision native integer arithmetic with
B=2^1800 fixed-point bounds, independent of FloatMP, GMP. For the rounded 0<abs(x)<1 inputs, compute
rigorous outward Taylor enclosures of sin(x) and cos(x) with alternating series through k=239,
outward interval multiplication/division at every term and the first omitted positive term enclosing
the tail. Verify the cosine lower bound is strictly positive; then divide the sin enclosure by the
cos enclosure with outward floor/ceil integer division to contain tan(x), and use oddness on
negative inputs. For every mode and precision, accept the reference ONLY when both exact interval
endpoints round to precisely the identical canonical p-bit binary Rational, including nearest/even
ties. All 360 comparisons passed the offline proof, maximum enclosure width 631/2^1800. No external
numeric oracle or floating-point transcendental evaluation was used.

No production implementation changes, timeout adjustments,
regression-case deletions, new data files or CMake changes.
M87 onward still lacks CI coverage because of the unresolved
merge conflict, so the M93 compilation and executable regressions
remain unverified. All modifications are restricted to `remove-gmp`.

### M94 — certify tangent single-sqrt cosine and reconstruction checks (22 October 2026)

Keep the Rational-to-FloatMP nearest/even conversion: some original dyadics are not representable
exactly at p=7. Use the exact ORIGINAL Dyadic as Rational golden key, rather than letting a faulty
FloatMP input constructor choose a different reference. 4 of 70 input visits require genuine
rounding before testing tangent.

Extend the EXISTING operation-wide `tests/data/floatmp_tan.tsv`
from 816 to 1016 records. Independently recertify 80 existing
references shared with M92/M93 (the +/-1/2 and +/-3/4
arguments at five precisions), all matching exactly, and append
200 additional immutable certified rows. Update the existing
strict inline TSV row count only. No additional CMake definitions,
new golden dataset or separate helper source files.

Certification uses only native multiple-precision integer arithmetic with B=2^1800, no GMP, FloatMP
or floating-point transcendental oracle. Round the original Rational to a p-bit binary argument with
exact integer quotient, remainder and nearest-even midpoint logic. For |x|<=3/2, bound sine and
cosine via outward interval fixed-point recurrences for 240 alternating Taylor terms (k=0..239) and
the first positive omitted term, which contains the remaining alternating tail. The series remainder
decreases at this truncation for |x|<=3/2. Each cosine enclosure has a strictly positive LOWER
bound, including inputs just above 1 and at 3/2. Obtain tangent enclosures by dividing positive sine
bounds by cosine bounds with integer floor and ceil operations, then use oddness for negative
inputs. Admit each reference only after BOTH rational interval endpoints round identically to the
exact canonical p-bit Rational in each mode, including nearest/even ties. All 280 oracle checks
passed this independent certificate; the maximum fixed-point interval width was 50825/2^1800. Inputs
greater than 1 were visited 20 times across precisions.

No production code, timeout, test-case or unrelated-test
changes. GitHub CI remains unavailable because of the
previously noted merge conflict: M94 build and executable
regression outcomes are NOT verified. Continue exclusively
on `remove-gmp`.

### M95 — certify exact dyadic sin/cos/tan reduction oracles (22 October 2026)

Preserve all four precision visits (53, 128, 256, 1024 bits), all twenty-two exact signed dyadic
source arguments including tiny 2^-64 and 2^-128, both sides of |x|=1 and larger 5/2, 7/2 arguments,
all four rounding modes, and all three functions: exactly 1056 original assertions remain unchanged.
Keep the original exact Dyadic-to-FloatMP constructor, with the source Rational as the oracle key.

Extend existing per-operation datasets in the same flat directory:
`tests/data/floatmp_sin.tsv` from 792 to 1080 rows,
`tests/data/floatmp_cos.tsv` from 792 to 1080 rows,
and `tests/data/floatmp_tan.tsv` from 1016 to 1208 rows.
Add 288, 288, and
192 new certified references respectively.
Independently recertify and compare all overlapping references:
sin 64, cos 64, tan 160,
all exact matches. Reuse the strict inline TSV golden loader,
which still rejects missing, duplicate, malformed and
unexpected-row-count entries. No CMake changes, new dataset
names or extra source utilities.

Offline certification uses ONLY native multiple-precision integers, without GMP, FloatMP, or any
floating-point transcendental oracle. Compute outward fixed-point enclosures with B=2^1800 from 240
terms (k=0..239) of alternating sine and cosine Taylor series, floor/ceil rounding every term
recurrence using rigorously enclosed x and x^2, and add the first omitted POSITIVE term to the upper
bound on the alternating remainder. The alternating tail bound applies once terms decrease; at
|x|<=7/2 they decrease in the omitted range. Apply sine oddness and cosine evenness to signed
inputs. For tan, verify the cosine enclosure lies strictly on one side of zero. To cover BOTH signs
of sine and cosine, find the minimum/maximum of the four rational corner quotients
sin_lower/cos_lower, sin_lower/cos_upper, sin_upper/cos_lower, sin_upper/cos_upper. Take outward
floor/ceil on those extrema scaled by B. For every mode and precision require BOTH exact rational
interval endpoints to round identically to the same p-bit binary Rational. All 1056 distinct
comparisons passed; maximum interval widths were sin 242/2^1800, cos 239/2^1800, tan 1375/2^1800.
All 88 dyadic source/precision combinations were already exactly binary representable, as required.

No production changes, timeout changes, deletions of test
cases or modifications to other test blocks.
M95 executable tests and CI remain unverified because
of the unresolved merge conflict; offline certified
references are not a substitute for passing regressions.
Continue exclusively on the `remove-gmp` branch.

### M96 — certify logarithm range reduction and cache boundaries (22 October 2026)

Cache ordering and threshold-probe order remain unchanged.

Extend the EXISTING `tests/data/floatmp_log.tsv` rather
than creating a second logarithm file. Verify all 48
existing M84 source/mode/precision golden references
by a different independent certificate and append
160 new six-column rows, yielding
444 unique records; update the strict inline loader
row-count check. Preserve exact ORIGINAL source Rational
keys, with independent integer nearest/even binary input
conversion, so a broken FloatMP constructor cannot alter
the oracle lookup. 0 of 52 source/precision
visits needed a nontrivial binary input rounding.

For offline mathematical certification use native multiple precision integer arithmetic
exclusively: NO GMP, FloatMP or floating-point transcendental oracle. With B=2^1800, independently
enclose log(x) using the identity log(x)=2*atanh((x-1)/(x+1)), after reducing x=2^k*y to 1/2<=y<2.
Thus |(y-1)/(y+1)|<=1/3. Enclose log(2) independently by the convergent series 2*atanh(1/3). For
|t|<=1/3, sum k=0..1149 of the positive atanh terms t^(2k+1)/(2k+1) using outward integer floor/ceil
at each multiplication/division. The remaining positive tail is bounded above by 4*t^(2301) for
2*atanh(t) (with the outward upper power). Recover the negative log-y interval by reversing signed
endpoints, and add k times the independent log(2) interval with outward sign rules. This keeps
cancellation near x=1 under direct certification without prematurely rounding intermediate values.
For every source p-bit binary input and all four rounding modes, admit a row ONLY when the exact
rational lower and upper bounds round to the IDENTICAL binary Rational, including nearest/even
midpoint cases. All 208 comparisons certified; maximum fixed-point interval width 6912/2^1800. Range
reduction exponents: {"0":40,"1":4,"3":4,"-2":4}.

No production code, timeout, unrelated test, fixture path
or CMake change. Build and executable CI remain unverified
due to the unresolved merge conflict. Do not treat
offline mathematical certification as passing CI.
Commit exclusively on `remove-gmp`.

### M97 — certify pi and cold/warm cache behavior without native precision (22 October 2026)

Keep the original six precision visits (53, 256, 7, 1024, 128, 53 bits), including revisiting 53
bits after 1024-bit cache activity. Within each visit preserve the original mode order nearest,
upward, downward, toward-zero, nearest again, and invoke `FloatMP::pi` twice in EACH verification.
Both test assertions are unchanged: correctly rounded Rational value and exact `ARIADNE_TEST_SAME`
for consecutive cached values. Thus retain all 60 original assertions, including 30 distinct
cache-pair checks.

No additional per-constant TSV is needed. Reuse the existing
independently certified `tests/data/floatmp_atan.tsv` for the
exact source Rational 1 at all five distinct precisions and
four rounding directions (20 reference entries); the fixture
lookup is still strict for missing/duplicate keys and
expected count. Use the mathematical identity
pi = 4*atan(1), with 4 an exact power of two: scaling the
correctly rounded p-bit binary value by 4 commutes exactly
with all four rounding modes and preserves p-bit
significand precision, with no intermediate FloatMP work.

As an additional independent verification, recertify EVERY one of the 20 pi references by a DIRECT
Machin enclosure pi=16*atan(1/5)-4*atan(1/239). Form B=2^1800 outward integer intervals for each
atan using the alternating power series through k=1149 plus its first omitted positive term.
Construct the pi enclosure by outward integer interval subtraction and multiplication, and confirm
that both exact interval endpoints round to the IDENTICAL p-bit binary Rational for every mode. All
20 outcomes match 4 times the existing atan(1) fixture exactly; the direct pi enclosure width was
23036/2^1800. Certification uses only native BigInt-style multiple-precision integer arithmetic,
not GMP, FloatMP or floating-point transcendental oracles.

Only the pi block in `tests/test_float_rounding.cpp` and
this design journal are changed. No new data files,
no CMake change, no production code and no test-case
removal. The existing conflict still blocks visible CI
for M87 onward; M97 has not been compiled or executed
under CTest/CI despite the independent numeric proof.
All changes remain on `remove-gmp`.

### M98 — replace native precision get_d differential checks with certified binary64 bits (22 October 2026)

Preserve the four precision visits (53, 128, 256, 1024 bits), all seventeen original input values,
the four original modes nearest/even, downward, upward, and toward zero, and each original bit-exact
assertion: 272 conversion assertions. Preserve 16 further assertions checking signed
negative/positive zero, NaN and infinity across precisions. Keep FloatMP's original thread-local
rounding-mode restoration. The original input construction, its ordering, and all extreme binary
shifts remain unchanged.

Add only `tests/data/floatmp_get_d.tsv` with 272 strictly validated
six-column oracle rows (bits, mode, ORIGINAL source numerator,
ORIGINAL source denominator, unsigned binary64 bits, 1).
Reuse the EXISTING canonical Rational-based golden loader and
mode mapping: missing, duplicate, malformed and wrong-count
rows remain hard failures. The 64-bit expected bits are stored
as an exact decimal Integer numerator with denominator 1, which
also accommodates the sign bit, infinities, and signed zero.
The test converts the actual uint64 bit pattern to an exact
Rational for direct equality with this golden value. Add only
one accessor, one macro and one absolute CMake TSV source path;
no additional helper/source modules. Explicit exact Rational
input keys (not `Rational(FloatMP)`) ensure broken FloatMP
constructors cannot silently change the oracle lookup.

Offline oracle generation uses ONLY native BigInt arithmetic, not GMP, FloatMP or a host double.
Starting from each of the exact 17 Rational source inputs, independently round the source to a p-bit
binary real with exact integer division and ties-to-even; 11 of 68 input conversions were inexact.
Independently round the resulting stored binary real onto the normal 53-bit significand grid or, for
exponents below -1022, the subnormal 2^-1074 grid. Use exact quotient/remainder, signed directed
rounding, nearest-even tie handling, significand carries, and the binary64 overflow rule (infinity
or maximum finite according to sign and mode). Pack sign, biased exponent and fraction into
canonical unsigned 64-bit integer patterns. Explicitly check 25 independently known IEEE 754 bit
patterns covering integer halfway ties, smallest normal and subnormal, signed underflow, rounded
overflow and infinity. All 272 references were generated and checked for unique
precision/mode/source keys. Expected-value classes:
{"zero":60,"subnormal":36,"normal":152,"infinity":24,"negativeZero":24,"negativeInfinity":8}.

No production code, test input, test order, timeout or unrelated
test was modified. CI and executable regression runs remain
unverified due to the outstanding merge conflict;
correctness of the independent oracle calculation does NOT
constitute an executed C++ regression result.
All changes are committed only on `remove-gmp`.

### M99 — remove legacy precision backend from rounding tests (22 October 2026)

After the rebase of `remove-gmp` onto `main`, this commit
is based on the new M98 HEAD `f872210be8bda99d8e2f6dee85262dca5a3f3933`, not on the former
pre-rebase commit IDs.

Remove the legacy backend from `tests/test_float_rounding.cpp`
COMPLETELY: delete its C++20 concept static_assert, the two
standalone 64-bit/192-bit suite instantiations in `main()`,
and all remaining code/comment textual references. Do not
instantiate or check its behavior anywhere in this test file.
Retain the DoublePrecision concept static_assert, the native
MultiplePrecision concept static_assert, the FloatDP suite,
and both original FloatMP suites (64 and 192 bits), including
their full generic test-method order and content.

Preserve cross-type conversion semantics rather than dropping
the old three-assertion FloatDP conversion regression. Use the
supported `FloatDP(FloatMP, rounding, DoublePrecision())`
constructor to convert 100-bit native values computed by
rounding exact 1/3 downward and upward. Verify the 53-bit
downward result is strictly below the 100-bit native
downward source, the 53-bit upward result is strictly above
the 100-bit native upward source, and upward DP > downward
DP. The ordering is checked with exact Rational conversion
for both operands so it does not depend on undocumented
cross-backend operator overloads. Retain all THREE original
assertion sites while extending conversion coverage to
native-to-DoublePrecision.

The former generic precision-regression guard checking for
non-DoublePrecision is now explicitly keyed to
`Same<PR,MultiplePrecision>`; all native precision/mode
coverage (including 2,7,24,53,113,256,1024 bits)
is retained, with no test-order or input change. Comments
were updated to match the reduced set of live backends.

This is intentionally scoped to that single test module; other tests still require independent
native migrations, including GMP-backed arithmetic oracles. No production code, CMake, TSV datasets,
timeout or any other test module was changed. Because the rebase and merge status must be validated
by actual build/CI runs, the M99 compiled regression result is NOT claimed as verified at commit
time.

### M100 — migrate FloatMPproximation coverage to FloatMP (22 October 2026)

In `tests/test_float_approximation.cpp`, replace the MultiplePrecision C++20 concept assertion with
the MultiplePrecision concept assertion, and replace the former 128-bit backend suite with the same
full `TestFloatMPproximation<MultiplePrecision>` suite at 128 bits. Keep the complete original
generic test sequence for header API, conversions, arithmetic and comparisons, without deleting
assertions, modes, or test inputs.

In the existing FloatDP cross-backend approximation
conversion test, substitute a
`FloatMPApproximation(1, MultiplePrecision(128_bits))`
source for the old backend source, retaining the
`FloatDPApproximation` construction and its exact
`raw() == FloatDP(1)` assertion. In the native suite,
retain the reverse DP-approximation-to-FloatMP check.
Include the complete `numeric/floatmp.hpp` header.

No production, CMake, fixture, timeout or other test module change. Compilation and runtime results
are not inferred from source review: CI status must be checked separately. Work is restricted to the
rebased `remove-gmp` branch.

### M101 — resolve missing FloatMP approximation linker symbols (22 October 2026)

A full macOS arm64 Release link of `tests/test_float_approximation`
after M100 fails with five unresolved symbols, all in
`Approximation<FloatMP>`: constructors from
`LowerBound<FloatMP>`, `UpperBound<FloatMP>`,
`Bounds<FloatMP>`, `Error<FloatMP>`, and
conversion to `ApproximateNumber`.

This is a LIBRARY explicit-instantiation gap, not a wrong test expectation or an unsupported
numerical behavior. The constructor and conversion templates already have real implementations in
`include/numeric/float_approximation.tpl.hpp`.

Fix exclusively `src/float_approximation.cpp` by explicitly
instantiating the FOUR remaining conversion constructors for
`Approximation<FloatMP>` and its
`operator ApproximateNumber() const`. Place the conversion
operator instantiation AFTER the already defined
`class_name<Approximation<FloatMP>>` specialization because
the NumberWrapper-backed generic conversion requires that
specialization. Keep the two previously instantiated native
constructors and legacy production code intact; only add the
five required symbols. Do not explicitly instantiate the whole
Approximation<FloatMP> class or modify its numerical behavior.

KEEP the entire M100 FloatMP approximation suite and all
its original generic assertion sites, including generic number,
lower/upper/bounds/error conversions and cross-precision paths;
do not silence the link error by removing coverage. No test,
CMake, fixture, timeout, or other production file changes.
A remote source/ABI audit confirms the five missing symbols
are declared and template-defined; compilation and regression
results still require actual CI/build and are NOT asserted here.
Working branch: `remove-gmp`, parent HEAD `f9802f5a4e8d4d8d26e8c4f7a1f01291a48c0c81`.

### M102 — make native approximation generic conversion link on MSVC (22 October 2026)

The user reports the Windows x64 MSVC 14.51 linker STILL fails
after M101: the ONLY remaining missing external in
`tests/test_float_approximation.exe` is
`Approximation<FloatMP>::operator ApproximateNumber() const`
(LNK2019/LNK1120). Unlike the four missing conversion
constructors, the M101 bare explicit-instantiation definition
in `src/float_approximation.cpp` did not provide a
linkable symbol in the reported MSVC build.

This makes the native conversion an ordinary non-discardable library definition in the same source
module and compilation context as its two existing counterparts. Delete only the competing explicit
instantiation of that operator from `src/float_approximation.cpp`, to avoid duplicate/competing
definitions across translation units. Keep ALL six pre-existing native constructor instantiations
and legacy production conversions unchanged.

The test suite, its generic() and assignment checks, CMake,
TSV fixtures and timeouts are entirely unmodified. Do NOT
remove or skip any native approximation assertions; the
problem is a missing production linkage symbol, not an
invalid expected value. Source-level verification confirms
exactly one native out-of-line specialization and no
competing explicit instantiation. Since Windows executable
CI is not available from this editing context, the actual
MSVC link must still be rerun to confirm resolution.
Parent commit is `6da78909b92eb6577d32349cc364a467c2cb9c7e` on rebased `remove-gmp`.

### M103 — precompute short-owned BigUnsigned division oracles (22 October 2026)

No loop counts were modified; a proposed sampling/repetition
reduction was CANCELLED before any commit. Migrate only
`test_short_owned_division()` from live GMP/mpz oracle calls
to frozen independently calculated results as requested.

Retain all original 6*6*24 = 864 original visits,
the same seeded `std::mt19937_64(0xB74D1A1DEULL)`,
all six mode%6 input mutation families, exactly the original
test ordering, divide-by-zero exception checks for both quot
and rem, and the separate moved-from-inline regression.
The TSV `tests/data/big_unsigned_short_div.tsv`
provides seven columns: original n, original m, original
mode, original numerator (canonical lowercase hexadecimal),
original denominator, expected quotient, expected remainder.
For zero denominator, the last two fields are both "-".
716 live divisions and 148 zero-denominator
exception visits are present. Strict sequential source-key
verification rejects missing, malformed, out-of-order and
extra fixture records. Both ORIGINAL operands are checked
against the fixture, including those with zero denominator.

Generate independent fixtures using ONLY native multiple precision integer arithmetic: implement
the standardized mt19937_64 recurrence and verify its first two outputs at seed 5489 against
published standard test vectors (14514284786278117030, 4620546740167642908). At every original
input, compute q=a/b and r=a%b using exact integers and certify 0<=r<b and a=b*q+r. No GMP, FloatMP,
BigUnsigned or floating-point arithmetic is used to obtain the oracle. The C++ test decodes
hexadecimal nibbles directly into uint64 limbs, not via the production decimal parser. Each
precomputed check retains four semantic assertions: exact numeric comparison, zero status, exact bit
length computed from source hex, and canonical highest limb. The two source operands are also
checked unconditionally.

This is the FIRST incremental migration of the large
`test_big_unsigned.cpp` file. All OTHER mpz-based blocks
remain unchanged and still need migration; the test is
not yet GMP-free. No iteration reduction, unrelated test,
production code, fixture path or timeout alteration.
Add one absolute CMake source-path definition for the
new fixture. Performance must be MEASURED under TSan;
the user goal is a roughly 10x reduction from 18 seconds,
not a verified outcome of this source change.
Parent HEAD: `98130207350c7cbd210f80484173522869b07c5a`.

### M104 — Immutable source-keyed exact unsigned-power oracles (22 October 2026)

Eliminate all ten GMP/mpz call sites from `test_power()` only,
replacing them with immutable independently generated golden rows
at `tests/data/big_unsigned_power.tsv`. Do NOT reduce any
iterations or remove any assertion sites. Keep the complete
10 limb counts x 12 modes x 12 exponents = 1440
matrix; retain all 16 irregular-base exponent cases and
57 conservative 1024-bit cutoff-boundary cases (including
duplicate exponent visits when 1024/bits = 0). Altogether 1513
sequential source-keyed fixture rows are checked. Each row holds
kind, original count/bits, original mode, exponent, exact original
operand hex, and exact expected result hex.

The initial standard-mt19937_64 sequence is recreated
independently using native BigInt, verified against the known
seed-5489 output vector before generating the fixture with
original 0xB7400A11 seed and exact original input mutations.
Every expected power has TWO independent native-integer
calculations: built-in BigInt exponentiation and explicit
binary repeated squaring. They agreed on all 1513
rows (max exponent 1025, max result bit length 18496).
The golden C++ reader rejects missing, wrong-order and extra
rows, checks the original input, and compares the computed
power with the precomputed exact result, each using four
existing semantic assertions (exact equality, zero status,
bit length, canonical top limb).

For boundary inputs create 2^bits-1 directly using C++
uint64 limbs rather than a GMP import/export round trip;
all 19 original bit sizes and all 3 per-size exponent visits
remain exactly unchanged. No GMP runtime oracle occurs
inside the migrated power block. The OTHER test blocks
and their existing GMP dependencies are NOT yet migrated.
Add only one absolute path CMake definition. No production
change, timeout or loop change. TSan timing/CI results
require real runs; the 10x goal is not claimed achieved.
Parent `b5ecc37e34037457c869ebc1b1b4abf1a859afcd`, branch `remove-gmp`.
### M105 — remove GMP arithmetic from FloatMP integral rounding (23 October 2026)


- The signed `std::int64_t` FloatMP constructor now passes through the
  native `Integer` signed-magnitude implementation and
  `from_native_ratio`, rather than allocating/importing a temporary
  `mpz_t`. `INT64_MIN` is handled without signed negation.
- `floor`, `ceil` and `round` use the existing native
  `BigUnsigned` limb shifts, low-bit detection and integer
  construction. Signed zeros, negative values, ties away from zero and
  the minimum signed exponent retain their existing contracts.
- The three functions still export the *stored* `mpz_t` significand
  through `integer_from_gmp` once. That is an interim storage
  adapter, not GMP arithmetic: the full `FloatMP::_significand`
  migration remains outstanding.
- Dedicated native tests cover half ties, signed zero, negative floor
  and ceiling, `INT64_MIN`, and extremal binary exponents; no test
  or golden oracle is weakened, removed or rewritten to self-compare.
- This step is source-reviewed only until cross-platform CI runs.

### M106 — native signed/unsigned arithmetic in FloatMP core (23 October 2026)

On `numeric/main`, the former GMP operations inside FloatMP's addition/subtraction (including signed
far-exponent sticky adjustment), multiplication, division, fused multiply-add and precision
conversion are replaced with existing native types:
- `Integer` for signed aligned accumulators and exact signed offsets;
- `BigUnsigned` for strictly nonnegative significand shifts, sums, differences, products, and the
quotient/remainder kernel already present in `from_native_ratio`. The transitional `mpz_t
_significand` still requires `integer_from_gmp` and `integer_to_gmp` at storage boundaries. In
particular, no generic `BigUnsigned` signed arithmetic layer has been introduced.

The published change preserves the existing single-rounding path and
its independent TSV oracle tests; cross-platform CI confirmation
is required before asserting behavioral equivalence. The next
dedicated phase will replace the owned `mpz_t` storage and then
the remaining `mpq_t` series intermediates with `Rational`.

### M107 — native BigUnsigned integer square root (23 October 2026)

On `numeric/feature/bigunsigned-isqrt` off main `9f88d003`, `isqrt(BigUnsigned const&)` computes the
canonical floor square root with only native BigUnsigned operations. It starts above the true square
root at 2^ceil(bit_length/2), applies monotone integer Newton steps `x <- floor((x +
floor(n/x))/2)`, and stops when the next iterate does not decrease. The input is borrowed and
unchanged; zero returns zero. No GMP call, platform-specific kernel or third-party arithmetic is
introduced in production.

`test_big_unsigned` reads `big_unsigned_sqrt.tsv` with frozen
original-input/floor-root pairs generated by an independent JavaScript
BigInt digit-pair restoring oracle, cross-checked against a second
BigInt binary-search reference. The test compares exact canonical
values and verifies the square bounds and operand immutability.
This new test uses no GMP at runtime. Older unrelated GMP differential
tests are retained unchanged.

`benchmark_big_unsigned_arithmetic` adds an owning-only `isqrt`
versus `mpz_sqrt` row on identical input magnitudes, with validation
outside timed loops and the same reduced iteration count per bit size.
GMP remains exclusively the comparative implementation in this new
benchmark block. The preallocated aggregate excludes the new row.
This phase does not replace FloatMP's owned `mpz_t` significand,
alter its rounding, or weaken any existing oracle/benchmark workload.
Benchmark timings and full cross-platform test results remain to
be measured by actual builds/CI; no performance claim is made.

### M108 — canonical square-root remainder, oracle and CI correction (23 October 2026)

Follow-up to M107: the public BigUnsigned magnitude layer now exposes
`sqrtrem(n)` in addition to `isqrt(n)`. Both use the same GMP-free
integer Newton root kernel. The first computes
`n = root*root + remainder` with `0 <= remainder <= 2*root`, while
`isqrt` omits the final square/subtract expense when the remainder
is unnecessary. The remainder permits FloatMP to retain the proven
nearest-rounding predicate `remainder > root`; float storage and
rounding are not yet changed. The original cached divisions and
initialization remain unchanged.

The existing independent, fixed `big_unsigned_sqrt.tsv` oracle is
upgraded from input/root pairs to input/root/remainder triples.
All 161 original input magnitudes remain present, in the same order.
The digits and roots are independently recomputed from restoring
radix-4 binary-pair BigInt arithmetic and cross-checked against
a separate binary-search root oracle; the remainder is taken from
the restoring accumulator and checked against exact independent
`n-root^2`. The C++ test asserts exact canonical triples, exact
square/remainder bounds and operand immutability, WITHOUT calling
GMP for this new test. Other GMP differential tests remain unchanged.

The original test's variable named `result` conflicted with an
internal declaration inside `ARIADNE_TEST_ASSERT` under `-Wshadow
-Werror`, causing the AppleClang ARM64 CI compile failure.
It is renamed to `root` without weakening that macro or any
assertions. The owning-only integrated benchmark adds
`sqrtrem`/ `mpz_sqrtrem` on the same inputs and the same
iteration/sample count as `isqrt`/ `mpz_sqrt`, with two-result
ownership matched and correctness verified only outside timing.
Do not assert performance parity before same-host timing.
This commit is intended for numeric/main directly, as requested.

### M109 — balanced divide-and-conquer BigUnsigned integer square root (23 October 2026)

User-provided same-host integrated benchmark after M108 (owning operations,
ns per call, 20000 iterations/31 median samples): isqrt/native versus GMP
was 58.071/19.146 at 53 bits, 134.179/20.317 at 128,
318.333/48.242 at 256, 2651.100/178.733 at 1024 and
6801.533/287.534 at 2048. sqrtrem was 71.698/34.138,
145.817/34.858, 333.725/67.250, 2729.400/169.033 and
7042.066/310.400 respectively. The 2048-bit isqrt slowdown was
23.655x. This is the PRE-CHANGE baseline, not an estimate of M109.

Replace full-precision repeated Newton division with balanced binary
divide-and-conquer square root. Split the original unsigned n into
high*B^2+mid*B+low for B=2^k, k=floor(ceil(bit_length(n)/2)/2).
Compute (s,r)=sqrtrem(high), let numerator=r*B+mid, then
q=min(B-1,floor(numerator/(2*s))). The proposed root is s*B+q;
derive its exact residual as
((numerator-2*s*q)*B+low)-q*q.
If that residual is negative, decrement root by one and add
2*(s*B+q)-1 to the remainder. Since balanced splitting guarantees
s>=B/2, at most one decrement is needed. The recursion halves the
operand bit length at each step and requires only one division per
recursion level, on substantially smaller operands. It does not
construct n as a temporary owned BigUnsigned at every level and
never imports/export GMP limbs.

The recursive implementation is shared by isqrt and sqrtrem: isqrt
does not materialize the final remainder, while sqrtrem returns
the exact canonical pair. For a single 64-bit limb use an approximate
double square root corrected through exact integer quotient checks;
on GCC/Clang 128-bit-capable targets use a long-double estimate with
two 128-bit Newton corrections and exact comparisons for two-limb
inputs. The floating estimate is not the mathematical oracle and does
not affect correctness. Other C++20 platforms use the portable
recursive algorithm, with no compiler- or architecture-dependent
semantic differences.

Keep the 161 independent integer sqrt/root/remainder TSV oracle rows,
input order, original C++ assertions and the integrated benchmark
corpus and timing protocol byte-for-byte unchanged. A separate
5,076-case BigInt radix-4 restoring and exact-bound model validated
the recursive arithmetic on boundary and random inputs through
4096 bits. A standalone strict-warning Clang C++20 test validated
one million random 64-/128-bit integer specializations against exact
multiprecision inequalities; this is not a full project build.
Actual production build, cross-platform CI and repeat same-host
performance measurements remain pending; no M109 speedup is claimed.

### M110 — reuse trial-digit Euclidean remainder in BigUnsigned sqrt (23 October 2026)

The user measured the M109 divide-and-conquer version on the same
20000-iteration, 31-sample integrated arithmetic benchmark, providing
the first measured post-M109 comparison. Isqrt owning native/GMP ns:
53 bits 3.442/19.156, 128 bits 26.471/20.350,
256 bits 148.233/47.650, 1024 bits 953.667/172.934,
2048 bits 1885.466/291.400. Sqrtrem native/GMP ns:
53 bits 3.633/33.998, 128 bits 33.312/34.921,
256 bits 169.958/67.375, 1024 bits 982.866/168.966,
2048 bits 1992.333/311.600. The remaining M109 isqrt
slowdown at 2048 bits is 6.470x; GMP parity is NOT achieved.

Source inspection revealed the same expensive redundant calculation
at every recursive step: compute q=quot(numerator,2*s), discard
the division's remainder, then reconstruct it by
numerator-(2*s)*q. M110 instead uses native divrem(numerator,2*s)
to obtain q and its remainder in one invocation, then forms
the next residual as (division_remainder << k)+low-q*q.
Thus one multiprecision product and one subtraction per recursive
level are removed. The exceptional case q>=B remains exactly
handled: after clamping q to B-1, add (2*s)*(old_q-(B-1))
to the returned remainder, ensuring no incorrect implicit reuse
of the original quotient's remainder. This branch is uncommon,
but required for exactness and is not omitted as a speed shortcut.

An independent BigInt recurrence check on 4,750 random positive
integers at irregular 129-4096-bit widths matched the exact
binary-search square root and nonnegative remainder. No oracle,
existing test, benchmark input, iteration count, comparison lifetime
or FloatMP semantic path was modified in this change.
AppleClang/GCC/MSVC production compilation and actual same-host
benchmark timings of M110 remain pending; no performance
improvement is claimed until those measurements.

### M111 — owning-only integrated arithmetic benchmark and aligned sqrt chunks (23 October 2026)

The next user-supplied M110 benchmark measured isqrt native/GMP
3.427/19.133, 26.408/20.358, 139.692/47.808,
906.367/173.266 and 1810.800/309.467 ns respectively
for 53/128/256/1024/2048 bits. Sqrtrem native/GMP measured
3.629/34.325, 33.229/34.867, 164.758/67.358,
934.266/168.800, 1914.134/323.666 ns. M110 remains
5.85x GMP at 2048 bits for isqrt and 5.91x for sqrtrem.

The integrated BigUnsigned arithmetic benchmark is simplified
as explicitly requested: remove all preallocated timings,
preallocated per-operation fields and aggregate statistics.
Measure native and GMP operations exclusively on equal-lifetime
owning paths, including compare as a nonallocating operation;
retain exact independent GMP verification before/after timing,
identical operand bit-size pools, iterations and sample count.
Print Native, GMP and Native/GMP columns; the overall owning
aggregate remains. No zero-input or regression oracle is weakened.

The square-root recursion now detects k divisible by 64 and
concatenates canonical lower and upper limb views directly into
one owned result. This avoids the shifts, extra extracted chunk
objects, and additions needed to compose the numerator,
candidate and residual, with no new architectural instruction
or GMP call. Non-limb-aligned widths still use the established
general algorithm. The concatenation primitive is private to
BigUnsigned, and the public isqrt/sqrtrem contract, frozen
161-triple sqrt oracle, and benchmark input corpus remain unchanged.
The production C++ CI and measured same-host performance for
this implementation must be checked before any speedup claim.

### M112 — native Integer square root and shared independent oracle (23 October 2026)

The signed Integer front-end now exposes `isqrt(Integer const&)`
and `sqrtrem(Integer const&)`. Negative inputs throw
`std::domain_error` before invoking any unsigned operation;
zero and positive values delegate directly to the shared
`BigUnsigned` integer square-root kernels. Both outputs are
canonical, nonnegative Integer magnitudes, with
`n = root*root + remainder` and `0 <= remainder <= 2*root`.
This adds no GMP arithmetic or duplicated signed sqrt algorithm.

`test_integer` reuses ALL 161 source-keyed independent hexadecimal
triples in `tests/data/big_unsigned_sqrt.tsv`, using a dedicated
hex-to-BigUnsigned parser. Both result magnitudes are matched to the
frozen external root and remainder, and additional algebraic bounds,
input immutability, signed negative rejection, and canonicalized
negative-zero behavior are checked. The new test block does NOT
use GMP or call production arithmetic to generate its expected values.
The legacy test suite and fixture content remain unchanged.

The existing owning-only
`benchmark_big_unsigned_arithmetic` now includes separately
labelled `int_isqrt` and `int_sqrtrem` comparisons against
`mpz_sqrt` and `mpz_sqrtrem`, using identical positive
operand magnitudes, iteration counts, and owned result lifetimes.
Comparative GMP checks run outside timing. The preallocated columns
are not reintroduced and no existing measurements are removed.
Actual cross-platform CI and same-host performance results remain
to be collected; no new performance parity claim is made.

### M113 — move Integer square-root comparisons into the existing Integer benchmark (23 October 2026)

Correct the M112 benchmark placement: `benchmark_big_unsigned_arithmetic`
must measure only unsigned primitives. Drop its temporary
`int_isqrt` and `int_sqrtrem` rows, associated Integer include,
and owning Integer input setup, restoring the original nine unsigned
measurements per bit width. The earlier choice duplicated the
Integer backend benchmarking infrastructure in the wrong executable.

Use the established `benchmark_compare_integer_backends` and its
shared `benchmark_exact_arithmetic_workload.hpp` instead. Extend
`IntegerOperations` and `GmpIntegerOperations` with separate
`isqrt`/ `sqrtrem` callbacks. For native, invoke the newly added
Integer functions; for GMP, invoke the direct `mpz_sqrt` and
`mpz_sqrtrem` kernels, each producing fresh owned RAII results.
Precompute 32 positive inputs from the absolute values of the
existing signed Integer `a` corpus before timing, and verify that
native and GMP receive exactly identical positive values.
The original signed operation inputs and every previous operation
remain unchanged. GMP is never used to supply an expected value
for any new unit test: the independent 161-triple oracle in
`test_integer.cpp` remains the test oracle.

Update the shared exact-value comparison to serialize both values
of each sqrtrem result pair, and adjust the benchmark's required
Integer operation count from 14 to 16. The existing code performs
the full numerical differential check outside measured loops;
neither benchmark adds a new test case that self-compares its
production output. This makes the operations visible in both the
Integer comparison and the shared Integer absolute benchmark,
without affecting Rational's 15-operation corpus.

CI compilation, test execution, and actual same-host timing for this
reorganization remain to be confirmed; no benchmark performance
claims are made on an unmeasured revision.

### M114 — tight quotient division and exact binary64-seeded 128-bit sqrt (23 October 2026)

The source after M113 still computes all large roots with a
balanced divide-and-conquer digit recurrence. This step preserves
its split, quotient/remainder formula, one-step correction, public
interfaces, signed Integer wrappers and both independent test oracles.

The 65..128-bit native specialization previously computed an
approximate long-double square root followed by two unsigned-128
Newton divisions and two exact quotient comparisons. Replace it
with a binary64 square-root seed, exactly bounded by the binary64
representation of 2^64, a single unsigned-128 Newton refinement,
and exact 128-bit product comparisons to restore the floor.
No correctness decision is based on floating-point rounding;
any finite positive seed is corrected to the exact root. This avoids
both the long-double library square root and extra wide divisions.
A strict -Wall -Wextra -Wpedantic -Werror C++20 standalone harness
compared both versions over more than 2.75 million 128-bit values,
including random limbs, adversarial upper limbs and exact squares
plus/minus one. On its local x86-64 Clang host the isolated path
measured 69.7 ns before and 11.3 ns after (not the integrated
benchmark, not a cross-platform speed claim).

At larger widths, instead of the public divrem() convenience
wrapper (which reserves a.size() output limbs for the quotient),
the shared sqrt recursion now calls the unchanged private
divrem_selected_into<true,true> division kernel with the exact
quotient length max(0,n-m+1), remainder length min(n,m), and
preallocated scratch. A single Scratch instance is passed down
the root recursion; its workspace grows only as required and
is reused after the child has completed. No change is made to
the general public divrem contract or any other division caller.
The existing 161 precomputed restoring-digit triples remain
the unit-test oracle, and benchmark workloads / iteration counts
remain exactly unchanged. Actual production CI and cross-platform
integrated benchmark medians must be verified before any claim
of a measured full-workload improvement.

### M115 — halve square-root trial division operands without changing exact remainder (23 October 2026)

The user's integrated `benchmark_compare_integer_backends` on 53/128/256/1024
bits (20,000 iterations, 31 samples) measured the M114 Integer wrapper:
isqrt native/GMP 8.542/19.171, 13.133/20.979, 90.829/45.771,
514.465/167.662 ns; sqrtrem native/GMP 8.192/41.475,
16.656/42.958, 94.596/70.042, 552.362/175.402 ns.
The 1024-bit sqrtrem slowdown was 3.149x. This is M114's
PRE-CHANGE baseline, not a M115 performance prediction.

The exact divide-and-conquer digit recurrence needs
q=floor(N/(2*s)), rho=N mod (2*s), where s is the already
computed root of the high chunk. Since s>0,
q=floor(floor(N/2)/s), and
rho=2*(floor(N/2) mod s) + (N mod 2).
Compute the quotient/remainder with the existing private tight
division API on floor(N/2) and s, then reconstruct the original
rho with a left shift and low-bit insertion into the owned buffer.
This completely removes construction of the one-bit-wider
divisor 2*s. It is especially beneficial when s is one 64-bit
limb but 2*s has two limbs: the existing tuned one-limb division
kernel can then replace the general Knuth divisor path.

The rare q>=B clamping branch remains EXACT: add
2*s*(old_q-(B-1)) to the remainder before the usual
root/remainder correction. The public BigUnsigned/Integer
contracts, unsigned and signed oracle fixture, benchmark
inputs, output pairs, lifetime policy, and 16-operation
Integer comparison remain unchanged.

A separate BigInt mathematical implementation checked
2,660 independent 129..4096-bit random inputs and the full
161-row frozen restoring-digit reference fixture, including
15 trial-digit clamp occurrences and exact remainder validation.
This establishes the recurrence algebra, not successful C++
compilation of the new code. Production CI and same-host
timings for M115 must still be checked before concluding that
the lower-level division optimization improved overall results.

### M117 — native FloatMP square root before significand storage migration (23 October 2026)

`FloatMP::sqrt` now uses the established GMP-free `BigUnsigned::sqrtrem`
to compute the exact scaled root and remainder and uses the native
strict comparison `remainder > root` to implement nearest rounding.
All four directed modes, exponent parity and carry normalization retain
the original branches. The existing `mpz_sqrtrem`, GMP intermediate
root and remainder and their manual cleanup are removed from this
operation. The input's transitional `mpz_t` significand crosses
one `integer_from_gmp` boundary and the final native root crosses
one `integer_to_gmp` boundary. No public method or data layout is
altered yet: the full switch of FloatMP::_significand from `mpz_t`
to `BigUnsigned` also requires migrating its formatting, conversion,
comparison, next/previous, exponent, and transcendental helpers.
No inference of GMP-free FloatMP storage is made.

This commit is intentionally narrow: the build environment cannot check out and compile the project
from this session. CI has to confirm the new code and the independent FloatMP test/independent exact
oracles-oracle regressions. Do not regard algebraic equivalence alone as successful test execution.

### M118 — native exact FloatMP integer-power significand (23 October 2026)

After the native `sqrtrem` change (M117), migrate the exact nonnegative
integer-power significand in `FloatMP::pow` from direct
`mpz_pow_ui(result._significand, value._significand, degree)` to
`pow(BigUnsigned, uint64_t)`. The existing signed parity rule,
checked exponent multiplication and a single final
`round_scaled_integer` call remain unchanged. For now the
existing positive `mpz_t` significand is imported once and the
result is exported once, pending the actual BigUnsigned storage
migration. The unusual exponent-overflow/rational fallback remains
unchanged. The function does not call GMP for the power arithmetic.

The earlier attempt to switch `FloatMP::_significand` to BigUnsigned
touches many dependent call sites (normalization, comparisons, directed
double conversion, neighbors, decimal, exact rational bridges and
separate certified transcendental GMP boundaries). That unpublished
header prototype was NOT applied to main, because there was no
complete compiled/validated corresponding source conversion. Avoid
mistaking the staged native operation conversions for completion of
the storage migration. The new power path and existing tests still
require compilation and CI confirmation, plus performance measurements
before any speed claim.

### M119 — replace FloatMP mpz_t significand with BigUnsigned (23 October 2026)

This change replaces the storage member `FloatMP::_significand` from
`mpz_t` to an owned canonical `BigUnsigned`. Its public
`significand()` observer now returns `BigUnsigned const&` instead
of `mpz_srcptr`. Native value copy/move/swap/destruction take the
place of the old GMP lifetime calls. The sign, finite/inf/nan kind,
precision and signed 64-bit exponent remain independent metadata.

The native magnitude path now covers: constructing/rounding from
Integer/Rational, round_scaled_integer with exact guard/sticky/LSB
tests, from_native_ratio, add/sub including far-exponent signed-sticky
special cases, mul, div, fused multiply-add, pow, sqrtrem-based sqrt,
rescale to another precision, Dyadic/Rational export, signed integral
floor/ceil/round, cmp between unequal exponents using truncated
unsigned limbs and nonzero discarded-bit detection, correctly rounded
IEEE binary64 get_d, and next/previous including exponent edges.
The preexisting legacy `from_ratio(mpz_srcptr,...)`,
`from_rational(mpq_srcptr,...)` and `to_rational(mpq_ptr)`
remain *boundary adapters*: incoming/outgoing GMP rationals or
integers are converted exactly where needed, but no GMP object
backs the FloatMP significand.

In the predecessor of an exact power of two, normalization requires
the p-bit integer `2^p-1` and one less exponent, independently of
sign. The previous `mpz_setbit` followed by an extra decrement did
not yield that exact normalized predecessor. The native
implementation sets `2^p-1` directly. The newly added dedicated
`test_floatmp_native_significand_storage` has independent fixed
expected bit patterns (not GMP) at 7, 53, 128 and 256 precision
bits, including positive/negative powers of two, immediate neighbors,
native value copy/assignment, signed zero and extreme finite
significands. Existing independent directed-rounding fixtures and
certified regression oracles are not altered.

IMPORTANT scope boundary: this removes GMP storage from FloatMP
itself, NOT every last GMP call in `src/floatmp.cpp`. Decimal
printing and the legacy pointer interfaces still call GMP at exact
representation boundaries, and certified transcendental interval
kernels still own `mpq_t`/`mpz_t` scratch and caches. Those
are separately tracked future conversions to native Rational/Integer.
The main FloatMP value operations no longer call GMP on a
`_significand` operand, as checked across the source and header.

The workspace available for this edit cannot resolve github.com
to clone the complete project and run the whole C++ build. The
source replacement was statically checked for all GMP calls
directly accessing the significand, and the new tests were
added, but neither full compiler nor integration test success
has yet been established. Treat CI as mandatory validation, and
correct any compile failures or semantic regressions before
claiming the migration is verified.

### M120 — eliminate FloatMP GMP-pointer legacy interfaces (23 October 2026)

Audit the storage conversion committed in M119. There are four
obsolete members with GMP pointer signatures:
`from_integer(mpz_srcptr)` (no callers),
`from_ratio(mpz_srcptr,mpz_srcptr,...)` (only called by the
power exponent-overflow fallback),
`from_rational(mpq_srcptr,...)` (only called by certified
exp/log/trigonometric interval rounding), and
`to_rational(mpq_ptr)` (only used by the same fallback and by
the private `Fraction(FloatMP)` constructor). No other code
in the repository calls these methods.

Remove all four declarations and definitions. Remove
`#include <gmp.h>` from the public FloatMP header. The native
`shift_amount` now returns `std::size_t` and checks both the
nonnegative-domain and the target-size representability without
any GMP bit-count types; every remaining call shifts a native
BigUnsigned. The public `significand()` remains a
`BigUnsigned const&`.

The rare exponent-overflow fallback of `FloatMP::pow`
now computes the exact `Rational(value)`, evaluates
`pow(Rational,Nat)` using existing native arithmetic, then
rounds exactly once via the public Rational constructor.
This preserves the old mathematical operation and leaves the
usual fast path untouched, without allocating mpq_t/mpz_t
temporaries or retaining a pointer bridge.

The certified interval code's internally GMP-backed `Fraction`
continues to exist (migration of transcendentals is separate).
Its `Fraction(FloatMP const&)` constructor now uses the
public native Rational conversion and the existing
`rational_to_gmp` boundary helper, instead of calling
`FloatMP::to_rational(mpq_ptr)`. Its new `native()` method
converts an interval endpoint's exact GMP numerator and
denominator to native Integer/Rational. Both the exp/log
certification and the trigonometric certification use
`FloatMP(endpoint.native(),mode,PrecisionType(bits))` for
their lower/upper candidates. Those paths retain the
original exact interval enclosure and single directed
rounding; numerical oracle semantics are unchanged.
The native finite FloatMP representation never stores GMP
pointers, and its API contains no GMP types.

Remaining explicit GMP dependencies are inside the
`Fraction` and fixed-point certified transcendental
algorithms and the decimal formatting implementation,
not legacy FloatMP API methods. Removing these algorithms'
GMP use will require a separate reimplementation and
semantic oracle checks.

The existing FloatMP independent directed-bound and
transcendental regression suites must validate this change.
CI compilation and test results for M120 are pending; the
local environment cannot clone the entire repository due
lack of GitHub DNS access. Do not claim the tests passed
without a CI result.

### M121 — eliminate M120 certified-interval GCD performance regression (23 October 2026)

User reported a substantial slowdown at all precisions following
M120 (commit c38e3e23). Root cause verified in its diff:
the certified transcendental endpoints previously went directly
through FloatMP::from_rational(mpq_srcptr) (the dyadic case skipped
division entirely; otherwise it imported two Integer operands and
performed one exact native division/rounding). M120 instead called
Fraction::native(), constructing an owning canonical Rational from
both mpq components, then FloatMP(Rational,mode,precision).
Canonicalizing Rational incurs a potentially very large GCD and
additional allocation/copying on BOTH interval endpoints, on
EVERY repeated certification iteration. M120 additionally made
Fraction(FloatMP) convert through a canonical Rational, causing
another unnecessary GCD before all transcendental evaluations.
These intermediate gcd reductions are not needed mathematically:
the exact ratio need not be reduced before correctly-rounded division.

M121 adds a GMP-free PUBLIC static FloatMP::from_ratio overload
taking two native Integer operands, rounding mode and precision.
It delegates immediately to the existing private from_native_ratio
engine (including its exact power-of-two denominator fast path),
without a canonical Rational intermediate. Fraction::rounded
imports the two internally stored mpq fields to native Integer and
calls this new entrypoint; the four exp/log/trigonometry certification
endpoint calls now use Fraction::rounded, removing the previously
introduced gcd path. Fraction(FloatMP) again exports the native
binary significand/exponent DIRECTLY to its private GMP-backed
interval state and canonicalizes there, restoring the original
fast-path complexity without exposing GMP in the FloatMP API.
Sign handling, nonfinite rejection and exponent shift bounds are
preserved. All interval calculations and branch/bounds semantics
remain unchanged.

The new native factory also has independent fixed arithmetic
assertions at 7 bits for +1/3, -1/3, 5/8, upward/downward tie
direction, signed denominators, a deliberately UNREDUCED
2^256/(3*2^256), and zero denominator rejection. Existing
source-keyed independent transcendental and rounding oracles are
not changed.

The remaining internal Fraction and interval algorithms in floatmp.cpp still contain GMP; these must
be migrated separately to native Integer/Rational/BigUnsigned without reintroducing costly generic
normalization on high-frequency paths. Do not rewrite these complex interval algorithms together
with the performance repair.

Performance recovery must be measured on the same host using the
same precision workload and sample protocol. C++ compilation,
independent correctness regressions, sanitizer runs and measured
speedups are pending; algebraic analysis alone is not validation.

### M122 — native decimal formatting and independent binary64 display (23 October 2026)

FloatMP's fixed-decimal formatter now works directly from its exact
BigUnsigned significand and signed binary exponent. It calculates
the decimal scaled numerator and denominator using native shifts,
pow(10,places), multiplication, divrem, and exactly one directed
nearest-even/upward/downward/toward-zero decision on the Euclidean
remainder. It keeps canonical signed-zero, infinity, NaN and the
existing string formatting convention (including the decimal point
for zero places). This removes GMP from the ordinary FloatMP decimal
formatting path and drops the unused rational_gmp_bridge header there.

Builtin rounding tags are mapped explicitly.

New source-keyed tests assert exact decimal outputs for 1/8, 3/8, negative 1/8, ties-to-even and
directed modes, signed zero, infinity and NaN. The FloatDP tests check exact decimal ties and
negative zero separately. These are fixed mathematical expectations, not GMP or another native
floating implementation as oracle. Unrelated regression cases and existing benchmarks remain
unchanged.

Do not call the strict migration complete. Cross-platform builds, unit tests and performance
benchmark comparison are still required.

### M123 — use public FloatDP exact-binary64 constructors in decimal tests (23 October 2026)

**Relocated to the FloatDP journal.** This M123 test-constructor
compatibility fix belongs to the binary64 backend and is documented
in [`floatdp_design.md`](floatdp_design.md). The historical M123
identifier is retained here as a navigation reference only.

### M124 — native fixed-point exp series with reusable limb buffers (23 October 2026)

The certified exponential Taylor evaluator migrates its hot fixed-point
recurrence from in-place GMP mpz_t arithmetic to native BigUnsigned limb
kernels. The mathematical algorithm and rigorous bounds are unchanged:
a=floor(2^B*abs(x)), t_0=2^B, t_n=floor(floor(t_(n-1)*a/2^B)/n),
and the upper enclosure uses sum(t_i)+t_n+6*(n+1). Negative arguments
still use reciprocal endpoints in reverse order. The same guard width,
termination threshold and argument reductions are retained.

Unlike a direct expression-level BigUnsigned port, M124 holds the current
term, running sum, multiplication product, shifted product, next term
and next sum in reusable std::vector<Limb> storage. The loop calls
BigUnsigned::mul_into, divrem_limb_into and add_into on borrowed spans;
it creates no owning BigUnsigned, Integer or Rational temporary per
iteration, and performs no GMP calculation in the recurrence. It
constructs the native input argument once. A temporary
Fraction(BigUnsigned,2^B) boundary constructor imports only the two
final endpoint integers, without introducing canonical native Rational
normalization or a redundant native GCD in the certification loop.

This is an intentionally isolated migration step, not a claim that
FloatMP is fully GMP-free. The Fraction carrier, other exp/log/trig
certification paths, and the boundary imports are still GMP-backed.
Subsequent steps must remove them without changing the certified
interval mathematics or losing performance through temporary copies.

Correctness must be checked against the existing unchanged independent
source-keyed floatmp_exp.tsv oracle, four rounding modes, centered
exponential and directed bounds, and Unix/Windows/Sanitizers/Coverage CI.
Only same-host results from benchmark_compare_multiple_precision_backends,
provided by the user, can establish any performance conclusion. No
speedup is claimed here.

### M125 — benchmark both directed exponential modes (23 October 2026)

The shared monomorphic `benchmark_compare_multiple_precision_backends` operation list now includes
`exp_down` and `exp_up` alongside the unchanged `exp_nearest`. The and FloatMP runs use the SAME
indexed input pool, precision, operation and sample protocol. All three operations are checked at
all 32 input indices in the post-timing exact-value comparison; the operation-count guard is updated
from 27 to 29. Timing loops still contain no correctness checks. Preexisting operations and their
input values are unchanged.

The directed modes already execute the same optimized FloatMP exp evaluator:
native fixed-point Taylor series (M124), argument reduction, certified
half-centered exponential cache, and precision-refinement loop. The
only mode-specific behavior is rounding the rigorous interval endpoints
when deciding whether refinement can stop. No approximation obtained by
nearest rounding is reused as a directed result, because that would not
certify the requested direction. Do not introduce a separate directed
fast path unless its bounds are justified and independent exact oracles
pass. Benchmark timings supplied by the user will determine whether
the shared optimized path is fast enough; no speedup is claimed here.

Required validation before drawing conclusions: build the benchmark with
both backends, run its exact 29-operation/32-input differential checks at
every precision, and compare exp_nearest/exp_down/exp_up medians in paired
same-host repeated samples. Existing independent FloatMP exp oracle
checks in four rounding modes remain unchanged, as do the certified
exp kernels themselves.

### M126 — native certified inverse-trigonometric square-root endpoints (23 October 2026)

The positive-rational `square_root_interval` used by asin/acos now forms
the exact scaled native quotient `q=floor(n*2^(2B)/d)` using native
Integer/BigUnsigned operations, and computes `sqrtrem(q)` once.
Its lower endpoint is `floor(sqrt(q))/2^B`; the endpoint is exact
if and only if BOTH the Euclidean division remainder and the
integer-square-root remainder are zero. Otherwise the upper endpoint
is the next integer at the same binary scale. These are exactly the
old GMP bounds, including exact-square detection.

Unlike the old `mpz_sqrt` followed by `root^2 * denominator`, the
new code needs no extra full square/product for exactness. It does
not construct a canonical Rational or perform an avoidable GCD.
One native input import and final Fraction endpoint boundary conversion
remain until the certified Fraction carrier itself is migrated. This
is NOT a complete GMP-free FloatMP result.

The existing independent asin/acos golden oracles, endpoint-rounding
assertions, and all benchmark workloads remain unchanged. Compilation,
cross-platform CI, correctness regressions, and same-host benchmark
performance must be verified before making speedup claims.

### M127 — native two-sided fixed-point logarithm series (23 October 2026)

The exact outward-certified `log_series` recurrence has been converted
from `mpz_t` to `BigUnsigned` limb operations. The proof and all
mathematical enclosures are unchanged: `zlo=floor(2^B*abs(z))`,
`zhi=ceil(2^B*abs(z))`; the lower and upper squares and odd powers
are rounded respectively down and up at the common scale `2^B`.
Each Taylor summand is divided respectively with floor and ceil by
`2n+1`. The stopping tail remains `3*power_hi`, compared with
`2^(B-work)`, and both sums are doubled before adding that upper tail.
For negative arguments, signs and endpoints are reversed as before.

The native implementation imports the initial fraction once, performs
one native quotient/remainder to obtain the lower and upper arguments,
and stores the two powers, two squares, two sums, and product/quotient
scratch in reusable `std::vector<BigUnsigned::Limb>` buffers.
`BigUnsigned::mul_into` and `divrem_limb_into` operate on borrowed
views; upward multiplication checks all discarded bits and increments
only for a nonzero remainder. Sum accumulation is in-place with carry
propagation. No GMP call, owning BigUnsigned construction, canonical
Rational normalization or GCD occurs in a Taylor iteration.
The two final positive dyadic endpoints are still imported into the
legacy GMP-backed Fraction carrier, to be removed later.

This phase also records the M126 same-host benchmark supplied by the
user. M126 passed Unix, Windows, Sanitizers and Coverage. The observed
asin/acos timings changed slightly, but unrelated atan and exp also
slowed in the new run: the benchmark does NOT establish a M126 speedup
or regression without controlled repeated A/B runs. Preserve
independent exact oracles, cached centered-log paths, other workloads,
and all four rounding modes. M127 likewise makes no speed claim
before its own CI and user-supplied benchmark results.

### M128 — benchmark directed subtraction, FMA and square root (23 October 2026)

All existing nearest cases and operands are unchanged. In particular, the FMA variants use the same
`a[i]*b[i]+a[i]` fused operation as the existing nearest benchmark, and the square-root variants use
the same positive `a[i]` input. The benchmark's exact output-value differential verifier still runs
only AFTER stopwatch measurements, checking every operation at every one of 32 indices for every
requested precision. Its operation-count assertion is updated from 29 to 35. For the six standard
precisions, this gives 35*32*6=6720 exact paired output comparisons, in addition to the preexisting
paired-input checks. Existing independent semantic oracles and the arithmetic implementations are
unchanged.

This adds measurement coverage, not numerical functionality or a measured performance improvement.
Validate the benchmark and its paired output checks on CI, then use user-supplied same-host
benchmark results to compare directed vs nearest modes. M127 log-series CI was still running when
this entry was prepared; do not infer a pass or speedup from the existence of the commit.

### M129 — native single-recurrence certified arctangent series (23 October 2026)

The `small_atan` fixed-point Taylor kernel now evaluates integer products,
power updates, the alternating partial sum and integer term divisions with
caller-owned reusable 64-bit limb vectors and `BigUnsigned::mul_into` and
`divrem_limb_into`. This preserves the original single downward recurrence,
rather than introducing separate upper/lower series or general Rational
arithmetic. The coefficient `a=floor(2^B*abs(x))`, square
`b=floor(a*a/2^B)`, recurrence `p_(n+1)=floor(p_n*b/2^B)`,
term `floor(p_n/(2n+1))` and stop threshold `2^guard` are unchanged.
Alternating partial sums stay nonnegative on `|x|<=1/2`. Their limb
addition/subtraction propagates carry/borrow in place. A defensive
underflow check catches any violated sign invariant.

The same proof yields endpoint errors `5*(n+1)` and `power+4`
in fixed-point units. After the last iteration, the error and tail
are combined once into two owning native integers. The certified LOWER
endpoint may be negative for arguments near zero: an explicit native
magnitude/sign endpoint constructor preserves this case without
spurious signed arithmetic in the Taylor loop. Both dyadic endpoints
then cross the still-GMP-backed Fraction boundary exactly once.

The change affects `atan` and arctangent components used by `asin`,
`acos`, the half-angle cache and `pi`. Other centered approximations
and exact oracles are untouched. The user-provided M128 benchmark
successfully compared 6720 exact operation outputs across 35 paired
operations and six precisions; timings are baseline observations,
not evidence that M129 improves performance. M129 must pass
cross-platform CI and unchanged independent all-rounding-mode oracles,
and new same-host performance data are needed before declaring a win.

### M130 — remove fixed bit-precision whitelist from comparison benchmark (23 October 2026)

The `benchmark_compare_multiple_precision_backends` CLI no longer limits `--bits/-b` to the
historical 53/128/256/1024/2048/4096 presets. Any comma-separated `unsigned` integer precision >=2
is accepted and passed unchanged to both and FloatMP via the pre-existing
`BackendPool<Float>::precision_at(bits)` code. There is no artificial upper limit beyond the input
type and the actual backend/memory limits. The default `53,128,256,1024` sequence is unchanged when
no option is provided. Duplicate values, invalid numbers, values 0 or 1, empty lists and trailing
commas remain errors. The help text now describes the supported lower bound rather than enumerating
selected precisions.

The helper's FloatDP-only 53-bit branch is unrelated to this executable: the comparison explicitly
instantiates only and FloatMP. No numeric kernels, benchmark operations, paired input generation,
verification logic, iteration counts, or output formatting changed. Existing 35-operation exact
checks are still run for each requested precision after measuring. Suggested smoke inputs for CLI
testing are `--bits 2,3,7,53,129,257`; reject `--bits 0`, `--bits 1`, `--bits 2,2`, malformed lists
and overflow beyond `unsigned`. At extreme widths, memory/time limitations may naturally apply; no
claim is made that the benchmark can physically complete for every representable `unsigned` input.

### M131 — native sine/cosine Taylor series and certified cosine reconstruction (23 October 2026)

The `small_sine_cosine` kernel now computes `a=floor(2^B*abs(x))`,
`b=floor(a*a/2^B)`, and each positive Taylor term entirely through
native BigUnsigned limb buffers. The original single downward recurrence
and its proof are preserved: 8*(n+1) fixed-point units bound the
accumulated per-term error, and `next_term+8` bounds the first
omitted alternating term. The in-place alternating sum is nonnegative
on |x|<=1; limb carry/borrow checks protect that invariant.
One native product and one short divisor update use the caller-owned,
capacity-reused `BigUnsigned::mul_into` and `divrem_limb_into`
scratch buffers. No GMP or canonical Rational is constructed per term.

For TrigOutputs::both, the existing cosine-from-sine shortcut survives.
The native sine enclosure is clamped to [0,2^B]. When `9*U<=8*Q`,
the same proven derivative bound needs only one native `isqrt`
of `Q*Q-U*U`: the upper bound is the lower root plus
`1+2*(U-L)`. The same conservative two-root fallback now uses
native `sqrtrem` and `isqrt` when the Lipschitz precondition fails.
For TrigOutputs::cosine, the direct alternating cosine series is kept.
Both signed endpoint enclosures cross into the legacy Fraction
carrier only on return. The existing centered trig cache and
half-angle/argument reduction optimizations remain unchanged.

Existing independent source-keyed sin/cos/tan/inverse-trig/pi
oracles and the paired 35-operation benchmark remain unmodified.
The M130 arbitrary-bit benchmark completed the supplied
five-precision run with 5600 exact paired numerical comparisons;
this provides no M131 performance evidence. Run the cross-platform
CI and obtain user-supplied same-host performance results before
accepting any speedup claim. Native transcendental migration is not
complete until remaining Fraction/GMP paths are eliminated.

### M132 — complete directed-rounding coverage of the comparison benchmark (23 October 2026)

Following the M124–M131 conversions, the benchmark still timed only nearest rounding for log, sin,
cos, tan, atan, asin, acos, and pi. The common monomorphic `for_each_backend_operation` workload now
adds `log_down/up`, `sin_down/up`, `cos_down/up`, `tan_down/up`, `atan_down/up`, `asin_down/up`,
`acos_down/up`, and `pi_down/up`, plus `pow7_down/up` to complete all rounding-sensitive operations
in the same comparison. The three variants of each operation use the same indexed value(s) or
requested precision in both backends.

There are now 53 distinct operations per precision, instead of 35.
The exact post-timing differential verifier's operation-count guard
is updated to 53; for a standard six-precision run it compares
53*32*6=10176 paired operation outputs and 384 paired inputs.
All preexisting nearest operations, test inputs, workload timing logic,
CLI bit precision parsing, numerical production code, and independent
source-keyed exact oracles are unchanged. In particular, pi is
evaluated outside the index-dependent lambda just as in the nearest
case, and `pow7` keeps its original `Nat(7u)` exponent.

Directed transcendental results still require rigorous directed
certification; the added exact comparisons may reveal genuine
existing bugs and must not be relaxed to accept approximate numerical
agreement. Benchmark CI and a post-change measurement by the user
are required before any performance claims. No speedup is claimed.

### M133 — native outward exponential interval reconstruction (23 October 2026)

The argument-reduction and Taylor-certified `exp_interval` implementation
retains its existing reduction limit, halving count, work precision,
reduced-series call, and positive interval endpoints. After the Taylor
series it now imports the *two* positive Fraction endpoints once to
native Integer/BigUnsigned, computes lower=floor(2^B*lo) and
upper=ceil(2^B*hi) using exact quotient and remainder, and performs
all `halvings` squarings through reusable limb-vector buffers.
The lower update is `floor(lower^2/2^B)`; the upper is
`ceil(upper^2/2^B)`. The upward path explicitly checks all discarded
whole limbs and low partial-limb bits to determine its exact ceil
increment, with no numerical approximation or extra GCD. Both
directions continue to use monotonicity of squaring on nonnegative
bounds. `BigUnsigned::mul_into` writes into caller-owned product
scratch, and next lower/upper vectors retain capacity and swap with
current values, avoiding owning BigUnsigned temporaries per squaring.

Only final dyadic endpoint construction crosses the still GMP-backed
Fraction boundary, and no GMP code remains in the reconstruction
squaring loop. This step does NOT migrate other remaining Fraction
operations or all of FloatMP. The independent exp source-keyed oracle
and all four rounding modes remain mandatory correctness gates.

The user-provided M132 benchmark passed 8480 exact paired results on
53 operations over five requested precisions. Its reported low-precision
exp slowdown and high-precision advantage are BEFORE M133, not
post-change performance evidence. Observe the new cross-platform CI
and user-supplied same-host paired performance results before claiming
any improvement; avoid losing the existing high-precision advantage.

### M134 — Native signed dyadic endpoint conversion (23 October 2026)

The two certified interval-to-dyadic converters,
`exp_outward_dyadic` and `outward_dyadic_interval`, now share
`outward_dyadic_endpoint` and no longer allocate temporary GMP
`mpz_t` or perform `mpz_fdiv_q`/`mpz_cdiv_q`. The helper
imports each exact Fraction numerator/denominator once, computes
the native quotient and remainder of `abs(num)*2^bits/den`, and
applies a sign-aware directed correction: positive floor or
negative ceil keeps the quotient; positive ceil or negative floor
increments iff the remainder is nonzero. This reproduces the exact
signed GMP floor/ceil semantics (including exact division and zero).

The output returns to the GMP-backed Fraction carrier only once.
The helper is mainly called on cached bound initialization/precision
upgrades for centered exponential, arctangent and tangent paths.
Existing centered reduction, native Taylor recurrences, source-keyed
independent golden oracles, benchmark workloads and rounding modes
remain unchanged. Do not claim a speedup until the user's same-host
paired benchmark and cross-platform CI have been checked; FloatMP
still contains other GMP-backed Fraction code.
### M135 — Consolidate internal numeric namespaces (23 October 2026)

The implementation had an unnecessary nested
namespace split: `outward_dyadic_endpoint` was inside
`FloatMPExpLogDetail` while its trigonometric caller
`outward_dyadic_interval` was inside
`FloatMPTrigonometricDetail`, both nested further within an
anonymous namespace. Consolidate the *entire internal FloatMP
Fraction/Interval/transcendental implementation* into ONE
`Ariadne::Detail` namespace. Remove both redundant named wrappers
and the enclosing anonymous wrapper, while retaining local internal
anonymous namespaces elsewhere in the translation unit.
The existing unqualified calls now correctly share the same
scope: no cross-module facade, extra forwarding wrappers, or
unneeded long qualified names. The FloatMP entry points continue
to use `using namespace Detail` locally, as before, rather than
at namespace or header scope.

The only other bespoke *Detail namespace identified in production
numeric sources*, `BigUnsignedDetail`, is likewise renamed to
`Ariadne::Detail` consistently in architecture-specific forward
declarations, definitions and dispatch call sites. Architecture
guards and optimized kernels remain unchanged. Existing
`Ariadne::Detail` declarations in numeric headers are preserved;
public `Ariadne::Constants`, C++ anonymous namespaces, file paths
named `detail`, and third-party namespaces are not rewritten.

This is intentionally a namespace/lookup refactor only; no
integer arithmetic, rational semantics, numerical bounds, test
oracles, benchmark work or rounding mode changes. Keep the M134
Windows C4459 variable rename. Numerical performance claims require same-host benchmark measurements.
### M136 — eliminate general GCD for dyadic Fraction construction (23 October 2026)

The remaining GMP-backed `Fraction` interval carrier was performing
a full `mpq_canonicalize` for every dyadic endpoint created by the
native exp/log/sin/cos/atan series, certified square-root endpoints
and reconstruction caches. This invokes a generic multiprecision
GCD despite the known denominator `2^B`, adding avoidable cost at
precisely the hot return-to-Fraction boundary.

A single private `normalize_dyadic(mpq_ptr,mp_bitcnt_t)` now reduces
`n/2^B` by `2^min(B,v2(n))` using only a GMP scan for the low set
bit and an exact right shift of the numerator. The denominator is set
to `2^(B-reduced)` directly. A zero numerator is canonicalized as
`0/1`, and negative numerators use exact division by a power of
two; sign and directed rounding are unchanged. The signed
`Fraction(BigUnsigned,B,negative)` overload benefits automatically
from the native constructor. `Fraction(mpz_srcptr,B)` is handled
similarly. Construction from finite FloatMP bypasses canonicalization
for nonnegative binary exponents (denominator already one) and
normalizes directly for negative exponents. The unit-`Fraction`
constructors and GMP rational operators still maintain canonical
form as before.

No new Integer, BigUnsigned, Rational or GMP temporary is introduced
into Taylor loops, and there is no change to certified error bounds,
cached argument reductions, external FloatMP APIs or the 53-operation
benchmark. This is a targeted reduction of avoidable general GCD
work, NOT a full GMP-free migration of Fraction. The independent
source-keyed oracle tests and all four rounding modes remain
mandatory, as does CI across Unix, Windows, Sanitizers and Coverage.
The user-provided benchmark results are for the previous M133 code
and cannot substantiate M136 performance until rerun on the same
host and conditions. M135 Windows/Sanitizers/Coverage were green
when M136 work began; Unix was still running.

### M137 — native centered-atangent signed fixed-point correction (23 October 2026)

The certified near-1/2 `atan` fast path keeps its original
`|delta|<=2^-ceil(work/2)` window, the exact dyadic denominator
check, its work-precision cache and the rigorous first-order
Taylor remainder `2^-work`. M137 converts its cached center
endpoints from GMP `mpz_t` to native signed `Integer`; the
shared `outward_dyadic_integer` helper exposes exact directed
integer quotients at the cache boundary and retains the existing
`outward_dyadic_endpoint` wrapper for other consumers.

The per-call linear term is still EXACT:
`(4/5)*delta*2^B=n*2^(B+2-k)/5` for `delta=n/2^k`.
Native `BigUnsigned::divrem_limb` computes the positive-magnitude
quotient and remainder once. For positive n, the lower term is q
and the upper is q+1 when the remainder is nonzero; for negative
n the lower is -(q+1) and upper is -q. Integer carries the signs
without constructing a Rational/GCD. Endpoints are obtained from
`center_lower + linear_lower - 2^(B-work)` and
`center_upper + linear_upper + 2^(B-work)` with native signed
integer arithmetic, then returned as signed dyadic Fraction
endpoints through the legacy GMP carrier once.

This removes the fixed-point GMP mpz_t allocation/copy/shift/
division/add/sub operations in the centered-atan hot path,
while retaining the cheap GMP dyadic-denominator check and the
existing rational fallback for non-dyadic / over-shift cases.
It does NOT change atan's series, other trigonometric kernels,
or the independently sourced golden-oracle tests. The special
case of a negative delta with a nonzero division remainder
is explicitly handled to preserve floor/ceil semantics.
This is a dependency-migration step, not a speedup claim:
cross-platform compiler/semantic CI and fresh user-supplied
same-host timings are required. No measured M137 performance
result was available at commit creation.

### M138 — allocation-free small GMP-to-native boundary imports (23 October 2026)

The temporary `integer_from_gmp` bridge is still needed by the
legacy GMP-backed Fraction carrier and its certified endpoints.
Previously every nonzero import allocated a `std::vector<uint64_t>`
even when BigUnsigned could store all words inline (up to four
64-bit limbs). M138 introduces a stack `std::array` matching
`BigUnsigned::inline_capacity` and takes the vector fallback only
when the exact GMP base-2 bit width exceeds four limbs. The resulting
BigUnsigned is still independently owned and normalized; the
source GMP integer is borrowed and never changed. The exact
calculation `1+(bit_count-1)/64` is valid for nonzero inputs and
avoids an overflowing `bit_count+63` expression. Zero retains
its original early return, and negative signs remain canonical.

This is an allocation/performance preparation for future GMP removal,
not a claim that FloatMP has ceased using GMP. No Taylor kernels,
certified enclosures, rounding rules, or benchmark operations change.
Add a focused `test_integer::test_gmp_bridge` covering zero,
positive/negative values, 1–6 limb source patterns and binary
boundaries 64, 128, 255/256/257, 320/321. The values are
independently constructed as GMP integers and checked against
native BigUnsigned magnitudes/signs, then round-tripped into GMP.
The established source-keyed FloatMP oracle tests remain untouched.

Cross-platform compile/test CI and the user's paired same-host
benchmark are required before claiming any measured speedup.
M137's Windows CI succeeded at the start of this change; other
M137 workflows were still running.

### M139 — native centered sine/cosine fixed-point correction (23 October 2026)

The optimized `centered_trigonometric_dyadic` path around absolute
argument 1/2 now keeps its four cached certified sine/cosine
coefficients in signed native `Integer` objects. Cache refresh
imports each exact Fraction endpoint once using the existing native
`outward_dyadic_integer` directed converter instead of four GMP
`mpz_t` fields and their allocation lifecycle.

For the exact dyadic offset `delta=n/2^k`, the native borrowed
`BigUnsigned::mul_into` product computes floor or ceil of
`coefficient*n/2^k`. A capacity-reused limb product/slice workspace
checks all discarded full-limb and partial-limb bits, increments the
magnitude for positive ceil or negative floor only when discarded
bits are nonzero, and reconstructs an exact signed `Integer`.
For negative `n`, the coefficients are selected exactly as in the
original GMP code: the lower/upper coefficients are swapped through
the sign-sensitive directed floor/ceil. The two correction bounds
combine with the same rigorous `2^(B-work-1)` units for the
first-order Taylor remainder, `B=work+16`. The output retains the
same outward dyadic endpoints, even when the lower bound becomes
negative, and applies the existing odd-sine sign symmetry.

The old per-call GMP `mpz_t` temporaries and `mpz_mul`,
`mpz_fdiv_q_2exp`, `mpz_cdiv_q_2exp` and `mpz_add/sub`
are gone from this hot path. Only the cheap dyadic denominator
inspection and the numerator import from the transitional GMP
Fraction carrier remain; the two final endpoints return to
Fraction. `BigUnsigned::mul_into` uses reusable caller-owned limb
buffers and creates no owning big integer during multiplication.
The cached half-angle enclosures and proof of correctness are
unchanged; no separate trigonometric approximation is introduced.

This remains an incremental GMP removal, not a full GMP-free
FloatMP claim or a measured performance improvement. Independent
source-keyed sin/cos/tan/asin/acos oracle tests, all rounding modes,
and the four CI workflows are required before accepting the
change. Retain the same-host comparison benchmark for the user's
subsequent performance measurements. No files or directories
under `detail` were created by M139.

### M140 — native exact half-window certification without GMP temporaries (23 October 2026)

The exp and trigonometric near-half predicates previously created
temporary `mpz_t` values, copied and absolutized each exact Fraction
numerator, shifted it by `ceil(work/2)`, and compared with the
positive denominator. M140 deduplicates both predicates into one
`Ariadne::Detail::within_dyadic_window` comparator for the same
rigorous inequality `|num|*2^k <= den`; exp continues to reject
`work<4`, and both keep their previous `mp_bitcnt_t` guard.

The comparator handles zero exactly. Otherwise, GMP's base-2
bit lengths of the still-legacy `Fraction`'s numerator magnitude
and denominator decide all cases EXCEPT equal bit lengths.
Only in that ambiguous case, two Integer boundary imports and
a native BigUnsigned left shift/compare inspect the actual
significands. This eliminates the two per-call temporary GMP
allocations, absolute-value copying and multiprecision GMP shift
and compare. Most neighborhood checks now need no extra
multiprecision allocation at all; exact threshold equality and
the cases just above/below a binary power are still tested by
a precise native comparison. The count/overflow guard ensures
no addition of bit widths can wrap the platform size_t.

The original first-order Taylor certificates, all cached centers,
argument reductions, window thresholds, and rounded outputs remain
unchanged; the two predicates are semantically equivalent for
positive/negative and zero offsets, dyadic and general rational
denominators. This is NOT the complete GMP removal: basic
`mpq_t` carrier operations and read-only GMP bit metadata remain.
No new `detail` folders are created and only `Ariadne::Detail`
is used for implementation helpers.

Cross-platform CI and the existing independent source-keyed
exp/centered-exp/sin/cos/tan/atan/inverse-trig tests in all rounding
modes must pass. A same-host benchmark from the user is needed
before attributing a performance improvement to M140.

### M141 — remove GMP-backed Fraction carrier from FloatMP (23 October 2026)

The certified transcendental `Ariadne::Detail::Fraction` carrier now
owns a native `Rational`, not `mpq_t`. All signed numerator and
denominator access is through borrowed native `Integer` and
`BigUnsigned` references, so the GMP bridge, all `mpz_*`/`mpq_*`
calls, and the `numeric/detail/integer_gmp_bridge.hpp` include have
been removed from `src/floatmp.cpp`. Native `Rational` already has
optimized cross-cancellation and pre-factored denominator arithmetic;
do not duplicate these algorithms or round through a `Rational`
at the final FloatMP boundary.

A new `Rational::from_dyadic(Integer,std::size_t)` constructor
avoids general multiprecision GCD for `n/2^k`. It removes only the
common power of two from the signed numerator magnitude before
using the proved-reduced constructor, including negative and
canonical-zero cases. Canonical finite numerator/denominator
accessors allow the temporary Fraction wrapper and its certified
endpoint conversion to borrow native component storage. The existing
FloatMP::from_ratio conversion performs the final rounding without
any additional Rational constructor or canonicalization.

Half-centered sine/cosine/atan predicates now check native power-of-two denominator limbs. The
near-half exponential window compares native bit lengths and only shifts in the equal-width case.
All original centered reductions, first-order/Taylor error bounds, cache conditions, directed
rounding choices, and general-rational fallback paths are preserved. This change does not touch or
other remaining GMP-dependent types and does not create directories named `detail`. The bridge
header is still retained for its other production and test consumers and must be deleted once those
have migrated; it is no longer included by FloatMP.

This is a dependency migration with potentially material performance
effects: the native Rational cross-cancellation path should be measured
against the prior GMP carrier, especially at 53/128 bits and at
2048/4096 bits. Correctness requires the unchanged independent
source-keyed FloatMP oracles in every rounding mode, plus the
comparison benchmark's post-timing paired exact checks. The new
Unix/Windows/Sanitizers/Coverage CI must pass before acceptance;
no speedup is claimed without user-supplied paired benchmarks.

### M142 — exact dyadic Fraction arithmetic fast path (23 October 2026)

The two user-provided, same-host M141 benchmark snapshots reveal a
substantial selective regression following the native Rational migration:
at 2048 bits the nearest FloatMP exp/log/tan/asin/acos measurements
grew approximately 80.7x/24.3x/82.2x/80.5x/82.5x respectively, while
sin and atan became faster. M141 passes Unix, Windows, Sanitizers and
Coverage. These are M141 before/after results, NOT M142 measurements.

The certified centered transcendental paths repeatedly add, subtract and
multiply cached dyadic intervals and dyadic offsets. Their generic native
Rational GCD and cross-cancellation operations are unnecessary when
BOTH operands are canonical n/2^k values. Fraction's private +/- now
align signed Integer numerators to the larger exponent and construct the
exact answer via Rational::from_dyadic; * exactly multiplies signed
numerators and adds the exponents with a size_t overflow guard. That
factory reduces only common trailing powers of two. Zero operands use
the existing native Rational fast paths and non-dyadic operands retain
the original Rational operators. This does not restore GMP, create
another rational engine or modify the public API.

Signed inputs, different dyadic scales, cancellation, canonical zero,
certified interval bounds, caches, transcendental fallback algorithms,
all rounding modes and final FloatMP rounding semantics are preserved.
The source-keyed independent oracle datasets and paired benchmark
comparisons are unchanged. Cross-platform CI and all FloatMP oracles
remain mandatory.

**M142 post-commit same-host benchmark (user supplied, 23 October 2026):**
1000 iterations, 31 samples, five precisions (53/128/256/1024/2048),
53 operations per precision. The exact post-timing verifier reports
PASS for 320 paired inputs and 8480 paired operation results. At 2048
bits, nearest-rounding FloatMP timings in ns are:

| Operation | Pre-M141 | M141 | M142 | M141/M142 speedup |
| --- | ---: | ---: | ---: | ---: |
| exp | 5548.458 | 447646.542 | 3062.083 | 146.19x |
| log | 4624.625 | 112236.542 | 1928.583 | 58.20x |
| tan | 6748.833 | 554944.083 | 2534.875 | 218.92x |
| asin | 6797.042 | 547383.666 | 2795.375 | 195.82x |
| acos | 6634.459 | 547498.459 | 2802.542 | 195.36x |

All five operations are also faster than pre-M141 at 2048 bits, by factors 1.81x, 2.40x, 2.66x,
2.43x and 2.37x respectively. At 53 bits their M141/M142 speedups are 4.37x, 4.02x, 6.69x, 6.57x,
and 6.52x. Across the *pre-M141 vs M142* comparison, 82/265 FloatMP operation/precision timings
remain slower, so no claim of universal speedup is warranted. The severe M141
certified-transcendental regression is resolved in these measurements. Caching/warm-up, host
conditions, and benchmark input mix remain the same within the supplied paired runs; smaller changes
should not be over-interpreted without repetitions.

M142 Windows, Sanitizers and Coverage CI are green at this review;
Unix was still in progress when last observed. These measurements
do not, by themselves, establish all-platform semantic correctness or
prove that Numeric outside FloatMP is GMP-free.


### M143 — certified short centered transcendental evaluation (23 October 2026)

The FloatDP comparison at 53 bits showed exp/log/sin/cos/tan/atan/asin/acos costing roughly 290–580
ns, dominated by constructing exact Rational arguments, corrections and endpoint carriers in the
near-half paths. The new FloatMP-specific short path evaluates the same local Taylor certificates
directly in native fixed-point limbs. It does not call libm, GMP, cache results for benchmark
inputs, change the workload, or weaken correctly rounded results. Existing constant enclosures
remain the source of every coefficient. The implementation stays in floatmp.cpp; shared BigUnsigned
kernels provide multiplication and signed-magnitude addition/subtraction. No test executable or
benchmark modification is added.

**Scope and certificate.** For p<=64, set B=p+32 (34<=B<=96). Accept an
exact one-limb offset delta=n*2^-D from |x|=1/2 only when 1<=D<=64 and
|delta|<=2^-ceil(B/2). Other representations/arguments use the existing
path, including p=64 values just below 1/2 whose scale requires D=65.
Cache OUTWARD center and positive derivative-magnitude intervals at scale
2^B, independently of rounding mode. Negative arguments and negative
derivatives are handled by exact sign metadata. In particular log uses
the positive magnitude log(2)-2*delta, exp(-y) uses a negative slope,
and acos(-y) uses center 2*pi/3 and a positive slope.

The pre-existing local Taylor bounds give |R|<=C*delta^2, with C=2 for
exp, 8 for log, 1 for sin/cos/atan, 6 for tan, and 2 for asin/acos.
The sin/cos constant also follows from the global bound |f''|<=1.
The accepted window implies |R|*2^B<=C. Each derivative product is
rounded outward by exact limb multiplication and inspection of discarded
bits. Adding/subtracting C integer units therefore encloses the exact
function value. Bounded signed corrections fit int64_t; unsigned center
and output buffers need at most two limbs. Both interval endpoints are
rounded with the existing FloatMP rounding kernel. A result is returned
only if their normalized significands AND exponents agree. For a negative
result the magnitude endpoints reverse order, but equality of their
rounded values provides the same certificate. Any ambiguity falls back
to the original adaptive/Ziv path, without an iteration cap.

These caches hold coefficient enclosures, not rounded function values.
They are per thread and rebuilt when this short path's requested precision
changes. Cold coefficient generation is not represented by the warmed
benchmark timings below. General arguments and higher precisions retain
their previous algorithms; these measurements do not imply universal
performance gains for the eight functions.

**Other short-path work retained in this branch.** Normalization to <=64
bits reads a borrowed limb window with exact guard/sticky bits; short
ratios borrow unsigned inputs and use the shared divider; short products
and powers use stack buffers and one final rounding. Short additions/FMA
alignment use shared shifted-combine kernels. Rational conversion uses
the existing dyadic factory. Exact normal binary64 conversion is inline;
subnormal, overflowing and wider values retain the general conversion.
Consumers should rebuild against the updated header. In the shared
single-limb divider, a leading dividend word below the divisor already
has quotient zero and is used as the initial remainder, avoiding a
redundant divide. No ISA selection, portable fallback or arithmetic
contract is changed by that shortcut.

**Same-host measurements.** AppleClang 21, arm64, Release -O3. The existing
benchmark_compare_double_precision_backends runs with 20,000 iterations
and 31 samples. Before/after below isolates the transcendental change:
the earlier short arithmetic work is present on both sides. The final
columns use the second repeated candidate run; changes smaller than a
few percent should not be over-interpreted.

| Function | Before (ns) | After (ns) | Speedup | FloatDP after (ns) |
| --- | ---: | ---: | ---: | ---: |
| exp | 459.046 | 39.883 | 11.51x | 23.896 |
| log | 467.175 | 36.825 | 12.69x | 24.583 |
| sin | 488.731 | 40.308 | 12.12x | 59.352 |
| cos | 491.781 | 41.933 | 11.73x | 71.156 |
| tan | 536.396 | 41.508 | 12.92x | 39.123 |
| atan | 283.113 | 42.160 | 6.72x | 34.183 |
| asin | 580.500 | 41.529 | 13.98x | 83.150 |
| acos | 568.906 | 42.169 | 13.49x | 88.860 |

Across all 53 operations in this warmed input pool, final FloatMP/FloatDP
is 0.773x geometric mean and 0.519x time-sum ratio. The largest remaining
slowdown is pow7_nearest (4.763x). The local 53-bit nearest exp/log/atan
and tan still cost more than FloatDP, while sin/cos/asin/acos are faster
in this particular pool. Directed transcendental operations are faster
than FloatDP here. Numerical correctness continues to take precedence
over these measurements.

**Validation.** Existing Release CTest suite: 21/21, including Python.
Existing multiple-precision comparison at 53/64/128/256/1024/2048 bits:
384 paired inputs and 10,176 operation results pass its exact post-timing
verifier (1,000 iterations, 11 samples). The frozen source-keyed FloatMP
oracles remain unchanged and exercise all four rounding modes, both
signs, near-half neighborhoods, boundaries and general fallbacks.
AddressSanitizer/UBSan Debug tests with warnings treated as errors: 20/20
pass, run separately. Cross-platform CI is still required; local macOS checks
do not establish Windows/Linux correctness or performance.


### M144 — short integer powers, raw tanh and shared binary64 kernels (23 October 2026)

`pow7` names the benchmark's call to the general integer-power operation,
not a separate public function. For p<=64 and degrees 2..16, arguments
close to either adjacent power of two now avoid the full p*n-bit product.
Write their magnitude as (2^q +/- d)*2^e and require
n*d<=2^floor((q-2)/2), with exact powers of two handled separately.
The exact scaled result is 2^q +/- n*d + R, with 0<R<1/2 for d!=0.
Indeed convexity makes R positive on either side, and the absolute
binomial remainder is bounded by
(n*d)^2/[2^(q+1)*(1-n*d/2^q)]<1/2 under that condition.
The integer part and inexactness therefore determine every rounding mode
without a multiprecision power. Other arguments/degrees keep the exact
buffered/generic path. Exponent arithmetic and signed special values keep
the previous contracts. The existing comparison measured about 9–10 ns
for pow7 at 53 bits, versus about 56 ns before this shortcut.

FloatMP constructs exact outward bounds using u=exp(-2*|x|) and the monotone transform (1-u)/(1+u),
with one final certified rounding. The short centered kernel uses tanh(1/2) and 1-tanh(1/2)^2, with
|tanh''|<=2 giving the remainder bound delta^2. A dyadic centered cache also supports arbitrary
precision; general arguments retain adaptive interval refinement. Very small values use
0<y-tanh(y)<y^3 to choose x or its immediate predecessor in magnitude. Large values use
1-tanh(y)<2^(1-2*y) to select +/-1 or its predecessor. Directed results that would exceed FloatMP's
native exponent range retain checked overflow. The implementation uses native arithmetic and exact
certification. Bounds, Approximation and Rounded wrappers now reach the raw operation.

The binary64 adapter decodes normal near-half inputs directly into their
exact 53-bit significand and exponent, reuses M143's outward coefficient
cache and integer rounding, then encodes the exact binary64 result.
FloatDP uses it for directed exp/log/sin/cos/tan/atan/asin/acos/tanh and
nearest sin/cos/asin/acos/tanh. Keep the cheaper legacy nearest
exp/log/tan/atan paths. Outside the certified window, prior algorithms
remain in place. Current-mode wrappers preserve the caller's mode.

Both comparison benchmarks now contain tanh_nearest/down/up, for 56
operations, with a shared operation-count constant used by the existing
post-timing verifier. Print a separator on backend changes as well as
precision changes. No new test executable is added. Existing rounding
tests gain 3,680 independent exact short-power boundary literals and 716
independent tanh literals from rigorous integer/rational exponential
bounds. Reuse the frozen transcendental oracles for the binary64 adapter.
The signed-zero regression exposed a pre-existing conversion bug:
ExactDouble/FloatDP -> Rational -> FloatMP lost -0. Preserve its source
sign explicitly and check both the converted input and tanh output.

Validation at this checkpoint: Release CTest 21/21 including Python;
existing multiple-precision comparison verifies 384 paired inputs and
10,752 operation results across 53/64/128/256/1024/2048 bits. The high-
precision tanh performance work continues after this checkpoint. Sanitizer
and cross-platform CI results for M144 are not yet claimed.

### M145 — native wide-precision centered tanh (23 October 2026)

For p>64, evaluate tanh near +/-1/2 directly from the native significand
and exponent, without constructing a Fraction per call. Use B=p+32 and
the exact window |delta|<=2^-ceil(B/2). Cache outward B-bit enclosures of
C=tanh(1/2) and S=1-C^2, independent of rounding mode. Removing the
leading half from an above-half significand often yields a small offset
without copying the full input. Both adjacent binades and both signs
are supported; other arguments retain adaptive interval refinement.

One shared BigUnsigned product computes c=floor(S_lower*|delta|*2^B). Check once when building the
cache that S_upper-S_lower<=2 integer units. Product truncation then costs <1 unit, the slope
uncertainty costs <=2*|delta|<1 unit, and |tanh''|<=2 bounds the Taylor remainder by delta^2*2^B<=1
unit. Thus C_lower +/- c - 3 and C_upper +/- c + 3 rigorously enclose the positive-magnitude result.
Round both endpoints with the requested sign and mode and accept only equal normalized results.
Ambiguous rounding returns to the existing adaptive certificate. The implementation uses native
arithmetic and exact certification.

Same-host arm64 Release measurements, existing multiple-precision
comparison, 2,000 iterations and 31 samples, warmed near-half input pool:

| Bits | tanh nearest at M144 (ns) | M145 (ns) |
| --- | ---: | ---: |
| 128 | 1151.875 | 90.084 |
| 256 | 1516.709 | 287.938 |
| 1024 | 1952.084 | 299.771 |
| 2048 | 2694.625 | 432.812 |

The M144 baseline used 1,000 iterations and 11 samples. These measurements
exclude cold coefficient generation and establish gains for this input
pool; they do not establish gains for arbitrary tanh arguments. Down/up
also use the native certificate. The 53/64-bit paths remain unchanged.

Extend the independent frozen tanh oracle from 716 to 1,148 literals.
New cases cover p=65/95/96/127/129/2048, both signs, all four modes,
and offsets immediately inside/on/outside the wide-window boundary.
Release CTest passes 21/21 including Python. The existing benchmark's
exact verifier passes 384 paired inputs and 10,752 paired operation
results across 53/64/128/256/1024/2048 bits. Cross-platform CI remains
to be assessed.

AddressSanitizer/UBSan Debug CTest with warnings treated as errors passes
20/20 on the final M144/M145 source state, including the expanded oracles.

### Assignment compatibility with characteristic-checked containers (26 October 2026)

The standalone `FloatMP` backend initially used a single copy-swap
`operator=(FloatMP)` overload. That signature is incompatible with
`utility::CheckedAssignable<T>`, whose derived `operator=(T const&)`
checks that container element characteristics (for `FloatMP`, precision)
are preserved while also importing the remaining base assignment overloads.
For a `const FloatMP&` source, Clang correctly sees both the derived
`T const&` overload and the inherited by-value overload as equally viable.

Restore the public copy/move assignment shape used by the previous backend:
`operator=(FloatMP const&)` performs copy-swap and may propagate allocation
failure, while `operator=(FloatMP&&) noexcept` swaps owned state. This keeps
the standalone representation and copy-swap semantics while allowing the
checked container overload to hide the base copy assignment as designed.
A `UniformArray<FloatMP>` regression test exercises assignment through
`CheckedAssignable<FloatMP>`. The raw backend also exposes
`characteristics()` as the exact alias of `precision()`, completing the
`CharacteristicsTrait<FloatMP> = MultiplePrecision` contract required by
characteristic-checked containers.


## M146 — FloatMP short-certified 53–64-bit hot-path specialization (29 October 2026)

**Motivation, scope, and baseline.** Following the 100%-coverage refactoring
campaign, the user reports that the FloatMP/FloatDP time-sum ratio on the
binary64 comparison benchmark increased to approximately 1.41, whereas
an earlier run favored FloatMP. This observation has not yet been reproduced
on the same host against a pinned pre-coverage commit. The independent FloatDP
near-half kernel also changed on 25 October, so this relative ratio is not
by itself evidence of an absolute FloatMP regression. The M146 patch changes
neither the 56-operation benchmark workload nor FloatDP; it is a deliberately
small, independently measurable FloatMP short-path optimization.

**M146.1 — exact endpoint equality.** Both the <=64-bit short-centered
evaluator and the >64-bit centered-tanh evaluator return only when two
independently rounded, certified interval endpoints compare equal.
In the common finite, same-sign, same-exponent case, compare their
normalized significands directly instead of calling general FloatMP
numeric ordering. Use the sole uint64_t significand limb only when BOTH
endpoint precisions are <=64; otherwise compare the complete BigUnsigned
magnitudes. Retain full FloatMP operator== as fallback for all other
representations, preserving signed-zero and special-value behavior.
No tolerance, approximate predicate, or weaker certificate is introduced.

**M146.2 — statically selected short center.** Change
FloatMPShortTranscendentals::evaluate from a function-pointer-based
CenterFactory callback to a template parameterized by OperationKind.
It directly calls the unchanged get_center<OperationKind>, preserving
the distinct per-operation, per-sign, thread-local outward coefficient
caches, their precision invalidation and the adaptive fallback. This
allows, but does not guarantee, inlining of the selected center lookup;
the Taylor enclosure values, window cutoff and error constants stay
unchanged.

**M146.3 — native 2x1 limb fixed-point correction.** For the short
certified operation, B=p+32 with p<=64. Its positive derivative-magnitude
coefficient occupies at most two 64-bit limbs, the exact centered offset
one limb, and the input's dyadic denominator shift is in [1,64]. On
GCC/Clang with unsigned __int128, multiply the low coefficient limb
by the offset and the high limb by the offset plus the first product's
carry, obtaining the exact low and middle product words. Derive
floor(product / 2^shift) directly and derive its ceiling by inspecting
the exact discarded low bits. The shift==64 branch is explicit: it never
executes an undefined 64-bit shift. A zero offset/coefficient gives zero.
If a third product limb exists or the specialized preconditions do not
hold, use the original BigUnsigned::mul_into three-limb product and
discarded-bit handling. Targets without supported native 128-bit
integers, including MSVC in its current configuration, use the existing
portable path unchanged. Neither the mathematical certificate nor the
selected rounding direction is relaxed.

**Focused arithmetic validation.** A standalone C++20 test compiled
with GCC 14.2 (-O2 -Wall -Wextra -Werror) exercised 2,300,000 exact
floor/ceil comparisons of the specialized two-word product against
independent unsigned-128-bit full-product division/remainder, sampling
p=53..64, D=p and D=p+1 where <=64, zero/one/maximum/random
in-window offsets, both rounding directions and randomized normalized
two-limb coefficients. All comparisons passed. This is an isolated
arithmetic check, NOT a compilation or end-to-end test of the Numeric
repository and NOT a benchmark measurement.

**Mandatory integration gates.** Run independent source-keyed FloatMP
oracle tests and the comparison benchmark's paired post-timing exact
verification for both signs, p=53,54,63,64 and all four rounding modes.
Check zero and maximum accepted offset, exact/inexact corrections, the
64-bit shift boundary, the undecidable-certificate Ziv fallback and
wide-precision tanh endpoints (which must retain full-limb comparison).
Run Unix, Windows/MSVC, Sanitizers and Coverage CI. Measure absolute
per-operation FloatMP latency before/after each M146 subchange in the
same Apple ARM64 Release environment, warm/cold cache separately, and
measure FloatDP independently. An improvement is NOT claimed until
paired same-host timings are available.

**Out of scope for M146.** Supporting the p=64 value immediately
below one-half (which has normalized exponent -65) requires an
extended exact offset decoder and shift handling. Direct two-endpoint
rounding without temporary FloatMP objects, one-rounding direct FMA,
and 2-limb rational input conversion are separate proposed optimizations;
none is included in this commit. Do not tune algorithms to the benchmark
pool at the expense of general correctness.


### M146.4 — measured 53-bit results supplied by the user (29 October 2026)

On the user's host, at 53-bit precision, 20,000 iterations and 31 samples,
the M146 build measured **FloatMP/FloatDP total_time=1.238x** (56
operations), **geomean=1.585x** and **worst=10.387x** for
fma_nearest. The preceding observation was approximately 1.5x on the
total metric, but the precise previous environment/measurement breakdown
was not supplied here, so do not treat the change as a controlled
before/after speedup for each individual M146 optimization.
FloatMP fma_nearest=32.610 ns versus FloatDP=3.140 ns;
fma_down=28.852 versus 29.979 ns; fma_up=29.144 versus 29.977 ns.
The arithmetic-directed measurements, summed over add, sub, mul, div,
fma and their two directed modes, are 204.170 ns for FloatMP versus
305.760 ns for FloatDP. The 27 exp/log/sin/cos/tan/tanh/atan/asin/acos
measurements, each in nearest/down/up, sum to 905.711 ns for FloatMP
versus 474.502 ns for FloatDP, a 1.909x ratio and an aggregate
difference of 431.209 ns. Each sum is an *unweighted sum of separate
median nanosecond measurements*, not actual elapsed batch time.
These aggregates identify the expensive groups without suggesting
that FloatMP regressed in absolute terms: the separately optimized
FloatDP remains a moving reference. This is a user-provided benchmark
result, not a local or CI benchmark executed by this entry.

## M147 — direct short fused multiply-add for 53–64 bits (29 October 2026)

**Motivation.** The M146 user benchmark identifies a 10.387x relative
cost for FloatMP fma_nearest at 53 bits: 32.610 ns versus 3.140 ns.
The generic FloatMP fma path multiplies into an owned BigUnsigned,
constructs a temporary FloatMP with the *full unrounded product
precision*, then invokes the generic add function to round once.
For single-limb input significands and target p<=64, it is possible
to preserve the exact product and single rounding while avoiding the
full-product FloatMP intermediary.

**M147 direct path.** After the unchanged IEEE special-value and
zero handling, select p<=64, three one-limb nonzero finite inputs and
a dyadic scale gap less than 64 bits between a*b and c. Compute the
exact product using BigUnsigned::mul_into on two stack limbs. Align
this exact product and c using the existing allocation-free
BigUnsigned::add_shifted or sub_shifted limb kernels. If the terms
have opposite signs, first compare their exact normalized bit lengths;
equal lengths require a true comparison of the shifted magnitudes,
not a rounded comparison. The result is an owned, exact native
BigUnsigned magnitude; call round_scaled_integer once at the minimum
dyadic exponent. Exact cancellation chooses negative zero only in
ROUND_DOWNWARD, as the old general add did. All other precision,
input-size and large-gap cases keep the existing proven FloatMP
product-plus-add fallback unchanged, including the signed-sticky
large-gap treatment, mixed precision, and specials. The exponent
difference is computed by unsigned subtraction to avoid signed
overflow.

**Proof obligations and limitations.** The two positive input
significands each occupy one 64-bit limb, so their exact product
occupies at most two. A gap less than 64 ensures that both exact
magnitudes can be aligned by the bounded shared shifted-combine
kernel, regardless of cancellation. Sign selection is based on exact
absolute magnitude comparison, not the leading exponent alone.
The final rounding uses FloatMP's existing four-mode, tie-to-even
implementation; there is no multiply-round/add-round double
rounding. Large gaps intentionally remain with the certified
generic branch. The new branch is general for p<=64; it is not keyed
to the benchmark's particular input values.

**Tests added.** Extend the existing independently rounded
rational-arithmetic regression loop from p=53 to include p=54,
p=63 and p=64, and exercise both same-sign and opposite-sign FMA,
exact cancellation and negative-zero direction, short scale gaps
including the addend dominating, and an explicit large-gap fallback.
Check all four rounding modes against floatmp_golden/independent
Rational exact values, preserving the rest of the suite.

**Isolated arithmetic model validation.** An independent BigInt
exact-dyadic model enumerated 150,000 randomized short operands/
exponents with four rounding modes: 127,867 cases entered the
bounded-scale path; 511,468 four-mode output comparisons were
identical to the independently rounded exact signed sum. These
include 64,227 same-sign paths, 63,640 opposite-sign paths,
3,307 exact cancellations, 12,712 gap==63 cases, both exponent
orderings, and 22,133 intended large-gap exclusions. This checks
the mathematical algorithm in a standalone model, NOT compiled
repository C++, the benchmark, or the full oracle suite.

**Integration and performance gates.** Rebuild on at least GCC,
Clang/AppleClang and MSVC; run all numeric suites, precision/mode
oracles, Sanitizers and 100%-coverage checks. Re-run 53-bit and
64-bit 20,000-iteration/31-sample paired benchmarks on the same
host and compare absolute fma_nearest/down/up timings against
M146=32.610/28.852/29.144 ns at 53 bits. Also confirm that all
other 56 operations are stable. No numeric speedup or CI success
is claimed in advance. A small total_time gain from FMA alone
does not address the still larger 27-transcendental gap; that
remains the subsequent primary investigation.


### M147.1 — user-measured 53-bit performance after M147 (29 October 2026)

With 20,000 iterations, 31 samples, 56 paired operations at 53 bits,
the user reports **total_time=1.234x**, **geomean=1.597x**, worst
**7.805x** (fma_nearest). M146's earlier sample was respectively
1.238x, 1.585x and 10.387x. The FMA FloatMP timings changed from
**32.610 -> 26.310 ns** (nearest, 19.3% lower),
**28.852 -> 23.598 ns** (downward, 18.2% lower) and
**29.144 -> 23.231 ns** (upward, 20.3% lower).
The improvement is consistent across all three FMA modes and matches
the expected benefit of eliminating the full-product intermediate.
Nevertheless the aggregate ratio is nearly unchanged; the geometric
mean marginally worsened, and many operation latencies increased on
both backends, indicating noise or execution-environment changes.
Do not treat this as a controlled, per-operation causal benchmark.
The current 27-transcendental median sums are FloatMP=941.483 ns,
FloatDP=487.486 ns (1.931x), versus M146=905.711/474.502 ns
(1.909x). This remains the largest aggregate optimization target.

## M148 — single-allocation short transcendental endpoint certification (29 October 2026)

**Goal.** Preserve the independently certified M143/M146 53..64-bit
near-half Taylor enclosures while avoiding two independently owned
FloatMP results and two calls through FloatMP::round_short merely
to test that both bounds round to one value. This change is deliberately
isolated from the certified series, coefficient caches, M147 FMA and
the benchmark workload.

**Native path.** After the existing short-centered eligibility,
get_center<OperationKind>, slope correction and exact lower/upper
integer displacements, a new GCC/Clang unsigned __int128 path
handles 53<=p<=64 with nonzero, at-most-two-limb positive cached
center endpoints. Assemble each center from its exact low and high
64-bit words, apply the signed correction exactly while checking
underflow/overflow, then derive the exact integer bit length and the
p-bit retained significand from the full 128-bit integer.
Guard, sticky, and nearest-even tie handling use the exact discarded
bits; directed increments use the unchanged final output sign.
When incrementing the p-bit significand carries into a new binade
(including uint64 overflow at p=64), renormalize and increment the
dyadic exponent exactly as FloatMP::round_short does. Compare both
resulting (significand,exponent) pairs. If they differ, return the same
short-certificate failure as before and enter the unchanged Ziv
adaptive refinement. If equal, construct **one** FloatMP object with
the proven normalized result. No approximate equality is used.

**Fallback and portability.** The original BigUnsigned::add_into/
sub_into, FloatMP::round_short on both endpoints, and
certified_endpoints remain intact and are used on targets without
unsigned __int128 (including MSVC), at precisions <53, for wide or
zero cached endpoints, for exact displacements that underflow or
overflow the 128-bit carrier, or for an unexpected width/shift.
Wide tanh remains unchanged. This transformation preserves
correctly rounded nearest-even, downward, upward and toward-zero
semantics; neither coefficients nor error margins are modified.

**Verification.** An isolated C++20 differential program built with
GCC 14.2 and Clang 17 at -O2 -Wall -Wextra -Werror checked
**1,536,000 pairs of exact endpoints on each compiler**,
including 19,488 constructed halfway cases, p=53..64, all four
rounding modes, both output signs, perturbations and binade
boundaries, against an independently computed
boost::multiprecision::cpp_int reference. There were zero
mismatches. This validates the scalar arithmetic model, NOT the
full repository build, FloatMP oracle execution, or performance.

**Test suite extension.** Add p=54,63,64 to the existing multi-mode
transcendental directed-ordering checks, supplementing the existing
independent source-keyed p=53 golden oracles. Check near-half,
below-half, above-half, and both signs for exp, sin, cos, tan, tanh,
atan, asin and acos; log is checked for the positive arguments.
Keep frozen oracle fixtures and external reference independence
unchanged. All four rounding modes must satisfy lower<=nearest,
toward-zero<=upper and nearest<=upper. The p=64 below-half case
still selects the original general certifier; expanding the
eligibility window is a separate future change.

**Release gate.** Do not claim a speedup without the user rerunning
the identical 20,000-iteration/31-sample benchmark at 53 bits,
and running a corresponding FloatMP-only 64-bit benchmark.
Compare absolute exp/log/sin/cos/tan/tanh/atan/asin/acos times
to the M147 measurements, as well as total_time and geomean,
because the FloatDP reference may move independently. Full
repository compilation, CI, sanitizers, Windows/MSVC, coverage,
source-keyed transcendental oracles and paired post-timing
correctness checks are still required. Do not claim these have
run merely because the isolated differential test passed.

**Future work (not in M148).** A dedicated scalar correction-to-rounded
result that avoids generic limb adapters on all platforms, and
a rigorously extended p=64 below-half inclusion window, are
separate experiments. Any further changes should be evaluated
against the latest successful same-host benchmark and maintain
100%-coverage obligations without suppressing real branches.


### M148.1 — user-provided 53-bit measured result after M148 (29 October 2026)

The user reran the paired benchmark at p=53 with 20,000 iterations,
31 samples and 56 operations. The reported FloatMP/FloatDP
**total_time=0.947x**, **geomean=1.273x**, and worst
**8.098x** (fma_nearest). Thus the aggregate sum of operation
medians favors FloatMP by about 5.3% in this run, despite FloatDP
retaining a strong advantage for simple nearest-mode operations.
The corresponding M147 metrics were 1.234x, 1.597x, and 7.805x.
For the 27 exp/log/sin/cos/tan/tanh/atan/asin/acos measurements,
FloatMP's unweighted sum of per-operation medians is 619.332 ns
versus FloatDP's 479.018 ns (ratio 1.293x), compared with M147
FloatMP=941.483 ns versus FloatDP=487.486 ns. The 34.2%
change in the aggregate FloatMP transcendental medians is
consistent with M148's elimination of redundant object rounding,
but cannot be assigned to a particular microarchitectural cause
without controlled same-host profiling. This is supplied benchmark
data, not locally executed CI or timing.


**FloatDP optimization history (D1–D6)** is now maintained in the
[`floatdp_design.md`](floatdp_design.md) journal. The M148.2 GCC
shadowing fix below remains here because it changes `src/floatmp.cpp`.

## M149 — certified short FloatMP square root (29 October 2026)

**Goal / frozen baseline.** Transfer *certified-candidate optimization*
from FloatDP D7-D13 to FloatMP's native integer arithmetic, without
copying the FloatDP FMA3 algorithms or changing FloatMP's one-round
semantics. The user-provided latest GCC 13 53-bit benchmark reports
`sqrt_nearest/down/up` at 90.035/81.799/91.068 ns (20,000 iterations,
31 samples), substantially slower than other short FloatMP arithmetic.
This baseline must be repeated on the same host after M149. The
benchmark operations, 32 rational inputs, oracle files and timing
method are frozen.

**Existing kernel.** For normalized positive p-bit significand m,
`sqrt` scales by `s=p-1` or `s=p`, computes
`root=floor(sqrt(m*2^s))` and the *exact integer remainder* with
`BigUnsigned::sqrtrem`. Its rounding decision is based on the
remainder: nearest increments iff remainder>root; upward increments
iff remainder!=0; downward/toward zero truncate. The exact power
and FMA kernels already round once, and FloatMP rounding modes are
native/thread-local rather than hardware fenv sessions.

**M149 kernel.** For p<=53, normalized m fits in one uint64 limb,
and the scaled radicand fits within 106 bits of unsigned 128-bit
integer. On GCC/Clang platforms with __int128, use an ordinary
hardware binary64 sqrt of a double conversion of the scaled radicand
*only as a candidate*. Adjust by at most one integer step toward
floor(sqrt(radicand)), then certify
`r*r <= radicand < (r+1)*(r+1)` using two 128-bit products
(or, equivalently, remainder<2*r+1). Any candidate that cannot
pass this exact integer test falls back to the original
`BigUnsigned::sqrtrem` unmodified. Because the final decision
uses only integer comparisons, the result is independent of the
ambient hardware rounding mode; we do not assume correct rounding
of the floating-point estimate itself. Reuse the *same* exponent
formula and checked exponent carry as the original implementation.
Special values, signs and p>53 continue through the existing
branches. Windows/MSVC or other platforms without __int128
use the original integer implementation. No new public API, external
engine, shared limb abstraction or benchmark entry.

**Floating environment qualification.** The estimate does not
change the rounding *mode*, but a hardware conversion/sqrt can set
floating-point status flags (e.g. FE_INEXACT); the original integer
sqrt did not. Existing FloatMP numeric contracts enforce correct
rounded results and mode independence, not flag transparency.
The new regression checks ambient mode preservation. If exception
flag transparency is later adopted as an explicit FloatMP API
contract, this kernel will need a separately evaluated strategy,
rather than silently asserting zero flag side effects.

**Independent probe (NOT Numeric CTest).** Standalone C++20 GCC 14.2
and Clang 17 builds with `-O3 -frounding-math -fno-fast-math
-ffp-contract=off -Wshadow -Werror` independently checked
2,912,000 combinations **per compiler**, including precisions
2..53, nearest/down/up/toward-zero requested modes, all four
ambient hardware modes and systematic edge significands.
Compared to a separate pure-integer digit-by-digit 128-bit
floor-square-root plus remainder implementation: no bitwise
result differences, and no input required fallback. Most estimates
were already the floor root; the remainder were one integer away.
An isolated short-root probe measured about 6.5 ns for GCC and
9.1 ns for Clang, versus ~178/187 ns for that *pure-integer
probe reference*. These numbers are NOT the production Numeric
`FloatMP::sqrt` and are not a predicted end-to-end speedup.

**Integrated regression / acceptance.** In
`tests/test_float_rounding.cpp`, retain the independent
300-row `floatmp_sqrt.tsv` golden oracle over 7, 53, 128,
256 and 1024 bits. Add deterministic exact Rational inequalities
`down^2<=x<=up^2`, adjacency of directed outputs, nearest
midpoint comparison and toward-zero equality for positive inputs;
exercise p=2,7,16,31,53,54,64, exponents +/-512 and +/-1,
all four requested modes, and all four ambient hardware modes.
The 54/64-bit cases explicitly keep the original path under test.
Require full Unix/Windows/Coverage/Sanitizers CI and exact
unchanged 53/128/256/1024-bit benchmark equality checks before
accepting numerical correctness or claiming production performance.



## M150 — exact scalar quotient/remainder for short FloatMP ratios (29 October 2026)

**Motivation and scope.** After M149, the latest user-measured p=53
FloatMP times were ARM64 `construct_rational=29.921 ns`,
`div_nearest/down/up=23.498/23.062/23.054 ns`; GCC x86-64
`construct_rational=81.537 ns`,
`div_nearest/down/up=53.149/49.227/49.651 ns`.
Both operations use `FloatMP::from_unsigned_ratio`. Its existing
p<=64 single-limb path produces an exact quotient and remainder via
the general shared `BigUnsigned::divrem_limb_into`, which operates
on spans and writes a quotient buffer. The shared divider must retain
its complete general-purpose contracts; the caller already proves
more: the normalized quotient fits one 64-bit word.

**Selected experiment.** For GCC/Clang x86-64 on non-Windows
targets, replace only that one short-path division call with one
native `DIVQ` instruction reading the existing two-word
scaled dividend and scalar divisor. Its quotient and remainder
are both exact; the existing sign-aware four-mode rounding,
nearest-even remainder comparison, exponent normalization and
carry handling are unchanged. The normalized p<=64 result
guarantees that the high dividend word is strictly smaller than
the divisor, so the instruction cannot raise a quotient-overflow
exception. The `+&a`/`+&d` constraints prevent the divisor
register from aliasing the outputs. Other platforms, multi-limb
operands and precision above 64 keep the original shared divider
and its independent arithmetic behavior. Neither FloatDP nor
the shared BigUnsigned kernel is modified.

**Isolated experimental evidence, not an integrated benchmark.**
A strict-FP standalone C++20 scalar model was compiled on
x86-64 using GCC 14.2 and Clang 17 with
`-O3 -frounding-math -fno-fast-math -ffp-contract=off
-Wall -Wextra -Wshadow -Werror`. It compared the quotient,
remainder, normalization exponent and divisor against the
original-style two-word generic division loop over
1,080,000 randomly constructed nonzero fractions per
compiler (p=2,7,31,53,63,64), plus all 32 original
benchmark-pool inputs at each precision. Zero mismatches.
In isolated 20,000x31 microbenchmarks, the one-instruction
division generally reduced the scalar core cost, but these
measurements exclude object construction, other FloatMP
dispatch, and user's host conditions, so no production speedup
is claimed. This is a limited ISA-specific optimization,
not a new division algorithm.

**Regression and acceptance.** Extend the source-level exact
Rational conversion tests at p=2,7,31,53,63,64 for 11 distinct
limb-boundary fractions, positive and negative sign, and all
four modes, verifying directed enclosures, adjacent results,
toward-zero and nearest relative to the exact rational midpoint.
Preserve existing original source-keyed oracles and benchmark
inputs, iterations and samples. Require full Unix, Windows,
Coverage and Sanitizers workflows and same-host GCC/Clang
x86-64 and ARM64 benchmark measurements before declaring
the integrated optimization profitable.


### M150 — measured four-precision result (29 October 2026)

The user ran the *unchanged FloatMP-only benchmark* with 20,000
iterations and 31 samples, providing paired measurements in order:
ARM64 before/after, x86-64 GCC before/after. The short-ratio
native `DIVQ` path is enabled only on GNU/Clang non-Windows
x86-64, for p<=64 and one-limb ratio operands.

| FloatMP 53-bit operation | ARM64 before -> after (ns) | x86-64 GCC before -> after (ns) |
| --- | --- | --- |
| construct_rational | 32.417 -> 50.631 (+56.2%) | 109.751 -> 103.306 (-5.9%) |
| div_nearest | 24.090 -> 23.679 (-1.7%) | 53.039 -> 47.480 (-10.5%) |
| div_down | 22.729 -> 22.925 (+0.9%) | 49.593 -> 43.327 (-12.6%) |
| div_up | 23.835 -> 22.871 (-4.0%) | 49.504 -> 44.245 (-10.6%) |

**Decision.** Retain M150's x86-64 short-ratio specialization
provisionally: it improves all three directed/nearest division
measurements and rational construction on the GCC host, with
the unchanged 128/256/1024-bit division paths broadly stable.
The ARM64 construct_rational rise is notable but cannot be
attributed to this x86-64-only path: ARM64 copy and compare
also rose by 35-36%, while sqrt and mul were essentially
unchanged. This suggests changed runtime conditions or
code-generation/environment variation, not a demonstrated
effect of M150. Confirm it by controlled repeated same-host
measurements before drawing causal conclusions.

The x86-64 128/256/1024-bit paths remained within about
1.3% for the three division directions, with the new
instruction outside their dispatch. These are benchmark
measurements, not proof of numerical correctness; retain
the exact-Rational regressions and require all platform CI
checks before treating the implementation as fully validated.

## Unified activation benchmark entries (3 November 2026)

The common benchmark workload follows the same per-operation naming pattern as
`tanh`: `sigmoid_nearest`, `sigmoid_down`, `sigmoid_up`,
`softplus_nearest`, `softplus_down`, and `softplus_up`. There are **no**
`pos`/`neg` operation variants. Both original benchmark executables continue
to use the identical 32-element input pool and unchanged timing harness.
Backend-specific sign optimizations are internal implementation details.
The shared operation count is 62 (56 original plus 6 activations).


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


### EOP-84 upstream follow-up: bound FloatMP double-angle reconstruction (21 December 2026)

Algebra EOP-84 cd41ef4 introduced a wide-range regression probing
sin/cos/atan/activations at +/-1024 in DP and MP128 with MP256 references.
The maintainer observed test_algebra taking 426.17 s. The diagnostic
Algebra commit eac44d1 exposed a 27,565,591,000 ns MP256 sine reference
at -1024, while nearby DP compositions took 426458 and 381084 ns and
sin(0) MP256 took 9667 ns. The production DP path is not the measured
bottleneck. The Numeric sine_cosine_intervals implementation retained
exact dyadic fractions throughout double-angle reconstruction: the
denominator bit length could double at every step. This is a concrete
upstream algorithmic defect, not a reason to remove the Algebra test.

For h>0 halving steps, use work+2*h+8 absolute dyadic grid bits. After
the reduced kernel and every double-angle step, intersect with the
mathematical range [-1,1] and round both endpoints outward to that grid.
On the bounded box the component interval width grows by at most
4 times the previous maximum width per step before rounding; the grid
adds at most two units. The additional 2*h bits compensate this bound
and eight more bits leave margin for the initial kernel and accumulated
rounding. The existing final-rounding agreement/refinement loop remains
the authority for correct rounding, including tangent near poles.
No fixed cap on adaptive precision or universal time guarantee. Each
reconstruction step now works on O(work+h)-bit dyadics, not denominator
lengths exponential in h. The h=0 kernel and near-half fast path are
unchanged. No change to the existing native argument-reduction limit.

Independent exact integer oracle: 288 evaluations of sin/cos/tan at
+/-2^10, +/-2^20, +/-2^128, p=53,128,256,1024 and all four rounding
modes. Standalone JS generator uses a 2048-bit outward integer grid,
Machin's formula for pi with alternating atan tails, certified quadrant
reduction (not double-angle reconstruction), alternating Taylor tails
on [-1,1], and interval division for tangent. Both endpoints round
to identical exact dyadics in each row. Frozen fixture plus native
test; all previous cases preserved. Ordinary ABBA benchmark workflow
retriggered with comment-only change; it does not measure large
arguments. No native build or timings locally. Numeric HEAD before
this fix is 92e3116 (README-only change after c0d6010). No apply-format,
dependency pin changes or propagation. Require functional CI, ordinary
benchmark screening, maintainer format checkpoint and measured Algebra
rerun after Numeric->Interval->Algebra propagation before resuming
EOP-85. Continue checking other slow operations separately.

## 25 December 2026 — Native MP Bounds decimal magnitude

Symbolic activation regression at MP128 with sigmoid(-1000) exposed a
UBSan signed overflow in Bounds streaming: the nonzero MP enclosure
converted to binary64 zero, abslog10floor returned INT_MIN, and the
fractional-place subtraction overflowed. Share the native FloatMP
magnitude estimate already used by DecimalPrecision formatting with
Bounds. Use the actual binary exponent/significand for subnormal, zero
or infinite binary64 conversions of finite MP values, and compute the
common decimal-place count in a wide signed type with a checked cast.
Directed endpoint rounding and ordinary DP/zero formatting remain
unchanged. Regression checks exact rational containment of printed
endpoints for tiny signed and zero-crossing MP bounds, large MP bounds,
and both sigmoid(-1000) and softplus(-1000); positive tiny lower bounds
must remain positive. No change to numerical activation kernels. Fixed
notation still has the existing resource limits for extreme exponents;
this is not a scientific-notation redesign. Local build not executed.

## N0a — Integration-oriented performance baseline (28 December 2026)

Start from Numeric main `287518ae73ba5358e1b86eeaecd285b814ad3cc3`,
all six workflow runs green. The previous analysis used 0e10cfe;
the 12 intervening commits include FloatDP improvements and a separate
general activation diagnostic. Retain the current scalar and activation
batteries unchanged: old M147.1 ratios are historical and cannot be
the current DP53/MP53 baseline.

Add a separate executable, `benchmark_floatmp_integration_workload`.
It uses the shared Benchmarking Runner and absolute CLI parsers; it
reports median, MAD, min/max, sample and warmup counts, and actual
`sizeof(F)` and `sizeof(Bounds<F>)` in unwrapped stdout CSV. DP53
runs once; MP defaults to 53,64,65,128,256,257,512 bits. The limb
and inline-storage boundaries are intentional. The exact binary64
sources span signs and 17 binades; close operands differ by one
binary64 step; the gap operand differs by 160 exponent bits.
Non-dyadic rational sources are rounded once at the selected precision
to exercise nontrivial low limbs. Workloads include object construction,
copy/assignment, comparisons including literal zero, directed arithmetic,
cancellation, FMA, point-to-Bounds operations, nondegenerate interval
operations over all nine sign-class combinations, and eight-stage
scalar and interval Horner chains. Horner is a small recurrence proxy,
not a Taylor-model or integrator benchmark. Each Horner sample is
normalized per complete eight-stage chain, not per FMA.

Outside the timer, compare representative scalar enclosures, interval
corner results and three exact Horner evaluation points against Rational
arithmetic on the actual stored operands. This is a preflight sanity
check, not a proof of all interval results or a replacement for existing
independent frozen oracles. The loop retains every result via the
existing benchmark barrier. No changes to arithmetic, fixtures, CI
workflows or dependency pins; the existing Release benchmark build
target compiles the new executable.

Local maintainer commands (no recursive submodule initialization):
```sh
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON_BINDINGS=OFF
cmake --build build-release --target benchmark_floatmp_integration_workload --parallel
./build-release/benchmarks/benchmark_floatmp_integration_workload --bits 53,64,65,128,256,257,512 --iterations 20000 --samples 31 --warmups 2 2>&1 | tee floatmp-integration-N0a.log
```

For machine-readable CSV without Runner logging, capture stdout and
stderr separately (stdout uses CSV; stderr may include diagnostic logs).
Use --backend mp --bits 53 --operation horner_bounds_8 (or another
printed operation) to isolate a workload for a local sampling profiler.
Record CPU, compiler, flags, revision and executable hash; compare
revisions on the same host with fixed inputs and alternating runs.
No performance timings in CI. The initial benchmark is source-reviewed,
not locally compiled or measured; CI build and local run are pending.
Do not declare N0 complete until Numeric results and representative
Algebra/Function and Integration profiles identify actual hotspots.
Reuse Integration's benchmark_picard_native_precision for the initial
DP53/MP53 paired case if still available at the selected downstream
revision; pin the full dependency chain for before/after comparisons.
Collect allocation and copy evidence separately (sampling and allocation
profiling, not inferred from sizeof); record numerical work counts and
enclosure quality to separate changes in work from operation latency.

Campaign order: N0 baseline, N1 direct exact binary64/integer imports
and mixed comparisons, N2 wrapper/object lifecycle, N3 short arithmetic,
N4 paired directed rounding and validated FMA, N5 multilimb rounding
and in-place reuse, N6 storage only if measured evidence warrants it,
N7 general-argument transcendental and end-to-end qualification.
Maintain this journal at every intervention, preserve all rounding
modes, native exponent range and exact/special-value contracts; use
the same numerical implementation at every precision with justified
internal limb specializations. No DP approximation substituted for MP.
Prioritize by measured integration contribution; no arbitrary speedup
gate before establishing the baseline.

### N0a follow-up — Const-correct Horner preflight (28 December 2026)

At revision 08040ad7731769dec4c7982ec504e85943500e0d, the maintainer's
AppleClang ARM64 Release build fails at the three-point Horner preflight:
the braced initializer list contains two `const F*` endpoints and
one `F*` from the mutable vector of center points. Initializer-list
element deduction precedes conversion to the range-for variable type.
Explicitly bind the center to a `const F*` before forming the list,
so both FloatDP and FloatMP instantiate a homogeneous list. No change
to the three evaluation points, exact Rational checks, timed workloads,
sample counts, arithmetic or dependencies. At the failing revision,
Coverage and Sanitizers succeeded; Ubuntu, macOS, Windows and Format
failed. Only the reported compilation defect is addressed here;
new full build and benchmark measurements remain pending. No
apply-format or CI workflow changes.

### N0 scope decision — Numeric only (28 December 2026)

The maintainer explicitly removes N0b, N0c and N0d from the campaign.
This supersedes the earlier profiling and downstream qualification
requirements in N0a. Retain the N0a benchmark and existing Numeric
batteries as local measurement tools; no separate baseline-collection
or profiling phase is required before starting N1. N0a remains subject
to compilation and functional verification; timing data may be collected
locally when evaluating individual optimization candidates, not as a
mandatory preliminary profiling campaign.

All implementation, tests, benchmarks, qualification and journal
updates for N0–N7 are confined to Numeric. Do not modify Algebra,
Function, Integration or other downstream repositories, update their
Gitlinks, propagate Numeric commits, or require downstream measurements
as a gate during this campaign. Rigorous integration remains the
motivating workload, represented by the Numeric scalar, validated and
recurrence benchmarks. N7 qualification is Numeric-only; a separate
downstream integration decision is outside the present campaign.
Proceed to N1 (exact binary64/integer imports and mixed comparisons)
after addressing known functional failures, then N2–N7 in order, with
local Numeric before/after benchmarks as appropriate. Preserve the
historical journal, all numeric contracts and independent regression
oracles. No CI timing jobs or apply-format.

### N0a local measurement and general-purpose qualification policy (28 December 2026)

The maintainer supplied all 200 benchmark rows (25 operations, eight
backend/precision combinations, 20000 iterations, 31 measured samples,
two warmups). This establishes that the local executable ran through its
preflight and full measurement battery. Exact checkout SHA, CPU model,
compiler version, build flags and executable hash are not included in
the CSV; do not treat it as a controlled revision-to-revision comparison.
It is an initial reference, not evidence of a speedup. Medians in
nanoseconds, rounded here to three decimal places (Horner rows per
eight-stage chain):

| Operation | DP53 | MP53 | MP64 | MP65 | MP128 | MP256 | MP257 | MP512 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| construct_binary64 | 0.846 | 35.504 | 35.612 | 37.229 | 38.240 | 61.421 | 56.054 | 58.831 |
| construct_integer | 0.896 | 14.167 | 14.354 | 17.721 | 17.890 | 39.854 | 36.446 | 35.815 |
| copy | 0.846 | 1.771 | 1.769 | 1.781 | 1.769 | 1.769 | 20.573 | 16.523 |
| copy_assign | 1.625 | 5.463 | 5.463 | 5.467 | 5.465 | 5.460 | 22.012 | 18.663 |
| compare_zero | 1.869 | 2.571 | 2.571 | 2.581 | 2.571 | 2.571 | 2.571 | 2.681 |
| compare_integer_zero | 0.863 | 6.281 | 6.279 | 6.292 | 6.279 | 6.279 | 6.279 | 6.285 |
| compare_close | 2.094 | 3.712 | 3.712 | 4.294 | 3.712 | 3.712 | 4.283 | 3.944 |
| add_down | 3.735 | 18.660 | 18.240 | 34.444 | 35.300 | 115.283 | 108.358 | 111.419 |
| add_up | 7.117 | 18.194 | 17.733 | 34.921 | 35.540 | 116.890 | 108.921 | 110.508 |
| add_gap_up | 5.083 | 48.810 | 48.804 | 86.308 | 79.963 | 98.533 | 89.954 | 97.315 |
| sub_cancel_down | 5.094 | 19.696 | 19.702 | 22.775 | 25.890 | 78.171 | 70.592 | 89.383 |
| mul_down | 7.360 | 14.206 | 14.190 | 28.283 | 28.356 | 76.906 | 76.017 | 75.783 |
| mul_up | 6.285 | 14.546 | 14.523 | 33.710 | 31.910 | 99.985 | 95.146 | 94.190 |
| div_down | 5.552 | 14.742 | 14.537 | 78.385 | 100.906 | 156.662 | 207.669 | 256.965 |
| div_up | 5.554 | 14.815 | 14.637 | 81.246 | 103.971 | 178.165 | 227.162 | 285.821 |
| fma_near | 4.287 | 28.565 | 37.244 | 65.640 | 93.162 | 156.300 | 165.540 | 169.804 |
| fma_up | 10.365 | 25.360 | 34.875 | 58.031 | 93.927 | 161.710 | 164.677 | 171.463 |
| point_bounds_mul | 14.490 | 38.594 | 37.038 | 64.771 | 63.544 | 178.877 | 214.585 | 198.554 |
| point_bounds_div | 11.113 | 35.077 | 34.560 | 168.531 | 215.806 | 338.758 | 478.223 | 557.046 |
| bounds_add | 9.002 | 45.202 | 45.021 | 63.342 | 64.383 | 185.771 | 213.994 | 198.642 |
| bounds_mul | 14.392 | 72.438 | 71.885 | 101.425 | 98.665 | 210.058 | 260.837 | 250.471 |
| bounds_div | 14.713 | 68.760 | 65.590 | 188.656 | 225.254 | 431.110 | 585.696 | 637.669 |
| bounds_fma | 20.896 | 126.167 | 123.042 | 178.306 | 177.583 | 423.558 | 521.471 | 513.504 |
| horner_scalar_8 | 61.688 | 252.698 | 380.550 | 498.773 | 776.660 | 1280.231 | 1365.471 | 1647.565 |
| horner_bounds_8 | 266.823 | 986.208 | 1004.358 | 1558.694 | 1622.150 | 3761.683 | 4868.719 | 4952.823 |

Measured object sizes: FloatDP 8 bytes, Bounds<FloatDP> 16 bytes;
FloatMP 88 bytes, Bounds<FloatMP> 176 bytes at all measured precisions.
Object size excludes dynamic payloads. MP53/DP53 ratios: binary64
construction 41.98, integer construction 15.81, literal integer zero
comparison 7.28, large-gap add 9.60, nearest FMA 6.66, Bounds FMA 6.04,
Horner scalar 4.10, Horner Bounds 3.70. MP65/MP64 division down 5.39,
MP257/MP256 copy 11.63. These motivate investigation of the already
planned native imports, short/gap arithmetic, division and ownership;
they do not establish causal attribution or application-wide speedups.
The maximum relative MAD among the 200 rows is about 5.81% (MP512
compare_close); repeat controlled comparisons when changes approach
measurement variability.

**Scope clarification from the maintainer.** Optimize Numeric as a
general-purpose library, independently of any consumer's operand
distribution. Integration motivates the campaign but must not determine
its qualification workload. N0a is a useful broad screening battery,
not a sufficient acceptance test for every optimization. Its limited
binary64 source range, small integer pool, fixed exponent gap and
partially short significands do not exercise all relevant branches.
Do not optimize just the inputs or aggregate medians in this table.

For each N1–N7 intervention:
- Identify the modified numerical path, its dispatch conditions, exact
  contracts, boundary cases and unaffected/fallback paths before changing
  the implementation. Use the existing benchmark batteries when they
  cover these paths; otherwise add deterministic, named operation/input
  classes that exercise them. Keep historical workloads unchanged.
- Choose relevant input classes across signs, actual significand lengths
  (not just nominal precision), exponent ranges and relative gaps,
  exact/inexact results, rounding modes, carry/cancellation/tie cases,
  mixed precisions, storage boundaries and special values. Cover
  conditions immediately below, at and above relevant dispatch
  thresholds; include ordinary and adversarial values, and full-width
  operands on multilimb paths. For transcendental kernels include
  argument-reduction and refinement regimes. The matrix is selected
  per intervention, not an indiscriminate Cartesian product.
- For N1 specifically, distinguish small and full-width signed/unsigned
  integers, exact powers and neighboring values; binary64 zero, ordinary
  normals across binades, subnormals, maximum finite and nonfinite inputs;
  destination precisions below, at and above exact representability;
  mixed comparisons including equal/adjacent values and widely separated
  exponents. Include fallback controls. Exercise all applicable rounding
  modes. Keep independent exact-oracle correctness tests distinct from
  timed measurements, including existing special-value contracts.
- Measure OLD and NEW using identical benchmark source/input classes,
  operation counts, precision, build settings and host. If a new
  benchmark is required, make it available against the unchanged OLD
  implementation as well. Verify checkout and executable hashes, retain
  per-class median and dispersion, repeat alternating runs when needed,
  and compare MP against itself at the same precision; DP53 is a useful
  reference, not a substitute for OLD/NEW.
- Qualify speedups on the affected classes and screen unaffected classes
  with the established batteries. Do not mask a reproducible regression
  in one class with improvements in another or with a global aggregate.
  Investigate and resolve reproducible avoidable regressions before
  qualifying the intervention. Do not impose an arbitrary numerical
  tolerance or speedup target; document evidence, uncertainty, and
  any remaining tradeoff requiring maintainer approval. Preserve exact
  rounding, special values, precision and enclosure soundness.
- Record coverage, correctness qualification, local measured results,
  revisions and remaining limitations in this journal. CI remains
  functional/build qualification, not a timing service.

No extra preliminary profiling phase, no downstream benchmark or
propagation, no consumer-specific qualification gate. No finite
benchmark matrix can prove absence of performance regressions for every
possible input or architecture; the goal is systematic path-based
coverage and no known reproducible avoidable regressions within Numeric.
N0a local execution is evidenced by the supplied rows; N1 proceeds
subject to the existing functional CI policy. This entry changes
documentation only.

## N1a — Direct binary64 import (28 December 2026)

Base: Numeric main b7613d28f660bf4acba76bb9ee6c259932ff03e1.
This is the first production optimization in N1. The N0a local MP53
binary64-construction median was 35.50415 ns (DP53 0.8458 ns), but
that one input distribution is not an acceptance test.

Decode the IEEE binary64 sign, 11-bit exponent and 52-bit fraction.
For normal inputs import (2^52+fraction)*2^(field-1075); for nonzero
subnormals import fraction*2^-1074. No denominator, Integer, Rational,
floating calculation, or intermediate rounded FloatDP result is needed.
Reuse round_short on a borrowed single word for p<=64 and the existing
round_scaled_integer otherwise. Trailing zero removal is unnecessary:
the width/scale normalization and guard/sticky rounding produce the
same result. Retain the constructor's precision validation, signed
zero, signed infinity and canonical unsigned NaN. Both FloatDP import
constructors and ExactDouble assignment inherit this path. No new
rounding algorithm or public API. The existing binary64 assumption is
already enforced in floatdp.cpp. No change to arbitrary Rational,
Dyadic, integer or mixed arithmetic; those are separate candidates.
NaN payloads and host signalling-NaN exception flags are not represented
in FloatMP; no claim about preserving incidental host FP flags.

Add a normal CI functional case in test_float_rounding: both signs,
normal/subnormal/exponent boundaries, special values, sparse/dense
fractions, even/odd halfway cases and their neighbors and carry, 13
precisions from 2 through 1024, all four modes. Compare both import
overloads to the previous Rational route (frexp-based independent
decoding), including native kind, sign, normalized exponent,
significand and precision. This is a differential check of import
and delegation, not an independent proof of the shared rounding
kernels, which retain their existing exact-oracle coverage.

Add benchmark_floatmp_import with separate CSV rows for precision,
rounding, sign, input class and source. Classes include signed zeros,
infinities, quiet NaNs, powers of two, sparse normal significands,
dense normal inputs in low/middle/high binades, sparse/dense
subnormals, and low-precision halfway/neighbor/carry cases. The
preconstructed Rational controls in low/middle/high/subnormal classes
exercise the unaffected generic constructor; do not time Rational
construction in these controls. Default 11 precisions, 2000 operations
and 11 samples, optional CLI overrides. Each class must be assessed
separately, not via a sum of medians. Keep the N0a and historical
batteries unchanged as broader regression controls.

For OLD/NEW use the same new benchmark source and CMake registration
in an isolated OLD worktree at the base above (copy only the new
benchmark .cpp and benchmarks/CMakeLists.txt from NEW; no production
or dependency changes). Build both Release targets and compare
same-host runs in alternating OLD/NEW order, keeping CSV results,
MAD, checkout and executable hashes. Existing benchmark_floatmp
and benchmark_floatmp_integration_workload remain available to screen
unaffected operations. No recursive submodule initialization, timing
in CI, downstream profiling or propagation. Functional CI and local
per-class measurements are pending; no speedup is claimed yet.

Maintainer policy: no documentation-only commits going forward.
Accumulate measurement and qualification updates in this journal
with the next actual code intervention. Preserve the earlier entries
as history; no change to the Numeric-only scope.

### N1a qualification update — Local ABBA results (28 December 2026)

Maintainer supplied four complete ABBA logs (OLD b7613d2, NEW 2f8a54d,
revisions as prescribed in the run instructions; logs do not themselves
record executable hashes). Each contains 1,352 matching configurations,
20,000 iterations, 31 samples and two warmups: 1,000 binary64 and 352
Rational controls. Compare mean of the two run medians for each variant,
then summarize the per-configuration OLD/NEW ratios. All 1,000 binary64
configurations have both NEW medians below both OLD medians; speedups
range 1.812x to 18.365x, median 9.016x. Median ratios by destination p:
2:8.966, 24:8.957, 52:8.874, 53:14.110, 54:13.668, 64:9.425,
65:9.266, 128:9.164, 256:3.693, 257:3.973, 512:4.256.
Rational controls show median time increase 0.882%; 13 have both NEW
medians lower, 245 overlapping run-median ranges, 94 both NEW higher.
Largest mean-median increases: MP2 nearest positive normal_low 14.31%
(one early noisy run), MP64 downward positive normal_middle 5.42%,
MP512 toward-zero positive normal_low 5.18%. These controls' source
is unchanged; code placement and measurement noise are possible but
not established causes. Retain the proven binary64 improvement;
do not declare the controls fully qualified. Targeted BAAB repeat
at 64 and 512 bits remains open. Ubuntu, macOS, Windows, Sanitizers
and Coverage green at 2f8a54d; Format red (maintainer checkpoint).
No downstream measurements or propagation.

## N1b — Direct builtin and arbitrary integer import (28 December 2026)

Base 2f8a54d922add2818be26df201f68b533c96c6e9. The old builtin
constructors constructed Integer, then used the ratio constructor
with denominator one; the latter always copied the source magnitude
before rounding. Instead take an unsigned single-limb magnitude
without signed overflow, normalize and round through the existing
short or generic kernel. The signed minimum uses unsigned subtraction
and never negates INT64_MIN. Preserve the existing conversion through
64-bit builtin types, all four modes, canonical positive integer zero,
precision validation and assignment contracts (signed builtin assignment
nearest; unsigned and Integer assignment current rounding). Arbitrary
Integer imports bypass the denominator-one ratio dispatch. At p<=64
round the borrowed nonzero magnitude directly, including large integer
inputs; at p>64 copy once and use the established owned rounding kernel.
No change to the ratio implementation or N1a binary64 source, public
overloads, exponent range or rounding policies.

New functional case compares normalized metadata and significands
against from_ratio(n,1), i.e. the prior import route, at 15 precisions
from 2 through 1024, all modes, signed and unsigned builtins, integer
width/limb/storage boundaries, signed minimum/maximum, unsigned maximum,
dense/sparse values and midpoint/neighbor/carry cases. Test builtin
and Integer assignment as well as constructors; restore ambient MP
rounding via RoundingSession. The differential check is not a new
independent rounding proof; retain the frozen construction/rounding
oracles already in CI.

Add benchmark_floatmp_integer_import, with distinct source, sign
(in class name), actual input width, destination precision and
rounding rows. Builtin/Integer classes include zero, signed minimum,
unsigned maximum, sparse/dense 7/31/32/53/63/64-bit inputs, arbitrary
65/128/256/257/512/1024-bit magnitudes, and halfway/neighbor/carry
at each destination precision. Preconstructed inputs are outside
timing; unchanged genuine-ratio and binary64 controls remain separate.
Constructors and public integer assignment are measured separately;
assignment uses a persistent destination and the selected ambient
rounding mode (signed builtin assignment retains nearest). Broader
N0a/historical batteries screen other paths. No aggregate
acceptance, no timings in CI. Use identical new benchmark .cpp and
CMake registration copied into an isolated OLD worktree, as for N1a.
Measure OLD/NEW in alternating order and keep hashes and per-class
CSV medians/MAD. Native build, test and local timing of N1b pending.
No documentation-only commit, no dependency change or propagation.

### N1b qualification update — Local ABBA and BAAB (28 December 2026)

OLD 2f8a54d, NEW 11a9c17 (the revisions prescribed in the instructions;
the CSV logs do not themselves contain executable hashes). Recomputed
from the eight complete logs, matching the full configuration keys
and averaging the two run medians for each variant. First ABBA:
8,928 configurations per run, 8,840 affected and 88 controls;
8,787/8,840 affected configurations improve, median speedup 1.842x,
MP53 2.314x. Every affected configuration at p<=128 has both NEW
medians below both OLD medians (6,560 rows). Median ratios by p:
2:2.198, 24:2.192, 32:2.262, 53:2.314, 63:2.289, 64:2.303,
65:1.412, 128:1.414, 256:1.151, 257:1.182, 512:1.135.
Controls median time increase 1.483%; a concurrent Codex session
may have influenced timings, but causality is not established.
Targeted BAAB repeat at p=24,256,512: 2,424 configurations per run,
2,400 affected, 24 controls. Speedup medians 2.232x, 1.132x, 1.149x,
respectively; 2,372/2,400 improve. Controls median time increase
0.654%. Ten affected configurations have both NEW medians above
both OLD medians in BOTH campaigns, all p=256 with dense 512/1024-bit
Integer sources. In BAAB their median increase is 3.901% (3.550 ns),
range 1.401 to 7.440 ns, largest relative increase 7.140%
(104.200 -> 111.640 ns, 512-bit dense negative, nearest constructor).
The 512-bit signed-minimum assignment anomaly reduces to a small
difference in BAAB. No claim of absence of regressions. Maintainer
explicitly accepts N1b as complete without any performance debt or
mandatory corrective follow-up. These ten measurements are retained
only as historical evidence, not as open issues or gates for N5.
N5 shall independently pursue general multilimb and memory
improvements based on its own evidence; no N1b-specific remeasurement
or recovery is required. No additional run on the unchanged N1b
implementation requested. Ubuntu, macOS,
Windows, Sanitizers, Coverage green at 11a9c17; Format red.

## N1c.1 — Exact mixed FloatMP/FloatDP comparison (28 December 2026)

Base 11a9c170d09e32f87236cd94f5824dcd1f926101. Replace the two
FloatMP/FloatDP comparison bodies' Rational conversion with exact
native FloatMP import of the binary64 operand at 53 bits (N1a) and
the existing native FloatMP comparison. Every binary64 finite
value, including subnormals, is exactly representable at that
precision with the MP exponent range. Do not convert to the other
operand's possibly smaller precision, nor convert the MP operand
to DP. Native comparison handles signed zeros, infinities, NaNs,
different precisions and arbitrarily separated exponents; when
leading positions agree, alignment is bounded by the significand
widths, and the shifted comparison operand fits at most one limb
for this mixed pair. No new public overloads or rounding/comparison
algorithm. Existing relational operators use the two cmp bodies.
ExactDouble, Integer and builtin mixed comparisons are a separate
increment of N1c, as their implicit Rational overload routing needs
separate overload-resolution and semantic qualification. No changes
to MP/MP or Rational comparison.

Add a normal CI functional case using exact Rational ordering on
bounded inputs, both operand orders and all six relational operators.
Cover p=2..1024 at 13 representative widths, all ambient MP rounding
modes, signed zeros, infinities, quiet NaNs, signed normal/subnormal
sources, low/middle/high exponents, sparse/dense fractions, neighboring
MP values around one, and native MP min/max with analytical expected
ordering (no unbounded Rational conversion). Use bounded sampled pairs,
not the full Cartesian product.

Add benchmark_floatmp_mixed_compare with rows separated by MP
precision, sign, input class, source and operand direction. Includes
zero and special categories, opposite signs, equal powers of two,
dense low/middle/high binades, sparse normal and subnormal values,
neighbors on each lattice, distinct binades and native exponent
limits. Controls use preconstructed MP53 and Rational operands
for selected bounded classes. Measure both MP/DP directions separately,
without timing input setup or aggregation. Use the same new benchmark
source and registration in OLD and NEW worktrees; default 11 widths,
2,000 iterations and 11 samples, optional CLI overrides. Compare
per-class median and MAD, and record revision and executable hashes.
Functional build and local timing pending; no speedup claimed yet.
No downstream propagation, no timing in CI, no documentation-only
commit or formatting intervention.

### N1c.1 qualification update and Windows benchmark portability (28 December 2026)

Local ABBA results supplied by the maintainer, OLD 11a9c17 and NEW
d051998 as prescribed in the instructions. Prior analysis of the four
logs found 1,408 configurations per run: 1,056 affected and 352
controls. Using the mean of the two run medians for each variant,
all 1,056 affected configurations improved (1,054 with both NEW
medians below both OLD medians). Median speedup 4.44x, MP53 5.24x;
range 1.16x to 10.52x. Median ratios by p:
2:3.985, 24:4.054, 52:4.055, 53:5.244, 54:4.212, 64:4.203,
65:4.229, 128:4.369, 256:5.379, 257:5.075, 512:4.881.
Median time changes of unchanged MP/MP53 and MP/Rational controls
were -0.78% and -0.84%, respectively. No systematic control
regression established; no additional local run requested.
These observations cover the measured classes and host only.
The logs do not themselves establish the executable hashes.

At d051998 Ubuntu, macOS, Coverage and Sanitizers succeeded.
Windows Debug succeeded on x86 and ARM, while both Release jobs
failed building benchmarks. The maintainer supplied the MSVC
diagnostic C4459, promoted to C2220 by /WX: the local name
infinity shadows Ariadne::infinity declared in real.hpp.
Rename the local binary64 special values to dp_infinity_value
and dp_nan_value (the latter proactively), preserving all workload
labels, inputs, operations and measurement settings. No production
arithmetic change and no suppression of compiler warnings.
New Windows build qualification pending.

The maintainer manually disabled Format during N0–N7 on
28 December 2026 (workflow state verified disabled_manually).
Do not treat Format as an intermediate gate or run apply-format
on the maintainer's behalf. Re-enable and qualify formatting before
campaign closure. No dependency propagation or documentation-only
commit.

## N1c.2 — ExactDouble and integer mixed comparison (28 December 2026)

Base f7a460fb492bac6d383c9de904f8e0a4cec7fcb0. Add constrained
mixed cmp and six relational operator overloads for actual ExactDouble,
Integer and builtin integral types, in both operand orders. Do not
intercept implicit conversions from unrelated numeric types. Binary64
reuses N1a's exact MP53 import and existing native MP comparison.
Integer comparison borrows its magnitude; builtin integral sources
provide a single-limb unsigned magnitude with well-defined signed
minimum handling. No conversion to Rational or rounding of an operand
to the other operand's precision. Integer and Rational comparisons
share the existing scaled magnitude ordering kernel: compare leading
positions first and align only when widths match after scaling.
No change to the cross-product or special handling of Rational.
Signed zero, signs, infinities and unordered NaNs retain exact ordering.
The native signed exponent difference never determines an unbounded
allocation. No change to MP/MP or MP/DP comparison bodies.

Functional case compares to exact Rational/Rational ordering on
bounded inputs; exercises both cmp directions and all relational
operators across p=2..1024, all ambient MP rounding modes, builtin
signed/unsigned extrema, arbitrary integer widths through 1024,
binary64 sign/special/subnormal/exponent classes, neighboring MP
values and native MP exponent limits with analytical expectations.
Add benchmark_floatmp_exact_compare with distinct source, operand
width/sign/class, MP precision and public comparison operation.
Benchmark exact aligned/neighbor, opposite sign, distinct exponents,
zero and specials, dense/sparse integers and binary64 and prebuilt
Rational controls. Default nine widths and 2,000 iterations/11
samples, to keep the matrix practical; run ABBA locally with identical
benchmark source and registration on OLD and NEW, no timed CI runs.
No performance claim before measurement. Functional CI pending.
Format remains disabled; no downstream propagation.

### N1c.2 qualification update (28 December 2026)

At a035c94 all five functional workflows (Ubuntu, macOS, Windows,
Sanitizers and Coverage) succeeded. Format remains disabled.
Local ABBA, prescribed OLD f7a460f and NEW a035c94: four complete
CSV logs of 9,360 rows each, 8,667 directly affected and 693 Rational
controls; configurations and order match across runs. Control keys
have 126 duplicate occurrences because source provenance is not in
the control label; match by identical row order, not by aggregation
on the non-unique key. Average the two run medians for each variant.
All 8,667 affected rows improve, with both NEW medians below both
OLD medians. Median speedup 3.0746x, range 1.3385x–20.9863x;
MP53 3.0644x. Source medians: ExactDouble 4.1123x, Integer
3.0963x, signed builtin 2.7484x, unsigned builtin 2.7504x.
Median by precision: 2:3.3228, 24:3.0775, 53:3.0644, 64:3.0378,
65:3.0684, 128:2.9994, 256:3.0780, 257:3.0865, 512:3.0648.

Rational control timings increased by a median 2.5142% (0.825 ns):
563/693 higher average medians, 499 with both NEW medians above
both OLD medians, 56 above +10%, 11 above +20%. Worst row:
MP128 binary_field_1023_dense_positive_aligned, 19.15935 ->
28.417725 ns (+48.3230%, +9.258375 ns). The other three MP128
binary_field_1023 dense/sparse signed rows also increase >44%.
These are observed timings, not proof of a particular compiler
or microarchitectural cause; the logs do not establish executable
hashes. The maintainer approves one small common-kernel improvement
before N1d; no separate Rational/Integer implementations.

## N1c.3 — Allocation-free aligned scaled comparison (28 December 2026)

Base a035c945656275393931e7f70ae0515c4e78711c.
The N1c.2 shared scaled-magnitude comparison still materializes a
shifted BigUnsigned when leading binary positions coincide; even
zero shifts construct a temporary. This cost is unnecessary.
Preserve the overflow-safe leading-position test and compare the
equal-width aligned values using borrowed limb views: compare the
narrow magnitude with the high bits of the wide magnitude after a
virtual right shift, then use the existing any_bits_below helper
to break an otherwise exact tie. For a single resulting limb use
one bounded scalar shift; zero exponent uses the existing direct
comparison. Both exponent signs use the same helper with reversed
operands/sign where appropriate. No dynamic allocation, copying
or materialization of shifted magnitude in this kernel. Rational
still performs its existing cross product; special values and sign
handling are unchanged. MP/MP and binary64 comparison code is not
altered. This optimization avoids a proven unnecessary operation;
recovery of the Rational performance regression is a hypothesis
until locally measured, and the original cause may include compiler
inlining decisions. No platform-specific compiler attributes.

Add independent Rational-ordering tests for Integer and genuine
Rational operands, both signs and operand directions. Test zero,
positive and negative exponents, widths straddling 64 and 256 bits,
shift gaps 0/1/63/64/65/127/128/129/255/256/257, exact ties,
neighbors and zero/sparse/dense discarded tails. Existing tests
remain intact. Compare pre-N1c.2, N1c.2 and this revision using
the same existing exact_compare benchmark and its class rows on
the maintainer's machine; begin with representative precisions
including MP128, where the Rational slowdown was largest. No
timed CI measurements. Functional and performance qualification
pending. Format stays disabled; no downstream propagation.

### N1c.3 qualification update (28 December 2026)

At 907abfd all five active functional workflows (Ubuntu, macOS,
Windows, Sanitizers, Coverage) succeeded. Format remains disabled.
Local ABCCBA, prescribed A=f7a460f, B=a035c94, C=907abfd.
Recomputed all six CSV files, 5,200 rows each, 4,815 mixed target
rows and 385 Rational controls, at p=24,53,128,256,512.
Identical configuration sequence across all six files; 70 duplicate
control-key occurrences matched by sequence rather than aggregation.
Average the two run medians for each version. The logs do not
establish executable hashes. A/C: all 4,815 target configurations
improve, with both C medians below both A medians; median 3.92234x,
range 1.48470x–20.96811x. Median per precision: 24:3.67582,
53:3.66941, 128:3.54089, 256:9.52278, 512:5.90978.
Source medians A/C: ExactDouble 4.13042x, Integer 6.00299x,
signed 3.53399x, unsigned 3.72577x. B/C target median 1.00349x
(overall includes many paths unaffected by the alignment change).
The B/C improvement is concentrated in aligned/neighbor integer
comparisons; 838 target rows have both C medians above both B
medians, median increase 0.27709 ns, maximum 3.42085 ns. A/C
Rational controls: 352/385 improve, median 1.42987x; 26 have both
C medians above both A medians (median +0.72918 ns, max +1.43332 ns).
All four previously problematic MP128 binary_field_1023 controls
now improve relative to A, by 14.47–17.46% in time.
B/C Rational median speedup 1.46545x. The large initial C zero
control outlier is not reproduced in its second execution.
Accept N1c as complete for these measured classes; no further
dedicated regression recovery. N1b remains accepted with no
outstanding performance debt; N5 is independent.

## N1d.1 — Direct binary64 import for mixed arithmetic (28 December 2026)

Base 907abfdd94f84d45fe25fffab3bf6c504da7efe4.
The existing mixed_binary implementation used Rational to import
every ExactDouble/FloatDP operand, even on the ordinary finite
path. Reuse N1a's exact binary64 import at MP53. Construct the
Rational only inside the existing special-value fallback; finite
nonzero operands and the additive identity path no longer require
it. Preserve the output precision of the original MP operand,
single rounding, canonical mixed-arithmetic zero/cancellation
semantics, exponent-range checks and all existing arithmetic kernels.
Do not replace mul/div exponent bookkeeping by same-precision
operations: their overflow contract at native exponent limits
requires separate qualification. The Rational fallback is
intentionally unchanged in this increment.

Add an exact Rational arithmetic reference case for both public
binary64 types, all four operations, both operand orders, all four
rounding modes, 12 MP widths, signed zeros, infinities, quiet NaNs,
sparse/dense normal/subnormal sources, cancellation and neighboring
MP operands. Check complete result representation and precision.
Test multiplicative identities and additive zero at native exponent
limits analytically rather than exporting unbounded Rational values.
Add benchmark_floatmp_mixed_arithmetic with sign/input class,
source, operation, direction, precision and rounding separated;
preconstructed operands, explicit special-value fallback classes,
aligned and distant exponents, neighboring/cancelling operands,
native exponent-limit identities and unchanged MP/MP controls on
selected exact operands. Same source on OLD/NEW; timings only on
maintainer host, no timed CI runs. Defaults 9 widths, 2,000
iterations, 11 samples. Functional CI and local timings pending.
N1d subsequent increments will examine special-value routing and
the remaining exact scaled-ratio machinery; do not broaden this
commit into unrelated kernel rewrites. No downstream propagation,
Format disabled, no documentation-only commit.

### N1d.1 qualification update (28 December 2026)

At 90dae11 all five active functional workflows succeeded.
Local ABBA (prescribed OLD 907abfd and NEW 90dae11), as reported
in the preceding analysis: 11,280 rows per run, 10,480 mixed
and 800 MP/MP controls, p=24,53,128,256,512, all four modes.
10,479 mixed rows improved on average, 10,472 consistently;
median speedup 1.66x overall, 2.00x ordinary, 4.15x additive
zero identities, 1.19x Rational fallback. Ordinary operation
medians add 2.1487x, sub 2.8722x, mul 1.6268x, div 1.6534x.
Single mixed average regression (+6.19%, MP24 toward zero
both-infinite multiplication) not reproduced across both runs.
MP/MP controls median time change -0.36%; 52 consistently
higher, median +0.028 ns, maximum +8.89 ns.
Accept N1d.1 without dedicated regression recovery.
Measurements limited to observed classes; logs do not establish
executable hashes.

## N1d.2 — Native special-value mixed arithmetic (28 December 2026)

Base 90dae11. Remove the remaining Rational fallback.
Add/sub use the existing native kernel with the requested MP
output precision, retaining the identity shortcut and canonical
positive zero. Special mul/div use existing native dispatch,
which cannot enter finite nonzero exponent arithmetic for these
inputs. Canonicalize zero outputs to positive zero; an infinite
quotient with a zero divisor uses the numerator sign regardless
of the divisor zero sign. This preserves the historical Rational
mixed-arithmetic contract rather than changing homogeneous
FloatMP signed-zero semantics. No new algorithm or public API.
Finite nonzero mul/div exponent bookkeeping unchanged.
Retain existing Rational-oracle tests, extend analytical native
exponent-limit checks with signed zeros, infinities and NaNs,
both binary64 types and all modes. Add five signed-zero and
zero/infinity benchmark classes; retain existing workload and
controls. Use identical revised benchmark on OLD and NEW.
Local maintainer timings only; CI functional/build qualification
pending. Format disabled; no downstream propagation. N1d.3
remains the separate finite scaled-ratio optimization.

### N1d.2 qualification update (28 December 2026)

At f2a3afc Ubuntu, macOS, Windows and Sanitizers succeeded.
Coverage was still running when checked before N1d.3; no
functional failure known. Format remains disabled.
Local ABBA (prescribed OLD 90dae11, NEW f2a3afc): 12,880
unique matched configurations per run, 51,520 medians, five
precisions (24,53,128,256,512), all four rounding modes.
The maintainer requested shorter timing campaigns; this run
uses 5,000 iterations, 15 samples, 1 warmup. Estimated timed
work from recorded medians 4m27s (not elapsed wall time).
Median relative MAD below 0.46% in each run. All 4,000 former
Rational-fallback rows improved with both NEW medians below
both OLD medians; median speedup 7.06x, maximum 12.95x.
Per-precision median/minimum speedups: 24:6.93/3.69,
53:7.00/4.17, 128:7.09/2.87, 256:7.16/2.33, 512:7.15/2.52.
Ordinary median time change -0.73%; per precision
24:+1.50%, 53:-0.36%, 128:-1.27%, 256:-0.54%, 512:-2.93%.
MP24 dense positive aligned subtraction classes show median
increases of 12.29–14.81%, generally 3–5 ns, max 6.55 ns
excluding initial-run anomalies. Cause not demonstrated;
no dedicated corrective intervention. Accept N1d.2 measured
performance. No claim beyond measured configurations, no
executable hashes established by the logs. Prefer the shorter
local measurement protocol unless a targeted repeat is needed.

## N1d.3 — Reuse native finite product/quotient kernels (28 December 2026)

Base f2a3afc. Finite nonzero mixed mul/div previously built an
owned integer ratio, normalized it for an explicit wide Integer
scale check, then rounded it through from_unsigned_ratio, repeating
normalization and using Integer exponent arithmetic even when
all intermediate exponents fit. Add a conservative sufficient
range proof before that exceptional path. An exact finite nonzero
binary64 imported at MP53 has stored exponent in [-1126,971];
the product normalization adds 52 or 53. Quotient normalization
and the intermediate power-of-two denominator shift have absolute
adjustments bounded by 2*p+53 for p-bit MP. A signed headroom
of 2*p+2048 at both ends of the MP stored exponent range therefore
also protects the combined scale, reverse-division negation,
and rounding carry. Check that the bound itself fits before
computing it. Use the same existing native mul/div kernels at
the original MP width whenever this proof holds; this eliminates
owned ratio setup, duplicate normalization, and wide Integer
exponent arithmetic for the ordinary path. No new arithmetic
or rounding algorithm. The preexisting exact wide-scale route
is retained only where the sufficient guard cannot certify
intermediate range. It preserves the checked unrounded exponent
and infinity-on-rounding-carry contract, including native-limit
identities; no catch-and-retry dispatch or assumption that a
rounded overflow is equivalent to an unrounded exponent error.
Add/sub and special-value kernels unchanged; no API change.

Keep the bounded Rational reference suite. Add independent
range/rounding reference tests at each native exponent boundary,
one step away, and immediately on both sides of the guard, at
p=2,24,53,64,65,128,256,257,512. Use exact signed significand as
a coefficient with exponent zero, bounded Rational multiplication
or division and separate exact Integer exponent restoration.
Toward-zero reference gives the unrounded normalized exponent;
test checked overflow versus a rounded carry to infinity, exact
output exponent/significand, both binary64 types and both orders,
both signs and all modes. Include power-of-two and non-power-of-two
divisors, subnormal and maximal binary64, and the next value above
one. Extend the existing benchmark only with four guard boundary
classes (products and quotients, both directions, mixed signs).
Keep all previous classes and unchanged MP/MP controls; identical
benchmark source OLD/NEW. Use 5,000 iterations, 15 samples, 1 warmup
and representative precision matrix as in N1d.2. Functional and
local performance qualification pending. No timed CI, no downstream
propagation, no standalone documentation commit. Format disabled.

### N1d.3 qualification update (28 December 2026)

At 69ec213 all five active functional workflows succeeded.
Local ABBA (prescribed OLD f2a3afc, NEW 69ec213): 13,520
matched unique configurations per run, 54,080 medians, p=24,
53,128,256,512, all four modes; 5,000 iterations, 15 samples,
1 warmup. All 4,000 guarded finite mul/div targets improve
with both NEW medians below both OLD medians; median 2.21x,
max 4.13x, median absolute saving 40.37 ns. 3,680 ordinary
targets median 2.213x, 320 guard-inside targets 2.200x,
560 guard-outside/native-limit rows 0.998x. Per precision
ordinary mul/div median speedups: 24:2.559/2.389,
53:2.598/2.408, 128:2.023/1.592, 256:1.892/1.434,
512:2.159/1.612. MP53 median OLD/NEW ns: mul 64.26/24.61,
div 56.57/23.56. Median time changes for unaffected paths:
mixed add/sub +1.26%, special values +0.25%, exceptional
+0.18%, MP/MP controls +1.17%. 194/800 MP/MP controls
consistently slower, median +1.11 ns among those, max +7.90 ns.
Mixed zero-add MP128 cases up to +35.76% (~8 ns); ordinary
add/sub maximum increase 14.31 ns. Variability higher in
the second execution, cause not established for all changes.
Accept N1d.3, close N1 without dedicated mixed-arithmetic
recovery. Mixed operations are relatively rare in maintainer
workloads; prioritize general homogeneous arithmetic/lifecycle.
Estimated timed work 3m43s, not wall-clock elapsed time.
No hashes established by the logs; no claim outside measured
classes. N1b remains accepted, N5 independent.

## N2a — Direct copy assignment (28 December 2026)

Base 69ec213. FloatMP copy assignment formerly constructed
a complete copy and swapped all members, defeating reuse of
the destination heap. BigUnsigned default copy assignment
updated its inline array before its potentially throwing
vector copy assignment. Define explicit BigUnsigned assignment
with heap preparation first, then nonthrowing inline array
and size copies. If capacity suffices, resize and copy the
trivial limbs without allocating; otherwise construct a new
vector before committing with swap. This explicitly preserves
the destination value on allocation failure and reuses capacity
without relying on vector copy-assignment allocation strategy. FloatMP now assigns the significand first,
then its nonthrowing metadata, rather than constructing a
temporary and swapping. Self-assignment is unchanged. No
storage-layout, allocation-policy, move/swap, arithmetic,
rounding, precision propagation or public API change. Retain
the existing copy constructor and avoid changing BigUnsigned's
borrowed-view assign contract in this increment.

Test BigUnsigned cross-storage assignments at 0,1,2,4,5,8,16
limbs, self-assignment, source independence and subsequent
arithmetic. FloatMP representation tests cross 2,53,64,65,
256,257,512,1024 bit sources/destinations, all modes, both
signs, signed zero, nonfinite and extreme exponents; preserve
precision and metadata exactly. Repeated growth/shrink tests.
Strong exception guarantee justified by ordering and trivial
vector elements; no injected allocation-failure test yet.
New class-separated benchmark_floatmp_lifecycle measures
direct FloatMP and BigUnsigned copies, assignments into reused
same-width destinations and alternating small/large/zero
and dense/sparse sources, self assignment, swap controls,
special values, equal-precision conversion and homogeneous
add/mul controls. Fixed preconstructed operands, same benchmark
on OLD/NEW; no timing CI. Alternating classes measure both
directions together; same-width isolates reuse, not an
allocation-count measurement. Use 20,000 iterations, 15 samples,
1 warmup for this much smaller timing matrix (sub-ns effects
require more samples than the broad mixed arithmetic workload).
Functional and local performance qualification pending. Format
disabled; no downstream propagation or doc-only commit.
N2b conversion temporaries, N2c moves/swaps if justified and
N2d wrapper copies remain separate, evidence-driven increments.

### N2a measurement update (28 December 2026)

At 79a70fd Ubuntu, macOS and Sanitizers succeeded; Windows
and Coverage were still running before N2b. Local ABBA
(prescribed OLD 69ec213, NEW 79a70fd), 220 unique matched
configurations per run, 880 medians; 20,000 iterations,
15 samples, 1 warmup. FloatMP copy assignment: 80/80
average improvements, 78 strict wins, median 2.19x,
maximum 5.92x, median absolute saving 3.32 ns. Same-width
median speedup 2.45x. MP53 5.61/2.37 ns, MP128
5.61/2.29 ns, MP256 5.61/2.29 ns, MP257 23.44/4.97 ns,
MP512 19.48/3.29 ns, MP1024 20.22/3.98 ns. Median
speedups across zero/small/large/pattern/negative-zero/
infinity/NaN alternating classes: 2.17/2.19/2.92/2.22/
2.14/2.13/2.13x. BigUnsigned already reused vector
capacity before N2a; a few alternating-storage classes
regress (5 limbs/zero 4.72 to 5.78 ns; 5 limbs/1 limb
4.73 to 5.99 ns; 8/16 limbs 3.61 to 4.24 ns). The
resize/copy growth may cause redundant writes; not
proven by profiling. No dedicated corrective campaign.
Median time changes of controls: FloatMP copy -0.29%,
self assignment +0.72%, swap pair -1.70%, BigUnsigned
copy +3.58%, homogeneous add +1.31%, mul -0.55%.
Same-precision construction -20.75%; MP53 7.72 to
6.08 ns still substantially exceeds plain copy (~1.8 ns).
Initial MP2/MP24 rows have significant run variability;
later NEW/OLD pair confirms assignment benefit. Accept
N2a measured performance; no new allocation-failure
injection evidence, no executable hashes established by
logs. Estimated timed work 2.56s, not wall-clock elapsed.

## N2b — Direct construction from an existing FloatMP (28 December 2026)

Base 79a70fd. The precision-selecting copy constructor
previously default-constructed a zero FloatMP and copy-assigned
its source even when precision was unchanged. Delegate directly
to the existing copy constructor after validating the requested
stored precision (shared validation helper, same narrowing and
range contract as before). Return immediately for equal width,
preserving the entire representation without rounding. For a
different width, use the already-owned source significand
and the existing round_scaled_integer path at the new precision;
keep existing canonical special-value branches and exponent
checks. Validate before copying, not after allocation. No
layout, public API, copy/move assignment, rounding algorithm
or downstream change. Do not mix in borrowed multilimb rounding
or changes to the BigUnsigned assignment strategy here.

Add representation and source-independence tests for both
constructor overloads, all four modes, equal and differing
precision across ten representative widths, bounded exact
Rational oracle including dense/sparse signed finite values,
signed zeros, infinities and NaN. At native exponent extrema
test equal-precision representation directly and widening
at min/narrowing at max checked overflow analytically.
Extend lifecycle benchmark with dense and all special-value
same-width cases, explicit modes and adjacent narrower/wider
precision controls across limb/storage boundaries. Keep
prior assignment and arithmetic controls unchanged. Same
revised source on OLD/NEW; 20,000 iterations, 15 samples,
1 warmup. Functional and local performance qualification
pending. Format disabled; no timed CI and no downstream
propagation. N2c moves/swaps and N2d wrapper copies remain
separate opportunities.

### N2b measurement update (28 December 2026)

At 79a70fd all five active workflows succeeded. At 43d6c59
macOS succeeded; the other four workflows remain pending at
the start of N2c, with no known functional failure. Local ABBA
(prescribed OLD 79a70fd, NEW 43d6c59): 396 configurations per
run, 1,584 medians, 20,000 iterations, 15 samples, 1 warmup.
Same-precision construction median 2.23x, 110/110 strict
wins; narrowing median 1.16x, widening 1.28x. MP53
same-precision finite construction 5.99 to 2.65 ns
(7.72 ns before N2, indicative cumulative 2.92x);
MP257 21.99 to 20.84 ns, MP512 18.33 to 16.85 ns.
High-precision conversion regressions at most +1.20%,
absolute max +0.77 ns. FloatMP/BigUnsigned assignment
median time change +0.06% each; FloatMP copy +0.65%,
homogeneous add +0.57%, mul +0.30%. Three reproducible
FloatMP alternating-width assignment regressions:
MP65/1024 4.14 to 9.33 ns, MP128/1024 4.20 to 8.75 ns,
MP256/1024 4.22 to 8.63 ns. Cause unestablished;
no assignment implementation was modified in N2b.
Keep these classes as controls in N2c and distinguish
persistent regressions from run-to-run effects; do not
alter the successful precision constructor to tune them
without evidence. Accept N2b measured performance.
Estimated timed work ~6s, excluding overhead.
No executable hashes established by the logs.

## N2c — Inline exchange of owned significand storage (28 December 2026)

Base 43d6c59. FloatMP move assignment uses exchange, preserving
the old destination in its source. Its inline swap calls the
out-of-line BigUnsigned member swap; this can impose a shared
library call boundary on each exchange, even when both operands
are inline. Provide an inline ADL swap for BigUnsigned and
delegate its existing out-of-line member to that same routine.
FloatMP selects the ADL routine for its significand exchange.
Retain existing member symbol, object layout, vector ownership,
size, complete inline array, retained capacities and metadata.
Do not replace FloatMP move assignment with destructive transfer
or change moved-from behavior. Move constructors are already
inline, so this increment does not change them. No arithmetic
or rounding changes; no hand-coded ISA or force-inline attribute.
Inlining is an opportunity, not a measured improvement.

Test member and ADL exchange, self exchange, FloatMP move
assignment and construction across storage classes and special
values, including native-limit exponents, ownership independence,
nothrow and moved-from reassignment. Add paired move assignments,
paired swaps and move-construction/assignment roundtrips for
same width, small/large width, zero and infinity, and the
BigUnsigned ADL swap (generic std::swap baseline). Keep old
lifecycle classes as controls, including N2b's alternating
assignment rows. New swap/move pairs restore operands each
iteration and include barriers between operations, to prevent
optimization of the roundtrip away. Time per pair or roundtrip,
not per primitive move. Relabel the NaN construction class
not_a_number (the log importer rendered the previous nan label
as empty); compare identical benchmark sources on OLD and NEW.
Local maintainer timings only; functional and performance
qualification pending. Format disabled; no downstream
propagation. N2d wrapper copies remains next.


### N2c qualification update (28 December 2026)

At 4039058 all five active functional workflows (Ubuntu, macOS,
Windows, Coverage, Sanitizers) succeeded. The maintainer's preceding
roadmap records N2c as qualified and accepted. The preceding analysis
excluded ten double-swap configurations that the compiler could
potentially eliminate; estimated timed work 7.23 s, not wall-clock
elapsed. Executable hashes were not attested in the logs. The full
per-class measurements were not supplied again at this handoff, so
do not reconstruct speedup figures or extend this acceptance to
unmeasured inputs. Retain the old controls and the barrier-protected
exchange classes in the lifecycle benchmark.

## N2d.1 — Borrow Rounded operands and transfer computed results (28 December 2026)

Base 4039058. The generic Rounded wrapper copied each operand by
value even though the underlying MP routines borrow their operands.
The raw-value constructor also copied its by-value parameter into
the member, including freshly computed arithmetic results.
Use const references for read-only wrapper operands (including
compound-assignment right operands), and provide direct copy from
a raw lvalue and move from a raw temporary. The precision-selecting
wrapper constructor still preserves the previous representation and
precision semantics, but borrows its source. The FloatDP specialization,
native arithmetic, rounding, comparison bodies and mixed ExactDouble
conversion order remain unchanged. No change to layout or the
semantics of public operations; generic hidden-friend parameter
signatures change from by value to const reference. No new arithmetic
or move-assignment algorithm. Bounds endpoint ownership remains a
separate N2d increment.

Add representation-level regression tests at ten widths, including
limb and inline/heap boundaries, signed dense/sparse values,
signed zero, infinities and NaN, all four modes. Compare wrapper
results against the same explicitly rounded raw operations, check
operand preservation, aliased compound assignments and mixed
conversion semantics. The existing independent numerical oracle
tests remain; these new tests qualify the wrapper, not the kernel.
Extend benchmark_floatmp_lifecycle with wrapper construction
from raw lvalues/temporaries, same-precision copies, comparison,
add/mul/fma on preconstructed sparse, dense and special operands
and matched raw controls in four rounding modes. Retain all
previous rows (including potentially elidable swap controls,
which are not evidence of exchange performance). Same benchmark
source on OLD/NEW; 20,000 iterations, 15 samples, 1 warmup.
Local maintainer timings only; functional and performance
qualification pending. Format disabled; no downstream propagation,
no standalone journal commit.


### N2d.1 measurement and functional status (28 December 2026)

Local ABBA (prescribed OLD 4039058, NEW d8f43ab), 1,326
unique matched configurations per execution, 5,304 medians,
ten precisions from 2 to 1024 bits, 20,000 iterations,
15 samples, 1 warmup. All 400 Rounded targets improve on
average, 399 strict wins (both NEW medians below both OLD).
Median speedup 1.189x; construction 1.176x, comparison 1.731x,
add 1.167x, mul 1.207x, fma 1.162x. MP53 median 1.152x,
MP256 1.066x, MP257 1.847x, MP512 1.714x, MP1024 1.657x.
MP257 comparison 42.869 to 2.582 ns (16.60x). The only
non-strict win is MP24 sparse upward fma (1.006x average).
After excluding ten potentially elidable raw swap controls,
916 controls show median time change -0.628%; 190 strict
wins, 78 strict losses, median increase among those losses
0.265 ns, maximum 3.166 ns (MP512 raw copy). Estimated
timed work 55.63 s, not wall-clock elapsed; executable
hashes not attested by logs. Accept measured N2d.1 benefit;
no dedicated regression-recovery campaign. The initial CI
compile errors were confined to the new tests (unsupported
BigUnsigned equality and Clang's self-assignment warning);
corrected without changing the production or timing code.
Maintainer confirmed resolution; Ubuntu, macOS and Coverage
succeeded on the corrective tip when inspected, Windows and
Sanitizers still running. No known remaining functional failure.
Do not claim all CI jobs completed until confirmed.

## N2d.2 — Transfer owned Bounds endpoints (28 December 2026)

Base 74bdee1. Bounds copied both raw endpoints even when
both were freshly computed temporaries. Add a two-rvalue
constructor that validates equal precision before transferring
either endpoint, preserves the existing copy constructor for
lvalues and mixed value categories, and copies the first
endpoint if both references alias the same object. The latter
preserves the original singleton representation instead of
moving the same significand twice. PositiveBounds forwards
owned endpoints to the same implementation. Transfer the
already owned final local endpoints of Bounds multiplication
and division instead of copying them again. Their sign
classification, precision selection, directed rounding and
special-value branches are unchanged; so are addition,
subtraction, FMA and all numerical kernels. No new layout or
algorithm. The overload consumes explicitly moved sources;
lvalue and mixed-category constructors retain copy semantics.

Exercise exact endpoint representation, signed zeros, infinities,
NaNs, empty and native-extreme intervals, mismatched precisions
before either source is consumed, distinct and aliased sources,
mixed value categories, moved-from reassignment, positive bounds,
and directed add/sub/mul/div endpoints at ten MP widths.
Existing independent interval and DP test suites remain unchanged.
Extend benchmark_floatmp_lifecycle with construction from owned
endpoints, lvalue-copy control, alias and special-value paths,
PositiveBounds construction, and complete add/sub/mul/div/fma
operations over sparse positive and all nine sign combinations,
squares and zero/infinite reciprocal/division/addition paths.
Retain existing raw and Rounded controls. Identical benchmark
source on OLD/NEW, 20,000 iterations, 15 samples, 1 warmup;
timings only on the maintainer host. Functional and performance
qualification pending. Format disabled, no downstream propagation,
no standalone journal commit.


### N2d.2 qualification and rejected performance gate (28 December 2026)

Both 74bdee1 and fcc8aef passed all five active workflows.
The four local ABBA logs contain 1,956 unique, identically
ordered configurations each (7,824 medians), 20,000
iterations, 15 samples, 1 warmup. Recomputed using the
arithmetic mean of the two medians for each revision and
strict wins/losses requiring separation of both pairs.
620 Bounds/PositiveBounds targets (excluding the lvalue
control): 328 mean improvements, 238 strict wins,
194 strict losses, median time change -0.2933%.
Per-width median changes in percent (2,24,53,64,65,128,
256,257,512,1024): -0.385, +0.346, +0.998, +1.356,
+3.220, +2.314, -0.309, -12.576, -10.969, -8.807.
Constructor class median changes at MP53/65/128/256:
+11.886/+7.730/+8.721/+8.750%; at MP257/512/1024:
-46.094/-42.716/-41.575%. MP128 rec(zero) 32.317 to
43.285 ns, MP65 rec(zero) 35.320 to 44.143 ns.
After excluding ten potentially elidable raw swap rows,
1,326 controls have median +1.244%, 106 strict wins,
497 strict losses. First run shows marked initial timing
drift; median control ratios matched by run are 1.0074
and 1.0109. This does not explain the systematic small
constructor regressions. Estimated measured work 169.64 s,
not wall-clock elapsed; hashes not attested in logs.
N2d.2 functionally qualified but performance not accepted.
Keep N2d open; preserve large-width gains while recovering
small-width paths.

## N2d.3 — Construct computed endpoints in their final storage (28 December 2026)

Base fcc8aef. The preceding change transferred endpoints
which were already independent computed results, and invoked
the public alias-safe constructor even for such internal
results. Avoid both copies and moves in unary nul/pos/neg/hlf,
add/sub, sqr and reciprocal via one private constructor
taking two endpoint producers. Member initialization from
the producers' same-type prvalues uses C++17 guaranteed
copy elision; the precision precondition remains after
initialization. No precision threshold or representation
dispatch. Evaluation now proceeds lower then upper; all
these endpoint operations use explicit rounding or exact
unary operations. Use the existing direct integral constructor
for the exact empty reciprocal of zero. Multiplication and
division retain their original initial raw endpoint storage,
branching and assignments, but that storage is directly the
result's members, with a final precision check. Return the
named result (NRVO where available). FMA inherits the changes
without changing its two-stage arithmetic. The public rvalue
constructor retains precision validation before consumption
and alias-safe copy-before-move; its helper returns only the
alias decision, placing the conditional raw construction
directly in the member initializer. This is a code-generation
hypothesis, not a proven speedup. Other operations and raw
storage/move implementations are unchanged.

Extend representation tests for square, reciprocal including
zero and crossing, exact unary operations, FMA, and mixed-width
multiply/divide. Keep the existing 1,956-row lifecycle workload
unchanged so that comparison remains possible against BOTH
the pre-N2d.2 baseline 74bdee1 (with the fcc8aef benchmark
source) and fcc8aef. Rerun local measurements under stable
conditions; verify public temporary constructors separately
from internal computed results. Do not accept solely on an
aggregate or assume the public path's low-width regressions
are resolved. Functional and performance qualification
pending; no Format or downstream changes.


### N2d.3 functional and performance qualification (28 December 2026)

All five active workflows passed on 26c9579. The preceding
analysis of six local ABCCBA logs (OLD 74bdee1, MID fcc8aef,
NEW 26c9579, 1,956 matched configurations per run) reported
589/620 target improvements versus OLD, 570 strict wins,
median time changes -8.30% versus OLD and -5.48% versus MID.
Arithmetic alone improves in 567/570 cases, with three
mean regressions: MP64 crossing/crossing multiply +1.57%,
MP1024 opposite-sign multiply +2.04%, MP256 reciprocal of
zero +4.71% (the last strictly separated). Accept the
internal arithmetic improvement; retain N2d.3. Public
constructor remains unqualified: dense/sparse temporaries
at MP53 +9.51/+9.89%, MP128 +14.54/+16.75%, MP256
+11.32/+8.81%; at MP257 -49.58/-49.03%, MP512
-46.27/-45.83%, MP1024 -41.74/-43.03%. Controls (excluding
ten potentially elidable raw swap rows) median change
-2.14% vs OLD, -2.75% vs MID. Initial timing drift remains
visible even in unchanged paths. Estimated measured work
269.69 s; separate executable identity log not supplied.
The public construction gate remains open; do not infer
causation from the controls or qualify unmeasured inputs.

## N2d.4 — Select endpoint transfer by active limb storage (28 December 2026)

Base 26c9579. Preserve the qualified direct arithmetic
paths, raw copy/move/swap implementation and public
lvalue/mixed-category construction. Expose a read-only
BigUnsigned::has_heap_limbs() query tied to the active
limb representation and its existing inline_capacity.
For the public two-rvalue Bounds constructor, copy inline
MP endpoints and transfer heap-owning MP endpoints. The
decision is per endpoint, not per nominal precision:
special values at high precision still use inline storage,
and retained unused heap capacity does not count as live
heap limbs. Check equal precision before consuming either
source. Only an actually heap-owning lower endpoint
requires the address comparison; on alias, copy the lower
before transferring the upper. Inline sources remain
unchanged (valid moved-from state); dynamic sources retain
existing move semantics. Other raw types retain the
previous policy. PositiveBounds inherits the same policy.
No change to the interval arithmetic or BigUnsigned
copy/move implementation. Branch costs and compiler code
generation must be measured, not assumed negligible.

Extend ownership tests with mixed active representations,
pointer identity of transferred heap storage, independence
of aliased copies, preservation of inline sources and
reuse after previously heap-owning storage becomes zero.
Add four constructor benchmark classes at each width:
zero/finite, finite/zero, both signed zeros, aliased zero.
Retain existing workload and controls. Compare all
revisions with identical updated benchmark source,
especially against pre-N2d.2 74bdee1 and immediate base
26c9579. Local maintainer timings only. Functional and
performance qualification pending; no downstream or
Format changes, no standalone documentation commit.


### N2d.4 acceptance and reduced remaining campaign (28 December 2026)

All five active workflows passed on f21eca2. The full six-run
ABCCBA campaign (1,996 matched rows per run) showed 636/660
target improvements vs the pre-N2d.2 baseline, with median
time change -6.06%; constructor median -12.44% versus N2d.3.
The targeted repeat (53,65,128,256 bits, 800 rows per run,
20,000 iterations, 15 samples, 3 warmups) showed 254/264
target improvements, median -5.08% versus OLD and -1.30%
versus MID, constructor -14.90% versus MID. The previously
large alternate_large copy-assignment regressions at MP128
and MP256 did not reproduce. At MP65 both FloatMP and
BigUnsigned were slow in one NEW run, normal in the other;
cause not established. Residual MP256 rec(zero) +11.41%
and MP65 nonfinite construction +0.60%; MP256 toward-zero
narrowing control remains slower since N2d.3. Accept N2
with these residuals recorded, not a universal nonregression
claim. No further N2d.5. Executable identities not attested
in the uploaded logs.

The maintainer approved a reduced N3--N7 plan after reviewing
the actual FloatMP and BigUnsigned implementations and
October/December journals. Do not redo M144/M147/M149/M150,
the existing scalar ratio/short rounder, BigUnsigned B-series
native and portable kernels, or the centered transcendental
optimizations. Prioritize removal of complete owning
intermediates or repeated exact computations, not instruction
level tuning. Revised sequence:
- N3a short add/sub and exponent gaps; N3b short FMA residual
  owning intermediates, reuse the existing rounder.
- N4a paired directed rounding of a shared exact operation;
  N4b genuinely fused interval endpoints, distinguish enclosure
  tightness from time and maintain special-value semantics.
- N5a short multilimb division preparation and quotient/remainder
  ownership (reuse existing BigUnsigned division); N5b direct
  multilimb rounding if profitable. G6 truncated exact-residual
  division was rejected at 128--1024 bits; do not repeat it.
- N6 deferred unless evidence warrants storage redesign; M119,
  inline storage and N2 already address ownership extensively.
- N7a general-argument certified transcendental kernels, only
  if material opportunities remain outside the established
  centered and extreme-input paths; N7b final Numeric-only
  correctness/performance qualification and Format restoration.
No exhaustive phase per operation, no arbitrary speedup
threshold, no downstream or CI measurements. Preserve the
independent frozen numerical oracles and measure each candidate
against its immediate base, across changed and fallback classes.

## N3a.1 -- Bounded short addition/subtraction window (28 December 2026)

Base f21eca2. The existing p<=64 shifted combine constructs
an owning magnitude; larger gaps can construct multiple
BigUnsigned and Integer values. For two normalized single-limb
inputs and p<=64, form the exact aligned sum/difference directly
in at most three stack limbs. Let h and l denote the input
precision in bits and pad=max(p-h,0)+3. For exponent gap
g>=l+pad the smaller magnitude in high-operand units is strictly
less than 2^-pad. Substitute that unit with the same sign:
both values are on the same side of every rounding boundary,
including the half-spacing binade below a power of two.
This follows from the integer high significand and the target
p-bit grid; the added three bits place the perturbation strictly
below the closest noncoincident boundary. For g<l+pad, align
exactly; g<=128, since l<=64, h>=2 and p<=64. The maximum
aligned high magnitude fits 192 bits, and a one-limb low operand
cannot overflow that bound. Carry/borrow and exact cancellation
are handled directly; the existing round_short remains the
single rounding authority. In the sticky case normalize at
scale zero, check the unrounded exponent using the net offset,
and preserve the existing checked exponent/carry-to-infinity
contract without forming an out-of-range artificial scale.
All other operands and destinations use the prior paths.
Special-value dispatch is unchanged.

Independent integer-model experiment (execution verified
during N4b.1; not a compiled
Numeric test): 120,000 deterministic randomized pairs,
input/destination widths 2--64, dense/random/power-of-two
significands, both signs, cutoff neighbors and gaps up to
1499; 480,000 four-mode comparisons of exact dyadic sum
and signed-sticky window sum, zero mismatches. The model
checks integer alignment, not the C++ limb implementation.
Add an exact Rational reference test at representative widths,
mixed precision including a multilimb fallback, both signs,
cancellation, cutoff boundaries and in-place destination widths,
plus native exponent extremes without Rational export.
Extend existing lifecycle benchmark with 64 named add/sub
gap classes per precision, all four modes, matched source
on OLD and NEW; retain all existing control rows.
Functional CI and local performance qualification pending.
No Format, dependency, or downstream changes.


### N3a.1 performance decision (28 December 2026)

The four local ABBA logs (2/24/53/64/65/128 bits, 20,000
iterations, 15 samples, 3 warmups) showed all 256 direct
short add/sub window classes improving (255 strict wins),
median speedup 2.02x, max 6.57x; MP53 median 1.803x,
MP64 1.923x. 478/480 directly or indirectly affected
classes improved, median speedup 1.67x. MP53 gap-1024
addition improved from about 65.34 to 14.54 ns. Keep N3a.1.
Residual multilimb window medians +2.91% at MP65 and
+4.83% at MP128; 1,094 controls (excluding elidable swaps)
median +1.53%. Bounds rec(crossing) slowed despite not
calling add_sub. The cause of control changes is unresolved;
do not infer universal nonregression or attribute all changes
to the new dispatch. Estimated timed work 58.09 s, 69.71 s
including estimated warmups; no identity log supplied.
At the next development start, Ubuntu, macOS, Windows and
Sanitizers succeeded; Coverage was still in progress.
Acceptance of performance is distinct from full CI status.

## N3b.1 -- Shared bounded short FMA alignment (28 December 2026)

Base 0959325. The October FMA specialization still built an
owning combined magnitude for gaps <64, with two shifted
owners on equal-width opposite-sign comparisons, and used
an owning exact product FloatMP and general add for other
gaps. Generalize N3a.1's signed exact/sticky alignment
into one short_aligned_sum<H,L> kernel: the two operand
buffer lengths are compile-time 1+1, 2+1 or 1+2 limbs.
The exact FMA product is obtained from the existing
BigUnsigned::mul_into once; its actual bit length governs
the same sticky proof as N3a.1. No duplicated rounder,
no new multiplication kernel, no ISA selection. Both scale
orders, both signs, exact cancellation and all four rounding
modes use that common alignment. The result uses at most
H+L+1=4 stack limbs; the largest possible shift is
64*(L+1), with zero partial offset at that endpoint.
The exact normalized exponent is checked separately from
the rounding carry in the sticky path. Preserve the existing
checked product-scale sum and special-value dispatch; zero
addends and wider input/destination combinations retain the
existing general path. This isolates the short computation
from the general add/sub source path but does not guarantee
compiler inlining decisions or recovery of multilimb controls.

An independent integer model (execution verified during
N4b.1) compared signed-sticky
alignment against full exact dyadic sums for 60,000 randomized
short product/addend cases (240,000 rounding-mode comparisons,
zero mismatches); includes power-of-two and dense operands,
both scale orders, mixed widths and cutoff neighbors. This
does not exercise the C++ limb carry/borrow implementation
and is not compiled C++ qualification. Add exact Rational-reference C++ tests for
both scale orders, mixed precisions, one/two-limb product
boundaries, cancellation and exponent extremes. Extend
lifecycle benchmark by 76 FMA classes per precision, with
identical source on OLD/NEW; keep all prior controls including
N3a.1. Measure the reduced 2/24/53/64/65/128 set first,
not the full precision battery for each incremental change.
Acceptance requires preservation of the already measured
N3a.1 gains as well as a material FMA improvement. No
Format, dependency or downstream changes. CI and local
timings pending.


### N3b.1 performance decision (28 December 2026)

Recomputed the four local ABBA logs (2/24/53/64/65/128,
2,036 matched rows each, 20,000 iterations, 15 samples,
3 warmups). Short FMA windows: 285/304 mean wins, 280
strict wins, 13 strict losses, median time -35.143%
(1.5419x speedup). Median speedup at MP53/64:
2.1444x/2.1477x. All 96 ordinary short FloatMP/Rounded FMA
rows improve strictly, combined median time -17.466%.
Short add/sub windows: median -3.339%, 199/256 mean
wins, 129 strict wins, 21 strict losses. Worst: MP64
add gap 1 toward zero +57.957%, MP64 sub gap 63
downward +16.681%. Of the 13 strict FMA losses, 11 are
equal-scale and two MP53 same-sign gap 1 (nearest/up)
are about +2.10/+2.25%. This corrects the earlier claim
that all 13 were equal-scale. MP53 same-sign equal-scale
toward zero 21.468 to 28.083 ns (+30.817%). Multilimb
FMA window medians +2.998% at MP65, +4.062% at MP128;
causation not established. Retain the shared kernel but
recover the localized regressions before N4. Measured
work estimate 83.414 s, 100.096 s with estimated warmups;
no separate executable identity log supplied.
N3a.1 all five workflows passed. N3b.1 CI at development
start: Ubuntu in_progress, macOS success, Coverage success, Windows success, Sanitizers success.

## N3b.2 -- Equal-scale and scalar-borrow specialization (28 December 2026)

Base 702002e. Preserve the single short_aligned_sum kernel,
adding an EqualScale compile-time parameter. When the exact
product and the addend have identical stored exponents,
FMA no longer determines the product width or selects the
one/two-limb product path before alignment. The same
kernel accepts a zero-padded two-limb product, directly
copies its words into max(H,L)+1 local words, and omits the
shift/sticky calculation. For other exponents preserve the
N3b.1 cutoff and rounder. For L=1 restore the scalar
comparison/borrow from N3a.1 (a reversed difference is
possible only if all upper limbs are zero); for H=1
write the aligned limbs directly. Use the same signed
arithmetic and round_short; preserve exact cancellation,
sign of zero, exponent checks, overflow and fallback
semantics. No new arithmetic backend or ISA specialization.
The general multilimb source path is unchanged, so any
remaining wide control effect requires measurement; do
not claim it has been resolved through code layout.

Add explicit equal-scale Rational-reference checks for
a padded one-word product, reversal and cancellation,
and carry/borrow of a full two-word product, all four
rounding modes. Retain the exact previous lifecycle
benchmark source. Compare against 702002e with the same
reduced width set; assess equal-scale FMA, MP64 short
add/sub regressions, nonzero gaps and wider controls.
Do not start a prolonged instruction-tuning campaign.
CI and local performance qualification pending. No
Format, dependency or downstream changes.


### N3b.2 acceptance (28 December 2026)

The four local ABBA logs (2,036 matched rows each) showed
all 32 equal-scale short FMA classes improving, median
-16.62% (31 strict wins); short add/sub -6.04%, 235/256
mean wins; short FMA overall -2.20%, 224/304 mean wins.
Controls median +0.34%. Matched cumulative comparison
across separate campaigns (subject to environmental
variation): short add/sub 2.16x, 255/256 wins versus N2;
short FMA 1.62x, 299/304 wins versus N3a.1, no strict
loss. Residual MP64 add gap 1 toward zero remains slower
than N2 (15.708 to 17.764 ns); wide FMA window medians
+2.43/+2.54% at MP65/128 versus the N3b baseline, and
rec(crossing) control anomaly recurred. Record and revisit
with N5/final qualification rather than further short
instruction tuning. No N3b.3. Estimated measured work
78.04 s, 93.64 s including estimated warmups; executable
identity not supplied. N3b.1 all five workflows passed;
N3b.2 at development start: macOS success, Windows success, Ubuntu success, Coverage success, Sanitizers success.
Performance acceptance is distinct from full CI status.

## N4a.1 -- Coupled exact-product rounding (28 December 2026)

Base 752fc6a. Scalar point Bounds mul/sqr used two exact
products and Ball multiplication used three (nearest,
upward, downward). Introduce the common multiply_into
producer, with compile-time single/coupled selection.
The existing short borrowed product and wide owned
product both feed the same rounding machinery. For
coupled outputs, inspect guard/sticky/parity before the
borrowed magnitude is invalidated, truncate once with
round_short/round_scaled_integer, copy only the normalized
result, and increment at most one directed endpoint.
Nearest selects one of those endpoints; ties are even.
Share short rounding carry and normalized increment with
the scalar paths; toward-zero wide rounding avoids a
discarded-bit scan and a redundant carry-width check.
No distinct multiplication algorithm for each wrapper
or precision, no extra exact product for the nearest
case. Preserve scalar result precision and signed
special values, checked exponent arithmetic and rounding
carry to signed infinity. The internal output-reference
function takes distinct outputs constructed at the
minimum input precision, not aliases of either input.

Adopt coupled product for FloatMP point Bounds mul/sqr
and the central products of both Ball multiplication
overloads. Do not compare arbitrary interval endpoints
to find singleton coincidences: different endpoint
products do not share an exact computation, and that
dispatch has its own cost. Preserve Ball's existing
error formula and all FloatDP arithmetic calls. Other
operations (add/sub/div/rec) are not yet coupled; N4a
remains open. Add independent exact Rational and scalar
compatibility tests, including mixed widths, signs,
specials, short/multilimb, and rounding carry at the
maximal exponent. Add six representative point
Bounds/Ball benchmark rows per width; preserve existing
lifecycle and nonpoint interval controls. Measure local
OLD/NEW with identical benchmark source across short,
inline multilimb and heap representations. CI and
performance qualification pending. No downstream,
dependency, Format or CI measurement changes.


### N4a.1 acceptance (28 December 2026)

Four local ABBA logs (3,456 matched rows each, 10,000
iterations, 15 samples, 3 warmups) showed 60/60 strict
target wins, median time -33.44% (1.50x), maximum
speedup 1.93x. Median speedup: point Bounds mul 1.5826x,
sqr 1.5807x, Ball mul 1.3244x. All ten precisions
improved. Controls (3,386 valid rows) median -0.09%;
75 strict losses exceeding 10%. Scalar FloatMP mul
median -1.79%, Rounded mul +0.65%, nonpoint Bounds mul
-0.35%. Residual MP64 add gap 1 upward/downward
+60.31/+52.48%, FMA gap -64 nearest opposite +42.08%,
MP24 Rounded mul special downward +21.44%. The
alternate_large copy-assignment anomaly recurred in
MP65/128/256 FloatMP and BigUnsigned despite unchanged
assignment source; cause unresolved. rec(crossing)
largely recovered. Retain the coupled design; avoid
unnecessary scalar special-value initialization.
Estimated measured work 157.49 s, 188.99 s including
estimated warmups; no executable identity supplied.
All five active workflows passed on the qualified tip.

## N4a.2 -- Coupled exact quotient and remainder (28 December 2026)

Base 9120fee. One common normalized ratio producer
from_unsigned_ratio_impl<Multiple> serves scalar and
coupled division, with the existing power-of-two,
single-limb quotient/remainder and general divrem
branches. For a binary denominator use the common
exact magnitude rounding path (also used by product).
For other denominators compute quotient and remainder
once, derive inexactness and, only if requested,
nearest-even evidence from the exact remainder and
divisor, and form the adjacent directed endpoints
using complete_roundings. The same completion
primitive is shared with product, not duplicated in
Bounds/Ball or for short/multilimb. Keep scalar
rounding decisions and native division kernels.
The special-value dispatch is common to both modes.
Use coupled division for raw point Bounds div/rec
and the explicit point Ball division operation; do
not change Ball division of uncertain operands
(x * rec(y)) or nonpoint interval division. The point
Ball benchmark exercises the actual Operations
overload, not general Ball division. Eliminate
redundant clears on freshly constructed scalar
multiplication results; preserve them for reused
coupled outputs.

Add tests for signed specials, mixed precision,
binary denominator, general quotient/remainder,
exact rational enclosure and nearest distances,
and maximal-exponent carry. Preserve prior
benchmark controls and add eight point quotient
classes per precision. CI and local qualification
pending. No dependency, Format or downstream changes.

The suspended storage redesign is not part of the
active sequence of work. Retain it only as a
contingency if future local measurements establish
a storage bottleneck; omit it from progress reports.


### N4a.2 performance acceptance (28 December 2026)

Four local ABBA logs (2,124 matched rows each, 53/64/65/
128/256/512 bits, 10,000 iterations, 15 samples, 3
warmups): 48/48 strict target wins, median time -40.67%
(1.69x), maximum speedup 2.13x. Excluding binary-scaling
classes, median speedup 1.83x. Target median reductions
by width: 26.58%, 26.20%, 45.63%, 47.32%, 45.17%,
45.42%. Prior coupled products median -0.42%; short
add/sub/FMA +0.04%; 2,070 controls median 0.00%, 16
strict losses exceeding 10%. Bounds rec(crossing)
anomaly recurred; alternate_large copy-assignment
anomaly disappeared. No standalone scalar division
benchmark in this campaign. Estimated measured work
87.18 s (104.61 s with estimated warmups); executable
identity not supplied. Retain the coupled ratio design.
Performance acceptance is distinct from full CI status.
Windows Debug required explicit constexpr alternatives;
at N4a.3 start, Sanitizers in_progress, macOS success, Ubuntu success, Windows success, Coverage success.
The maintainer authorizes development while qualification
is pending; address any known functional failure first.

## N4a.3 -- Coupled signed sum rounding (28 December 2026)

Use one add_sub_impl<Multiple> and the existing short
aligned sum kernel (additional compile-time Multiple
parameter); share exact/sticky alignment with scalar
add/sub and retain the existing FMA scalar instantiations.
For coupled outputs use round_magnitude_multiple and
complete_roundings, as in product and binary ratio.
Signed cancellation yields negative zero only for the
downward endpoint; equal-sign zeros preserve their sign.
One zero operand uses the exact magnitude of the other,
including destination narrowing. Restore the native
exponent separately for each rounded endpoint in the
signed-sticky paths, preserving carry to infinity and
the existing checked unrounded exponent contract.
Do not add singleton detection or change general
interval endpoint arithmetic. Adopt the coupled sum in
raw point Bounds add/sub and both Ball sum/difference
overloads, preserving the existing error propagation
and FloatDP arithmetic. Add exact Rational and scalar
compatibility tests for mixed widths, signed specials,
cancellation, large gaps, rounding and exponent edges.
Extend the same local lifecycle benchmark by 16 point
sum classes per precision, with prior controls retained.
No downstream, dependencies, Format or CI measurement
changes. Functional and performance qualification
pending.


### N4a.3 performance acceptance (28 December 2026)

Recomputed from all four local ABBA logs: 2,220 matched
unique rows per run, 8,880 medians, identical keys and
parameters. Target 96 rows median -32.8308% (1.49x),
92 mean wins, 87 strict wins, 4 strict losses (all MP53,
maximum +7.85%, point sub gap 1024). All 64 multilimb
targets strictly improved; median reductions MP65/128/
256/512 34.06/36.92/42.29/34.72%. Controls excluding the
six elidable finite swaps: 2,118 rows, median +0.26%,
48 strict losses above 10%. Short FMA windows median
-0.13% but 12 strict losses above 10%; MP53 opposite
gap -128 upward 21.3167 to 29.79375 ns (+39.77%), MP64
opposite gap -128 upward +34.59%. Restore the direct
scalar sticky scale-return form in N4b and remeasure;
do not infer causation solely from the observed slowdown.
Measured-work estimate 95.69 s, with warmups 114.83 s.
No executable identity supplied. All five workflows
passed on N4a.3 before this development.

## N4b -- Single-round finite interval FMA (28 December 2026)

Base 604a585. For finite ordered FloatMP intervals,
the lower extremum is min(a*b)+c.lower and the upper
extremum max(a*b)+c.upper. Select corners using the same
product sign dispatch as mul; generalize it into a
compile-time endpoint-operation helper. The crossing/
crossing case evaluates both candidate pairs in each
direction before min/max. Each selected endpoint uses
the existing directed scalar FMA, rounding only once
at the minimum of all three input precisions. No
intermediate product interval, no duplicate product
sign-dispatch table, no duplicated numerical kernels.
Preserve existing behavior for nonfinite/reversed
intervals via the established two-stage path; FloatDP
is unchanged mathematically. No change to scalar FMA's
checked exponent contract. Test exact Rational corner
extrema, containment in the old enclosure for ordinary
finite values, all sign classes including zero-touch,
mixed precision, strict improvement under cancellation,
and representative fallback cases.

Restore the N3 scalar sticky scale-return form while
retaining coupled restoration for Multiple=true. This
is a targeted response to N4a.3's FMA control losses,
not evidence that the regression is resolved. Preserve
all previous benchmark cases and add three FMA classes
per width (point cancellation, crossing cancellation,
zero-touch). Evaluate speed and enclosure quality
separately. The fused wide scalar path may be costlier
than two rounded operations; measure before acceptance.

Retrospective integer-model verification (execution verified
in N4b.1, not established for N4b) with Python
Random(20261228): 120,000 sums and 60,000
product/addend combinations, widths 2--64, both signs
and scale orders, gap/cutoff neighbors, four rounding
modes; 720,000 exact-versus-sticky comparisons, zero
mismatches. This confirms the mathematical surrogate,
not the compiled limb implementation. Corrected the
earlier entries to reflect actual execution provenance.

CI and local performance qualification pending. No
downstream, dependency, Format or CI measurement changes.


### N4b local performance and N4b.1 scope (28 December 2026)

Recomputed from the four supplied ABBA logs, with
2,238 ordered unique matched rows per run (8,952 total
medians), 53/64/65/128/256/512 bits, 10,000 iterations,
15 samples, 3 warmups. Bounds FMA 78 targets: median
-12.5425%, 73 mean wins, 72 strict wins, 3 strict losses.
MP128 point_cancellation +41.696%, positive_sparse
+38.806%, crossing_crossing +28.433%; all other widths
had zero strict target losses. The 2,154 controls
(excluding elidable finite swaps) median +0.710%,
60 strict losses above 10%. Measured work estimate
97.273 s (116.727 s including estimated warmups).
No executable hashes or enclosure-width measurements
in these logs. Retain the single-round interval
semantics, independently of timing. All five functional
workflows passed at the start of N4b.1.

## N4b.1 -- Bounded two-limb FMA and direct sticky rounding

Extend the existing compile-time aligned-sum kernel,
rather than adding a second alignment implementation.
For two-limb finite nonzero operands and a two-limb
destination (65--128 bits), compute the exact product
in four local limbs and combine with the two-limb
addend in at most seven local limbs. Equal scale uses
the same compact instantiation; ordinary and far gaps
share the short kernel's signed-sticky and carry/borrow
rules. Other widths, zero addends and special values
retain the previous path. Materialize only the final
aligned magnitude for the existing wide rounder; do
not claim elimination of every allocation (the final
aligned magnitude may exceed inline storage). General
borrowed multilimb rounding remains N5b.

Factor the scalar short and wide rounders to accept an
already checked unrounded exponent and shift. The
bounded signed-sticky scalar path already computes both;
round there directly, rather than recalculating width
at zero scale and restoring exponent afterwards. The
same carry-to-infinity and rounding rules are used.
This targets the short regressions without asserting
that their cause has been isolated. Preserve coupled
sum behavior and nonpoint interval dispatch.

Extend the existing exact Rational FMA oracle with
65/127/128-bit and mixed widths, 129-bit fallback,
cutoff neighbors, both scale orders, all four modes,
cancellation and native exponent edges. No benchmark
source changes: reuse the full N4b ABBA matrix.

Independent mathematical model actually executed in
this iteration (Python Random(20261228)): 120,000 sum,
60,000 short FMA and 30,000 two-limb FMA cases, four
rounding modes, 840,000 comparisons of exact signed
dyadic sums with bounded-window surrogates, zero
mismatches. Maximum observed wide surrogate magnitude
was six limbs; all sampled cases fit seven limbs.
This is not a compiled C++ test or a proof of the limb
implementation. Earlier journal claims now reflect
the verified execution date.

CI and local performance qualification pending. No
dependency, Format or downstream changes.


### N4b.1 performance decision and N4 closure (28 December 2026)

The reported local ABBA analysis of 2,238 matched rows
per run gave a median 2.24x for two-limb FMA gap cases,
with all 226 targeted FMA configurations at MP65/128
improved. MP128 Bounds FMA median time -46.64%; the
three prior MP128 regression classes recovered relative
to the pre-fusion baseline. Short gap add/sub medians
-20.40/-21.27%; short gap FMA -6.92%. Residual cumulative
MP64 gap-one directed add regressions and recurring
copy_assign alternate_large anomaly remain controls.
Do not infer universal nonregression. Accept measured
N4 performance, preserve single-round interval semantics.
At N5a start: Ubuntu success, Coverage success, macOS success, Windows success, Sanitizers success.
Full CI qualification remains distinct from performance
acceptance.

## N5a.1 -- Bounded exact normalized ratio storage

Reuse the existing BigUnsigned::divrem_into kernel for
ratios with nonzero operands of at most two limbs and
destination precision <=128, after the established
binary-scaling and scalar one-limb paths. The normalized
quotient has p bits. For nonnegative shift the scaled
dividend width is at most p+width(d) <=256; for negative
shift the scaled divisor width is at most width(n).
Consequently four limbs suffice for the single scaled
operand and quotient storage, two for the remainder,
and seven for the shared divider scratch. All live
views are disjoint, canonical input views and exact
public output capacities; no owning scaled operand,
quotient or remainder is constructed before assigning
the final significand. This is a bounded storage
adapter, not a new long-division algorithm or a
different approximation.

Use the existing equal-width virtual-shift comparison
on borrowed views for ratio normalization and the
nearest-even test of twice the remainder against the
divisor, eliminating shifted owners. Decimal formatting
shares the same exact half-even test. Preserve the
established one-limb path and the generic division
kernel; the latter borrows the unshifted operand.
Share rounding completion between the bounded and
owning paths, including coupled endpoints, normalized
carry and checked exponent handling. No approximate
quotient or precision-dependent error policy.

Extend exact Rational-distance tests to verify adjacent
directed endpoints, toward-zero, both signs, exact
and near-equal ratios, mixed widths, the 64/65 and
128/129 boundaries, and the general wider fallback.
Existing special-value and extreme-exponent tests
remain. Extend lifecycle benchmark by 36 scalar
division/reciprocal rows per precision: sparse, dense,
near-equal, exact, binary scaling, mixed narrow/wide,
reciprocal sparse/dense, four rounding modes. Keep
all previous rows, including N4 targets and controls.
The expected performance effect is unmeasured; compare
identical benchmark sources on OLD/NEW locally, with
special attention to MP65/128 and regressions at MP53/64
and 129+ bits. No downstream, Format, dependency or
timed CI changes. Functional and performance qualification
pending.


### N5a.1 performance decision (29 December 2026)

The maintainer's handoff reports 1.22x for local-buffer
division, with four-run measured work estimated at 120.57 s
(144.69 s including estimated warmups). Executable hashes
were not attested in the logs. The underlying per-class
logs are not available in this handoff; do not infer
uniform speedups or additional quantitative claims.
Accept N5a.1, but keep N5a open. At the N5a.2 start, all
five functional workflows succeeded on 0544e4d (Ubuntu,
macOS, Windows, Sanitizers, Coverage). Format remains
deferred as instructed.

## N5a.2 -- Remove redundant work in the shared division kernel (29 December 2026)

Base 0544e4d. Retain the single BigUnsigned normalized
long-division algorithm and the public output/scratch
contract. If the high divisor bit is set (normalization
shift zero), borrow the original read-only divisor,
copy the dividend once with a zero high word, and copy
the remainder directly. For nonzero shifts retain the
existing carry recurrence, with the shift-zero cases
outside the loops. This removes divisor normalization
and remainder bit manipulation when they are unnecessary.

Skip the first quotient digit if the normalized dividend's
extra high word is zero and its next word is strictly
below the highest normalized divisor word. The exact
top-two-word estimate is zero; quotient storage is already
cleared and subtracting zero cannot change the window.
The condition is evaluated once per general division,
not at every quotient digit. All later quotient estimates,
fused subtractions, correction and sparse/ISA selection
are unchanged. The one-limb, power-of-two, whole-limb
factor, and equal-size fast paths are unchanged. Applies
to quotient-only, remainder-only and combined output.
No second algorithm, no FloatMP rounding changes.

Retain the B145 independent normalization TSV and add
256 constructed Euclidean identities across all 64
normalization shifts, sparse/dense low divisor words
and quotients B-1/B, B=2^64, using remainders b-1/1
so the dividend straddles b*B and always occupies three
limbs. Check public preallocated
outputs (including dirty extra words), quot and rem,
and the unmodified divisor. Add four direct shared-kernel
benchmark classes per width to the existing lifecycle
matrix, with denominator width, sparsity and leading
quotient digit varied; measure widths 53/64/65/127/128/
129/256/512 (single-limb, shifted, already normalized
and wider controls) on matched OLD/NEW sources.
Preserve existing FloatMP division/reciprocal and other
control rows. Numerical speedup is a hypothesis; accept
only on the maintainer's local paired measurements and
functional CI. No local full build available in this
runtime (GitHub DNS resolution failed). No timed CI,
Format, dependency or downstream changes. N5a remains
open; N5b has not started.


### N5a.2 local performance decision (29 December 2026)

Recomputed the four supplied ABBA CSVs: 3,304 unique
matched rows per run, 13,216 medians, 53/64/65/127/128/
129/256/512 bits, 10,000 iterations, 15 samples, zero
warmups. The 32 direct divrem_into rows show median
time +3.6555%, 6 strict wins and 18 strict losses.
At MP65/127/128 the median changes are +7.37/+9.27/
+19.62%; MP512 -8.60%. Scalar div/rec (288 rows)
median +1.9328%, 39 strict wins and 134 strict losses.
Estimated measured work 129.9608 s; executable hashes
not supplied. Reject the combined change as a short
division optimization; the observed 512-bit benefit
does not identify the responsible mechanism.
All five functional workflows succeeded on cd46521.

Coverage defect: the old top_zero pool guarantees
a zero *exact* leading quotient digit, but not a zero
normalized estimate. It is an estimate-correction
control, not a test of the skipped iteration. Retain
these inputs under corrected labels. Do not interpret
the above timings as a direct qualification of the
skip branch.

## N5a.3 -- Isolate leading-zero estimate elimination

Base cd46521. Restore the exact pre-N5a.2 normalization
and remainder-copy implementation from 0544e4d, keeping
only the single initial zero-estimate test and skip.
This is an experimental production candidate pending
local evidence, not acceptance of the skip or a claim
that normalization borrowing caused the slowdown.
All public contracts and the single shared digit loop
remain unchanged. No FloatMP algorithm or rounding
changes.

Add 128 Euclidean cases (64 shifts, two divisor low
words) with q=3*B/4 and r=1, B=2^64. The second most
significant bit of b is set when its highest limb has
one significant bit, ensuring a has three limbs even
at shift 63. Assert the actual normalized leading
estimate condition, then check all three output modes,
dirty extra output words and the divisor. Preserve the
256 prior exact quotient-boundary cases. Add two direct
benchmark pools for the real zero-estimate condition,
retain and relabel the old pools, and verify normalized
classification before timing. A separate integer-model
check actually executed in this iteration confirms the
128 new test constructions and 448 new benchmark
operands at 14 widths (2/3/4/5/24/53/64/65/127/128/129/
256/512/1024). This is not compiled C++ validation.

Measure a local four-way factorial comparison using
the same corrected benchmark source: A=0544e4d (neither),
B=cd46521 (both), C=N5a.3 (skip only), D=local cd46521
with just the skip removed (normalization only).
Use separate Release worktrees and executable/source
identity, balanced A B C D D C B A process order,
same precision/iterations/sample/warmup settings.
D is a local diagnostic, not another production
algorithm or a published branch. Compare each class,
including unrelated controls, and both conditional
effects and interaction before deciding what to keep.
No timed CI, Format, dependency or downstream changes.
Functional CI and local timings pending.


### N5a.3 factorial decision and N5a closure (29 December 2026)

Recomputed all eight supplied CSVs, 3,320 unique identically
ordered rows per run (26,560 medians), 53/64/65/127/128/
129/256/512 bits, 10,000 iterations, 15 samples, zero warmups.
The prescribed variants are A=0544e4d (neither change),
B=cd46521 (both), C=5ab46f1 (skip only), D=local B with
skip removed (normalization only). No executable/source
identity log supplied; variant identities are as prescribed,
not independently attested. Estimated measured work 259.777 s,
not process wall time. Compare means of the two per-run
medians for each variant, and call a win/loss strict only
when the two pairs of run medians are disjoint.

Against A, the 48 direct divrem_into classes have median
time changes B +1.132%, C +2.011%, D +1.552%; strict
wins/losses 17/15, 8/20, 9/17 respectively. The 288 scalar
div/rec rows improve slightly in median (-1.695/-1.566/
-1.336%), but there are 34/43/31 strict losses. Across all
504 division/reciprocal rows, median changes -1.417/
-1.343/-1.111%, with 11/13/9 strict losses above 10%.
For the 12 true multilimb zero-estimate cases, B/C/D
medians -12.128/-6.272/+0.345%; the incremental skip
effect B versus D is -10.777% with 12/12 strict wins.
For the 24 other multilimb kernel classes B/C/D medians
+2.438/+7.665/+1.780%. Thus skipping genuinely saves
work in the target class, but no tested configuration
has satisfactory general behavior. At MP128 all six
direct kernel classes strictly regress with B and D,
median +14.364/+14.503%; C median +6.151%.
At MP512 B and D strictly improve all six, medians
-9.203/-10.505%; C median +0.655%. B has seven strict
Bounds crossing reciprocal losses above 10% (15.89 to
31.50%); C has eight binary scaling losses at MP129/256
(48.22 to 53.79%). These latter paths are controls for
the changed loop; do not infer direct causation or
universal regression from timing alone.

The maintainer explicitly limits N5a.3 to the last
exploratory division campaign: no further experiments,
threshold tuning or new specialization if there is no
clear generally satisfactory candidate. Retain the
previously accepted N5a.1 production kernel A (reported
1.22x local-buffer benefit), restoring src/big_unsigned.cpp
byte-for-byte from 0544e4d. Preserve the stronger tests
and corrected benchmark classification, which remain
valid for A. No change to FloatMP's N5a.1 storage adapter.
All five functional workflows passed on 5ab46f1 before
restoration; the restored kernel was previously qualified
on 0544e4d, but the new tip requires its own CI. Do not
claim universal absence of regression or request another
division timing campaign. Close N5a's performance
decision and proceed to N5b (direct multilimb rounding).
No downstream, dependency, Format or CI measurement
changes.


## N5b.1 -- Borrowed multilimb magnitude rounding (29 December 2026)

Base bea15fb (N5a closed; no division experiments). The
existing wide rounding path first owned a full exact
magnitude, then made a shifted retained magnitude. The
short rounder already consumed borrowed views. Extend
the wide normalized rounder to read a canonical nonzero
view, including an alias of its own significand. Read
guard/parity/sticky evidence before replacing the result.
Use the same rounding increment policy as the short
rounder; preserve exponent validation and increment/carry
to infinity. The zero-shift owned case remains a no-op;
other zero-shift views copy only the final magnitude.
Shifted views construct only the shifted result using
the existing BigUnsigned left/right shift algorithms,
with owning shifts delegating to the same implementations.
No duplicate shift recurrence or new rounding policy.

Adopt the borrowed path in Integer and Dyadic imports
(including the checked exceptional exponent path), bounded
two-limb FMA, and coupled rounding of a zero-operand sum.
Coupled wide rounding consumes the passed exact view
directly and reuses the already computed unrounded shift.
Keep the existing same-precision FloatMP copy constructor,
wide exact-product generation, division kernel and general
alignment unchanged. This is not a storage redesign or a
claim that every retained result avoids allocation.

Add constructed independent rounding expectations for
p=65/127/128/255/256/257/512, both signs, all four modes,
even/odd/all-ones retained magnitudes, exact remainder,
halfway neighbors, discarded counts 1/2/63/64/65/127/256,
carry and exact widening. Existing independent frozen
oracles and coupled rounding/exponent tests remain.
Add 28 integer-import timing classes per precision
(seven source patterns, four modes, alternating signs)
to lifecycle; retain all earlier controls and FMA/Bounds
classes. Compare matched Release sources locally at
53/64/65/128/256/257/512/1024 bits. Short cases are controls;
evaluate wider imported magnitudes and FMA separately.
No compiled test or local timing performed in this runtime.
At start, bea15fb functional workflows in progress and
5ab46f1 all five succeeded. No timed CI, Format, dependency
or downstream changes. N5b remains pending qualification.


### N5b.1 local performance decision (29 December 2026)

Recomputed the four supplied ABBA CSVs: 3,544 matched
unique rows per run, 14,176 medians, 53/64/65/128/256/
257/512/1024 bits, 10,000 iterations, 15 samples, zero
warmups. Estimated measured work 183.8083 s, not wall
time. Executable identity log not supplied. Compare
means of the two per-run medians; strict wins/losses
require disjoint pairs.

All 144 shifted multilimb Integer-import configurations
strictly improved, median time -30.2744% (1.4342x).
All 152 two-limb FMA window configurations (65/128 bits)
strictly improved, median -15.0939% (1.1778x). Retain
borrowed wide rounding. The 24 same-width multilimb
imports show median +1.3464%, 11 strict losses; short
imports MP53/64 medians +2.4582/+5.3996%, with 2/19
strict losses. The two MP64 import losses above 10%
are widen_nearest (+12.985%) and tie_odd_carry_nearest
(+12.655%). The 3,320 pre-existing controls have median
-1.1777%, 1,332 strict wins, 468 strict losses, 20
strict losses above 10%. MP256 binary scaling regressed
38.45--50.75% across the four scalar modes; MP64 FMA
opposite_scale_-64 nearest/up +41.87/+40.98%.
These data do not establish that the edited code caused
all control regressions. Accept the measured benefits
provisionally, then recover the concrete overheads in
one focused follow-up; no renewed division exploration.

## N5b.2 -- Recover exact-width and short rounding paths

Base d8aa23e. Restore the owned-wide zero-shift early
return after checked exponent computation, before
view dispatch. This addresses exact-width arithmetic
such as binary scaling without changing division or
rounding semantics. Restore the direct round_short
call in Integer import. For wide integer import,
compute the shift once; at zero shift use the existing
BigUnsigned copy assignment directly; otherwise pass
the borrowed magnitude and checked shift to the same
wide rounder. No additional rounding kernel, no ISA
or precision-specific experimental threshold. Integer
scale is zero, so its unrounded stored exponent is
exactly the checked shift. Dyadic, coupled rounding
and bounded FMA retain N5b.1's borrowed paths. Do not
change short FMA to chase a timing effect without an
identified source-level cause.

Add 144 exact binary ratio cases across 64/65/128/
256/257/512 bits, three binary scales, sparse/dense
magnitudes, both numerator and denominator signs.
Check the independently shifted exact result in all
four scalar modes and the three coupled outputs,
including exponent and significand. Preserve the
existing independent rounding oracles and N5b.1 tests.
Reuse the full N5b.1 lifecycle benchmark unmodified.
Measure the cumulative change against bea15fb with
identical sources, rather than only against N5b.1;
this checks retained gains and recovery relative to
the pre-N5b baseline. No timed CI, Format, dependency
or downstream changes. No local compiled qualification
performed. At start, functional CI of d8aa23e: Sanitizers in_progress, Coverage in_progress, macOS success, Ubuntu success, Windows success.
Do not declare N5b closed before functional and local
performance qualification.


### N5b.2 cumulative local performance decision (29 December 2026)

Recomputed the four ABBA CSVs against bea15fb, with
3,544 identically ordered unique configurations per run,
14,176 medians, 10,000 iterations, 15 samples, zero
warmups. Estimated measured work 182.981394045 s, not
process wall time. Executable identity log not supplied.
Compare the mean of the two per-run medians; strict
wins/losses require disjoint pairs.

The 144 shifted multilimb Integer imports show median
time -30.2990%, 143 strict wins and zero strict losses.
The 24 same-width multilimb imports show -10.6452%,
22 strict wins and zero strict losses. Short imports
(56 rows) median -0.2469%, 6 strict wins and 9 strict
losses, none above 10%. Two-limb FMA window (152 rows)
median -13.6633%, 151 strict wins and no strict losses;
none of the 904 FMA rows has a strict loss above 10%.
The 3,320 pre-existing controls have median -0.2419%,
1,153 strict wins, 705 strict losses, 22 strict losses
above 10%. The prior short FMA outliers are recovered.
The four MP256 scalar binary-scaling rows remain
strictly slower (+40.6716 to +44.3820%, median +42.4927%).
This establishes a reproducible timing issue on the
measured host, not its causal explanation. All five
functional workflows on 40c77f4 succeeded. Preserve
N5b.2's measured gains and attempt one final targeted
exact-binary improvement, without reopening N5a.

## N5b.3 -- Bypass rounding for normalized binary ratios

Base 40c77f4. In the existing power-of-two denominator
branch of from_unsigned_ratio_impl, test the actual
numerator magnitude width against the validated
destination precision. When equal, the quotient's
significand is already exactly normalized and the
checked binary scale is its final exponent. Return the
existing copied significand and complete coupled
outputs with exact evidence. Preserve the existing
checked intermediate and binary exponent subtractions,
sign, zero/special-value handling and the unequal-width
rounding fallback. No precision threshold or additional
division algorithm. The previously added owned-wide
zero-shift early return remains intact. The mismatch
case incurs one additional width check; qualify it
with the existing mixed-width and other control rows.

Retain the N5b.2 ordinary exact-binary tests and add
48 signed source/denominator combinations at native
exponent edges (six precisions, four signed sources,
two denominator signs), each checked in four scalar
modes and both coupled output forms. Add 60 checked
underflow invocations (six precisions, two signs, four
scalar modes plus coupled). Upper-edge inputs are
selected so the existing intermediate checked scale
subtraction is representable; no change to exponent
range semantics. No local compiled qualification.
Use the unchanged N5b.1 lifecycle benchmark against
bea15fb in local ABBA order; also compare the new
results descriptively with the previous cumulative
campaign. Preserve gains across the target and control
classes. This is the last exploratory N5b increment:
if no clear recovery, choose the best measured
functionally qualified N5b configuration, document
residual observed regressions rather than claiming
universal nonregression, and proceed to N7a. No timed
CI, Format, dependency or downstream changes.


### N5b.3 cumulative decision and closure (29 December 2026)

Recomputed the supplied ABBA CSVs against bea15fb:
3,544 identically ordered unique rows per run, 14,176
medians, 10,000 iterations, 15 samples, zero warmups.
Estimated measured work 186.19928919 s, not wall time.
Executable identity log not supplied. Shifted multilimb
Integer imports (144 rows) median -29.2636%, 141 strict
wins, zero strict losses; equal-width multilimb (24)
-9.8857%, 20 strict wins, zero strict losses; short
imports (56) -1.3921%, 15/5 strict wins/losses.
Two-limb FMA window (152) median -14.61%, 149 strict
wins, no strict losses. Scalar binary scaling (32)
-21.9141%, 31 strict wins, no strict losses. MP256
binary scaling recovers from +42.49% in N5b.2 to
-19.32% (four strict wins). The 3,320 pre-existing
controls have median +0.0335%, 751 strict wins and
690 strict losses, 23 above 10%. Retain N5b.3; no
N5b.4. Reassess residual controls in N7b rather than
assuming compiler causality or universal nonregression.
At N7a start: macOS success, Windows success, Coverage success, Sanitizers success, Ubuntu success.
No changes to the division or rounding kernels in N7a.

## N7a.1 -- Monotone interval squares in trigonometric reconstruction

Base b2d64a4. Review the existing general certified
kernels before changing them. The exponential, logarithm,
and small-angle Taylor kernels already reuse fixed-point
limb buffers. Do not start a new approximation algorithm.
The double-angle reconstruction still computes generic
interval products for self-products and multiplication
by the exact positive scalar two. Replace these with
the exact range of squaring (monotone endpoints on either
side of zero, zero lower bound for crossing intervals)
and the existing signed-scalar interval multiplication.
For sine and cosine enclosures S,C, use 2*S*C and
square(C)-square(S). For each input box these enclosures
contain the true double-angle values and are subsets of
the old generic-product enclosures. At most ten exact
fraction products per step instead of sixteen, and no
four-candidate extrema scans for the two squares or
scalar product. The reduction, dyadic outward grid,
range clipping, adaptive final certifier, pole refinement,
centered and short kernels are unchanged. No promise of
faster execution until locally measured.

Extend the independent integer-grid oracle (Machin pi,
certified quadrant reduction, not double-angle
reconstruction) with +/-2 and +/-355, four precisions
and four modes for sin/cos/tan, adding 192 rows. The
existing 288 rows were independently regenerated in this
iteration and compared exactly, then preserved; the
new rows were generated using the same 2048-bit integer
grid and endpoint agreement check. No compiled tests
performed locally. Add benchmark_floatmp_trigonometric
with 96 rows per width: seven signed argument classes
for sin/cos/tan, plus general exp/log/atan controls, all
four modes. Distinguish no-reconstruction inputs,
one halving, medium and large reconstructed inputs.
Measure local ABBA against b2d64a4 using identical new
benchmark source and registration. Default 53/65/128/
256/1024 bits, 10 iterations and 7 samples; report
individual classes, no aggregate-only selection.
No timing in CI, no downstream or dependency changes,
Format remains disabled. Further N7a changes only if a
material opportunity is supported by evidence; otherwise
advance to N7b.


### N7a.1 local decision and N7b entry (29 December 2026)

Revalidated the four supplied ABBA CSVs against b2d64a4:
480 matched unique rows per run, 1,920 medians, 10
iterations, 7 samples, zero warmups. All 300 reconstructed
sin/cos/tan cases improve on the mean of the two medians,
median time -42.0293% (1.7250x), 281 strict wins and zero
strict losses; individual changes -61.4848 to -7.7495%.
By input: +/-2 -28.5298%, +/-355 -40.1894%, +/-1024
-38.0755%, +/-2^20 -43.1872%, +/-2^128 -51.2409%.
The 180 controls have median -0.5316%, 69 strict wins
and five strict losses (largest +2.1895%). Estimated
measured work 28.69705293 s, not wall time. Executable
identity log not supplied. Retain N7a.1; no further
exploratory transcendental work. Functional CI at entry:
Coverage in_progress, macOS success, Ubuntu success, Windows success, Sanitizers success.
Remaining workflow qualification must be checked.

## N7b -- Final cumulative Numeric qualification

Add a local CSV qualification driver, not another numerical
optimization. Pin A=b7613d2, the actual pre-N1 revision after
N0a's benchmark compilation fix; C=198fdf0, final numerical
candidate. B=bea15fb (pre-N5b) is a secondary baseline
for lifecycle only, so the residual N5b control regressions
cannot be masked by unrelated earlier improvements.
No storage redesign, no downstream or timing in CI.
Use detached worktrees and separate Release builds, identical
benchmark source overlays, matching build configuration,
executable/source hashes, two measured runs per variant,
two warmups, raw per-class CSV/MAD/min/max and stderr logs.
Use ACCA for the eight existing public-workload CSV batteries
except lifecycle, where ABCCBA shares the two final-candidate
runs for both comparisons. Record all individual ratios and
strict wins/losses (disjoint pairs of run medians); do not
substitute a global median for per-class assessment.
The N0a workload includes DP53 as a control and a current
DP53/MP53 comparison, not as the OLD/NEW performance gate.
The exact-compare, mixed-compare, mixed-arithmetic and import
batteries cover their previously qualified dispatch classes;
the lifecycle and trigonometric batteries retain branch and
fallback coverage. Do not edit numerical baseline sources.
The driver checks matching rows, parameters and statistic
validity. Native compilation and execution against the
pre-N1 checkout have not been performed in this runtime.
If a baseline benchmark cannot be built/run with the exact
same source, report it and make only a shared benchmark
compatibility correction before comparison.
Local command: python3 benchmarks/qualify_floatmp.py
--output ../numeric-n7b-results --jobs 8 (one command).
Collect n7b_results.zip after successful completion. Analyze
persistent regressions and seek concrete causes before any
additional optimization; preserve the already qualified
numerical gains and report unavoidable tradeoffs explicitly.
Format remains disabled until the performance decision;
maintainer executes apply-format, then restore and qualify
the existing Format workflow. Do not declare the campaign
closed before those gates.


### N7b qualification-driver correction (29 December 2026)

The maintainer's first cumulative execution successfully built all three
detached revisions and completed the four integration_workload, import,
integer_import and mixed_compare suites (11,888 configurations in the
A/C report). exact_compare_A_1 completed its process but failed the
CSV uniqueness check: the signed, unsigned and Integer generators
reuse some input class names, and the original rational_control label
lost the source type. This is a reporting defect, not a duplicate
numerical computation or a FloatMP failure.

Make the permanent C++ benchmark emit rational_control_<source>.
For the already compiled pinned benchmark, reconstruct that label
only from the three immediately preceding typed comparison rows,
requiring matching bits, class, source and exact direction sequence.
Keep every measurement, reject other duplicate keys, and require
1,040 exact-comparison rows per precision. No timed operation changed.
Add --resume to the temporary local qualification driver: verify the
original revision, benchmark and executable identities, reuse only
complete reported suites after rereading the raw CSVs, and restart
incomplete suites in alternating order, archiving their partial files.
No rebuilding or new measurements of the four completed suites is
required. Do not modify the pinned benchmark binaries or numerical
revisions for this interrupted campaign. The current source's explicit
labels are for later standalone runs. All five functional workflows
on 7127cef and 198fdf0 succeeded. The maintainer's local resume is
pending; no new native build or timings performed here. After the final
data are acquired and assessed, remove temporary qualification scripts
and redundant campaign artifacts, preserving independent tests/oracles,
useful C++ benchmarks, reproducibility information and journal results.


### N7b final performance decision and cleanup (29 December 2026)

The maintainer completed N7b and supplied n7b_results.zip (SHA-256
7dc6cbd3a6daddaa84ddfb1eef8a18fd1d22af66ea39157e8015d96945373b93).
Rechecked the archive integrity, 34 raw CSVs, 210,836 medians,
unique keys after source-label recovery, finite ordered statistics,
and all 54,924 reported comparison ratios and strict win/loss flags.
No nonempty stderr logs. Recorded host macOS ARM64, Apple Clang
21.0.0, Release -O3 -DNDEBUG. Executable hashes are in identity.json,
not independently rehashed from binaries. Estimated measured work
645.64 s, plus 100.68 s estimated warmups (not wall time).

A=b7613d2 (pre-N1), B=bea15fb (pre-N5b), C=198fdf0
(final numerical implementation). Same benchmark sources, ACCA
except lifecycle ABCCBA; two warmups. Compare means of run medians;
strict wins/losses require disjoint pairs. The 10% screen below is
descriptive, not an acceptance threshold.

| Suite | Rows | C/A median time change | Strict wins | Strict losses | Strict losses >10% |
|---|---:|---:|---:|---:|---:|
| Integration workload | 200 | -14.07185% | 125 | 15 | 3 |
| Binary64 import | 1352 | -83.79063% | 1111 | 130 | 16 |
| Integer import | 8928 | -47.97104% | 8845 | 15 | 0 |
| Mixed compare | 1408 | -72.28594% | 1196 | 111 | 8 |
| Exact compare | 9360 | -72.88976% | 9269 | 49 | 5 |
| Mixed arithmetic | 24336 | -77.62833% | 23790 | 232 | 42 |
| Lifecycle | 4430 | -16.15063% | 3321 | 383 | 47 |
| Trigonometric | 480 | -30.95615% | 292 | 51 | 2 |
| Total | 50494 | heterogeneous workloads | 47949 | 986 | 123 |

Lifecycle B/C: 4430 rows, median -1.04885%, 1618 strict wins,
636 strict losses, 52 strict losses above 10%. Fourteen lifecycle
configurations show strict losses above 10% against both baselines.
The recurring MP64 opposite-scale -64 FMA nearest/up regressions
against B do not belong to that intersection: both improve against A.
Observed variability does not establish that every regression is noise
or establish its cause. The maintainer explicitly declines further
investigation of volatile performance regressions and accepts the
measured tradeoffs. Close performance qualification without another
diagnostic/optimization campaign or universal nonregression claim.

Remove the two benchmark-only Python drivers qualify_floatmp.py
and compare_floatmp_revisions.py. They remain retrievable at 29e4c70;
earlier commands in this journal are historical. No live README,
CMake, CI or other design document references require changes.
Retain all thirteen C++ benchmark executables because their general
and targeted workloads have distinct reproducibility value. Preserve
production code, tests, independent oracle fixtures/generators, Python
binding tests and tutorials. No dependency or downstream changes.
All five functional workflows on 29e4c70 succeeded. Cleanup commit
still requires functional qualification. Format remains disabled until
the maintainer runs apply-format; then restore Format and qualify
final main. Performance qualification is closed, overall campaign
closure remains gated by final formatting and CI.

### Coverage audit of borrowed magnitude rounding (29 December 2026)

The shared limb-width calculation takes a canonical nonzero magnitude.
The short aligned sum handles cancellation before forming its view, and
Dyadic import handles zero before borrowing the coefficient. Binary-ratio
completion and decimal rendering both test for a nonzero remainder before
asking for a nearest-even increment. Their divisors are positive.

Reuse that width calculation in the short and wide rounding paths and
remove the empty-view branches whose conditions are excluded by these
callers. Zero, exact quotients, tie-breaking and exponent restoration
retain their existing behavior.

### Coverage audit of trigonometric critical-point scans (29 December 2026)

The public mask calculation handles equal endpoints before sign
dispatch. A reflected negative interval stays strictly ordered, and
the positive part of a crossing interval is visited only when its
upper endpoint is positive. The nonnegative scan therefore always
receives distinct endpoints. Keep singleton handling at the entry
point and retain the existing masks for both signed zeros and other
singleton values.

### Coverage audit of compact Dyadic exponent restoration (29 December 2026)

In the wide-scale import path the denominator exponent exceeds INT64_MAX.
Adding its negative to a signed stored exponent gives a strictly negative
result. The checked unrounded exponent and the nonnegative rounding carry
bound it below by INT64_MIN. Consequently its magnitude fits one limb and
is strictly positive. Subtract one before the signed conversion to handle
INT64_MIN with the same expression as other negative exponents.
