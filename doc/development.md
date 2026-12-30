# Ariadne Numeric development guide

This guide contains the repository-specific test, benchmark, sanitizer and
coverage procedures. Configure from the repository root; CMake initializes
the pinned submodules required by the selected targets.

## Tests

Configure Debug separately and run both the C++ and Python tests:

```bash
python -m pip install pytest
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug -DPYTHON_ENFORCE_TESTS=ON
cmake --build build-debug --parallel --target tests
ctest --test-dir build-debug -LE python --output-on-failure
ctest --test-dir build-debug -L python --output-on-failure
```

## Benchmarks

The optional Benchmarking module registers the benchmark executables in the standalone `benchmarks` target. Build a Release configuration before drawing performance conclusions:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON_BINDINGS=OFF
cmake --build build-release --parallel --target benchmarks
./build-release/benchmarks/benchmark_big_unsigned --bits 53,128 --iterations 1000 --samples 7 --warmups 1 --summary min,max,median,mad
./build-release/benchmarks/benchmark_rational --bits 53,128 --iterations 1000 --samples 7 --warmups 1 --summary min,max,median,mad
./build-release/benchmarks/benchmark_dyadic --bits 53,128 --iterations 1000 --samples 7 --warmups 1 --summary min,max,median,mad
./build-release/benchmarks/benchmark_floatmp --bits 53,128 --iterations 1000 --samples 7 --warmups 1 --summary min,max,median,mad
./build-release/benchmarks/benchmark_compare_double_precision_backends --bits 53 --iterations 1000 --samples 7 --warmups 1 --details
```

The paired FloatDP/FloatMP benchmark also supports a diagnostic general
activation workload, without changing its original 62-operation near-half
baseline:

```bash
./build-release/benchmarks/benchmark_compare_double_precision_backends \
    --activation-general -i 32 -n 5 --warmups 1 --details \
    2>&1 | tee numeric_activation_general.txt
```

This runs 30 paired operations: tanh, sigmoid, softplus, exp and log in nearest,
downward and upward modes, separately on negative and positive argument
groups. Each group uses 32 exact dyadic magnitudes (0 through 64, densely
sampled at moderate magnitudes); log uses 1+abs(x). The signed inputs are
identical for DP53 and MP53 and the groups are reported separately. Use an
iteration count divisible by 32 so each pool is covered equally. The general
certification path can be much more expensive than the historical near-half
fast path: start with this small campaign before increasing repetitions.
The workload is diagnostic, not an exhaustive extreme-exponent or rounding
correctness test, and is not run in CI. The paired report disables logger
line wrapping so piped output retains its columns.

BigUnsigned and Rational are **absolute, noncomparative** benchmarks. They
measure the native implementations without GMP, reference backends, speedup
ratios or slowdown thresholds. BigUnsigned includes the historical unsigned
arithmetic and square-root operations plus native division, GCD, multiplication,
power and decimal-conversion timings. Rational preserves all 15 original
operation names, including construction, arithmetic, extraction, rounding and
binary64 conversion. Immutable 32-element operand pools are constructed before
timing, and algebraic correctness invariants are checked before samples.
These checks do not assert performance equivalence with the former GMP runs;
their timings must not be compared across changed workloads.

Measurements use Benchmarking's `Runner` (preparation, timed operation, verification, explicit warm-ups and normalized nanosecond samples), `Statistics` and reporting facilities. FloatDP/FloatMP comparisons use a typed `ComparisonBattery` and paired/aggregate reports. Existing operand pools, operation names and sample-count validation remain in the owning Numeric repository. The Dyadic pool retains its exact-arithmetic verification before timing; the original FloatMP backend drivers did not have per-round numerical verification callbacks, so the migration does not misrepresent the empty verification callback as an additional correctness oracle. The --summary option now selects the displayed statistics from retained samples; A/B ratios still use median by default. The new shared CLI defaults to zero warm-ups; specify `--warmups 1` to reproduce the earlier benchmark drivers' implicit warm-up count. The comparison requires 53-bit precision because FloatDP has fixed double precision.

## Sanitizers

The Sanitizers workflow runs two independent Ubuntu/Clang Debug jobs:
ThreadSanitizer for data races, and AddressSanitizer with
UndefinedBehaviorSanitizer for memory errors and undefined behavior.
Both jobs disable Python bindings; they are separate from Coverage.

## Coverage

Configure a separate Debug build with coverage enabled:

```bash
mkdir build-coverage
cd build-coverage
cmake .. -DCMAKE_BUILD_TYPE=Debug -DCOVERAGE=ON
cmake --build . --parallel --target coverage
```

On Ubuntu coverage is generated with GCC/lcov. On macOS it is generated with AppleClang/LLVM coverage tools. CI uploads the macOS coverage report to Codecov.

## API documentation

Generate hierarchical HTML and XML documentation, including the aggregated
module bibliography, with:

```bash
cmake -S . -B build-docs -DDOXYFILE_LATEX=OFF
cmake --build build-docs --target doc-html
```

Doxygen is required for API documentation. Bibliography processing additionally
requires Python 3, BibTeX and Perl. The generated HTML and XML are placed under
`build-docs/docs/`.
