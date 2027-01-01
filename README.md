# Ariadne Numeric

[![Format](https://github.com/ariadne-cps/numeric/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/format.yml)
[![macOS Status](https://github.com/ariadne-cps/numeric/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/macos.yml)
[![Ubuntu Status](https://github.com/ariadne-cps/numeric/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/ubuntu.yml)
[![Windows Status](https://github.com/ariadne-cps/numeric/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/win.yml)
[![Sanitizers Status](https://github.com/ariadne-cps/numeric/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/sanitizers.yml)
[![Coverage Status](https://github.com/ariadne-cps/numeric/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/numeric/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/numeric/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/numeric)

Ariadne Numeric is the standalone C++20 numeric layer used by Ariadne. It
provides exact, floating-point, approximate and validated number types,
together with arithmetic and logical operations used by higher-level
libraries. Although independently maintained and usable, this repository
is also part of the [Ariadne repository structure](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md).

## Features

- Exact arithmetic with integers, naturals, dyadics, decimals and rationals.
- Double- and native multiple-precision floating-point arithmetic.
- Explicit rounding modes, directed rounding and correctly rounded operations.
- Validated lower and upper bounds, intervals, balls and error bounds.
- Approximate, exact, validated and effective generic number abstractions.
- Constructive real-number computations controlled by computational effort.
- Complex arithmetic over supported numeric types.
- Generic numeric traits, factories and arithmetic concepts used throughout Ariadne.

## Dependencies

- A C++20 compiler, CMake and Git are required.
- [Ariadne Foundation](https://github.com/ariadne-cps/foundation) is the direct production dependency and provides Utility transitively.
- [Ariadne Build](https://github.com/ariadne-cps/build) provides the shared CMake infrastructure.
- [Ariadne Testing](https://github.com/ariadne-cps/testing) and [Ariadne Benchmarking](https://github.com/ariadne-cps/benchmarking) are standalone development dependencies, not production library dependencies.
- Python 3.11 or later with development headers is required for optional Python bindings.
- Doxygen is optional for API documentation; Python 3, BibTeX and Perl are required for citations.

## Build

```bash
git clone https://github.com/ariadne-cps/numeric.git
cd numeric
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release
cmake --build build-release --parallel --target ariadne-numeric bindings
cmake --install build-release --prefix install
```

For a C++-only build, configure with `-DBUILD_PYTHON_BINDINGS=OFF`.
CMake initializes the pinned dependencies needed by the selected targets;
recursive submodule cloning is unnecessary.

The installed library can be used by the standalone C++ tutorial:

```bash
cmake -S tutorial -B build-tutorial -DCMAKE_PREFIX_PATH="$PWD/install"
cmake --build build-tutorial --parallel
./build-tutorial/tutorial_numeric
```

For development, testing, benchmarks, sanitizers, coverage and API-documentation
procedures, see the [development guide](doc/development.md).

Generate the hierarchical documentation with:

```bash
cmake -S . -B build-docs -DBUILD_PYTHON_BINDINGS=OFF -DDOXYFILE_LATEX=OFF
cmake --build build-docs --target doc-html
```

Open `build-docs/docs/html/index.html` and select **Manuals** for the Numeric
and Foundation background chapters, including the historical real-number
and computing-pi material. These recovered chapters are not current API
specifications; use the current tutorials and API reference for executable
examples.

## Scientific methods and attribution

The numerical methods used by Numeric are attributed in the relevant source
and public-header Doxygen documentation. Citations distinguish established
algorithms from Ariadne-specific kernels, dispatch policies and certification
choices. The module bibliography is maintained in `doc/references.bib`.

## Contribution guidelines

If you would like to contribute to Ariadne Numeric, please contact the developer:

- Luca Geretti <luca.geretti@univr.it>
