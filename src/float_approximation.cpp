/***************************************************************************
 *            float_approximation.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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

#include "float_approximation.hpp"

#include "float_approximation.tpl.hpp"
#include "floatdp.hpp"
#include "floatmp.hpp"

namespace Ariadne {

template<>
Approximation<FloatDP>::Approximation(const Real &, DoublePrecision);
template<>
Approximation<FloatDP>::operator ApproximateNumber() const;

template class Approximation<FloatDP>;

// Native constructors are implemented in float_approximation.tpl.hpp.
// Instantiate every constructor used by the complete FloatMP approximation
// test suite, rather than suppressing its semantic regression coverage.
// Linker instantiations of existing templates, not additional API declarations.
//! \cond
template Approximation<FloatMP>::Approximation(const Real &, MultiplePrecision);
template Approximation<FloatMP>::Approximation(const ApproximateNumber &, MultiplePrecision);
template Approximation<FloatMP>::Approximation(const LowerBound<FloatMP> &);
template Approximation<FloatMP>::Approximation(const UpperBound<FloatMP> &);
template Approximation<FloatMP>::Approximation(const Bounds<FloatMP> &);
template Approximation<FloatMP>::Approximation(const Error<FloatMP> &);
//! \endcond

template<>
String class_name<Approximation<FloatDP>>() { return "FloatDPApproximation"; }
template<>
String class_name<Approximation<FloatMP>>() { return "FloatMPApproximation"; }

// The native ApproximateNumber conversion has a concrete specialization in
// instantiation here was not emitted as a linkable symbol by MSVC.

} // namespace Ariadne
