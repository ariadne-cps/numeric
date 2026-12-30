/***************************************************************************
 *            numeric/logical_sequence.hpp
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

/** @file numeric/logical_sequence.hpp
 *  @brief Declarations and utilities for logical sequence in Ariadne Numeric.
 */

#ifndef ARIADNE_NUMERIC_LOGICAL_SEQUENCE_HPP
#define ARIADNE_NUMERIC_LOGICAL_SEQUENCE_HPP
#include "foundation/logical.hpp"
namespace Ariadne {
template<class X>
class Sequence;
/** @ingroup NumericModule
 *  @brief Return the logical disjunction of a sequence of lower Kleeneans.
 *  @details At effort e, the implementation checks the first e.work() terms,
 *  checking each term at effort e. This diagonal schedule gives each fixed
 *  term unbounded effort and semidecides a countable disjunction
 *  \cite Weihrauch2000. The finite budget policy is specific to Ariadne.
 */
LowerKleenean disjunction(const Sequence<LowerKleenean>&);
/** @ingroup NumericModule
 *  @brief Return the logical conjunction of a sequence of upper Kleeneans.
 *  @details Uses the dual diagonal search, semideciding a counterexample to
 *  the countable conjunction \cite Weihrauch2000. The finite budget policy
 *  is specific to Ariadne.
 */
UpperKleenean conjunction(const Sequence<UpperKleenean>&);
} // namespace Ariadne
#endif
