/***************************************************************************
 *            numeric/real.hpp
 *
 *  Copyright  2013-20  Pieter Collins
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

/** @file numeric/real.hpp
 *  @brief Declarations and utilities for real in Ariadne Numeric.
 */

#ifndef ARIADNE_REAL_HPP
#define ARIADNE_REAL_HPP

#include "foundation/logical.decl.hpp"
#include "numeric/api.hpp"
#include "numeric/arithmetic.hpp"
#include "numeric/float.decl.hpp"
#include "numeric/number.decl.hpp"
#include "utility/handle.hpp"

namespace Ariadne {

class Accuracy;

class Real;
class LowerReal;
class UpperReal;
class NaiveReal;

class PositiveReal;
class PositiveUpperReal;

class ValidatedReal;

/** @brief Compile-time predicate testing whether a type is number. */
template<>
struct IsNumber<Real> : True {};

class Dyadic;
template<class F>
class Bounds;
template<class F>
class LowerBound;
template<class F>
class UpperBound;
template<class F>
class Approximation;

template<class X>
class ConvergentSequence;
template<class X>
class FastCauchySequence;

//! \ingroup NumericModule
extern ARIADNE_NUMERIC_API const Real pi;
extern ARIADNE_NUMERIC_API const Real infinity;

class RealInterface;

//! \ingroup NumericModule
//! \brief %Real number type \f$\R\f$ supporting elementary functions, comparisons and limits.
//! \details Effectively computable real numbers can be computed to arbitrary given accuracy as a (dyadic) rational approximation;
//! equivalently, as arbitrarily tight (dyadic) rational intervals.
//! They can be given as fast-converging Cauchy sequences of (dyadic) rationals,
//! or as nested sequences of (dyadic) rational intervals whose intersection is the number itself.
//! These are standard computable-analysis representations; see \cite Weihrauch2000.
//! The expression graph and effort policy are specific to Ariadne.
//!
//! \b Example
//! The following example, adapted from the standalone Numeric tutorial,
//! computes a real to a requested accuracy and then obtains floating-point bounds.
//! \code{.cpp}
//! Real pi_value = 4 * atan(Real(1));
//! Accuracy requested_accuracy(128_bits);
//! ValidatedReal accurate_pi = pi_value.compute(requested_accuracy);
//! FloatMPBounds accurate_pi_mp = accurate_pi.get(MultiplePrecision(128));
//! \endcode
//!
//! \sa LowerReal, UpperReal, NaiveReal, ValidatedReal,
//! Rational, Decimal, Dyadic, Integer
class Real
    : public Handle<const RealInterface>,
      public DeclareRealOperations<Real, PositiveReal>,
      public DeclareAnalyticFieldOperations<Real>,
      public DeclareLatticeOperations<Real, PositiveReal>,
      public DeclareComparisonOperations<Real, Kleenean, NegatedSierpinskian>,
      public DefineFieldOperators<Real> {
  public:
    typedef RealInterface Interface;
    typedef EffectiveTag Paradigm;
    typedef Real NumericType;

  public:
    //! \name Constructors
    //!@{
    Real();                                                 //!< Default constructor yields the integer \c 0 as a real number.
    explicit Real(SharedPointer<const Interface>);          //!< Construct from any class implementing the real number interface.
    explicit Real(const ConvergentSequence<DyadicBounds>&); //!< Construct from a sequence of dyadic bounds converging to a singleton intersection.
    explicit Real(const FastCauchySequence<Dyadic>&);       //!< Construct from a fast convergent sequence of dyadic numbers, i.e. \f$|w_m-w_n|\leq 2^{-\min(m,n)}\f$.
    //!@}

    //! \name Conversion operators
    //!@{
    explicit Real(double) = delete; //!< Unsafe construction from a double is DEPRECATED

#ifdef DOXYGEN
    Real(Int n); //!< Convert from a builtin integer.
#else
    /** @brief Construct a \c Real from m. */
    template<BuiltinUnsignedIntegral M>
    Real(M m);
    /** @brief Construct a \c Real from n. */
    template<BuiltinSignedIntegral N>
    Real(N n);
#endif
    Real(ExactDouble d);     //!< Construct from a double-precision value representing a number exactly.
    Real(const Integer& n);  //!< Construct from an integer.
    Real(const Dyadic& d);   //!< Construct from a dyadic number \a d=p/2<sup>q</sup> for integers \a p, \a q.
    Real(const Decimal& d);  //!< Construct from a decimal number, given by its decimal expansion.
    Real(const Rational& q); //!< Construct from a rational number.

    explicit Real(EffectiveNumber r); //!< DEPRECATED

    operator EffectiveNumber() const; //!< Convert to an effective number for computations.
    //!@}

    //! \name Convert to real number types describing less information.
    //!@{
    UpperReal upper() const; //!< A real number allowing only computation of upper bounds.
    LowerReal lower() const; //!< A real number allowing only computation of lower bounds.
    // FloatDPApproximation approx() const; //!< A real number allowing only computation of approximations with no guarantees on the accuracy.
    //!@}

    //! \name Computation of rigorous validated bounds on the number.
    //!@{
    //! Compute a concrete approximation with an error of at most \a 2<sup>-acc</sup> i.e. \a acc binary digits.
    /** @brief Compute the value at the requested accuracy or effort. */
    ValidatedReal compute(Accuracy acc) const;
    //! Compute a concrete approximation with a bound on the error. The error bound converges to \a 0 as \a eff approaches infinity.
    //! The time taken should be roughly polynomial in \a eff.
    ValidatedReal compute(Effort eff) const;
    //! Compute a concrete approximation using dyadic bounds.
    DyadicBounds compute_get(Effort eff) const;
    //! Compute a concrete approximation using double-precision.
    FloatDPBounds compute_get(Effort eff, DoublePrecision pr) const;
    //! Compute a concrete approximation using the given precision.
    FloatMPBounds compute_get(Effort eff, MultiplePrecision pr) const;
    //! Compute a concrete approximation using double-precision.
    FloatDPBounds get(DoublePrecision pr) const;
    //! Compute a concrete approximation using the given precision.
    FloatMPBounds get(MultiplePrecision pr) const;
    //! Compute a concrete approximation using double-precision.
    FloatDPBounds compute_using(DoublePrecision pr) const;
    //! Compute a concrete approximation using the given precision.
    FloatMPBounds compute_using(MultiplePrecision pr) const;
    //!@}

    //! \name Standard arithmetic operators
    //!@{
    friend Real operator+(const Real& r);                  //!< Unary plus.
    friend Real operator-(const Real& r);                  //!< Unary minus.
    friend Real operator+(const Real& r1, const Real& r2); //!< Plus.
    friend Real operator-(const Real& r1, const Real& r2); //!< Minus.
    friend Real operator*(const Real& r1, const Real& r2); //!< Times.
    friend Real operator/(const Real& r1, const Real& r2); //!< Divides.
    friend Real& operator+=(Real& r1, const Real& r2);     //!< Inplace plus.
    friend Real& operator-=(Real& r1, const Real& r2);     //!< Inplace minus.
    friend Real& operator*=(Real& r1, const Real& r2);     //!< Inplace times.
    friend Real& operator/=(Real& r1, const Real& r2);     //!< Inplace divides.
    //!@}

    //! \name Standard comparison operators.
    //!@{
    friend NegatedSierpinskian operator==(const Real& r1, const Real& r2); //!< Equality is undecidable and may only robustly be falsified.
    friend Sierpinskian operator!=(const Real& r1, const Real& r2);        //!< Inequality is undecidable and may only robustly be verified.
    friend Kleenean operator<=(const Real& r1, const Real& r2);            //!< Comparison \c leq.
    friend Kleenean operator>=(const Real& r1, const Real& r2);            //!< Comparison .
    friend Kleenean operator<(const Real& r1, const Real& r2);             //!< Comparison .
    friend Kleenean operator>(const Real& r1, const Real& r2);             //!< Comparison .

    friend Boolean operator>(const Real& r1, Pair<Real, Real> lu); //!< Given \a l<u, returns \a true if r>l and \a false if r<u.
    //!@}

    //! \name Named arithmetical functions
    //!@{
    friend Real nul(const Real& r);                                  //!< Zero \a 0.
    friend Real pos(const Real& r);                                  //!< Identity \a +r.
    friend Real neg(const Real& r);                                  //!< Negative \a -r.
    friend Real hlf(const Real& r);                                  //!< Half \a r÷2.
    friend Real sqr(const Real& r);                                  //!< Square \a r<sup>2</sup>.
    friend Real rec(const Real& r);                                  //!< Reciprocal \a 1/r.
    friend Real add(const Real& r1, const Real& r2);                 //!< \brief Add \a r1+r2.
    friend Real sub(const Real& r1, const Real& r2);                 //!< \brief Subtract \a r1-r2.
    friend Real mul(const Real& r1, const Real& r2);                 //!< \brief Multiply \a r1×r2.
    friend Real div(const Real& r1, const Real& r2);                 //!< \brief Divide \a r1÷r2.
    friend Real fma(const Real& r1, const Real& r2, const Real& r3); //!< \brief Fused multiply-and-add \a r1×r2+r3.
    friend Real pow(const Real& r, Int n);                           //!< \brief Power \a r<sup>n</sup>.
    //!@}

    //! \name Algebraic and transcendental functions
    //!@{
    friend Real sqrt(const Real& r); //!< The square root of \a r, √\a r. Requires \a r ≥ 0.
    friend Real exp(const Real& r);  //!< The natural exponent of \a r, \em e<sup>r</sup>.
    friend Real log(const Real& r);  //!< The natural logarithm of \a r, log<em><sub>e</sub> r</em> or ln <em>r</em>. Requires \a r ≥ 0.
    friend Real sin(const Real& r);  //!< The sine of \a r.
    friend Real cos(const Real& r);  //!< The cosine of \a r.
    friend Real tan(const Real& r);  //!< The tangent of \a r, sin(\a r)/cos(\a r).
    friend Real tanh(const Real& r); //!< The hyperbolic tangent of \a r.
    /** @brief Return the logistic sigmoid. */
    friend Real sigmoid(const Real& r);
    /** @brief Return the softplus. */
    friend Real softplus(const Real& r);
    friend Real asin(const Real& r); //!< The arc-sine of \a r.
    friend Real acos(const Real& r); //!< The arc-cosine of \a r.
    friend Real atan(const Real& r); //!< The arc-tangent of \a r.
    //!@}

    //! \name Lattice operations
    //!@{
    friend PositiveReal abs(const Real& r);          //!< Absolute value \a |r|.
    friend Real min(const Real& r1, const Real& r2); //!< Mimimum \a r1∧r2.
    friend Real max(const Real& r1, const Real& r2); //!< Maximum \a r1∨r2.
    //!@}

    //! \name Operations based on the metric structure.
    //!@{
    friend PositiveReal dist(const Real& r1, const Real& r2);
    //!< The distance |\a r <sub>1</sub>-\a r <sub>2</sub>| between \a r<sub>1</sub> and \a r<sub>2</sub>.
    friend PositiveUpperReal mag(const Real& r);
    //!< An over-approximation to the absolute value of \a r.
    /** @brief Return an upper bound on the absolute value. */
    friend FloatDPError mag(const Real&, DoublePrecision);
    //!@}

    //! \name Comparison operations.
    //!@{
    friend NegatedSierpinskian eq(const Real& r1, const Real& r2); //!< Returns \c false if \a r1!=r2 and \c indeterminate if \a r1==r2.
    friend Kleenean lt(const Real& r1, const Real& r2);            //!< Returns \c true if \a r1<r2, \c false if \a r1\>r2, and \c indetermiate if \a r1==r2.
    friend Kleenean leq(const Real& r1, const Real& r2);           //!< Returns \c true if \a r1<r2, \c false if \a r1\>r2, and \c indetermiate if \a r1==r2.

    friend Kleenean sgn(const Real& r);                                                           //!< Returns \c true if \a r>0, \c false if \a r<0, and \c indeterminate if \a r==0.
    friend ValidatedKleenean check_sgn(Real r, Effort eff);                                       //!< Equivalent to \c sgn(r).check(eff).
    friend Boolean nondeterministic_greater(const Real& r, const Rational& a, const Rational& b); //!< Given \a a<b, returns \a true if r>a and \a false if r<b.

    friend Real choose(const Case<LowerKleenean, Real>& c1, const Case<LowerKleenean, Real>& c2);
    //!< A nonextensional choice, between the value of any of the valid cases.
    friend Real when(const Case<UpperKleenean, Real>& c1, const Case<UpperKleenean, Real>& c2);
    //!< A value equal to that of each of the valid cases.
    //!@}

    //! \name Limit operations.
    //!@{
    friend Real limit(const ConvergentSequence<DyadicBounds>& qbs);
    //!< Create a real number from a sequence of dyadic bounds whose width converges to 0.
    friend Real limit(const FastCauchySequence<Dyadic>& qs);
    //!< Create a real number from a sequence of dyadic numbers \f$q_n\f$ for which
    //!< \f$|q_{n_1}-q_{n_2}|\leq 2^{\min(n_1,n_2)}\f$
    friend Real limit(const FastCauchySequence<Real>& rs);
    //!< The limit of a sequence of real numbers \f$r_n\f$ for which
    //!< \f$|r_{n_1}-r_{n_2}|\leq 2^{\min(n_1,n_2)}\f$
    //!@}

    //! \name Rounding operations.
    //!@{
    friend Integer round(const Real& r);
    //!< Round to a "nearby" integer. This integer <em>need not</em> be the <em>closest</em> integer.
    //!@}

    //! \name Operations on the representation.
    //!@{
    friend Bool same(const Real&, const Real&); //!< Test equivalence of representation.
    //!@}

    //! \name Input/output operations
    //!@{
    friend OutputStream& operator<<(OutputStream& os, const Real& r); //!< Write to an output stream.
    //!@}
    /** @brief Convert to a built-in double. */
    double get_d() const;

  private:
    /** @brief Construct a \c Real from n. */
    Real(std::int64_t n, Void*);
    /** @brief Construct a \c Real from m. */
    Real(std::uint64_t m, Void*);
};

template<BuiltinUnsignedIntegral M>
inline Real::Real(M m) : Real(std::uint64_t(m), nullptr) {}
template<BuiltinSignedIntegral N>
inline Real::Real(N n) : Real(std::int64_t(n), nullptr) {}

/** @brief Choose an alternative whose predicate can be established. */
Real choose(const Case<LowerKleenean, Real>& c1, const Case<LowerKleenean, Real>& c2);
/** @brief Construct a conditional alternative from the predicate and value. */
Real when(const Case<UpperKleenean, Real>& c1, const Case<UpperKleenean, Real>& c2);

//! \ingroup UserNumericTypeSubModule
//! \brief Computable lower real numbers defined by conversion to concrete floats.
class PositiveReal : public Real {
  public:
    /** @brief Construct a \c PositiveReal with the specified characteristics. */
    PositiveReal() : Real() {}
    /** @brief Construct a \c PositiveReal from p. */
    template<ConvertibleTo<Real> Y>
    PositiveReal(const Positive<Y>& p) : Real(p) {}
    /** @brief Construct a \c PositiveReal from r. */
    explicit PositiveReal(const Real& r) : Real(r) {}
    /** @brief Compute the value and extract the requested numeric representation. */
    PositiveBounds<Dyadic> compute_get(Effort) const;

  public:
    /** @brief Return the maximum of the operands. */
    friend PositiveReal max(const PositiveReal& pr1, const PositiveReal& pr2);
    /** @brief Return the maximum of the operands. */
    friend PositiveReal max(const Real& r1, const PositiveReal& pr2);
    /** @brief Return the maximum of the operands. */
    friend PositiveReal max(const PositiveReal& pr1, const Real& r2);

    /** @brief Return the minimum of the operands. */
    friend PositiveReal min(const PositiveReal& pr1, const PositiveReal& pr2);

    /** @brief Return the multiplicative inverse. */
    friend PositiveReal rec(const PositiveReal& pr);
    /** @brief Return the sum of the operands. */
    friend PositiveReal add(const PositiveReal& pr1, const PositiveReal& pr2);
    /** @brief Return the product of the operands. */
    friend PositiveReal mul(const PositiveReal& pr1, const PositiveReal& pr2);
    /** @brief Return the quotient of the operands. */
    friend PositiveReal div(const PositiveReal& pr1, const PositiveReal& pr2);
};

/** @brief Convert to the positive representation. */
PositiveReal cast_positive(const Real& x);

/** @brief Check the sign of the represented number. */
ValidatedKleenean check_sgn(Real r, Effort eff);

} // namespace Ariadne

#endif
