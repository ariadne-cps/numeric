#!/usr/bin/python3

##############################################################################
#            test_numeric.py
#
#  Copyright  2007-20  Pieter Collins
##############################################################################

# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, write to the Free Software
# Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.


from pyariadne_numeric import *

def test_generics():
    assert(DP==DoublePrecision)
    assert(MP==MultiplePrecision)
    assert(type(precision(128))==MultiplePrecision)
    assert(precision(128).bits()==128)
    assert(Float[DP]==FloatDP)
    assert(Float[MP]==FloatMP)
    assert(Ball[FloatDP]==FloatDPBall)
    assert(Bounds[FloatDP]==FloatDPBounds)
    assert(UpperBound[FloatDP]==FloatDPUpperBound)
    assert(LowerBound[FloatDP]==FloatDPLowerBound)
    assert(Approximation[FloatDP]==FloatDPApproximation)
    assert(Ball[FloatDP,FloatDP]==FloatDPBall)
    assert(Ball[FloatMP]==FloatMPBall)
    assert(Bounds[FloatMP]==FloatMPBounds)
    assert(UpperBound[FloatMP]==FloatMPUpperBound)
    assert(LowerBound[FloatMP]==FloatMPLowerBound)
    assert(Approximation[FloatMP]==FloatMPApproximation)
    assert(Ball[FloatMP,FloatDP]==FloatMPDPBall)
    assert(Ball[FloatMP,FloatMP]==FloatMPBall)

def test_regression():
    # New regression tests
    dp = DoublePrecision()
    # Questions: Should the following conversions from double be allowed?
    ExactDouble(1.3) # Can we construct ExactDouble when input probably not exact?
    Dyadic(exact(1.375))
    FloatDP("1.375",dp)
    mp=MultiplePrecision(128)
    fa=FloatMP(Dyadic(11,3),mp)
    assert(Dyadic(fa)==Dyadic(11,3))

    z=Integer(1)
    w=Dyadic(1)
    q=Rational(1)

    # Check application of overloaded operators, especially on builtin types, returns the correct value
    assert(type(hlf(1))==Dyadic)
    print("type(rec(1)):",type(rec(1)))
    print("type(rec(z)):",type(rec(z)))

    assert(type(rec(1))==Rational)
    assert(type(rec(z))==Rational)
    assert(type(rec(z))==Rational)
    print("type(exp(1)):",type(exp(1)))
    assert(type(exp(1))==Real)
    assert(type(exp(z))==Real)

    ValidatedNumber({1:2})

    0*Dyadic(0)

    # Check construction from builtin integers
    assert(type(FloatDPBounds(1,2,dp))==FloatDPBounds);

    # Check construction from builtin floats
    assert(type(FloatDPBounds(1,2,dp))==FloatDPBounds);

    assert(type(FloatDPBounds({1:2},dp))==FloatDPBounds);


def check_directed_arithmetic(x1,x2,r):
    nx2=-x2;
    assert(type(-nx2)==type(x1));
    assert(type(x1+x2)==type(r));
    assert(type(x1-nx2)==type(r));
#    assert(type(exp(x1))==type(r));
#    assert(type(log(x1))==type(r));
    assert(type(atan(x1))==type(r));
    assert(type(max(x1,x2))==type(r))
    assert(type(min(x1,x2))==type(r))
    assert(type(max(x2,x1))==type(r))
    assert(type(min(x2,x1))==type(r))


def check_arithmetic(x1,x2,r,xr=None,qr=None):
    if qr==None: qr=r;
    if xr==None: xr=r;
#    assert(type(+x1)==type(xr));
#    assert(type(-x1)==type(xr));
    assert(type(x1+x2)==type(r));
    assert(type(x1-x2)==type(r));
    assert(type(x1*x2)==type(r));
    assert(type(x1/x2)==type(qr));
    assert(type(x2+x1)==type(r));
    assert(type(x2-x1)==type(r));
    assert(type(x2*x1)==type(r));
    assert(type(x2/x1)==type(qr));
    assert(type(max(x1,x2))==type(xr))
    assert(type(min(x1,x2))==type(xr))
    assert(type(max(x2,x1))==type(xr))
    assert(type(min(x2,x1))==type(xr))

def check_directed_arithmetic(x1,x2,r,xr=None,qr=None):
    if qr==None: qr=r;
    if xr==None: xr=r;
    nx1=-x1
    nx2=-x2
    assert(type(-nx1)==type(x1));
    assert(type(-nx2)==type(x2));
    assert(type(x1+x2)==type(r));
    assert(type(x1-nx2)==type(r));
    assert(type(x2+x1)==type(r));
    assert(type(x2-nx1)==type(r));
    assert(type(max(x1,x2))==type(xr))
    assert(type(min(x1,x2))==type(xr))
    assert(type(max(x2,x1))==type(xr))
    assert(type(min(x2,x1))==type(xr))

def check_elementary(x,r,xr=None,qr=None):
    if qr==None: qr=r;
    if xr==None: xr=r;
#    assert(type(add(x,x))==type(r));
#    assert(type(sub(x,x))==type(r));
#    assert(type(mul(x,x))==type(r));
#    assert(type(div(x,x))==type(r));
    assert(type(x+x)==type(r));
    assert(type(x-x)==type(r));
    assert(type(x*x)==type(r));
    assert(type(x/x)==type(qr));
    assert(type(pow(x,-3))==type(r));
    assert(type(neg(x))==type(xr));
    assert(type(hlf(x))==type(xr));
    assert(type(sqr(x))==type(r));
    assert(type(rec(x))==type(r));
    assert(type(abs(x))==type(xr))
    assert(type(max(x,x))==type(xr))
    assert(type(min(x,x))==type(xr))

def check_directed_elementary(x,r,xr=None,qr=None):
    if qr==None: qr=r;
    if xr==None: xr=r;
    nx=-x;
    assert(type(-nx)==type(x));
    assert(type(x+x)==type(r));
    assert(type(x-nx)==type(r));
#    assert(type(hlf(x))==type(xr));
#    assert(type(sqr(x))==type(r));
#    assert(type(rec(x))==type(r));
#    assert(type(abs(x))==type(xr))
    assert(type(atan(x))==type(r));
    assert(type(max(x,x))==type(xr))
    assert(type(min(x,x))==type(xr))

def check_constructible_from(cls,val):
    cls(val)

def check_not_constructible_from(cls,val):
    try:
        cls(val)
        assert(False)
    except (TypeError):
        pass


def test_algebraic():
    n=1
    x=ExactDouble(1.0)
    z=Integer(n)
    w=Dyadic(z)
    d=Decimal(w)
    q=Rational(d)
    r=Real(q)

    assert(type(exact(0.0))==ExactDouble)

    check_not_constructible_from(Integer,0.0)
    check_not_constructible_from(Dyadic,0.0)
    check_not_constructible_from(Rational,0.0)
    check_not_constructible_from(Real,0.0)

    check_constructible_from(Decimal,0.0)

    check_arithmetic(z,n,r=z,qr=q)
    check_arithmetic(w,n,r=w,qr=q)
    check_arithmetic(q,n,q)
    check_arithmetic(r,n,r)

    check_arithmetic(z,z,r=z,qr=q)
    check_arithmetic(z,w,r=w,qr=q)
    check_arithmetic(z,q,q)
    check_arithmetic(z,r,r)
    check_arithmetic(w,w,r=w,qr=q)
    check_arithmetic(w,q,q)
    check_arithmetic(w,r,r)
    check_arithmetic(q,q,q)
    check_arithmetic(q,r,r)
    check_arithmetic(r,r,r)

    # Positive exact numeric results must be registered Python types.
    assert(type(sqr(w))==DyadicPositive)
    assert(type(sqr(q))==RationalPositive)


def check_rounded(x):
    add(up,x,x); add(down,x,x); add(near,x,x);
    sub(up,x,x); sub(down,x,x); sub(near,x,x);
    mul(up,x,x); mul(down,x,x); mul(near,x,x);
    div(up,x,x); div(down,x,x); div(near,x,x);

    nul(up,x); nul(down,x); nul(near,x);
    pos(up,x); pos(down,x); pos(near,x);
    neg(up,x); neg(down,x); neg(near,x);
    hlf(up,x); hlf(down,x); hlf(near,x);
    sqr(up,x); sqr(down,x); sqr(near,x);
    rec(up,x); rec(down,x); rec(near,x);
    fma(up,x,x,x); fma(down,x,x,x); fma(near,x,x,x);
    pow(up,x,1); pow(down,x,1); pow(near,x,1);
    sqrt(up,x); sqrt(down,x); sqrt(near,x);
    exp(up,x); exp(down,x); exp(near,x);
    log(up,x); log(down,x); log(near,x);
    sin(up,x); sin(down,x); sin(near,x);
    cos(up,x); cos(down,x); cos(near,x);
    tan(up,x); tan(down,x); tan(near,x);
    atan(up,x); atan(down,x); atan(near,x);

    nul(x); pos(x); neg(x); hlf(x);
    abs(x); max(x,x); min(x,x);
    x==x; x!=x; x< x; x> x; x<=x; x>=x;


def test_rounded():
    w=Dyadic(3,1); q=Rational(1,3);
    dp=DoublePrecision(); RoundedFloatDP(w,dp); RoundedFloatDP(q,dp); 
    mp=MultiplePrecision(128); RoundedFloatMP(w,mp); RoundedFloatMP(q,mp); 
    dp=DoublePrecision(); FloatDP(w,dp); FloatDP(q,up,dp); FloatDP.eps(dp);
    check_rounded(FloatDP(w,dp))
    check_rounded(FloatMP(w,mp))


def test_concrete():
    n=2
    d=2.125
    xd=exact(d)
    z=Integer(3)
    w=Dyadic(9,2)
    q=Rational(9,4)
    r=Real(q)

    dp=DoublePrecision()
    ax=FloatDPApproximation(2.25,dp)
    bx=FloatDPBounds(dp)
    bx=FloatDPBounds(5,dp)
    bx=FloatDPBounds(ExactDouble(2.25),dp)
    bx=FloatDPBounds(exact(2.25),dp)
    bx=FloatDPBounds(exact(2.00),exact(2.25),dp)
#    bx=FloatDPBounds({exact(2.00):exact(2.25)},dp)

    vy=ValidatedNumber(0)
    uy=ValidatedUpperNumber(0)
    ly=ValidatedLowerNumber(0)
    ay=ApproximateNumber(0)

    ax=FloatDPApproximation(xd,dp)
    lx=FloatDPLowerBound(xd,dp)
    ux=FloatDPUpperBound(xd,dp)
    bx=FloatDPBounds(xd,dp)
    mx=FloatDPBall(xd,dp)
    vx=FloatDP(xd,dp)

    check_elementary(vx,r=bx,xr=vx)
    check_elementary(mx,r=mx)
    check_elementary(bx,r=bx)
    check_directed_elementary(ux,r=ux)
    check_directed_elementary(lx,r=lx)
    check_elementary(ax,r=ax)

    check_arithmetic(mx,bx,r=bx)
    check_arithmetic(bx,mx,r=bx)

    check_arithmetic(vx,ax,r=ax)
    check_arithmetic(ax,vx,r=ax)
    check_arithmetic(mx,ax,r=ax)
    check_arithmetic(ax,mx,r=ax)
    check_directed_arithmetic(bx,ux,r=ux)
    check_directed_arithmetic(ux,bx,r=ux)
    check_directed_arithmetic(bx,lx,r=lx)
    check_directed_arithmetic(lx,bx,r=lx)
    check_arithmetic(bx,ax,r=ax)
    check_arithmetic(ax,bx,r=ax)


    check_arithmetic(vx,n,r=bx,xr=vx)
    check_arithmetic(vx,w,r=bx,xr=vx)
    check_arithmetic(mx,n,r=mx)
    check_arithmetic(mx,w,r=mx)
    check_arithmetic(mx,vy,r=mx)
    check_arithmetic(bx,n,r=bx,xr=bx)
    check_arithmetic(bx,vy,r=bx)
    check_directed_arithmetic(ux,uy,r=ux)
    check_directed_arithmetic(lx,ly,r=lx)
    check_arithmetic(ax,n,r=ax)
    check_arithmetic(ax,d,r=ax)
    check_arithmetic(ax,vy,r=ax)
    check_arithmetic(ax,ay,r=ax)



def test_ball_string_is_utf8():
    mp = MultiplePrecision(128)
    ball = FloatMPBall("1.0", "0.1", mp)
    assert "±" in str(ball)


def test_activation_bindings():
    # Test native types, directed rounding and independent dyadic brackets.
    for raw, bounds, approximation, ball, lower_bound, upper_bound, rounded, pr in (
        (FloatDP, FloatDPBounds, FloatDPApproximation, FloatDPBall,
         FloatDPLowerBound, FloatDPUpperBound, RoundedFloatDP, DoublePrecision()),
        (FloatMP, FloatMPBounds, FloatMPApproximation, FloatMPBall,
         FloatMPLowerBound, FloatMPUpperBound, RoundedFloatMP, MultiplePrecision(128)),
    ):
        left = raw(exact(-0.5), pr)
        right = raw(exact(0.5), pr)
        zero = raw(0, pr)
        interval = bounds(left, right)
        for activation, lower, upper in (
            (tanh, 0.4375, 0.5),
            (sigmoid, 0.5, 0.75),
            (softplus, 0.875, 1.0),
        ):
            enclosure = activation(interval)
            assert type(enclosure) is bounds
            if raw is FloatMP:
                assert enclosure.precision().bits() == 128
            assert enclosure.lower().raw() == activation(down, left)
            assert enclosure.upper().raw() == activation(up, right)

            down_value = activation(down, right)
            up_value = activation(up, right)
            nearest = activation(near, right)
            assert type(down_value) is raw
            assert type(up_value) is raw
            assert type(nearest) is raw
            assert raw(exact(lower), pr) < down_value <= nearest <= up_value < raw(exact(upper), pr)

            point = activation(right)
            assert type(point) is bounds
            assert point.lower().raw() == down_value
            assert point.upper().raw() == up_value
            approx_value = activation(approximation(exact(0.5), pr))
            assert type(approx_value) is approximation
            assert raw(exact(lower), pr) < approx_value.raw() < raw(exact(upper), pr)

        for rnd in (down, near, up):
            assert tanh(rnd, zero) == zero
            assert sigmoid(rnd, zero) == raw(exact(0.5), pr)

        for activation in (tanh, sigmoid, softplus):
            assert type(activation(rounded(exact(0.5), pr))) is rounded
            lower_result = activation(lower_bound(exact(-0.5), pr))
            upper_result = activation(upper_bound(exact(0.5), pr))
            assert type(lower_result) is lower_bound
            assert type(upper_result) is upper_bound
            assert lower_result.raw() == activation(down, left)
            assert upper_result.raw() == activation(up, right)

            uncertain_ball = ball(zero, right)
            ball_result = activation(uncertain_ball)
            assert type(ball_result) is ball
            assert ball_result.lower().raw() <= activation(down, left)
            assert ball_result.upper().raw() >= activation(up, right)

            for number_type, value in (
                (ValidatedNumber, interval),
                (ApproximateNumber, approximation(exact(0.5), pr)),
                (ValidatedLowerNumber, lower_bound(exact(-0.5), pr)),
                (ValidatedUpperNumber, upper_bound(exact(0.5), pr)),
            ):
                generic_result = activation(number_type(value))
                assert type(generic_result) is number_type
                result = generic_result.get(pr)
                direct_result = activation(value)
                assert type(result) is type(direct_result)
                if number_type is ValidatedNumber:
                    assert result.lower().raw() == direct_result.lower().raw()
                    assert result.upper().raw() == direct_result.upper().raw()
                else:
                    assert result.raw() == direct_result.raw()

            for number_type in (Real, EffectiveNumber, ValidatedNumber):
                result = activation(number_type(Real(exact(0.5))))
                assert type(result) is number_type
                actual = result.get(pr)
                assert actual.lower().raw() == activation(down, right)
                assert actual.upper().raw() == activation(up, right)
        # The existing C++ bounds overload must preserve monotonicity on
        # the small uncertain interval used by Function's certified models.
        model_input = bounds(raw(exact(0.125), pr), raw(exact(0.375), pr))
        model_reference = tanh(model_input)
        assert model_reference.lower().raw() == tanh(down, model_input.lower().raw())
        assert model_reference.upper().raw() == tanh(up, model_input.upper().raw())

    for number_type in (Real, EffectiveNumber, ValidatedNumber, ApproximateNumber,
                        ValidatedLowerNumber, ValidatedUpperNumber):
        for activation in (tanh, sigmoid, softplus):
            assert type(activation(number_type(0))) is number_type

    mp = MultiplePrecision(128)
    dp = DoublePrecision()
    mixed_ball = FloatMPDPBall(FloatMP(0, mp), FloatDP(exact(0.5), dp))
    for activation in (tanh, sigmoid, softplus):
        result = activation(mixed_ball)
        assert type(result) is FloatMPDPBall
        assert result.precision().bits() == 128
        assert type(result.error_precision()) is DoublePrecision
        assert result.lower().raw() <= activation(down, FloatMP(exact(-0.5), mp))
        assert result.upper().raw() >= activation(up, FloatMP(exact(0.5), mp))
