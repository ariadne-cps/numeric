/***************************************************************************
 *            operators.cpp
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

namespace Ariadne {
double add(double, double);
double sub(double, double);
double mul(double, double);
double div(double, double);
} // namespace Ariadne

#include "numeric/operators.hpp"

#include "foundation/logical.hpp"
#include "numeric/integer.hpp"
#include "numeric/operators.tpl.hpp"
#include "numeric/real.hpp"
#include "utility/standard.hpp"
#include "utility/string.hpp"

namespace Ariadne {

template<class OP, class... AS>
class Expression;

template<class Y>
class Expression<Sgn, Y> : public LogicalInterface {
    Y _y;

  public:
    Expression(Sgn, Y y) : _y(y) {}
    virtual LogicalInterface* _copy() const override;
    virtual OutputStream& _write(OutputStream& os) const override;
    virtual LogicalValue _check(Effort eff) const override;
};

template<class Y>
LogicalInterface* Expression<Sgn, Y>::_copy() const {
    return new Expression<Sgn, Y>(*this);
}
template<class Y>
OutputStream& Expression<Sgn, Y>::_write(OutputStream& os) const {
    return os << "sgn(" << _y << ")";
}
template<class Y>
LogicalValue Expression<Sgn, Y>::_check(Effort eff) const {
    return static_cast<LogicalValue>(check_sgn(_y, eff));
}
template class Expression<Sgn, Real>;

Kleenean Sgn::operator()(const Real& a) const {
    return Kleenean(LogicalHandle(std::make_shared<Expression<Sgn, Real>>(Sgn(), a)));
}

OutputStream& operator<<(OutputStream& os, const OperatorKind& knd) {
    switch (knd) {
        case OperatorKind::VARIABLE:
            return os << "VARIABLE";
        case OperatorKind::COORDINATE:
            return os << "COORDINATE";
        case OperatorKind::NULLARY:
            return os << "NULLARY";
        case OperatorKind::UNARY:
            return os << "UNARY";
        case OperatorKind::BINARY:
            return os << "BINARY";
        case OperatorKind::TERNARY:
            return os << "TERNARY";
        case OperatorKind::SCALAR:
            return os << "SCALAR";
        case OperatorKind::GRADED:
            return os << "GRADED";
        case OperatorKind::PREDICATE:
            return os << "PREDICATE";
        case OperatorKind::COMPARISON:
            return os << "COMPARISON";
        default:
            return os << "UNKNOWN";
    }
}

const char* name(const OperatorCode& op) {
    switch (op) {
        case OperatorCode::CNST:
            return "cnst";
            break;
        case OperatorCode::VAR:
            return "var";
            break;
        case OperatorCode::IND:
            return "ind";
            break;
        case OperatorCode::POS:
            return "pos";
            break;
        case OperatorCode::NEG:
            return "neg";
            break;
        case OperatorCode::REC:
            return "rec";
            break;
        case OperatorCode::ADD:
            return "add";
            break;
        case OperatorCode::SUB:
            return "sub";
            break;
        case OperatorCode::MUL:
            return "mul";
            break;
        case OperatorCode::DIV:
            return "div";
            break;
        case OperatorCode::FMA:
            return "fma";
            break;
        case OperatorCode::SADD:
            return "sadd";
            break;
        case OperatorCode::SSUB:
            return "ssub";
            break;
        case OperatorCode::SMUL:
            return "smul";
            break;
        case OperatorCode::SDIV:
            return "sdiv";
            break;
        case OperatorCode::SFMA:
            return "sfma";
            break;
        case OperatorCode::POW:
            return "pow";
            break;
        case OperatorCode::ROOT:
            return "root";
            break;
        case OperatorCode::NUL:
            return "nul";
            break;
        case OperatorCode::NOT:
            return "not";
            break;
        case OperatorCode::AND:
            return "and";
            break;
        case OperatorCode::OR:
            return "or";
            break;
        case OperatorCode::XOR:
            return "xor";
            break;
        case OperatorCode::IMPL:
            return "impl";
            break;
        case OperatorCode::ABS:
            return "abs";
            break;
        case OperatorCode::MAX:
            return "max";
            break;
        case OperatorCode::MIN:
            return "min";
            break;
        case OperatorCode::SQR:
            return "sqr";
            break;
        case OperatorCode::SQRT:
            return "sqrt";
            break;
        case OperatorCode::EXP:
            return "exp";
            break;
        case OperatorCode::LOG:
            return "log";
            break;
        case OperatorCode::SIN:
            return "sin";
            break;
        case OperatorCode::COS:
            return "cos";
            break;
        case OperatorCode::TAN:
            return "tan";
            break;
        case OperatorCode::TANH:
            return "tanh";
            break;
        case OperatorCode::SIGMOID:
            return "sigmoid";
            break;
        case OperatorCode::SOFTPLUS:
            return "softplus";
            break;
        case OperatorCode::ASIN:
            return "asin";
            break;
        case OperatorCode::ACOS:
            return "acos";
            break;
        case OperatorCode::ATAN:
            return "atan";
            break;
        case OperatorCode::ITOR:
            return "itor";
            break;
        case OperatorCode::GET:
            return "get";
            break;
        case OperatorCode::VEC:
            return "vec";
            break;
        case OperatorCode::PULL:
            return "pull";
            break;
        case OperatorCode::PUSH:
            return "push";
            break;
        case OperatorCode::SGN:
            return "sgn";
            break;
        case OperatorCode::EQ:
            return "eq";
            break;
        case OperatorCode::NEQ:
            return "neq";
            break;
        case OperatorCode::GEQ:
            return "geq";
            break;
        case OperatorCode::LEQ:
            return "leq";
            break;
        case OperatorCode::GT:
            return "gt";
            break;
        case OperatorCode::LT:
            return "lt";
            break;
        case OperatorCode::SUBS:
            return "subs";
            break;
        case OperatorCode::DISJ:
            return "disj";
            break;
        case OperatorCode::HLF:
            return "hlf";
            break;
        default:
            return "UNKNOWN";
    }
}

const char* symbol(const OperatorCode& op) {
    switch (op) {
        case OperatorCode::POS:
            return "+";
            break;
        case OperatorCode::NEG:
            return "-";
            break;
        case OperatorCode::ADD:
            return "+";
            break;
        case OperatorCode::SUB:
            return "-";
            break;
        case OperatorCode::MUL:
            return "*";
            break;
        case OperatorCode::DIV:
            return "/";
            break;
        case OperatorCode::POW:
            return "^";
            break;
        case OperatorCode::SADD:
            return "+";
            break;
        case OperatorCode::SMUL:
            return "*";
            break;
        case OperatorCode::NOT:
            return "!";
            break;
        case OperatorCode::AND:
            return "&";
            break;
        case OperatorCode::OR:
            return "|";
            break;
        case OperatorCode::EQ:
            return "==";
            break;
        case OperatorCode::NEQ:
            return "!=";
            break;
        case OperatorCode::LEQ:
            return "<=";
            break;
        case OperatorCode::GEQ:
            return ">=";
            break;
        case OperatorCode::LT:
            return "<";
            break;
        case OperatorCode::GT:
            return ">";
            break;
        default:
            return "???";
    }
}

OutputStream& operator<<(OutputStream& os, const OperatorCode& op) {
    return os << name(op);
}

OperatorKind kind(OperatorCode op) {
    switch (op) {
        case OperatorCode::CNST:
            return OperatorKind::NULLARY;
        case OperatorCode::IND:
            return OperatorKind::COORDINATE;
        case OperatorCode::VAR:
            return OperatorKind::VARIABLE;
        case OperatorCode::GET:
            return OperatorKind::COORDINATE;
        case OperatorCode::VEC:
            return OperatorKind::NULLARY;
        case OperatorCode::ADD:
        case OperatorCode::SUB:
        case OperatorCode::MUL:
        case OperatorCode::DIV:
        case OperatorCode::MAX:
        case OperatorCode::MIN:
        case OperatorCode::AND:
        case OperatorCode::OR:
        case OperatorCode::XOR:
        case OperatorCode::IMPL:
            return OperatorKind::BINARY;
        case OperatorCode::FMA:
            return OperatorKind::TERNARY;
        case OperatorCode::SADD:
        case OperatorCode::SSUB:
        case OperatorCode::SMUL:
        case OperatorCode::SDIV:
            return OperatorKind::SCALAR;
        case OperatorCode::NUL:
        case OperatorCode::POS:
        case OperatorCode::NEG:
        case OperatorCode::HLF:
        case OperatorCode::REC:
        case OperatorCode::SQR:
        case OperatorCode::SQRT:
        case OperatorCode::EXP:
        case OperatorCode::LOG:
        case OperatorCode::SIN:
        case OperatorCode::COS:
        case OperatorCode::TAN:
        case OperatorCode::TANH:
        case OperatorCode::SIGMOID:
        case OperatorCode::SOFTPLUS:
        case OperatorCode::ASIN:
        case OperatorCode::ACOS:
        case OperatorCode::ATAN:
        case OperatorCode::ABS:
        case OperatorCode::ITOR:
        case OperatorCode::NOT:
            return OperatorKind::UNARY;
        case OperatorCode::POW:
        case OperatorCode::ROOT:
            return OperatorKind::GRADED;
        case OperatorCode::SGN:
        case OperatorCode::SUBS:
        case OperatorCode::DISJ:
            return OperatorKind::PREDICATE;
        case OperatorCode::EQ:
        case OperatorCode::NEQ:
        case OperatorCode::LEQ:
        case OperatorCode::GEQ:
        case OperatorCode::LT:
        case OperatorCode::GT:
            return OperatorKind::COMPARISON;
        default:
            ARIADNE_FAIL_MSG("Cannot deduce kind of operator " << op);
    }
}

OperatorKind get_kind(OperatorCode op) {
    return kind(op);
}

} // namespace Ariadne

