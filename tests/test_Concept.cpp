/// \file test_Concept.cpp
/// \brief The test of the class Concept: the generator, its implementation on a family of functions, the law found from it and
/// normalised with its unit, the roots, the kinds, and the bracket (`docs/theory/generators_and_laws.md`; `polynomial_concepts.md`,
/// section 3; the sine of Eq. (6) of the manuscript).
///
/// It needs the classes PolynomialOperator and Concept, and libtorch for the roots of a law.
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "conceptsai/Concept.hpp"

using conceptsai::Concept;
using conceptsai::Matrix;
using conceptsai::PolynomialOperator;
using conceptsai::commutator;
using conceptsai::distance;
using conceptsai::real;
namespace t = conceptsai::test;

/// Runs the checks. \return the number of failed checks.
int main() {
    using P = PolynomialOperator;
    const P X = P::x(0, 2), Y = P::x(1, 2), Px = P::p(0, 2), Py = P::p(1, 2), ONE = P::one(2);

    // ------------------------------------------------------------ 1. the generator and the kinds
    t::section("1. a concept holds its generator Q_op; the kinds by the adjoint; the bracket of two concepts is a concept");
    Concept J = Concept::turn(), Sx = Concept::shift(0, 2), Sy = Concept::shift(1, 2);
    Concept D(X * Px + Y * Py);
    t::same("the generator of the turn", J.op().str(), "x p_y - y p_x");
    t::same("the generator of the shift along x", Sx.op().str(), "p_x");
    t::equal("the turn is unitary", J.kind() == Concept::Kind::unitary, 1);
    t::equal("the shift is unitary", Sx.kind() == Concept::Kind::unitary, 1);
    t::equal("the dilation is invertible", D.kind() == Concept::Kind::invertible, 1);
    t::near("|[J, S_x] + S_y| (the bracket, on the generators)", distance(commutator(J, Sx).op(), -Sy.op()), 0, 0);
    t::equal("no law before set_law: has_law() is false", J.has_law(), 0);
    bool thrown = false;
    try { J.law(); } catch (const std::logic_error&) { thrown = true; }
    t::equal("law() before set_law throws", thrown, 1);

    // ------------------------------------------------------------ 2. the implementation on a family
    t::section("2. the implementation Q_mat of the turn on {x, y}: J x = -y, J y = x");
    const Matrix M = J.implementation({X, Y});
    t::near("M_01 = 1", M[0][1], 1, 0);
    t::near("M_10 = -1", M[1][0], -1, 0);
    t::near("M_00 = 0", M[0][0], 0, 0);
    t::near("M_11 = 0", M[1][1], 0, 0);
    thrown = false;
    try { J.implementation({X}); } catch (const std::invalid_argument&) { thrown = true; }
    t::equal("the turn does not carry {x} alone into itself: implementation() throws", thrown, 1);

    // ------------------------------------------------------------ 3. the law from a family, normalised, with its unit and its roots
    t::section("3. the law Q_law = m(Q_op) from a family: the turn on {x, y} gives J^2 + 1, unit 1, roots +-i");
    J.set_law({X, Y});
    t::equal("has_law() after set_law", J.has_law(), 1);
    t::near("|law - (J^2 + 1)|", distance(J.law(), J.op() * J.op() + 1), 0, 1e-12);
    t::near("unit", J.unit(), 1, 0);
    t::equal("two roots", static_cast<int>(J.roots().size()), 2);
    t::near("|roots| = 1", std::abs(J.roots()[0]), 1, 1e-12);
    t::near("the roots are imaginary: Re = 0", J.roots()[0].real(), 0, 1e-12);
    t::near("the annihilator is the law itself when the unit is 1", distance(J.annihilator(), J.law()), 0, 1e-12);
    for (const P& f : {X, Y}) t::near("the law annihilates the family: |(J^2 + 1) f|", J.law().apply(f).largest(), 0, 1e-12);
    t::near("the same law on the whole sector of angular frequency one, {x, y, r^2 x, r^2 y}",
            (J.set_law({X, Y, (X * X + Y * Y) * X, (X * X + Y * Y) * Y}), distance(J.law(), J.op() * J.op() + 1)), 0, 1e-12);
    J.set_law({X * X, X * Y, Y * Y});
    t::near("on the quadratics, sectors 0 and 2: the law normalised is J (J^2 + 1)", distance(J.law(), J.op() * (J.op() * J.op() + 1)), 0, 1e-12);
    t::near("and the unit is 2", J.unit(), 2, 1e-12);
    t::near("the annihilator, J (J^2 + 4), annihilates x^2", J.annihilator().apply(X * X).largest(), 0, 1e-12);
    t::equal("three roots", static_cast<int>(J.roots().size()), 3);
    J.set_law({X, Y, X * X, X * Y, Y * Y});
    t::near("on {x, y} and the quadratics, sectors 0, 1, 2: the law J (J^2 + 1)(J^2 + 4), unit 1 (the ratio of the roots stays)",
            distance(J.law(), J.op() * (J.op() * J.op() + 1) * (J.op() * J.op() + 4)), 0, 1e-12);
    t::near("unit 1", J.unit(), 1, 1e-12);
    D.set_law({X * X, X * Y, Y * Y});
    t::near("the dilation on the quadratics: law D - 1, unit 2 (the degree)", distance(D.law(), D.op() - 1), 0, 1e-12);
    t::near("unit 2", D.unit(), 2, 1e-12);
    Concept Sh = Concept::shift(0, 1);
    const P x1 = P::x(0, 1), one1 = P::one(1);
    Sh.set_law({one1, x1, x1 * x1});
    t::near("the shift on {1, x, x^2}: the law p^3 (every root zero), unit 1", distance(Sh.law(), pow(Sh.op(), 3)), 0, 1e-12);
    t::near("unit 1 when every root is zero", Sh.unit(), 1, 0);

    // ------------------------------------------------------------ 4. the law from a matrix: the sine of Eq. (6)
    t::section("4. the sine of Eq. (6): the shift p with the matrix on (F, F'), rows (0, 1) and (-omega^2, 0), omega = 1.3");
    const real omega = 1.3;
    Concept sine = Concept::shift(0, 1);
    sine.set_law(Matrix{{0, 1}, {-omega * omega, 0}});
    t::near("the law normalised is p^2 + 1", distance(sine.law(), P::p() * P::p() + 1), 0, 1e-12);
    t::near("the unit is omega", sine.unit(), omega, 1e-12);
    t::near("the annihilator is p^2 + omega^2", distance(sine.annihilator(), P::p() * P::p() + omega * omega), 0, 1e-12);
    t::same("the annihilator as text", sine.annihilator().str(), (P::p() * P::p() + omega * omega).str());
    t::near("the roots are +-i: |Im| = 1", std::abs(sine.roots()[0].imag()), 1, 1e-12);
    // on two values a step h apart the step e^{hp} is the matrix with rows (2 cos(omega h), -1) and (1, 0), the next value from
    // the last two (Section 3.1); its generator is the logarithm over h: with c = cos(omega h), s = sin(omega h),
    // (1/h) log M = omega K, K = (M - c 1) / s, K^2 = -1. Another implementation of the same generator: the same law and unit.
    const real h = 0.7, c = std::cos(omega * h), sn = std::sin(omega * h);
    Concept sine2 = Concept::shift(0, 1);
    sine2.set_law(Matrix{{omega * c / sn, -omega / sn}, {omega / sn, -omega * c / sn}});
    t::near("another implementation, the same law p^2 + 1", distance(sine2.law(), P::p() * P::p() + 1), 0, 1e-12);
    t::near("and the same unit omega", sine2.unit(), omega, 1e-12);

    // ------------------------------------------------------------ 5. the law on the coordinates
    t::section("5. set_law() with no family: the coordinates {1, x, y} as the family, for an affine generator");
    Concept J2 = Concept::turn();
    J2.set_law();
    t::near("the turn on {1, x, y}: J (J^2 + 1), the constant 1 being the root zero", distance(J2.law(), J2.op() * (J2.op() * J2.op() + 1)), 0, 1e-12);
    Concept blur(Px * Px + Py * Py);
    thrown = false;
    try { blur.set_law(); } catch (const std::invalid_argument&) { thrown = true; }
    t::equal("the blur is not affine: set_law() throws", thrown, 1);

    return t::summary();
}
