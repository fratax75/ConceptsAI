/// \file test_Concept.cpp
/// \brief The test of the class Concept: the generator, its kind, the bracket of two concepts, and the implementation of a
/// generator on a family of functions (Olver §1.3: the generator of a flow, the linear vector field and its matrix).
///
/// It needs the classes PolynomialOperator and Concept, and libtorch for the implementation.
#include <cmath>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "conceptsai/Concept.hpp"

using conceptsai::Concept;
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
    const Concept J = Concept::turn(), Sx = Concept::shift(0, 2), Sy = Concept::shift(1, 2);
    const Concept D(X * Px + Y * Py);
    t::same("the generator of the turn (Olver p. 29: -y d/dx + x d/dy)", J.op().str(), "x p_y - y p_x");
    t::same("the generator of the shift along x", Sx.op().str(), "p_x");
    t::equal("the turn is unitary", J.kind() == Concept::Kind::unitary, 1);
    t::equal("the shift is unitary", Sx.kind() == Concept::Kind::unitary, 1);
    t::equal("the dilation is invertible", D.kind() == Concept::Kind::invertible, 1);
    t::near("|[J, S_x] + S_y| (the bracket, on the generators)", distance(commutator(J, Sx).op(), -Sy.op()), 0, 0);
    t::near("|[J, S_y] - S_x|", distance(commutator(J, Sy).op(), Sx.op()), 0, 0);
    t::near("|[S_x, S_y]|", commutator(Sx, Sy).op().largest(), 0, 0);

    // ------------------------------------------------------------ 2. the implementation on a family
    t::section("2. the implementation Q_mat of a generator on a family it carries into itself (the linear vector field of Olver p. 29 read backwards)");
    const torch::Tensor Q_mat = J.implementation({X, Y});
    t::equal("the turn on {x, y}: Q_mat is 2 x 2", static_cast<int>(Q_mat.size(0) * Q_mat.size(1)), 4);
    t::near("Q_mat_01 = 1 (J y = x)", Q_mat.index({0, 1}).item<real>(), 1, 1e-15);
    t::near("Q_mat_10 = -1 (J x = -y)", Q_mat.index({1, 0}).item<real>(), -1, 1e-15);
    t::near("Q_mat_00 = 0", Q_mat.index({0, 0}).item<real>(), 0, 1e-15);
    t::near("Q_mat_11 = 0", Q_mat.index({1, 1}).item<real>(), 0, 1e-15);
    const torch::Tensor Dq = D.implementation({X * X, X * Y, Y * Y});
    t::near("the dilation on the quadratics: 2 times the identity, |Q_mat - 2 I|", (Dq - 2 * torch::eye(3)).abs().max().item<real>(), 0, 1e-15);
    const torch::Tensor Sq = Sx.implementation({ONE, X, X * X});
    t::near("the shift on {1, x, x^2}: nilpotent, Q_mat^3 = 0", Sq.matmul(Sq).matmul(Sq).abs().max().item<real>(), 0, 1e-15);
    t::near("and Q_mat_01 = 1 (p_x x = 1)", Sq.index({0, 1}).item<real>(), 1, 1e-15);
    t::near("the turn on the whole sector of angular frequency one, {x, y, r^2 x, r^2 y}: Q_mat^2 = -1",
            (J.implementation({X, Y, (X * X + Y * Y) * X, (X * X + Y * Y) * Y}).matrix_power(2) + torch::eye(4)).abs().max().item<real>(), 0, 1e-12);
    bool thrown = false;
    try { J.implementation({X}); } catch (const std::invalid_argument&) { thrown = true; }
    t::equal("the turn does not carry {x} alone into itself: implementation() throws", thrown, 1);
    thrown = false;
    try { J.implementation({Px}); } catch (const std::invalid_argument&) { thrown = true; }
    t::equal("a family must be functions: an operator with p is refused", thrown, 1);

    return t::summary();
}
