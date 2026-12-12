/// \file test_Concept.cpp
/// \brief The test of the class Concept: the rule of the product, the concepts of the plane, the sine, the degree,
/// the kinds, and the two orders of writing (the examples of `polynomial_concepts.md`, sections 1, 4, 6 and 8c).
///
/// Every number here is exact or a rounding: the tables of the examples have integer coefficients, and a difference
/// of tables is checked to be zero. It needs the class Concept and nothing else (no libtorch).
#include <cmath>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "conceptsai/Concept.hpp"

using conceptsai::Concept;
using conceptsai::Monomial;
using conceptsai::Table;
using conceptsai::commutator;
using conceptsai::distance;
using conceptsai::real;
namespace t = conceptsai::test;

/// Runs the checks. \return the number of failed checks.
int main() {
    // ------------------------------------------------------------ 1. the rule of the product, on one coordinate
    t::section("1. the algebra of x and p on tables ([p, x] = 1)");
    const Concept X = Concept::x(), P = Concept::p(), ONE = Concept::one();
    t::same("[p, x]", commutator(P, X).str(), "1");
    t::same("[p^2, x^2]", commutator(P * P, X * X).str(), "4 x p + 2");
    t::same("[p^3, x^3]", commutator(P * P * P, X * X * X).str(), "9 x^2 p^2 + 18 x p + 6");
    t::near("|[p^2, x^2] - (4 x p + 2)|", distance(commutator(P * P, X * X), 4 * X * P + 2), 0, 0);
    t::near("|[p^3, x^3] - (9 x^2 p^2 + 18 x p + 6)|", distance(commutator(pow(P, 3), pow(X, 3)), 9 * X * X * P * P + 18 * X * P + 6), 0, 0);
    t::near("|p x - (x p + 1)|", distance(P * X, X * P + 1), 0, 0);
    t::same("(x p)(x p)", (X * P * X * P).str(), "x^2 p^2 + x p");
    t::equal("terms of [p^3, x^3]", commutator(pow(P, 3), pow(X, 3)).terms(), 3);
    t::equal("degree of [p^3, x^3]", commutator(pow(P, 3), pow(X, 3)).degree(), 4);

    // ------------------------------------------------------------ 2. the concepts of the plane
    t::section("2. the motions of the plane: J = x p_y - y p_x, p_x, p_y, the dilation and the blur");
    const Concept J = Concept::turn(), Px = Concept::shift(0, 2), Py = Concept::shift(1, 2);
    const Concept D = Concept::dilation(), Blur = Concept::blur();
    t::same("J", J.str(), "x p_y - y p_x");
    t::same("dilation", D.str(), "x p_x + y p_y");
    t::same("blur", Blur.str(), "p_x^2 + p_y^2");
    t::near("|[J, p_x] + p_y|  (the turn carries one shift into the other)", distance(commutator(J, Px), -Py), 0, 0);
    t::near("|[J, p_y] - p_x|", distance(commutator(J, Py), Px), 0, 0);
    t::near("|[p_x, p_y]|      (the shifts commute)", commutator(Px, Py).largest(), 0, 0);
    t::near("|[p_x^2 + p_y^2, J]|  (the invariant of the motions)", commutator(Blur, J).largest(), 0, 0);
    t::near("|[D, J]|          (dilation and turn commute)", commutator(D, J).largest(), 0, 0);
    t::near("|[D, p_x] + p_x|  (the dilation scales a shift)", distance(commutator(D, Px), -Px), 0, 0);
    t::near("|[D, blur] + 2 blur|", distance(commutator(D, Blur), -2 * Blur), 0, 0);

    // ------------------------------------------------------------ 3. the sine: p^2 + omega^2 on the series of cos and sin
    t::section("3. the sine of Eq. (6): (p^2 + omega^2) on the series of cos(omega x), omega = 1.3");
    const real omega = 1.3;
    const int K = 10;  // the series up to x^(2K+1)
    Concept cosine(1), sine(1), other(1);
    auto factorial = [](int m) { real f = 1; for (int i = 2; i <= m; ++i) f *= i; return f; };
    for (int k = 0; k <= K; ++k) {
        const real sign = (k % 2 == 0) ? 1 : -1;
        cosine.add(Monomial{{2 * k}, {0}}, sign * std::pow(omega, 2 * k) / factorial(2 * k));
        sine.add(Monomial{{2 * k + 1}, {0}}, sign * std::pow(omega, 2 * k + 1) / factorial(2 * k + 1));
        other.add(Monomial{{2 * k}, {0}}, sign * std::pow(1.1 * omega, 2 * k) / factorial(2 * k));
    }
    const Concept S = Concept::sine(omega);
    t::same("the concept", S.str(), "p^2 + 1.69");
    auto below_top = [](const Concept& A, int top) {  // the largest coefficient of degree below `top`
        real l = 0;
        for (const auto& [m, c] : A.table()) if (m.degree() < top) l = std::max(l, std::fabs(c));
        return l;
    };
    t::below("|(p^2 + omega^2) cos| below the cut of the series", below_top(S.act(cosine), 2 * K), 1e-15);
    t::below("|(p^2 + omega^2) sin| below the cut of the series", below_top(S.act(sine), 2 * K + 1), 1e-15);
    // (p^2 + omega^2) cos(1.1 omega x) = -0.21 omega^2 cos(1.1 omega x): its largest coefficient is that of x^2
    t::near("|(p^2 + omega^2) cos(1.1 omega x)| below the cut (not in the kernel)", below_top(S.act(other), 2 * K),
            0.21 * omega * omega * std::pow(1.1 * omega, 2) / 2, 1e-12);
    t::same("p acting on x^3", P.act(pow(X, 3)).str(), "3 x^2");
    t::same("(x p) acting on x^3", (X * P).act(pow(X, 3)).str(), "3 x^3");

    // ------------------------------------------------------------ 4. degree: two closes, three does not
    t::section("4. degree: up to two closes under the commutator, three does not");
    const std::vector<Concept> quad = {ONE, X, P, X * X, X * P, P * P};
    int largest_degree = 0;
    for (const Concept& A : quad)
        for (const Concept& B : quad) largest_degree = std::max(largest_degree, commutator(A, B).degree());
    t::equal("largest degree among the commutators of 1, x, p, x^2, xp, p^2", largest_degree, 2);
    t::same("[p^2, xp]", commutator(P * P, X * P).str(), "2 p^2");
    t::same("[x^2, xp]", commutator(X * X, X * P).str(), "-2 x^2");
    const Concept P2 = P * P, X3 = pow(X, 3);
    const Concept c1 = commutator(P2, X3), c2 = commutator(X3, c1), c3 = commutator(P2, c2), c4 = commutator(X3, c3);
    t::same("[p^2, x^3]", c1.str(), "6 x^2 p + 6 x");
    t::same("[x^3, [p^2, x^3]]", c2.str(), "-18 x^4");
    t::equal("degrees of the chain: 3", c1.degree(), 3);
    t::equal("degrees of the chain: 4", c2.degree(), 4);
    t::equal("degrees of the chain: 4", c3.degree(), 4);
    t::equal("degrees of the chain: 5", c4.degree(), 5);

    // ------------------------------------------------------------ 5. the adjoint and the kinds
    t::section("5. the adjoint (x^+ = x, p^+ = -p) and the kinds of concept");
    t::same("(x p)^+", (X * P).adjoint().str(), "-x p - 1");
    t::same("(p^2)^+", (P * P).adjoint().str(), "p^2");
    t::equal("p_x is unitary", Px.is_unitary(), 1);
    t::equal("J is unitary", J.is_unitary(), 1);
    t::equal("the dilation is not unitary", D.is_unitary(), 0);
    t::same("the adjoint of the dilation, D^+ = -D - 2", D.adjoint().str(), "-x p_x - y p_y - 2");
    t::equal("D + 1 is unitary (the dilation with its half for each coordinate)", (D + 1).is_unitary(), 1);
    t::equal("the blur is self-adjoint", Blur.is_selfadjoint(), 1);
    t::equal("p^2 + omega^2 is self-adjoint", S.is_selfadjoint(), 1);
    t::equal("kind of J is unitary", J.kind() == Concept::Kind::unitary, 1);
    t::equal("kind of the dilation is invertible", D.kind() == Concept::Kind::invertible, 1);
    t::equal("kind of 1 is selection", ONE.kind() == Concept::Kind::selection, 1);
    const Concept A = X * X * P + 2 * P, B = X * P * P - X;
    t::near("|(AB)^+ - B^+ A^+|  (the adjoint reverses a product)", distance((A * B).adjoint(), B.adjoint() * A.adjoint()), 0, 0);
    t::near("|(A^+)^+ - A|", distance(A.adjoint().adjoint(), A), 0, 0);

    // ------------------------------------------------------------ 6. the two orders of writing (G9 of section 8c)
    t::section("6. one concept, two sentences: x to the left (X) and p to the left (P), from [p, x] = 1 alone");
    struct Row { const char* name; Concept inX; Table inP; };
    const std::vector<Row> rows = {
        {"x p", X * P, {{Monomial{{1}, {1}}, 1}, {Monomial{{0}, {0}}, -1}}},
        {"x^2 p^2", X * X * P * P, {{Monomial{{2}, {2}}, 1}, {Monomial{{1}, {1}}, -4}, {Monomial{{0}, {0}}, 2}}},
        {"(x p)(x p)", X * P * X * P, {{Monomial{{2}, {2}}, 1}, {Monomial{{1}, {1}}, -3}, {Monomial{{0}, {0}}, 1}}},
        {"p^2 + x^2", P * P + X * X, {{Monomial{{0}, {2}}, 1}, {Monomial{{2}, {0}}, 1}}},
        {"[p^3, x^3]", commutator(pow(P, 3), pow(X, 3)), {{Monomial{{2}, {2}}, 9}, {Monomial{{1}, {1}}, -18}, {Monomial{{0}, {0}}, 6}}},
    };
    for (const Row& r : rows) {
        // the two tables are compared as tables: wrapped in a Concept only for the difference of their coefficients
        t::near(std::string("|P form of ") + r.name + " - expected|", distance(Concept(1, r.inX.p_left()), Concept(1, r.inP)), 0, 0);
        t::near(std::string("|back from P form of ") + r.name + " - original|", distance(Concept::from_p_left(1, r.inX.p_left()), r.inX), 0, 0);
    }
    t::near("|P form of J - J| (different coordinates commute)", distance(Concept(2, J.p_left()), J), 0, 0);

    // ------------------------------------------------------------ 7. generator, law, implementation (generators_and_laws.md)
    t::section("7. one concept, three objects: the generator Q_op, its implementation Q_mat on a family, and its law Q_law = m(Q_op)");
    t::equal("the turn is a generator", J.is_generator(), 1);
    t::equal("the dilation is a generator", D.is_generator(), 1);
    t::equal("p^2 + omega^2 is not a generator (a law)", S.is_generator(), 0);
    t::equal("the blur is not a generator", Blur.is_generator(), 0);
    const Concept Xp = Concept::x(0, 2), Yp = Concept::x(1, 2);
    const conceptsai::Matrix Mturn = J.implementation({Xp, Yp});
    t::near("turn on {x, y}: M_01 = 1 (J y = x)", Mturn[0][1], 1, 0);
    t::near("turn on {x, y}: M_10 = -1 (J x = -y)", Mturn[1][0], -1, 0);
    t::near("turn on {x, y}: M_00 = 0", Mturn[0][0], 0, 0);
    t::near("|law of the turn on {x, y} - (J^2 + 1)|", distance(J.law({Xp, Yp}), J * J + 1), 0, 1e-12);
    t::near("|law of the turn on {x, y, r^2 x, r^2 y} - (J^2 + 1)| (the same sector, the same law)",
            distance(J.law({Xp, Yp, (Xp * Xp + Yp * Yp) * Xp, (Xp * Xp + Yp * Yp) * Yp}), J * J + 1), 0, 1e-12);
    t::near("|law of the turn on {x^2, x y, y^2} - J (J^2 + 4)| (sectors 0 and 2)", distance(J.law({Xp * Xp, Xp * Yp, Yp * Yp}), J * (J * J + 4)), 0, 1e-12);
    t::near("|law of the dilation on the quadratics - (D - 2)|", distance(D.law({Xp * Xp, Xp * Yp, Yp * Yp}), D - 2), 0, 1e-12);
    t::near("|law of the shift on {1, x, x^2} - p^3|", distance(P.law({ONE, X, X * X}), pow(P, 3)), 0, 1e-12);
    const conceptsai::Matrix Msine = {{0, 1}, {-omega * omega, 0}};   // omega as in section 2
    t::near("|law of the shift with the matrix of Eq. C-sine - sine(omega)|", distance(P.law(Msine), Concept::sine(omega)), 0, 1e-12);
    t::same("that law, as text", P.law(Msine).str(), Concept::sine(omega).str());
    // on two values a step h apart the step e^{hp} is the matrix with rows (2 cos(omega h), -1) and (1, 0), the next value from the
    // last two (Section 3.1); its generator is the logarithm over h: with c = cos(omega h), s = sin(omega h), (1/h) log M = omega K,
    // K = (M - c 1) / s, K^2 = -1. Another implementation of the same generator, and the same law.
    const real h = 0.7, c = std::cos(omega * h), sn = std::sin(omega * h);
    const conceptsai::Matrix Mstep = {{omega * c / sn, -omega / sn}, {omega / sn, -omega * c / sn}};
    t::near("|law of the shift with its matrix on two values a step h apart - sine(omega)| (the same law in another representation)",
            distance(P.law(Mstep), Concept::sine(omega)), 0, 1e-12);
    for (const Concept& f : {Xp, Yp}) t::near("the law annihilates the family: |(J^2 + 1) f|", J.law({Xp, Yp}).act(f).largest(), 0, 1e-12);
    bool thrown = false;
    try { J.implementation({Xp}); } catch (const std::invalid_argument&) { thrown = true; }
    t::equal("the turn does not carry {x} alone into itself: implementation() throws", thrown, 1);

    return t::summary();
}
