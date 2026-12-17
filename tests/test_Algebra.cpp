/// \file test_Algebra.cpp
/// \brief The test of the class Algebra on the small languages of `polynomial_concepts.md` §8a and §8c: G1 to G5, the
/// invariants of §8c (a), G8, G10 and G12, with the numbers of `check_grammar_maps.py` and `check_polynomial_concepts.py`.
#include <cmath>
#include <vector>

#include "check.hpp"
#include "conceptsai/Algebra.hpp"

using conceptsai::Algebra;
using conceptsai::Concept;
using conceptsai::PolynomialOperator;
using conceptsai::Monomial;
using conceptsai::commutator;
using conceptsai::distance;
using conceptsai::real;
namespace t = conceptsai::test;

/// The signs of Killing as text, `(+, -, 0)`.
static std::string signs(const Algebra& A) {
    const std::vector<int> s = A.signature();
    return "(" + std::to_string(s[0]) + ", " + std::to_string(s[1]) + ", " + std::to_string(s[2]) + ")";
}

/// The dimensions after each round as text.
static std::string list(const std::vector<int>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + std::to_string(v[i]);
    return s + "]";
}

/// Runs the checks. \return the number of failed checks.
int main() {
    using O = PolynomialOperator;
    const O X = O::x(), P = O::p(), ONE = O::one();
    const O Px = O::p(0, 2), Py = O::p(1, 2), J = Concept::turn().op();
    const O Xp = O::x(0, 2), Yp = O::x(1, 2), ONE2 = O::one(2);
    /// The letters of an algebra are concepts: a generator each.
    auto C = [](std::initializer_list<O> ops) { std::vector<Concept> out; for (const O& q : ops) out.emplace_back(q); return out; };

    // ------------------------------------------------------------ G1: a bag of words
    t::section("G1: p_x, p_y: everything commutes (a bag of words)");
    const Algebra G1(C({Px, Py}), {"p_x", "p_y"});
    t::same("the constants", G1.str(), "every commutator vanishes\n");
    t::equal("closes", G1.closes(), 1);
    t::equal("dimension", G1.dimension(), 2);
    t::same("signs of Killing", signs(G1), "(0, 0, 2)");
    t::equal("independent commutators", G1.commutators(), 0);
    t::equal("freedom (every linear map is a derivation of an abelian algebra)", G1.freedom(), 4);
    t::equal("the ideal of p_x has dimension", G1.ideal_dimension(0), 1);

    // ------------------------------------------------------------ G2: x, p, 1
    t::section("G2: x, p, 1: order matters by a number only ([p, x] = 1)");
    const Algebra G2(C({X, P, ONE}), {"x", "p", "1"});
    t::same("the constants", G2.str(), "[x, p] = -1\n");
    const auto f2 = G2.constants();
    t::near("f[p][x][1]", f2[1][0][2].item<real>(), 1, 1e-12);
    t::equal("closes", G2.closes(), 1);
    t::same("signs of Killing", signs(G2), "(0, 0, 3)");
    t::equal("independent commutators", G2.commutators(), 1);
    t::equal("freedom", G2.freedom(), 6);
    t::equal("the ideal of 1 has dimension (the letter 1 can be lost alone)", G2.ideal_dimension(2), 1);
    t::equal("the ideal of x has dimension (x goes with 1)", G2.ideal_dimension(0), 2);
    t::equal("invariants up to degree 2: the constants alone", static_cast<int>(G2.invariants(2).size()), 1);
    const Algebra G2_without_one(C({X, P}), {"x", "p"});
    real remainder = 0;
    G2_without_one.constants(&remainder);
    t::equal("x, p without 1 do not close", G2_without_one.closes(), 0);
    t::near("what the fit leaves over is the 1", remainder, 1, 1e-12);

    // ------------------------------------------------------------ G3: the motions of the plane
    t::section("G3: p_x, p_y, J: the motions of the plane");
    const Algebra G3(C({Px, Py, J}), {"p_x", "p_y", "J"});
    t::same("the constants", G3.str(), "[p_x, J] = p_y\n[p_y, J] = -p_x\n");
    const auto f3 = G3.constants();
    t::near("f[J][p_x][p_y] = -1", f3[2][0][1].item<real>(), -1, 1e-12);
    t::near("f[J][p_y][p_x] = 1", f3[2][1][0].item<real>(), 1, 1e-12);
    t::equal("closes", G3.closes(), 1);
    t::equal("dimension", G3.dimension(), 3);
    t::same("signs of Killing", signs(G3), "(0, 1, 2)");
    t::equal("independent commutators", G3.commutators(), 2);
    t::equal("freedom (axes, unit, centre: four numbers)", G3.freedom(), 4);
    t::equal("the ideal of p_x has dimension (the two shifts go together)", G3.ideal_dimension(0), 2);
    t::equal("the ideal of J has dimension (lose the turn, lose all)", G3.ideal_dimension(2), 3);
    const std::vector<O> inv3 = G3.invariants(2);
    t::equal("invariants up to degree 2: 1 and the blur", static_cast<int>(inv3.size()), 2);
    t::equal("p_x^2 + p_y^2 is invariant", G3.is_invariant(Px * Px + Py * Py), 1);
    t::equal("the dilation is not", G3.is_invariant(Xp * Px + Yp * Py), 0);
    t::equal("J is not", G3.is_invariant(J), 0);
    t::near("the words p_x p_y and p_y p_x mean the same", G3.same({0, 1}, {1, 0}), 0, 0);
    t::near("the words J p_x and p_x J differ by p_y", G3.same({2, 0}, {0, 2}), 1, 0);
    t::near("|J p_x - p_x J + p_y|  (one turn, one shift: the sentence reduced)", distance(G3.word({2, 0}), G3.word({0, 2}) - Py), 0, 0);

    // ------------------------------------------------------------ G4: degree two, and our model of text
    t::section("G4: 1, x, p, x^2, xp, p^2 close; our model of text near a maximum: dimension four for any number of words");
    const Algebra G4(C({ONE, X, P, X * X, X * P, P * P}), {"1", "x", "p", "x^2", "xp", "p^2"});
    t::equal("closes", G4.closes(), 1);
    t::equal("dimension", G4.dimension(), 6);
    t::same("signs of Killing of degree two (x^2/2, xp + 1/2, p^2/2)", signs(Algebra(C({0.5 * X * X, X * P + 0.5, 0.5 * P * P}))), "(2, 1, 0)");
    const Algebra sl2(C({0.5 * X * X, X * P + 0.5, 0.5 * P * P}), {"x^2/2", "xp+1/2", "p^2/2"});
    t::equal("degree two: independent commutators", sl2.commutators(), 3);
    t::equal("degree two: freedom", sl2.freedom(), 3);
    t::equal("degree two: the ideal of any letter is everything", sl2.ideal_dimension(0), 3);
    t::equal("degree two: invariants up to degree 2 are the constants (the Casimir is a number here)", static_cast<int>(sl2.invariants(2).size()), 1);
    std::vector<Concept> words, words_cubic;
    for (real u : {-1.0, 0.2, 1.3}) {
        const O Xw = 0.02 * P * P - 0.45 * X * X + u * X;
        words.emplace_back(Xw);
        words_cubic.emplace_back(Xw - 0.1 * X * X * X);
    }
    std::vector<int> dims;
    const Algebra text(words);
    t::equal("three words X_w = D p^2 - c s^2/2 + u_w s span", text.dimension(), 2);
    const Algebra text_closed = text.close(5, 100, 1000, &dims);
    t::same("dimension after each round", list(dims), "[3, 4, 4]");
    t::equal("the algebra of the words: one X with s, p and 1", text_closed.size(), 4);
    t::equal("it closes", text_closed.closes(), 1);
    // By hand: round 1 adds p (from [X_w, X_w'] = (u'-u) 2D p); round 2 adds [p, X_w] = -c s - 0.3 s^2 + u_w, whose
    // differences over the words give the constant 1 as well: two new directions, 5. The prototype printed [3, 4, 5, 6, 7]
    // because it truncates the singular vectors of its basis at 1e-9 after each round and lost one direction; on the exact
    // tables the count is [3, 5, 6, 7, 8]. The conclusion is the same: with a cubic term the algebra has no end.
    Algebra(words_cubic).close(5, 100, 1000, &dims);
    t::same("with a cubic term -s^3/10: it does not stop", list(dims), "[3, 5, 6, 7, 8]");

    // ------------------------------------------------------------ G5: p^2, x^3
    t::section("G5: p^2, x^3: no finite grammar; where to cut");
    const Algebra G5(C({P * P, X * X * X}), {"p^2", "x^3"});
    t::equal("does not close", G5.closes(), 0);
    // By hand (polynomial_concepts.md §6): round 1, c1 = [p^2, x^3] = 6x^2p + 6x; round 2, [c1, p^2] = -24xp^2 - 24p and
    // [c1, x^3] = -18x^4; round 3, from those two: -48p^3 and 144x^3p + 216x^2 (the commutator of -18x^4 with p^2 gives the
    // same, with x^3 zero); round 4, three more: 3, 5, 7, 10, with degrees 3, 4, 5 and no end.
    const Algebra G5_closed = G5.close(4, 100, 1000, &dims);
    t::same("dimension after each round (no cut)", list(dims), "[3, 5, 7, 10]");
    t::equal("largest degree reached", G5_closed.generators().back().degree() >= 5, 1);
    const Algebra G5_cut = G5.close(10, 4, 1000, &dims);
    t::equal("with the degree cut at 4 the rounds stop", G5_cut.closes() == 0 && dims.size() < 10, 1);
    t::equal("dimension with the degree cut at 4", G5_cut.size(), dims.back());

    // ------------------------------------------------------------ the turns of space
    t::section("the turns of space: J_x, J_y, J_z on three coordinates (compact: Killing definite)");
    const O Jx = Concept::turn(1, 2, 3).op(), Jy = Concept::turn(2, 0, 3).op(), Jz = Concept::turn(0, 1, 3).op();
    const Algebra so3(C({Jx, Jy, Jz}), {"J_x", "J_y", "J_z"});
    t::equal("closes", so3.closes(), 1);
    const auto fso3 = so3.constants();
    t::near("|f[J_x][J_y][J_z]| = 1", std::fabs(fso3[0][1][2].item<real>()), 1, 1e-12);
    t::near("f[J_x][J_y][J_x] = 0", fso3[0][1][0].item<real>(), 0, 1e-12);
    t::same("signs of Killing", signs(so3), "(0, 3, 0)");
    t::equal("independent commutators", so3.commutators(), 3);
    t::equal("freedom", so3.freedom(), 3);
    t::equal("the ideal of any letter is everything (nothing can be lost)", so3.ideal_dimension(1), 3);
    t::equal("invariants up to degree 2: 1 and J^2", static_cast<int>(so3.invariants(2).size()), 2);
    t::equal("J_x^2 + J_y^2 + J_z^2 is invariant", so3.is_invariant(Jx * Jx + Jy * Jy + Jz * Jz), 1);

    // ------------------------------------------------------------ G8: a rule told
    t::section("G8: J, p_x and the rule [J, p_x] = -p_y: a rule told saves a concept");
    const Algebra two(C({J, Px}), {"J", "p_x"});
    t::near("|p_y from the rule - p_y|", distance(two.from_rule(0, 1, -1).op(), Py), 0, 0);
    t::equal("J and p_x alone do not close", two.closes(), 0);

    // ------------------------------------------------------------ G10: one grammar, two alphabets
    t::section("G10: the plane in two alphabets, the second a mixture M of J, p_x, p_y; the learner has the two tables of constants");
    const Algebra plane(C({J, Px, Py}), {"J", "p_x", "p_y"});
    const torch::Tensor M0 = torch::tensor({{2.041, -2.556, 0.418}, {-0.568, -0.453, -0.216}, {-2.02, -0.232, -0.865}});
    const Algebra other = plane.in_alphabet(M0);
    t::equal("the second alphabet closes", other.closes(), 1);
    t::same("signs of Killing, first alphabet", signs(plane), "(0, 1, 2)");
    t::same("signs of Killing, second alphabet", signs(other), "(0, 1, 2)");
    t::equal("commutators agree", plane.commutators() == other.commutators(), 1);
    t::equal("freedom agrees", plane.freedom() == other.freedom(), 1);
    t::below("the true M carries the first table into the second", plane.dictionary_remainder(other, M0), 1e-12);
    real r1 = 0, r2 = 0;
    const torch::Tensor N1 = plane.dictionary(other, 3, &r1, 1);
    const torch::Tensor N2 = plane.dictionary(other, 3, &r2, 2);
    t::below("a dictionary found from the two tables alone: remainder", r1, 1e-9);
    t::below("another, from other starts: remainder", r2, 1e-9);
    t::below("both carry the table: remainder of the first checked again", plane.dictionary_remainder(other, N1), 1e-9);
    const real apart = (N1 - N2).abs().max().item<real>();
    std::printf("  the two dictionaries differ by %.3f at most (the grammar fixes a dictionary up to its symmetries)\n", apart);
    // what they share: how much of the turn each new letter holds, the first column, up to one sign for all of them
    // (left from right, the mirror J -> -J, which the grammar cannot fix: §8c (c))
    auto first_column_apart = [&](const torch::Tensor& N) {
        const torch::Tensor n = N.select(1, 0), m = M0.select(1, 0);
        return std::min((n - m).abs().max().item<real>(), (n + m).abs().max().item<real>());
    };
    t::below("what they share: the first column of N1 against M, up to the mirror", first_column_apart(N1), 1e-6);
    t::below("the same for N2", first_column_apart(N2), 1e-6);
    // two words told (the first two letters of the second language) and its rule: the third follows
    const auto g = other.constants();
    const O c01 = commutator(other.generators()[0], other.generators()[1]);
    const O third = (1 / g[0][1][2].item<real>()) * (c01 - g[0][1][0].item<real>() * other.generators()[0] - g[0][1][1].item<real>() * other.generators()[1]);
    t::below("|third letter from two told and the rule - the third letter|", distance(third, other.generators()[2]), 1e-13);

    // ------------------------------------------------------------ G12: what a translation that keeps the rules can lose
    t::section("G12: letters lost together (the ideals)");
    t::equal("G2: 1 alone (what is left is G1: x and p commute)", G2.ideal_dimension(2), 1);
    t::equal("G2: x goes with 1", G2.ideal_dimension(0), 2);
    t::equal("G3: the shifts go together", G3.ideal_dimension(1), 2);
    t::equal("G3: the turn takes everything", G3.ideal_dimension(2), 3);
    t::equal("the turns of space: nothing can be lost", so3.ideal_dimension(0), 3);
    t::equal("degree two: nothing can be lost", sl2.ideal_dimension(2), 3);

    // ------------------------------------------------------------ G13: the letters derived from a law (algebra.md §11)
    t::section("G13: the letters from the law (the symmetries of a law, Killing's equation)");
    // in the span of a basis: the residual of the least-squares fit of Q on the generators of A
    auto in_span = [](const Algebra& A, const O& Q) {
        std::vector<Concept> c = A.letters();
        c.emplace_back(Q);
        const Algebra B(c);
        return B.dimension() == A.dimension();
    };
    const O Lap = Px * Px + Py * Py;
    const Algebra e2 = Algebra::from_law(Lap, 1);
    t::equal("Laplacian of the plane, degree 1: three letters", e2.size(), 3);
    t::equal("they are p_x, p_y and J", (in_span(e2, Px) && in_span(e2, Py) && in_span(e2, J)) ? 1 : 0, 1);
    t::equal("they close", (e2.closes()) ? 1 : 0, 1);
    t::equal("the Laplacian is their invariant", (e2.is_invariant(Lap)) ? 1 : 0, 1);
    t::equal("Laplacian, degree 2: still three (the plane is flat, n(n+1)/2 = 3)", Algebra::from_law(Lap, 2).size(), 3);
    const Algebra conf1 = Algebra::from_law(Lap, 1, true);
    t::equal("Laplacian, degree 1, weak: four (the dilation joins)", conf1.size(), 4);
    t::equal("the dilation is among them", (in_span(conf1, Xp * Px + Yp * Py)) ? 1 : 0, 1);
    const Algebra conf2 = Algebra::from_law(Lap, 2, true);
    t::equal("Laplacian, degree 2, weak: six (the conformal fields of the plane up to degree two)", conf2.size(), 6);
    t::equal("the conformal fields close", (conf2.closes()) ? 1 : 0, 1);
    t::equal("Helmholtz, degree 2, weak: the motions only", Algebra::from_law(Lap + ONE2, 2, true).size(), 3);
    const O R2 = ONE2 + Xp * Xp + Yp * Yp;
    const O sphere = 0.25 * R2 * R2 * Lap;                       // the Laplacian of the sphere in the stereographic chart
    const Algebra so3s = Algebra::from_law(sphere, 2);
    t::equal("Laplacian of the sphere, degree 2: three letters, so(3)", so3s.size(), 3);
    t::equal("they close", (so3s.closes()) ? 1 : 0, 1);
    {
        const auto sg = so3s.signature();
        t::equal("Killing form negative definite, as for the turns of space", (sg[0] == 0 && sg[1] == 3) ? 1 : 0, 1);
    }
    t::equal("the sphere, weak: three (the multiplier of the other conformal fields is rational in this chart)", Algebra::from_law(sphere, 2, true).size(), 3);
    const O half = Yp * Yp * Lap;                                  // the Laplacian of the half plane
    const Algebra sl2h = Algebra::from_law(half, 2);
    t::equal("Laplacian of the half plane, degree 2: three letters, sl(2,R)", sl2h.size(), 3);
    {
        const auto sg = sl2h.signature();
        t::equal("Killing form of signature (2, 1), as for sl(2,R)", (sg[0] == 2 && sg[1] == 1) ? 1 : 0, 1);
    }
    const O bumpy = (ONE2 + Xp * Xp * Yp * Yp) * Lap;
    t::equal("a law with no symmetry: none found up to degree 3", static_cast<int64_t>(Algebra::symmetries(bumpy, 3).size()), 0);
    const O Lap3 = O::p(0, 3) * O::p(0, 3) + O::p(1, 3) * O::p(1, 3) + O::p(2, 3) * O::p(2, 3);
    const Algebra e3 = Algebra::from_law(Lap3, 1);
    t::equal("Laplacian of space, degree 1: six letters, e(3), the most for n = 3", e3.size(), 6);
    t::equal("they close", (e3.closes()) ? 1 : 0, 1);
    t::equal("their invariants of degree 2: 1 and the Laplacian", static_cast<int64_t>(e3.invariants(2).size()), 2);

    return t::summary();
}
