/// \file Algebra.hpp
/// \brief The class Algebra: a set of concepts with its grammar, the constants of structure and what follows from them.
#pragma once
#include <string>
#include <vector>

#include "conceptsai/Concept.hpp"
#include "conceptsai/tensor.hpp"

namespace conceptsai {

/// \brief A set of concepts, the letters, with its grammar: the constants of structure, whether the set closes under
/// the commutator and the algebra it generates, what does not depend on the alphabet, the words, and the map between two
/// alphabets.
///
/// The manuscript closes \sec{C-triad} with the algebra of the concepts: the constants \f$f\f$ of
/// \f$[R^k,R^l]=f^{kl}{}_mR^m\f$ are what every implementation shares, an implementation carries them in its numbers, a
/// concept kept as an operator keeps them as a part of what is learned, and a relation is found from the records or told.
/// This class holds that table and what is computed from it, exactly on the tables of `Concept`. The note
/// `docs/theory/algebra.md`, sections 1 to 4, states every formula; `polynomial_concepts.md` §8a to §8c has the
/// small languages G1 to G12 that are its tests.
///
/// **The letters are concepts**, and the algebra is that of their generators \f$Q_{\mathrm{op}}\f$ (`Concept`, and
/// `docs/theory/generators_and_laws.md`): \f$K\f$ generators \f$Q_1,\dots,Q_K\f$ on the same coordinates, the vector fields whose
/// exponentials move a function. The type says what a letter is, and nothing is checked beyond it: the commutator table is
/// meaningful for any operators, and the degree-two chain \f$x^2,p^2,xp\f$ of the test, which closes though its elements are not
/// motions of points, is given as concepts too. Every computation runs on the generators, generators(); the invariants are
/// laws, \f$Q_{\mathrm{law}}\f$, polynomials in the generators that move nothing. The coefficient vectors of the generators, over
/// the union of their monomials, span a vector space; its dimension is the number of independent letters.
///
/// **The constants of structure** (§1 of the note): the numbers \f$f_{kl}{}^m\f$ in
/// \f[ [Q_k,Q_l]=\sum_m f_{kl}{}^m\,Q_m , \f]
/// found by least squares on the coefficient vectors, with the remainder reported; the set **closes** when the remainder
/// vanishes, and then the span with the bracket is a Lie algebra of dimension \f$K\f$. When it does not close, close()
/// generates the algebra by rounds of commutators with the letters, up to a cut in degree or in dimension.
///
/// **What does not depend on the alphabet** (§2): a change of letters \f$Q'_k=\sum_aM_k{}^aQ_a\f$ changes the constants as a
/// tensor, \f$f'_{kl}{}^m=M_k{}^aM_l{}^b f_{ab}{}^c(M^{-1})_c{}^m\f$, and leaves the following as they are: the signs of the
/// form of Killing \f$K_{ab}=\sum_{cd}f_{ac}{}^df_{bd}{}^c\f$; the number of independent commutators; the number of
/// derivations, the maps \f$D\f$ with \f$D[Q_a,Q_b]=[DQ_a,Q_b]+[Q_a,DQ_b]\f$, which is the freedom that the grammar leaves
/// to a dictionary; the ideals, the subspaces \f$I\f$ with \f$[\mathfrak g,I]\subset I\f$, which are what a map that keeps the
/// rules can lose, letters lost together; and the invariants, the polynomials in the letters that commute with every
/// letter (the elements of Casimir), found here as a null space with the exact product of `Concept`.
///
/// **Words** (§3): a string of letters is one table by the rule of the product, and two words mean the same when their
/// tables are equal; a rule told, \f$[Q_k,Q_l]=c\,Q_m\f$, defines a letter from two others.
///
/// **A dictionary** (§4): between two alphabets of the same grammar, an invertible \f$M\f$ that carries one table of
/// constants into the other, found by a search from several starts with `torch::optim::LBFGS`; the solutions differ by
/// the symmetries of the grammar, which is the freedom counted above.
class Algebra {
public:
    /// The letters, concepts on the same coordinates; `names` for printing (the text of each concept when empty).
    explicit Algebra(std::vector<Concept> letters, std::vector<std::string> names = {});

    // ------------------------------------------------------------ what it holds
    /// The number of letters, \f$K\f$.
    int size() const { return static_cast<int>(letters_.size()); }
    /// The letters.
    const std::vector<Concept>& letters() const { return concepts_; }
    /// The letter \f$Q_k\f$, `k` counted from 0.
    const Concept& letter(int k) const { return concepts_.at(k); }
    /// The generators of the letters, \f$Q_{\mathrm{op}}\f$, as operators: what the computations run on.
    const std::vector<PolynomialOperator>& generators() const { return letters_; }
    /// The names of the letters.
    const std::vector<std::string>& names() const { return names_; }
    /// The number of coordinates of the letters.
    int coordinates() const { return letters_.front().coordinates(); }
    /// The tolerance under which a coefficient counts as zero, relative to the largest one (ranks, closure, invariants).
    real tolerance() const { return tolerance_; }
    /// Set the tolerance.
    void set_tolerance(real t) { tolerance_ = t; }

    // ------------------------------------------------------------ the span and the constants
    /// The union of the monomials of the letters, in the order of `Monomial::operator<`: the rows of the coefficient matrix.
    std::vector<Monomial> monomials() const;
    /// The coefficient matrix of the letters over `monomials()`: shape (monomials, K), one column per letter.
    torch::Tensor coefficient_matrix() const;
    /// The number of independent letters: the rank of the coefficient matrix.
    int dimension() const;
    /// \brief The constants of structure \f$f_{kl}{}^m\f$, a tensor of shape (K, K, K) with `f[k][l][m]`, by least squares of
    /// every commutator on the letters; `remainder`, when given, receives the largest coefficient left over by the fit.
    torch::Tensor constants(real* remainder = nullptr) const;
    /// Whether every commutator of two letters lies in the span of the letters, to the tolerance.
    bool closes() const;
    /// \brief The algebra that the letters generate, by rounds of commutators with the letters, each round adding the
    /// commutators that are independent of what is there: the set of rounds of `polynomial_concepts.md` §8.
    ///
    /// Stops when a round adds nothing, after `rounds` rounds, when the dimension reaches `max_dimension`, or when a
    /// commutator would exceed `max_degree` (such a commutator is dropped: the cut). `dimensions`, when given, receives the
    /// dimension after each round: \f$3,4,4,4\f$ for our model of text, \f$3,4,5,6,7\f$ with a cubic term (§8 of the note).
    Algebra close(int rounds = 5, int max_degree = 100, int max_dimension = 1000, std::vector<int>* dimensions = nullptr) const;

    // ------------------------------------------------------------ what does not depend on the alphabet (§2 of the note)
    /// The form of Killing, \f$K_{ab}=\sum_{cd}f_{ac}{}^df_{bd}{}^c\f$, shape (K, K).
    torch::Tensor killing() const;
    /// The signs of the form of Killing: the numbers of positive, negative and zero eigenvalues, in that order.
    std::vector<int> signature() const;
    /// The number of independent commutators: the rank of the map from the pairs of letters to their commutators.
    int commutators() const;
    /// \brief The derivations: a basis of the maps \f$D\f$ (shape (number, K, K), with \f$DQ_i=\sum_jD_{ij}Q_j\f$) that obey
    /// \f$D[Q_a,Q_b]=[DQ_a,Q_b]+[Q_a,DQ_b]\f$: the null space of a linear system in the \f$K^2\f$ entries of \f$D\f$.
    torch::Tensor derivations() const;
    /// The number of derivations: the continuous freedom that the grammar leaves to a dictionary.
    int freedom() const;
    /// \brief The ideal generated by letter `k`: a basis of the smallest subspace that holds \f$Q_k\f$ and is carried into
    /// itself by every \f$[Q_l,\cdot]\f$, as coefficient vectors on the letters, shape (dimension, K). Needs a closed set.
    torch::Tensor ideal_of(int k) const;
    /// The dimension of the ideal generated by letter `k`: how many letters are lost with it (G12).
    int ideal_dimension(int k) const { return static_cast<int>(ideal_of(k).size(0)); }
    /// Whether the operator `C` commutes with every generator, to the tolerance: a law of the algebra.
    bool is_invariant(const PolynomialOperator& C) const;
    /// \brief The invariants of degree at most `max_degree` in the letters: a basis of the polynomials in the letters (the
    /// products of at most `max_degree` of them) that commute with every letter, the constant 1 included.
    ///
    /// These are laws, \f$Q_{\mathrm{law}}\f$, of the whole alphabet, operators and not generators. The products are formed with the
    /// exact product of `PolynomialOperator`; the invariants are the null space of the map
    /// \f$C\mapsto([Q_1,C],\dots,[Q_K,C])\f$ on their span. For the motions of the plane and `max_degree` 2 the basis spans
    /// \f$1\f$ and \f$p_x^2+p_y^2\f$; for the turns of space, \f$1\f$ and \f$J_x^2+J_y^2+J_z^2\f$.
    std::vector<PolynomialOperator> invariants(int max_degree = 2) const;

    // ------------------------------------------------------------ the letters derived from a law (§11 of the note)
    /// \brief The symmetries of a law: a basis of the generators \f$X=\sum_iv_i(x)\,p_i\f$, vector fields with polynomial
    /// coefficients of degree at most `degree`, that commute with `law`, \f$[X,L]=0\f$; with `weak`, those that commute with
    /// it up to a multiple, \f$[X,L]=c(x)\,L\f$ with \f$c\f$ a polynomial of degree at most `degree`.
    ///
    /// This is the chain of `algebra.md` §11.1(d) run backwards: the law first, the letters from it. The condition is linear
    /// in the coefficients of \f$v\f$ (and of \f$c\f$), the determining equations of Olver (Ch. 2) for a linear operator,
    /// and the basis is the null space of that map, found with the exact product of `PolynomialOperator`. For a quadratic
    /// law \f$L=g^{ab}(x)p_ap_b\f$ the condition is Killing's equation and the symmetries are the isometries of the metric
    /// \f$g\f$, at most \f$n(n+1)/2\f$ of them, that many only at constant curvature; with `weak` they are the conformal
    /// Killing fields, infinite in number in two dimensions, which the degree bounds; the multiplier \f$c\f$ is polynomial
    /// here, so a field whose multiplier is rational in the chart, as the plane's translations are for the sphere's
    /// stereographic chart, is not found. The symmetries of an operator close
    /// under the commutator, so the result is a Lie algebra: from_law() returns it as an `Algebra`.
    ///
    /// Each generator of the basis is scaled to a largest coefficient of 1 and cleaned to `tolerance`. For \f$\Delta\f$ in
    /// the plane and `degree` 1: \f$p_x,p_y,J\f$, the motions, \f$e(2)\f$; with `weak`, the dilation too; with `weak` and
    /// `degree` 2 the six conformal fields; for \f$\Delta+k^2\f$ the motions only; for the Laplacian of the sphere in the
    /// stereographic chart, \f$\frac14(1+x^2+y^2)^2\Delta\f$, three fields, \f$so(3)\f$; for that of the half plane, \f$y^2\Delta\f$,
    /// three, \f$sl(2,\mathbb R)\f$ (test G13).
    static std::vector<Concept> symmetries(const PolynomialOperator& law, int degree, bool weak = false, real tolerance = 1e-9);
    /// The algebra of the symmetries of a law, symmetries() as an `Algebra`, with the names `X1, X2, ...`; throws
    /// `std::invalid_argument` when the law has none (an `Algebra` has at least one letter).
    static Algebra from_law(const PolynomialOperator& law, int degree, bool weak = false, real tolerance = 1e-9);

    // ------------------------------------------------------------ words and rules (§3 of the note)
    /// The word \f$Q_{i_1}Q_{i_2}\cdots Q_{i_m}\f$ as one table, an operator (a product of generators is not one); the empty word is the constant 1.
    PolynomialOperator word(const std::vector<int>& indices) const;
    /// How far two words are from meaning the same: the largest difference of a coefficient of their tables.
    real same(const std::vector<int>& first, const std::vector<int>& second) const;
    /// A letter defined by a rule told, \f$[Q_k,Q_l]=c\,Q\f$: the concept \f$[Q_k,Q_l]/c\f$ (G8: \f$p_y\f$ from \f$J\f$, \f$p_x\f$ and \f$[J,p_x]=-p_y\f$).
    Concept from_rule(int k, int l, real c) const;
    /// The same grammar in another alphabet: the letters \f$Q'_k=\sum_aM_{ka}Q_a\f$, with `M` of shape (K, K).
    Algebra in_alphabet(const torch::Tensor& M, std::vector<std::string> names = {}) const;

    // ------------------------------------------------------------ a dictionary (§4 of the note)
    /// \brief A dictionary from this alphabet to `other`'s: an invertible \f$M\f$ with \f$f_{\text{other}}=M\cdot f\f$ in the
    /// sense \f$f'_{kl}{}^m=M_k{}^aM_l{}^bf_{ab}{}^c(M^{-1})_c{}^m\f$, by a search from `starts` random starts with
    /// `torch::optim::LBFGS`; the best is returned, and `remainder`, when given, receives its residual (the largest
    /// difference of a constant). `seed` fixes the starts.
    ///
    /// The grammar fixes \f$M\f$ up to its symmetries: two calls with different seeds can return different exact
    /// dictionaries (G10 (b)), and what they share is what the grammar fixes (G10 (c)).
    torch::Tensor dictionary(const Algebra& other, int starts = 3, real* remainder = nullptr, int64_t seed = 0) const;
    /// The residual of a dictionary `M` between this alphabet and `other`'s: the largest difference of a constant.
    real dictionary_remainder(const Algebra& other, const torch::Tensor& M) const;

    /// The constants as text, one line for each commutator that does not vanish: `[J, p_x] = -p_y`.
    std::string str() const;

private:
    std::vector<Concept> concepts_;             ///< The letters, as concepts.
    std::vector<PolynomialOperator> letters_;   ///< Their generators, on which everything is computed.
    std::vector<std::string> names_;    ///< Their names, for printing.
    real tolerance_ = 1e-9;             ///< Relative tolerance for zero.
    /// The constants of structure of a set of concepts on its own span (used by close() and by the constructor's checks).
    static torch::Tensor constants_of(const std::vector<PolynomialOperator>& letters, real tolerance, real* remainder);
};

}  // namespace conceptsai
