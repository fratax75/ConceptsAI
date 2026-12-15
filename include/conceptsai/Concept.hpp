/// \file Concept.hpp
/// \brief The class Concept: a generator \f$Q_{\mathrm{op}}\f$, a letter of an algebra.
#pragma once
#include <vector>

#include "conceptsai/PolynomialOperator.hpp"
#include "conceptsai/real.hpp"
#include "conceptsai/tensor.hpp"

namespace conceptsai {

/// \brief A concept: a generator \f$Q_{\mathrm{op}}\f$, the operator whose exponential moves a function as a whole; a letter of an
/// algebra.
///
/// In the sense of Lie (Olver, §1.3), a one-parameter group of transformations \f$\Psi(s,\mathbf x)\f$ has an infinitesimal
/// generator, the vector field \f$Q=v(\mathbf x)\cdot p\f$ with \f$v=\frac{d}{ds}\Psi(s,\mathbf x)|_{s=0}\f$, and the group is recovered as
/// its exponential, \f$e^{sQ}\mathbf x=\Psi(s,\mathbf x)\f$; on a function the flow acts as a whole, \f$e^{sQ}f(\mathbf x)=f(\Psi(s,\mathbf x))\f$,
/// with no point of it singled out. In the code a generator is a `PolynomialOperator` of degree one in \f$p\f$: \f$p\f$ for the
/// shift, \f$x\,p_y-y\,p_x\f$ for the turn (\sec{C-triad}, \eq{C-sine}). A record is moved by concepts, \f$\mathbf z_t=e^{s_kQ^k}\bar{\mathbf z}\f$
/// (\eq{C-setting}); the amounts \f$s_k\f$ are the frame, what the game finds for each sample.
///
/// **A concept is a letter of an algebra.** Several generators close under the bracket, \f$[Q_k,Q_l]=f_{kl}{}^mQ_m\f$, and what the
/// letters of an algebra share is its invariant, the Casimir, a polynomial in the letters that commutes with every one of them
/// (the Laplacian for the motions of the plane); with a value on a family of records the Casimir is the law that the family obeys,
/// \f$p^2+\omega^2\f$ on the sines of \eq{C-sine}. The invariant belongs to the alphabet, not to one letter, and the class `Algebra`
/// holds it (`Algebra::invariants()`); this class holds the letter alone. The working paper
/// `docs/theory/concepts_algebra_skills_memory_game.md` §10 has the picture; `docs/theory/lie_primer.md` the definitions.
///
/// A concept is of two kinds by its generator (\sec{C-hidden}): unitary, \f$Q^\dagger=-Q\f$, the exponential keeps the norm, as a
/// shift or a turn; invertible otherwise, as a dilation or a gain. A selection is not a generator and is not here: it is a
/// projector on a family that an invariant selects, and it comes with the records.
///
/// The **implementation**, \f$Q_{\mathrm{mat}}\f$, of a generator is its matrix on a finite family of functions that it carries into
/// itself, the linear vector field of Olver p. 29 read backwards (\f$Q=\sum_{ij}A_{ij}x_jp_i\f$ has the flow \f$e^{sA}\mathbf x\f$):
/// numbers that change with the family, made when needed by implementation(). Every matrix here is a `torch::Tensor` in double.
///
/// The class is built on `PolynomialOperator`, which it holds and does not extend: sums and products of generators are
/// operators, not generators, so they are written on op(); the commutator of two concepts is a concept, since generators
/// close under the bracket, and that is the one operation kept here. Two concepts are given by name, shift() and turn(), for
/// the tests and the examples; the others are built from the operators, and the set of letters worth learning is for the
/// algebra and the game to say.
class Concept {
public:
    /// The two kinds of concept, by the generator (\sec{C-hidden}).
    enum class Kind {
        unitary,     ///< \f$Q^\dagger=-Q\f$: the flow \f$e^{sQ}\f$ keeps the norm; for a white background an orthogonal matrix.
        invertible   ///< a flow that changes the background and leaves the hidden concepts: a dilation, a gain.
    };

    /// A concept from its generator.
    explicit Concept(PolynomialOperator op);

    /// The shift along \f$x_i\f$: the generator \f$p_i\f$, \f$e^{sp_i}f(x)=f(x+s\,e_i)\f$.
    static Concept shift(int i = 0, int n = 1);
    /// The turn in the plane of \f$x_i\f$ and \f$x_j\f$: the generator \f$x_i\,p_j-x_j\,p_i\f$, which is \f$\partial_\theta\f$.
    static Concept turn(int i = 0, int j = 1, int n = 2);

    // ------------------------------------------------------------ what it holds
    /// The generator, \f$Q_{\mathrm{op}}\f$.
    const PolynomialOperator& op() const { return op_; }
    /// The number of coordinates of the generator.
    int coordinates() const { return op_.coordinates(); }
    /// The kind, by the adjoint of the generator: unitary if \f$Q^\dagger=-Q\f$ to a relative `tolerance`, else invertible.
    Kind kind(real tolerance = 1e-12) const;

    // ------------------------------------------------------------ the implementation
    /// \brief The implementation, \f$Q_{\mathrm{mat}}\f$, of the generator on a `family` of functions that it carries into itself:
    /// the matrix with \f$Q_{\mathrm{op}}f_j=\sum_i (Q_{\mathrm{mat}})_{ij}f_i\f$ (column \f$j\f$ is the image of \f$f_j\f$ on the family).
    ///
    /// The functions are operators with no \f$p\f$ on the same coordinates. The images, `op().apply(f)`, are written on the
    /// family by least squares on the coefficient vectors over the union of their monomials (`torch::linalg_lstsq`; the family
    /// must be independent). The relative remainder, \f$|Q_{\mathrm{op}}F-FQ_{\mathrm{mat}}|/|Q_{\mathrm{op}}F|\f$, must be below
    /// `tolerance`, or the family is not carried into itself and `std::invalid_argument` says so with the remainder: the turn
    /// carries \f$\{x,y\}\f$ into itself, with \f$Q_{\mathrm{mat}}\f$ of rows \f$(0,1)\f$ and \f$(-1,0)\f$, and not \f$\{x\}\f$ alone. On
    /// the coordinates themselves, \f$\{1,x_1,\dots,x_n\}\f$, an affine generator gives its matrix on points.
    /// \return a tensor of shape `(m, m)` for a family of `m` functions.
    torch::Tensor implementation(const std::vector<PolynomialOperator>& family, real tolerance = 1e-10) const;

private:
    PolynomialOperator op_;   ///< The generator.
};

/// The commutator of two concepts, \f$[Q,Q']\f$, which is a generator: the bracket of the algebra.
Concept commutator(const Concept& A, const Concept& B);

}  // namespace conceptsai
