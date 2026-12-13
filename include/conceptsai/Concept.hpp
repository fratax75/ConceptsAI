/// \file Concept.hpp
/// \brief The class Concept: a generator \f$Q_{\mathrm{op}}\f$ with its law \f$Q_{\mathrm{law}}\f$.
#pragma once
#include <vector>

#include "conceptsai/PolynomialOperator.hpp"
#include "conceptsai/real.hpp"
#include "conceptsai/tensor.hpp"

namespace conceptsai {

/// \brief A concept: a generator \f$Q_{\mathrm{op}}\f$, the operator whose exponential moves a function as a whole, with its
/// law \f$Q_{\mathrm{law}}\f$, the polynomial in the generator that the functions of the concept obey.
///
/// The manuscript keeps four things apart on the sine of \eq{C-sine} (\sec{C-triad}; `docs/theory/generators_and_laws.md`;
/// `polynomial_concepts.md`, section 3):
/// - the **generator**, \f$Q_{\mathrm{op}}\f$: \f$p\f$ for the sine, \f$x\,p_y-y\,p_x\f$ for the turn, a vector field (degree one
///   in \f$p\f$) whose exponential \f$e^{sQ}\f$ carries a function along its orbit, the function as a whole and no point of it
///   singled out. This is the form of Lie, and it is what a learner moves with.
/// - the **law**, \f$Q_{\mathrm{law}}\f$: \f$p^2+\omega^2\f$ for the sine, \f$Q^2+1\f$ for the turn on \f$x\f$ and \f$y\f$. A
///   polynomial in the generator, set to zero on the orbit, which moves nothing: its kernel is the family of functions on
///   which the invariant takes that value (the Casimir with its value; for one generator the minimal polynomial of Prony).
///   Its roots are the spectrum of the generator on the family, the part of any matrix of the generator that does not
///   depend on the representation.
/// - the **implementation**, \f$Q_{\mathrm{mat}}\f$: the matrix of the generator on a finite family of functions that it carries
///   into itself, numbers that change with the representation; the law is its minimal polynomial taken in the generator.
/// - the **description**, the amounts \f$s_k\f$, which the frame carries.
///
/// **The concept is the generator with its law**: the generator says how a function moves and the law what is kept, and
/// neither is the concept alone. This class holds the two, op() and law(), and computes the law from the generator and a
/// family of functions, through the implementation, with set_law(). The generator alone gives the form of the law and not
/// its value: \f$\omega\f$ is not in \f$p\f$, it is what the invariant is worth on the data. A scaling of the description,
/// \f$s\to\omega s\f$, scales every root by \f$\omega\f$, so one number of the value is a unit of the description and the law is
/// kept **normalised**, with its smallest root that is not zero at modulus one, and the unit apart: for the sine the law is
/// \f$p^2+1\f$ and the unit \f$\omega\f$; for the turn on the sectors \f$0,1,2\f$ of an image the law is \f$Q(Q^2+1)(Q^2+4)\f$,
/// the unit 1, and the ratios of the roots are what no scaling removes. The law in the units of the data, which
/// annihilates the family, is annihilator().
///
/// A concept is of two kinds by its generator (\sec{C-hidden}): unitary, \f$Q^\dagger=-Q\f$, the exponential keeps the norm, as a
/// shift or a turn; invertible otherwise, as a dilation or a gain. A selection is not a generator and is not here: it is a
/// projector on the functions that a law selects, and it comes with the records.
///
/// Every matrix and vector here is a `torch::Tensor` in double (`tensor.hpp`): the implementation, the roots, the coefficients
/// of the law; the tables of the operators stay exact maps. The class is built on `PolynomialOperator`, which it holds and does not extend: sums and products of generators are
/// operators, not generators, so they are written on op(); the commutator of two concepts is a concept, since generators
/// close under the bracket, and that is the one operation kept here. The algebra of several concepts is the class `Algebra`.
/// Two concepts are given by name, shift() and turn(), for the tests and the examples; the others are built from the
/// operators, and the set of concepts worth learning is for the algebra to say.
class Concept {
public:
    /// The two kinds of concept, by the generator (\sec{C-hidden}).
    enum class Kind {
        unitary,     ///< \f$Q^\dagger=-Q\f$: the flow \f$e^{sQ}\f$ keeps the norm; for a white background an orthogonal matrix.
        invertible   ///< a flow that changes the background and leaves the hidden concepts: a dilation, a gain.
    };

    /// A concept from its generator, with the law not yet set.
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
    /// Whether the law has been set.
    bool has_law() const { return has_law_; }
    /// \brief The law, \f$Q_{\mathrm{law}}\f$, normalised: the polynomial in the generator whose smallest root that is not zero
    /// has modulus one. Throws `std::logic_error` when no law has been set.
    const PolynomialOperator& law() const;
    /// The unit of the description: the scale that brings the roots of the law on the data to the normalised ones (1 when no law is set).
    real unit() const { return unit_; }
    /// The roots of the normalised law, the spectrum of the generator on the family in units of unit(): a complex tensor of shape `(k)`.
    const torch::Tensor& roots() const { return roots_; }
    /// The coefficients of the normalised law in the generator, \f$\tilde c_0,\dots,\tilde c_k=1\f$: a tensor of shape `(k+1)`.
    const torch::Tensor& coefficients() const { return coefficients_; }
    /// The law in the units of the data, \f$m(Q)\f$ with the roots at their values: the operator that annihilates the family.
    PolynomialOperator annihilator() const;
    /// The kind, by the adjoint of the generator: unitary if \f$Q^\dagger=-Q\f$ to a relative `tolerance`, else invertible.
    Kind kind(real tolerance = 1e-12) const;

    // ------------------------------------------------------------ the implementation, and the law from it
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

    /// \brief Set the law from an implementation `Q_mat`: its minimal polynomial \f$m\f$, monic, taken in the
    /// generator, then normalised, with the scale kept as unit().
    ///
    /// \f$m\f$ is found as the first power \f$Q_{\mathrm{mat}}^k\f$ that is a combination of \f$1,Q_{\mathrm{mat}},\dots,Q_{\mathrm{mat}}^{k-1}\f$
    /// (least squares on the entries, to the relative `tolerance`), \f$m(\lambda)=\lambda^k-\sum_{j<k}c_j\lambda^j\f$. Its roots are the eigenvalues
    /// of the companion matrix (libtorch); the unit is the smallest modulus among the roots that are not zero (1 when all are
    /// zero), and the normalised law is \f$m(\mathrm{unit}\cdot Q)/\mathrm{unit}^k\f$, whose coefficients are
    /// \f$c_j\,\mathrm{unit}^{\,j-k}\f$, exact. For the shift \f$p\f$ with the matrix of \eq{C-sine} on \f$(F,F')\f$, rows
    /// \f$(0,1)\f$ and \f$(-\omega^2,0)\f$: \f$m=\lambda^2+\omega^2\f$, the law \f$p^2+1\f$, the unit \f$\omega\f$, the roots \f$\pm i\f$.
    /// `Q_mat` is a square tensor, `(m, m)`.
    void set_law(const torch::Tensor& Q_mat, real tolerance = 1e-10);
    /// Set the law from a `family` of functions that the generator carries into itself: set_law() of implementation().
    /// The turn on \f$\{x,y\}\f$ gives \f$Q^2+1\f$; on the quadratics \f$Q(Q^2+1)\f$ with unit 2; the dilation on the quadratics
    /// \f$Q-1\f$ with unit 2; the shift on \f$\{1,x,x^2\}\f$ gives \f$p^3\f$, unit 1.
    void set_law(const std::vector<PolynomialOperator>& family, real tolerance = 1e-10);

private:
    PolynomialOperator op_;                    ///< The generator.
    PolynomialOperator law_;                   ///< The law, normalised (zero until set).
    real unit_ = 1;                            ///< The unit of the description.
    torch::Tensor roots_;                      ///< The roots of the normalised law, complex, `(k)`.
    torch::Tensor coefficients_;               ///< The coefficients of the normalised law in the generator, \f$\tilde c_0,\dots,\tilde c_k=1\f$, `(k+1)`.
    bool has_law_ = false;                     ///< Whether the law has been set.
};

/// The commutator of two concepts, \f$[Q,Q']\f$, which is a generator: the bracket of the algebra.
Concept commutator(const Concept& A, const Concept& B);

}  // namespace conceptsai
