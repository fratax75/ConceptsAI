/// \file Concept.hpp
/// \brief The class Concept: an operator kept as a polynomial in the coordinates \f$x\f$ and the derivatives \f$p\f$, with the exact algebra.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "conceptsai/real.hpp"

namespace conceptsai {

/// A monomial \f$x^a p^b\f$ in \f$n\f$ coordinates: the exponents \f$a=(a_1,\dots,a_n)\f$ of the coordinates and
/// \f$b=(b_1,\dots,b_n)\f$ of the derivatives, with every \f$x\f$ to the left of every \f$p\f$.
struct Monomial {
    std::vector<int> x;  ///< The exponents \f$a_i\f$ of the coordinates \f$x_i\f$.
    std::vector<int> p;  ///< The exponents \f$b_i\f$ of the derivatives \f$p_i=\partial/\partial x_i\f$.

    /// The number of coordinates, \f$n\f$.
    int coordinates() const { return static_cast<int>(x.size()); }
    /// The total degree, \f$\sum_i(a_i+b_i)\f$.
    int degree() const;
    /// The degree in the coordinates, \f$\sum_i a_i\f$.
    int degree_x() const;
    /// The degree in the derivatives, \f$\sum_i b_i\f$.
    int degree_p() const;
    /// The order of the terms of a table: by total degree, then by the degree in \f$p\f$, then by the exponents.
    bool operator<(const Monomial& other) const;
    /// Equal exponents.
    bool operator==(const Monomial& other) const { return x == other.x && p == other.p; }
};

/// The table of coefficients of a polynomial in \f$x\f$ and \f$p\f$: the coefficient \f$c_{ab}\f$ of each monomial \f$x^ap^b\f$.
using Table = std::map<Monomial, real>;
/// A small dense matrix, `matrix[i][j]`: an implementation of a generator on a family of functions (row `i`, column `j`).
using Matrix = std::vector<std::vector<real>>;

/// \brief A concept: an operator, a polynomial in the coordinates \f$x\f$ and the derivatives \f$p=\partial_x\f$, kept as the
/// table of its coefficients, on which sums, products and commutators are exact.
///
/// The manuscript keeps four things apart (\sec{C-triad}, on the sine of \eq{C-sine}), and three of them are polynomials in
/// \f$x\f$ and \f$p\f$ that are easily taken for one:
/// - the **generator**, \f$Q_{\mathrm{op}}\f$, a vector field (degree one in \f$p\f$: \f$p\f$ for the sine, \f$x\,p_y-y\,p_x\f$ for the
///   turn), whose exponential \f$e^{sQ}\f$ carries a function along its orbit, the function as a whole and no point of it singled out
///   (the form of Lie);
/// - the **law**, \f$Q_{\mathrm{law}}\f$, a polynomial in the generator set to zero on the orbit (\f$p^2+\omega^2\f$ for the sine,
///   \f$Q^2+1\f$ for the turn on \f$x\f$ and \f$y\f$), which moves nothing: its kernel is the family of functions on which the
///   invariant has that value, the Casimir with its value;
/// - the **implementation**, \f$Q_{\mathrm{mat}}\f$, the matrix of a generator on a finite family of functions that it carries into
///   itself, whose minimal polynomial taken in the generator is the law (the matrix on \f$(F,F')\f$ of \eq{C-sine});
/// - and the **description**, the amounts \f$s_k\f$.
///
/// The **concept is the generator with its law**, \f$Q_{\mathrm{op}}\f$ and \f$Q_{\mathrm{law}}\f$: the generator says how a function moves
/// and the law what is kept, and neither is the concept alone. This class holds both as tables, with no grid and no matrix (and the
/// operators of the game of \eq{C-operator}, \f$Dp^2+\ell\f$, of degree two in \f$p\f$, which are polynomials of the same kind but
/// neither generators nor laws). The role of a table is read from its degree in \f$p\f$, is_generator(); the implementation of a
/// generator on a family is made by implementation(), and the law of a generator on a family by law(). What symmetry discovery
/// and a trained network keep are implementations; the note `docs/theory/generators_and_laws.md` has the three objects with the
/// checks. An operator is written with every \f$x\f$ to the left of every \f$p\f$,
/// \f[ A=\sum_{a,b} c_{ab}\,x^a p^b, \qquad x^a=\prod_i x_i^{a_i},\quad p^b=\prod_i p_i^{b_i},\quad p_i=\frac{\partial}{\partial x_i}, \f]
/// and kept as the table of the \f$c_{ab}\f$ (a `std::map` from the exponents to the coefficient, with no cut in degree).
/// The convention is \f$p=d/dx\f$ with no factor \f$i\f$, so that \f$[p,x]=px-xp=1\f$ and \f$e^{sp}f(x)=f(x+s)\f$, as in \eq{C-sine}.
///
/// The sum of two operators is the sum of their tables. The product needs one rule, which moves a power of \f$p\f$
/// through a power of \f$x\f$ (the rule of Leibniz for the derivative of a product):
/// \f[ p^b\,x^c=\sum_{k=0}^{\min(b,c)}\binom bk\frac{c!}{(c-k)!}\;x^{c-k}\,p^{b-k}, \f]
/// applied to each coordinate on its own, since different coordinates commute. With it the product of two tables is
/// a table and the commutator \f$[A,B]=AB-BA\f$ is exact: no grid, no matrix, no rounding beyond that of the
/// coefficients themselves (the tables of the examples have integer coefficients, and their products are exact).
/// The note `polynomial_concepts.md`, section 1, states the rule with examples; its section 8c (G9) the reverse order.
///
/// The concepts of the plane as tables: the generators are the shift along \f$x\f$, \f$p_x\f$, the turn \f$J=x\,p_y-y\,p_x\f$, the
/// dilation \f$x\,p_x+y\,p_y\f$ and the shears \f$x\,p_y\f$ and \f$y\,p_x\f$; the blur \f$p_x^2+p_y^2\f$ is the Casimir of the
/// motions of the plane, a law, and as \f$Dp^2\f$ an operator of the game; the sine of \eq{C-sine}, \f$p^2+\omega^2\f$, is a law.
/// The constants of structure of the generators, \f$[J,p_x]=-p_y\f$, \f$[J,p_y]=p_x\f$, \f$[p_x,p_y]=0\f$, come out of the table;
/// they are the algebra of the concepts of \sec{C-triad}, which the class `Algebra` holds.
///
/// A function of \f$x\f$ alone is a concept with no \f$p\f$, and an operator acts on it by act(): the product, with the
/// terms that still carry a \f$p\f$ dropped, since they vanish on the constant 1. So \f$(p^2+\omega^2)\f$ applied to the
/// series of \f$\cos\omega x\f$ gives zero, term by term.
///
/// What is not here yet, by the plan: a matrix on the channels, for colour; coefficients that are functions of the
/// coordinate in a chosen basis (monomials first); and the selection concepts, which need the channels, since on
/// the table of \f$x\f$ and \f$p\f$ alone the only idempotents are 0 and 1.
class Concept {
public:
    /// The three kinds of concept of \sec{C-hidden}, by what they do to what a record holds.
    enum class Kind {
        unitary,     ///< \f$A^\dagger=-A\f$: the flow \f$e^{sA}\f$ keeps the norm; for a white background an orthogonal matrix.
        invertible,  ///< a flow that changes the background and leaves the hidden concepts: a dilation, a gain.
        selection    ///< \f$A^2=A\f$: keeps a part of a record and drops the rest (only 0 and 1 on the table alone).
    };

    /// The zero operator on `n` coordinates.
    explicit Concept(int n = 1);
    /// An operator from its table; every monomial of the table must have `n` coordinates.
    Concept(int n, Table table);

    // ------------------------------------------------------------ the simplest concepts, as named in the manuscript
    /// The constant 1 on `n` coordinates.
    static Concept one(int n = 1);
    /// The coordinate \f$x_i\f$ (multiplication by it), `i` counted from 0.
    static Concept x(int i = 0, int n = 1);
    /// The derivative \f$p_i=\partial/\partial x_i\f$, the generator of the shifts along \f$x_i\f$: \f$e^{sp_i}f(x)=f(x+s\,e_i)\f$.
    static Concept p(int i = 0, int n = 1);
    /// One term, \f$c\,x^a p^b\f$.
    static Concept monomial(const std::vector<int>& a, const std::vector<int>& b, real c = 1);
    /// The shift along \f$x_i\f$: the same as p(). A generator.
    static Concept shift(int i = 0, int n = 1) { return p(i, n); }
    /// The turn in the plane of \f$x_i\f$ and \f$x_j\f$: \f$x_i\,p_j-x_j\,p_i\f$; in polar coordinates \f$\partial_\theta\f$. A generator.
    static Concept turn(int i = 0, int j = 1, int n = 2);
    /// The dilation: \f$\sum_i x_i\,p_i\f$, which is \f$r\,\partial_r\f$. A generator.
    static Concept dilation(int n = 2);
    /// The shear \f$x_i\,p_j\f$. A generator.
    static Concept shear(int i, int j, int n = 2);
    /// The blur (the Laplacian): \f$\sum_i p_i^2\f$, the invariant of the motions of the plane, a law; as \f$Dp^2\f$ an operator of the game. Not a generator.
    static Concept blur(int n = 2);
    /// The law of a sine of frequency \f$\omega\f$ (\eq{C-sine}): \f$p^2+\omega^2\f$ on one coordinate, whose kernel is \f$a\cos\omega x+b\sin\omega x\f$;
    /// its generator is the shift p(), and the concept of the sine is the two together.
    static Concept sine(real omega);

    // ------------------------------------------------------------ what it holds
    /// The number of coordinates, \f$n\f$.
    int coordinates() const { return n_; }
    /// The table of coefficients: the monomials with a coefficient that is not zero.
    const Table& table() const { return table_; }
    /// The coefficient \f$c_{ab}\f$ of \f$x^ap^b\f$ (zero when the monomial is not in the table).
    real coefficient(const std::vector<int>& a, const std::vector<int>& b) const;
    /// The number of terms of the table.
    int terms() const { return static_cast<int>(table_.size()); }
    /// Whether the table is empty.
    bool is_zero() const { return table_.empty(); }
    /// The largest total degree of a term (0 for the zero operator).
    int degree() const;
    /// The largest degree in \f$x\f$ of a term.
    int degree_x() const;
    /// The largest degree in \f$p\f$ of a term.
    int degree_p() const;
    /// \brief Whether the table is a generator, \f$Q_{\mathrm{op}}\f$: of degree at most one in \f$p\f$, a vector field plus a gain,
    /// whose exponential moves a function as a whole. A law (\f$p^2+\omega^2\f$) and the blur are not.
    bool is_generator() const { return degree_p() <= 1; }
    /// The largest coefficient in absolute value (0 for the zero operator).
    real largest() const;
    /// A copy with the coefficients smaller than `tolerance` in absolute value dropped: for the dust of a cancellation.
    Concept cleaned(real tolerance = 1e-14) const;

    // ------------------------------------------------------------ the algebra
    /// Add \f$c\,x^ap^b\f$ to the table.
    Concept& add(const Monomial& m, real c);
    /// Minus the operator.
    Concept operator-() const;
    /// Add another operator, term by term.
    Concept& operator+=(const Concept& other);
    /// Subtract another operator, term by term.
    Concept& operator-=(const Concept& other);
    /// Multiply every coefficient by `c`.
    Concept& operator*=(real c);

    /// \brief The formal adjoint, \f$A^\dagger\f$, with the flat measure: \f$x^\dagger=x\f$, \f$p^\dagger=-p\f$, so that
    /// \f$(x^ap^b)^\dagger=(-1)^{|b|}p^bx^a\f$, brought back to the standard order by the rule of the product.
    ///
    /// It says what kind a concept is: a shift or a turn has \f$A^\dagger=-A\f$ and generates a unitary flow; the dilation
    /// \f$xp\f$ has \f$(xp)^\dagger=-xp-1\f$ and does not (\f$xp+\tfrac12\f$ does); \f$p^2+\omega^2\f$ is self-adjoint.
    Concept adjoint() const;
    /// Whether \f$A^\dagger=-A\f$ to a relative `tolerance`: the generator of a unitary concept (\sec{C-hidden}).
    bool is_unitary(real tolerance = 1e-12) const;
    /// Whether \f$A^\dagger=A\f$ to a relative `tolerance`.
    bool is_selfadjoint(real tolerance = 1e-12) const;
    /// Whether \f$A^2=A\f$ to a relative `tolerance`: a selection (on the table alone, only 0 and 1).
    bool is_selection(real tolerance = 1e-12) const;
    /// The kind: unitary if is_unitary(), else selection if is_selection(), else invertible.
    Kind kind(real tolerance = 1e-12) const;

    /// \brief The operator applied to a function of \f$x\f$, given as a concept `f` with no \f$p\f$: \f$A\,f(x)\f$.
    ///
    /// It is the product \f$A\,f\f$ brought to the standard order, with the terms that still carry a \f$p\f$ dropped,
    /// because they act on the constant 1 and vanish. The result is again a function of \f$x\f$ (a concept with no \f$p\f$).
    Concept act(const Concept& f) const;

    /// \brief The implementation, \f$Q_{\mathrm{mat}}\f$, of this generator on a `family` of functions that it carries into itself:
    /// the matrix \f$M\f$ with \f$Q f_j=\sum_i M_{ij}f_i\f$ (column \f$j\f$ is the image of \f$f_j\f$ on the family).
    ///
    /// The functions are concepts with no \f$p\f$ on the same coordinates. Each image act() is written on the family by least
    /// squares on the coefficient vectors over the union of their monomials (normal equations, solved by elimination with
    /// pivoting; the family must be independent). The relative remainder, \f$|QF-FM|/|QF|\f$, must be below `tolerance`, or the
    /// family is not carried into itself and `std::invalid_argument` says so with the remainder: the turn carries \f$\{x,y\}\f$
    /// into itself and gives the matrix with rows \f$(0,1)\f$ and \f$(-1,0)\f$, and it does not carry \f$\{x\}\f$ alone.
    Matrix implementation(const std::vector<Concept>& family, real tolerance = 1e-10) const;

    /// \brief The law, \f$Q_{\mathrm{law}}=m(Q)\f$, of this generator with the implementation `matrix`: the minimal polynomial
    /// \f$m\f$ of the matrix, monic, taken in the generator, so that the law annihilates every function of the family.
    ///
    /// \f$m\f$ is found as the first power \f$M^k\f$ that is a combination of \f$1,M,\dots,M^{k-1}\f$ (least squares on the
    /// entries, to the relative `tolerance`), \f$m(\lambda)=\lambda^k-\sum_{j<k}c_j\lambda^j\f$; the law is then
    /// \f$Q^k-\sum_j c_jQ^j\f$, with \f$Q^0=1\f$. For the shift \f$p\f$ with the matrix of \eq{C-sine} on \f$(F,F')\f$, rows
    /// \f$(0,1)\f$ and \f$(-\omega^2,0)\f$, it is \f$p^2+\omega^2\f$, the sine(); the roots of \f$m\f$ are the spectrum, the part of
    /// the matrix that does not depend on the representation.
    Concept law(const Matrix& matrix, real tolerance = 1e-10) const;
    /// The law of this generator on a `family` of functions that it carries into itself: law() of implementation().
    /// The turn on \f$\{x,y\}\f$ gives \f$Q^2+1\f$; the dilation on the quadratics gives \f$Q-2\f$; the shift on \f$\{1,x,x^2\}\f$ gives \f$p^3\f$.
    Concept law(const std::vector<Concept>& family, real tolerance = 1e-10) const;

    /// \brief The same operator written with every \f$p\f$ to the left of every \f$x\f$ (the language P of
    /// `polynomial_concepts.md` section 8c, G9): the table of the \f$d_{ab}\f$ in \f$A=\sum_{a,b}d_{ab}\,p^b x^a\f$.
    ///
    /// Computed from \f$[p,x]=1\f$ alone, coordinate by coordinate,
    /// \f$x^ap^b=\sum_{k=0}^{\min(a,b)}(-1)^k\binom ak\frac{b!}{(b-k)!}\;p^{b-k}x^{a-k}\f$,
    /// and undone without loss by from_p_left(). In the table returned the key `(x: a, p: b)` means \f$p^bx^a\f$.
    Table p_left() const;
    /// The operator whose table, read with every \f$p\f$ to the left (`(x: a, p: b)` meaning \f$p^bx^a\f$), is `table`: the inverse of p_left().
    static Concept from_p_left(int n, const Table& table);

    /// \brief The operator as text, highest degree first: `x p_y - y p_x`, `p^2 + 1.69`, `4 x p + 2`.
    ///
    /// The coordinates are named `x` (one), `x, y` (two), `x, y, z` (three) or `x1, x2, ...`, unless `names` gives them;
    /// the derivatives are `p` (one coordinate) or `p_x, p_y, ...`.
    std::string str(const std::vector<std::string>& names = {}) const;

private:
    int n_;         ///< The number of coordinates.
    Table table_;   ///< The coefficients, with no zero kept.
    /// Drop the coefficients that are exactly zero.
    void drop_zeros();
};

// ---------------------------------------------------------------- the algebra as free functions
/// The sum of two operators (on the same number of coordinates).
Concept operator+(Concept A, const Concept& B);
/// The difference of two operators.
Concept operator-(Concept A, const Concept& B);
/// The product \f$AB\f$ in the standard order, by the rule of the product.
Concept operator*(const Concept& A, const Concept& B);
/// A number times an operator.
Concept operator*(real c, Concept A);
/// An operator times a number.
Concept operator*(Concept A, real c);
/// An operator plus a number (times the constant 1): \f$p^2+\omega^2\f$ is `p * p + omega * omega`.
Concept operator+(Concept A, real c);
/// A number plus an operator.
Concept operator+(real c, Concept A);
/// An operator minus a number.
Concept operator-(Concept A, real c);
/// A number minus an operator.
Concept operator-(real c, const Concept& A);
/// The commutator \f$[A,B]=AB-BA\f$.
Concept commutator(const Concept& A, const Concept& B);
/// The power \f$A^k\f$, \f$k\ge0\f$.
Concept pow(const Concept& A, int k);
/// The largest difference of a coefficient between two operators, \f$\max_{ab}|c_{ab}-c'_{ab}|\f$.
real distance(const Concept& A, const Concept& B);
/// Equal tables, coefficient by coefficient, exactly.
bool operator==(const Concept& A, const Concept& B);
/// Different tables.
inline bool operator!=(const Concept& A, const Concept& B) { return !(A == B); }

}  // namespace conceptsai
