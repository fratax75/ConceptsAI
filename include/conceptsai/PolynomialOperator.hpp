/// \file PolynomialOperator.hpp
/// \brief The class PolynomialOperator: an operator kept as a polynomial in the coordinates \f$x\f$ and the derivatives \f$p\f$, with the exact algebra.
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
/// A small dense matrix, `matrix[i][j]` (row `i`, column `j`): the matrix of an operator on a finite family of functions.
using Matrix = std::vector<std::vector<real>>;

/// \brief An operator kept as a polynomial in the coordinates \f$x\f$ and the derivatives \f$p=\partial_x\f$: the table of its
/// coefficients, on which sums, products and commutators are exact (`polynomial_concepts.md`, section 1).
///
/// This is the general object, with no meaning attached: any element of the algebra of polynomial differential operators
/// (the algebra of Weyl). The meanings are given by the classes built on it. A `Concept` is a generator \f$Q_{\mathrm{op}}\f$,
/// of degree one in \f$p\f$, with its law \f$Q_{\mathrm{law}}\f$, a polynomial in the generator; the operators of the game of
/// \eq{C-operator}, \f$Dp^2+\ell\f$, of degree two in \f$p\f$, are operators of this class as well, and so are the functions of
/// \f$x\f$, which are the tables with no \f$p\f$. An operator is written with every \f$x\f$ to the left of every \f$p\f$,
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
/// Examples, on the plane: the shift along \f$x\f$ is \f$p_x\f$, the turn \f$J=x\,p_y-y\,p_x\f$, the dilation \f$x\,p_x+y\,p_y\f$,
/// a shear \f$x\,p_y\f$, the blur \f$p_x^2+p_y^2\f$, the law of the sine of \eq{C-sine} \f$p^2+\omega^2\f$; all are built from
/// x(), p() and one() with the operators of the algebra. The constants of structure \f$[J,p_x]=-p_y\f$, \f$[J,p_y]=p_x\f$,
/// \f$[p_x,p_y]=0\f$ come out of the table.
///
/// A function of \f$x\f$ alone is a table with no \f$p\f$, and an operator acts on it by apply(): the product, with the
/// terms that still carry a \f$p\f$ dropped, since they vanish on the constant 1. So \f$(p^2+\omega^2)\f$ applied to the
/// series of \f$\cos\omega x\f$ gives zero, term by term. This is the action in the one representation this class knows,
/// the monomials; the action on a record, in a grid or in a basis, is the business of `Implementation`.
///
/// What is not here yet, by the plan: a matrix on the channels, for colour, and coefficients that are functions of the
/// coordinate in a chosen basis (monomials first).
class PolynomialOperator {
public:
    /// The zero operator on `n` coordinates.
    explicit PolynomialOperator(int n = 1);
    /// An operator from its table; every monomial of the table must have `n` coordinates.
    PolynomialOperator(int n, Table table);

    // ------------------------------------------------------------ the elements from which every operator is built
    /// The constant 1 on `n` coordinates.
    static PolynomialOperator one(int n = 1);
    /// The coordinate \f$x_i\f$ (multiplication by it), `i` counted from 0.
    static PolynomialOperator x(int i = 0, int n = 1);
    /// The derivative \f$p_i=\partial/\partial x_i\f$, the generator of the shifts along \f$x_i\f$: \f$e^{sp_i}f(x)=f(x+s\,e_i)\f$.
    static PolynomialOperator p(int i = 0, int n = 1);
    /// One term, \f$c\,x^a p^b\f$.
    static PolynomialOperator monomial(const std::vector<int>& a, const std::vector<int>& b, real c = 1);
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
    /// The largest coefficient in absolute value (0 for the zero operator).
    real largest() const;
    /// A copy with the coefficients smaller than `tolerance` in absolute value dropped: for the dust of a cancellation.
    PolynomialOperator cleaned(real tolerance = 1e-14) const;

    // ------------------------------------------------------------ the algebra
    /// Add \f$c\,x^ap^b\f$ to the table.
    PolynomialOperator& add(const Monomial& m, real c);
    /// Minus the operator.
    PolynomialOperator operator-() const;
    /// Add another operator, term by term.
    PolynomialOperator& operator+=(const PolynomialOperator& other);
    /// Subtract another operator, term by term.
    PolynomialOperator& operator-=(const PolynomialOperator& other);
    /// Multiply every coefficient by `c`.
    PolynomialOperator& operator*=(real c);

    /// \brief The formal adjoint, \f$A^\dagger\f$, with the flat measure: \f$x^\dagger=x\f$, \f$p^\dagger=-p\f$, so that
    /// \f$(x^ap^b)^\dagger=(-1)^{|b|}p^bx^a\f$, brought back to the standard order by the rule of the product.
    ///
    /// A shift or a turn has \f$A^\dagger=-A\f$ and generates a unitary flow; the dilation \f$xp\f$ has
    /// \f$(xp)^\dagger=-xp-1\f$ and does not (\f$xp+\tfrac12\f$ does); \f$p^2+\omega^2\f$ is self-adjoint. `Concept` reads its kind from this.
    PolynomialOperator adjoint() const;
    /// Whether \f$A^\dagger=-A\f$ to a relative `tolerance`: the exponential of such an operator keeps the norm.
    bool is_unitary(real tolerance = 1e-12) const;
    /// Whether \f$A^\dagger=A\f$ to a relative `tolerance`.
    bool is_selfadjoint(real tolerance = 1e-12) const;

    /// \brief The operator applied to a function of \f$x\f$, given as an operator `f` with no \f$p\f$: \f$A\,f(x)\f$.
    ///
    /// It is the product \f$A\,f\f$ brought to the standard order, with the terms that still carry a \f$p\f$ dropped,
    /// because they act on the constant 1 and vanish. The result is again a function of \f$x\f$ (a table with no \f$p\f$).
    PolynomialOperator apply(const PolynomialOperator& f) const;

    /// \brief The same operator written with every \f$p\f$ to the left of every \f$x\f$ (the language P of
    /// `polynomial_concepts.md` section 8c, G9): the table of the \f$d_{ab}\f$ in \f$A=\sum_{a,b}d_{ab}\,p^b x^a\f$.
    ///
    /// Computed from \f$[p,x]=1\f$ alone, coordinate by coordinate,
    /// \f$x^ap^b=\sum_{k=0}^{\min(a,b)}(-1)^k\binom ak\frac{b!}{(b-k)!}\;p^{b-k}x^{a-k}\f$,
    /// and undone without loss by from_p_left(). In the table returned the key `(x: a, p: b)` means \f$p^bx^a\f$.
    Table p_left() const;
    /// The operator whose table, read with every \f$p\f$ to the left (`(x: a, p: b)` meaning \f$p^bx^a\f$), is `table`: the inverse of p_left().
    static PolynomialOperator from_p_left(int n, const Table& table);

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
PolynomialOperator operator+(PolynomialOperator A, const PolynomialOperator& B);
/// The difference of two operators.
PolynomialOperator operator-(PolynomialOperator A, const PolynomialOperator& B);
/// The product \f$AB\f$ in the standard order, by the rule of the product.
PolynomialOperator operator*(const PolynomialOperator& A, const PolynomialOperator& B);
/// A number times an operator.
PolynomialOperator operator*(real c, PolynomialOperator A);
/// An operator times a number.
PolynomialOperator operator*(PolynomialOperator A, real c);
/// An operator plus a number (times the constant 1): \f$p^2+\omega^2\f$ is `p * p + omega * omega`.
PolynomialOperator operator+(PolynomialOperator A, real c);
/// A number plus an operator.
PolynomialOperator operator+(real c, PolynomialOperator A);
/// An operator minus a number.
PolynomialOperator operator-(PolynomialOperator A, real c);
/// A number minus an operator.
PolynomialOperator operator-(real c, const PolynomialOperator& A);
/// The commutator \f$[A,B]=AB-BA\f$.
PolynomialOperator commutator(const PolynomialOperator& A, const PolynomialOperator& B);
/// The power \f$A^k\f$, \f$k\ge0\f$.
PolynomialOperator pow(const PolynomialOperator& A, int k);
/// The largest difference of a coefficient between two operators, \f$\max_{ab}|c_{ab}-c'_{ab}|\f$.
real distance(const PolynomialOperator& A, const PolynomialOperator& B);
/// Equal tables, coefficient by coefficient, exactly.
bool operator==(const PolynomialOperator& A, const PolynomialOperator& B);
/// Different tables.
inline bool operator!=(const PolynomialOperator& A, const PolynomialOperator& B) { return !(A == B); }

}  // namespace conceptsai
