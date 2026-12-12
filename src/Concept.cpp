/// \file Concept.cpp
/// \brief The class Concept: the rule of the product and what follows from it.
#include "conceptsai/Concept.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>

namespace conceptsai {

// ---------------------------------------------------------------- helpers on exponents (not part of the interface)
namespace {

/// The number of coordinates of two operators, which must agree.
int same_coordinates(const Concept& A, const Concept& B) {
    if (A.coordinates() != B.coordinates())
        throw std::invalid_argument("Concept: the two operators have different numbers of coordinates");
    return A.coordinates();
}

/// Exponents added, coordinate by coordinate.
std::vector<int> plus(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> c(a.size());
    for (size_t i = 0; i < a.size(); ++i) c[i] = a[i] + b[i];
    return c;
}

/// Exponents subtracted, coordinate by coordinate.
std::vector<int> minus(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> c(a.size());
    for (size_t i = 0; i < a.size(); ++i) c[i] = a[i] - b[i];
    return c;
}

/// The binomial coefficient \f$\binom nk\f$, exact in a double for the small exponents of a table.
real binomial(int n, int k) {
    real b = 1;
    for (int i = 1; i <= k; ++i) b = b * (n - k + i) / i;
    return b;
}

/// The falling factorial \f$c!/(c-k)!=c(c-1)\cdots(c-k+1)\f$.
real falling(int c, int k) {
    real f = 1;
    for (int i = 0; i < k; ++i) f *= (c - i);
    return f;
}

/// One way of moving a power past another: the exponents `k` taken from both, with its factor.
struct Move {
    std::vector<int> k;  ///< \f$k_i\f$ for each coordinate, \f$0\le k_i\le\min(\text{left}_i,\text{right}_i)\f$.
    real factor;         ///< \f$\prod_i \text{sign}^{k_i}\binom{\text{left}_i}{k_i}\frac{\text{right}_i!}{(\text{right}_i-k_i)!}\f$.
};

/// \brief All the ways of moving a power with exponents `left` through a power with exponents `right`.
///
/// For \f$p^b\,x^c\f$ (`left` = b, `right` = c, `sign` = +1) this is the rule of the product,
/// \f$p^bx^c=\sum_k\binom bk\frac{c!}{(c-k)!}\,x^{c-k}p^{b-k}\f$; for \f$x^ap^b\f$ moved to the other order
/// (`left` = a, `right` = b, `sign` = -1) it is \f$x^ap^b=\sum_k(-1)^k\binom ak\frac{b!}{(b-k)!}\,p^{b-k}x^{a-k}\f$.
/// Each coordinate has its own sum, and the list holds every combination of the \f$k_i\f$.
std::vector<Move> moves(const std::vector<int>& left, const std::vector<int>& right, int sign) {
    std::vector<Move> list{Move{{}, 1}};
    for (size_t i = 0; i < left.size(); ++i) {
        std::vector<Move> longer;
        for (const Move& m : list)
            for (int k = 0; k <= std::min(left[i], right[i]); ++k) {
                Move next = m;
                next.k.push_back(k);
                next.factor *= (sign < 0 && k % 2 == 1 ? -1 : 1) * binomial(left[i], k) * falling(right[i], k);
                longer.push_back(next);
            }
        list = longer;
    }
    return list;
}

/// The default names of the coordinates: x; x, y; x, y, z; or x1, x2, ...
std::vector<std::string> default_names(int n) {
    if (n == 1) return {"x"};
    if (n == 2) return {"x", "y"};
    if (n == 3) return {"x", "y", "z"};
    std::vector<std::string> names;
    for (int i = 1; i <= n; ++i) names.push_back("x" + std::to_string(i));
    return names;
}

/// A number as text, with up to ten significant digits: `2`, `1.69`, `0.3333333333`.
std::string number(real c) {
    std::ostringstream s;
    s.precision(10);
    s << c;
    return s.str();
}

}  // namespace

// ---------------------------------------------------------------- Monomial
int Monomial::degree() const { return degree_x() + degree_p(); }

int Monomial::degree_x() const {
    int d = 0;
    for (int a : x) d += a;
    return d;
}

int Monomial::degree_p() const {
    int d = 0;
    for (int b : p) d += b;
    return d;
}

bool Monomial::operator<(const Monomial& other) const {
    if (degree() != other.degree()) return degree() < other.degree();
    if (degree_p() != other.degree_p()) return degree_p() < other.degree_p();
    if (x != other.x) return x < other.x;
    return p < other.p;
}

// ---------------------------------------------------------------- construction
Concept::Concept(int n) : n_(n) {
    if (n < 1) throw std::invalid_argument("Concept: at least one coordinate");
}

Concept::Concept(int n, Table table) : n_(n), table_(std::move(table)) {
    if (n < 1) throw std::invalid_argument("Concept: at least one coordinate");
    for (const auto& [m, c] : table_)
        if (m.coordinates() != n || static_cast<int>(m.p.size()) != n)
            throw std::invalid_argument("Concept: a monomial of the table has the wrong number of coordinates");
    drop_zeros();
}

Concept Concept::one(int n) { return monomial(std::vector<int>(n, 0), std::vector<int>(n, 0), 1); }

Concept Concept::x(int i, int n) {
    std::vector<int> a(n, 0), b(n, 0);
    a.at(i) = 1;
    return monomial(a, b, 1);
}

Concept Concept::p(int i, int n) {
    std::vector<int> a(n, 0), b(n, 0);
    b.at(i) = 1;
    return monomial(a, b, 1);
}

Concept Concept::monomial(const std::vector<int>& a, const std::vector<int>& b, real c) {
    if (a.size() != b.size()) throw std::invalid_argument("Concept::monomial: a and b must have the same length");
    Concept A(static_cast<int>(a.size()));
    A.add(Monomial{a, b}, c);
    return A;
}

Concept Concept::turn(int i, int j, int n) { return x(i, n) * p(j, n) - x(j, n) * p(i, n); }

Concept Concept::dilation(int n) {
    Concept D(n);
    for (int i = 0; i < n; ++i) D += x(i, n) * p(i, n);
    return D;
}

Concept Concept::shear(int i, int j, int n) { return x(i, n) * p(j, n); }

Concept Concept::blur(int n) {
    Concept L(n);
    for (int i = 0; i < n; ++i) L += p(i, n) * p(i, n);
    return L;
}

Concept Concept::sine(real omega) { return p() * p() + omega * omega; }

// ---------------------------------------------------------------- what it holds
real Concept::coefficient(const std::vector<int>& a, const std::vector<int>& b) const {
    const auto it = table_.find(Monomial{a, b});
    return it == table_.end() ? 0 : it->second;
}

int Concept::degree() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree());
    return d;
}

int Concept::degree_x() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree_x());
    return d;
}

int Concept::degree_p() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree_p());
    return d;
}

real Concept::largest() const {
    real l = 0;
    for (const auto& [m, c] : table_) l = std::max(l, std::fabs(c));
    return l;
}

Concept Concept::cleaned(real tolerance) const {
    Concept A(n_);
    for (const auto& [m, c] : table_)
        if (std::fabs(c) >= tolerance) A.table_[m] = c;
    return A;
}

void Concept::drop_zeros() {
    for (auto it = table_.begin(); it != table_.end();)
        it = (it->second == 0) ? table_.erase(it) : std::next(it);
}

// ---------------------------------------------------------------- the algebra
Concept& Concept::add(const Monomial& m, real c) {
    if (m.coordinates() != n_ || static_cast<int>(m.p.size()) != n_)
        throw std::invalid_argument("Concept::add: the monomial has the wrong number of coordinates");
    const real sum = (table_[m] += c);
    if (sum == 0) table_.erase(m);
    return *this;
}

Concept Concept::operator-() const {
    Concept A(n_);
    for (const auto& [m, c] : table_) A.table_[m] = -c;
    return A;
}

Concept& Concept::operator+=(const Concept& other) {
    same_coordinates(*this, other);
    for (const auto& [m, c] : other.table_) add(m, c);
    return *this;
}

Concept& Concept::operator-=(const Concept& other) {
    same_coordinates(*this, other);
    for (const auto& [m, c] : other.table_) add(m, -c);
    return *this;
}

Concept& Concept::operator*=(real c) {
    for (auto& [m, coefficient] : table_) coefficient *= c;
    drop_zeros();
    return *this;
}

Concept operator+(Concept A, const Concept& B) { return A += B; }
Concept operator-(Concept A, const Concept& B) { return A -= B; }
Concept operator*(real c, Concept A) { return A *= c; }
Concept operator*(Concept A, real c) { return A *= c; }
Concept operator+(Concept A, real c) { return A += c * Concept::one(A.coordinates()); }
Concept operator+(real c, Concept A) { return A += c * Concept::one(A.coordinates()); }
Concept operator-(Concept A, real c) { return A -= c * Concept::one(A.coordinates()); }
Concept operator-(real c, const Concept& A) { return c * Concept::one(A.coordinates()) - A; }

Concept operator*(const Concept& A, const Concept& B) {
    const int n = same_coordinates(A, B);
    Concept C(n);
    // (x^a p^b)(x^c p^d) = x^a (p^b x^c) p^d, with p^b x^c moved by the rule: each way k gives x^{a+c-k} p^{b+d-k}.
    for (const auto& [m1, u] : A.table())
        for (const auto& [m2, v] : B.table())
            for (const Move& move : moves(m1.p, m2.x, +1))
                C.add(Monomial{minus(plus(m1.x, m2.x), move.k), minus(plus(m1.p, m2.p), move.k)}, u * v * move.factor);
    return C;
}

Concept commutator(const Concept& A, const Concept& B) { return A * B - B * A; }

Concept pow(const Concept& A, int k) {
    if (k < 0) throw std::invalid_argument("pow: a negative power of a concept");
    Concept P = Concept::one(A.coordinates());
    for (int i = 0; i < k; ++i) P = P * A;
    return P;
}

real distance(const Concept& A, const Concept& B) {
    same_coordinates(A, B);
    return (A - B).largest();
}

bool operator==(const Concept& A, const Concept& B) {
    return A.coordinates() == B.coordinates() && A.table() == B.table();
}

// ---------------------------------------------------------------- the adjoint and the kind
Table Concept::p_left() const {
    Table left;
    // x^a p^b = sum_k (-1)^k C(a,k) b!/(b-k)! p^{b-k} x^{a-k}: the key (x: a-k, p: b-k) means p^{b-k} x^{a-k}.
    for (const auto& [m, c] : table_)
        for (const Move& move : moves(m.x, m.p, -1)) {
            const Monomial key{minus(m.x, move.k), minus(m.p, move.k)};
            if ((left[key] += c * move.factor) == 0) left.erase(key);
        }
    return left;
}

Concept Concept::from_p_left(int n, const Table& table) {
    Concept A(n);
    // p^b x^a = sum_k C(b,k) a!/(a-k)! x^{a-k} p^{b-k}: the rule of the product itself.
    for (const auto& [m, c] : table)
        for (const Move& move : moves(m.p, m.x, +1))
            A.add(Monomial{minus(m.x, move.k), minus(m.p, move.k)}, c * move.factor);
    return A;
}

Concept Concept::adjoint() const {
    // (x^a p^b)^dagger = (p^dagger)^b (x^dagger)^a = (-1)^|b| p^b x^a, a table with p on the left; then the standard order.
    Table left;
    for (const auto& [m, c] : table_) left[m] = (m.degree_p() % 2 == 1 ? -c : c);
    return from_p_left(n_, left);
}

bool Concept::is_unitary(real tolerance) const { return distance(adjoint(), -*this) <= tolerance * largest(); }

bool Concept::is_selfadjoint(real tolerance) const { return distance(adjoint(), *this) <= tolerance * largest(); }

bool Concept::is_selection(real tolerance) const {
    return distance(*this * *this, *this) <= tolerance * std::max(largest(), largest() * largest());
}

Concept::Kind Concept::kind(real tolerance) const {
    if (is_unitary(tolerance)) return Kind::unitary;
    if (is_selection(tolerance)) return Kind::selection;
    return Kind::invertible;
}

// ---------------------------------------------------------------- the action on a function of x
Concept Concept::act(const Concept& f) const {
    if (f.degree_p() != 0) throw std::invalid_argument("Concept::act: the function must be a concept with no p");
    const Concept product = *this * f;
    Concept result(n_);
    for (const auto& [m, c] : product.table())
        if (m.degree_p() == 0) result.add(m, c);
    return result;
}

// ---------------------------------------------------------------- the implementation and the law of a generator
namespace {

/// Least squares for a small dense problem: the `m` coefficients `c` that bring `sum_j c_j a[j]` closest to `b`, with
/// `a[j]` and `b` vectors of the same length. Normal equations, solved by elimination with partial pivoting; the
/// remainder returned is relative, `|sum_j c_j a[j] - b| / |b|` (0 when `b` is zero). Throws when the `a[j]` are dependent.
std::vector<real> least_squares(const std::vector<std::vector<real>>& a, const std::vector<real>& b, real& remainder) {
    const int m = static_cast<int>(a.size());
    std::vector<std::vector<real>> G(m, std::vector<real>(m + 1, 0));   // the normal equations, with the right-hand side as column m
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j)
            for (std::size_t r = 0; r < b.size(); ++r) G[i][j] += a[i][r] * a[j][r];
        for (std::size_t r = 0; r < b.size(); ++r) G[i][m] += a[i][r] * b[r];
    }
    real scale = 0;
    for (int i = 0; i < m; ++i) scale = std::max(scale, std::abs(G[i][i]));
    for (int k = 0; k < m; ++k) {                                         // elimination with the largest pivot of the column
        int pivot = k;
        for (int i = k + 1; i < m; ++i) if (std::abs(G[i][k]) > std::abs(G[pivot][k])) pivot = i;
        std::swap(G[k], G[pivot]);
        if (std::abs(G[k][k]) <= 1e-13 * scale) throw std::invalid_argument("Concept: the family of functions is dependent");
        for (int i = 0; i < m; ++i) {
            if (i == k) continue;
            const real f = G[i][k] / G[k][k];
            for (int j = k; j <= m; ++j) G[i][j] -= f * G[k][j];
        }
    }
    std::vector<real> c(m);
    for (int i = 0; i < m; ++i) c[i] = G[i][m] / G[i][i];
    real left = 0, size = 0;
    for (std::size_t r = 0; r < b.size(); ++r) {
        real value = -b[r];
        for (int j = 0; j < m; ++j) value += c[j] * a[j][r];
        left += value * value;
        size += b[r] * b[r];
    }
    remainder = size > 0 ? std::sqrt(left / size) : 0;
    return c;
}

/// The coefficient vector of a concept over a list of monomials (zero where the monomial is not in its table).
std::vector<real> coefficients(const Concept& A, const std::vector<Monomial>& monomials) {
    std::vector<real> v(monomials.size(), 0);
    for (std::size_t r = 0; r < monomials.size(); ++r) v[r] = A.coefficient(monomials[r].x, monomials[r].p);
    return v;
}

}  // namespace

Matrix Concept::implementation(const std::vector<Concept>& family, real tolerance) const {
    const int m = static_cast<int>(family.size());
    if (m == 0) throw std::invalid_argument("Concept::implementation: an empty family");
    std::vector<Concept> images;
    std::set<Monomial> seen;
    for (const Concept& f : family) {
        if (f.coordinates() != n_) throw std::invalid_argument("Concept::implementation: a function on another number of coordinates");
        if (f.degree_p() != 0) throw std::invalid_argument("Concept::implementation: the family must be functions, concepts with no p");
        images.push_back(act(f));
        for (const auto& [mono, c] : f.table()) seen.insert(mono);
        for (const auto& [mono, c] : images.back().table()) seen.insert(mono);
    }
    const std::vector<Monomial> monomials(seen.begin(), seen.end());
    std::vector<std::vector<real>> basis;
    for (const Concept& f : family) basis.push_back(coefficients(f, monomials));
    Matrix M(m, std::vector<real>(m, 0));
    for (int j = 0; j < m; ++j) {                 // column j: the image of f_j on the family
        real remainder = 0;
        const std::vector<real> column = least_squares(basis, coefficients(images[j], monomials), remainder);
        if (remainder > tolerance) {
            std::ostringstream why;
            why << "Concept::implementation: the generator does not carry the family into itself (relative remainder "
                << remainder << " on function " << j << ")";
            throw std::invalid_argument(why.str());
        }
        for (int i = 0; i < m; ++i) M[i][j] = column[i];
    }
    return M;
}

Concept Concept::law(const Matrix& matrix, real tolerance) const {
    const int m = static_cast<int>(matrix.size());
    if (m == 0) throw std::invalid_argument("Concept::law: an empty matrix");
    for (const auto& row : matrix)
        if (static_cast<int>(row.size()) != m) throw std::invalid_argument("Concept::law: the matrix must be square");
    // the powers of the matrix as vectors of their entries: 1, M, M^2, ...
    std::vector<std::vector<real>> powers;
    std::vector<std::vector<real>> power(m, std::vector<real>(m, 0));
    for (int i = 0; i < m; ++i) power[i][i] = 1;
    auto flat = [m](const std::vector<std::vector<real>>& P) {
        std::vector<real> v;
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) v.push_back(P[i][j]);
        return v;
    };
    for (int k = 1; k <= m; ++k) {
        powers.push_back(flat(power));
        std::vector<std::vector<real>> next(m, std::vector<real>(m, 0));   // M^k = M^{k-1} M
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) for (int l = 0; l < m; ++l) next[i][j] += power[i][l] * matrix[l][j];
        power = next;
        real remainder = 0;
        const std::vector<real> c = least_squares(powers, flat(power), remainder);
        if (remainder <= tolerance) {
            Concept law = pow(*this, k);
            for (int j = 0; j < k; ++j) law -= c[j] * pow(*this, j);
            return law.cleaned(tolerance * std::max(law.largest(), real(1)));
        }
    }
    throw std::logic_error("Concept::law: no polynomial of degree up to the size of the matrix annihilates it (impossible by Cayley-Hamilton)");
}

Concept Concept::law(const std::vector<Concept>& family, real tolerance) const {
    return law(implementation(family, tolerance), tolerance);
}

// ---------------------------------------------------------------- text
std::string Concept::str(const std::vector<std::string>& names) const {
    if (table_.empty()) return "0";
    const std::vector<std::string> xname = names.empty() ? default_names(n_) : names;
    std::vector<std::string> pname;
    for (int i = 0; i < n_; ++i) pname.push_back(n_ == 1 ? "p" : "p_" + xname[i]);

    std::string text;
    for (auto it = table_.rbegin(); it != table_.rend(); ++it) {  // highest degree first
        const auto& [m, c] = *it;
        std::string factors;
        for (int i = 0; i < n_; ++i)
            if (m.x[i] > 0) factors += (factors.empty() ? "" : " ") + xname[i] + (m.x[i] > 1 ? "^" + std::to_string(m.x[i]) : "");
        for (int i = 0; i < n_; ++i)
            if (m.p[i] > 0) factors += (factors.empty() ? "" : " ") + pname[i] + (m.p[i] > 1 ? "^" + std::to_string(m.p[i]) : "");
        const bool negative = c < 0;
        const real magnitude = std::fabs(c);
        std::string term = (magnitude == 1 && !factors.empty()) ? factors : number(magnitude) + (factors.empty() ? "" : " " + factors);
        if (text.empty()) text = (negative ? "-" : "") + term;
        else text += (negative ? " - " : " + ") + term;
    }
    return text;
}

}  // namespace conceptsai
