/// \file PolynomialOperator.cpp
/// \brief The class PolynomialOperator: the rule of the product and what follows from it.
#include "conceptsai/PolynomialOperator.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>

namespace conceptsai {

// ---------------------------------------------------------------- helpers on exponents (not part of the interface)
namespace {

/// The number of coordinates of two operators, which must agree.
int same_coordinates(const PolynomialOperator& A, const PolynomialOperator& B) {
    if (A.coordinates() != B.coordinates())
        throw std::invalid_argument("PolynomialOperator: the two operators have different numbers of coordinates");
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
PolynomialOperator::PolynomialOperator(int n) : n_(n) {
    if (n < 1) throw std::invalid_argument("PolynomialOperator: at least one coordinate");
}

PolynomialOperator::PolynomialOperator(int n, Table table) : n_(n), table_(std::move(table)) {
    if (n < 1) throw std::invalid_argument("PolynomialOperator: at least one coordinate");
    for (const auto& [m, c] : table_)
        if (m.coordinates() != n || static_cast<int>(m.p.size()) != n)
            throw std::invalid_argument("PolynomialOperator: a monomial of the table has the wrong number of coordinates");
    drop_zeros();
}

PolynomialOperator PolynomialOperator::one(int n) { return monomial(std::vector<int>(n, 0), std::vector<int>(n, 0), 1); }

PolynomialOperator PolynomialOperator::x(int i, int n) {
    std::vector<int> a(n, 0), b(n, 0);
    a.at(i) = 1;
    return monomial(a, b, 1);
}

PolynomialOperator PolynomialOperator::p(int i, int n) {
    std::vector<int> a(n, 0), b(n, 0);
    b.at(i) = 1;
    return monomial(a, b, 1);
}

PolynomialOperator PolynomialOperator::monomial(const std::vector<int>& a, const std::vector<int>& b, real c) {
    if (a.size() != b.size()) throw std::invalid_argument("PolynomialOperator::monomial: a and b must have the same length");
    PolynomialOperator A(static_cast<int>(a.size()));
    A.add(Monomial{a, b}, c);
    return A;
}

// ---------------------------------------------------------------- what it holds
real PolynomialOperator::coefficient(const std::vector<int>& a, const std::vector<int>& b) const {
    const auto it = table_.find(Monomial{a, b});
    return it == table_.end() ? 0 : it->second;
}

int PolynomialOperator::degree() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree());
    return d;
}

int PolynomialOperator::degree_x() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree_x());
    return d;
}

int PolynomialOperator::degree_p() const {
    int d = 0;
    for (const auto& [m, c] : table_) d = std::max(d, m.degree_p());
    return d;
}

real PolynomialOperator::largest() const {
    real l = 0;
    for (const auto& [m, c] : table_) l = std::max(l, std::fabs(c));
    return l;
}

PolynomialOperator PolynomialOperator::cleaned(real tolerance) const {
    PolynomialOperator A(n_);
    for (const auto& [m, c] : table_)
        if (std::fabs(c) >= tolerance) A.table_[m] = c;
    return A;
}

void PolynomialOperator::drop_zeros() {
    for (auto it = table_.begin(); it != table_.end();)
        it = (it->second == 0) ? table_.erase(it) : std::next(it);
}

// ---------------------------------------------------------------- the algebra
PolynomialOperator& PolynomialOperator::add(const Monomial& m, real c) {
    if (m.coordinates() != n_ || static_cast<int>(m.p.size()) != n_)
        throw std::invalid_argument("PolynomialOperator::add: the monomial has the wrong number of coordinates");
    const real sum = (table_[m] += c);
    if (sum == 0) table_.erase(m);
    return *this;
}

PolynomialOperator PolynomialOperator::operator-() const {
    PolynomialOperator A(n_);
    for (const auto& [m, c] : table_) A.table_[m] = -c;
    return A;
}

PolynomialOperator& PolynomialOperator::operator+=(const PolynomialOperator& other) {
    same_coordinates(*this, other);
    for (const auto& [m, c] : other.table_) add(m, c);
    return *this;
}

PolynomialOperator& PolynomialOperator::operator-=(const PolynomialOperator& other) {
    same_coordinates(*this, other);
    for (const auto& [m, c] : other.table_) add(m, -c);
    return *this;
}

PolynomialOperator& PolynomialOperator::operator*=(real c) {
    for (auto& [m, coefficient] : table_) coefficient *= c;
    drop_zeros();
    return *this;
}

PolynomialOperator operator+(PolynomialOperator A, const PolynomialOperator& B) { return A += B; }
PolynomialOperator operator-(PolynomialOperator A, const PolynomialOperator& B) { return A -= B; }
PolynomialOperator operator*(real c, PolynomialOperator A) { return A *= c; }
PolynomialOperator operator*(PolynomialOperator A, real c) { return A *= c; }
PolynomialOperator operator+(PolynomialOperator A, real c) { return A += c * PolynomialOperator::one(A.coordinates()); }
PolynomialOperator operator+(real c, PolynomialOperator A) { return A += c * PolynomialOperator::one(A.coordinates()); }
PolynomialOperator operator-(PolynomialOperator A, real c) { return A -= c * PolynomialOperator::one(A.coordinates()); }
PolynomialOperator operator-(real c, const PolynomialOperator& A) { return c * PolynomialOperator::one(A.coordinates()) - A; }

PolynomialOperator operator*(const PolynomialOperator& A, const PolynomialOperator& B) {
    const int n = same_coordinates(A, B);
    PolynomialOperator C(n);
    // (x^a p^b)(x^c p^d) = x^a (p^b x^c) p^d, with p^b x^c moved by the rule: each way k gives x^{a+c-k} p^{b+d-k}.
    for (const auto& [m1, u] : A.table())
        for (const auto& [m2, v] : B.table())
            for (const Move& move : moves(m1.p, m2.x, +1))
                C.add(Monomial{minus(plus(m1.x, m2.x), move.k), minus(plus(m1.p, m2.p), move.k)}, u * v * move.factor);
    return C;
}

PolynomialOperator commutator(const PolynomialOperator& A, const PolynomialOperator& B) { return A * B - B * A; }

PolynomialOperator pow(const PolynomialOperator& A, int k) {
    if (k < 0) throw std::invalid_argument("pow: a negative power of a concept");
    PolynomialOperator P = PolynomialOperator::one(A.coordinates());
    for (int i = 0; i < k; ++i) P = P * A;
    return P;
}

real distance(const PolynomialOperator& A, const PolynomialOperator& B) {
    same_coordinates(A, B);
    return (A - B).largest();
}

bool operator==(const PolynomialOperator& A, const PolynomialOperator& B) {
    return A.coordinates() == B.coordinates() && A.table() == B.table();
}

// ---------------------------------------------------------------- the two orders and the adjoint
Table PolynomialOperator::p_left() const {
    Table left;
    // x^a p^b = sum_k (-1)^k C(a,k) b!/(b-k)! p^{b-k} x^{a-k}: the key (x: a-k, p: b-k) means p^{b-k} x^{a-k}.
    for (const auto& [m, c] : table_)
        for (const Move& move : moves(m.x, m.p, -1)) {
            const Monomial key{minus(m.x, move.k), minus(m.p, move.k)};
            if ((left[key] += c * move.factor) == 0) left.erase(key);
        }
    return left;
}

PolynomialOperator PolynomialOperator::from_p_left(int n, const Table& table) {
    PolynomialOperator A(n);
    // p^b x^a = sum_k C(b,k) a!/(a-k)! x^{a-k} p^{b-k}: the rule of the product itself.
    for (const auto& [m, c] : table)
        for (const Move& move : moves(m.p, m.x, +1))
            A.add(Monomial{minus(m.x, move.k), minus(m.p, move.k)}, c * move.factor);
    return A;
}

PolynomialOperator PolynomialOperator::adjoint() const {
    // (x^a p^b)^dagger = (p^dagger)^b (x^dagger)^a = (-1)^|b| p^b x^a, a table with p on the left; then the standard order.
    Table left;
    for (const auto& [m, c] : table_) left[m] = (m.degree_p() % 2 == 1 ? -c : c);
    return from_p_left(n_, left);
}

bool PolynomialOperator::is_unitary(real tolerance) const { return distance(adjoint(), -*this) <= tolerance * largest(); }

bool PolynomialOperator::is_selfadjoint(real tolerance) const { return distance(adjoint(), *this) <= tolerance * largest(); }

// ---------------------------------------------------------------- the action on a function of x
PolynomialOperator PolynomialOperator::apply(const PolynomialOperator& f) const {
    if (f.degree_p() != 0) throw std::invalid_argument("PolynomialOperator::apply: the function must be a concept with no p");
    const PolynomialOperator product = *this * f;
    PolynomialOperator result(n_);
    for (const auto& [m, c] : product.table())
        if (m.degree_p() == 0) result.add(m, c);
    return result;
}

// ---------------------------------------------------------------- text
std::string PolynomialOperator::str(const std::vector<std::string>& names) const {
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
