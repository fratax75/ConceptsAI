/// \file Concept.cpp
/// \brief The class Concept: the generator, its implementation on a family, and the law from it.
#include "conceptsai/Concept.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>

#include "conceptsai/tensor.hpp"

namespace conceptsai {

// ---------------------------------------------------------------- construction
Concept::Concept(PolynomialOperator op) : op_(std::move(op)), law_(op_.coordinates()) {}

Concept Concept::shift(int i, int n) { return Concept(PolynomialOperator::p(i, n)); }

Concept Concept::turn(int i, int j, int n) {
    using P = PolynomialOperator;
    return Concept(P::x(i, n) * P::p(j, n) - P::x(j, n) * P::p(i, n));
}

// ---------------------------------------------------------------- what it holds
const PolynomialOperator& Concept::law() const {
    if (!has_law_) throw std::logic_error("Concept::law: the law of this concept has not been set (set_law)");
    return law_;
}

PolynomialOperator Concept::annihilator() const {
    // law(Q) = m(unit Q) / unit^k with coefficients c~_j, so m(Q) = sum_j c~_j unit^{k-j} Q^j
    law();   // throws when not set
    const int k = static_cast<int>(coefficients_.size()) - 1;
    PolynomialOperator m(coordinates());
    for (int j = 0; j <= k; ++j) m += coefficients_[j] * std::pow(unit_, k - j) * pow(op_, j);
    return m.cleaned(1e-14 * std::max(m.largest(), real(1)));
}

Concept::Kind Concept::kind(real tolerance) const { return op_.is_unitary(tolerance) ? Kind::unitary : Kind::invertible; }

// ---------------------------------------------------------------- the implementation and the law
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
std::vector<real> coefficients(const PolynomialOperator& A, const std::vector<Monomial>& monomials) {
    std::vector<real> v(monomials.size(), 0);
    for (std::size_t r = 0; r < monomials.size(); ++r) v[r] = A.coefficient(monomials[r].x, monomials[r].p);
    return v;
}

}  // namespace

Matrix Concept::implementation(const std::vector<PolynomialOperator>& family, real tolerance) const {
    const int m = static_cast<int>(family.size());
    if (m == 0) throw std::invalid_argument("Concept::implementation: an empty family");
    std::vector<PolynomialOperator> images;
    std::set<Monomial> seen;
    for (const PolynomialOperator& f : family) {
        if (f.coordinates() != coordinates()) throw std::invalid_argument("Concept::implementation: a function on another number of coordinates");
        if (f.degree_p() != 0) throw std::invalid_argument("Concept::implementation: the family must be functions, concepts with no p");
        images.push_back(op_.apply(f));
        for (const auto& [mono, c] : f.table()) seen.insert(mono);
        for (const auto& [mono, c] : images.back().table()) seen.insert(mono);
    }
    const std::vector<Monomial> monomials(seen.begin(), seen.end());
    std::vector<std::vector<real>> basis;
    for (const PolynomialOperator& f : family) basis.push_back(coefficients(f, monomials));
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


void Concept::set_law(const Matrix& matrix, real tolerance) {
    const int m = static_cast<int>(matrix.size());
    if (m == 0) throw std::invalid_argument("Concept::set_law: an empty matrix");
    for (const auto& row : matrix)
        if (static_cast<int>(row.size()) != m) throw std::invalid_argument("Concept::set_law: the matrix must be square");
    // the powers of the matrix as vectors of their entries: 1, M, M^2, ...; the first power that is a combination of the
    // ones before gives the minimal polynomial m(lambda) = lambda^k - sum_{j<k} c_j lambda^j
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
        if (remainder > tolerance) continue;
        // the roots of m: the eigenvalues of its companion matrix
        torch::Tensor companion = torch::zeros({k, k});
        for (int j = 0; j < k; ++j) companion[j][k - 1] = c[j];
        for (int j = 1; j < k; ++j) companion[j][j - 1] = 1;
        const torch::Tensor eigenvalues = torch::view_as_real(torch::linalg_eigvals(companion));   // k x 2: real and imaginary parts
        std::vector<std::complex<real>> roots;
        real largest = 0;
        for (int j = 0; j < k; ++j) {
            roots.emplace_back(eigenvalues[j][0].item<real>(), eigenvalues[j][1].item<real>());
            largest = std::max(largest, std::abs(roots.back()));
        }
        real unit = 0;
        for (const auto& z : roots)
            if (std::abs(z) > 1e-8 * largest && (unit == 0 || std::abs(z) < unit)) unit = std::abs(z);
        if (unit == 0) unit = 1;
        // the normalised law m(unit Q) / unit^k: the coefficient of Q^j is c_j unit^{j-k} (and 1 for Q^k)
        PolynomialOperator law = pow(op_, k);
        for (int j = 0; j < k; ++j) law -= c[j] * std::pow(unit, j - k) * pow(op_, j);
        law_ = law.cleaned(tolerance * std::max(law.largest(), real(1)));
        unit_ = unit;
        roots_.clear();
        for (const auto& z : roots) roots_.push_back(z / unit);
        coefficients_.assign(k + 1, 0);
        for (int j = 0; j < k; ++j) coefficients_[j] = -c[j] * std::pow(unit, j - k);
        coefficients_[k] = 1;
        has_law_ = true;
        return;
    }
    throw std::logic_error("Concept::set_law: no polynomial of degree up to the size of the matrix annihilates it (impossible by Cayley-Hamilton)");
}

void Concept::set_law(const std::vector<PolynomialOperator>& family, real tolerance) {
    set_law(implementation(family, tolerance), tolerance);
}

void Concept::set_law(real tolerance) {
    if (op_.degree_p() != 1 || op_.degree_x() > 1)
        throw std::invalid_argument("Concept::set_law(): the generator is not affine (degree one in p, at most one in x), so the coordinates are not a family it carries into itself");
    const int n = coordinates();
    std::vector<PolynomialOperator> family = {PolynomialOperator::one(n)};
    for (int i = 0; i < n; ++i) family.push_back(PolynomialOperator::x(i, n));
    set_law(family, tolerance);
}

// ---------------------------------------------------------------- the bracket
Concept commutator(const Concept& A, const Concept& B) { return Concept(commutator(A.op(), B.op())); }

}  // namespace conceptsai
