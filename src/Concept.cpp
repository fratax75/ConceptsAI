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
    const int k = static_cast<int>(coefficients_.numel()) - 1;
    PolynomialOperator m(coordinates());
    for (int j = 0; j <= k; ++j) m += coefficients_[j].item<real>() * std::pow(unit_, k - j) * pow(op_, j);
    return m.cleaned(1e-14 * std::max(m.largest(), real(1)));
}

Concept::Kind Concept::kind(real tolerance) const { return op_.is_unitary(tolerance) ? Kind::unitary : Kind::invertible; }

// ---------------------------------------------------------------- the implementation and the law
namespace {

/// The coefficient vectors of operators over a list of monomials, as the columns of a tensor `(monomials, operators)`.
torch::Tensor columns(const std::vector<PolynomialOperator>& ops, const std::vector<Monomial>& monomials) {
    torch::Tensor A = torch::zeros({static_cast<int64_t>(monomials.size()), static_cast<int64_t>(ops.size())});
    for (std::size_t j = 0; j < ops.size(); ++j)
        for (std::size_t r = 0; r < monomials.size(); ++r) A.index_put_({static_cast<int64_t>(r), static_cast<int64_t>(j)}, ops[j].coefficient(monomials[r].x, monomials[r].p));
    return A;
}

/// Least squares `A C = B` for the columns of `B`, with the relative remainder `|A C - B| / |B|` (0 when `B` is zero).
torch::Tensor least_squares(const torch::Tensor& A, const torch::Tensor& B, real& remainder) {
    const torch::Tensor C = std::get<0>(torch::linalg_lstsq(A, B, c10::nullopt, c10::nullopt));
    const real size = B.norm().item<real>();
    remainder = size > 0 ? (A.matmul(C) - B).norm().item<real>() / size : 0;
    return C;
}

}  // namespace

torch::Tensor Concept::implementation(const std::vector<PolynomialOperator>& family, real tolerance) const {
    if (family.empty()) throw std::invalid_argument("Concept::implementation: an empty family");
    std::vector<PolynomialOperator> images;
    std::set<Monomial> seen;
    for (const PolynomialOperator& f : family) {
        if (f.coordinates() != coordinates()) throw std::invalid_argument("Concept::implementation: a function on another number of coordinates");
        if (f.degree_p() != 0) throw std::invalid_argument("Concept::implementation: the family must be functions, operators with no p");
        images.push_back(op_.apply(f));
        for (const auto& [mono, c] : f.table()) seen.insert(mono);
        for (const auto& [mono, c] : images.back().table()) seen.insert(mono);
    }
    const std::vector<Monomial> monomials(seen.begin(), seen.end());
    // F Q_mat = Q_op F on the coefficient vectors: the columns of Q_mat are the images written on the family
    real remainder = 0;
    const torch::Tensor Q_mat = least_squares(columns(family, monomials), columns(images, monomials), remainder);
    if (remainder > tolerance) {
        std::ostringstream why;
        why << "Concept::implementation: the generator does not carry the family into itself (relative remainder " << remainder << ")";
        throw std::invalid_argument(why.str());
    }
    return Q_mat;
}

void Concept::set_law(const torch::Tensor& Q_mat, real tolerance) {
    if (Q_mat.dim() != 2 || Q_mat.size(0) != Q_mat.size(1) || Q_mat.size(0) == 0)
        throw std::invalid_argument("Concept::set_law: Q_mat must be a square matrix");
    const int64_t m = Q_mat.size(0);
    const torch::Tensor M = Q_mat.to(torch::kDouble);
    // the powers of Q_mat as vectors of their entries, 1, Q_mat, Q_mat^2, ..., as the columns of a tensor; the first power that is a
    // combination of the ones before gives the minimal polynomial m(lambda) = lambda^k - sum_{j<k} c_j lambda^j
    torch::Tensor powers = torch::eye(m).reshape({m * m, 1});
    torch::Tensor power = torch::eye(m);
    for (int64_t k = 1; k <= m; ++k) {
        power = power.matmul(M);
        real remainder = 0;
        const torch::Tensor c = least_squares(powers, power.reshape({m * m, 1}), remainder).reshape({k});
        if (remainder > tolerance) {
            powers = torch::cat({powers, power.reshape({m * m, 1})}, 1);
            continue;
        }
        // the roots of m: the eigenvalues of its companion matrix
        torch::Tensor companion = torch::zeros({k, k});
        companion.index_put_({torch::indexing::Slice(), k - 1}, c);
        for (int64_t j = 1; j < k; ++j) companion.index_put_({j, j - 1}, 1.0);
        const torch::Tensor roots = torch::linalg_eigvals(companion);
        const torch::Tensor moduli = roots.abs();
        const real largest = moduli.max().item<real>();
        const torch::Tensor nonzero = moduli.masked_select(moduli > 1e-8 * largest);
        const real unit = nonzero.numel() > 0 ? nonzero.min().item<real>() : 1;
        // the normalised law m(unit Q) / unit^k: the coefficient of Q^j is -c_j unit^{j-k}, and 1 for Q^k
        PolynomialOperator law = pow(op_, static_cast<int>(k));
        coefficients_ = torch::ones({k + 1});
        for (int64_t j = 0; j < k; ++j) {
            const real cj = -c[j].item<real>() * std::pow(unit, static_cast<real>(j - k));
            coefficients_.index_put_({j}, cj);
            law += cj * pow(op_, static_cast<int>(j));
        }
        law_ = law.cleaned(tolerance * std::max(law.largest(), real(1)));
        unit_ = unit;
        roots_ = roots / unit;
        has_law_ = true;
        return;
    }
    throw std::logic_error("Concept::set_law: no polynomial of degree up to the size of the matrix annihilates it (impossible by Cayley-Hamilton)");
}

void Concept::set_law(const std::vector<PolynomialOperator>& family, real tolerance) {
    set_law(implementation(family, tolerance), tolerance);
}

// ---------------------------------------------------------------- the bracket
Concept commutator(const Concept& A, const Concept& B) { return Concept(commutator(A.op(), B.op())); }

}  // namespace conceptsai
