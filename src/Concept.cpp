/// \file Concept.cpp
/// \brief The class Concept: the generator and its implementation on a family.
#include "conceptsai/Concept.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <stdexcept>

#include "conceptsai/tensor.hpp"

namespace conceptsai {

// ---------------------------------------------------------------- construction
Concept::Concept(PolynomialOperator op) : op_(std::move(op)) {}

Concept Concept::shift(int i, int n) { return Concept(PolynomialOperator::p(i, n)); }

Concept Concept::turn(int i, int j, int n) {
    using P = PolynomialOperator;
    return Concept(P::x(i, n) * P::p(j, n) - P::x(j, n) * P::p(i, n));
}

// ---------------------------------------------------------------- what it holds
Concept::Kind Concept::kind(real tolerance) const { return op_.is_unitary(tolerance) ? Kind::unitary : Kind::invertible; }

// ---------------------------------------------------------------- the implementation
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

// ---------------------------------------------------------------- the bracket
Concept commutator(const Concept& A, const Concept& B) { return Concept(commutator(A.op(), B.op())); }

}  // namespace conceptsai
