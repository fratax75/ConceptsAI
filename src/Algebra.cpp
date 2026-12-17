/// \file Algebra.cpp
/// \brief The class Algebra: the constants of structure and what is computed from them.
#include "conceptsai/Algebra.hpp"

#include <ATen/CPUGeneratorImpl.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <sstream>
#include <stdexcept>

namespace conceptsai {

// ---------------------------------------------------------------- helpers on coefficient vectors (not part of the interface)
namespace {

/// The union of the monomials of a list of concepts, in the order of `Monomial::operator<`.
std::vector<Monomial> monomials_of(const std::vector<PolynomialOperator>& list) {
    std::set<Monomial> all;
    for (const PolynomialOperator& A : list)
        for (const auto& [m, c] : A.table()) all.insert(m);
    return std::vector<Monomial>(all.begin(), all.end());
}

/// The coefficient matrix of a list of concepts over given monomials: shape (monomials, concepts), one column each.
torch::Tensor matrix_of(const std::vector<PolynomialOperator>& list, const std::vector<Monomial>& monomials) {
    torch::Tensor V = torch::zeros({static_cast<int64_t>(monomials.size()), static_cast<int64_t>(list.size())});
    auto acc = V.accessor<real, 2>();
    for (size_t j = 0; j < list.size(); ++j)
        for (size_t i = 0; i < monomials.size(); ++i)
            acc[i][j] = list[j].coefficient(monomials[i].x, monomials[i].p);
    return V;
}

/// The singular values of a matrix above `tolerance` times the largest: its rank.
int rank_of(const torch::Tensor& A, real tolerance) {
    if (A.numel() == 0) return 0;
    const torch::Tensor s = torch::linalg_svdvals(A);
    const real largest = s.max().item<real>();
    if (largest == 0) return 0;
    return (s > tolerance * largest).sum().item<int64_t>();
}

/// The rank of the span of a list of concepts.
int rank_of(const std::vector<PolynomialOperator>& list, real tolerance) {
    if (list.empty()) return 0;
    return rank_of(matrix_of(list, monomials_of(list)), tolerance);
}

/// A basis of the null space of `A` (shape (m, n)): the rows of the result (shape (n - rank, n)) obey `A row = 0`.
torch::Tensor null_space(const torch::Tensor& A, real tolerance) {
    auto [U, S, Vh] = torch::linalg_svd(A, /*full_matrices=*/true);
    const int64_t n = A.size(1);
    int64_t rank = 0;
    if (S.numel() > 0) {
        const real largest = S.max().item<real>();
        rank = largest == 0 ? 0 : (S > tolerance * largest).sum().item<int64_t>();
    }
    return Vh.slice(0, rank, n);
}

/// The concept with coefficient vector `v` on the letters: \f$\sum_k v_k Q_k\f$.
PolynomialOperator combination(const std::vector<PolynomialOperator>& letters, const torch::Tensor& v) {
    PolynomialOperator C(letters.front().coordinates());
    for (size_t k = 0; k < letters.size(); ++k) C += v[k].item<real>() * letters[k];
    return C;
}

/// A number as text, with up to ten significant digits; a number within \f$10^{-12}\f$ of an integer is printed as that integer.
std::string number(real c) {
    const real nearest = std::nearbyint(c);
    if (std::fabs(c - nearest) < 1e-12 * std::max<real>(1, std::fabs(c))) c = nearest;
    std::ostringstream s;
    s.precision(10);
    s << c;
    return s.str();
}

}  // namespace

// ---------------------------------------------------------------- construction
Algebra::Algebra(std::vector<Concept> letters, std::vector<std::string> names) : concepts_(std::move(letters)), names_(std::move(names)) {
    if (concepts_.empty()) throw std::invalid_argument("Algebra: at least one letter");
    for (const Concept& Q : concepts_) {
        if (Q.coordinates() != concepts_.front().coordinates())
            throw std::invalid_argument("Algebra: the letters must have the same number of coordinates");
        letters_.push_back(Q.op());
    }
    if (names_.empty())
        for (const PolynomialOperator& Q : letters_) names_.push_back(Q.str());
    if (names_.size() != letters_.size()) throw std::invalid_argument("Algebra: one name for each letter");
}

/// The concepts of a list of generators, for an algebra built from operators found inside the class.
static std::vector<Concept> concepts_of(const std::vector<PolynomialOperator>& ops) {
    std::vector<Concept> out;
    for (const PolynomialOperator& Q : ops) out.emplace_back(Q);
    return out;
}

// ---------------------------------------------------------------- the span and the constants
std::vector<Monomial> Algebra::monomials() const { return monomials_of(letters_); }

torch::Tensor Algebra::coefficient_matrix() const { return matrix_of(letters_, monomials_of(letters_)); }

int Algebra::dimension() const { return rank_of(letters_, tolerance_); }

torch::Tensor Algebra::constants_of(const std::vector<PolynomialOperator>& letters, real tolerance, real* remainder) {
    const int64_t K = static_cast<int64_t>(letters.size());
    std::vector<PolynomialOperator> coms;
    for (const PolynomialOperator& A : letters)
        for (const PolynomialOperator& B : letters) coms.push_back(commutator(A, B));
    std::vector<PolynomialOperator> all = letters;
    all.insert(all.end(), coms.begin(), coms.end());
    const std::vector<Monomial> mons = monomials_of(all);
    const torch::Tensor V = matrix_of(letters, mons);  // (monomials, K)
    const torch::Tensor C = matrix_of(coms, mons);     // (monomials, K*K), column k*K + l is [Q_k, Q_l]
    // least squares V F = C; the columns of F are the constants of each commutator on the letters
    torch::Tensor F = std::get<0>(torch::linalg_lstsq(V, C, c10::nullopt, c10::nullopt));  // (K, K*K)
    const real scale = std::max<real>(1, V.abs().max().item<real>());
    F = torch::where(F.abs() < tolerance * scale, torch::zeros_like(F), F);  // the dust of the fit
    if (remainder) *remainder = (torch::matmul(V, F) - C).abs().max().item<real>();
    return F.t().reshape({K, K, K}).contiguous();  // f[k][l][m]
}

torch::Tensor Algebra::constants(real* remainder) const { return constants_of(letters_, tolerance_, remainder); }

bool Algebra::closes() const {
    real remainder = 0;
    constants(&remainder);
    real scale = 0;
    for (const PolynomialOperator& Q : letters_) scale = std::max(scale, Q.largest());
    return remainder <= tolerance_ * std::max<real>(1, scale * scale);
}

Algebra Algebra::close(int rounds, int max_degree, int max_dimension, std::vector<int>* dimensions) const {
    // an independent subset of the letters first, then rounds of commutators with the letters
    std::vector<PolynomialOperator> basis;
    std::vector<std::string> names;
    for (size_t k = 0; k < letters_.size(); ++k) {
        std::vector<PolynomialOperator> trial = basis;
        trial.push_back(letters_[k]);
        if (rank_of(trial, tolerance_) > static_cast<int>(basis.size())) {
            basis.push_back(letters_[k]);
            names.push_back(names_[k]);
        }
    }
    if (dimensions) dimensions->clear();
    for (int round = 0; round < rounds; ++round) {
        const size_t before = basis.size();
        for (size_t b = 0; b < before; ++b)
            for (size_t k = 0; k < letters_.size(); ++k) {
                const PolynomialOperator C = commutator(basis[b], letters_[k]);
                if (C.is_zero() || C.degree() > max_degree) continue;
                std::vector<PolynomialOperator> trial = basis;
                trial.push_back(C);
                if (rank_of(trial, tolerance_) > static_cast<int>(basis.size())) {
                    basis.push_back(C);
                    names.push_back("[" + names[b] + ", " + names_[k] + "]");
                }
                if (static_cast<int>(basis.size()) >= max_dimension) break;
            }
        if (dimensions) dimensions->push_back(static_cast<int>(basis.size()));
        if (basis.size() == before || static_cast<int>(basis.size()) >= max_dimension) break;
    }
    Algebra closed(concepts_of(basis), names);
    closed.set_tolerance(tolerance_);
    return closed;
}

// ---------------------------------------------------------------- what does not depend on the alphabet
torch::Tensor Algebra::killing() const {
    const torch::Tensor f = constants();
    return torch::einsum("acd,bdc->ab", {f, f});
}

std::vector<int> Algebra::signature() const {
    const torch::Tensor K = killing();
    const torch::Tensor w = torch::linalg_eigvalsh((K + K.t()) / 2);
    const real scale = std::max<real>(1, w.abs().max().item<real>());
    const int plus = (w > tolerance_ * scale).sum().item<int64_t>();
    const int minus = (w < -tolerance_ * scale).sum().item<int64_t>();
    return {plus, minus, size() - plus - minus};
}

int Algebra::commutators() const {
    const torch::Tensor f = constants();
    const int64_t K = size();
    std::vector<torch::Tensor> rows;
    for (int64_t k = 0; k < K; ++k)
        for (int64_t l = k + 1; l < K; ++l) rows.push_back(f[k][l]);
    if (rows.empty()) return 0;
    return rank_of(torch::stack(rows), tolerance_);
}

torch::Tensor Algebra::derivations() const {
    const torch::Tensor f = constants();
    const int64_t K = size();
    // the unknown D[i][j] at index i*K + j; one equation for each (a, b, k):
    //   sum_c f[a][b][c] D[c][k] - sum_j D[a][j] f[j][b][k] - sum_j D[b][j] f[a][j][k] = 0
    torch::Tensor A = torch::zeros({K * K * K, K * K});
    auto a_ = A.accessor<real, 2>();
    auto f_ = f.accessor<real, 3>();
    for (int64_t a = 0; a < K; ++a)
        for (int64_t b = 0; b < K; ++b)
            for (int64_t k = 0; k < K; ++k) {
                const int64_t row = (a * K + b) * K + k;
                for (int64_t c = 0; c < K; ++c) a_[row][c * K + k] += f_[a][b][c];
                for (int64_t j = 0; j < K; ++j) a_[row][a * K + j] -= f_[j][b][k];
                for (int64_t j = 0; j < K; ++j) a_[row][b * K + j] -= f_[a][j][k];
            }
    return null_space(A, tolerance_).reshape({-1, K, K});
}

int Algebra::freedom() const { return static_cast<int>(derivations().size(0)); }

torch::Tensor Algebra::ideal_of(int k) const {
    const torch::Tensor f = constants();
    const int64_t K = size();
    std::vector<torch::Tensor> basis{torch::zeros({K})};
    basis[0][k] = 1;
    // [Q_l, sum_a v_a Q_a] = sum_a v_a f[l][a][m] Q_m: add every such vector that is independent, until nothing new
    for (bool grew = true; grew;) {
        grew = false;
        const size_t before = basis.size();
        for (size_t b = 0; b < before; ++b)
            for (int64_t l = 0; l < K; ++l) {
                const torch::Tensor w = torch::einsum("a,am->m", {basis[b], f[l]});
                std::vector<torch::Tensor> trial = basis;
                trial.push_back(w);
                if (rank_of(torch::stack(trial), tolerance_) > static_cast<int>(basis.size())) {
                    basis.push_back(w);
                    grew = true;
                }
            }
    }
    return torch::stack(basis);
}

bool Algebra::is_invariant(const PolynomialOperator& C) const {
    real scale = 0, worst = 0;
    for (const PolynomialOperator& Q : letters_) {
        scale = std::max(scale, Q.largest() * C.largest());
        worst = std::max(worst, commutator(Q, C).largest());
    }
    return worst <= tolerance_ * std::max<real>(1, scale);
}

std::vector<PolynomialOperator> Algebra::invariants(int max_degree) const {
    // the words of length 0 to max_degree, kept when independent of those before: the space of the polynomials in the letters
    std::vector<PolynomialOperator> words{PolynomialOperator::one(coordinates())};
    std::vector<std::vector<int>> last{{}};
    for (int length = 1; length <= max_degree; ++length) {
        std::vector<std::vector<int>> next;
        for (const std::vector<int>& w : last)
            for (int k = 0; k < size(); ++k) {
                std::vector<int> v = w;
                v.push_back(k);
                next.push_back(v);
                std::vector<PolynomialOperator> trial = words;
                trial.push_back(word(v));
                if (rank_of(trial, tolerance_) > static_cast<int>(words.size())) words.push_back(word(v));
            }
        last = next;
    }
    // the map C -> ([Q_1, C], ..., [Q_K, C]) on that space, as one matrix; its null space is the invariants
    std::vector<PolynomialOperator> coms;
    for (const PolynomialOperator& W : words)
        for (const PolynomialOperator& Q : letters_) coms.push_back(commutator(Q, W));
    const std::vector<Monomial> mons = monomials_of(coms);
    const int64_t B = static_cast<int64_t>(words.size()), K = size(), M = static_cast<int64_t>(mons.size());
    torch::Tensor A = torch::zeros({K * std::max<int64_t>(M, 1), B});
    for (int64_t b = 0; b < B; ++b)
        for (int64_t l = 0; l < K; ++l) {
            const torch::Tensor col = matrix_of({coms[b * K + l]}, mons).squeeze(1);
            if (M > 0) A.slice(0, l * M, (l + 1) * M).select(1, b).copy_(col);
        }
    const torch::Tensor null = null_space(A, tolerance_);
    std::vector<PolynomialOperator> result;
    for (int64_t i = 0; i < null.size(0); ++i) {
        PolynomialOperator C = combination(words, null[i]);
        result.push_back(C.cleaned(tolerance_ * std::max<real>(1, C.largest())));
    }
    return result;
}

// ---------------------------------------------------------------- words and rules
// ------------------------------------------------------------ the letters derived from a law

std::vector<Concept> Algebra::symmetries(const PolynomialOperator& law, int degree, bool weak, real tolerance) {
    const int n = law.coordinates();
    // the monomials x^a of degree at most `degree`, as exponent vectors
    std::vector<std::vector<int>> exps;
    std::vector<int> a(static_cast<size_t>(n), 0);
    std::function<void(int, int)> rec = [&](int i, int left) {
        if (i == n) { exps.push_back(a); return; }
        for (int e = 0; e <= left; ++e) { a[static_cast<size_t>(i)] = e; rec(i + 1, left - e); }
        a[static_cast<size_t>(i)] = 0;
    };
    rec(0, degree);
    // the unknowns: x^a p_i for each i and a, then (weak) x^a for c; the map sends each to [x^a p_i, L] or to -x^a L
    std::vector<PolynomialOperator> unknowns, images;
    const std::vector<int> zero(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; ++i)
        for (const std::vector<int>& e : exps) {
            std::vector<int> b = zero; b[static_cast<size_t>(i)] = 1;
            const PolynomialOperator X = PolynomialOperator::monomial(e, b);
            unknowns.push_back(X);
            images.push_back(commutator(X, law));
        }
    const size_t fields = unknowns.size();
    if (weak)
        for (const std::vector<int>& e : exps) {
            const PolynomialOperator c = PolynomialOperator::monomial(e, zero);
            unknowns.push_back(c);
            images.push_back(-(c * law));
        }
    const std::vector<Monomial> mons = monomials_of(images);
    const torch::Tensor A = matrix_of(images, mons);          // (monomials, unknowns)
    const torch::Tensor null = null_space(A, tolerance);        // rows: the null vectors
    // the fields of each null vector, made independent and cleaned
    std::vector<PolynomialOperator> basis;
    for (int64_t r = 0; r < null.size(0); ++r) {
        PolynomialOperator X(n);
        for (size_t u = 0; u < fields; ++u) {
            const real coeff = null[r][static_cast<int64_t>(u)].item<real>();
            if (std::abs(coeff) > tolerance) X += coeff * unknowns[u];
        }
        if (X.is_zero()) continue;
        X *= 1 / X.largest();
        X = X.cleaned(tolerance);
        std::vector<PolynomialOperator> trial = basis;
        trial.push_back(X);
        if (rank_of(trial, tolerance) > static_cast<int>(basis.size())) basis.push_back(X);
    }
    std::vector<Concept> out;
    for (const PolynomialOperator& X : basis) out.emplace_back(X);
    return out;
}

Algebra Algebra::from_law(const PolynomialOperator& law, int degree, bool weak, real tolerance) {
    std::vector<Concept> letters = symmetries(law, degree, weak, tolerance);
    std::vector<std::string> names;
    for (size_t k = 0; k < letters.size(); ++k) names.push_back("X" + std::to_string(k + 1));
    return Algebra(std::move(letters), std::move(names));
}

PolynomialOperator Algebra::word(const std::vector<int>& indices) const {
    PolynomialOperator W = PolynomialOperator::one(coordinates());
    for (int i : indices) W = W * letters_.at(i);
    return W;
}

real Algebra::same(const std::vector<int>& first, const std::vector<int>& second) const { return distance(word(first), word(second)); }

Concept Algebra::from_rule(int k, int l, real c) const {
    if (c == 0) throw std::invalid_argument("Algebra::from_rule: the coefficient of the rule is zero");
    return Concept((1 / c) * commutator(letters_.at(k), letters_.at(l)));
}

Algebra Algebra::in_alphabet(const torch::Tensor& M, std::vector<std::string> names) const {
    if (M.dim() != 2 || M.size(0) != size() || M.size(1) != size())
        throw std::invalid_argument("Algebra::in_alphabet: M must be K x K");
    std::vector<PolynomialOperator> letters;
    for (int64_t k = 0; k < size(); ++k) letters.push_back(combination(letters_, M[k]));
    if (names.empty())
        for (int k = 0; k < size(); ++k) names.push_back("Q'" + std::to_string(k + 1));
    Algebra other(concepts_of(letters), names);
    other.set_tolerance(tolerance_);
    return other;
}

// ---------------------------------------------------------------- a dictionary
namespace {
/// The constants `f` carried by a change of letters `M`: \f$M_k{}^aM_l{}^bf_{ab}{}^c(M^{-1})_c{}^m\f$.
torch::Tensor carried(const torch::Tensor& f, const torch::Tensor& M) {
    return torch::einsum("ka,lb,abc,cm->klm", {M, M, f, torch::linalg_inv(M)});
}
}  // namespace

real Algebra::dictionary_remainder(const Algebra& other, const torch::Tensor& M) const {
    return (carried(constants(), M) - other.constants()).abs().max().item<real>();
}

torch::Tensor Algebra::dictionary(const Algebra& other, int starts, real* remainder, int64_t seed) const {
    if (other.size() != size()) throw std::invalid_argument("Algebra::dictionary: the two alphabets must have the same number of letters");
    const torch::Tensor f = constants(), g = other.constants();
    const int64_t K = size();
    at::Generator gen = at::detail::createCPUGenerator(static_cast<uint64_t>(seed));
    torch::Tensor best;
    real best_remainder = INFINITY;
    for (int s = 0; s < starts; ++s) {
        torch::Tensor M = torch::randn({K, K}, gen).set_requires_grad(true);
        torch::optim::LBFGS optimizer({M}, torch::optim::LBFGSOptions(1.0).max_iter(100).tolerance_grad(1e-15).tolerance_change(1e-18).history_size(20).line_search_fn("strong_wolfe"));
        auto loss_of = [&]() {
            optimizer.zero_grad();
            torch::Tensor loss = (carried(f, M) - g).pow(2).sum();
            loss.backward();
            return loss;
        };
        for (int it = 0; it < 30; ++it) {
            const torch::Tensor loss = optimizer.step(loss_of);
            if (loss.item<real>() < 1e-28) break;
        }
        const torch::Tensor Md = M.detach();
        const real r = (carried(f, Md) - g).abs().max().item<real>();
        if (r < best_remainder) {
            best_remainder = r;
            best = Md.clone();
        }
    }
    if (remainder) *remainder = best_remainder;
    return best;
}

// ---------------------------------------------------------------- text
std::string Algebra::str() const {
    real remainder = 0;
    const torch::Tensor f = constants(&remainder);
    auto f_ = f.accessor<real, 3>();
    std::string text;
    for (int k = 0; k < size(); ++k)
        for (int l = k + 1; l < size(); ++l) {
            std::string right;
            for (int m = 0; m < size(); ++m) {
                const real c = f_[k][l][m];
                if (c == 0) continue;
                const std::string coefficient = number(std::fabs(c)) == "1" ? "" : number(std::fabs(c)) + " ";
                if (right.empty()) right = (c < 0 ? "-" : "") + coefficient + names_[m];
                else right += (c < 0 ? " - " : " + ") + coefficient + names_[m];
            }
            if (right.empty()) continue;
            text += "[" + names_[k] + ", " + names_[l] + "] = " + right + "\n";
        }
    if (text.empty()) text = "every commutator vanishes\n";
    if (remainder > tolerance_) text += "(remainder of the fit on the letters " + number(remainder) + ": the set does not close)\n";
    return text;
}

}  // namespace conceptsai
