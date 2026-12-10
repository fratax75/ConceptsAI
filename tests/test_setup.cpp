/// \file test_setup.cpp
/// \brief The first thing to build: libtorch is found and linked, double is the type of every tensor, and the
/// decompositions that the classes will use are there.
///
/// It prints the version of libtorch, the number of threads, and checks on a small example of each operation that
/// the first classes need: the commutator of two matrices (`Algebra`), the matrix exponential (an implementation,
/// \eq{C-response}), the eigenvalues of a symmetric matrix (the signs of the form of Killing), the rank (the
/// dimension of an algebra), a least-squares solution (the constants of structure), and a Fourier transform.
#include <torch/torch.h>
#include <torch/fft.h>
#include <torch/version.h>

#include <cstdint>
#include <cstdio>

#include "check.hpp"
#include "conceptsai/tensor.hpp"

/// Runs the checks above. \return the number of failed checks.
int main() {
    using namespace conceptsai;
    namespace t = conceptsai::test;

    t::section("libtorch " TORCH_VERSION ", " + std::to_string(torch::get_num_threads()) + " thread(s)");
    t::equal("default dtype is double (kDouble = 7)", static_cast<long>(torch::get_default_dtype().toScalarType()),
             static_cast<long>(torch::kDouble));
    t::equal("torch::zeros({2}) is double", static_cast<long>(torch::zeros({2}).scalar_type()),
             static_cast<long>(torch::kDouble));

    // The motions of the plane on the points (x, y, 1): the turn J and the shifts; the constants by multiplication.
    t::section("commutators of matrices: [J, p_x] = p_y on the points (x, y, 1)");
    const auto J  = torch::tensor({{0., -1., 0.}, {1., 0., 0.}, {0., 0., 0.}});
    const auto Px = torch::tensor({{0., 0., 1.}, {0., 0., 0.}, {0., 0., 0.}});
    const auto Py = torch::tensor({{0., 0., 0.}, {0., 0., 1.}, {0., 0., 0.}});
    auto com = [](const torch::Tensor& A, const torch::Tensor& B) { return torch::matmul(A, B) - torch::matmul(B, A); };
    t::below("|[J, p_x] - p_y|", (com(J, Px) - Py).abs().max().item<double>(), 1e-15);
    t::below("|[J, p_y] + p_x|", (com(J, Py) + Px).abs().max().item<double>(), 1e-15);
    t::below("|[p_x, p_y]|", com(Px, Py).abs().max().item<double>(), 1e-15);

    t::section("matrix exponential: a quarter turn, exp(pi/2 J)");
    const auto R = torch::linalg_matrix_exp(M_PI / 2 * J);
    t::near("R[0][1]", R[0][1].item<double>(), -1.0, 1e-15);
    t::near("R[1][0]", R[1][0].item<double>(), 1.0, 1e-15);
    t::below("|R^4 - 1|", (torch::linalg_matrix_power(R, 4) - torch::eye(3)).abs().max().item<double>(), 1e-14);

    t::section("symmetric eigenvalues, rank, least squares");
    const auto K = torch::tensor({{0., 0., 0.}, {0., -1., 0.}, {0., 0., -1.}});  // signs (0, -, -): two negative, one zero
    const auto w = torch::linalg_eigvalsh(K);
    t::equal("number of negative eigenvalues of K", (w < -1e-9).sum().item<int64_t>(), 2);
    t::equal("number of zero eigenvalues of K", (w.abs() <= 1e-9).sum().item<int64_t>(), 1);
    t::equal("rank of {J, p_x, p_y} as vectors", torch::linalg_matrix_rank(torch::stack({J.flatten(), Px.flatten(), Py.flatten()})).item<int64_t>(), 3);
    const auto A = torch::tensor({{1., 0.}, {0., 1.}, {1., 1.}});
    const auto b = torch::tensor({{1.}, {2.}, {3.}});
    const auto x = std::get<0>(torch::linalg_lstsq(A, b, c10::nullopt, c10::nullopt));
    t::near("least squares x[0]", x[0][0].item<double>(), 1.0, 1e-14);
    t::near("least squares x[1]", x[1][0].item<double>(), 2.0, 1e-14);

    t::section("Fourier transform: a cosine of 3 periods on 64 points");
    const auto f = torch::fft::rfft(torch::cos(2 * M_PI * 3 * torch::arange(64) / 64.0));
    t::equal("bin of the largest amplitude", f.abs().argmax().item<int64_t>(), 3);
    t::near("its amplitude (N/2 = 32)", f.abs()[3].item<double>(), 32.0, 1e-12);

    return t::summary();
}
