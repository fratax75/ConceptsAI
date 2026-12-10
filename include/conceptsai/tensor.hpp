/// \file tensor.hpp
/// \brief The numerical base of ConceptsAI: libtorch, with double as the type of every tensor.
///
/// ConceptsAI uses one numerical library, libtorch (the C++ core of PyTorch): tensors of any rank, linear algebra,
/// Fourier transforms and, later, derivatives by automatic differentiation (\eq{C-hf}). This header is included by
/// every class that holds numbers. Including it sets the default type of a tensor to `double`, so that
/// `torch::zeros({n})`, `torch::tensor({...})` and `torch::arange(n)` are all in double precision; the default of
/// libtorch, `float`, would lose the exactness that the tests ask for.
///
/// \par House rules for tensors (readability first)
/// - A tensor is created in double; `conceptsai::real` is the name of the scalar type.
/// - No in-place operation (the methods that end in `_`): a tensor is a value, a new tensor is a new name.
/// - A view shares memory with its tensor (`slice`, `view`, `reshape`, `t()`); where a copy is meant, `clone()` says so.
/// - A number is taken out of a tensor with `.item<real>()`, and nowhere else.
/// - Shapes are written in the comments of a function in the order of its arguments: `(T, n)` for `T` records of `n` values.
#pragma once
#include <torch/torch.h>

namespace conceptsai {

/// The scalar type of every tensor and of every coefficient.
using real = double;

/// Make `double` the default type of a tensor. Called once when this header is first included; harmless if called again.
inline void use_double() { torch::set_default_dtype(caffe2::TypeMeta::Make<real>()); }

namespace detail {
/// Calls use_double() before `main` runs, in every program that includes this header.
inline const bool double_is_default = (use_double(), true);
}  // namespace detail

}  // namespace conceptsai
