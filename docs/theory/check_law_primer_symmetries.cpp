// The point symmetries of the 1D laws of the law primer, by Algebra::symmetries() (docs/theory/law_primer.md).
// Build (from the repository root, after `cmake --build build`):
//   g++ -std=c++20 -O1 -Iinclude -I/home/claude/libtorch/include -I/home/claude/libtorch/include/torch/csrc/api/include \
//       docs/theory/check_law_primer_symmetries.cpp build/libconceptsai.a -L/home/claude/libtorch/lib -ltorch -ltorch_cpu -lc10 \
//       -Wl,-rpath,/home/claude/libtorch/lib -o /tmp/check_law_primer_symmetries && /tmp/check_law_primer_symmetries
#include "conceptsai/Algebra.hpp"
#include <iostream>
using namespace conceptsai;
using O = PolynomialOperator;

static void report(const std::string& name, const O& law) {
    for (int weak = 0; weak < 2; ++weak) {
        const auto S = Algebra::symmetries(law, 3, weak != 0);
        std::cout << name << (weak ? ", weak" : ", strict") << ", degree <= 3: " << S.size() << " letter(s)";
        for (const auto& X : S) std::cout << "  [" << X.op().str({"s"}) << "]";
        std::cout << "\n";
    }
}

int main() {
    const O s = O::x(0), p = O::p(0), one = O::one();
    report("sine law p^2 + 1", p * p + one);          // y'' + y = 0
    report("Airy law p^2 - s", p * p - s);            // y'' = s y
    report("free law p^2", p * p);                    // y'' = 0
    report("Weber law p^2 - s^2 - 2", p * p - s * s - 2 * one);   // the Mitschi-Singer SL2 law in scalar form
    return 0;
}
