# ConceptsAI

One code for learning by concepts, built bottom up in standard C++20 on libtorch. The classes, their order and
the idea behind them are on the main page of the documentation (`docs/mainpage.md`); the plan is
`conceptsai_plan.md` in the paper's package.

## Layout

```
CMakeLists.txt            the build: the library, one test per class, the documentation
cmake/LibTorch.cmake      finds libtorch (LIBTORCH_DIR) and makes the target conceptsai::torch
include/conceptsai/       one header per class; tensor.hpp is the numerical base (double everywhere)
src/                      one source per class
tests/                    one small main per class, test_<Class>.cpp; check.hpp prints each number with its tolerance
docs/                     mainpage.md; Doxyfile.in; equations.dox (generated: label -> number of the manuscript);
                          manuscript/ the .aux files of the manuscript and the SI, the one source of the numbers
tools/eqlabels.py         writes docs/equations.dox from the .aux files of the manuscript and the SI
```

## Build and run the tests (CMake)

libtorch: either the lean CPU build from `https://download.pytorch.org/libtorch/cpu/`, unpacked into a folder such
as `~/libtorch` (Linux: `libtorch-shared-with-deps-<version>+cpu.zip`, 130 MB; macOS on Apple silicon:
`libtorch-macos-arm64-<version>.zip`; 2.15.0 is the version tested), or the `torch/` folder of a Python
installation. Then

```
cmake -B build -DCMAKE_BUILD_TYPE=Release -DLIBTORCH_DIR=$HOME/libtorch
cmake --build build
ctest --test-dir build --output-on-failure      # every test, or one of them: build/test_Concept
```

`LIBTORCH_DIR` can be left out when `~/libtorch` exists or `python3 -c "import torch"` works. The zips of
2.15 are built with the C++11 ABI, the default of g++; for an old zip built with the old ABI (`pre-cxx11` in its
name), add `-DLIBTORCH_CXX11_ABI=OFF`.

## Build one test without CMake

Each test is one file that needs the headers and the two CPU libraries of libtorch; with `L=$HOME/libtorch`:

```
g++ -std=c++20 -O2 -Wall -Wextra -Wpedantic \
    -I include -I tests -isystem $L/include -isystem $L/include/torch/csrc/api/include -D_GLIBCXX_USE_CXX11_ABI=1 \
    tests/test_setup.cpp src/*.cpp -o test_setup \
    -L $L/lib -ltorch_cpu -lc10 -Wl,-rpath,$L/lib
./test_setup
```

On macOS the same line with `clang++` and without `-D_GLIBCXX_USE_CXX11_ABI=1` (Apple's libc++ has no such switch).
A test needs only the sources of the classes it uses; `test_PolynomialOperator` needs no libtorch at all:

```
g++ -std=c++20 -O2 -Wall -Wextra -Wpedantic -I include -I tests tests/test_PolynomialOperator.cpp src/PolynomialOperator.cpp -o test_PolynomialOperator
```

## Documentation

```
cmake --build build --target doc          # -> build/doc/html/index.html
```

Doxygen 1.9 or later; graphviz for the pictures of the classes. Every member is documented, with its formula and
the equation of the manuscript it comes from: a comment writes `\eq{C-closure}` and the reader sees "Eq. (23)",
linked to the page *Equations of the manuscript*.

## When the manuscript changes

The equation numbers come from the `.aux` files that LaTeX writes, kept in `docs/manuscript/` (its README says
how to get them from Overleaf). With the new `.aux` files in place:

```
cmake --build build --target equations           # rewrites docs/equations.dox; commit it
cmake --build build --target doc
```

or directly `python3 tools/eqlabels.py docs/manuscript/games_of_concepts.aux docs/manuscript/games_of_concepts_si.aux -o docs/equations.dox`.
