# The target conceptsai::torch: the headers and the CPU libraries of libtorch.
#
# libtorch is found in LIBTORCH_DIR, a folder with include/ and lib/. It can be
#   - the lean build unpacked from download.pytorch.org (Linux: libtorch-shared-with-deps-<version>+cpu.zip;
#     macOS on Apple silicon: libtorch-macos-arm64-<version>.zip), or
#   - the torch/ folder of a Python installation (pip install torch), which carries the same files.
# If LIBTORCH_DIR is not given, ~/libtorch is tried, then the Python installation.
#
# The libraries are linked directly (libtorch_cpu and c10) rather than through TorchConfig.cmake, because the
# TorchConfig.cmake of a CUDA wheel refuses to configure without a CUDA toolkit; the two ways are equivalent for us.

set(LIBTORCH_DIR "" CACHE PATH "Folder of libtorch (with include/ and lib/)")
option(LIBTORCH_CXX11_ABI "libtorch was built with the C++11 ABI (true for the zips and wheels of 2.15); Linux only" ON)

# The two libraries we link, with the suffix of the platform: .so on Linux, .dylib on macOS.
set(_torch_cpu "lib/libtorch_cpu${CMAKE_SHARED_LIBRARY_SUFFIX}")
set(_c10 "lib/libc10${CMAKE_SHARED_LIBRARY_SUFFIX}")

if(NOT LIBTORCH_DIR)
  if(EXISTS "$ENV{HOME}/libtorch/${_torch_cpu}")
    set(LIBTORCH_DIR "$ENV{HOME}/libtorch" CACHE PATH "Folder of libtorch (with include/ and lib/)" FORCE)
  else()
    execute_process(COMMAND python3 -c "import torch, os; print(os.path.dirname(torch.__file__))"
                    OUTPUT_VARIABLE _torch_py OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET RESULT_VARIABLE _rc)
    if(_rc EQUAL 0 AND EXISTS "${_torch_py}/${_torch_cpu}")
      set(LIBTORCH_DIR "${_torch_py}" CACHE PATH "Folder of libtorch (with include/ and lib/)" FORCE)
    endif()
  endif()
endif()

if(NOT EXISTS "${LIBTORCH_DIR}/${_torch_cpu}" OR NOT EXISTS "${LIBTORCH_DIR}/include/torch/csrc/api/include/torch/torch.h")
  message(FATAL_ERROR "libtorch not found: give -DLIBTORCH_DIR=<folder with include/ and lib/> (see README.md). "
                      "Looked for '${LIBTORCH_DIR}/${_torch_cpu}' and '${LIBTORCH_DIR}/include/torch/csrc/api/include/torch/torch.h'.")
endif()
message(STATUS "libtorch: ${LIBTORCH_DIR}")

add_library(conceptsai_torch INTERFACE)
add_library(conceptsai::torch ALIAS conceptsai_torch)
target_include_directories(conceptsai_torch SYSTEM INTERFACE
  "${LIBTORCH_DIR}/include"
  "${LIBTORCH_DIR}/include/torch/csrc/api/include")
target_link_libraries(conceptsai_torch INTERFACE
  "${LIBTORCH_DIR}/${_torch_cpu}"
  "${LIBTORCH_DIR}/${_c10}")
# The ABI of the standard library: a Linux question (GNU libstdc++); Apple's libc++ has no such switch.
if(NOT APPLE)
  if(LIBTORCH_CXX11_ABI)
    target_compile_definitions(conceptsai_torch INTERFACE _GLIBCXX_USE_CXX11_ABI=1)
  else()
    target_compile_definitions(conceptsai_torch INTERFACE _GLIBCXX_USE_CXX11_ABI=0)
  endif()
endif()
# CMake adds the folder of the two libraries to the run path of every executable that links them (Linux RUNPATH,
# macOS @rpath), so the tests run with no LD_LIBRARY_PATH or DYLD_LIBRARY_PATH.
# The headers of libtorch are heavy (about 15 s per file on a 2-core machine). When the library has several
# sources, a precompiled header shared by the tests (target_precompile_headers ... REUSE_FROM) will halve it.
