cmake_minimum_required(VERSION 3.20)
project(ConceptsAI VERSION 0.1 LANGUAGES CXX)

# ---------------------------------------------------------------- language and warnings
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Release or Debug" FORCE)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

# ---------------------------------------------------------------- libtorch: the one numerical library
# cmake/LibTorch.cmake makes the target conceptsai::torch from LIBTORCH_DIR (see README.md).
include(cmake/LibTorch.cmake)

# ---------------------------------------------------------------- the library: one source per class
# A class is added here when it is written: src/<Class>.cpp, with include/conceptsai/<Class>.hpp.
set(CONCEPTSAI_SOURCES
  src/PolynomialOperator.cpp
  src/Concept.cpp
  src/Algebra.cpp
)
if(CONCEPTSAI_SOURCES)
  add_library(conceptsai STATIC ${CONCEPTSAI_SOURCES})
  target_include_directories(conceptsai PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_link_libraries(conceptsai PUBLIC conceptsai::torch)
else()
  add_library(conceptsai INTERFACE)
  target_include_directories(conceptsai INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_link_libraries(conceptsai INTERFACE conceptsai::torch)
endif()

# ---------------------------------------------------------------- the tests: one small main per class
enable_testing()
function(conceptsai_test name)
  add_executable(${name} tests/${name}.cpp)
  target_link_libraries(${name} PRIVATE conceptsai)
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  add_test(NAME ${name} COMMAND ${name})
endfunction()
conceptsai_test(test_setup)     # the library is found, double is the default, the machine
conceptsai_test(test_PolynomialOperator)   # the rule of the product, the plane, the sine, the degree, the adjoint, the two orders
conceptsai_test(test_Concept)              # the generator, its implementation on a family, the law normalised with its unit, the kinds
conceptsai_test(test_Algebra)   # G1 to G5, the invariants of a grammar, G8, G10, G12

# ---------------------------------------------------------------- documentation: cmake --build build --target doc
find_package(Doxygen OPTIONAL_COMPONENTS dot)
if(DOXYGEN_FOUND)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)
  add_custom_target(doc
    COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Doxygen -> ${CMAKE_CURRENT_BINARY_DIR}/doc/html/index.html")
endif()

# ---------------------------------------------------------------- the equation numbers of the manuscript
# The .aux files live in docs/manuscript (see its README.md); another folder: -DMANUSCRIPT_AUX_DIR=<folder>.
# cmake --build build --target equations   rewrites docs/equations.dox from them (commit it).
set(MANUSCRIPT_AUX_DIR "" CACHE PATH "Folder that holds the .aux files of the manuscript and the SI (empty: docs/manuscript)")
if(MANUSCRIPT_AUX_DIR)
  set(_aux_dir "${MANUSCRIPT_AUX_DIR}")
else()
  set(_aux_dir "${CMAKE_CURRENT_SOURCE_DIR}/docs/manuscript")
endif()
if(EXISTS "${_aux_dir}/games_of_concepts.aux")
  add_custom_target(equations
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/tools/eqlabels.py
            ${_aux_dir}/games_of_concepts.aux ${_aux_dir}/games_of_concepts_si.aux
            -o ${CMAKE_CURRENT_SOURCE_DIR}/docs/equations.dox
    COMMENT "Equation labels -> docs/equations.dox")
else()
  message(STATUS "no .aux files in ${_aux_dir}: the target 'equations' is not made")
endif()
