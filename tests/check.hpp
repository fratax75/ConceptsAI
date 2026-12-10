/// \file check.hpp
/// \brief What every test uses: a check that prints its number and its tolerance, and a count of the failures.
///
/// A test is a small `main` that computes a few numbers and checks them. Each check prints one line,
/// `name = value (expected e, tolerance t)`, so that the output of a test is the list of its numbers, readable on
/// its own; a failed check is marked `FAILED`. `main` returns `conceptsai::test::summary()`, which is 0 when every
/// check passed, so that `ctest` reports the result.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>

namespace conceptsai::test {

inline int failures = 0;  ///< The number of checks that failed so far.

/// Check that `value` is within `tolerance` of `expected`, and print the line.
/// \param name what the number is, as printed    \param value the number computed
/// \param expected the number it should be         \param tolerance how far from it is still right
/// \return whether the check passed
inline bool near(const std::string& name, double value, double expected, double tolerance) {
    const bool ok = std::fabs(value - expected) <= tolerance;
    std::printf("  %-48s = %-22.15g (expected %.15g, tolerance %.1e)%s\n", name.c_str(), value, expected, tolerance,
                ok ? "" : "   FAILED");
    if (!ok) ++failures;
    return ok;
}

/// Check that `value` is at most `bound` (for an error that has to be small), and print the line.
/// \param name what the number is, as printed    \param value the number computed    \param bound its largest allowed value
/// \return whether the check passed
inline bool below(const std::string& name, double value, double bound) {
    const bool ok = value <= bound;
    std::printf("  %-48s = %-22.3e (bound %.1e)%s\n", name.c_str(), value, bound, ok ? "" : "   FAILED");
    if (!ok) ++failures;
    return ok;
}

/// Check that two integers are equal, and print the line (`int64_t`, which is what `.item<int64_t>()` gives).
/// \param name what the number is, as printed    \param value the number computed    \param expected the number it should be
/// \return whether the check passed
inline bool equal(const std::string& name, std::int64_t value, std::int64_t expected) {
    const bool ok = value == expected;
    std::printf("  %-48s = %-22lld (expected %lld)%s\n", name.c_str(), static_cast<long long>(value), static_cast<long long>(expected), ok ? "" : "   FAILED");
    if (!ok) ++failures;
    return ok;
}

/// Check that two texts are equal, and print the line.
/// \param name what the text is, as printed    \param value the text computed    \param expected the text it should be
/// \return whether the check passed
inline bool same(const std::string& name, const std::string& value, const std::string& expected) {
    const bool ok = value == expected;
    std::printf("  %-48s = %s%s\n", name.c_str(), value.c_str(), ok ? "" : ("   FAILED (expected " + expected + ")").c_str());
    if (!ok) ++failures;
    return ok;
}

/// Print a line `-- text` that names the next group of checks.
/// \param text the name of the group
inline void section(const std::string& text) { std::printf("-- %s\n", text.c_str()); }

/// Print the count of failures and return it: the value that `main` returns.
/// \return the number of checks that failed, 0 when all passed
inline int summary() {
    if (failures == 0) std::printf("all checks passed\n");
    else std::printf("%d check(s) FAILED\n", failures);
    return failures;
}

}  // namespace conceptsai::test
