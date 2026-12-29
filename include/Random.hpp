#pragma once
#include <cstdint>

namespace nmc {
inline constexpr double pi = 3.14159265358979323846;
// SplitMix64. Keep draws in the same order for seed-based regression tests.
extern std::uint64_t rng_state;

inline double uniform01() {
    std::uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return ((z ^ (z >> 31)) >> 12) * 0x1p-52 + 0x1p-53;
}

double radial(double a);

} // namespace nmc
