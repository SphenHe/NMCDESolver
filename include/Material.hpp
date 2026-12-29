#pragma once

namespace nmc {
inline constexpr double absorption[] = {0, .08, .085, .13, .01, .055};

inline double diffusivity(bool is_fuel, int group) {
    return group ? (is_fuel ? .4 : .3) : (is_fuel ? 1.5 : 2.);
}

} // namespace nmc
