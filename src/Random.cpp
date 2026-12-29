#include "Random.hpp"
#include <cmath>

namespace nmc {
std::uint64_t rng_state;

double radial(double a) {
    // conditional screened Green density on [0,a]
    if (a < 2.5) {
        for (;;) {
            double x = uniform01();
            if (uniform01() <=
                4 * x * (1 - x) * (std::sinh(a * (1 - x)) / (a * (1 - x))) / (std::sinh(a) / a)) {
                return a * x;
            }
        }
    }
    double den = 1 - std::exp(-2 * a);
    for (;;) {
        double r = -std::log(uniform01() * uniform01());
        if (r < a && uniform01() * den < 1 - std::exp(-2 * (a - r))) {
            return r;
        }
    }
}

} // namespace nmc
