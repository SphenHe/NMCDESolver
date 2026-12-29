#include "Solver.hpp"
#include "Sphere.hpp"
#include <cmath>

namespace nmc {
const bool continuous = true;

bool fly(Point &p, int group, int &material) {
    SphereStep step;
    while (sample_step(p, group, step)) {
        // Mirror the full step across the two symmetry planes.
        const Point destination{std::abs(p.x + step.dx), std::abs(p.y + step.dy),
                                p.z + step.distance * step.cos_theta};
        if (accept_step(p, destination, group, material, step)) {
            return true;
        }
    }
    return false;
}

} // namespace nmc
