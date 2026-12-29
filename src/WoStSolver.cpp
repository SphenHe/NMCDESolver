#include "Solver.hpp"
#include "Sphere.hpp"
#include <algorithm>
#include <cmath>

namespace nmc {
const bool continuous = true;

bool fly(Point &p, int group, int &material) {
    SphereStep step;
    while (sample_step(p, group, step)) {
        // A star ends at the first reflecting plane. Interface steps use the full sphere.
        if (step.axis < 0) {
            double dx = step.dx, dy = step.dy;
            if (!p.x) {
                dx = std::abs(dx);
            }
            if (!p.y) {
                dy = std::abs(dy);
            }
            double tx = p.x + dx < 0 ? -p.x / dx : 2., ty = p.y + dy < 0 ? -p.y / dy : 2.;
            if (std::min(tx, ty) < 1) {
                double fraction = std::min(tx, ty);
                p = {tx <= ty ? 0. : p.x + fraction * dx, ty <= tx ? 0. : p.y + fraction * dy,
                     p.z + fraction * step.distance * step.cos_theta};
                stats.star_hits++;
                continue;
            }
        }
        const Point destination{std::abs(p.x + step.dx), std::abs(p.y + step.dy),
                                p.z + step.distance * step.cos_theta};
        if (accept_step(p, destination, group, material, step)) {
            return true;
        }
    }
    return false;
}

} // namespace nmc
