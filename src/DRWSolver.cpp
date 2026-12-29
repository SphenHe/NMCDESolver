#include "Solver.hpp"
#include "Material.hpp"
#include "Random.hpp"
#include <algorithm>
#include <cmath>

namespace nmc {
const bool continuous = false;

// Update the endpoint and material. False denotes leakage from the domain.
bool fly(Point &p, int group, int &material) {
    constexpr double spacing = 5.;
    auto snap = [](double z) { return 5 * (std::floor(z / 5) + .5); };
    if (p.x == 40 && p.y == 40) {
        p.x += uniform01() < .5 ? -2.5 : 2.5;
        p.y += uniform01() < .5 ? -2.5 : 2.5;
    }
    p = {snap(p.x), snap(p.y), snap(p.z)};
    for (;;) {
        material = material_at(p);
        double diffusion = diffusivity(material <= 3, group),
               removal = group ? absorption[material] : (material <= 3 ? .03 : .04);
        // Uniformization: six proposed faces, with rejected events as self-loops.
        double face_bound = 2 * diffusion * (group ? .4 : 2.) / (diffusion + (group ? .4 : 2.));
        face_bound = std::max(face_bound, spacing / (1 / .4692 + spacing / (2 * diffusion)));
        double draw = uniform01() * (6 * face_bound + removal * spacing * spacing);
        if (draw >= 6 * face_bound) {
            return true;
        }
        int face = int(draw / face_bound);
        Point neighbor = p;
        double &coordinate = face < 2 ? neighbor.x : face < 4 ? neighbor.y : neighbor.z;
        coordinate += face % 2 ? spacing : -spacing;
        if (neighbor.x < 0 || neighbor.y < 0) {
            continue;
        }
        if (!inside(neighbor.x, neighbor.y, neighbor.z)) {
            if (draw - face * face_bound >= spacing / (1 / .4692 + spacing / (2 * diffusion))) {
                continue;
            }
            return false;
        }
        double neighbor_diffusion = diffusivity(in_fuel(neighbor.x, neighbor.y, neighbor.z), group);
        if (draw - face * face_bound <
            2 * diffusion * neighbor_diffusion / (diffusion + neighbor_diffusion)) {
            p = neighbor;
        }
    }
}

} // namespace nmc
