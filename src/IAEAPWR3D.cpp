#include "IAEAPWR3D.hpp"
#include "Random.hpp"
#include <algorithm>
#include <cmath>

namespace nmc::iaea_pwr_3d {
Point sample_fuel() {
    Point p;
    do {
        p = {150 * uniform01(), 150 * uniform01(), 20 + 340 * uniform01()};
    } while (!in_fuel(p.x, p.y, p.z));
    return p;
}

bool sample_detector(int response, Point &origin) {
    const double z = 2.5 + 5 * (response / channels_per_height);
    // Flux is measured at the center; power is averaged over assembly p3.
    if (response % channels_per_height != 2) {
        origin = {40, 40, z};
        return true;
    }
    if (z < 20 || z > 360) {
        return false;
    }
    origin = {30 + 20 * uniform01(), 30 + 20 * uniform01(), z};
    return true;
}

double guide(Point p) {
    return std::max(.12, 1 - (sq(p.x) + sq(p.y)) / sq(180.)) * std::sin(pi * (p.z - 8) / 364);
}
} // namespace nmc::iaea_pwr_3d
