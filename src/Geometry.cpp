#include "Geometry.hpp"
#include <algorithm>
#include <cmath>

namespace nmc {
int tip_height;

// Coordinates and distances are in cm. Materials 1–3 are fuel, 4–5 reflector.
bool in_fuel(double x, double y, double z) {
    if (x < y) {
        std::swap(x, y);
    }
    return z >= 20 && z < 360 && x < (y < 50 ? 150 : y < 90 ? 130 : 110);
}

bool inside(double x, double y, double z) {
    if (x < y) {
        std::swap(x, y);
    }
    return z > 0 && z < 380 &&
           x < (y < 70    ? 170
                : y < 110 ? 150
                : y < 130 ? 130
                : y < 150 ? 110
                          : 70);
}

int material_at(Point p) {
    auto [x, y, z] = p;
    if (x < y) {
        std::swap(x, y);
    }
    bool rod =
        x < 10 || (x > 70 && x < 90 && (y < 10 || y > 70)) || (x < 50 && y > 30 && z > tip_height);
    if (!in_fuel(x, y, z)) {
        return z >= 360 && rod ? 5 : 4;
    }
    return rod ? 3 : x < (y < 30 ? 130 : y < 70 ? 110 : y < 90 ? 90 : y < 110 ? 70 : 30) ? 2 : 1;
}

inline double pos(double x) {
    return std::max(0., x);
}

inline double d2(double x, double y) {
    return sq(pos(x)) + sq(pos(y));
}

double boundary_distance(Point p, bool is_fuel) {
    auto [x, y, z] = p;
    if (x < y) {
        std::swap(x, y);
    }
    if (is_fuel) {
        return std::sqrt(std::min({sq(std::min(z - 20, 360 - z)), sq(150 - x), d2(130 - x, 50 - y),
                                   d2(110 - x, 90 - y)}));
    }
    double d = std::min(
        {sq(std::min(z, 380 - z)), sq(170 - x), d2(150 - x, 70 - y), d2(130 - x, 110 - y)});
    double r = std::min({d2(x - 150, y - 50), d2(x - 130, y - 90), d2(x - 110, y - 110)}) +
               sq(std::max({20 - z, z - 360, 0.}));
    return std::sqrt(std::min(d, r));
}

} // namespace nmc
