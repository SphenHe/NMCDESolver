#pragma once
#include <bits/stdc++.h>
using namespace std;

struct Point {
    double x, y, z;
};

// SplitMix64. Keep draws in the same order for seed-based regression tests.
uint64_t rng_state;

inline double uniform01() {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return ((z ^ (z >> 31)) >> 12) * 0x1p-52 + 0x1p-53;
}

int tip_height;
double interface_tolerance;

// Coordinates and distances are in cm. Materials 1–3 are fuel, 4–5 reflector.
inline bool in_fuel(double x, double y, double z) {
    if (x < y) {
        swap(x, y);
    }
    return z >= 20 && z < 360 && x < (y < 50 ? 150 : y < 90 ? 130 : 110);
}

inline bool inside(double x, double y, double z) {
    if (x < y) {
        swap(x, y);
    }
    return z > 0 && z < 380 &&
           x < (y < 70    ? 170
                : y < 110 ? 150
                : y < 130 ? 130
                : y < 150 ? 110
                          : 70);
}

inline int material_at(Point p) {
    auto [x, y, z] = p;
    if (x < y) {
        swap(x, y);
    }
    bool rod =
        x < 10 || (x > 70 && x < 90 && (y < 10 || y > 70)) || (x < 50 && y > 30 && z > tip_height);
    if (!in_fuel(x, y, z)) {
        return z >= 360 && rod ? 5 : 4;
    }
    return rod ? 3 : x < (y < 30 ? 130 : y < 70 ? 110 : y < 90 ? 90 : y < 110 ? 70 : 30) ? 2 : 1;
}

inline double sq(double x) {
    return x * x;
}

inline double pos(double x) {
    return max(0., x);
}

inline double d2(double x, double y) {
    return sq(pos(x)) + sq(pos(y));
}

inline double boundary_distance(Point p, bool is_fuel) {
    auto [x, y, z] = p;
    if (x < y) {
        swap(x, y);
    }
    if (is_fuel) {
        return sqrt(
            min({sq(min(z - 20, 360 - z)), sq(150 - x), d2(130 - x, 50 - y), d2(110 - x, 90 - y)}));
    }
    double d = min({sq(min(z, 380 - z)), sq(170 - x), d2(150 - x, 70 - y), d2(130 - x, 110 - y)});
    double r = min({d2(x - 150, y - 50), d2(x - 130, y - 90), d2(x - 110, y - 110)}) +
               sq(max({20 - z, z - 360, 0.}));
    return sqrt(min(d, r));
}

double absorption[] = {0, .08, .085, .13, .01, .055};
long long transmissions, leak, bounce, steps, edges, star_hits;

inline double diffusivity(bool is_fuel, int group) {
    return group ? (is_fuel ? .4 : .3) : (is_fuel ? 1.5 : 2.);
}

inline bool resolve_face(Point &p, bool is_fuel, int group, int &axis, double &radius) {
    // probe nearby axis faces, project, and use two-sided current balance
    for (int axis_index = 0; axis_index < 3; axis_index++) {
        for (int s : {-1, 1}) {
            Point v = p;
            double &a = axis_index == 0 ? v.x : axis_index == 1 ? v.y : v.z;
            a += s * interface_tolerance * 1.01;
            if (a < 0 && axis_index != 2) {
                continue;
            }
            bool out = !inside(v.x, v.y, v.z);
            if (!out && in_fuel(v.x, v.y, v.z) == is_fuel) {
                continue;
            }
            a = round(a / 10) * 10;
            double spacing = 2 * interface_tolerance;
            if (out) {
                if (uniform01() <
                    .4692 * spacing / (diffusivity(is_fuel, group) + .4692 * spacing)) {
                    leak++;
                    return false;
                }
                a -= s * spacing;
                bounce++;
            } else {
                auto parallel = [](double x) { return abs(fmod(x, 20.) - 10.); };
                radius = min({axis_index == 0 ? 19.999 : parallel(v.x),
                              axis_index == 1 ? 19.999 : parallel(v.y),
                              axis_index == 2 ? 19.999 : min(v.z - 20, 360 - v.z)});
                if (radius > 2 * interface_tolerance) {
                    axis = axis_index;
                    p = v;
                    return true;
                }
                radius = 0;
                bool cross =
                    uniform01() < diffusivity(!is_fuel, group) /
                                      (diffusivity(is_fuel, group) + diffusivity(!is_fuel, group));
                a += (cross ? s : -s) * spacing;
                transmissions += cross;
            }
            if (inside(v.x, v.y, v.z)) {
                p = v;
                return true;
            }
        }
    }
    // reentrant corner, approach one of its faces
    edges++;
    p.z += interface_tolerance * (uniform01() - .5);
    p.x = abs(p.x + interface_tolerance * (uniform01() - .5));
    p.y = abs(p.y + interface_tolerance * (uniform01() - .5));
    return inside(p.x, p.y, p.z);
}

inline double radial(double a) {
    // conditional screened Green density on [0,a]
    if (a < 2.5) {
        for (;;) {
            double x = uniform01();
            if (uniform01() <=
                4 * x * (1 - x) * (sinh(a * (1 - x)) / (a * (1 - x))) / (sinh(a) / a)) {
                return a * x;
            }
        }
    }
    double den = 1 - exp(-2 * a);
    for (;;) {
        double r = -log(uniform01() * uniform01());
        if (r < a && uniform01() * den < 1 - exp(-2 * (a - r))) {
            return r;
        }
    }
}
