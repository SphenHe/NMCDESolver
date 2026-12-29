#pragma once

namespace nmc {
struct Point {
    double x, y, z;
};

extern int tip_height;
bool in_fuel(double x, double y, double z);
bool inside(double x, double y, double z);
int material_at(Point p);
double boundary_distance(Point p, bool is_fuel);

inline double sq(double x) {
    return x * x;
}

} // namespace nmc
