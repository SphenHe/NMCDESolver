#pragma once
#include "Geometry.hpp"

namespace nmc {
struct SphereStep {
    bool is_fuel, volume_event;
    int axis;
    double majorant, screening;
    double dx, dy, distance, cos_theta;
};

// Sampling returns false on leakage. A rejected event starts another step.
bool sample_step(Point &p, int group, SphereStep &step);
bool accept_step(Point &p, Point destination, int group, int &material, const SphereStep &step);

} // namespace nmc
