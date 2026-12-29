#include "Sphere.hpp"
#include "Solver.hpp"
#include "Material.hpp"
#include "Random.hpp"
#include <algorithm>
#include <cmath>

namespace nmc {
namespace {
constexpr double interface_tolerance = .05;

bool resolve_face(Point &p, bool is_fuel, int group, int &axis, double &radius) {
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
            a = std::round(a / 10) * 10;
            double spacing = 2 * interface_tolerance;
            if (out) {
                if (uniform01() <
                    .4692 * spacing / (diffusivity(is_fuel, group) + .4692 * spacing)) {
                    return false;
                }
                a -= s * spacing;
            } else {
                auto parallel = [](double x) { return std::abs(std::fmod(x, 20.) - 10.); };
                radius = std::min({axis_index == 0 ? 19.999 : parallel(v.x),
                                   axis_index == 1 ? 19.999 : parallel(v.y),
                                   axis_index == 2 ? 19.999 : std::min(v.z - 20, 360 - v.z)});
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
                stats.transmissions += cross;
            }
            if (inside(v.x, v.y, v.z)) {
                p = v;
                return true;
            }
        }
    }
    // reentrant corner, approach one of its faces
    p.z += interface_tolerance * (uniform01() - .5);
    p.x = std::abs(p.x + interface_tolerance * (uniform01() - .5));
    p.y = std::abs(p.y + interface_tolerance * (uniform01() - .5));
    return inside(p.x, p.y, p.z);
}
} // namespace

bool sample_step(Point &p, int group, SphereStep &step) {
    for (;;) {
        bool is_fuel = in_fuel(p.x, p.y, p.z);
        double radius = boundary_distance(p, is_fuel);
        int axis = -1;
        if (radius < interface_tolerance) {
            radius = 0;
            if (!resolve_face(p, is_fuel, group, axis, radius)) {
                return false;
            }
            if (axis < 0) {
                continue;
            }
        }
        double majorant = group ? (is_fuel ? .13 : .055) : (is_fuel ? .03 : .04);
        double screening = axis < 0 ? std::sqrt(majorant / diffusivity(is_fuel, group))
                                    : std::sqrt(group ? .325 : .02),
               scaled_radius = screening * radius;
        bool volume_event = uniform01() > scaled_radius / std::sinh(scaled_radius);
        double distance = volume_event ? radial(scaled_radius) / screening : radius;
        double cos_theta = 2 * uniform01() - 1,
               transverse = distance * std::sqrt(1 - cos_theta * cos_theta),
               azimuth = 2 * pi * uniform01();
        step = {is_fuel,
                volume_event,
                axis,
                majorant,
                screening,
                transverse * std::cos(azimuth),
                transverse * std::sin(azimuth),
                distance,
                cos_theta};
        return true;
    }
}

bool accept_step(Point &p, Point destination, int group, int &material, const SphereStep &step) {
    const int axis = step.axis;
    double majorant = step.majorant;
    if (axis >= 0) {
        bool target = uniform01() < diffusivity(true, group) /
                                        (diffusivity(true, group) + diffusivity(false, group));
        if (target != in_fuel(destination.x, destination.y, destination.z)) {
            if (axis == 0) {
                destination.x = 2 * p.x - destination.x;
            } else if (axis == 1) {
                destination.y = 2 * p.y - destination.y;
            } else {
                destination.z = 2 * p.z - destination.z;
            }
        }
        stats.transmissions += target != step.is_fuel;
        majorant = step.screening * step.screening * diffusivity(target, group);
    }
    p = destination;
    if (!step.volume_event) {
        return false;
    }
    material = material_at(p);
    if (!group || uniform01() * majorant < absorption[material]) {
        return true;
    }
    return false;
}

} // namespace nmc
