#pragma once

// Update the endpoint and material. False denotes leakage from the domain.
bool fly(Point &p, int group, int &material) {
    for (;;) {
        steps++;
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
        double screening = axis < 0 ? sqrt(majorant / diffusivity(is_fuel, group))
                                    : sqrt(group ? .325 : .02),
               scaled_radius = screening * radius;
        bool volume_event = uniform01() > scaled_radius / sinh(scaled_radius);
        double distance = volume_event ? radial(scaled_radius) / screening : radius;
        double cos_theta = 2 * uniform01() - 1,
               transverse = distance * sqrt(1 - cos_theta * cos_theta),
               azimuth = 2 * M_PI * uniform01();
        // Neumann star: ray cut after scaled_radius screened radial volume_event draw.
        if (cut_neumann && axis < 0) {
            double dx = transverse * cos(azimuth), dy = transverse * sin(azimuth);
            if (!p.x) {
                dx = abs(dx);
            }
            if (!p.y) {
                dy = abs(dy);
            }
            double tx = p.x + dx < 0 ? -p.x / dx : 2., ty = p.y + dy < 0 ? -p.y / dy : 2.;
            if (min(tx, ty) < 1) {
                double fraction = min(tx, ty);
                p = {tx <= ty ? 0. : p.x + fraction * dx, ty <= tx ? 0. : p.y + fraction * dy,
                     p.z + fraction * distance * cos_theta};
                star_hits++;
                continue;
            }
        }
        Point destination{abs(p.x + transverse * cos(azimuth)),
                          abs(p.y + transverse * sin(azimuth)), p.z + distance * cos_theta};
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
            transmissions += target != is_fuel;
            majorant = screening * screening * diffusivity(target, group);
        }
        p = destination;
        if (!volume_event) {
            continue;
        }
        material = material_at(p);
        if (!group || uniform01() * majorant < absorption[material]) {
            return true;
        }
    }
}
