#pragma once
#include "Geometry.hpp"

namespace nmc {
// Each executable links one implementation of this walk interface.
extern const bool continuous;
// Return false on leakage, otherwise update the endpoint and material.
bool fly(Point &p, int group, int &material);

struct Statistics {
    long long star_hits = 0, transmissions = 0;
    long long shared = 0, starts = 0, paired_events = 0;
};

extern Statistics stats;

} // namespace nmc
