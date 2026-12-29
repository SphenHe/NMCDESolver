#pragma once
#include "Geometry.hpp"

namespace nmc::iaea_pwr_3d {
constexpr int channels_per_height = 3;
constexpr int height_count = 76;
constexpr int normalization_batches = 6;

Point sample_fuel();
bool sample_detector(int response, Point &origin);
double guide(Point p);
} // namespace nmc::iaea_pwr_3d
