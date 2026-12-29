#pragma once
// A detector batch covers four heights, each with fast, thermal and power channels.
constexpr int channels_per_height = 3;
constexpr int height_count = 76;
constexpr int normalization_batches = 6;
constexpr int batch_width = 4 * channels_per_height;
constexpr int bucket_count = 8 * 8 * 20;

struct Ray {
    Point position;
    double weights[batch_width];
    int root;
};

long long shared = 0, starts = 0;

Point random_displacement(double r) {
    double z = uniform01() * 2 - 1, b = r * sqrt(1 - z * z), a = uniform01() * 2 * M_PI;
    return {b * cos(a), b * sin(a), r * z};
}

double guide(Point p) {
    return max(.12, 1 - (sq(p.x) + sq(p.y)) / sq(180.)) * sin(M_PI * (p.z - 8) / 364);
}

// Match two fast-group Green events in overlapping balls. Average over the two
// possible assignments, conditional on the unordered pair of destinations.
struct Event {
    Point center;
    double R, q;
    int index;
};

inline double density(Point p, Point x, double R) {
    double d = sqrt(sq(x.x - p.x) + sq(x.y - p.y) + sq(x.z - p.z));
    return d >= R ? 0. : sinh(sqrt(.02) * (R - d)) / (max(1.e-12, d) * sinh(sqrt(.02) * R));
}

long paired_events = 0;

// Pairing is local to a generation. Only read an event when its slot is marked pending.
struct PairingTable {
    int pending[bucket_count];
    Event events[bucket_count];

    PairingTable() {
        fill_n(pending, bucket_count, -1);
    }
};

// A negative batch ID samples the global normalization, not a detector.
void initialize_global(Ray &ray) {
    do {
        ray.position = {150 * uniform01(), 150 * uniform01(), 20 + 340 * uniform01()};
    } while (!in_fuel(ray.position.x, ray.position.y, ray.position.z));
    ray.weights[0] = 1;
}

bool propagate(Ray &ray, bool initial, int channels, PairingTable &table, vector<Ray> &survivors,
               int survivor_count) {
    double prior = initial ? 1. : guide(ray.position);
    double multiplier;
    int material;
    if (!fly(ray.position, 1, material)) {
        return false;
    }
    multiplier = (material <= 3 ? .02 : .04) / absorption[material] * 4.5 / prior;
    double radius =
               material <= 3
                   ? min({boundary_distance(ray.position, true), ray.position.x, ray.position.y})
                   : 0,
           scaled_radius = radius * sqrt(.02);
    if (continuous && scaled_radius > .001 && uniform01() > scaled_radius / sinh(scaled_radius)) {
        Point center = ray.position, d = random_displacement(radial(scaled_radius) / sqrt(.02));
        ray.position = {center.x + d.x, center.y + d.y, center.z + d.z};
        int cell = int(center.x / 20) + 8 * int(center.y / 20) + 64 * int(center.z / 20);
        if (table.pending[cell] < 0) {
            table.pending[cell] = survivor_count;
            table.events[cell] = {center, radius, density(center, ray.position, radius),
                                  survivor_count};
        } else {
            auto partner = table.events[cell];
            table.pending[cell] = -1;
            Ray &old = survivors[partner.index];
            double cross = density(center, old.position, radius) *
                           density(partner.center, ray.position, partner.R);
            if (cross > 0) {
                paired_events++;
                double swap_probability =
                    cross / (cross + partner.q * density(center, ray.position, radius));
                for (int channel = 0; channel < channels; channel++) {
                    double old_weight = old.weights[channel],
                           new_weight = multiplier * ray.weights[channel];
                    old.weights[channel] =
                        old_weight + swap_probability * (new_weight - old_weight);
                    ray.weights[channel] =
                        new_weight + swap_probability * (old_weight - new_weight);
                }
                // The pair update already applied the multiplier to both contributions.
                multiplier = 1;
            }
        }
    } else {
        if (continuous && scaled_radius > .001) {
            Point d = random_displacement(radius);
            ray.position.x += d.x;
            ray.position.y += d.y;
            ray.position.z += d.z;
        }
        if (!fly(ray.position, 0, material) || material > 3) {
            return false;
        }
    }
    for (int channel = 0; channel < channels; channel++) {
        ray.weights[channel] *= multiplier;
    }

    return true;
}

enum class Launch { accepted, absorbed, invalid_density };

// Only the first generation starts at detector coordinates. Later generations
// use the resampled endpoint even for detectors that originally shared a path.
Launch launch_detector(Ray &ray, int first_response) {
    constexpr int count = batch_width;
    // Each height occupies three consecutive slots: fast flux, thermal flux, power.
    // Reverse detectors: a fast query starts directly, a thermal or power query first samples G2*S.
    Point origins[batch_width];
    double initial_weights[batch_width]{}, radii[batch_width]{};
    int selected = int(uniform01() * count);
    for (int channel = 0; channel < count; channel++) {
        int id = first_response + channel, response_type = id % channels_per_height;
        double z = 2.5 + 5 * (id / channels_per_height);
        origins[channel] = {40, 40, z};
        if (response_type == 2) {
            if (z < 20 || z > 360) {
                continue;
            }
            origins[channel] = {30 + 20 * uniform01(), 30 + 20 * uniform01(), z};
        }
        int material;
        if (response_type && !fly(origins[channel], 1, material)) {
            continue;
        }
        initial_weights[channel] =
            response_type ? (material <= 3 ? .02 : .04) / absorption[material] * 4.5 : 4.5;
        if (continuous && in_fuel(origins[channel].x, origins[channel].y, origins[channel].z)) {
            radii[channel] = min({origins[channel].x, origins[channel].y,
                                  boundary_distance(origins[channel], true)});
        }
    }
    if (!initial_weights[selected]) {
        return Launch::absorbed;
    }
    starts++;
    ray.position = origins[selected];
    double screening = sqrt(.02), scaled_radius = screening * radii[selected];
    if (continuous && scaled_radius > .001 && uniform01() > scaled_radius / sinh(scaled_radius)) {
        auto d = random_displacement(radial(scaled_radius) / screening);
        ray.position.x += d.x;
        ray.position.y += d.y;
        ray.position.z += d.z;
        // Balance heuristic over overlapping screened Green balls. The suffix is traced once.
        double mass = 0;
        int hits = 0;
        for (int channel = 0; channel < count; channel++) {
            if (initial_weights[channel] && screening * radii[channel] > .001) {
                double distance = sqrt(sq(ray.position.x - origins[channel].x) +
                                       sq(ray.position.y - origins[channel].y) +
                                       sq(ray.position.z - origins[channel].z));
                if (distance < radii[channel]) {
                    double density_weight =
                        sinh(screening * (radii[channel] - distance)) /
                        (max(distance, 1e-14) * sinh(screening * radii[channel]));
                    mass += density_weight;
                    ray.weights[channel] = density_weight * initial_weights[channel];
                    hits++;
                }
            }
        }
        if (!mass) {
            return Launch::invalid_density;
        }
        shared += hits > 1;
        for (int channel = 0; channel < count; channel++) {
            ray.weights[channel] *= count / mass;
        }
    } else {
        if (scaled_radius > .001) {
            auto d = random_displacement(radii[selected]);
            ray.position.x += d.x;
            ray.position.y += d.y;
            ray.position.z += d.z;
        }
        int material;
        if (!fly(ray.position, 0, material) || material > 3) {
            return Launch::absorbed;
        }
        ray.weights[selected] = count * initial_weights[selected];
    }

    return Launch::accepted;
}

struct Population {
    vector<Ray> parents, survivors;
    vector<double> cdf, lineage;
    int size = 0;
    double total = 0, squared_sum = 0;

    explicit Population(int n) : parents(n), survivors(n), cdf(n), lineage(n) {}

    // Accumulate the unnormalized CDF before dividing each response by its weight.
    void normalize(int first_response, int channels) {
        total = squared_sum = 0;
        for (int index = 0; index < size; index++) {
            Ray &ray = survivors[index];
            double h = guide(ray.position);
            for (int channel = 0; channel < channels; channel++) {
                ray.weights[channel] *= h;
            }
            double weight = 0;
            for (int channel = 0; channel < channels; channel++) {
                weight +=
                    ray.weights[channel] *
                    (first_response >= 0 && (first_response + channel) % channels_per_height == 0
                         ? .24
                         : 1.);
            }
            if (weight <= 0) {
                continue;
            }
            weight /= channels;
            squared_sum += weight * weight;
            total += weight;
            for (int channel = 0; channel < channels; channel++) {
                ray.weights[channel] /= weight;
            }
            cdf[index] = total;
        }
    }

    double mass(int i) const {
        return cdf[i] - (i ? cdf[i - 1] : 0);
    }

    void checkpoint(int first_response, int generation, int channels, double scale) const {
        double response[batch_width]{};
        for (int i = 0; i < size; ++i) {
            for (int channel = 0; channel < channels; ++channel) {
                response[channel] += mass(i) * survivors[i].weights[channel];
            }
        }
        for (int channel = 0; channel < channels; ++channel) {
            cout << first_response + channel << ',' << generation << ',' << setprecision(13)
                 << scale * response[channel] / total << '\n';
        }
        cout.flush();
    }

    void diagnostics(int first_response, int generation) {
        const double ess = total * total / squared_sum;
        fill(lineage.begin(), lineage.end(), 0.);
        for (int i = 0; i < size; ++i) {
            lineage[survivors[i].root] += mass(i) / total;
        }
        int roots = 0;
        double sum_squares = 0;
        for (double fraction : lineage) {
            sum_squares += fraction * fraction;
            roots += fraction > 0;
        }
        // Last column preserves the historical resampling flag (always on here).
        cerr << first_response << ',' << generation << ',' << ess << ',' << roots << ','
             << 1 / sum_squares << ",1\n";
    }

    void resample() {
        // One uniform offset per systematic sweep, including the final generation.
        int index = 0;
        const double offset = uniform01();
        const int n = parents.size();
        for (int i = 0; i < n; ++i) {
            const double target = (i + offset) * total / n;
            while (index + 1 < size && cdf[index] < target) {
                ++index;
            }
            parents[i] = survivors[index];
        }
    }
};

int run_batch(Population &population, int first_response, int generations) {
    const bool global = first_response < 0;
    const int channels = global ? 1 : batch_width;
    const int histories = population.parents.size();
    double scale = 1;
    for (int generation = 1; generation <= generations; ++generation) {
        PairingTable table;
        population.size = 0;
        for (int i = 0; i < histories; ++i) {
            Ray ray{};
            ray.root = i;
            if (generation == 1 && !global) {
                const auto result = launch_detector(ray, first_response);
                if (result == Launch::invalid_density) {
                    return 5;
                }
                if (result == Launch::absorbed) {
                    continue;
                }
            } else {
                if (generation == 1) {
                    initialize_global(ray);
                } else {
                    ray = population.parents[i];
                }
                if (!propagate(ray, generation == 1, channels, table, population.survivors,
                               population.size)) {
                    continue;
                }
            }
            population.survivors[population.size++] = ray;
        }
        if (!population.size) {
            return 3;
        }
        population.normalize(first_response, channels);
        scale *= population.total / histories;
        if (generation % 10 == 0 || generation == generations) {
            population.checkpoint(first_response, generation, channels, scale);
        }
        if (!global) {
            population.diagnostics(first_response, generation);
        }
        population.resample();
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc != 5) {
        return 2;
    }
    tip_height = atoi(argv[1]);
    const int histories = atoi(argv[2]);
    const int generations = atoi(argv[3]);
    rng_state = atoll(argv[4]);
    interface_tolerance = .05;
    if ((tip_height != 280 && tip_height != 300) || histories < 1 || generations != 40) {
        return 2;
    }
    Population population(histories);
    for (int first = -normalization_batches; first < height_count * channels_per_height;
         first += first < 0 ? 1 : batch_width) {
        const int status = run_batch(population, first, generations);
        if (status) {
            return status;
        }
    }
    ifstream f("/proc/self/status");
    string line;
    while (getline(f, line)) {
        if (line.find("VmHWM:") == 0) {
            cerr << line << endl;
        }
    }
    cerr << clock() * 1e-6 << " " << star_hits << " " << transmissions << " " << shared << " "
         << starts << " " << paired_events << endl;
}
