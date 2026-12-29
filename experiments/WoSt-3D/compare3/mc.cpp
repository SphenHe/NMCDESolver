#include <bits/stdc++.h>
using namespace std;
constexpr double L = 10, beta0 = .085 / .4, scale = .02 / .085;
const double k = sqrt(beta0);

struct P {
    double x, y, z;
};

P pts[] = {{0, 0, 0}, {2.5, 2.5, -5}, {7.5, 5, 2.5}};

struct RNG {
    mt19937_64 gen;

    double u() {
        return (gen() >> 11) * 0x1p-53;
    }
};

struct Acc {
    double s = 0, s2 = 0;
    long long steps = 0, hits = 0;

    void add(double a) {
        s += a;
        s2 += a * a;
    }
};

void drw(RNG &r, P p, double h, Acc &a) {
    int x = lround(p.x / h), y = lround(p.y / h), z = lround(p.z / h), m = lround(L / h);
    double full = 6 + beta0 * h * h;
    for (;;) {
        ++a.steps;
        int d = int(r.u() * full);
        if (d >= 6) {
            a.add(scale);
            return;
        }
        switch (d) {
        case 0:
            ++x;
            break;
        case 1:
            if (x == 0) {
                ++a.hits;
                x = 1;
            } else {
                --x;
            }
            break;
        case 2:
            ++y;
            break;
        case 3:
            --y;
            break;
        case 4:
            ++z;
            break;
        default:
            --z;
        }
        if (x == m || abs(y) == m || abs(z) == m) {
            a.add(0);
            return;
        }
    }
}

// kind=1 WoS in mirrored cube, 2 WoSt roulette, 3 WoSt survival weighting
template <int kind> void walk(RNG &r, P p, double eps, Acc &a) {
    double w = 1;
    for (;;) {
        double R = L - max({fabs(p.x), fabs(p.y), fabs(p.z)});
        if (R <= eps) {
            a.add(scale * (1 - w));
            return;
        }
        ++a.steps;
        double u = 2 * r.u() - 1;
        if (kind != 1 && p.x == 0) {
            u = fabs(u);
        }
        bool hit = kind != 1 && p.x + R * u < 0;
        double t = hit ? -p.x / u : R, b = k * R, c = k * t;
        double S =
            hit ? (1 + c) * exp(-c) + 2 * (c * cosh(c) - sinh(c)) / expm1(2 * b) : b / sinh(b);
        if (kind == 3) {
            w *= S;
        } else if (r.u() >= S) {
            a.add(scale);
            return;
        }
        double theta = 6.283185307179586 * r.u(), d = t * sqrt(1 - u * u);
        p.x = hit ? 0 : p.x + t * u;
        p.y += d * cos(theta);
        p.z += d * sin(theta);
        if (hit) {
            ++a.hits;
        }
    }
}

int main(int argc, char **argv) {
    int stage = argc > 1 ? atoi(argv[1]) : 0;
    cout << setprecision(15) << "point,method,param,N,rep,seed,estimate,se,steps,hits,ms\n";
    mt19937_64 master(924178 + stage);
    vector<pair<int, double>> jobs = {{0, 2.5},    {0, 1.25}, {0, .625}, {0, .3125},
                                      {0, .15625}, {1, 1e-5}, {2, 1e-5}, {3, 1e-5}};
    if (stage == 1) {
        jobs = {{0, 1.25}, {0, .625}, {1, 1e-5}, {2, 1e-5}, {3, 1e-5}};
    }
    if (stage == 2) {
        jobs = {{0, .625}, {1, 1e-5}, {2, 1e-5}, {3, 1e-5}};
    }
    for (int rep = -1; rep < (stage ? 64 : 32); rep++) {
        shuffle(jobs.begin(), jobs.end(), master);
        for (auto [kind, h] : jobs) {
            for (int j = 0; j < 3; j++) {

                int n = 8192;
                if (stage == 1) {
                    n = kind == 0 ? (h == 1.25 ? 5120 : 2560) : kind == 3 ? 640 : 2560;
                }
                if (stage == 2) {
                    n = kind == 0 ? 11264 : kind == 3 ? 2304 : 9216;
                }
                if (rep < 0) {
                    n = 512;
                }
                auto seed = master();
                RNG r{mt19937_64(seed)};
                Acc a;
                auto start = chrono::steady_clock::now();
                for (int i = 0; i < n; i++) {
                    auto p = pts[j];
                    if (!kind) {
                        drw(r, p, h, a);
                    }
                    if (kind == 1) {
                        walk<1>(r, p, h, a);
                    }
                    if (kind == 2) {
                        walk<2>(r, p, h, a);
                    }
                    if (kind == 3) {
                        walk<3>(r, p, h, a);
                    }
                }
                double ms =
                    chrono::duration<double, milli>(chrono::steady_clock::now() - start).count();
                if (rep >= 0) {
                    cout << j << "," << kind << "," << h << "," << n << "," << rep << "," << seed
                         << "," << a.s / n << ","
                         << sqrt(max(0., a.s2 - a.s * a.s / n) / n / (n - 1)) << ","
                         << double(a.steps) / n << "," << double(a.hits) / n << "," << ms << endl;
                }
            }
        }
    }
    return 0;
}
