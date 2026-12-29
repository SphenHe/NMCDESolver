#include <bits/stdc++.h>
using namespace std;

struct P {
    double x, y, z;
};

uint64_t state;

inline double U() {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return ((z ^ (z >> 31)) >> 12) * 0x1p-52 + 0x1p-53;
}

int tip;
double eps;

inline bool fuel(double x, double y, double z) {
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

inline int mat(P p) {
    auto [x, y, z] = p;
    if (x < y) {
        swap(x, y);
    }
    bool rod = x < 10 || (x > 70 && x < 90 && (y < 10 || y > 70)) || (x < 50 && y > 30 && z > tip);
    if (!fuel(x, y, z)) {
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

inline double depth(P p, bool f) {
    auto [x, y, z] = p;
    if (x < y) {
        swap(x, y);
    }
    if (f) {
        return sqrt(
            min({sq(min(z - 20, 360 - z)), sq(150 - x), d2(130 - x, 50 - y), d2(110 - x, 90 - y)}));
    }
    double d = min({sq(min(z, 380 - z)), sq(170 - x), d2(150 - x, 70 - y), d2(130 - x, 110 - y)});
    double r = min({d2(x - 150, y - 50), d2(x - 130, y - 90), d2(x - 110, y - 110)}) +
               sq(max({20 - z, z - 360, 0.}));
    return sqrt(min(d, r));
}

double mu[] = {0, .08, .085, .13, .01, .055};
long long trans, leak, bounce, steps, edges, stars;

inline double D(bool f, int g) {
    return g ? (f ? .4 : .3) : (f ? 1.5 : 2.);
}

inline bool plane(P &p, bool f, int g, int &axis, double &radius) {
    // probe nearby axis faces, project, and use two-sided current balance
    for (int j = 0; j < 3; j++) {
        for (int s : {-1, 1}) {
            P v = p;
            double &a = j == 0 ? v.x : j == 1 ? v.y : v.z;
            a += s * eps * 1.01;
            if (a < 0 && j != 2) {
                continue;
            }
            bool out = !inside(v.x, v.y, v.z);
            if (!out && fuel(v.x, v.y, v.z) == f) {
                continue;
            }
            a = round(a / 10) * 10;
            double h = 2 * eps;
            if (out) {
                if (U() < .4692 * h / (D(f, g) + .4692 * h)) {
                    leak++;
                    return false;
                }
                a -= s * h;
                bounce++;
            } else {
                auto parallel = [](double x) { return abs(fmod(x, 20.) - 10.); };
                radius = min({j == 0 ? 19.999 : parallel(v.x), j == 1 ? 19.999 : parallel(v.y),
                              j == 2 ? 19.999 : min(v.z - 20, 360 - v.z)});
                if (radius > 2 * eps) {
                    axis = j;
                    p = v;
                    return true;
                }
                radius = 0;
                bool cross = U() < D(!f, g) / (D(f, g) + D(!f, g));
                a += (cross ? s : -s) * h;
                trans += cross;
            }
            if (inside(v.x, v.y, v.z)) {
                p = v;
                return true;
            }
        }
    }
    // reentrant corner, approach one of its faces
    edges++;
    p.z += eps * (U() - .5);
    p.x = abs(p.x + eps * (U() - .5));
    p.y = abs(p.y + eps * (U() - .5));
    return inside(p.x, p.y, p.z);
}

inline double radial(double a) {
    // conditional screened Green density on [0,a]
    if (a < 2.5) {
        for (;;) {
            double x = U();
            if (U() <= 4 * x * (1 - x) * (sinh(a * (1 - x)) / (a * (1 - x))) / (sinh(a) / a)) {
                return a * x;
            }
        }
    }
    double den = 1 - exp(-2 * a);
    for (;;) {
        double r = -log(U() * U());
        if (r < a && U() * den < 1 - exp(-2 * (a - r))) {
            return r;
        }
    }
}

// The original benchmark writes every 20 generations. The convergence
// driver requests shorter intervals and selects a walk at compile time.
#ifndef CHECKPOINT_INTERVAL
#define CHECKPOINT_INTERVAL 20
#endif
#ifdef REFERENCE_DRW
constexpr bool use_spheres = false;

bool fly(P &p, int g, int &t) {
    constexpr double h = 5.;
    auto snap = [](double z) { return 5 * (floor(z / 5) + .5); };
    if (p.x == 40 && p.y == 40) {
        p.x += U() < .5 ? -2.5 : 2.5;
        p.y += U() < .5 ? -2.5 : 2.5;
    }
    p = {snap(p.x), snap(p.y), snap(p.z)};
    for (;;) {
        t = mat(p);
        double d = D(t <= 3, g), removal = g ? mu[t] : (t <= 3 ? .03 : .04);
        // Uniformization: six proposed faces, with rejected events as self-loops.
        double cap = 2 * d * (g ? .4 : 2.) / (d + (g ? .4 : 2.));
        // Include the Robin leakage coefficient in the rejection envelope.
        cap = max(cap, h / (1 / .4692 + h / (2 * d)));
        double u = U() * (6 * cap + removal * h * h);
        if (u >= 6 * cap) {
            return true;
        }
        int j = int(u / cap);
        P q = p;
        double &a = j < 2 ? q.x : j < 4 ? q.y : q.z;
        a += j % 2 ? h : -h;
        if (q.x < 0 || q.y < 0) {
            continue;
        }
        if (!inside(q.x, q.y, q.z)) {
            if (u - j * cap >= h / (1 / .4692 + h / (2 * d))) {
                continue;
            }
            return false;
        }
        double e = D(fuel(q.x, q.y, q.z), g);
        if (u - j * cap < 2 * d * e / (d + e)) {
            p = q;
        }
    }
}
#else
constexpr bool use_spheres = true;
#ifdef REFERENCE_MIRROR
constexpr bool clip_reflecting_planes = false;
#else
constexpr bool clip_reflecting_planes = true;
#endif
bool fly(P &p, int g, int &t) {
    for (;;) {
        steps++;
        bool f = fuel(p.x, p.y, p.z);
        double R = depth(p, f);
        int axis = -1;
        if (R < eps) {
            R = 0;
            if (!plane(p, f, g, axis, R)) {
                return false;
            }
            if (axis < 0) {
                continue;
            }
        }
        double major = g ? (f ? .13 : .055) : (f ? .03 : .04);
        double k = axis < 0 ? sqrt(major / D(f, g)) : sqrt(g ? .325 : .02), a = k * R;
        bool event = U() > a / sinh(a);
        double r = event ? radial(a) / k : R;
        double u = 2 * U() - 1, b = r * sqrt(1 - u * u), ang = 2 * M_PI * U();
        // Neumann star: ray cut after a screened radial event draw.
        if (clip_reflecting_planes && axis < 0) {
            double dx = b * cos(ang), dy = b * sin(ang);
            if (!p.x) {
                dx = abs(dx);
            }
            if (!p.y) {
                dy = abs(dy);
            }
            double tx = p.x + dx < 0 ? -p.x / dx : 2., ty = p.y + dy < 0 ? -p.y / dy : 2.;
            if (min(tx, ty) < 1) {
                double t = min(tx, ty);
                p = {tx <= ty ? 0. : p.x + t * dx, ty <= tx ? 0. : p.y + t * dy, p.z + t * r * u};
                stars++;
                continue;
            }
        }
        P dest{abs(p.x + b * cos(ang)), abs(p.y + b * sin(ang)), p.z + r * u};
        if (axis >= 0) {
            bool target = U() < D(true, g) / (D(true, g) + D(false, g));
            if (target != fuel(dest.x, dest.y, dest.z)) {
                if (axis == 0) {
                    dest.x = 2 * p.x - dest.x;
                } else if (axis == 1) {
                    dest.y = 2 * p.y - dest.y;
                } else {
                    dest.z = 2 * p.z - dest.z;
                }
            }
            trans += target != f;
            major = k * k * D(target, g);
        }
        p = dest;
        if (!event) {
            continue;
        }
        t = mat(p);
        if (!g || U() * major < mu[t]) {
            return true;
        }
    }
}
#endif // REFERENCE_DRW
constexpr int L = 12;

struct Ray {
    P p;
    double w[L];
    int root;
};

long long shared = 0, starts = 0;

P dir(double r) {
    double z = U() * 2 - 1, b = r * sqrt(1 - z * z), a = U() * 2 * M_PI;
    return {b * cos(a), b * sin(a), r * z};
}

bool back(P &p, double &w) {
    int t;
    if (!fly(p, 1, t)) {
        return false;
    }
    w = (t <= 3 ? .02 : .04) / mu[t] * 4.5;
    return fly(p, 0, t) && t <= 3;
}

double guide(P p) {
    return max(.12, 1 - (sq(p.x) + sq(p.y)) / sq(180.)) * sin(M_PI * (p.z - 8) / 364);
}

// Match two fast-group Green events in overlapping balls. Average over the two
// possible assignments, conditional on the unordered pair of destinations.
struct Event {
    P center;
    double R, q;
    int index;
};

inline double density(P p, P x, double R) {
    double d = sqrt(sq(x.x - p.x) + sq(x.y - p.y) + sq(x.z - p.z));
    return d >= R ? 0. : sinh(sqrt(.02) * (R - d)) / (max(1.e-12, d) * sinh(sqrt(.02) * R));
}

long matches = 0;

int main(int argc, char **argv) {
    tip = atoi(argv[1]);
    int N = atoi(argv[2]), G = atoi(argv[3]);
    state = atoll(argv[4]);
    eps = atof(argv[5]);
    bool pool = atoi(argv[6]);
    int count = pool ? L : 1;
    int mode = atoi(argv[7]);
    vector<double> lineage(N);
    vector<Ray> a(N), b(N);
    vector<double> cdf(N);
    for (int j = -6; j < 76 * 3; j += j < 0 ? 1 : count) {
        double scale = 1;
        int live = N;
        for (int gen = 1; gen <= G; gen++) {
            double sum = 0, s2 = 0;
            int m = 0;
            int pending[8 * 8 * 20];
            fill_n(pending, 1280, -1);
            Event ev[1280];
            for (int i = 0; i < live; i++) {
                Ray v{};
                v.root = i;
                if (gen > 1 || j < 0) {
                    if (gen == 1) {
                        do {
                            v.p = {150 * U(), 150 * U(), 20 + 340 * U()};
                        } while (!fuel(v.p.x, v.p.y, v.p.z));
                        v.w[0] = 1;
                    } else {
                        v = a[i];
                    }
                    double prior = gen == 1 ? 1. : guide(v.p);
                    double w;
                    int t;
                    if (!fly(v.p, 1, t)) {
                        continue;
                    }
                    w = (t <= 3 ? .02 : .04) / mu[t] * 4.5 / prior;
                    double R = t <= 3 ? min({depth(v.p, true), v.p.x, v.p.y}) : 0,
                           x = R * sqrt(.02);
                    if (use_spheres && x > .001 && U() > x / sinh(x)) {
                        P c = v.p, d = dir(radial(x) / sqrt(.02));
                        v.p = {c.x + d.x, c.y + d.y, c.z + d.z};
                        int cell = int(c.x / 20) + 8 * int(c.y / 20) + 64 * int(c.z / 20);
                        if (pending[cell] < 0) {
                            pending[cell] = m;
                            ev[cell] = {c, R, density(c, v.p, R), m};
                        } else {
                            auto z = ev[cell];
                            pending[cell] = -1;
                            Ray &old = b[z.index];
                            double cross = density(c, old.p, R) * density(z.center, v.p, z.R);
                            if (cross > 0) {
                                matches++;
                                double beta = cross / (cross + z.q * density(c, v.p, R));
                                for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                                    double a = old.w[l], d = w * v.w[l];
                                    old.w[l] = a + beta * (d - a);
                                    v.w[l] = d + beta * (a - d);
                                }
                                w = 1;
                            }
                        }
                    } else {
                        if (use_spheres && x > .001) {
                            P d = dir(R);
                            v.p.x += d.x;
                            v.p.y += d.y;
                            v.p.z += d.z;
                        }
                        if (!fly(v.p, 0, t) || t > 3) {
                            continue;
                        }
                    }
                    for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                        v.w[l] *= w;
                    }
                } else {
                    // Reverse detectors: a fast query starts directly, a thermal or power query
                    // first samples G2*S.
                    P p[L];
                    double w[L]{}, R[L]{};
                    int pick = int(U() * count);
                    for (int l = 0; l < count; l++) {
                        int id = j + l, g = id % 3;
                        double z = 2.5 + 5 * (id / 3);
                        p[l] = {40, 40, z};
                        if (g == 2) {
                            if (z < 20 || z > 360) {
                                continue;
                            }
                            p[l] = {30 + 20 * U(), 30 + 20 * U(), z};
                        }
                        int t;
                        if (g && !fly(p[l], 1, t)) {
                            continue;
                        }
                        w[l] = g ? (t <= 3 ? .02 : .04) / mu[t] * 4.5 : 4.5;
                        if (use_spheres && fuel(p[l].x, p[l].y, p[l].z)) {
                            R[l] = min({p[l].x, p[l].y, depth(p[l], true)});
                        }
                    }
                    if (!w[pick]) {
                        continue;
                    }
                    starts++;
                    v.p = p[pick];
                    double k = sqrt(.02), x = k * R[pick];
                    if (use_spheres && x > .001 && U() > x / sinh(x)) {
                        auto d = dir(radial(x) / k);
                        v.p.x += d.x;
                        v.p.y += d.y;
                        v.p.z += d.z;
                        // Balance heuristic over overlapping screened Green balls. The suffix is
                        // traced once.
                        double mass = 0;
                        int hits = 0;
                        for (int l = 0; l < count; l++) {
                            if (w[l] && k * R[l] > .001) {
                                double r = sqrt(sq(v.p.x - p[l].x) + sq(v.p.y - p[l].y) +
                                                sq(v.p.z - p[l].z));
                                if (r < R[l]) {
                                    double q =
                                        sinh(k * (R[l] - r)) / (max(r, 1e-14) * sinh(k * R[l]));
                                    mass += q;
                                    v.w[l] = q * w[l];
                                    hits++;
                                }
                            }
                        }
                        if (!mass) {
                            return 5;
                        }
                        shared += hits > 1;
                        for (int l = 0; l < count; l++) {
                            v.w[l] *= count / mass;
                        }
                    } else {
                        if (x > .001) {
                            auto d = dir(R[pick]);
                            v.p.x += d.x;
                            v.p.y += d.y;
                            v.p.z += d.z;
                        }
                        int t;
                        if (!fly(v.p, 0, t) || t > 3) {
                            continue;
                        }
                        v.w[pick] = count * w[pick];
                    }
                }
                b[m++] = v;
            }
            for (int ii = 0; ii < m; ii++) {
                Ray &v = b[ii];
                double h = guide(v.p);
                for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                    v.w[l] *= h;
                }
                double W = 0;
                for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                    W += v.w[l] * (j >= 0 && (j + l) % 3 == 0 ? .24 : 1.);
                }
                if (W <= 0) {
                    continue;
                }
                W /= j < 0 ? 1 : count;
                s2 += W * W;
                sum += W;
                for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                    v.w[l] /= W;
                }
                cdf[ii] = sum;
            }
            if (!m) {
                if (j >= 0 && !pool && j % 3 == 2) {
                    cout << j << ",0,0\n";
                    break;
                }
                return 3;
            }
            scale *= sum / N;
            if (gen % CHECKPOINT_INTERVAL == 0 || gen == G) {
                double acc[L] = {};
                for (int i = 0; i < m; i++) {
                    for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                        acc[l] += (cdf[i] - (i ? cdf[i - 1] : 0)) * b[i].w[l];
                    }
                }
                for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                    cout << j + l << "," << gen << "," << setprecision(13) << scale * acc[l] / sum
                         << "\n";
                }
                cout.flush();
            }
            double ess = sum * sum / s2;
            bool resample = true;
            if (j >= 0) {
                fill(lineage.begin(), lineage.end(), 0.);
                for (int i = 0; i < m; i++) {
                    lineage[b[i].root] += (cdf[i] - (i ? cdf[i - 1] : 0)) / sum;
                }
                double ss = 0;
                int roots = 0;
                for (double x : lineage) {
                    ss += x * x;
                    roots += x > 0;
                }
                cerr << j << "," << gen << "," << ess << "," << roots << "," << 1 / ss << ","
                     << resample << "\n";
            }
            if (!resample) {
                live = m;
                for (int i = 0; i < m; i++) {
                    a[i] = b[i];
                    double r = (cdf[i] - (i ? cdf[i - 1] : 0)) * N / sum;
                    for (int l = 0; l < (j < 0 ? 1 : count); l++) {
                        a[i].w[l] *= r;
                    }
                }
                continue;
            }
            live = N;
            int idx = 0;
            double q = U();
            for (int i = 0; i < N; i++) {
                double u = (i + q) * sum / N;
                while (idx + 1 < m && cdf[idx] < u) {
                    idx++;
                }
                a[i] = b[idx];
            }
        }
    }
    ifstream f("/proc/self/status");
    string line;
    while (getline(f, line)) {
        if (line.find("VmHWM:") == 0) {
            cerr << line << endl;
        }
    }
    cerr << clock() * 1e-6 << " " << stars << " " << trans << " " << shared << " " << starts << " "
         << matches << endl;
}
