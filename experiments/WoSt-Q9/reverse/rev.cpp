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
        if (axis < 0) {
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

struct Ray {
    P p;
    double w;
};

int main(int argc, char **argv) {
    tip = atoi(argv[1]);
    int N = atoi(argv[2]), G = atoi(argv[3]);
    state = atoll(argv[4]);
    eps = .06;
    vector<Ray> a(N), b(N);
    vector<double> cdf(N);
    // Start at thermal detectors. Each reverse cycle maps thermal to fast to thermal.
    for (int j = -1; j < 76; j++) {
        for (auto &v : a) {
            v.w = 1;
            if (j >= 0) {
                v.p = {40, 40, j * 5 + 2.5};
            } else {
                do {
                    v.p = {150 * U(), 150 * U(), 20 + 340 * U()};
                } while (!fuel(v.p.x, v.p.y, v.p.z));
            }
        }
        double logZ = 0;
        cout << j;
        for (int gen = 1; gen <= G; gen++) {
            int m = 0;
            double sum = 0;
            for (auto v : a) {
                int t;
                P p = v.p;
                if (!fly(p, 1, t)) {
                    continue;
                }
                double w = (t <= 3 ? .02 : .04) / mu[t] * 4.5;
                if (!fly(p, 0, t) || t > 3) {
                    continue;
                }
                sum += w;
                cdf[m] = sum;
                b[m++] = {p, 1};
            }
            if (m == 0) {
                return 3;
            }
            logZ += log(sum / N);
            if (gen % 20 == 0) {
                cout << "," << setprecision(14) << logZ;
            }
            int l = 0;
            double r = U();
            for (int i = 0; i < N; i++) {
                double q = (i + r) * sum / N;
                while (l + 1 < m && cdf[l] < q) {
                    l++;
                }
                a[i] = b[l];
            }
        }
        cout << endl;
    }
    cerr << clock() * 1e-6 << " " << stars << " " << trans << endl;
}
