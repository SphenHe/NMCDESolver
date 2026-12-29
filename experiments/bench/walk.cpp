#include <bits/stdc++.h>
using namespace std;
const double D1[] = {1.5, 2}, D2[] = {.4, .3}, a[] = {.03 / 1.5, .04 / 2},
             b[] = {.085 / .4, .01 / .3}, s[] = {.02 / .4, .04 / .3};

double f(double t) {
    return t < 1e-4 ? 1 - t * t / 6 : t / sinh(t);
}

int main(int argc, char **argv) {
    if (argc != 5) {
        return 2;
    }
    double delta = stod(argv[1]);
    int N = stoi(argv[2]), run = stoi(argv[3]);
    bool cv = stoi(argv[4]);
    if (!(delta > 0) || N < 2) {
        return 2;
    }
    cout << "delta,x,y,z,seed,N,mean1,se1,mean2,se2,hits,cross\n" << setprecision(13);
    for (double x0 : {-5., -1., -.5, 0., .5, 1., 5., 2.}) {
        int seed = 25235 + run++;
        mt19937_64 rng(seed);
        auto U = [&]() { return (rng() >> 11) * 0x1p-53; };
        double m[2] = {}, t[2] = {}, y0 = x0 == 2 ? 3 : 0, z0 = x0 == 2 ? -4 : 0;
        long hits = 0, cross = 0;
        for (int n = 0; n < N; n++) {
            double x = x0, y = y0, z = z0, A = 1, B = 1, C = 0, ca = 0, cc = 0;
            for (;;) {
                double r = min({10 - abs(x), 10 - abs(y), 10 - abs(z)});
                int i = x > 0;
                if (r < 1e-6) {
                    double v = x < -10 + 1e-6 ? cos(M_PI * y / 20) * cos(M_PI * z / 20) : 0;
                    double va = v * A - ca, vc = v * C - cc;
                    m[0] += va;
                    t[0] += va * va;
                    m[1] += vc;
                    t[1] += vc * vc;
                    break;
                }
                double l, h, j, old = x;
                if (abs(x) < 1e-7) {
                    hits++;
                    double d = min(delta, .4 * r), q = d * d / 2;
                    int side = U() < .5;
                    cross += side != i;
                    double theta = 2 * M_PI * U();
                    x = side ? d : -d;
                    y += sqrt(2.) * d * cos(theta);
                    z += sqrt(2.) * d * sin(theta);
                    double p1 = D1[side] / (D1[0] + D1[1]), p2 = D2[side] / (D2[0] + D2[1]);
                    l = 2 * p1 / (1 + q * .07 / 3.5);
                    h = 2 * p2 / (1 + q * .095 / .7);
                    j = q * .06 / .7 * l / (1 + q * .095 / .7);
                } else {
                    r = min(r, abs(x));
                    double u = 2 * U() - 1, theta = 2 * M_PI * U(), w = r * sqrt(1 - u * u);
                    x += u * r;
                    y += w * cos(theta);
                    z += w * sin(theta);
                    l = f(r * sqrt(a[i]));
                    h = f(r * sqrt(b[i]));
                    j = s[i] * (l - h) / (b[i] - a[i]);
                }
                // Only sphere steps have centered displacement about old (interface projects).
                if (cv && abs(old) >= 1e-7 && r > .01) {
                    double du = -.26 * exp(-.26 * (old + 10)) * (x - old);
                    ca += A * du;
                    cc += C * du;
                }
                C = C * l + B * j;
                A *= l;
                B *= h;
            }
        }
        cout << delta << "," << x0 << "," << y0 << "," << z0 << "," << seed << "," << N;
        for (int g : {0, 1}) {
            cout << "," << m[g] / N << "," << sqrt((t[g] / N - pow(m[g] / N, 2)) / (N - 1));
        }
        cout << "," << double(hits) / N << "," << double(cross) / N << endl;
    }
}
