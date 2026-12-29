#include <bits/stdc++.h>
using namespace std;

struct Row {
    int i;
    double a[2], b[2][6], s, f;
};

int main(int argc, char **argv) {
    double h = stod(argv[1]), tip = stod(argv[2]), omega = stod(argv[3]);
    double hz = argc > 4 ? 2 * h : h;
    int n = round(170 / h), m = round(380 / hz), N = n * n * m,
        off[] = {1, -1, n, -n, n * n, -n * n};
    double d[2][6] = {{0, 1.5, 1.5, 1.5, 2, 2}, {0, .4, .4, .4, .3, .3}},
           abs2[] = {0, .08, .085, .13, .01, .055};
    vector<int> mat(N);
    vector<double> u(N), v(N);
    int nc = 0;
    for (int i = 0; i < N; i++) {
        double x = (i % n + .5) * h, y = (i / n % n + .5) * h, z = (i / n / n + .5) * hz;
        if (x < y) {
            swap(x, y);
        }
        if (x > (y < 70 ? 170 : y < 110 ? 150 : y < 130 ? 130 : y < 150 ? 110 : 70)) {
            continue;
        }
        bool core = x < (y < 50   ? 150
                         : y < 90 ? 130
                                  : 110),
             in = x < (y < 30    ? 130
                       : y < 70  ? 110
                       : y < 90  ? 90
                       : y < 110 ? 70
                                 : 30);
        bool rod =
            (x < 10 || (x > 70 && x < 90 && (y < 10 || y > 70)) || (x < 50 && y > 30 && z > tip));
        int t = mat[i] = (z < 20 || !core) ? 4 : z > 360 ? (rod ? 5 : 4) : rod ? 3 : in ? 2 : 1;
        nc += t <= 3;
        u[i] = 32;
        v[i] = 1 / .135;
    }
    vector<Row> rows[2];
    for (int i = 0; i < N; i++) {
        if (int t = mat[i]) {
            int x = i % n, y = i / n % n, z = i / n / n;
            Row r{};
            r.i = i;
            r.s = t <= 3 ? .02 : .04;
            r.f = t <= 3 ? .135 : 0;
            for (int g = 0; g < 2; g++) {
                double D = d[g][t];
                r.a[g] = g ? abs2[t] : t <= 3 ? .03 : .04;
                for (int j = 0; j < 6; j++) {
                    if ((j == 1 && !x) || (j == 3 && !y)) {
                        continue;
                    }
                    int w = ((!j && x == n - 1) || (j == 2 && y == n - 1) ||
                             (j == 4 && z == m - 1) || (j == 5 && !z))
                                ? 0
                                : mat[i + off[j]];
                    double l = j >= 4 ? hz : h;
                    r.a[g] += w ? (r.b[g][j] = 2 * D * d[g][w] / (D + d[g][w]) / l / l)
                                : 1 / l / (1 / .4692 + l / 2 / D);
                }
            }
            rows[(x + y + z) % 2].push_back(r);
        }
    }
    double k = 1.03, err = 1;
    int it = 0;
    for (; it < 20000 && err > 2e-7; it++) {
        double sum = 0;
        err = 0;
        for (auto &color : rows) {
            for (auto &r : color) {
                int i = r.i;
                double p = r.f * v[i] / k, q = 0;
                for (int j = 0; j < 6; j++) {
                    if (r.b[0][j]) {
                        p += r.b[0][j] * u[i + off[j]];
                        q += r.b[1][j] * v[i + off[j]];
                    }
                }
                double du = p / r.a[0] - u[i];
                u[i] += omega * du;
                double dv = (q + r.s * u[i]) / r.a[1] - v[i];
                v[i] += omega * dv;
                err = max(err, max(fabs(du), fabs(dv)));
                sum += r.f * v[i];
            }
        }
        k = sum / nc;
        if (!isfinite(k) || k < 0) {
            return 2;
        }
        if (it % 500 == 0) {
            cerr << it << " " << k << " " << err << endl;
        }
    }
    ifstream stat("/proc/self/status");
    string line;
    while (getline(stat, line)) {
        if (line.find("VmHWM:") == 0) {
            cerr << line << endl;
        }
    }
    cerr << setprecision(12) << k << " " << it << " " << err << " " << clock() / 1e6 << endl;
    ofstream out((argc > 4 ? "ref" : "") + string(argv[1]) + "_" + argv[2] + ".bin", ios::binary);
    out.write((char *)&k, 8);
    for (auto &a : {&u, &v}) {
        for (auto &f : *a) {
            f /= k;
        }
        out.write((char *)a->data(), 8 * N);
    }
    out.write((char *)mat.data(), 4 * N);
}
