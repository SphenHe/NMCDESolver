#define main legacy_main
#include "../WoSt-3D/compare3/mc.cpp"
#undef main

int main() {
    cout << setprecision(15) << "method,h,N,rep,point,estimate,ms\n";
    mt19937_64 master(471125);
    vector<tuple<int, double, int>> jobs;
    for (int n = 256; n <= 16384; n *= 2) {
        for (double h : {1.25, .625}) {
            jobs.emplace_back(0, h, n);
        }
        for (int m : {1, 2, 3}) {
            jobs.emplace_back(m, 1e-5, n);
        }
    }
    for (int rep = -1; rep < 96; rep++) {
        shuffle(jobs.begin(), jobs.end(), master);
        for (auto [m, h, n] : jobs) {
            for (int j = 0; j < 3; j++) {
                RNG r{mt19937_64(master())};
                Acc a;
                auto start = chrono::steady_clock::now();
                for (int i = 0; i < n; i++) {
                    switch (m) {
                    case 0:
                        drw(r, pts[j], h, a);
                        break;
                    case 1:
                        walk<1>(r, pts[j], h, a);
                        break;
                    case 2:
                        walk<2>(r, pts[j], h, a);
                        break;
                    case 3:
                        walk<3>(r, pts[j], h, a);
                        break;
                    }
                }
                double ms =
                    chrono::duration<double, milli>(chrono::steady_clock::now() - start).count();
                if (rep >= 0) {
                    cout << m << ',' << h << ',' << n << ',' << rep << ',' << j << ',' << a.s / n
                         << ',' << ms << '\n';
                }
            }
        }
    }
}
