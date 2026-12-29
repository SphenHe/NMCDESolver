#define main legacy_main
#include "../WoSt-3D/compare3/mc.cpp"
#undef main

int main() {
    cout << setprecision(15) << "method,h,N,rep,point,estimate,ms\n";
    mt19937_64 master(193781);
    vector<tuple<int, double, int>> jobs;
    jobs = {{0, .625, 12288}, {1, 1e-5, 10240}, {2, 1e-5, 10240}, {3, 1e-5, 2304}};
    for (int rep = -1; rep < 128; rep++) {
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
