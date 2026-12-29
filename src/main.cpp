#include "Iteration.hpp"
#include "Solver.hpp"
#include "Random.hpp"
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
    if (argc != 5) {
        return 2;
    }
    using namespace nmc;
    tip_height = std::atoi(argv[1]);
    const int histories = std::atoi(argv[2]);
    const int generations = std::atoi(argv[3]);
    rng_state = std::atoll(argv[4]);
    if ((tip_height != 280 && tip_height != 300) || histories < 1 || generations != 40) {
        return 2;
    }
    const int status = solve(histories, generations);
    if (status) {
        return status;
    }
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line)) {
        if (line.find("VmHWM:") == 0) {
            std::cerr << line << std::endl;
        }
    }
    std::cerr << std::clock() * 1e-6 << " " << stats.star_hits << " " << stats.transmissions << " "
              << stats.shared << " " << stats.starts << " " << stats.paired_events << std::endl;
}
