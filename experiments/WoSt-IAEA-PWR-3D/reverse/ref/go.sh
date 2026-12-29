set -e
g++ -O3 -march=native core.cpp -o core
for t in 280 300; do for h in 5 2.5; do ./core $h $t 1.75 2>log${h}_$t; done; done
