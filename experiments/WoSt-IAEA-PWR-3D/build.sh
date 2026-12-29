set -eu
cd "$(dirname "$0")/variance"
for p in var pair; do g++ -O3 -std=c++17 -march=native "$p.cpp" -o "$p"; done
