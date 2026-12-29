set -eu
g++ -O3 -march=native -std=c++17 mc.cpp -o study
./study >raw.csv
./study 1 >loose.csv
./study 2 >tight.csv
sh summarize.sh
