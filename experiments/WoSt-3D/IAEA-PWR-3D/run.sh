set -eu
g++ -O3 -march=native core.cpp -o core
for h in 10 5 2.5; do
    for t in 280 300; do ./core $h $t 1.75 2>log${h}_$t; done
    w=1.75
    if [ "$h" = 10 ]; then w=1.1; fi
    ./core $h 280 $w ref 2>logref$h
done
OPENBLAS_NUM_THREADS=1 python3 check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 bench.py
python3 stats.py
