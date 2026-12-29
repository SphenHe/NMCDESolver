set -eu
g++ -O3 -march=native solver.cpp -o solver
for tip in 280 300; do
    for s in 71 81 91; do
        ./solver $tip 6144 80 $s .05 1 >R${tip}_$s.csv 2>R${tip}_$s.log &
    done
done
wait
for tip in 280 300; do
    ./solver $tip 512 80 71 .05 0 >B$tip.csv 2>B$tip.log &
done
wait
