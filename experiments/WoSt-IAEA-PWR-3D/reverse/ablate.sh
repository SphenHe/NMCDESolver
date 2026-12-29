set -eu
g++ -O3 -march=native ablate.cpp -o ablate
for t in 280 300; do
    for s in 271 281 291; do
        ./ablate $t 6144 40 $s .05 1 >X${t}_$s.csv 2>X${t}_$s.log &
    done
done
wait
