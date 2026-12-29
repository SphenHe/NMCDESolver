set -eu
g++ -O3 -march=native pair.cpp -o pair
for t in 280 300; do
    for s in 271 281 291 301 311 321; do
        f=2_${t}_$s
        ./pair $t 6144 40 $s .05 1 2 >$f.csv 2>$f.log &
    done
    wait
done
