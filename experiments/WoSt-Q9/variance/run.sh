set -eu
g++ -O3 -march=native var.cpp -o var
for s in 271 281 291 301 311 321; do
    for tip in 280 300; do for mode in 0 1; do
        f=${mode}_${tip}_$s
        ./var $tip 6144 40 $s .05 1 $mode >$f.csv 2>$f.log &
    done; done
    wait
done
