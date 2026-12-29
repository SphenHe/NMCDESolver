set -eu
for t in 280 300; do
    for seed in 271 281 291; do
        ./solver $t 6144 40 $seed .05 1 >V${t}_$seed.csv 2>V${t}_$seed.log &
    done
done
wait
for t in 280 300; do
    for seed in 271 281 291; do
        ./solver $t 1280 40 $seed .05 0 >D${t}_$seed.csv 2>D${t}_$seed.log &
    done
done
wait
