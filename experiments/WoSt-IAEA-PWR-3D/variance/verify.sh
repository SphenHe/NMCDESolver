set -eu
for s in 1107 1108 1109 1110; do
    for t in 280 300; do
        ./pair $t 6144 40 $s .05 1 2 >2_${t}_$s.csv 2>2_${t}_$s.log &
        ./var $t 6144 40 $s .05 1 0 >0_${t}_$s.csv 2>0_${t}_$s.log &
    done
    wait
done
