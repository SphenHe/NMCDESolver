set -eu
for f in raw loose tight; do
    python3 analyze.py $f.csv
    mv summary.csv ${f}_summary.csv
done
