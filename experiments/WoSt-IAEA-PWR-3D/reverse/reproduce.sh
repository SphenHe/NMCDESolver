set -eu
bash run.sh
for t in 280 300; do ./solver $t 512 80 71 .05 1 >C$t.csv 2>C$t.log; done
bash confirm.sh
python3 standalone.py
bash ablate.sh
bash timing.sh
python3 post.py
