set -eu
g++ -O3 test.cpp -o test
./test >data.csv
python3 ref.py >log.txt
