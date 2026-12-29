set -eu
cd "$(dirname "$0")/variance"
python3 plot.py
python3 curves.py
