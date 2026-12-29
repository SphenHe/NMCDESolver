set -eu
./solver 280 6144 40 271 .05 1 >vtest.csv 2>vtest.log
./solver 280 1280 40 271 .05 0 >dtest.csv 2>dtest.log
./ablate 280 6144 40 271 .05 1 >xtest.csv 2>xtest.log
cmp vtest.csv V280_271.csv
cmp dtest.csv D280_271.csv
cmp xtest.csv X280_271.csv
