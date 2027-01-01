set -eu
g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared -fopenmp code/adaptive.cpp -o adaptive.so
