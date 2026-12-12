set -eu
g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared -fopenmp code/guarded.cpp -o guarded.so
