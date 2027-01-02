set -eu
flags=""
if grep -qw avx512f /proc/cpuinfo; then flags=-DLONGVEC; fi
g++ -std=c++17 -O3 -march=native $flags -ffp-contract=off -fno-math-errno -fPIC -shared src/dynamics.cpp -o src/dynamics.so
