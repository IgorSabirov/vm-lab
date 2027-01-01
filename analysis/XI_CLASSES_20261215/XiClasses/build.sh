#!/usr/bin/env bash
set -euo pipefail
g++ -O3 -fopenmp -std=c++17 -Wall -Wextra -pedantic code/classes.cpp -o "$1"
