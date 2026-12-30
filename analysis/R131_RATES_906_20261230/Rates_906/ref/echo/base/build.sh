#!/bin/sh
set -eu
python3 make_input.py
g++ -Wall -O3 -std=c++17 -fPIC -shared profile.cpp -o profile.so
