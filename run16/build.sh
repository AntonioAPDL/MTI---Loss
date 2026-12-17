#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
g++ -O3 -shared -fPIC engine.cpp -o engine.so
g++ -O3 -shared -fPIC pilot.cpp -o sim.so
g++ -O3 -shared -fPIC fast.cpp -o fast.so
