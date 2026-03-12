#!/bin/bash
# Build and run ACO ant colony simulation.
# First run: sudo xcodebuild -license accept
# Then: brew install llvm libomp sdl2

set -e
cd "$(dirname "$0")"

echo "==> Building..."
make all

echo ""
echo "==> Running simulation (1000 steps, 5000 ants, SOA)..."
./build/ant_simu.exe --algo soa --ants 5000 --steps 1000
