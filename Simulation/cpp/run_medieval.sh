#!/usr/bin/env bash
# Run from cpp/ — sets up the medieval_run initial state and launches the simulation.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

GRAPH_H5="../data/rat_ode_medieval.h5"
CONFIG="configs/medieval_run/run.yaml"
SEED_LAT=50.6099
SEED_LON=-2.4546

echo "Finding seed node nearest to lat=${SEED_LAT}, lon=${SEED_LON}..."
seed_node=$(python ../tools/find_seed_node.py "$GRAPH_H5" "$SEED_LAT" "$SEED_LON" \
    | grep -oP '(?<=seed_node=)\d+')
echo "  -> seed_node=${seed_node}"

echo "Generating initial state..."
./build/gen_initial_state "$CONFIG" --seed-node "$seed_node"

echo "Running simulation..."
./build/plague_rats_cpp "$CONFIG"
