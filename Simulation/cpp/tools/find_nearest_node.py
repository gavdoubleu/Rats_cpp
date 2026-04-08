#!/usr/bin/env python3
"""Find the node closest to a target latitude/longitude in a plague_rats HDF5 graph.

Usage:
    python find_nearest_node.py <graph.h5> <lat> <lon>

Example:
    python find_nearest_node.py ../data/rat_ode_medieval.h5 51.5 -0.12
"""
import sys
import h5py
import numpy as np


def haversine_distances(latitudes_deg, longitudes_deg, target_lat_deg, target_lon_deg):
    """Great-circle distance in km from each node to the target point."""
    lat = np.radians(latitudes_deg)
    lon = np.radians(longitudes_deg)
    target_lat = np.radians(target_lat_deg)
    target_lon = np.radians(target_lon_deg)

    delta_lat = lat - target_lat
    delta_lon = lon - target_lon

    a = np.sin(delta_lat / 2) ** 2 + np.cos(lat) * np.cos(target_lat) * np.sin(delta_lon / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def find_nearest_node(graph_h5_path, target_lat, target_lon):
    with h5py.File(graph_h5_path, "r") as f:
        latitudes = f["nodes/latitudes"][:]
        longitudes = f["nodes/longitudes"][:]

    distances = haversine_distances(latitudes, longitudes, target_lat, target_lon)
    nearest_node = int(np.argmin(distances))

    print(f"Nearest node : {nearest_node}")
    print(f"Node lat/lon : {latitudes[nearest_node]:.5f}, {longitudes[nearest_node]:.5f}")
    print(f"Distance     : {distances[nearest_node]:.3f} km")
    return nearest_node


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)

    graph_h5_path = sys.argv[1]
    target_lat = float(sys.argv[2])
    target_lon = float(sys.argv[3])

    find_nearest_node(graph_h5_path, target_lat, target_lon)
