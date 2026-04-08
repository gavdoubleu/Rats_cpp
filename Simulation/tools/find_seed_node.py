import h5py
import numpy as np
import argparse


def find_nearest_node(h5_path, target_lat, target_lon):
    with h5py.File(h5_path, 'r') as f:
        latitudes = f['/nodes/latitudes'][:]
        longitudes = f['/nodes/longitudes'][:]
    distances = np.sqrt((latitudes - target_lat)**2 + (longitudes - target_lon)**2)
    seed_node = int(np.argmin(distances))
    print(f"seed_node={seed_node}  lat={latitudes[seed_node]:.5f}  lon={longitudes[seed_node]:.5f}")
    return seed_node


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Find nearest graph node to a lat/lon coordinate")
    parser.add_argument("h5_path", help="Path to rat_ode_medieval.h5")
    parser.add_argument("lat", type=float, help="Target latitude")
    parser.add_argument("lon", type=float, help="Target longitude")
    args = parser.parse_args()
    find_nearest_node(args.h5_path, args.lat, args.lon)
