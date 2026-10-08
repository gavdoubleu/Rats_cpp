#!/usr/bin/env python3
"""Read/plot SnapshotWriter output (state.bin + state.bin.meta.yaml).

Usage:
    python3 plot_snapshot.py <path/to/state.bin> [--out plot.png]
    python3 plot_snapshot.py <path/to/state.bin> --lat 51.5 --lon -0.1 [--radius-km 20]

Works for both aggregated (spatially-binned) and unaggregated (per-node)
output; the meta YAML's `aggregated` flag says which. For unaggregated
output, "national total" is simply the sum over nodes.

A region query (--lat/--lon) restricts the plot to output bins near a
point instead of the national total: with --radius-km, sums all output
bins within that great-circle radius; without it, uses the single
nearest output bin. Region queries require an aggregated run.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import yaml

EARTH_RADIUS_KM = 6371.0


def load(bin_path: Path):
    meta_path = bin_path.with_suffix(bin_path.suffix + ".meta.yaml")
    meta = yaml.safe_load(meta_path.read_text())

    shape = tuple(meta["shape"])  # [n_snapshots, n_rows, n_output_comps]
    data = np.fromfile(bin_path, dtype=np.float32).reshape(shape)

    time_axis = np.array(meta["time_axis"], dtype=np.float64)
    compartments = meta["compartments"]
    return data, time_axis, compartments, meta


def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance (km) between (lat1, lon1) and arrays (lat2, lon2)."""
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    dlat = lat2 - lat1
    dlon = lon2 - lon1
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(a))


def region_totals(data, meta, lat, lon, radius_km):
    """Sum compartments over output bins near (lat, lon).

    Returns (totals [n_snapshots, n_comps], description string).
    """
    if not meta.get("aggregated", False):
        raise ValueError("Region query requires an aggregated run (bin_centroid_lat/lon not present).")

    bin_lat = np.asarray(meta["bin_centroid_lat"], dtype=np.float64)
    bin_lon = np.asarray(meta["bin_centroid_lon"], dtype=np.float64)
    distances = haversine_km(lat, lon, bin_lat, bin_lon)

    if radius_km is None:
        nearest_idx = int(np.argmin(distances))
        description = (f"Nearest output bin to ({lat}, {lon}) "
                        f"[{distances[nearest_idx]:.2f} km away]")
        return data[:, [nearest_idx], :].sum(axis=1), description

    row_indices = np.where(distances <= radius_km)[0]
    if row_indices.size == 0:
        raise ValueError(f"No output bins within {radius_km} km of ({lat}, {lon}).")
    description = (f"{row_indices.size} output bin(s) within {radius_km} km "
                    f"of ({lat}, {lon})")
    return data[:, row_indices, :].sum(axis=1), description


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bin_path", type=Path)
    parser.add_argument("--out", type=Path, default=None,
                         help="Save plot here instead of showing it")
    parser.add_argument("--lat", type=float, default=None,
                         help="Latitude for a region query (requires --lon)")
    parser.add_argument("--lon", type=float, default=None,
                         help="Longitude for a region query (requires --lat)")
    parser.add_argument("--radius-km", type=float, default=None,
                         help="Region query radius in km; omit to use the nearest output bin")
    args = parser.parse_args()

    if (args.lat is None) != (args.lon is None):
        parser.error("--lat and --lon must be given together")

    data, time_axis, compartments, meta = load(args.bin_path)
    n_snapshots, n_rows, n_comps = data.shape
    print(f"shape={data.shape} aggregated={meta.get('aggregated')} "
          f"n_nodes={meta.get('n_nodes')} n_rows={n_rows}")

    if args.lat is not None:
        totals, description = region_totals(data, meta, args.lat, args.lon, args.radius_km)
        ylabel = f"Total across {description}"
        title = f"Compartmental model output: {args.bin_path.name}\n{description}"
    else:
        totals = data.sum(axis=1)  # [n_snapshots, n_comps]
        ylabel = "Total across all bins/nodes"
        title = f"Compartmental model output: {args.bin_path.name}"

    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 6))
    for c, name in enumerate(compartments):
        ax.plot(time_axis, totals[:, c], label=name)
    ax.set_xlabel("Simulation day")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150)
        print(f"Wrote {args.out}")
    else:
        plt.show()


if __name__ == "__main__":
    sys.exit(main())
