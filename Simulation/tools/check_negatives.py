#!/usr/bin/env python3
"""Check a state .bin file for negative values."""
import sys
import numpy as np
import yaml

def check_negatives(bin_path):
    meta_path = bin_path + ".meta.yaml"
    with open(meta_path) as f:
        meta = yaml.safe_load(f)

    shape = tuple(meta["shape"])
    compartments = meta["compartments"]
    data = np.memmap(bin_path, dtype=np.float32, mode="r", shape=shape)

    neg_mask = data < 0
    if not neg_mask.any():
        print("No negative values found.")
        return

    n_snapshots, n_nodes, n_comps = shape
    for c_idx, comp in enumerate(compartments):
        comp_negs = neg_mask[:, :, c_idx]
        if not comp_negs.any():
            continue
        snap_idxs, node_idxs = np.where(comp_negs)
        print(f"\n{comp}: {len(snap_idxs)} negative entries")
        for s, n in zip(snap_idxs[:10], node_idxs[:10]):
            print(f"  snapshot={s} node={n} value={data[s, n, c_idx]:.6g}")
        if len(snap_idxs) > 10:
            print(f"  ... and {len(snap_idxs) - 10} more")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <state.bin>")
        sys.exit(1)
    check_negatives(sys.argv[1])
