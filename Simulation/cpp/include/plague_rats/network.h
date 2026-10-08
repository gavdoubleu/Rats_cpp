#pragma once
#include <string>
#include <vector>

namespace plague_rats {

struct GraphData {
    int              n_nodes  = 0;
    std::vector<int> row_ptr;   // length n_nodes + 1
    std::vector<int> col_idx;   // length n_edges
    // Edge weights kept for future use; migration currently uses modifier_cross_node uniformly
    std::vector<float> weights;
    // Per-node coordinates (WGS84 degrees), length n_nodes. Empty if the
    // HDF5 file has no /nodes/latitudes,/nodes/longitudes datasets.
    std::vector<float> latitudes;
    std::vector<float> longitudes;
};

GraphData load_graph_from_hdf5(const std::string& h5_path);

}  // namespace plague_rats
