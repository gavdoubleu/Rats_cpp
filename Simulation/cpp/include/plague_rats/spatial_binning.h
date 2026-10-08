#pragma once
#include "plague_rats/network.h"
#include <vector>

namespace plague_rats {

// Bins graph nodes into a square grid (cell_size_m metres/side) using an
// equirectangular projection referenced to the mean latitude of the node
// set. Good enough for grouping venue/HLC nodes within a national-scale
// network; not intended for precise georeferencing.
//
// Requires graph.latitudes/longitudes to be populated (see
// load_graph_from_hdf5). out_node_to_bin has size graph.n_nodes; bin ids
// are dense in [0, out_n_bins).
void buildGridBins(const GraphData& graph, float cell_size_m,
                    std::vector<int>& out_node_to_bin, int& out_n_bins,
                    std::vector<float>& out_bin_centroid_lat,
                    std::vector<float>& out_bin_centroid_lon);

}  // namespace plague_rats
