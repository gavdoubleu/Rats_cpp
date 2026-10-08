#include "plague_rats/spatial_binning.h"
#include <cmath>
#include <unordered_map>

namespace plague_rats {

void buildGridBins(const GraphData& graph, float cell_size_m,
                    std::vector<int>& out_node_to_bin, int& out_n_bins,
                    std::vector<float>& out_bin_centroid_lat,
                    std::vector<float>& out_bin_centroid_lon) {
    const int n_nodes = graph.n_nodes;
    out_node_to_bin.assign(n_nodes, 0);
    out_bin_centroid_lat.clear();
    out_bin_centroid_lon.clear();
    out_n_bins = 0;
    if (n_nodes == 0) return;

    constexpr double kMetresPerDegreeLat = 111320.0;
    double mean_lat = 0.0;
    for (float lat : graph.latitudes) mean_lat += lat;
    mean_lat /= n_nodes;
    const double metres_per_degree_lon =
        kMetresPerDegreeLat * std::cos(mean_lat * M_PI / 180.0);

    std::unordered_map<int64_t, int> cell_to_bin;
    std::vector<double> sum_lat, sum_lon;
    std::vector<int> count;

    for (int n = 0; n < n_nodes; ++n) {
        const double x = graph.longitudes[n] * metres_per_degree_lon;
        const double y = graph.latitudes[n] * kMetresPerDegreeLat;
        const int64_t cell_x = static_cast<int64_t>(std::floor(x / cell_size_m));
        const int64_t cell_y = static_cast<int64_t>(std::floor(y / cell_size_m));
        // Offset to keep the key non-negative-safe across the ~[-2^20,2^20] range.
        const int64_t key = (cell_x + (1LL << 24)) * (1LL << 25) + (cell_y + (1LL << 24));

        auto it = cell_to_bin.find(key);
        int bin;
        if (it == cell_to_bin.end()) {
            bin = out_n_bins++;
            cell_to_bin.emplace(key, bin);
            sum_lat.push_back(0.0);
            sum_lon.push_back(0.0);
            count.push_back(0);
        } else {
            bin = it->second;
        }
        out_node_to_bin[n] = bin;
        sum_lat[bin] += graph.latitudes[n];
        sum_lon[bin] += graph.longitudes[n];
        ++count[bin];
    }

    out_bin_centroid_lat.resize(out_n_bins);
    out_bin_centroid_lon.resize(out_n_bins);
    for (int b = 0; b < out_n_bins; ++b) {
        out_bin_centroid_lat[b] = static_cast<float>(sum_lat[b] / count[b]);
        out_bin_centroid_lon[b] = static_cast<float>(sum_lon[b] / count[b]);
    }
}

}  // namespace plague_rats
