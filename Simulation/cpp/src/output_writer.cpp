#include "plague_rats/output_writer.h"
#include "plague_rats/compartments.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <unistd.h>

namespace plague_rats {

SnapshotWriter::SnapshotWriter(
        const std::string&              bin_path,
        const std::string&              meta_yaml_path,
        int                             n_nodes,
        const std::vector<int>&         output_comp_indices,
        const std::vector<std::string>& output_comp_names,
        float                           snapshot_interval_days,
        float                           flush_interval_days,
        float                           t_end,
        float                           dt,
        const std::vector<int>&         node_to_bin,
        int                             n_bins,
        const std::vector<float>&       bin_centroid_lat,
        const std::vector<float>&       bin_centroid_lon)
    : bin_path_(bin_path)
    , meta_yaml_path_(meta_yaml_path)
    , n_nodes_(n_nodes)
    , n_rows_(node_to_bin.empty() ? n_nodes : n_bins)
    , n_output_comps_(static_cast<int>(output_comp_indices.size()))
    , output_comp_indices_(output_comp_indices)
    , output_comp_names_(output_comp_names)
    , node_to_bin_(node_to_bin)
    , bin_centroid_lat_(bin_centroid_lat)
    , bin_centroid_lon_(bin_centroid_lon)
    , snapshot_interval_days_(snapshot_interval_days)
    , t_end_(t_end)
    , dt_(dt)
    , snapshots_recorded_(0)
    , ring_count_(0)
{
    // Derive step intervals from dt
    snapshot_step_interval_ = std::max(1, static_cast<int>(std::round(snapshot_interval_days / dt)));
    flush_capacity_         = std::max(1, static_cast<int>(std::round(flush_interval_days    / dt))
                                          / snapshot_step_interval_);

    // Total snapshots over the run (time 0 through t_end inclusive)
    n_total_snapshots_ = static_cast<int>(std::round(t_end / snapshot_interval_days)) + 1;

    // Pre-allocate ring buffer
    ring_buffer_.resize(static_cast<size_t>(flush_capacity_) * n_rows_ * n_output_comps_);

    // Open output file and pre-allocate with ftruncate
    file_ = std::fopen(bin_path_.c_str(), "wb");
    if (!file_)
        throw std::runtime_error("Cannot open output file: " + bin_path_);

    const off_t file_bytes = static_cast<off_t>(n_total_snapshots_)
                           * n_rows_ * n_output_comps_ * sizeof(float);
    if (file_bytes > 0) {
        if (ftruncate(fileno(file_), file_bytes) != 0)
            throw std::runtime_error("ftruncate failed for: " + bin_path_);
    }
}

SnapshotWriter::~SnapshotWriter() {
    flush();
    if (file_) {
        std::fclose(file_);
        file_ = nullptr;
    }
    write_meta_yaml();
}

void SnapshotWriter::maybe_record(const float* state, float t) {
    const int step = static_cast<int>(std::round(t / dt_));
    if (step % snapshot_step_interval_ != 0) return;

    // Extract output compartments into ring buffer slot
    const size_t slot_offset = static_cast<size_t>(ring_count_) * n_rows_ * n_output_comps_;
    float* slot = ring_buffer_.data() + slot_offset;

    if (node_to_bin_.empty()) {
        for (int n = 0; n < n_nodes_; ++n) {
            const float* ns = &state[n * N_COMPS];
            for (int c = 0; c < n_output_comps_; ++c)
                slot[n * n_output_comps_ + c] = ns[output_comp_indices_[c]];
        }
    } else {
        std::fill(slot, slot + static_cast<size_t>(n_rows_) * n_output_comps_, 0.0f);
        for (int n = 0; n < n_nodes_; ++n) {
            const int bin = node_to_bin_[n];
            const float* ns = &state[n * N_COMPS];
            float* row = slot + static_cast<size_t>(bin) * n_output_comps_;
            for (int c = 0; c < n_output_comps_; ++c)
                row[c] += ns[output_comp_indices_[c]];
        }
    }

    time_axis_.push_back(t);
    ++ring_count_;

    if (ring_count_ >= flush_capacity_) flush();
}

void SnapshotWriter::flush() {
    if (ring_count_ == 0 || !file_) return;

    const long offset = static_cast<long>(snapshots_recorded_)
                      * n_rows_ * n_output_comps_ * sizeof(float);
    if (std::fseek(file_, offset, SEEK_SET) != 0)
        throw std::runtime_error("fseek failed in SnapshotWriter::flush");

    const size_t n_floats = static_cast<size_t>(ring_count_) * n_rows_ * n_output_comps_;
    const size_t written  = std::fwrite(ring_buffer_.data(), sizeof(float), n_floats, file_);
    if (written != n_floats)
        throw std::runtime_error("fwrite incomplete in SnapshotWriter::flush");

    snapshots_recorded_ += ring_count_;
    ring_count_ = 0;
}

void SnapshotWriter::write_meta_yaml() const {
    std::ofstream f(meta_yaml_path_);
    if (!f.is_open()) return;

    f << "dtype: float32\n";
    f << "shape: [" << snapshots_recorded_ << ", " << n_rows_ << ", " << n_output_comps_ << "]\n";
    f << "n_snapshots: " << snapshots_recorded_ << "\n";
    f << "n_nodes: "     << n_nodes_            << "\n";
    f << "n_rows: "      << n_rows_             << "\n";
    f << "aggregated: "  << (node_to_bin_.empty() ? "false" : "true") << "\n";
    f << "n_output_comps: " << n_output_comps_  << "\n";
    f << "snapshot_interval_days: " << snapshot_interval_days_ << "\n";
    f << "t_end: " << t_end_ << "\n";
    f << "compartments:\n";
    for (const auto& name : output_comp_names_)
        f << "  - " << name << "\n";
    if (!node_to_bin_.empty()) {
        f << "bin_centroid_lat:\n";
        for (float lat : bin_centroid_lat_)
            f << "  - " << lat << "\n";
        f << "bin_centroid_lon:\n";
        for (float lon : bin_centroid_lon_)
            f << "  - " << lon << "\n";
    }
    f << "time_axis:\n";
    for (float t : time_axis_)
        f << "  - " << t << "\n";
}

}  // namespace plague_rats
