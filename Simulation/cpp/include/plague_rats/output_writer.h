#pragma once
#include <cstdio>
#include <string>
#include <vector>

namespace plague_rats {

/// Writes state snapshots to a pre-allocated flat binary file.
///
/// Layout: float32[n_snapshots, n_nodes, n_output_comps], row-major.
/// Snapshots accumulate in a RAM ring buffer; when the buffer reaches
/// flush_capacity snapshots (or on destruction), they are written to disk
/// in a single fwrite for maximum throughput.
///
/// A companion YAML sidecar is written on close describing shape, dtype,
/// compartment names, and time axis for numpy reconstruction:
///   np.fromfile('state.bin', dtype=np.float32)
///     .reshape(n_snapshots, n_nodes, n_output_comps)
class SnapshotWriter {
public:
    SnapshotWriter(const std::string& bin_path,
                   const std::string& meta_yaml_path,
                   int                n_nodes,
                   const std::vector<int>&         output_comp_indices,
                   const std::vector<std::string>& output_comp_names,
                   float              snapshot_interval_days,
                   float              flush_interval_days,
                   float              t_end,
                   float              dt);

    ~SnapshotWriter();

    /// Call after every Euler step. Records a snapshot when
    /// round(t / dt) % snapshot_step_interval == 0.
    void maybe_record(const float* state, float t);

    /// Force-flush any buffered snapshots to disk.
    void flush();

    int snapshots_recorded() const { return snapshots_recorded_; }
    int snapshots_total()    const { return snapshots_recorded_ + ring_count_; }

private:
    void write_meta_yaml() const;

    std::string bin_path_;
    std::string meta_yaml_path_;
    FILE*       file_           = nullptr;
    int         n_nodes_;
    int         n_output_comps_;
    std::vector<int>         output_comp_indices_;
    std::vector<std::string> output_comp_names_;

    int   snapshot_step_interval_;  // record every N steps
    int   flush_capacity_;          // number of snapshots per flush
    float snapshot_interval_days_;
    float t_end_;
    float dt_;

    int n_total_snapshots_;    // pre-computed: ceil(t_end / snapshot_interval_days)
    int snapshots_recorded_;   // total snapshots written to disk so far

    // Ring buffer: flush_capacity * n_nodes * n_output_comps floats
    std::vector<float> ring_buffer_;
    int                ring_count_;  // snapshots currently in buffer

    // Time axis (written to meta YAML)
    std::vector<float> time_axis_;
};

}  // namespace plague_rats
