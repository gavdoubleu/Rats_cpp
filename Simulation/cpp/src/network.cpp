#include "plague_rats/network.h"
#include <H5Cpp.h>
#include <stdexcept>

namespace plague_rats {

namespace {

std::vector<int> read_int32_dataset(const H5::H5File& file, const char* path) {
    H5::DataSet ds = file.openDataSet(path);
    hsize_t dims[1];
    ds.getSpace().getSimpleExtentDims(dims);
    std::vector<int> buf(dims[0]);
    ds.read(buf.data(), H5::PredType::NATIVE_INT32);
    return buf;
}

std::vector<float> read_float32_dataset(const H5::H5File& file, const char* path) {
    H5::DataSet ds = file.openDataSet(path);
    hsize_t dims[1];
    ds.getSpace().getSimpleExtentDims(dims);
    std::vector<float> buf(dims[0]);
    ds.read(buf.data(), H5::PredType::NATIVE_FLOAT);
    return buf;
}

int read_int_attr(const H5::Group& group, const char* name) {
    int value = 0;
    group.openAttribute(name).read(H5::PredType::NATIVE_INT32, &value);
    return value;
}

}  // namespace

GraphData load_graph_from_hdf5(const std::string& h5_path) {
    H5::H5File file(h5_path, H5F_ACC_RDONLY);

    GraphData g;
    H5::Group meta = file.openGroup("metadata");
    g.n_nodes = read_int_attr(meta, "n_nodes");

    g.row_ptr = read_int32_dataset(file, "/graph/csr_row_ptr");
    g.col_idx = read_int32_dataset(file, "/graph/csr_col_idx");
    g.weights = read_float32_dataset(file, "/graph/edge_weights");

    if (static_cast<int>(g.row_ptr.size()) != g.n_nodes + 1)
        throw std::runtime_error("CSR row_ptr length mismatch in " + h5_path);

    // Optional: node coordinates, used only for spatial output aggregation.
    // Absent in older graph files that predate that feature.
    try {
        g.latitudes  = read_float32_dataset(file, "/nodes/latitudes");
        g.longitudes = read_float32_dataset(file, "/nodes/longitudes");
    } catch (const H5::Exception&) {
        g.latitudes.clear();
        g.longitudes.clear();
    }

    return g;
}

}  // namespace plague_rats
