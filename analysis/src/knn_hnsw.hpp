#pragma once
#include "msa/graph.hpp"
namespace msa {
KnnResult knn_hnsw(const DenseMatrix& input, int neighbors, int threads);
}
