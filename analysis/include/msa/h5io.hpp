// HDF5 input/output: AnnData (.h5ad) and MuData (.h5mu) following the AnnData on-disk
// specification (encoding-version 0.1.0/0.2.0, as written by anndata 0.10 and mudata 0.3),
// and the 10x Genomics feature-barcode matrix (.h5).
#pragma once

#include <string>
#include <vector>

#include "msa/anndata.hpp"

namespace msa {

struct H5WriteOptions {
  int gzip_level = 0;  // 0 = uncompressed (anndata's default)
  std::string encoder = "multiomics-analyze";  // "" writes no encoder attributes, as anndata
  std::string encoder_version = "0.1.0";
};

void write_h5ad(const std::string& path, const AnnData& a, const H5WriteOptions& opt = {});
void write_h5mu(const std::string& path, const MuData& m, const H5WriteOptions& opt = {});

struct H5ReadOptions {
  bool skip_x_if_counts_layer = false;  // inputs: only the counts layer is needed
  bool skip_obsp = false;
  bool skip_varm = false;
  // read_h5mu: modalities whose contents are not read; each keeps its place and name with an
  // empty AnnData (for example each capture's own peak counts when captures are pooled).
  std::vector<std::string> skip_mods;
  // Sparse matrices (csr and csc) keep the type of their values in the file, so that they are
  // written back in it (see StoredType); a value float cannot hold exactly is an error. float32
  // and int32 obs and var columns keep their type; a column of another type Column cannot hold
  // (an int16 or a nullable column) is an error. Off, every matrix is float32 and every numeric
  // column float64 or int64, as the analysis needs.
  bool keep_stored_types = false;
};
AnnData read_h5ad(const std::string& path, const H5ReadOptions& opt = {});
MuData read_h5mu(const std::string& path, const H5ReadOptions& opt = {});

// A feature-barcode matrix as produced by 10x Cell Ranger / Cell Ranger ARC or STARsolo.
struct FeatureMatrix {
  CsrMatrix counts;  // barcodes x features
  std::vector<std::string> barcodes;
  std::vector<std::string> feature_ids;
  std::vector<std::string> feature_names;
  std::vector<std::string> feature_types;
  std::vector<std::string> genomes;
  std::vector<std::string> intervals;
};

FeatureMatrix read_10x_h5(const std::string& path);
// Keep only features whose type equals `type` (e.g. "Gene Expression", "Peaks").
FeatureMatrix select_feature_type(const FeatureMatrix& m, const std::string& type);

// Convert to AnnData with var columns gene_ids/feature_types(/genome, interval) and the counts
// in both X and layers["counts"] (X is later replaced by normalized values).
AnnData feature_matrix_to_anndata(const FeatureMatrix& m, const std::string& modality);

}  // namespace msa
