// `multiomics package`: the native packager. It reproduces the Python packager
// (scripts/build_multiome_mudata.py with the steps of scripts/build_dogmaplex_lane_mudata.py:
// final cells, feature-type extraction, condition decode) without a Python runtime; the
// Python packager stays in the repository as the test oracle (validation/single_run).
#pragma once

#include <string>
#include <vector>

namespace mrun {

// The arguments of build_multiome_mudata.py that the profiles use.
struct BuildArgs {
  std::string rna_mex_dir;        // read directly (multiome: Solo.out/GeneFull/raw) ...
  std::string combined_mex_dir;   // ... or rows of rna_feature_type from this combined MEX
  std::string rna_feature_type;
  std::string rna_recorded_dir;   // the RNA MEX directory the Python packager records
  std::string atac_mex_dir;
  struct Library {
    std::string modality;      // protein, guide, hash, state, celltag
    std::string feature_type;  // selected from the combined MEX
    std::string recorded_dir;  // <out>/<modality>_mex, as the Python packager records it
    std::string feature_ref;
    std::string source;
  };
  std::vector<Library> libraries;
  bool protein_clr = false;
  std::string celltag_ambient_fdr_dir;
  std::vector<std::string> obs_tables;
  std::string per_barcode_metrics;
  std::string filtered_barcodes;
  bool subset_to_filtered = false;
  bool cell_join_filtered = false;
  bool strip_suffix = false;
  std::string cell_call_source = "unknown";
  std::string output_h5mu;
  std::string builder = "multiomics package";
  std::string version;
};

// Builds and writes the .h5mu; returns a short summary line per modality.
std::vector<std::string> build_mudata(const BuildArgs& args);

// `multiomics package ...` (argv[0] is "package").
int package_main(int argc, char** argv);

}  // namespace mrun
