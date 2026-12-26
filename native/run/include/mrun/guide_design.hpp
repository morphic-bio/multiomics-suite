#pragma once
#include <string>
#include <vector>
#include "mrun/json.hpp"

namespace mrun {
// Validate exact guide IDs/sequences against the counting reference; return the control label.
std::string validate_guide_design(const std::string& table, const std::string& reference);
// The tables of the association test, from the same validated design. `guides_text` lists every
// guide (id, target, non_targeting): a targeting guide under its target, a non-targeting guide
// under its own target entry (or its ID when that is empty), an ineligible guide under a label
// no pair may name. `targets_text` lists the targets that may be tested (target, kind): the
// eligible targets as discovery, then the non-targeting groups as negative.
struct GuideTestTables {
  std::string control, guides_text, targets_text;
  size_t guides = 0, targets = 0, negative_groups = 0, ineligible_guides = 0;
};
GuideTestTables guide_test_tables(const std::string& table, const std::string& reference);
// The raw matrix directory of a feature library under STAR Suite's processing directory: its
// cr_assign/<feature type>/<library ID> when that holds the matrix (a table-backed library), else
// the one subdirectory that does (named after the sample or the FASTQ directory).
std::string guide_matrix_directory(const std::string& processing, const std::string& feature_type,
                                   const std::string& library_id);
// Use the unfiltered count matrix. A final barcode without a row has no calls.
Json decode_guide_counts(const std::string& table, const std::string& reference,
                         const std::string& directory, const std::vector<std::string>& cells,
                         const std::string& output, int64_t min_umi);
// Decode this run's ambient-FDR calls, retaining every final cell in the observation table.
Json decode_guide_design(const std::string& table, const std::string& reference,
                         const std::string& calls, const std::vector<std::string>& cells,
                         const std::string& output);
}
