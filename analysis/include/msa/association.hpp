// The guide-target association tests of a pooled CRISPR screen, as `multiomics count` runs
// them: pairs written from the design tables and the object's features, one
// `differential --method sceptre` test per modality and family group, one record.
#pragma once
#include "msa/cli_args.hpp"

namespace msa {
std::string association_usage();
int run_association(const Args& args);
// Validate the design inputs before count starts, without opening its future object.
void validate_association_options(const Args& args, const std::string& targets_text = {});
}  // namespace msa
