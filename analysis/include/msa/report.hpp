// The report: interactive pages drawn from the tables, records and objects a finished analysis
// wrote. Nothing is computed again from reads; the same outputs give the same report.
//
// Output (under --out-dir):
//   index.html            the dataset report
//   targets/<target>.html one page per tested perturbation target, opened from the dataset report
//   assets/               one pinned copy of plotly.js (MIT), shared by every page
//   figures/<id>.json     each figure of the dataset report as a Plotly figure
//   metrics.json          the summary metrics shown on the first page
//   inventory.tsv         every file a figure was drawn from, with its size and SHA-256
//   run_record.json       options, inputs and what was written
// The pages open offline in a browser; every figure can be saved as PNG from the page.
#pragma once

#include <string>

#include "msa/cli_args.hpp"

namespace msa {

std::string report_usage();
int run_report(const Args& args);
// Checks the options without reading any input (used when a run is planned).
void validate_report_options(const Args& args);

}  // namespace msa
