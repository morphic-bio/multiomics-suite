// SnapATAC2 2.8.0's tl.diff_test as a method of the differential command (--method snapatac2-lr):
// the two-group test of features on presence and absence, with the function's feature filter.
// The routine is diff_test of msa/snapatac2_markers.hpp; this file is the command around it
// (src/differential_snapatac2.cpp). It needs no RapidGLM.
#pragma once

#include <string>

#include "msa/cli_args.hpp"

namespace msa {

// The options of this method, appended to the usage text of the differential command.
std::string differential_snapatac2_usage();
int run_differential_snapatac2(const Args& args);

}  // namespace msa
