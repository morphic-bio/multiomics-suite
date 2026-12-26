// SnapATAC2 2.8.0's tl.motif_enrichment as a path of the regulatory command (--enrichment snapatac2;
// --enrichment-compat snapatac2): every group of regions against the union of the groups' regions, with
// SnapATAC2's own motif scanner. The routines are those of msa/snapatac2_motifs.hpp; this file is the
// command around them (src/regulatory_snapatac2.cpp). The path reads a table of region groups and the
// genome sequence, not the analysis object.
#pragma once

#include <string>

#include "msa/cli_args.hpp"

namespace msa {

// The options of this path, appended to the usage text of the regulatory command.
std::string regulatory_snapatac2_usage();
// True when the options select this path (--enrichment snapatac2, or --enrichment-compat snapatac2
// without another --enrichment). Reads and checks the two options.
bool regulatory_snapatac2_selected(const Args& args);
// The command. With validate_only the options are checked and nothing is read or written.
int run_regulatory_snapatac2(const Args& args, bool validate_only);

// The bundled motif collections of the regulatory command (src/regulatory_cli.cpp): the file name
// and the pinned SHA-256 of a collection; the name of the default collection.
std::string regulatory_bundled_motif_file(const std::string& collection, std::string* sha256);
std::string regulatory_default_motif_collection();

}  // namespace msa
