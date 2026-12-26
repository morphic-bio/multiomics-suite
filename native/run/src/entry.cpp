// Entry points called from native/src/main.cpp (the C++11 integration code stays unchanged).
#include <iostream>

#include "mrun/count.hpp"
#include "mrun/package.hpp"
#include "mrun/reference.hpp"
#include "mrun/util.hpp"

namespace mrun {
int atac_fragments_main(int argc, char** argv);
int pool_fragments_main(int argc, char** argv);
}

int multiomics_count_main(int argc, char** argv) { return mrun::count_main(argc, argv); }

int multiomics_package_main(int argc, char** argv) { return mrun::package_main(argc, argv); }

int multiomics_atac_fragments_main(int argc, char** argv) {
  try {
    return mrun::atac_fragments_main(argc, argv);
  } catch (const mrun::UsageError& error) {
    std::cerr << "ERROR: " << error.what() << "\n";
    return 2;
  }
}

int multiomics_pool_fragments_main(int argc, char** argv) {
  try {
    return mrun::pool_fragments_main(argc, argv);
  } catch (const mrun::UsageError& error) {
    std::cerr << "ERROR: " << error.what() << "\n";
    return 2;
  }
}

int multiomics_reference_main(int argc, char** argv) {
  try {
    return mrun::reference_main(argc, argv);
  } catch (const mrun::UsageError& error) {
    std::cerr << "ERROR: " << error.what() << "\n";
    return 2;
  }
}
