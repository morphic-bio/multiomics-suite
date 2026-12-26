#include "atac_hooks.h"
#include "build_identity.h"
#include "numeric_environment.h"
#include "open_files.h"
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unistd.h>

int atac_peak_mex_main(int, char**);
int atac_contract_runner_main(int, char**);
int cbq_chromap_adapter_main(int, char**);
int scrna_build_atac_evidence_main(int, char**);
int scrna_multiome_combine_main(int, char**);
int scrna_compare_multiome_calls_main(int, char**);
int scrna_arc_barcode_table_main(int, char**);
int scrna_build_gex_evidence_main(int, char**);
int multiomics_analyze_main(int, char**);  // analysis layer CLI (analysis/cli/multiomics_analyze.cpp)
int multiomics_count_main(int, char**);      // single-run command (native/run)
int multiomics_reference_main(int, char**);  // reference manifest (native/run)
int multiomics_atac_fragments_main(int, char**);  // fragments.tsv.gz from the AEV1 sidecar (native/run)
int multiomics_pool_fragments_main(int, char**);  // one fragment file from a screen's captures (native/run)
int multiomics_package_main(int, char**);         // native packager: the .h5mu (native/run)

namespace {
// OpenBLAS, linked statically for the analysis layer, starts a thread pool of one thread per CPU
// from a constructor, before main. Only `multiomics analyze` uses BLAS. For every other command
// this constructor, which runs earlier (priority 200; OpenBLAS's is default priority), sets
// OPENBLAS_NUM_THREADS=1 unless the caller set it, and main removes it again, so processing runs
// without the idle pool and see the environment they were given.
bool blasPoolLimited = false;
__attribute__((constructor(200))) void limitBlasPoolOutsideAnalyze() {
    if (std::getenv("OPENBLAS_NUM_THREADS")) return;
    std::string cmdline;
    if (FILE* stream = std::fopen("/proc/self/cmdline", "rb")) {
        char buffer[4096];
        size_t got;
        while ((got = std::fread(buffer, 1, sizeof(buffer), stream)) > 0) cmdline.append(buffer, got);
        std::fclose(stream);
    }
    const size_t first = cmdline.find('\0');
    const std::string command = first == std::string::npos ? "" : cmdline.substr(first + 1, cmdline.find('\0', first + 1) - first - 1);
    if (command == "analyze") return;
    setenv("OPENBLAS_NUM_THREADS", "1", 1);
    blasPoolLimited = true;
}

// `analyze` run by hand gets the settings `count` gives its analysis stages. OpenBLAS and the OpenMP
// runtime read them before main, so the program starts itself once more with them set; the second
// start finds them and goes on.
void restartWithNumericEnvironment(char** argv) {
    const auto missing = missingNumericEnvironment();
    if (missing.empty()) return;
    for (const auto& setting : missing) setenv(setting.first.c_str(), setting.second.c_str(), 1);
    execv("/proc/self/exe", argv);
    std::perror("multiomics analyze: cannot restart with one linear-algebra thread and a fixed kernel");
    std::exit(1);
}

void atacHelp() {
    std::cout << "\nMultiomics Suite " << MULTIOMICS_VERSION << " ATAC parameters:\n";
    for (const auto& option : atacParameterTable())
        std::cout << "  --" << option.name << " <" << option.type
                  << "> (default: " << option.defaultValue << ")\n";
    std::cout << "Subcommands: count (one run from the experiment file; multiomics count --help),\n"
                 "  reference (reference manifest init/check), analyze (the analysis layer), atac-peak-mex,\n"
                 "  atac-fragments (fragments.tsv.gz and its index from the AEV1 sidecar),\n"
                 "  pool-fragments (one coordinate-sorted fragment file from a screen's captures),\n"
                 "  package (the .h5mu from processing outputs; multiomics package --help),\n"
                 "  atac-contract-runner, cbq-chromap-adapter, scrna-build-atac-evidence,\n"
                 "  scrna-multiome-combine, scrna-compare-multiome-calls, scrna-arc-barcode-table,\n"
                 "  scrna-build-gex-evidence\n";
}
}

int main(int argc, char** argv) {
    if (blasPoolLimited) unsetenv("OPENBLAS_NUM_THREADS");
    if (argc > 1) {
        const std::string command(argv[1]);
        if (command == "--version") {
            std::cout << "multiomics " << MULTIOMICS_VERSION << " input_sha256="
                      << MULTIOMICS_INPUT_DIGEST << "\n";
            return 0;
        }
        if (command == "--components") {
            std::cout << MULTIOMICS_COMPONENTS_JSON << "\n";
            return 0;
        }
        if (command == "analyze") {
            restartWithNumericEnvironment(argv);
            return multiomics_analyze_main(argc - 1, argv + 1);
        }
        if (command == "count") {
            // count's stages (processing among them) inherit the raised limit.
            std::cerr << "multiomics: " << raiseOpenFileSoftLimit() << std::flush;
            return multiomics_count_main(argc - 1, argv + 1);
        }
        if (command == "reference") return multiomics_reference_main(argc - 1, argv + 1);
        if (command == "atac-fragments") return multiomics_atac_fragments_main(argc - 1, argv + 1);
        if (command == "pool-fragments") return multiomics_pool_fragments_main(argc - 1, argv + 1);
        if (command == "package") return multiomics_package_main(argc - 1, argv + 1);
        if (command == "atac-peak-mex") return atac_peak_mex_main(argc - 1, argv + 1);
        if (command == "atac-contract-runner") {
            std::cerr << "multiomics: " << raiseOpenFileSoftLimit() << std::flush;
            return atac_contract_runner_main(argc - 1, argv + 1);
        }
        if (command == "cbq-chromap-adapter") return cbq_chromap_adapter_main(argc - 1, argv + 1);
        if (command == "scrna-build-atac-evidence") return scrna_build_atac_evidence_main(argc - 1, argv + 1);
        if (command == "scrna-multiome-combine") return scrna_multiome_combine_main(argc - 1, argv + 1);
        if (command == "scrna-compare-multiome-calls") return scrna_compare_multiome_calls_main(argc - 1, argv + 1);
        if (command == "scrna-arc-barcode-table") return scrna_arc_barcode_table_main(argc - 1, argv + 1);
        if (command == "scrna-build-gex-evidence") return scrna_build_gex_evidence_main(argc - 1, argv + 1);
        if (command == "--help") std::atexit(atacHelp);
    }
    // The processing command (STAR Suite with the ATAC host) runs Chromap; the line also goes to
    // Log.out at preflight.
    if (!(argc > 1 && std::string(argv[1]) == "--help"))
        std::cerr << "multiomics: " << raiseOpenFileSoftLimit() << std::flush;
    MultiomicsHost host;
    auto hooks = host.hooks();
    return star::host::runMain(argc, argv, &hooks);
}
