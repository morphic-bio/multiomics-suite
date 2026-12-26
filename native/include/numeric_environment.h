#pragma once
// The linear-algebra settings every analysis runs with. OpenBLAS divides its work by its thread
// count and picks a kernel for the processor it finds; both change the last digits of a result, and
// clustering can turn such a difference into another group. One thread and, on x86-64 processors
// with AVX2 and FMA, one kernel remove both causes. A value the caller set is kept. The suite's own
// parallel work follows --threads.
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

inline std::vector<std::pair<std::string, std::string>> numericEnvironment() {
    std::vector<std::pair<std::string, std::string>> settings;
    settings.emplace_back("OPENBLAS_NUM_THREADS", "1");
    settings.emplace_back("OMP_NUM_THREADS", "1");
#if defined(__x86_64__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"))
        settings.emplace_back("OPENBLAS_CORETYPE", "Haswell");
#endif
    return settings;
}

// The settings above that the environment does not already have.
inline std::vector<std::pair<std::string, std::string>> missingNumericEnvironment() {
    std::vector<std::pair<std::string, std::string>> missing;
    for (const auto& setting : numericEnvironment())
        if (!std::getenv(setting.first.c_str())) missing.push_back(setting);
    return missing;
}
