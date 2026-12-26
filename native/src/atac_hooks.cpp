// Permit plan derived from STAR Suite 6e8385375942d59b25b90b3aa9db0a87b9fefc7a.
// MIT license: see native/STAR-SUITE-LICENSE.
#include "atac_hooks.h"
#include "SaturationPermitController.h"
#include "build_identity.h"
#include "open_files.h"
#include <algorithm>
#include <cctype>

namespace {
MultiomicsHost& host(void* p) { return *static_cast<MultiomicsHost*>(p); }
void setRun(void* p, const star::host::RunView& run) {
    static_cast<star::host::RunView&>(host(p).options) = run;
}
}

star::host::Hooks MultiomicsHost::hooks() {
    star::host::Hooks h;
    h.ctx = this;
    h.externalLabel = "atac";
    h.parameter = [](void* p, const std::string& name, const std::vector<std::string>& values,
                     int level, std::string* error) {
        return parseAtacParameter(host(p).options, name, values, level, error);
    };
    h.preflight = [](void* p, const star::host::RunView& run, std::string* error) {
        setRun(p, run);
        star::host::logMain(std::string("Multiomics components: ") + MULTIOMICS_COMPONENTS_JSON + "\n");
        star::host::logMain(raiseOpenFileSoftLimit());
        if (!validateAtacPermitOptions(host(p).options, error)) return false;
        if (preflightStarChromapAtacIfEnabled(host(p).options, run.batchMode)) return true;
        *error = "Chromap ATAC preflight failed; see Log.out\n";
        return false;
    };
    h.start = [](void* p, const star::host::RunView& run, std::string* error) {
        setRun(p, run);
        if (startStarChromapAtacIfEnabled(host(p).options, run.batchMode, host(p).run)) return true;
        *error = "Chromap ATAC start failed; see Log.out\n";
        return false;
    };
    h.finish = [](void* p, const star::host::RunView& run, std::string* error) {
        // The sampler reads options until join; RunView is unchanged during
        // a run, so do not overwrite its storage concurrently here.
        if (runStarChromapAtacIfEnabled(host(p).options, run.batchMode, host(p).run)) return true;
        *error = "Chromap ATAC run failed; see Log.out\n";
        return false;
    };
    h.extraPermitThreads = [](void* p) {
        const auto& o = host(p).options;
        return o.chromapAtac.enabled == 1 ? std::max(0, o.chromapAtac.threads) : 0;
    };
    h.initialFloors = [](void* p, int configured, int floors[3], std::string* error) {
        const auto& o = host(p).options;
        floors[2] = std::max(0, o.dynamicThreadAtacFloor);
        if (o.permitInterface && o.chromapAtac.enabled == 1 && o.dynamicThreadAtacController == 2) {
            const bool featureActive = o.featureWorkEstimate > 0;
            if (featureActive && configured < 3) {
                *error = "three-domain saturation control requires at least 3 configured permits, got " +
                         std::to_string(configured) + "\n";
                return false;
            }
            star::permits::SaturationPermitController::Config config;
            config.configuredPermits = configured;
            config.fixedFeatureFloor = floors[1];
            config.featureActive = featureActive;
            config.workEstimates.map = o.mapWorkEstimate;
            config.workEstimates.feature = o.featureWorkEstimate;
            config.workEstimates.external = o.dynamicThreadAtacWorkEstimate;
            const auto initial = star::permits::SaturationPermitController(config).initialDecision();
            floors[0] = initial.mapFloor;
            floors[1] = initial.featureFloor;
            floors[2] = initial.externalFloor;
        }
        return true;
    };
    h.externalActive = [](void* p) {
        const auto& o = host(p).options;
        std::string mode = o.multiomeAtacPeakMex.inlineMode;
        std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return std::tolower(c); });
        return o.chromapAtac.enabled != 0 || !(mode.empty() || mode == "-" || mode == "none" || mode == "no");
    };
    h.requiresFullPoolAtExit = [](void* p) { return host(p).options.dynamicThreadAtacController == 2; };
    return h;
}
