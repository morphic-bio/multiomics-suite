#include "atac_hooks.h"
#include <iomanip>
#include <iostream>

int main(int argc, char** argv) {
    MultiomicsHost host;
    auto& p = host.options;
    bool check = argc > 1 && std::string(argv[1]) == "--check";
    for (int i = check ? 2 : 1; i < argc; i += 2) {
        if (i + 1 == argc) return 3;
        const std::string name(argv[i]), value(argv[i + 1]);
        if (name == "batchMode") p.batchMode = value == "1";
        else if (name == "permitTelemetry") p.permitTelemetry = value == "1";
        else if (name == "permitInterface") p.permitInterface = value == "1";
        else if (name == "bgzfHierarchy") p.bgzfHierarchy = value == "1";
        else if (name == "pfControllerMode") p.pfControllerMode = value;
        else {
            std::string error;
            if (!parseAtacParameter(p, name, {value}, 2, &error)) {
                std::cerr << error << '\n'; return 2;
            }
        }
    }
    if (check) {
        std::string error;
        if (!validateAtacPermitOptions(p, &error)) { std::cerr << error; return 1; }
        return preflightStarChromapAtacIfEnabled(p, p.batchMode) ? 0 : 1;
    }
    std::cout << std::setprecision(17);
#define ATAC_PARAMETER(type, name, member, value, typeName, defaultText) \
    std::cout << #name << '\t' << typeName << '\t' << p.member << '\n';
#include "atac_parameters.def"
#undef ATAC_PARAMETER
}
