#pragma once
#include "atac_options.h"
#include "star_chromap_orchestration.h"

struct MultiomicsHost {
    AtacRunContext options;
    StarChromapAtacAsyncRun run;
    star::host::Hooks hooks();
};
