// Integration validation derived from STAR Suite 6e8385375942d59b25b90b3aa9db0a87b9fefc7a.
// MIT license: see native/STAR-SUITE-LICENSE.
#include "atac_options.h"
#include <sstream>
#include <streambuf>

AtacRunContext::AtacRunContext() {
#define ATAC_PARAMETER(type, name, member, value, typeName, defaultText) member = value;
#include "atac_parameters.def"
#undef ATAC_PARAMETER
}

const std::vector<AtacParameterInfo>& atacParameterTable() {
    static const std::vector<AtacParameterInfo> table = {
#define ATAC_PARAMETER(type, name, member, value, typeName, defaultText) {#name, typeName, defaultText},
#include "atac_parameters.def"
#undef ATAC_PARAMETER
    };
    return table;
}

namespace {
template<class T> bool scalar(const std::string& text, T& result) {
    // Like STAR's ParameterInfoScalar: consume one scalar, not trailing tokens.
    std::istringstream stream(text);
    stream >> result;
    return !stream.fail();
}
template<> bool scalar(const std::string& text, std::string& result) {
    result = text;  // STAR's host tokenizer has already removed quotes.
    return true;
}

// Each producer buffers a line privately. The host facade owns STAR's log
// mutex, so no STAR-private thread-control header or stream is needed here.
class HostLogBuffer : public std::streambuf {
    std::string pending;
    int sync() override {
        if (!pending.empty()) { star::host::logMain(pending); pending.clear(); }
        return 0;
    }
    int_type overflow(int_type ch) override {
        if (!traits_type::eq_int_type(ch, traits_type::eof())) {
            pending += traits_type::to_char_type(ch);
            if (traits_type::to_char_type(ch) == '\n') sync();
        }
        return traits_type::not_eof(ch);
    }
};
}

std::ostream& hostLog() {
    thread_local HostLogBuffer buffer;
    thread_local std::ostream stream(&buffer);
    return stream;
}

bool parseAtacParameter(AtacRunContext& options, const std::string& name,
                        const std::vector<std::string>& values, int level,
                        std::string* error) {
#define ATAC_PARAMETER(type, key, member, value, typeName, defaultText) \
    if (name == #key) { \
        if (values.empty() || !scalar(values.front(), options.member)) { \
            if (error) *error = "invalid scalar value for --" + name; \
            return false; \
        } \
        options.inputLevels[name] = level; \
        return true; \
    }
#include "atac_parameters.def"
#undef ATAC_PARAMETER
    return false;
}

bool validateAtacPermitOptions(const AtacRunContext& p, std::string* error) {
    std::ostringstream out;
    if (p.dynamicThreadTelemetryIntervalSec < 0)
        out << "EXITING: fatal input ERROR: --dynamicThreadTelemetryIntervalSec must be >=0, user-defined value="
            << p.dynamicThreadTelemetryIntervalSec << "\n";
    else if (p.mapFloor < 0 || p.dynamicThreadAtacFloor < 0 || p.featureFloor < 0)
        out << "EXITING: fatal input ERROR: per-domain floors (--dynamicThread{Map,Atac,Feature}Floor) must be >=0\n";
    else if (p.dynamicThreadAtacController < 0 || p.dynamicThreadAtacController > 2)
        out << "EXITING: fatal input ERROR: --dynamicThreadAtacController must be 0, 1, or 2, user-defined value="
            << p.dynamicThreadAtacController << "\n";
    else if (p.dynamicThreadAtacController == 2 &&
             (!p.permitTelemetry || p.dynamicThreadTelemetryIntervalSec <= 0))
        out << "EXITING: fatal input ERROR: --dynamicThreadAtacController 2 requires "
               "--dynamicThreadTelemetry 1 and --dynamicThreadTelemetryIntervalSec > 0\n";
    else if (p.bgzfHierarchy && (!p.permitInterface || p.pfControllerMode != "off" ||
             p.dynamicThreadAtacController != 0 || p.chromapAtac.enabled == 1 || p.variableThreads))
        out << "BGZF hierarchy requires --dynamicThreadInterface 1, --dynamicThreadPfControllerMode off, "
               "--dynamicThreadAtacController 0, --variableThreads 0 and no concurrent ATAC\n";
    else if (p.dynamicThreadAtacController == 2 &&
             (p.pfControllerMode == "active" || p.pfControllerMode == "eta" || p.pfControllerMode == "chunked"))
        out << "EXITING: fatal input ERROR: saturation controller mode 2 owns "
               "the shared MAP/FEATURE/ATAC allocation and cannot be combined "
               "with an applying --dynamicThreadPfControllerMode\n";
    if (error) *error = out.str();
    return out.str().empty();
}
