#include "open_files.h"

#include <sys/resource.h>

#include <cerrno>
#include <cstring>
#include <string>

namespace {
std::string limitText(rlim_t value) {
    return value == RLIM_INFINITY ? std::string("unlimited") : std::to_string(static_cast<unsigned long long>(value));
}

std::string raiseOnce() {
    struct rlimit limit;
    if (getrlimit(RLIMIT_NOFILE, &limit) != 0)
        return std::string("WARNING: could not read the open-file limit: ") + std::strerror(errno) +
               "; continuing\n";
    if (limit.rlim_cur == limit.rlim_max)
        return "Open-file soft limit " + limitText(limit.rlim_cur) + " is already the hard limit\n";
    const rlim_t before = limit.rlim_cur;
    limit.rlim_cur = limit.rlim_max;  // only ever up to the hard limit (soft <= hard always holds)
    if (setrlimit(RLIMIT_NOFILE, &limit) != 0)
        return "WARNING: could not raise the open-file soft limit from " + limitText(before) + " to " +
               limitText(limit.rlim_max) + ": " + std::strerror(errno) +
               "; continuing (Chromap caps its low-memory merge by the soft limit)\n";
    return "Open-file soft limit raised from " + limitText(before) + " to " + limitText(limit.rlim_max) +
           " (the hard limit)\n";
}
}  // namespace

const std::string& raiseOpenFileSoftLimit() {
    static const std::string line = raiseOnce();
    return line;
}
