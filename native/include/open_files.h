// Open-file soft limit for the commands that run Chromap.
#pragma once
#include <string>

// Raises RLIMIT_NOFILE's soft limit to the hard limit, as the chromap command line does: Chromap
// Suite 1.2.0's low-memory merge keeps every spill file of a reference open and caps its tasks by
// the soft limit, and the library never changes process limits. Never lowers a limit and never
// goes past the hard limit. Returns one log line (a warning if the limit could not be read or
// raised; the run continues and Chromap's own cap and error message apply). The first call does
// the work; later calls return the same line.
const std::string& raiseOpenFileSoftLimit();
