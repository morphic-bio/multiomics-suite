// Child stages of `multiomics count`: each stage command is this executable's own file,
// started with fexecve on a descriptor opened once when count starts (a file replaced on
// disk later cannot enter the run), in its own process group, with PR_SET_PDEATHSIG so a
// killed parent leaves no stage running. SIGINT and SIGTERM received by count are forwarded
// to the running stage's process group.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace mrun {

struct Executable {
  int fd = -1;
  std::string path;    // resolved path of /proc/self/exe when count started
  std::string sha256;  // of the bytes behind fd
};

// Opens /proc/self/exe (O_CLOEXEC) and hashes it through that descriptor.
Executable open_self_executable();

struct ChildOutcome {
  int exit_status = -1;  // when the child exited normally
  int signal = 0;        // when a signal ended it
  bool interrupted = false;  // count received SIGINT/SIGTERM while it ran
  int interrupt_signal = 0;
  std::string started, ended;  // UTC
  double wall_seconds = 0;
  int64_t max_rss_kib = 0;
  bool ok() const { return signal == 0 && exit_status == 0 && !interrupted; }
  int count_exit_code() const;  // what count exits with after this outcome
};

// Installs the SIGINT/SIGTERM forwarding handlers (idempotent).
void install_signal_forwarding();
// The first SIGINT/SIGTERM count received, or 0.
int received_signal();

// Runs argv (argv[0] is the name shown to the stage; the program is always `exe`) with
// stdout and stderr appended to log_path, `environment` applied over count's own.
ChildOutcome run_child(const Executable& exe, const std::vector<std::string>& argv, const std::string& log_path,
                       const std::vector<std::pair<std::string, std::string>>& environment);

// The last `lines` lines of a text file (for failure records).
std::vector<std::string> tail_lines(const std::string& path, size_t lines);

// An exclusive, non-blocking flock on path (created if needed); the descriptor stays open
// (close-on-exec) for the life of count. Throws UsageError when another process holds it.
int acquire_run_lock(const std::string& path);

}  // namespace mrun
