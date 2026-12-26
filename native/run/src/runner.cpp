#include "mrun/runner.hpp"

#include <fcntl.h>
#include <openssl/evp.h>
#include <signal.h>
#include <sys/file.h>
#include <sys/prctl.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cerrno>
#include <chrono>
#include <cstring>
#include <deque>
#include <fstream>

#include "mrun/util.hpp"

extern char** environ;

namespace mrun {

namespace {

volatile sig_atomic_t g_signal = 0;
volatile sig_atomic_t g_child_group = 0;

void forward(int signal) {
  if (g_signal == 0) g_signal = signal;
  const pid_t group = static_cast<pid_t>(g_child_group);
  if (group > 0) kill(-group, signal);
}

std::string hash_descriptor(int fd) {
  EVP_MD_CTX* ctx = EVP_MD_CTX_new();
  EVP_DigestInit_ex(ctx, EVP_sha256(), nullptr);
  std::vector<char> buffer(8 << 20);
  off_t offset = 0;
  for (;;) {
    const ssize_t got = pread(fd, buffer.data(), buffer.size(), offset);
    if (got < 0) {
      if (errno == EINTR) continue;
      EVP_MD_CTX_free(ctx);
      usage_error("cannot read the executable: " + std::string(std::strerror(errno)));
    }
    if (got == 0) break;
    EVP_DigestUpdate(ctx, buffer.data(), static_cast<size_t>(got));
    offset += got;
  }
  unsigned char digest[EVP_MAX_MD_SIZE];
  unsigned int length = 0;
  EVP_DigestFinal_ex(ctx, digest, &length);
  EVP_MD_CTX_free(ctx);
  static const char hex[] = "0123456789abcdef";
  std::string out;
  for (unsigned int i = 0; i < length; ++i) {
    out.push_back(hex[digest[i] >> 4]);
    out.push_back(hex[digest[i] & 15]);
  }
  return out;
}

}  // namespace

Executable open_self_executable() {
  Executable exe;
  exe.path = self_executable();
  exe.fd = open("/proc/self/exe", O_RDONLY | O_CLOEXEC);
  if (exe.fd < 0) usage_error("cannot open /proc/self/exe: " + std::string(std::strerror(errno)));
  exe.sha256 = hash_descriptor(exe.fd);
  return exe;
}

int ChildOutcome::count_exit_code() const {
  if (interrupted) return 128 + interrupt_signal;
  if (signal) return 128 + signal;
  return exit_status;
}

void install_signal_forwarding() {
  static bool installed = false;
  if (installed) return;
  struct sigaction action;
  std::memset(&action, 0, sizeof(action));
  action.sa_handler = forward;
  sigemptyset(&action.sa_mask);
  action.sa_flags = SA_RESTART;
  sigaction(SIGINT, &action, nullptr);
  sigaction(SIGTERM, &action, nullptr);
  installed = true;
}

int received_signal() { return static_cast<int>(g_signal); }

ChildOutcome run_child(const Executable& exe, const std::vector<std::string>& argv, const std::string& log_path,
                       const std::vector<std::pair<std::string, std::string>>& environment) {
  ChildOutcome outcome;
  if (argv.empty()) usage_error("empty stage argv");
  make_dirs(parent_dir(log_path));
  const int log = open(log_path.c_str(), O_WRONLY | O_CREAT | O_APPEND | O_CLOEXEC, 0644);
  if (log < 0) usage_error("cannot open " + log_path + ": " + std::strerror(errno));

  // Everything the child needs is prepared before fork (no allocation after it).
  std::vector<std::string> env_strings;
  for (char** e = environ; *e != nullptr; ++e) {
    const std::string entry = *e;
    bool replaced = false;
    for (const auto& kv : environment) replaced = replaced || starts_with(entry, kv.first + "=");
    if (!replaced) env_strings.push_back(entry);
  }
  for (const auto& kv : environment) env_strings.push_back(kv.first + "=" + kv.second);
  std::vector<char*> envp, args;
  for (auto& s : env_strings) envp.push_back(&s[0]);
  envp.push_back(nullptr);
  std::vector<std::string> argv_copy = argv;
  for (auto& s : argv_copy) args.push_back(&s[0]);
  args.push_back(nullptr);

  sigset_t block, previous;
  sigemptyset(&block);
  sigaddset(&block, SIGINT);
  sigaddset(&block, SIGTERM);
  sigprocmask(SIG_BLOCK, &block, &previous);  // no forwarding before the group exists
  const pid_t parent = getpid();
  outcome.started = utc_now_iso();
  const auto start = std::chrono::steady_clock::now();
  const pid_t pid = fork();
  if (pid < 0) {
    sigprocmask(SIG_SETMASK, &previous, nullptr);
    close(log);
    usage_error("fork failed: " + std::string(std::strerror(errno)));
  }
  if (pid == 0) {
    setpgid(0, 0);
    prctl(PR_SET_PDEATHSIG, SIGTERM);
    if (getppid() != parent) _exit(127);
    signal(SIGINT, SIG_DFL);
    signal(SIGTERM, SIG_DFL);
    sigprocmask(SIG_SETMASK, &previous, nullptr);
    dup2(log, STDOUT_FILENO);
    dup2(log, STDERR_FILENO);
    const int null = open("/dev/null", O_RDONLY);
    if (null >= 0) dup2(null, STDIN_FILENO);
    fexecve(exe.fd, args.data(), envp.data());
    const char message[] = "multiomics count: fexecve failed\n";
    (void)!write(STDERR_FILENO, message, sizeof(message) - 1);
    _exit(127);
  }
  setpgid(pid, pid);
  g_child_group = pid;
  sigprocmask(SIG_SETMASK, &previous, nullptr);
  if (g_signal) kill(-pid, g_signal);  // a signal that arrived while blocked
  close(log);

  int status = 0;
  struct rusage usage;
  std::memset(&usage, 0, sizeof(usage));
  for (;;) {
    const pid_t done = wait4(pid, &status, 0, &usage);
    if (done == pid) break;
    if (done < 0 && errno != EINTR) usage_error("wait4 failed: " + std::string(std::strerror(errno)));
  }
  g_child_group = 0;
  outcome.ended = utc_now_iso();
  outcome.wall_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  outcome.max_rss_kib = usage.ru_maxrss;
  if (WIFEXITED(status)) outcome.exit_status = WEXITSTATUS(status);
  if (WIFSIGNALED(status)) outcome.signal = WTERMSIG(status);
  if (g_signal) {
    outcome.interrupted = true;
    outcome.interrupt_signal = static_cast<int>(g_signal);
  }
  return outcome;
}

std::vector<std::string> tail_lines(const std::string& path, size_t lines) {
  std::ifstream in(path);
  std::deque<std::string> last;
  std::string line;
  while (std::getline(in, line)) {
    last.push_back(line.size() > 500 ? line.substr(0, 500) : line);
    if (last.size() > lines) last.pop_front();
  }
  return std::vector<std::string>(last.begin(), last.end());
}

int acquire_run_lock(const std::string& path) {
  const int fd = open(path.c_str(), O_RDWR | O_CREAT | O_CLOEXEC, 0644);
  if (fd < 0) usage_error("cannot open the run lock " + path + ": " + std::strerror(errno));
  if (flock(fd, LOCK_EX | LOCK_NB) != 0) {
    close(fd);
    usage_error("another multiomics count holds " + path + "; wait for it or use another output directory");
  }
  return fd;
}

}  // namespace mrun
