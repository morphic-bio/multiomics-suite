#include "msa/record.hpp"

#include <dirent.h>
#include <unistd.h>

#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "msa/build_info.hpp"
#include "msa/common.hpp"

namespace msa {

double wall_clock_seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

namespace {
std::string iso_time() {
  std::time_t t = std::time(nullptr);
  char buf[64];
  std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S%z", std::localtime(&t));
  return buf;
}

std::string read_first_line(const std::string& path) {
  std::ifstream in(path);
  std::string s;
  std::getline(in, s);
  return s;
}

// Names of running processes whose executable name is STAR (other agents' timed jobs).
std::vector<std::string> star_processes() {
  std::vector<std::string> out;
  DIR* d = opendir("/proc");
  if (!d) return out;
  while (dirent* e = readdir(d)) {
    const std::string pid = e->d_name;
    if (pid.empty() || pid.find_first_not_of("0123456789") != std::string::npos) continue;
    std::string comm = read_first_line("/proc/" + pid + "/comm");
    if (comm == "STAR") out.push_back(pid);
  }
  closedir(d);
  return out;
}
}  // namespace

Value host_snapshot() {
  Value v = Value::dict();
  v["time"] = iso_time();
  char host[256] = {0};
  gethostname(host, sizeof(host) - 1);
  v["hostname"] = std::string(host);
  v["loadavg"] = read_first_line("/proc/loadavg");
  v["online_cpus"] = static_cast<int64_t>(sysconf(_SC_NPROCESSORS_ONLN));
  const int64_t pages = sysconf(_SC_PHYS_PAGES), page = sysconf(_SC_PAGE_SIZE);
  v["memory_gib"] = static_cast<double>(pages) * page / (1024.0 * 1024.0 * 1024.0);
  const auto star = star_processes();
  v["star_processes_running"] = static_cast<int64_t>(star.size());
  return v;
}

RunRecord::RunRecord() {
  host_start_ = host_snapshot();
  run_start_ = wall_clock_seconds();
}

void RunRecord::add_input(const std::string& role, const std::string& path, bool md5) {
  Value v = Value::dict();
  v["path"] = path;
  v["bytes"] = static_cast<int64_t>(file_size(path));
  if (md5 && file_exists(path)) v["md5"] = md5_file(path);
  inputs_[role] = v;
}

void RunRecord::begin_stage(const std::string& name) {
  open_.push_back({name, wall_clock_seconds(), process_cpu_seconds()});
  log_info("stage " + name + " ...");
}

void RunRecord::end_stage() {
  if (open_.empty()) return;
  const Open o = open_.back();
  open_.pop_back();
  StageTiming t;
  t.name = open_.empty() ? o.name : open_.back().name + "." + o.name;
  t.wall_seconds = wall_clock_seconds() - o.t0_wall;
  t.cpu_seconds = process_cpu_seconds() - o.t0_cpu;
  t.peak_rss_mib = peak_rss_mib();
  stages_.push_back(t);
  log_info("stage " + t.name + " done in " + format_double(t.wall_seconds, 4) + " s (cpu " +
           format_double(t.cpu_seconds, 4) + " s)");
}

Value RunRecord::to_value() const {
  Value v = Value::dict();
  v["record_version"] = "1";
  v["build"] = build_info();
  v["host_at_start"] = host_start_;
  v["host_at_end"] = host_snapshot();
  v["threads"] = static_cast<int64_t>(num_threads());
  v["inputs"] = inputs_;
  v["params"] = params_;
  v["results"] = results_;
  Value st = Value::dict();
  double total = 0;
  for (const auto& s : stages_) {
    Value x = Value::dict();
    x["wall_seconds"] = s.wall_seconds;
    x["cpu_seconds"] = s.cpu_seconds;
    x["peak_rss_mib"] = s.peak_rss_mib;
    st[s.name] = x;
    if (s.name.find('.') == std::string::npos) total += s.wall_seconds;  // nested stages are inside their parents
  }
  v["stage_timings"] = st;
  v["total_stage_seconds"] = total;
  v["total_wall_seconds"] = wall_clock_seconds() - run_start_;
  v["peak_rss_mib"] = peak_rss_mib();
  return v;
}

void RunRecord::write_json(const std::string& path) const {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  out << to_value().to_json(2) << "\n";
}

std::string RunRecord::timing_table() const {
  std::ostringstream o;
  o << std::left << std::setw(28) << "stage" << std::right << std::setw(12) << "wall_s" << std::setw(12) << "cpu_s"
    << std::setw(12) << "rss_mib" << "\n";
  for (const auto& s : stages_)
    o << std::left << std::setw(28) << s.name << std::right << std::setw(12) << std::fixed << std::setprecision(2)
      << s.wall_seconds << std::setw(12) << s.cpu_seconds << std::setw(12) << std::setprecision(0) << s.peak_rss_mib
      << "\n";
  return o.str();
}

}  // namespace msa
