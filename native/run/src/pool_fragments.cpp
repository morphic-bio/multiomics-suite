// `multiomics pool-fragments`: the fragments of a screen's captures as one BGZF fragment file.
// Every record of every input is kept. A record changes only by the capture prefix on its
// barcode (<capture>_<barcode>, the cell names of a pooled analysis). Records are merged by
// chromosome (in the order of --chrom-sizes) and start; records at the same position come in
// the order the captures are given, and within a capture in the order of its file.
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/thread_pool.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <queue>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "mrun/json.hpp"
#include "mrun/util.hpp"

namespace mrun {

namespace {

std::string usage() {
  return "usage: multiomics pool-fragments --out POOLED.tsv.gz --chrom-sizes FILE [--threads N]\n"
         "                                 CAPTURE=FRAGMENTS.tsv.gz ...\n"
         "Merges coordinate-sorted fragment files by position, with each barcode prefixed by its\n"
         "capture, and writes POOLED.tsv.gz and a record beside it (pool_fragments_record.json).\n";
}

// A field of digits, or the reason the record is refused.
bool parse_number(const char* begin, const char* end, uint64_t* value) {
  if (begin == end || end - begin > 18) return false;
  uint64_t v = 0;
  for (const char* c = begin; c != end; ++c) {
    if (*c < '0' || *c > '9') return false;
    v = v * 10 + static_cast<uint64_t>(*c - '0');
  }
  *value = v;
  return true;
}

class Input {
 public:
  Input(std::string capture, std::string path, hts_tpool* pool) : capture_(std::move(capture)), path_(std::move(path)) {
    file_ = bgzf_open(path_.c_str(), "r");
    if (!file_) usage_error("cannot open " + path_);
    if (pool && bgzf_thread_pool(file_, pool, 0) != 0) {
      bgzf_close(file_);
      file_ = nullptr;
      usage_error("cannot start reading " + path_ + " on the thread pool");
    }
  }
  ~Input() {
    if (file_) bgzf_close(file_);
    std::free(line_.s);
  }
  Input(const Input&) = delete;
  Input& operator=(const Input&) = delete;

  bool next(const std::unordered_map<std::string, uint32_t>& ranks) {
    for (;;) {
      const int n = bgzf_getline(file_, '\n', &line_);
      if (n == -1) return false;
      if (n < 0) usage_error(path_ + ": read failed");
      if (line_.l > 0 && line_.s[0] != '#') break;
    }
    const char* s = line_.s;
    const char* end = s + line_.l;
    const char* tab[4];
    const char* from = s;
    for (auto& t : tab) {
      t = static_cast<const char*>(std::memchr(from, '\t', static_cast<size_t>(end - from)));
      if (!t) refuse("expected five fields");
      from = t + 1;
    }
    const size_t chrom_length = static_cast<size_t>(tab[0] - s);
    if (chrom_length != chrom_name_.size() || std::memcmp(s, chrom_name_.data(), chrom_length) != 0) {
      chrom_name_.assign(s, chrom_length);
      const auto found = ranks.find(chrom_name_);
      if (found == ranks.end()) refuse("chromosome " + chrom_name_ + " is not in --chrom-sizes");
      chrom_ = found->second;
    }
    uint64_t stop = 0, count = 0;
    if (!parse_number(tab[0] + 1, tab[1], &start_) || !parse_number(tab[1] + 1, tab[2], &stop) || stop < start_)
      refuse("invalid coordinates");
    if (tab[3] == tab[2] + 1) refuse("empty barcode");
    if (!parse_number(tab[3] + 1, end, &count) || count == 0) refuse("invalid fragment count");
    if (seen_ && std::make_pair(chrom_, start_) < std::make_pair(previous_chrom_, previous_start_))
      refuse("the file is not sorted by chromosome (in the order of --chrom-sizes) and start");
    seen_ = true;
    previous_chrom_ = chrom_;
    previous_start_ = start_;
    barcode_ = static_cast<size_t>(tab[2] + 1 - s);
    multiplicity_ += count;
    ++lines_;
    return true;
  }

  void append_to(std::string* out) const {
    out->append(line_.s, barcode_);
    out->append(capture_);
    out->push_back('_');
    out->append(line_.s + barcode_, line_.l - barcode_);
    out->push_back('\n');
  }

  uint32_t chrom() const { return chrom_; }
  uint64_t start() const { return start_; }
  uint64_t lines() const { return lines_; }
  uint64_t multiplicity() const { return multiplicity_; }
  const std::string& capture() const { return capture_; }
  const std::string& path() const { return path_; }

 private:
  [[noreturn]] void refuse(const std::string& why) const {
    usage_error(path_ + ", record " + std::to_string(lines_ + 1) + ": " + why);
  }

  std::string capture_, path_, chrom_name_;
  BGZF* file_ = nullptr;
  kstring_t line_{0, 0, nullptr};
  uint32_t chrom_ = 0, previous_chrom_ = 0;
  uint64_t start_ = 0, previous_start_ = 0, lines_ = 0, multiplicity_ = 0;
  size_t barcode_ = 0;
  bool seen_ = false;
};

struct PoolDeleter {
  void operator()(hts_tpool* pool) const {
    if (pool) hts_tpool_destroy(pool);
  }
};

// A BGZF file on the pool must close before the pool does, also when a record is refused.
struct BgzfCloser {
  void operator()(BGZF* file) const {
    if (file) bgzf_close(file);
  }
};

// The partial output of a run that stopped.
struct RemoveUnlessKept {
  std::string path;
  bool keep = false;
  ~RemoveUnlessKept() {
    if (!keep) std::remove(path.c_str());
  }
};

std::string parent_directory(const std::string& path) {
  const size_t slash = path.find_last_of('/');
  return slash == std::string::npos ? std::string(".") : path.substr(0, slash);
}

}  // namespace

int pool_fragments_main(int argc, char** argv) {
  std::string out, chrom_sizes;
  int threads = 1;
  std::vector<std::pair<std::string, std::string>> given;
  std::set<std::string> names;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= argc) usage_error(arg + " needs a value\n" + usage());
      return argv[++i];
    };
    if (arg == "--out") out = value();
    else if (arg == "--chrom-sizes") chrom_sizes = value();
    else if (arg == "--threads") threads = std::max(1, std::stoi(value()));
    else if (arg == "--help" || arg == "-h") {
      std::cout << usage();
      return 0;
    } else if (arg.rfind("--", 0) == 0) {
      usage_error("unknown argument " + arg + "\n" + usage());
    } else {
      const size_t equals = arg.find('=');
      if (equals == std::string::npos || equals == 0 || equals + 1 == arg.size())
        usage_error("expected CAPTURE=FRAGMENTS, got " + arg + "\n" + usage());
      const std::string capture = arg.substr(0, equals);
      if (!names.insert(capture).second) usage_error("capture " + capture + " given twice");
      given.emplace_back(capture, arg.substr(equals + 1));
    }
  }
  if (out.empty() || chrom_sizes.empty() || given.empty()) usage_error(usage());

  std::unordered_map<std::string, uint32_t> ranks;
  {
    std::ifstream in(chrom_sizes);
    if (!in) usage_error("cannot read " + chrom_sizes);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      const std::string name = line.substr(0, line.find('\t'));
      if (!ranks.emplace(name, static_cast<uint32_t>(ranks.size())).second)
        usage_error(chrom_sizes + ": chromosome " + name + " is listed twice");
    }
  }
  if (ranks.empty()) usage_error(chrom_sizes + ": no chromosomes");

  make_dirs(parent_directory(out));
  const std::string temporary = out + ".tmp";
  RemoveUnlessKept partial{temporary};
  std::unique_ptr<hts_tpool, PoolDeleter> pool(threads > 1 ? hts_tpool_init(threads) : nullptr);
  if (threads > 1 && !pool) usage_error("cannot start " + std::to_string(threads) + " threads");

  uint64_t written = 0;
  std::vector<std::unique_ptr<Input>> inputs;
  for (const auto& entry : given) inputs.emplace_back(new Input(entry.first, entry.second, pool.get()));
  {
    std::unique_ptr<BGZF, BgzfCloser> output(bgzf_open(temporary.c_str(), "w1"));
    if (!output) usage_error("cannot create " + temporary);
    if (pool && bgzf_thread_pool(output.get(), pool.get(), 0) != 0) usage_error("cannot write " + temporary + " on the thread pool");
    using Key = std::tuple<uint32_t, uint64_t, size_t>;
    std::priority_queue<Key, std::vector<Key>, std::greater<Key>> queue;
    for (size_t i = 0; i < inputs.size(); ++i)
      if (inputs[i]->next(ranks)) queue.emplace(inputs[i]->chrom(), inputs[i]->start(), i);
    std::string buffer;
    const size_t flush_at = 1u << 20;
    buffer.reserve(flush_at + (1u << 12));
    auto flush = [&]() {
      if (!buffer.empty() && bgzf_write(output.get(), buffer.data(), buffer.size()) != static_cast<ssize_t>(buffer.size()))
        usage_error("write failed: " + temporary);
      buffer.clear();
    };
    while (!queue.empty()) {
      const size_t i = std::get<2>(queue.top());
      queue.pop();
      Input& input = *inputs[i];
      input.append_to(&buffer);
      ++written;
      if (buffer.size() >= flush_at) flush();
      if (input.next(ranks)) queue.emplace(input.chrom(), input.start(), i);
    }
    flush();
    if (bgzf_close(output.release()) != 0) usage_error("cannot finish " + temporary);
  }

  uint64_t total = 0;
  Json captures = Json::array();
  for (const auto& input : inputs) {
    total += input->lines();
    Json one = Json::object();
    one.set("capture", input->capture());
    one.set("path", input->path());
    one.set("records", input->lines());
    one.set("fragment_count_sum", input->multiplicity());
    captures.push(one);
  }
  inputs.clear();
  pool.reset();
  if (total != written) usage_error("the records written differ from the records read");
  if (std::rename(temporary.c_str(), out.c_str()) != 0) usage_error("cannot rename " + temporary);
  partial.keep = true;
  Json record = Json::object();
  record.set("schema", "multiomics-pool-fragments/1");
  record.set("output", out);
  record.set("output_bytes", file_bytes(out));
  record.set("records", written);
  record.set("order", "chromosome in the order of --chrom-sizes, start, then the order of the captures");
  record.set("captures", captures);
  write_file_atomic(parent_directory(out) + "/pool_fragments_record.json", record.dump());
  std::cout << written << " records of " << given.size() << " captures in " << out << "\n";
  return 0;
}

}  // namespace mrun
