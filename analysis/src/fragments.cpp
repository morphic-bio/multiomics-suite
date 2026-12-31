#include "msa/fragments.hpp"

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstring>
#include <memory>
#include <mutex>
#include <unordered_map>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "msa/common.hpp"
#include "msa/textio.hpp"

namespace msa {

// ---------------------------------------------------------------------------
BarcodeIndex::BarcodeIndex(const std::vector<std::string>& barcodes) : names_(barcodes) {
  size_t cap = 16;
  while (cap < barcodes.size() * 2 + 1) cap <<= 1;
  mask_ = cap - 1;
  slots_.assign(cap, -1);
  for (size_t i = 0; i < names_.size(); ++i) {
    uint64_t h = hash(names_[i].data(), names_[i].size()) & mask_;
    while (slots_[h] >= 0) {
      if (names_[slots_[h]] == names_[i]) fail("duplicate barcode in cell list: " + names_[i]);
      h = (h + 1) & mask_;
    }
    slots_[h] = static_cast<int32_t>(i);
    (ends_with(names_[i], "-1") ? any_with_suffix_ : any_without_suffix_) = true;
  }
}

uint64_t BarcodeIndex::hash(const char* s, size_t n) {
  uint64_t h = 1469598103934665603ULL;
  for (size_t i = 0; i < n; ++i) {
    h ^= static_cast<unsigned char>(s[i]);
    h *= 1099511628211ULL;
  }
  return h ^ (h >> 29);
}

int32_t BarcodeIndex::find(const char* s, size_t n) const {
  uint64_t h = hash(s, n) & mask_;
  for (;;) {
    const int32_t id = slots_[h];
    if (id < 0) return -1;
    const std::string& name = names_[id];
    if (name.size() == n && std::memcmp(name.data(), s, n) == 0) return id;
    h = (h + 1) & mask_;
  }
}

int32_t BarcodeIndex::find_either(const char* s, size_t n) const {
  const int32_t id = find(s, n);
  if (id >= 0) return id;
  const bool suffix = n > 2 && s[n - 2] == '-' && s[n - 1] == '1';
  if (suffix) return any_without_suffix_ ? find(s, n - 2) : -1;
  return any_with_suffix_ ? find(std::string(s, n) + "-1") : -1;
}

// ---------------------------------------------------------------------------
uint64_t FragmentStore::size() const {
  uint64_t n = 0;
  for (const auto& v : by_chrom) n += v.size();
  return n;
}

double FragmentStore::memory_mib() const {
  double b = 0;
  for (const auto& v : by_chrom) b += v.capacity() * sizeof(StoredFragment);
  return b / (1024.0 * 1024.0);
}

Value FragmentStore::summary() const {
  Value v = Value::dict();
  v["input_format"] = input_format;
  v["records_total"] = records_total;
  v["records_in_cells"] = records_in_cells;
  v["records_unknown_chromosome"] = records_unknown_chrom;
  v["records_longer_than_65535bp"] = records_too_long;
  v["unknown_chromosomes"] = unknown_chroms;
  v["store_mib"] = memory_mib();
  v["seconds"] = seconds;
  return v;
}

namespace {

// Resolves fragment-side barcodes to cell indices, through the optional translation table.
struct CellResolver {
  std::unique_ptr<BarcodeIndex> index;
  std::vector<int32_t> cell_of;  // position in index -> cell

  CellResolver(const std::vector<std::string>& cells, const FragmentInputOptions& opt) {
    if (opt.translate.empty()) {
      index.reset(new BarcodeIndex(cells));
      cell_of.resize(cells.size());
      for (size_t i = 0; i < cells.size(); ++i) cell_of[i] = static_cast<int32_t>(i);
      return;
    }
    BarcodeIndex cell_index(cells);
    std::vector<std::string> keys;
    for (const auto& p : read_pairs(opt.translate)) {
      const std::string& from = opt.translate_from_first ? p.first : p.second;
      const std::string& to = opt.translate_from_first ? p.second : p.first;
      const int32_t c = cell_index.find_either(to.data(), to.size());
      if (c < 0) continue;
      keys.push_back(from);
      cell_of.push_back(c);
    }
    index.reset(new BarcodeIndex(keys));
  }

  int32_t find(const char* s, size_t n) const {
    const int32_t k = index->find_either(s, n);
    return k < 0 ? -1 : cell_of[k];
  }
};

inline bool parse_i64(const char*& p, const char* end, int64_t& out) {
  int64_t v = 0;
  const char* s = p;
  while (p < end && *p >= '0' && *p <= '9') v = v * 10 + (*p++ - '0');
  out = v;
  return p > s;
}

struct ParseCounters {
  uint64_t total = 0, kept = 0, too_long = 0;
};

// Parses one fragment line. Returns false for comments/empty lines. chrom is returned as a
// pointer/length into the line.
inline bool parse_line(const char* line, size_t len, const char*& chrom, size_t& chrom_len, int64_t& start,
                       int64_t& end, const char*& bc, size_t& bc_len, int64_t& count) {
  if (len == 0 || line[0] == '#') return false;
  const char* e = line + len;
  const char* t1 = static_cast<const char*>(std::memchr(line, '\t', len));
  if (!t1) return false;
  chrom = line;
  chrom_len = t1 - line;
  const char* p = t1 + 1;
  if (!parse_i64(p, e, start) || p >= e || *p != '\t') return false;
  ++p;
  if (!parse_i64(p, e, end)) return false;
  if (p >= e || *p != '\t') {
    bc = nullptr;
    bc_len = 0;
    count = 1;
    return true;
  }
  ++p;
  const char* t4 = static_cast<const char*>(std::memchr(p, '\t', e - p));
  bc = p;
  bc_len = (t4 ? t4 : e) - p;
  count = 1;
  if (t4) {
    const char* q = t4 + 1;
    int64_t c = 1;
    if (parse_i64(q, e, c)) count = c;
  }
  return true;
}

void push_fragment(std::vector<StoredFragment>& out, int64_t start, int64_t end, int32_t cell, int64_t count,
                   ParseCounters& pc) {
  const int64_t len = end - start;
  if (len <= 0 || len > 65535) {
    ++pc.too_long;
    return;
  }
  StoredFragment f;
  f.start = static_cast<int32_t>(start);
  f.cell = static_cast<uint32_t>(cell);
  f.length = static_cast<uint16_t>(len);
  f.count = static_cast<uint16_t>(std::min<int64_t>(std::max<int64_t>(count, 1), 65535));
  out.push_back(f);
  ++pc.kept;
}

void sort_chrom(std::vector<StoredFragment>& v) {
  auto less = [](const StoredFragment& a, const StoredFragment& b) {
    if (a.start != b.start) return a.start < b.start;
    if (a.length != b.length) return a.length < b.length;
    return a.cell < b.cell;
  };
  if (!std::is_sorted(v.begin(), v.end(), less)) std::sort(v.begin(), v.end(), less);
}

// ---------------------------------------------------------------------------
void load_tsv_tabix(const FragmentInputOptions& opt, const CellResolver& resolver, FragmentStore& store) {
  tbx_t* idx0 = tbx_index_load(opt.path.c_str());
  if (!idx0) fail("cannot load tabix index for " + opt.path);
  int nseq = 0;
  const char** seqs = tbx_seqnames(idx0, &nseq);
  std::vector<std::string> names(seqs, seqs + nseq);
  free(seqs);
  tbx_destroy(idx0);

  std::vector<int> chrom_of(nseq, -1);
  for (int i = 0; i < nseq; ++i) {
    chrom_of[i] = store.chroms.find(names[i]);
    if (chrom_of[i] < 0) store.unknown_chroms.push_back(names[i]);
  }
  // Largest chromosomes first for load balance.
  std::vector<int> order(nseq);
  for (int i = 0; i < nseq; ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    const int64_t la = chrom_of[a] >= 0 ? store.chroms.lengths[chrom_of[a]] : 0;
    const int64_t lb = chrom_of[b] >= 0 ? store.chroms.lengths[chrom_of[b]] : 0;
    return la > lb;
  });
  std::atomic<uint64_t> total{0}, kept{0}, unknown{0}, too_long{0};
  std::atomic<int> next{0};
  std::mutex err_mutex;
  std::string err;
#pragma omp parallel num_threads(std::max(1, opt.threads))
  {
    htsFile* fp = hts_open(opt.path.c_str(), "r");
    tbx_t* tbx = fp ? tbx_index_load(opt.path.c_str()) : nullptr;
    kstring_t ks = {0, 0, nullptr};
    for (;;) {
      const int k = next++;
      if (k >= nseq || !fp || !tbx) break;
      const int s = order[k];
      ParseCounters pc;
      hts_itr_t* itr = tbx_itr_querys(tbx, names[s].c_str());
      if (!itr) continue;
      std::vector<StoredFragment> local;
      const int chrom = chrom_of[s];
      while (tbx_itr_next(fp, tbx, itr, &ks) >= 0) {
        const char *cp, *bc;
        size_t cl, bl;
        int64_t st, en, cnt;
        if (!parse_line(ks.s, ks.l, cp, cl, st, en, bc, bl, cnt)) continue;
        ++pc.total;
        if (chrom < 0) continue;
        const int32_t cell = bc ? resolver.find(bc, bl) : -1;
        if (cell < 0) continue;
        push_fragment(local, st, en, cell, cnt, pc);
      }
      hts_itr_destroy(itr);
      total += pc.total;
      kept += pc.kept;
      too_long += pc.too_long;
      if (chrom < 0) {
        unknown += pc.total;
      } else {
        sort_chrom(local);
        local.shrink_to_fit();
        store.by_chrom[chrom] = std::move(local);
      }
    }
    free(ks.s);
    if (tbx) tbx_destroy(tbx);
    if (fp) hts_close(fp);
    if (!fp || !tbx) {
      std::lock_guard<std::mutex> lock(err_mutex);
      err = "cannot open " + opt.path + " with its tabix index";
    }
  }
  if (!err.empty()) fail(err);
  store.records_total = total;
  store.records_in_cells = kept;
  store.records_unknown_chrom = unknown;
  store.records_too_long = too_long;
  store.input_format = "tsv-tabix";
}

void load_tsv_stream(const FragmentInputOptions& opt, const CellResolver& resolver, FragmentStore& store) {
  BGZF* fp = bgzf_open(opt.path.c_str(), "r");
  if (!fp) fail("cannot open " + opt.path);
  if (opt.threads > 1) bgzf_mt(fp, opt.threads, 256);
  kstring_t ks = {0, 0, nullptr};
  ParseCounters pc;
  uint64_t unknown = 0;
  std::string last_name;
  int last_chrom = -1;
  std::unordered_map<std::string, int> unknown_seen;
  while (bgzf_getline(fp, '\n', &ks) >= 0) {
    const char *cp, *bc;
    size_t cl, bl;
    int64_t st, en, cnt;
    if (!parse_line(ks.s, ks.l, cp, cl, st, en, bc, bl, cnt)) continue;
    ++pc.total;
    if (last_name.size() != cl || std::memcmp(last_name.data(), cp, cl) != 0) {
      last_name.assign(cp, cl);
      last_chrom = store.chroms.find(last_name);
      if (last_chrom < 0 && !unknown_seen.count(last_name)) {
        unknown_seen[last_name] = 1;
        store.unknown_chroms.push_back(last_name);
      }
    }
    if (last_chrom < 0) {
      ++unknown;
      continue;
    }
    const int32_t cell = bc ? resolver.find(bc, bl) : -1;
    if (cell < 0) continue;
    push_fragment(store.by_chrom[last_chrom], st, en, cell, cnt, pc);
  }
  free(ks.s);
  bgzf_close(fp);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, opt.threads))
  for (size_t c = 0; c < store.by_chrom.size(); ++c) sort_chrom(store.by_chrom[c]);
  store.records_total = pc.total;
  store.records_in_cells = pc.kept;
  store.records_unknown_chrom = unknown;
  store.records_too_long = pc.too_long;
  store.input_format = "tsv-stream";
}

// ---------------------------------------------------------------------------
// Binary sidecar written by STAR Suite's libchromap contract (magic "AEV1").
struct SidecarHeader {
  char magic[4];
  uint32_t format_version;
  uint32_t record_size;
  uint32_t barcode_length;
  uint32_t num_chroms;
  uint32_t flags;
  uint64_t num_records;
};
struct SidecarRecord {
  int32_t chrom_id;
  int32_t start;
  int32_t end;
  uint32_t count;
  uint64_t barcode_key;
};
static_assert(sizeof(SidecarHeader) == 32, "sidecar header");
static_assert(sizeof(SidecarRecord) == 24, "sidecar record");

bool is_sidecar(const std::string& path) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) return false;
  char m[4] = {0, 0, 0, 0};
  const size_t got = std::fread(m, 1, 4, f);
  std::fclose(f);
  return got == 4 && m[0] == 'A' && m[1] == 'E' && m[2] == 'V' && m[3] == '1';
}

std::string decode_key(uint64_t key, uint32_t length) {
  static const char bases[4] = {'A', 'C', 'G', 'T'};
  std::string out(length, 'N');
  for (uint32_t i = 0; i < length; ++i) out[i] = bases[(key >> ((length - 1 - i) * 2)) & 3u];
  return out;
}

void load_sidecar(const FragmentInputOptions& opt, const CellResolver& resolver, FragmentStore& store) {
  FILE* f = std::fopen(opt.path.c_str(), "rb");
  if (!f) fail("cannot open " + opt.path);
  SidecarHeader h;
  if (std::fread(&h, sizeof(h), 1, f) != 1) fail("short sidecar header: " + opt.path);
  std::fclose(f);
  if (h.format_version != 1 || h.record_size != sizeof(SidecarRecord) || h.barcode_length == 0 ||
      h.barcode_length > 32)
    fail("unsupported sidecar header: " + opt.path);
  const uint64_t by_size = (file_size(opt.path) - sizeof(SidecarHeader)) / sizeof(SidecarRecord);
  const uint64_t n = h.num_records ? h.num_records : by_size;
  if (n != by_size) fail("sidecar record count does not match its size: " + opt.path);

  // Sidecar chromosome ids -> store chromosome ids.
  std::vector<int> chrom_map(h.num_chroms, -1);
  {
    LineReader r(opt.path + ".chroms.tsv");
    std::string line;
    while (r.next(line)) {
      auto fld = split(line, '\t');
      if (fld.size() < 2) continue;
      const long id = std::strtol(fld[0].c_str(), nullptr, 10);
      if (id < 0 || static_cast<uint32_t>(id) >= h.num_chroms) continue;
      chrom_map[id] = store.chroms.find(fld[1]);
      if (chrom_map[id] < 0) store.unknown_chroms.push_back(fld[1]);
    }
  }
  // Decode each distinct barcode key once.
  std::mutex cache_mutex;
  std::unordered_map<uint64_t, int32_t> cache;
  auto resolve = [&](uint64_t key) {
    {
      std::lock_guard<std::mutex> lock(cache_mutex);
      auto it = cache.find(key);
      if (it != cache.end()) return it->second;
    }
    const std::string bc = decode_key(key, h.barcode_length);
    const int32_t cell = resolver.find(bc.data(), bc.size());
    std::lock_guard<std::mutex> lock(cache_mutex);
    cache[key] = cell;
    return cell;
  };
  const int T = std::max(1, opt.threads);
  std::vector<std::vector<std::vector<StoredFragment>>> parts(T, std::vector<std::vector<StoredFragment>>(store.chroms.size()));
  std::atomic<uint64_t> kept{0}, unknown{0}, too_long{0};
#pragma omp parallel num_threads(T)
  {
#ifdef _OPENMP
    const int t = omp_get_thread_num();
#else
    const int t = 0;
#endif
    const uint64_t lo = n * t / T, hi = n * (t + 1) / T;
    FILE* fp = std::fopen(opt.path.c_str(), "rb");
    std::vector<SidecarRecord> buf(1 << 16);
    std::unordered_map<uint64_t, int32_t> local_cache;
    ParseCounters pc;
    uint64_t unk = 0;
    if (fp && fseeko(fp, static_cast<off_t>(sizeof(SidecarHeader) + lo * sizeof(SidecarRecord)), SEEK_SET) == 0) {
      uint64_t pos = lo;
      while (pos < hi) {
        const size_t want = static_cast<size_t>(std::min<uint64_t>(buf.size(), hi - pos));
        const size_t got = std::fread(buf.data(), sizeof(SidecarRecord), want, fp);
        if (got == 0) break;
        for (size_t i = 0; i < got; ++i) {
          const SidecarRecord& r = buf[i];
          ++pc.total;
          const int c = (r.chrom_id >= 0 && static_cast<uint32_t>(r.chrom_id) < h.num_chroms) ? chrom_map[r.chrom_id] : -1;
          if (c < 0) {
            ++unk;
            continue;
          }
          int32_t cell;
          auto it = local_cache.find(r.barcode_key);
          if (it != local_cache.end()) {
            cell = it->second;
          } else {
            cell = resolve(r.barcode_key);
            local_cache[r.barcode_key] = cell;
          }
          if (cell < 0) continue;
          push_fragment(parts[t][c], r.start, r.end, cell, r.count, pc);
        }
        pos += got;
      }
    }
    if (fp) std::fclose(fp);
    kept += pc.kept;
    too_long += pc.too_long;
    unknown += unk;
  }
#pragma omp parallel for schedule(dynamic, 1) num_threads(T)
  for (size_t c = 0; c < store.chroms.size(); ++c) {
    size_t total = 0;
    for (int t = 0; t < T; ++t) total += parts[t][c].size();
    auto& out = store.by_chrom[c];
    out.reserve(total);
    for (int t = 0; t < T; ++t) {
      out.insert(out.end(), parts[t][c].begin(), parts[t][c].end());
      std::vector<StoredFragment>().swap(parts[t][c]);
    }
    sort_chrom(out);
  }
  store.records_total = n;
  store.records_in_cells = kept;
  store.records_unknown_chrom = unknown;
  store.records_too_long = too_long;
  store.input_format = "sidecar";
}

}  // namespace

void append_fragment_store(FragmentStore& dst, FragmentStore& src, uint32_t cell_offset) {
  if (dst.by_chrom.empty()) {
    dst.chroms = src.chroms;
    dst.by_chrom.resize(src.by_chrom.size());
  }
  if (dst.by_chrom.size() != src.by_chrom.size()) fail("append_fragment_store: chromosome tables differ");
  for (size_t c = 0; c < src.by_chrom.size(); ++c) {
    auto& d = dst.by_chrom[c];
    auto& v = src.by_chrom[c];
    const size_t base = d.size();
    d.insert(d.end(), v.begin(), v.end());
    for (size_t i = base; i < d.size(); ++i) d[i].cell += cell_offset;
    std::vector<StoredFragment>().swap(v);
  }
  dst.n_cells += src.n_cells;
  dst.records_total += src.records_total;
  dst.records_in_cells += src.records_in_cells;
  dst.records_unknown_chrom += src.records_unknown_chrom;
  dst.records_too_long += src.records_too_long;
  for (const auto& u : src.unknown_chroms)
    if (std::find(dst.unknown_chroms.begin(), dst.unknown_chroms.end(), u) == dst.unknown_chroms.end())
      dst.unknown_chroms.push_back(u);
  dst.input_format = dst.input_format.empty() ? src.input_format
                     : (dst.input_format == src.input_format ? dst.input_format : "mixed");
  dst.seconds += src.seconds;
}

void finalize_merged_store(FragmentStore& store, int threads) {
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
  for (size_t c = 0; c < store.by_chrom.size(); ++c) {
    sort_chrom(store.by_chrom[c]);
    store.by_chrom[c].shrink_to_fit();
  }
}

FragmentStore load_fragments(const FragmentInputOptions& opt, const std::vector<std::string>& cells,
                             const ChromSizes& chroms) {
  Timer timer;
  FragmentStore store;
  store.chroms = chroms;
  store.by_chrom.resize(chroms.size());
  store.n_cells = static_cast<int64_t>(cells.size());
  CellResolver resolver(cells, opt);
  if (is_sidecar(opt.path)) {
    load_sidecar(opt, resolver, store);
  } else if (file_exists(opt.path + ".tbi") && opt.threads > 1) {
    load_tsv_tabix(opt, resolver, store);
  } else {
    load_tsv_stream(opt, resolver, store);
  }
  store.seconds = timer.seconds();
  log_info("fragments: " + std::to_string(store.records_in_cells) + " of " + std::to_string(store.records_total) +
           " records in " + std::to_string(cells.size()) + " cells (" + store.input_format + ", " +
           format_double(store.seconds, 3) + " s, " + format_double(store.memory_mib(), 4) + " MiB)");
  if (!cells.empty() && store.records_total > 0 && store.records_in_cells == 0)
    log_warn("no fragment of " + opt.path + " belongs to a cell; compare its barcodes with the cell names" +
             (opt.translate.empty() ? " (--barcode-translate links two sets of names)"
                                    : " (--barcode-translate is for fragments that carry the names in the first column of its table)"));
  return store;
}

bool is_fragment_sidecar(const std::string& path) { return is_sidecar(path); }

namespace {
// The header of a sidecar, checked as load_sidecar checks it, and its number of records.
SidecarHeader read_sidecar_header(const std::string& path, uint64_t* n_records) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) fail("cannot open " + path);
  SidecarHeader h;
  const bool ok = std::fread(&h, sizeof(h), 1, f) == 1;
  std::fclose(f);
  if (!ok) fail("short sidecar header: " + path);
  if (h.format_version != 1 || h.record_size != sizeof(SidecarRecord) || h.barcode_length == 0 || h.barcode_length > 32)
    fail("unsupported sidecar header: " + path);
  const uint64_t by_size = (file_size(path) - sizeof(SidecarHeader)) / sizeof(SidecarRecord);
  *n_records = h.num_records ? h.num_records : by_size;
  if (*n_records != by_size) fail("sidecar record count does not match its size: " + path);
  return h;
}
}  // namespace

FragmentLengthCounts count_fragment_lengths(const FragmentInputOptions& opt, const std::vector<std::string>& cells,
                                            uint64_t max_records) {
  FragmentLengthCounts out;
  out.nucleosome_free.assign(cells.size(), 0);
  out.mononucleosomal.assign(cells.size(), 0);
  out.records.assign(cells.size(), 0);
  CellResolver resolver(cells, opt);
  auto add = [&](int32_t cell, int64_t length) {
    if (cell < 0) return;
    ++out.records_in_cells;
    ++out.records[cell];
    if (length < 147) ++out.nucleosome_free[cell];
    else if (length > 147 && length < 294) ++out.mononucleosomal[cell];
  };
  if (is_sidecar(opt.path)) {
    uint64_t n = 0;
    const SidecarHeader h = read_sidecar_header(opt.path, &n);
    const uint64_t want = max_records > 0 ? std::min(max_records, n) : n;
    FILE* fp = std::fopen(opt.path.c_str(), "rb");
    if (!fp || fseeko(fp, static_cast<off_t>(sizeof(SidecarHeader)), SEEK_SET) != 0) fail("cannot read " + opt.path);
    std::vector<SidecarRecord> buf(1 << 16);
    std::unordered_map<uint64_t, int32_t> cache;
    uint64_t pos = 0;
    while (pos < want) {
      const size_t got = std::fread(buf.data(), sizeof(SidecarRecord), static_cast<size_t>(std::min<uint64_t>(buf.size(), want - pos)), fp);
      if (got == 0) break;
      for (size_t i = 0; i < got; ++i) {
        const SidecarRecord& r = buf[i];
        auto it = cache.find(r.barcode_key);
        int32_t cell;
        if (it != cache.end()) {
          cell = it->second;
        } else {
          const std::string bc = decode_key(r.barcode_key, h.barcode_length);
          cell = resolver.find(bc.data(), bc.size());
          cache[r.barcode_key] = cell;
        }
        add(cell, static_cast<int64_t>(r.end) - static_cast<int64_t>(r.start));
      }
      pos += got;
    }
    std::fclose(fp);
    if (pos != want) fail("short read of " + opt.path);
    out.records_read = pos;
    out.input_ended = want == n;
    out.input_format = "sidecar";
    return out;
  }
  BGZF* fp = bgzf_open(opt.path.c_str(), "r");
  if (!fp) fail("cannot open " + opt.path);
  kstring_t ks = {0, 0, nullptr};
  out.input_ended = true;
  while (bgzf_getline(fp, '\n', &ks) >= 0) {
    const char *cp, *bc;
    size_t cl, bl;
    int64_t st, en, cnt;
    if (!parse_line(ks.s, ks.l, cp, cl, st, en, bc, bl, cnt)) continue;
    if (max_records > 0 && out.records_read == max_records) {
      out.input_ended = false;  // a further record exists
      break;
    }
    ++out.records_read;
    add(bc ? resolver.find(bc, bl) : -1, en - st);
  }
  free(ks.s);
  bgzf_close(fp);
  out.input_format = "tsv-stream";
  return out;
}

uint64_t sidecar_to_bed(const std::string& sidecar, const std::string& bed) {
  uint64_t n = 0;
  const SidecarHeader h = read_sidecar_header(sidecar, &n);
  std::vector<std::string> names(h.num_chroms);
  {
    LineReader r(sidecar + ".chroms.tsv");
    std::string line;
    while (r.next(line)) {
      auto fld = split(line, '\t');
      if (fld.size() < 2) continue;
      const long id = std::strtol(fld[0].c_str(), nullptr, 10);
      if (id >= 0 && static_cast<uint32_t>(id) < h.num_chroms) names[id] = fld[1];
    }
  }
  FILE* in = std::fopen(sidecar.c_str(), "rb");
  if (!in || fseeko(in, static_cast<off_t>(sizeof(SidecarHeader)), SEEK_SET) != 0) fail("cannot read " + sidecar);
  FILE* out = std::fopen(bed.c_str(), "w");
  if (!out) fail("cannot write " + bed);
  std::vector<char> buffer(1 << 20);
  std::setvbuf(out, buffer.data(), _IOFBF, buffer.size());
  std::vector<SidecarRecord> buf(1 << 16);
  uint64_t pos = 0;
  bool ok = true;
  while (pos < n && ok) {
    const size_t got = std::fread(buf.data(), sizeof(SidecarRecord), static_cast<size_t>(std::min<uint64_t>(buf.size(), n - pos)), in);
    if (got == 0) break;
    for (size_t i = 0; i < got && ok; ++i) {
      const SidecarRecord& r = buf[i];
      if (r.chrom_id < 0 || static_cast<uint32_t>(r.chrom_id) >= h.num_chroms || names[r.chrom_id].empty())
        fail("sidecar record with a chromosome that " + sidecar + ".chroms.tsv does not name");
      ok = std::fprintf(out, "%s\t%d\t%d\n", names[r.chrom_id].c_str(), r.start, r.end) >= 0;
    }
    pos += got;
  }
  std::fclose(in);
  if (std::fclose(out) != 0) ok = false;
  if (!ok || pos != n) fail("error writing " + bed);
  return n;
}

}  // namespace msa
