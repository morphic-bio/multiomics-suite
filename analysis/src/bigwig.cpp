#include "msa/bigwig.hpp"

#include <zlib.h>

#include <algorithm>
#include <cstring>
#include <numeric>
#include <set>

#include "msa/common.hpp"

namespace msa {

namespace {

const uint32_t kMagic = 0x888FFC26u;       // bigWig
const uint32_t kChromMagic = 0x78CA8C91u;  // chromosome B+ tree
const uint32_t kIndexMagic = 0x2468ACE0u;  // R-tree index
const uint32_t kItemsPerBlock = 1024;      // items of a data section, records of a zoom block
const uint32_t kNodeSize = 256;            // children of a tree node
const size_t kMaxZooms = 10;
const uint64_t kHeaderBytes = 64, kZoomHeaderBytes = 24, kSummaryBytes = 40;
const uint32_t kSectionHeaderBytes = 24, kItemBytes = 12, kZoomRecordBytes = 32;
const uint32_t kLeafEntryBytes = 32, kInnerEntryBytes = 24, kIndexHeaderBytes = 48;

template <typename T>
void put(std::string& s, T v) {
  s.append(reinterpret_cast<const char*>(&v), sizeof(T));
}
template <typename T>
T get(const char* p) {
  T v;
  std::memcpy(&v, p, sizeof(T));
  return v;
}

void write_all(std::FILE* f, const std::string& s) {
  if (!s.empty() && std::fwrite(s.data(), 1, s.size(), f) != s.size()) fail("bigWig: writing failed");
}
uint64_t tell(std::FILE* f) {
  const off_t p = ftello(f);
  if (p < 0) fail("bigWig: cannot tell the file position");
  return static_cast<uint64_t>(p);
}
void seek(std::FILE* f, uint64_t pos) {
  if (fseeko(f, static_cast<off_t>(pos), SEEK_SET) != 0) fail("bigWig: cannot seek");
}
std::string read_at(std::FILE* f, uint64_t pos, size_t n, const std::string& path) {
  std::string s(n, '\0');
  seek(f, pos);
  if (n && std::fread(&s[0], 1, n, f) != n) fail("bigWig: truncated file: " + path);
  return s;
}

std::string deflate_block(const std::string& raw) {
  uLongf n = compressBound(static_cast<uLong>(raw.size()));
  std::string out(n, '\0');
  if (compress2(reinterpret_cast<Bytef*>(&out[0]), &n, reinterpret_cast<const Bytef*>(raw.data()),
                static_cast<uLong>(raw.size()), 6) != Z_OK)
    fail("bigWig: compression failed");
  out.resize(n);
  return out;
}

// Nodes per level of a tree over `n` items with `fan` children per node: level 0 holds the items.
std::vector<uint64_t> level_counts(uint64_t n, uint64_t fan) {
  std::vector<uint64_t> counts;
  uint64_t c = (n + fan - 1) / fan;
  if (c == 0) c = 1;
  counts.push_back(c);
  while (c > 1) {
    c = (c + fan - 1) / fan;
    counts.push_back(c);
  }
  return counts;
}

// The chromosome B+ tree: keys are names in byte order, values the id and the length. Nodes have a
// fixed size, the root comes first and the leaves last.
std::string chrom_tree(const std::vector<std::pair<std::string, uint32_t>>& chroms, uint64_t tree_offset) {
  const uint64_t n = chroms.size();
  uint32_t key_size = 1;
  for (const auto& c : chroms) key_size = std::max<uint32_t>(key_size, static_cast<uint32_t>(c.first.size()));
  const uint32_t fan = static_cast<uint32_t>(std::max<uint64_t>(1, std::min<uint64_t>(n, kNodeSize)));
  std::vector<uint32_t> order(n);
  std::iota(order.begin(), order.end(), 0u);
  std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return chroms[a].first < chroms[b].first; });
  const auto key = [&](uint64_t item) {
    std::string k = chroms[order[item]].first;
    k.resize(key_size, '\0');
    return k;
  };
  const std::vector<uint64_t> counts = level_counts(n, fan);
  const uint64_t node_bytes = 4 + static_cast<uint64_t>(fan) * (key_size + 8);
  std::vector<uint64_t> level_offset(counts.size());  // level 0 = leaves, written last
  uint64_t at = tree_offset + 32;
  for (size_t k = counts.size(); k-- > 0;) {
    level_offset[k] = at;
    at += counts[k] * node_bytes;
  }
  std::string out;
  put<uint32_t>(out, kChromMagic);
  put<uint32_t>(out, fan);
  put<uint32_t>(out, key_size);
  put<uint32_t>(out, 8);
  put<uint64_t>(out, n);
  put<uint64_t>(out, 0);
  for (size_t k = counts.size(); k-- > 0;) {
    uint64_t span = 1;  // items under one child of a node of this level
    for (size_t j = 0; j < k; ++j) span *= fan;
    for (uint64_t node = 0; node < counts[k]; ++node) {
      std::string buf;
      const uint64_t below = k == 0 ? n : counts[k - 1];
      const uint64_t first = node * fan, last = std::min<uint64_t>(first + fan, below);
      put<uint8_t>(buf, k == 0 ? 1 : 0);
      put<uint8_t>(buf, 0);
      put<uint16_t>(buf, static_cast<uint16_t>(last - first));
      for (uint64_t child = first; child < last; ++child) {
        if (k == 0) {
          buf += key(child);
          put<uint32_t>(buf, order[child]);
          put<uint32_t>(buf, chroms[order[child]].second);
        } else {
          buf += key(child * span);
          put<uint64_t>(buf, level_offset[k - 1] + child * node_bytes);
        }
      }
      buf.resize(node_bytes, '\0');
      out += buf;
    }
  }
  return out;
}

bool before(uint32_t c1, uint32_t b1, uint32_t c2, uint32_t b2) { return c1 < c2 || (c1 == c2 && b1 < b2); }

}  // namespace

// ---------------------------------------------------------------- writer

BigWigWriter::BigWigWriter(const std::string& path, const std::vector<std::pair<std::string, uint32_t>>& chroms,
                           uint32_t resolution)
    : path_(path), chroms_(chroms) {
  if (chroms_.empty()) fail("bigWig: no chromosomes for " + path);
  if (resolution == 0) fail("bigWig: resolution must be positive");
  std::set<std::string> seen;
  uint32_t longest = 0;
  for (const auto& c : chroms_) {
    if (c.first.empty() || c.second == 0 || !seen.insert(c.first).second)
      fail("bigWig: chromosome names must be unique and not empty, lengths positive: " + c.first);
    longest = std::max(longest, c.second);
  }
  uint64_t reduction = 64ull * resolution;
  while (zooms_.size() < kMaxZooms && (zooms_.empty() || reduction <= longest) && reduction <= 0x7fffffffull) {
    Zoom z;
    z.reduction = static_cast<uint32_t>(reduction);
    zooms_.push_back(std::move(z));
    reduction *= 4;
  }
  std::sort(chroms_.begin(), chroms_.end());  // ids in the byte order of the names
  f_ = std::fopen(path.c_str(), "wb");
  if (!f_) fail("bigWig: cannot create " + path);
  write_all(f_, std::string(kHeaderBytes + kMaxZooms * kZoomHeaderBytes, '\0'));
  summary_offset_ = tell(f_);
  write_all(f_, std::string(kSummaryBytes, '\0'));
  chrom_tree_offset_ = tell(f_);
  write_all(f_, chrom_tree(chroms_, chrom_tree_offset_));
  data_offset_ = tell(f_);
  write_all(f_, std::string(8, '\0'));  // the number of sections, set by close()
}

BigWigWriter::~BigWigWriter() {
  if (f_) std::fclose(f_);
}

void BigWigWriter::write_section(uint32_t chrom_id, const BigWigInterval* items, size_t n) {
  std::string raw;
  raw.reserve(kSectionHeaderBytes + n * kItemBytes);
  put<uint32_t>(raw, chrom_id);
  put<uint32_t>(raw, items[0].start);
  put<uint32_t>(raw, items[n - 1].end);
  put<uint32_t>(raw, 0);  // step and span: not used by bedGraph sections
  put<uint32_t>(raw, 0);
  put<uint8_t>(raw, 1);   // bedGraph items
  put<uint8_t>(raw, 0);
  put<uint16_t>(raw, static_cast<uint16_t>(n));
  for (size_t i = 0; i < n; ++i) {
    put<uint32_t>(raw, items[i].start);
    put<uint32_t>(raw, items[i].end);
    put<float>(raw, items[i].value);
  }
  max_uncompressed_ = std::max<uint32_t>(max_uncompressed_, static_cast<uint32_t>(raw.size()));
  const std::string packed = deflate_block(raw);
  leaves_.push_back({chrom_id, items[0].start, items[n - 1].end, tell(f_), packed.size()});
  write_all(f_, packed);
}

void BigWigWriter::zoom_flush_block(Zoom& z) {
  if (z.pending.empty()) return;
  std::string raw;
  raw.reserve(z.pending.size() * kZoomRecordBytes);
  for (const auto& r : z.pending) {
    put<uint32_t>(raw, r.chrom_id);
    put<uint32_t>(raw, r.start);
    put<uint32_t>(raw, r.end);
    put<uint32_t>(raw, r.valid_count);
    put<float>(raw, r.min);
    put<float>(raw, r.max);
    put<float>(raw, r.sum);
    put<float>(raw, r.sum_squares);
  }
  max_uncompressed_ = std::max<uint32_t>(max_uncompressed_, static_cast<uint32_t>(raw.size()));
  const std::string packed = deflate_block(raw);
  z.leaves.push_back({z.pending.front().chrom_id, z.pending.front().start, z.pending.back().end, z.blocks.size(),
                      packed.size()});
  z.blocks += packed;
  z.pending.clear();
}

void BigWigWriter::zoom_flush_record(Zoom& z) {
  if (!z.open) return;
  z.current.sum = static_cast<float>(z.sum);
  z.current.sum_squares = static_cast<float>(z.sum_squares);
  z.pending.push_back(z.current);
  ++z.records;
  z.open = false;
  if (z.pending.size() == kItemsPerBlock) zoom_flush_block(z);
}

// A zoom record summarizes the signal of one window of `reduction` bases on a fixed grid; it
// starts at the first base with signal in the window and ends after the last one.
void BigWigWriter::zoom_add(Zoom& z, uint32_t chrom_id, const BigWigInterval& it) {
  uint64_t s = it.start;
  while (s < it.end) {
    const uint64_t window = s / z.reduction;
    const uint64_t e = std::min<uint64_t>((window + 1) * z.reduction, it.end);
    if (z.open && (z.current.chrom_id != chrom_id || z.current.start / z.reduction != window)) zoom_flush_record(z);
    if (!z.open) {
      z.current = {chrom_id, static_cast<uint32_t>(s), static_cast<uint32_t>(e), 0, it.value, it.value, 0, 0};
      z.sum = z.sum_squares = 0;
      z.open = true;
    }
    const double len = static_cast<double>(e - s);
    z.current.end = static_cast<uint32_t>(e);
    z.current.valid_count += static_cast<uint32_t>(e - s);
    z.current.min = std::min(z.current.min, it.value);
    z.current.max = std::max(z.current.max, it.value);
    z.sum += len * it.value;
    z.sum_squares += len * it.value * it.value;
    s = e;
  }
}

void BigWigWriter::add_chromosome(const std::string& chrom, const std::vector<BigWigInterval>& intervals) {
  if (closed_) fail("bigWig: " + path_ + " is closed");
  const auto found = std::lower_bound(chroms_.begin(), chroms_.end(), chrom,
                                      [](const std::pair<std::string, uint32_t>& c, const std::string& name) { return c.first < name; });
  if (found == chroms_.end() || found->first != chrom) fail("bigWig: " + path_ + " has no chromosome " + chrom);
  const uint32_t chrom_id = static_cast<uint32_t>(found - chroms_.begin());
  if (static_cast<int64_t>(chrom_id) <= last_chrom_)
    fail("bigWig: chromosomes must be added once each, in the byte order of their names (" + chrom + ")");
  last_chrom_ = chrom_id;
  if (intervals.empty()) return;
  const uint32_t length = chroms_[chrom_id].second;
  uint32_t previous_end = 0;
  for (const auto& it : intervals) {
    if (it.start >= it.end || it.end > length || it.start < previous_end)
      fail("bigWig: intervals must be sorted, not overlapping, not empty and inside " + chroms_[chrom_id].first);
    if (!(it.value == it.value)) fail("bigWig: a value is not a number on " + chroms_[chrom_id].first);
    previous_end = it.end;
    const double len = static_cast<double>(it.end - it.start);
    if (!any_) {
      summary_.min = summary_.max = it.value;
      any_ = true;
    }
    summary_.bases_covered += it.end - it.start;
    summary_.min = std::min<double>(summary_.min, it.value);
    summary_.max = std::max<double>(summary_.max, it.value);
    summary_.sum += len * it.value;
    summary_.sum_squares += len * it.value * it.value;
    for (auto& z : zooms_) zoom_add(z, chrom_id, it);
  }
  for (size_t i = 0; i < intervals.size(); i += kItemsPerBlock)
    write_section(chrom_id, intervals.data() + i, std::min<size_t>(kItemsPerBlock, intervals.size() - i));
  for (auto& z : zooms_) {  // a zoom block holds one chromosome
    zoom_flush_record(z);
    zoom_flush_block(z);
  }
}

// The R-tree over blocks sorted by chromosome and start: fixed-size nodes, root first, leaves last.
// The header states how many items the blocks hold and how many go in one block.
uint64_t BigWigWriter::write_rtree(const std::vector<Leaf>& leaves, uint64_t end_of_data, uint64_t items,
                                   uint32_t items_per_block) {
  const uint64_t index_offset = tell(f_), n = leaves.size();
  const std::vector<uint64_t> counts = level_counts(n, kNodeSize);
  const uint64_t leaf_bytes = 4 + static_cast<uint64_t>(kNodeSize) * kLeafEntryBytes,
                 inner_bytes = 4 + static_cast<uint64_t>(kNodeSize) * kInnerEntryBytes;
  std::vector<uint64_t> level_offset(counts.size());
  uint64_t at = index_offset + kIndexHeaderBytes;
  for (size_t k = counts.size(); k-- > 0;) {
    level_offset[k] = at;
    at += counts[k] * (k == 0 ? leaf_bytes : inner_bytes);
  }
  std::string out;
  put<uint32_t>(out, kIndexMagic);
  put<uint32_t>(out, kNodeSize);
  put<uint64_t>(out, items);
  put<uint32_t>(out, n ? leaves.front().chrom_id : 0);
  put<uint32_t>(out, n ? leaves.front().start : 0);
  put<uint32_t>(out, n ? leaves.back().chrom_id : 0);
  put<uint32_t>(out, n ? leaves.back().end : 0);
  put<uint64_t>(out, end_of_data);
  put<uint32_t>(out, items_per_block);
  put<uint32_t>(out, 0);
  for (size_t k = counts.size(); k-- > 0;) {
    uint64_t span = 1;  // blocks under one child of a node of this level
    for (size_t j = 0; j < k; ++j) span *= kNodeSize;
    for (uint64_t node = 0; node < counts[k]; ++node) {
      std::string buf;
      const uint64_t below = k == 0 ? n : counts[k - 1];
      const uint64_t first = node * kNodeSize, last = std::min<uint64_t>(first + kNodeSize, below);
      put<uint8_t>(buf, k == 0 ? 1 : 0);
      put<uint8_t>(buf, 0);
      put<uint16_t>(buf, static_cast<uint16_t>(last > first ? last - first : 0));
      for (uint64_t child = first; child < last; ++child) {
        const Leaf& a = leaves[child * span];
        const Leaf& b = leaves[std::min<uint64_t>((child + 1) * span, n) - 1];
        put<uint32_t>(buf, a.chrom_id);
        put<uint32_t>(buf, a.start);
        put<uint32_t>(buf, b.chrom_id);
        put<uint32_t>(buf, b.end);
        if (k == 0) {
          put<uint64_t>(buf, a.offset);
          put<uint64_t>(buf, a.size);
        } else {
          put<uint64_t>(buf, level_offset[k - 1] + child * (k == 1 ? leaf_bytes : inner_bytes));
        }
      }
      buf.resize(k == 0 ? leaf_bytes : inner_bytes, '\0');
      out += buf;
    }
  }
  write_all(f_, out);
  return index_offset;
}

void BigWigWriter::close() {
  if (closed_) return;
  closed_ = true;
  const uint64_t index_offset = write_rtree(leaves_, tell(f_), leaves_.size(), 1);  // each section is one item
  struct Written {
    uint32_t reduction;
    uint64_t data, index;
  };
  std::vector<Written> written;
  // A zoom level is kept from the first one that takes at most half the space of the data, as the
  // common writer of the format does; finer levels would cost more than they save. The coarsest
  // level with records is always kept.
  const uint64_t data_bytes = index_offset - data_offset_ - 8;
  size_t last = zooms_.size();
  for (size_t i = 0; i < zooms_.size(); ++i)
    if (zooms_[i].records) last = i;
  for (size_t i = 0; i < zooms_.size(); ++i) {
    Zoom& z = zooms_[i];
    if (z.records == 0) continue;
    if (written.empty() && i != last && 2 * z.blocks.size() > data_bytes) continue;
    const uint64_t data = tell(f_);
    std::string count;
    put<uint32_t>(count, static_cast<uint32_t>(z.records));
    write_all(f_, count);
    for (auto& leaf : z.leaves) leaf.offset += data + 4;
    write_all(f_, z.blocks);
    written.push_back({z.reduction, data, write_rtree(z.leaves, tell(f_), z.records, kItemsPerBlock)});
  }
  std::string tail;
  put<uint32_t>(tail, kMagic);
  write_all(f_, tail);

  std::string head;
  put<uint32_t>(head, kMagic);
  put<uint16_t>(head, 4);
  put<uint16_t>(head, static_cast<uint16_t>(written.size()));
  put<uint64_t>(head, chrom_tree_offset_);
  put<uint64_t>(head, data_offset_);
  put<uint64_t>(head, index_offset);
  put<uint16_t>(head, 0);  // no fields beyond the three of a signal item
  put<uint16_t>(head, 0);
  put<uint64_t>(head, 0);  // no field description
  put<uint64_t>(head, summary_offset_);
  put<uint32_t>(head, max_uncompressed_);
  put<uint64_t>(head, 0);
  for (const auto& w : written) {
    put<uint32_t>(head, w.reduction);
    put<uint32_t>(head, 0);
    put<uint64_t>(head, w.data);
    put<uint64_t>(head, w.index);
  }
  seek(f_, 0);
  write_all(f_, head);
  std::string total;
  put<uint64_t>(total, summary_.bases_covered);
  put<double>(total, summary_.min);
  put<double>(total, summary_.max);
  put<double>(total, summary_.sum);
  put<double>(total, summary_.sum_squares);
  seek(f_, summary_offset_);
  write_all(f_, total);
  std::string sections;
  put<uint64_t>(sections, leaves_.size());
  seek(f_, data_offset_);
  write_all(f_, sections);
  if (std::fclose(f_) != 0) {
    f_ = nullptr;
    fail("bigWig: closing failed: " + path_);
  }
  f_ = nullptr;
}

// ---------------------------------------------------------------- reader

BigWigReader::BigWigReader(const std::string& path) : path_(path) {
  f_ = std::fopen(path.c_str(), "rb");
  if (!f_) fail("bigWig: cannot open " + path);
  const std::string h = read_at(f_, 0, kHeaderBytes, path);
  if (get<uint32_t>(h.data()) != kMagic) fail("bigWig: not a little-endian bigWig file: " + path);
  const uint16_t zoom_levels = get<uint16_t>(h.data() + 6);
  const uint64_t chrom_tree_offset = get<uint64_t>(h.data() + 8);
  data_offset_ = get<uint64_t>(h.data() + 16);
  index_offset_ = get<uint64_t>(h.data() + 24);
  const uint64_t summary_offset = get<uint64_t>(h.data() + 44);
  uncompress_buf_ = get<uint32_t>(h.data() + 52);
  const std::string zh = read_at(f_, kHeaderBytes, zoom_levels * kZoomHeaderBytes, path);
  for (uint16_t i = 0; i < zoom_levels; ++i) {
    const char* p = zh.data() + i * kZoomHeaderBytes;
    zooms_.push_back({get<uint32_t>(p), get<uint64_t>(p + 8), get<uint64_t>(p + 16)});
  }
  if (summary_offset) {
    const std::string s = read_at(f_, summary_offset, kSummaryBytes, path);
    summary_.bases_covered = get<uint64_t>(s.data());
    summary_.min = get<double>(s.data() + 8);
    summary_.max = get<double>(s.data() + 16);
    summary_.sum = get<double>(s.data() + 24);
    summary_.sum_squares = get<double>(s.data() + 32);
  }
  const std::string t = read_at(f_, chrom_tree_offset, 32, path);
  if (get<uint32_t>(t.data()) != kChromMagic) fail("bigWig: no chromosome tree in " + path);
  const uint32_t key_size = get<uint32_t>(t.data() + 8), val_size = get<uint32_t>(t.data() + 12);
  if (val_size != 8) fail("bigWig: unexpected chromosome tree in " + path);
  chroms_.assign(get<uint64_t>(t.data() + 16), {"", 0});
  read_chrom_node(chrom_tree_offset + 32, key_size, val_size);
  sections_ = get<uint64_t>(read_at(f_, data_offset_, 8, path).data());
}

BigWigReader::~BigWigReader() {
  if (f_) std::fclose(f_);
}

void BigWigReader::read_chrom_node(uint64_t offset, uint32_t key_size, uint32_t val_size) {
  const std::string head = read_at(f_, offset, 4, path_);
  const bool leaf = head[0] != 0;
  const uint16_t count = get<uint16_t>(head.data() + 2);
  const size_t item = key_size + val_size;
  const std::string body = read_at(f_, offset + 4, static_cast<size_t>(count) * item, path_);
  for (uint16_t i = 0; i < count; ++i) {
    const char* p = body.data() + i * item;
    if (leaf) {
      const uint32_t id = get<uint32_t>(p + key_size);
      if (id >= chroms_.size()) fail("bigWig: chromosome id out of range in " + path_);
      std::string name(p, key_size);
      name.resize(std::strlen(name.c_str()));
      chroms_[id] = {name, get<uint32_t>(p + key_size + 4)};
    } else {
      read_chrom_node(get<uint64_t>(p + key_size), key_size, val_size);
    }
  }
}

int BigWigReader::chrom_id(const std::string& chrom) const {
  for (size_t i = 0; i < chroms_.size(); ++i)
    if (chroms_[i].first == chrom) return static_cast<int>(i);
  fail("bigWig: " + path_ + " has no chromosome " + chrom);
}

void BigWigReader::search(uint64_t node_offset, uint32_t chrom, uint32_t start, uint32_t end,
                          std::vector<Block>* out) const {
  const std::string head = read_at(f_, node_offset, 4, path_);
  const bool leaf = head[0] != 0;
  const uint16_t count = get<uint16_t>(head.data() + 2);
  const size_t entry = leaf ? kLeafEntryBytes : kInnerEntryBytes;
  const std::string body = read_at(f_, node_offset + 4, static_cast<size_t>(count) * entry, path_);
  for (uint16_t i = 0; i < count; ++i) {
    const char* p = body.data() + i * entry;
    const uint32_t c1 = get<uint32_t>(p), b1 = get<uint32_t>(p + 4), c2 = get<uint32_t>(p + 8), b2 = get<uint32_t>(p + 12);
    if (!(before(c1, b1, chrom, end) && before(chrom, start, c2, b2))) continue;
    if (leaf)
      out->push_back({get<uint64_t>(p + 16), get<uint64_t>(p + 24)});
    else
      search(get<uint64_t>(p + 16), chrom, start, end, out);
  }
}

std::string BigWigReader::block(const Block& b) const {
  const std::string packed = read_at(f_, b.offset, b.size, path_);
  if (uncompress_buf_ == 0) return packed;
  std::string raw(uncompress_buf_, '\0');
  uLongf n = uncompress_buf_;
  if (uncompress(reinterpret_cast<Bytef*>(&raw[0]), &n, reinterpret_cast<const Bytef*>(packed.data()),
                 static_cast<uLong>(packed.size())) != Z_OK)
    fail("bigWig: a block of " + path_ + " cannot be decompressed within the size its header states");
  raw.resize(n);
  return raw;
}

std::vector<BigWigInterval> BigWigReader::query(const std::string& chrom, uint32_t start, uint32_t end) const {
  std::vector<BigWigInterval> out;
  const uint32_t id = static_cast<uint32_t>(chrom_id(chrom));
  if (start >= end) return out;
  std::vector<Block> blocks;
  const std::string ih = read_at(f_, index_offset_, kIndexHeaderBytes, path_);
  if (get<uint32_t>(ih.data()) != kIndexMagic) fail("bigWig: no index in " + path_);
  search(index_offset_ + kIndexHeaderBytes, id, start, end, &blocks);
  for (const auto& b : blocks) {
    const std::string raw = block(b);
    if (raw.size() < kSectionHeaderBytes) fail("bigWig: short section in " + path_);
    const char* p = raw.data();
    if (get<uint32_t>(p) != id) continue;
    uint32_t at = get<uint32_t>(p + 4);
    const uint32_t step = get<uint32_t>(p + 12), span = get<uint32_t>(p + 16);
    const uint8_t type = static_cast<uint8_t>(p[20]);
    const uint16_t count = get<uint16_t>(p + 22);
    const char* q = p + kSectionHeaderBytes;
    const size_t need = type == 1 ? 12 : type == 2 ? 8 : 4;
    if (type < 1 || type > 3 || raw.size() < kSectionHeaderBytes + count * need) fail("bigWig: bad section in " + path_);
    for (uint16_t i = 0; i < count; ++i, q += need) {
      BigWigInterval it;
      if (type == 1) {  // bedGraph: start, end, value
        it = {get<uint32_t>(q), get<uint32_t>(q + 4), get<float>(q + 8)};
      } else if (type == 2) {  // variable step: start, value
        it = {get<uint32_t>(q), get<uint32_t>(q) + span, get<float>(q + 4)};
      } else {  // fixed step: value
        it = {at, at + span, get<float>(q)};
        at += step;
      }
      if (it.start < end && it.end > start) out.push_back(it);
    }
  }
  std::sort(out.begin(), out.end(), [](const BigWigInterval& a, const BigWigInterval& b) { return a.start < b.start; });
  return out;
}

std::vector<double> BigWigReader::binned_mean(const std::string& chrom, uint32_t start, uint32_t end, int bins) const {
  if (bins <= 0 || start >= end) fail("bigWig: a binned query needs a window and a positive number of bins");
  std::vector<double> out(static_cast<size_t>(bins), 0.0);
  const double width = static_cast<double>(end - start) / bins;
  for (const auto& it : query(chrom, start, end)) {
    const double s = std::max<double>(it.start, start), e = std::min<double>(it.end, end);
    int b = std::min(bins - 1, static_cast<int>((s - start) / width));
    for (; b < bins; ++b) {
      const double lo = start + b * width, hi = lo + width;
      if (lo >= e) break;
      const double overlap = std::min(e, hi) - std::max(s, lo);
      if (overlap > 0) out[static_cast<size_t>(b)] += overlap * it.value;
    }
  }
  for (auto& v : out) v /= width;
  return out;
}

std::vector<uint32_t> BigWigReader::zoom_reductions() const {
  std::vector<uint32_t> out;
  for (const auto& z : zooms_) out.push_back(z.reduction);
  return out;
}

std::vector<BigWigZoomRecord> BigWigReader::zoom_records(size_t level, const std::string& chrom, uint32_t start,
                                                         uint32_t end) const {
  if (level >= zooms_.size()) fail("bigWig: " + path_ + " has no such zoom level");
  std::vector<BigWigZoomRecord> out;
  const uint32_t id = static_cast<uint32_t>(chrom_id(chrom));
  std::vector<Block> blocks;
  const std::string ih = read_at(f_, zooms_[level].index_offset, kIndexHeaderBytes, path_);
  if (get<uint32_t>(ih.data()) != kIndexMagic) fail("bigWig: no zoom index in " + path_);
  if (start >= end) return out;
  search(zooms_[level].index_offset + kIndexHeaderBytes, id, start, end, &blocks);
  for (const auto& b : blocks) {
    const std::string raw = block(b);
    for (size_t at = 0; at + kZoomRecordBytes <= raw.size(); at += kZoomRecordBytes) {
      const char* p = raw.data() + at;
      const BigWigZoomRecord r = {get<uint32_t>(p),      get<uint32_t>(p + 4), get<uint32_t>(p + 8), get<uint32_t>(p + 12),
                                  get<float>(p + 16), get<float>(p + 20),   get<float>(p + 24),   get<float>(p + 28)};
      if (r.chrom_id == id && r.start < end && r.end > start) out.push_back(r);
    }
  }
  std::sort(out.begin(), out.end(), [](const BigWigZoomRecord& a, const BigWigZoomRecord& b) { return a.start < b.start; });
  return out;
}

}  // namespace msa
