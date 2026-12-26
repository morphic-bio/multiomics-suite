#include "msa/genome.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <set>
#include <tuple>

#include "msa/common.hpp"
#include "msa/textio.hpp"

namespace msa {

int ChromSizes::add(const std::string& name, int64_t length) {
  auto it = index.find(name);
  if (it != index.end()) return it->second;
  const int id = static_cast<int>(names.size());
  names.push_back(name);
  lengths.push_back(length);
  index[name] = id;
  return id;
}

ChromSizes read_chrom_sizes(const std::string& path) {
  ChromSizes cs;
  LineReader r(path);
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    auto f = split(line, '\t');
    if (f.size() < 2) f = split(line, ' ');
    if (f.size() < 2) fail("bad chrom sizes line in " + path + ": " + line);
    cs.add(f[0], std::strtoll(f[1].c_str(), nullptr, 10));
  }
  if (cs.size() == 0) fail("no chromosomes in " + path);
  return cs;
}

bool is_mito_chrom(const std::string& name) {
  return name == "chrM" || name == "M" || name == "MT" || name == "chrMT";
}

namespace {
std::string gtf_attr(const std::string& attrs, const std::string& key) {
  size_t pos = 0;
  while ((pos = attrs.find(key, pos)) != std::string::npos) {
    const bool at_start = pos == 0 || attrs[pos - 1] == ' ' || attrs[pos - 1] == ';';
    const size_t after = pos + key.size();
    if (at_start && after < attrs.size() && attrs[after] == ' ') {
      size_t q1 = attrs.find('"', after);
      if (q1 == std::string::npos) return "";
      size_t q2 = attrs.find('"', q1 + 1);
      return attrs.substr(q1 + 1, q2 - q1 - 1);
    }
    pos = after;
  }
  return "";
}
}  // namespace

Annotation read_gtf(const std::string& path, const ChromSizes& chroms, const std::vector<std::string>& gene_types) {
  Annotation a;
  a.source = path;
  std::set<std::string> keep_types(gene_types.begin(), gene_types.end());
  std::set<std::tuple<int, int64_t, bool>> tss;
  LineReader r(path);
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    // Split the first 9 fields.
    size_t p = 0;
    std::string f[9];
    for (int i = 0; i < 9; ++i) {
      size_t t = line.find('\t', p);
      if (t == std::string::npos) {
        if (i == 8) {
          f[8] = line.substr(p);
          break;
        }
        f[0].clear();
        break;
      }
      f[i] = line.substr(p, t - p);
      p = t + 1;
      if (i == 7) {
        f[8] = line.substr(p);
        break;
      }
    }
    if (f[0].empty()) continue;
    const int c = chroms.find(f[0]);
    if (c < 0) continue;
    const std::string& feature = f[2];
    if (feature != "gene" && feature != "transcript") continue;
    const int64_t start = std::strtoll(f[3].c_str(), nullptr, 10) - 1;
    const int64_t end = std::strtoll(f[4].c_str(), nullptr, 10);
    const char strand = f[6].empty() ? '+' : f[6][0];
    if (feature == "transcript") {
      tss.emplace(c, strand == '-' ? end - 1 : start, strand != '-');
      continue;
    }
    std::string type = gtf_attr(f[8], "gene_type");
    if (type.empty()) type = gtf_attr(f[8], "gene_biotype");
    if (!keep_types.empty() && !keep_types.count(type)) continue;
    Gene g;
    g.id = gtf_attr(f[8], "gene_id");
    g.name = gtf_attr(f[8], "gene_name");
    if (g.name.empty()) g.name = g.id;
    g.type = type;
    g.chrom = c;
    g.start = start;
    g.end = end;
    g.strand = strand;
    a.genes.push_back(std::move(g));
  }
  std::stable_sort(a.genes.begin(), a.genes.end(), [](const Gene& x, const Gene& y) {
    return x.chrom != y.chrom ? x.chrom < y.chrom : x.start < y.start;
  });
  for (const auto& t : tss) a.tss.push_back({std::get<0>(t), std::get<1>(t), std::get<2>(t)});
  if (a.genes.empty()) fail("no genes read from " + path + " (chromosome names match the chrom sizes?)");
  return a;
}

std::vector<Interval> read_bed(const std::string& path, const ChromSizes& chroms, size_t* dropped, bool preserve_order) {
  std::vector<Interval> out;
  size_t drop = 0;
  LineReader r(path);
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#' || starts_with(line, "track") || starts_with(line, "browser")) continue;
    auto f = split(line, '\t');
    if (f.size() < 3) continue;
    const int c = chroms.find(f[0]);
    if (c < 0) {
      ++drop;
      continue;
    }
    Interval iv;
    iv.chrom = c;
    iv.start = std::strtoll(f[1].c_str(), nullptr, 10);
    iv.end = std::strtoll(f[2].c_str(), nullptr, 10);
    if (f.size() > 3) iv.name = f[3];
    if (f.size() > 4) iv.score = std::strtod(f[4].c_str(), nullptr);
    out.push_back(std::move(iv));
  }
  if (dropped) *dropped = drop;
  if (!preserve_order) std::stable_sort(out.begin(), out.end(), [](const Interval& a, const Interval& b) {
    return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
  });
  return out;
}

std::string interval_name(const Interval& iv, const ChromSizes& chroms) {
  return chroms.names[iv.chrom] + ":" + std::to_string(iv.start) + "-" + std::to_string(iv.end);
}

void write_bed(const std::string& path, const std::vector<Interval>& iv, const ChromSizes& chroms) {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  for (const auto& x : iv) {
    out << chroms.names[x.chrom] << '\t' << x.start << '\t' << x.end << '\t'
        << (x.name.empty() ? interval_name(x, chroms) : x.name) << '\t' << format_double(x.score, 6) << '\n';
  }
}

IntervalIndex::IntervalIndex(const std::vector<Interval>& iv, size_t n_chroms, int64_t bin_bits)
    : bin_bits_(bin_bits), bins_(n_chroms) {
  starts_.resize(iv.size());
  ends_.resize(iv.size());
  std::vector<int64_t> max_end(n_chroms, 0);
  for (size_t i = 0; i < iv.size(); ++i) {
    starts_[i] = iv[i].start;
    ends_[i] = iv[i].end;
    max_end[iv[i].chrom] = std::max(max_end[iv[i].chrom], iv[i].end);
  }
  for (size_t c = 0; c < n_chroms; ++c) bins_[c].offsets.assign(((max_end[c] + 1) >> bin_bits_) + 2, 0);
  for (size_t i = 0; i < iv.size(); ++i) {
    auto& b = bins_[iv[i].chrom];
    for (int64_t k = iv[i].start >> bin_bits_; k <= (iv[i].end - 1) >> bin_bits_; ++k) b.offsets[k + 1]++;
  }
  for (auto& b : bins_) {
    for (size_t k = 1; k < b.offsets.size(); ++k) b.offsets[k] += b.offsets[k - 1];
    b.ids.resize(b.offsets.empty() ? 0 : b.offsets.back());
  }
  std::vector<std::vector<uint32_t>> next(n_chroms);
  for (size_t c = 0; c < n_chroms; ++c) next[c].assign(bins_[c].offsets.begin(), bins_[c].offsets.end());
  for (size_t i = 0; i < iv.size(); ++i) {
    auto& b = bins_[iv[i].chrom];
    for (int64_t k = iv[i].start >> bin_bits_; k <= (iv[i].end - 1) >> bin_bits_; ++k)
      b.ids[next[iv[i].chrom][k]++] = static_cast<uint32_t>(i);
  }
}

}  // namespace msa
