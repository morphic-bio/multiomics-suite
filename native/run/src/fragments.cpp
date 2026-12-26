// `multiomics atac-fragments`: the fragments of an AEV1 sidecar as a BGZF fragments.tsv.gz
// (chrom, start, end, barcode, count; 0-based half-open like BED) with its tabix index, for
// tools that read Cell Ranger ARC-style fragment files. Records are written in sidecar order
// (sorted by chromosome and start, which the index requires and which is checked); records
// that the peak step skips (end <= start or count 0) are skipped here too. Barcodes are the
// sidecar's ATAC barcodes translated as the peak step translates them, with a suffix
// (default "-1", as the RNA matrices' barcodes).
#include <htslib/bgzf.h>
#include <htslib/tbx.h>

#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>

#include "mrun/util.hpp"

namespace mrun {

namespace {

struct Header {
  char magic[4];
  uint32_t format_version, record_size, barcode_length, num_chroms, flags;
  uint64_t num_records;
};
struct Record {
  int32_t chrom_id, start, end;
  uint32_t count;
  uint64_t barcode_key;
};
static_assert(sizeof(Header) == 32, "AEV1 header");
static_assert(sizeof(Record) == 24, "AEV1 record");

std::string usage() {
  return "usage: multiomics atac-fragments --sidecar atac_fragments.bin --out fragments.tsv.gz\n"
         "                                [--barcode-translate TABLE [--barcode-translate-from-first]]\n"
         "                                [--barcode-suffix -1] [--threads N]\n"
         "Writes a BGZF fragments file and its tabix index (.tbi) from an AEV1 sidecar.\n";
}

std::string decode(uint64_t key, uint32_t length) {
  static const char bases[4] = {'A', 'C', 'G', 'T'};
  std::string out(length, 'N');
  for (uint32_t i = 0; i < length; ++i) out[i] = bases[(key >> ((length - 1 - i) * 2)) & 3u];
  return out;
}

}  // namespace

int atac_fragments_main(int argc, char** argv) {
  std::string sidecar, out, translate_path, suffix = "-1";
  bool from_first = false;
  int threads = 1;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= argc) usage_error(arg + " needs a value\n" + usage());
      return argv[++i];
    };
    if (arg == "--sidecar") sidecar = value();
    else if (arg == "--out") out = value();
    else if (arg == "--barcode-translate") translate_path = value();
    else if (arg == "--barcode-translate-from-first") from_first = true;
    else if (arg == "--barcode-suffix") suffix = value();
    else if (arg == "--threads") threads = std::max(1, std::stoi(value()));
    else if (arg == "--help" || arg == "-h") {
      std::cout << usage();
      return 0;
    } else usage_error("unknown argument " + arg + "\n" + usage());
  }
  if (sidecar.empty() || out.empty()) usage_error(usage());

  std::vector<std::string> chroms;
  {
    std::ifstream in(sidecar + ".chroms.tsv");
    if (!in) usage_error("cannot read " + sidecar + ".chroms.tsv");
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      const auto fields = split(line, '\t');
      if (fields.size() < 2) usage_error(sidecar + ".chroms.tsv: fewer than 2 columns");
      const size_t id = std::stoul(fields[0]);
      if (id >= chroms.size()) chroms.resize(id + 1);
      chroms[id] = fields[1];
    }
  }
  std::unordered_map<std::string, std::string> translate;
  if (!translate_path.empty()) {
    std::ifstream in(translate_path);
    if (!in) usage_error("cannot read " + translate_path);
    std::string line;
    while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty() || line[0] == '#') continue;
      std::vector<std::string> fields;
      for (const auto& f : split(line, line.find('\t') != std::string::npos ? '\t' : ','))
        if (!f.empty()) fields.push_back(f);
      if (fields.size() < 2) continue;
      translate[from_first ? fields[0] : fields[1]] = from_first ? fields[1] : fields[0];
    }
  }

  FILE* in = std::fopen(sidecar.c_str(), "rb");
  if (in == nullptr) usage_error("cannot read " + sidecar);
  Header header;
  if (std::fread(&header, sizeof(header), 1, in) != 1 || std::memcmp(header.magic, "AEV1", 4) != 0 ||
      header.format_version != 1 || header.record_size != sizeof(Record) || header.barcode_length == 0 ||
      header.barcode_length > 32) {
    std::fclose(in);
    usage_error(sidecar + ": not an AEV1 sidecar");
  }
  if (header.num_chroms != chroms.size()) {
    std::fclose(in);
    usage_error(sidecar + ": the header names " + std::to_string(header.num_chroms) + " chromosomes, .chroms.tsv " +
                std::to_string(chroms.size()));
  }

  const std::string tmp = out + ".partial";
  BGZF* bgzf = bgzf_open(tmp.c_str(), "w");
  if (bgzf == nullptr) {
    std::fclose(in);
    usage_error("cannot write " + tmp);
  }
  if (threads > 1) bgzf_mt(bgzf, threads, 256);
  std::unordered_map<uint64_t, std::string> names;
  std::vector<Record> buffer(1 << 16);
  std::string text;
  int32_t last_chrom = -1, last_start = -1;
  uint64_t written = 0, skipped = 0, total = 0;
  std::vector<char> chrom_seen(chroms.size(), 0);
  size_t got;
  while ((got = std::fread(buffer.data(), sizeof(Record), buffer.size(), in)) > 0) {
    text.clear();
    for (size_t i = 0; i < got; ++i) {
      const Record& r = buffer[i];
      ++total;
      if (r.chrom_id < 0 || static_cast<size_t>(r.chrom_id) >= chroms.size())
        usage_error(sidecar + ": chromosome id out of range: " + std::to_string(r.chrom_id));
      if (r.end <= r.start || r.count == 0) {
        ++skipped;
        continue;
      }
      if (r.chrom_id != last_chrom) {
        if (chrom_seen[static_cast<size_t>(r.chrom_id)])
          usage_error(sidecar + ": records are not grouped by chromosome (" + chroms[r.chrom_id] + ")");
        chrom_seen[static_cast<size_t>(r.chrom_id)] = 1;
        last_chrom = r.chrom_id;
        last_start = -1;
      }
      if (r.start < last_start) usage_error(sidecar + ": records are not sorted by start in " + chroms[r.chrom_id]);
      last_start = r.start;
      auto name = names.find(r.barcode_key);
      if (name == names.end()) {
        std::string barcode = decode(r.barcode_key, header.barcode_length);
        if (!translate.empty()) {
          const auto it = translate.find(barcode);
          if (it == translate.end()) usage_error("barcode " + barcode + " is not in " + translate_path);
          barcode = it->second;
        }
        name = names.emplace(r.barcode_key, barcode + suffix).first;
      }
      text += chroms[static_cast<size_t>(r.chrom_id)];
      text += '\t';
      text += std::to_string(r.start);
      text += '\t';
      text += std::to_string(r.end);
      text += '\t';
      text += name->second;
      text += '\t';
      text += std::to_string(r.count);
      text += '\n';
      ++written;
    }
    if (!text.empty() && bgzf_write(bgzf, text.data(), text.size()) < 0) usage_error("write error on " + tmp);
  }
  const bool read_error = std::ferror(in) != 0;
  std::fclose(in);
  if (read_error) usage_error("read error on " + sidecar);
  if (header.num_records != 0 && header.num_records != total)
    usage_error(sidecar + ": " + std::to_string(total) + " records, the header says " +
                std::to_string(header.num_records));
  if (bgzf_close(bgzf) != 0) usage_error("cannot close " + tmp);
  if (std::rename(tmp.c_str(), out.c_str()) != 0) usage_error("cannot rename " + tmp);
  if (tbx_index_build(out.c_str(), 0, &tbx_conf_bed) != 0) usage_error("cannot index " + out);
  std::cout << "Wrote " << out << " (" << written << " fragments, " << skipped << " skipped) and " << out << ".tbi\n";
  return 0;
}

}  // namespace mrun
