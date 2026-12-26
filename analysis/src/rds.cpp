// R serialization reader (see include/msa/rds.hpp and src/rds.PROVENANCE.md).
//
// Layout of the stream, in the order it is read here:
//   "X\n", three integers (format version, writer version, minimum reader version), and for format 3 the native
//   encoding as a length and bytes; then one item.
//   An item starts with an integer: bits 0-7 type, bit 8 object, bit 9 has attributes, bit 10 has tag, bits 12-27
//   the gp field. Pairlist-like items hold attributes (if flagged), tag (if flagged), CAR, CDR. Other items hold
//   their content, then attributes (if flagged). Integers and doubles are big-endian; bytes are not padded.
#include "msa/rds.hpp"

#include <zlib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#if __has_include(<bzlib.h>) && defined(MSA_RDS_BZIP2)
#include <bzlib.h>
#define MSA_RDS_HAVE_BZIP2 1
#endif
#if __has_include(<lzma.h>) && defined(MSA_RDS_XZ)
#include <lzma.h>
#define MSA_RDS_HAVE_XZ 1
#endif

#include "msa/common.hpp"

namespace msa {

const RValue* RValue::attr(const std::string& name) const {
  for (const auto& kv : attributes)
    if (kv.first == name) return kv.second.get();
  return nullptr;
}
RValue* RValue::attr(const std::string& name) {
  for (auto& kv : attributes)
    if (kv.first == name) return kv.second.get();
  return nullptr;
}
std::vector<std::string> RValue::class_names() const {
  const RValue* c = attr("class");
  return c && c->type == Type::String ? c->strings : std::vector<std::string>();
}
bool RValue::inherits(const std::string& klass) const {
  const RValue* c = attr("class");
  return c && c->type == Type::String && std::find(c->strings.begin(), c->strings.end(), klass) != c->strings.end();
}
std::vector<std::string> RValue::names() const {
  if (!tags.empty()) return tags;
  const RValue* n = attr("names");
  return n && n->type == Type::String ? n->strings : std::vector<std::string>();
}
const RValue* RValue::get(const std::string& name) const {
  const std::vector<std::string> n = names();
  for (size_t i = 0; i < n.size() && i < items.size(); ++i)
    if (n[i] == name) return items[i].get();
  return nullptr;
}
bool r_is_na(double v) {
  uint64_t bits;
  std::memcpy(&bits, &v, 8);
  return std::isnan(v) && static_cast<uint32_t>(bits & 0xffffffffu) == 1954u;
}
std::string r_version_text(int packed) {
  return std::to_string(packed / 65536) + "." + std::to_string((packed / 256) % 256) + "." + std::to_string(packed % 256);
}

namespace {

// ---- item types: the SEXPTYPE numbers of "R Internals" 1.1.1, and the markers used only in serialized streams
enum : int {
  T_NIL = 0, T_SYM = 1, T_LIST = 2, T_CLO = 3, T_ENV = 4, T_PROM = 5, T_LANG = 6, T_SPECIAL = 7, T_BUILTIN = 8,
  T_CHAR = 9, T_LGL = 10, T_INT = 13, T_REAL = 14, T_CPLX = 15, T_STR = 16, T_DOT = 17, T_VEC = 19, T_EXPR = 20,
  T_BCODE = 21, T_EXTPTR = 22, T_WEAKREF = 23, T_RAW = 24, T_S4 = 25,
  M_ALTREP = 238, M_ATTRLIST = 239, M_ATTRLANG = 240, M_BASEENV = 241, M_EMPTYENV = 242, M_BCREPREF = 243,
  M_BCREPDEF = 244, M_PACKAGE = 248, M_NAMESPACE = 249, M_BASENAMESPACE = 250, M_MISSINGARG = 251,
  M_UNBOUNDVALUE = 252, M_GLOBALENV = 253, M_NILVALUE = 254, M_REF = 255
};

// ---- decompressed bytes of the file
class Source {
 public:
  virtual ~Source() = default;
  virtual size_t read(unsigned char* dst, size_t n) = 0;  // fewer than n only at the end
};

class ZlibSource : public Source {  // gzip, or a file that is not compressed (zlib passes those through)
 public:
  explicit ZlibSource(const std::string& path) : f_(gzopen(path.c_str(), "rb")) {
    if (!f_) fail("cannot open " + path);
    gzbuffer(f_, 1 << 20);
  }
  ~ZlibSource() override { gzclose(f_); }
  size_t read(unsigned char* dst, size_t n) override {
    size_t got = 0;
    while (got < n) {
      const int r = gzread(f_, dst + got, static_cast<unsigned>(std::min<size_t>(n - got, 1u << 30)));
      if (r < 0) fail("error while decompressing the .rds file");
      if (r == 0) break;
      got += static_cast<size_t>(r);
    }
    return got;
  }

 private:
  gzFile f_;
};

#ifdef MSA_RDS_HAVE_BZIP2
class Bzip2Source : public Source {
 public:
  explicit Bzip2Source(const std::string& path) : f_(BZ2_bzopen(path.c_str(), "rb")) {
    if (!f_) fail("cannot open " + path);
  }
  ~Bzip2Source() override { BZ2_bzclose(f_); }
  size_t read(unsigned char* dst, size_t n) override {
    size_t got = 0;
    while (got < n) {
      const int r = BZ2_bzread(f_, dst + got, static_cast<int>(std::min<size_t>(n - got, 1u << 30)));
      if (r < 0) fail("error while decompressing the .rds file (bzip2)");
      if (r == 0) break;
      got += static_cast<size_t>(r);
    }
    return got;
  }

 private:
  BZFILE* f_;
};
#endif

#ifdef MSA_RDS_HAVE_XZ
class XzSource : public Source {
 public:
  explicit XzSource(const std::string& path) : f_(std::fopen(path.c_str(), "rb")), in_(1 << 20) {
    if (!f_) fail("cannot open " + path);
    lzma_stream init = LZMA_STREAM_INIT;
    s_ = init;
    if (lzma_stream_decoder(&s_, UINT64_MAX, LZMA_CONCATENATED) != LZMA_OK) fail("cannot start the xz decoder");
  }
  ~XzSource() override {
    lzma_end(&s_);
    std::fclose(f_);
  }
  size_t read(unsigned char* dst, size_t n) override {
    s_.next_out = dst;
    s_.avail_out = n;
    while (s_.avail_out > 0 && !done_) {
      if (s_.avail_in == 0 && !eof_) {
        s_.next_in = in_.data();
        s_.avail_in = std::fread(in_.data(), 1, in_.size(), f_);
        if (s_.avail_in == 0) eof_ = true;
      }
      const lzma_ret r = lzma_code(&s_, eof_ ? LZMA_FINISH : LZMA_RUN);
      if (r == LZMA_STREAM_END) done_ = true;
      else if (r != LZMA_OK) fail("error while decompressing the .rds file (xz)");
    }
    return n - s_.avail_out;
  }

 private:
  std::FILE* f_;
  std::vector<unsigned char> in_;
  lzma_stream s_;
  bool eof_ = false, done_ = false;
};
#endif

std::unique_ptr<Source> open_source(const std::string& path, std::string* compression) {
  unsigned char magic[6] = {0, 0, 0, 0, 0, 0};
  {
    std::FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) fail("cannot open " + path);
    const size_t n = std::fread(magic, 1, sizeof magic, f);
    std::fclose(f);
    if (n < 2) fail(path + " is empty or too short to be an .rds file");
  }
  if (magic[0] == 0x1f && magic[1] == 0x8b) {
    *compression = "gzip";
    return std::make_unique<ZlibSource>(path);
  }
  if (magic[0] == 'B' && magic[1] == 'Z' && magic[2] == 'h') {
    *compression = "bzip2";
#ifdef MSA_RDS_HAVE_BZIP2
    return std::make_unique<Bzip2Source>(path);
#else
    fail(path + " is compressed with bzip2, which this build does not read; save it again with saveRDS(x, file) (gzip)");
#endif
  }
  if (std::memcmp(magic, "\xfd" "7zXZ\x00", 6) == 0) {
    *compression = "xz";
#ifdef MSA_RDS_HAVE_XZ
    return std::make_unique<XzSource>(path);
#else
    fail(path + " is compressed with xz, which this build does not read; save it again with saveRDS(x, file) (gzip)");
#endif
  }
  if (magic[0] == 0x28 && magic[1] == 0xb5 && magic[2] == 0x2f && magic[3] == 0xfd)
    fail(path + " is compressed with zstd, which is not read; save it again with saveRDS(x, file) (gzip)");
  *compression = "none";
  return std::make_unique<ZlibSource>(path);
}

// ---- buffered big-endian reader
class Reader {
 public:
  explicit Reader(Source& s) : s_(s), buf_(1 << 22) {}
  void bytes(void* dst, size_t n) {
    unsigned char* d = static_cast<unsigned char*>(dst);
    while (n > 0) {
      if (pos_ == end_) {
        if (n >= buf_.size()) {  // large reads go straight to the destination
          if (s_.read(d, n) != n) fail("the .rds file ends before the object is complete");
          return;
        }
        end_ = s_.read(buf_.data(), buf_.size());
        pos_ = 0;
        if (end_ == 0) fail("the .rds file ends before the object is complete");
      }
      const size_t k = std::min(n, end_ - pos_);
      std::memcpy(d, buf_.data() + pos_, k);
      pos_ += k;
      d += k;
      n -= k;
    }
  }
  bool more() {  // true if any byte remains
    if (pos_ < end_) return true;
    end_ = s_.read(buf_.data(), buf_.size());
    pos_ = 0;
    return end_ > 0;
  }
  void skip(uint64_t n) {
    unsigned char tmp[1 << 16];
    while (n > 0) {
      const size_t k = static_cast<size_t>(std::min<uint64_t>(n, sizeof tmp));
      bytes(tmp, k);
      n -= k;
    }
  }
  int32_t i32() {
    unsigned char b[4];
    bytes(b, 4);
    return static_cast<int32_t>((static_cast<uint32_t>(b[0]) << 24) | (static_cast<uint32_t>(b[1]) << 16) |
                                (static_cast<uint32_t>(b[2]) << 8) | static_cast<uint32_t>(b[3]));
  }
  void i32_array(int32_t* dst, size_t n) {
    bytes(dst, n * 4);
    for (size_t i = 0; i < n; ++i) {
      uint32_t v;
      std::memcpy(&v, dst + i, 4);
      v = (v >> 24) | ((v >> 8) & 0xff00u) | ((v << 8) & 0xff0000u) | (v << 24);
      std::memcpy(dst + i, &v, 4);
    }
  }
  void f64_array(double* dst, size_t n) {
    bytes(dst, n * 8);
    for (size_t i = 0; i < n; ++i) {
      uint64_t v;
      std::memcpy(&v, dst + i, 8);
      v = ((v & 0x00000000ffffffffull) << 32) | ((v & 0xffffffff00000000ull) >> 32);
      v = ((v & 0x0000ffff0000ffffull) << 16) | ((v & 0xffff0000ffff0000ull) >> 16);
      v = ((v & 0x00ff00ff00ff00ffull) << 8) | ((v & 0xff00ff00ff00ff00ull) >> 8);
      std::memcpy(dst + i, &v, 8);
    }
  }

 private:
  Source& s_;
  std::vector<unsigned char> buf_;
  size_t pos_ = 0, end_ = 0;
};

RPtr make(RValue::Type t) {
  RPtr v = std::make_shared<RValue>();
  v->type = t;
  return v;
}
RPtr other(const char* what) {
  RPtr v = make(RValue::Type::Other);
  v->other = what;
  return v;
}

class Parser {
 public:
  Parser(Reader& in, const RdsOptions& opt) : in_(in), opt_(opt) {}

  RPtr item() { return item_flags(static_cast<uint32_t>(in_.i32())); }

 private:
  static int type_of(uint32_t flags) { return static_cast<int>(flags & 0xffu); }
  static bool has_attr(uint32_t flags) { return (flags & (1u << 9)) != 0; }
  static bool has_tag(uint32_t flags) { return (flags & (1u << 10)) != 0; }

  // A length: an integer, or -1 followed by the upper and lower 32 bits of a longer one.
  int64_t length() {
    const int32_t n = in_.i32();
    if (n >= 0) return n;
    if (n != -1) fail("negative vector length in the .rds file");
    const uint64_t hi = static_cast<uint32_t>(in_.i32()), lo = static_cast<uint32_t>(in_.i32());
    return static_cast<int64_t>((hi << 32) | lo);
  }

  std::string name_of(const RValue& tag) {
    if (tag.type == RValue::Type::Symbol && !tag.strings.empty()) return tag.strings[0];
    if (tag.type == RValue::Type::String && !tag.strings.empty()) return tag.strings[0];
    return "";
  }

  // Attributes of v: a pairlist of tagged values (or nothing). A value whose name the caller asked to skip is read
  // past without keeping its payload.
  void attributes(RValue& v) {
    uint32_t flags = static_cast<uint32_t>(in_.i32());
    while (type_of(flags) == T_LIST) {
      if (has_attr(flags)) item();
      std::string name;
      if (has_tag(flags)) name = name_of(*item());
      const bool skip = opt_.skip_attribute && !name.empty() && opt_.skip_attribute(name);
      if (skip) ++skip_;
      RPtr value = item();
      if (skip) --skip_;
      v.attributes.emplace_back(std::move(name), std::move(value));
      flags = static_cast<uint32_t>(in_.i32());
    }
    if (type_of(flags) != M_NILVALUE) item_flags(flags);  // not a pairlist: read and drop
  }

  // A pairlist-like item (pairlist, call, closure, promise, dots): attributes, tag, CAR, then the CDR, which for a
  // pairlist is followed here cell by cell instead of by recursion.
  RPtr pairlist(uint32_t flags) {
    const int first = type_of(flags);
    RPtr v = make(RValue::Type::List);
    for (;;) {
      if (has_attr(flags)) item();
      std::string tag;
      if (has_tag(flags)) tag = name_of(*item());
      v->items.push_back(item());
      v->tags.push_back(std::move(tag));
      flags = static_cast<uint32_t>(in_.i32());
      const int t = type_of(flags);
      if (t == M_NILVALUE) break;
      if (t != T_LIST) {  // the CDR is not a pairlist cell: keep it as a last, untagged element
        v->items.push_back(item_flags(flags));
        v->tags.emplace_back();
        break;
      }
    }
    // Only a pairlist is data. A call, closure, promise or dots object is read for its position in the file alone.
    if (first != T_LIST) return other(first == T_CLO ? "closure" : first == T_LANG ? "language" : first == T_PROM ? "promise" : "dots");
    v->length = static_cast<int64_t>(v->items.size());
    return v;
  }

  // ---- byte code: a count of shared constants, then code and constants; language objects among the constants are
  // written with a type integer in front of every part, and may be defined once and referred to again.
  void bc_body() {
    item();  // the code vector
    const int32_t n = in_.i32();
    for (int32_t i = 0; i < n; ++i) bc_part();
  }
  void bc_part() {
    const int t = in_.i32();
    if (t == T_BCODE) {
      bc_body();
    } else if (t == M_BCREPREF) {
      in_.i32();
    } else if (t == M_BCREPDEF || t == T_LANG || t == T_LIST || t == M_ATTRLANG || t == M_ATTRLIST) {
      int type = t;
      if (type == M_BCREPDEF) {
        in_.i32();  // position among the shared constants
        type = in_.i32();
      }
      if (type == M_ATTRLANG || type == M_ATTRLIST) item();  // attributes
      item();     // tag
      bc_part();  // CAR
      bc_part();  // CDR
    } else {
      item();  // any other constant is an ordinary item; the integer was only its type
    }
  }

  // The bytes of one string. R marks a string as ASCII, UTF-8, Latin-1 or bytes in the gp field (bits 6, 3, 2 and 1
  // of it); Latin-1 is converted to UTF-8, everything else is kept as it is.
  void string_bytes(uint32_t flags, int32_t n, std::string* out) {
    if (out == nullptr || skip_ > 0) {
      in_.skip(static_cast<uint64_t>(n));
      return;
    }
    out->resize(static_cast<size_t>(n));
    in_.bytes(&(*out)[0], static_cast<size_t>(n));
    const uint32_t gp = (flags >> 12) & 0xffffu;
    if ((gp & 4u) != 0) {
      std::string utf8;
      utf8.reserve(out->size() + 8);
      for (unsigned char c : *out) {
        if (c < 0x80) {
          utf8.push_back(static_cast<char>(c));
        } else {
          utf8.push_back(static_cast<char>(0xc0 | (c >> 6)));
          utf8.push_back(static_cast<char>(0x80 | (c & 0x3f)));
        }
      }
      out->swap(utf8);
    }
  }

  // A whole number as R writes it as text: fixed notation unless that is more than scipen characters wider than
  // scientific notation (R's documented rule for the scipen option). "" if x is not a whole number of at most 15
  // significant digits.
  static std::string whole_number_text(double x, int scipen) {
    if (!(x == std::floor(x)) || !(std::fabs(x) < 1e18)) return "";
    const std::string digits = std::to_string(static_cast<long long>(std::fabs(x)));
    std::string mantissa = digits;
    while (mantissa.size() > 1 && mantissa.back() == '0') mantissa.pop_back();
    if (mantissa.size() > 15) return "";  // R writes 15 significant digits; more would need its rounding
    const int exponent = static_cast<int>(digits.size()) - 1;
    std::string sci = mantissa.substr(0, 1);
    if (mantissa.size() > 1) sci += "." + mantissa.substr(1);
    sci += exponent < 10 ? "e+0" : "e+";
    sci += std::to_string(exponent);
    const std::string sign = x < 0 ? "-" : "";
    return sign + (static_cast<long long>(digits.size()) > static_cast<long long>(sci.size()) + scipen ? sci : digits);
  }

  // An object in an alternative representation: its class (a pairlist: class name, package, type), its state, and
  // its attributes. The classes of base R that stand for an ordinary vector are expanded to that vector.
  RPtr altrep() {
    const int outer_skip = skip_;
    skip_ = 0;
    RPtr info = item();
    skip_ = outer_skip;
    std::string cls;
    if (info->type == RValue::Type::List && !info->items.empty()) cls = name_of(*info->items[0]);
    const bool sequence = cls == "compact_intseq" || cls == "compact_realseq";
    if (sequence) skip_ = 0;  // three numbers
    RPtr state = item();
    skip_ = outer_skip;
    RValue holder;
    attributes(holder);
    RPtr v;
    if (sequence) {
      // state: length, first value, step
      if (state->type != RValue::Type::Real || state->reals.size() != 3) fail("unexpected state of a compact sequence in the .rds file");
      const int64_t n = static_cast<int64_t>(state->reals[0]);
      const double start = state->reals[1], step = state->reals[2];
      v = make(cls == "compact_intseq" ? RValue::Type::Integer : RValue::Type::Real);
      v->length = n;
      if (skip_ > 0) {
        v->skipped = true;
      } else if (v->type == RValue::Type::Integer) {
        v->ints.resize(static_cast<size_t>(n));
        for (int64_t i = 0; i < n; ++i) v->ints[static_cast<size_t>(i)] = static_cast<int32_t>(static_cast<int64_t>(start) + i * static_cast<int64_t>(step));
      } else {
        v->reals.resize(static_cast<size_t>(n));
        for (int64_t i = 0; i < n; ++i) v->reals[static_cast<size_t>(i)] = start + static_cast<double>(i) * step;
      }
    } else if (cls == "deferred_string") {
      // state: a pair of the numbers to be written as text and R's scipen option when the text was asked for
      if (state->type != RValue::Type::List || state->items.empty()) fail("unexpected state of a deferred string in the .rds file");
      const RValue& arg = *state->items[0];
      int scipen = 0;
      if (state->items.size() > 1 && state->items[1]->type == RValue::Type::Integer && state->items[1]->ints.size() == 1)
        scipen = state->items[1]->ints[0];
      v = make(RValue::Type::String);
      v->length = arg.length;
      if (skip_ > 0 || arg.skipped) {
        v->skipped = true;
      } else if (arg.type == RValue::Type::Integer) {
        v->strings.reserve(arg.ints.size());
        v->string_na.assign(arg.ints.size(), 0);
        for (size_t i = 0; i < arg.ints.size(); ++i) {
          if (arg.ints[i] == kRNaInt) v->string_na[i] = 1;
          v->strings.push_back(arg.ints[i] == kRNaInt ? "NA" : std::to_string(arg.ints[i]));
        }
      } else if (arg.type == RValue::Type::Real) {
        bool whole = true;
        for (double x : arg.reals) whole = whole && (r_is_na(x) || whole_number_text(x, scipen) != "");
        if (!whole) {
          v->skipped = true;  // the text of other numbers is not reproduced here
        } else {
          v->strings.reserve(arg.reals.size());
          v->string_na.assign(arg.reals.size(), 0);
          for (size_t i = 0; i < arg.reals.size(); ++i) {
            if (r_is_na(arg.reals[i])) v->string_na[i] = 1;
            v->strings.push_back(r_is_na(arg.reals[i]) ? "NA" : whole_number_text(arg.reals[i], scipen));
          }
        }
      } else {
        fail("unexpected content of a deferred string in the .rds file");
      }
    } else if (cls.rfind("wrap_", 0) == 0) {
      // state: a list of the wrapped vector and two flags about it
      if (state->type != RValue::Type::List || state->items.empty()) fail("unexpected state of a wrapped vector in the .rds file");
      v = state->items[0];
    } else {
      v = other("altrep");  // a class of some package: read past, not interpreted
      v->strings.push_back(cls);
    }
    for (auto& kv : holder.attributes) v->attributes.push_back(std::move(kv));
    return v;
  }

  RPtr item_flags(uint32_t flags) {
    const int t = type_of(flags);
    RPtr v;
    switch (t) {
      case M_NILVALUE: case T_NIL: return make(RValue::Type::Null);
      case M_GLOBALENV: case M_BASEENV: case M_EMPTYENV: case M_BASENAMESPACE: return other("environment");
      case M_MISSINGARG: return other("missing");
      case M_UNBOUNDVALUE: return other("unbound");  // the value of a promise that has not been evaluated
      case M_REF: {
        const uint32_t index = flags >> 8;
        if (index == 0 || index > refs_.size()) fail("reference to an object that was not seen in the .rds file");
        return refs_[index - 1];
      }
      case M_NAMESPACE: case M_PACKAGE: {  // an environment known by name: a zero, a count, that many strings
        if (in_.i32() != 0) fail("unexpected layout of a namespace reference in the .rds file");
        const int32_t n = in_.i32();
        for (int32_t i = 0; i < n; ++i) item();
        v = other("environment");
        refs_.push_back(v);
        return v;
      }
      case T_SYM: {
        const int outer_skip = skip_;
        skip_ = 0;  // a symbol can be referred to later, from a part that is kept
        RPtr name = item();
        skip_ = outer_skip;
        v = make(RValue::Type::Symbol);
        v->strings.push_back(name->strings.empty() ? "" : name->strings[0]);
        refs_.push_back(v);
        return v;
      }
      case T_LIST: case T_LANG: case T_CLO: case T_PROM: case T_DOT: return pairlist(flags);
      case T_ENV: {
        v = other("environment");
        refs_.push_back(v);
        in_.i32();  // locked
        ++skip_;
        item();  // enclosure
        item();  // frame
        item();  // hash table
        item();  // attributes
        --skip_;
        return v;
      }
      case T_EXTPTR: {
        v = other("externalptr");
        refs_.push_back(v);
        item();
        item();
        break;
      }
      case T_SPECIAL: case T_BUILTIN: {
        const int32_t n = in_.i32();
        in_.skip(static_cast<uint64_t>(n));
        v = other("builtin");
        break;
      }
      case T_CHAR: {  // a string: length (-1 for NA) and bytes
        const int32_t n = in_.i32();
        v = make(RValue::Type::String);
        v->length = 1;
        v->string_na.push_back(n < 0 ? 1 : 0);
        v->strings.emplace_back(n < 0 ? "NA" : "");
        if (n > 0) string_bytes(flags, n, &v->strings[0]);
        break;
      }
      case T_LGL: case T_INT: {
        const int64_t n = length();
        v = make(t == T_LGL ? RValue::Type::Logical : RValue::Type::Integer);
        v->length = n;
        if (skip_ == 0) {
          v->ints.resize(static_cast<size_t>(n));
          in_.i32_array(v->ints.data(), static_cast<size_t>(n));
        } else {
          in_.skip(static_cast<uint64_t>(n) * 4);
          v->skipped = true;
        }
        break;
      }
      case T_REAL: {
        const int64_t n = length();
        v = make(RValue::Type::Real);
        v->length = n;
        if (skip_ == 0) {
          v->reals.resize(static_cast<size_t>(n));
          in_.f64_array(v->reals.data(), static_cast<size_t>(n));
        } else {
          in_.skip(static_cast<uint64_t>(n) * 8);
          v->skipped = true;
        }
        break;
      }
      case T_CPLX: {
        const int64_t n = length();
        in_.skip(static_cast<uint64_t>(n) * 16);
        v = other("complex");
        v->length = n;
        break;
      }
      case T_RAW: {
        const int64_t n = length();
        in_.skip(static_cast<uint64_t>(n));
        v = other("raw");
        v->length = n;
        break;
      }
      case T_STR: {
        const int64_t n = length();
        v = make(RValue::Type::String);
        v->length = n;
        if (skip_ == 0) {
          v->strings.resize(static_cast<size_t>(n));
          v->string_na.assign(static_cast<size_t>(n), 0);
        } else {
          v->skipped = true;
        }
        for (int64_t i = 0; i < n; ++i) {
          const uint32_t f = static_cast<uint32_t>(in_.i32());
          if (type_of(f) != T_CHAR) fail("unexpected element of a character vector in the .rds file");
          const int32_t len = in_.i32();
          if (len < 0) {
            if (skip_ == 0) {
              v->string_na[static_cast<size_t>(i)] = 1;
              v->strings[static_cast<size_t>(i)] = "NA";
            }
          } else if (len > 0) {
            string_bytes(f, len, skip_ == 0 ? &v->strings[static_cast<size_t>(i)] : nullptr);
          }
          if (has_attr(f)) item();
        }
        break;
      }
      case T_VEC: case T_EXPR: {
        const int64_t n = length();
        v = make(RValue::Type::List);
        v->length = n;
        v->items.reserve(static_cast<size_t>(n));
        for (int64_t i = 0; i < n; ++i) v->items.push_back(item());
        break;
      }
      case T_S4: v = make(RValue::Type::S4); break;
      case T_BCODE: {
        in_.i32();  // number of shared constants
        bc_body();
        v = other("bytecode");
        break;
      }
      case M_ALTREP: return altrep();
      case T_WEAKREF: fail("the .rds file holds a weak reference, which is not read");
      default: fail("the .rds file holds an item of type " + std::to_string(t) + ", which is not read");
    }
    if (has_attr(flags)) attributes(*v);
    return v;
  }

  Reader& in_;
  const RdsOptions& opt_;
  std::vector<RPtr> refs_;
  int skip_ = 0;
};

}  // namespace

bool rds_reads(const std::string& compression) {
  if (compression == "gzip" || compression == "none") return true;
#ifdef MSA_RDS_HAVE_BZIP2
  if (compression == "bzip2") return true;
#endif
#ifdef MSA_RDS_HAVE_XZ
  if (compression == "xz") return true;
#endif
  return false;
}

std::string rds_compression_support() {
  std::string out = "gzip and uncompressed (zlib)";
#ifdef MSA_RDS_HAVE_BZIP2
  const std::string bz = BZ2_bzlibVersion();  // "1.0.8, 13-Jul-2019"
  out += "; bzip2 " + bz.substr(0, bz.find(','));
#endif
#ifdef MSA_RDS_HAVE_XZ
  out += std::string("; xz ") + lzma_version_string();
#endif
  return out;
}

RPtr read_rds(const std::string& path, const RdsOptions& options, RdsInfo* info) {
  RdsInfo local;
  std::unique_ptr<Source> source = open_source(path, &local.compression);
  Reader in(*source);
  char head[2];
  in.bytes(head, 2);
  if (head[0] == 'R' && head[1] == 'D') fail(path + " is a file written by save() (.RData), not by saveRDS(); only .rds files are read");
  if (head[0] == 'A' || head[0] == 'B') fail(path + " is an .rds file in R's ascii or native-binary format; only the default (XDR) format is read");
  if (head[0] != 'X' || head[1] != '\n') fail(path + " is not an .rds file");
  local.format_version = in.i32();
  local.writer_version = in.i32();
  local.min_reader_version = in.i32();
  if (local.format_version != 2 && local.format_version != 3)
    fail(path + ": serialization format version " + std::to_string(local.format_version) + " is not read (2 and 3 are)");
  if (local.format_version == 3) {
    const int32_t n = in.i32();
    if (n < 0 || n > 1024) fail(path + ": unexpected header");
    local.encoding.resize(static_cast<size_t>(n));
    if (n > 0) in.bytes(&local.encoding[0], static_cast<size_t>(n));
  }
  Parser parser(in, options);
  RPtr root = parser.item();
  if (in.more()) fail(path + ": bytes remain after the object; the file is not read as R wrote it");
  if (info) *info = local;
  return root;
}

namespace {

std::string hex_text(const std::string& s) {
  static const char* digits = "0123456789abcdef";
  std::string out = "x";
  for (unsigned char c : s) {
    out.push_back(digits[c >> 4]);
    out.push_back(digits[c & 15]);
  }
  return out;
}

std::string real_text(double x) {
  if (r_is_na(x)) return "NA";
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Inf" : "-Inf";
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", x);
  return buf;
}

void dump_value(const RValue& v, const std::string& path, int show, std::string& out) {
  const auto head = [&](const char* type) { out += path + "\t" + type + "\t" + std::to_string(v.length); };
  const auto hash_of = [](const void* p, size_t bytes) { return sha256_bytes(std::string(static_cast<const char*>(p), bytes)); };
  bool with_attributes = true;
  switch (v.type) {
    case RValue::Type::Null: out += path + "\tNULL"; break;
    case RValue::Type::Logical:
    case RValue::Type::Integer: {
      head(v.type == RValue::Type::Logical ? "LGL" : "INT");
      if (v.skipped) { out += "\t(not held)"; break; }
      out += "\t" + hash_of(v.ints.data(), v.ints.size() * 4);
      for (size_t i = 0; i < v.ints.size() && static_cast<int>(i) < show; ++i)
        out += (i ? " " : "\t") + (v.ints[i] == kRNaInt ? std::string("NA") : std::to_string(v.ints[i]));
      break;
    }
    case RValue::Type::Real: {
      head("REAL");
      if (v.skipped) { out += "\t(not held)"; break; }
      out += "\t" + hash_of(v.reals.data(), v.reals.size() * 8);
      for (size_t i = 0; i < v.reals.size() && static_cast<int>(i) < show; ++i) out += (i ? " " : "\t") + real_text(v.reals[i]);
      break;
    }
    case RValue::Type::String: {
      head("STR");
      if (v.skipped) { out += "\t(not held)"; break; }
      std::string joined;
      for (size_t i = 0; i < v.strings.size(); ++i) {
        if (i) joined.push_back('\n');
        joined += v.string_na[i] ? std::string("\x01NA\x01") : v.strings[i];
      }
      out += "\t" + sha256_bytes(joined);
      for (size_t i = 0; i < v.strings.size() && static_cast<int>(i) < show; ++i)
        out += (i ? " " : "\t") + (v.string_na[i] ? std::string("NA") : hex_text(v.strings[i]));
      break;
    }
    case RValue::Type::List: head("LIST"); break;
    case RValue::Type::S4: out += path + "\tS4"; break;
    case RValue::Type::Symbol: out += path + "\tSYM\t" + (v.strings.empty() ? "" : v.strings[0]); break;
    case RValue::Type::Other:
      out += path + "\tOTHER\t" + v.other;
      with_attributes = false;
      break;
  }
  out.push_back('\n');
  if (with_attributes) {
    std::vector<std::pair<std::string, const RValue*>> attrs;
    for (const auto& kv : v.attributes) attrs.emplace_back(kv.first, kv.second.get());
    RValue tag_names;
    if (v.type == RValue::Type::List && std::any_of(v.tags.begin(), v.tags.end(), [](const std::string& t) { return !t.empty(); })) {
      tag_names.type = RValue::Type::String;  // the tags of a pairlist are its names
      tag_names.strings = v.tags;
      tag_names.string_na.assign(v.tags.size(), 0);
      tag_names.length = static_cast<int64_t>(v.tags.size());
      attrs.emplace_back("names", &tag_names);
    }
    std::sort(attrs.begin(), attrs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (const auto& kv : attrs) dump_value(*kv.second, path + "@" + kv.first, show, out);
  }
  if (v.type == RValue::Type::List)
    for (size_t i = 0; i < v.items.size(); ++i) dump_value(*v.items[i], path + "/" + std::to_string(i + 1), show, out);
}

}  // namespace

std::string rds_dump(const RValue& root, int show) {
  std::string out;
  dump_value(root, ".", show, out);
  return out;
}

}  // namespace msa
