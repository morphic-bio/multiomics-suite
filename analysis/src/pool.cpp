#include "msa/pool.hpp"

#include <algorithm>
#include <limits>
#include <set>

#include "msa/common.hpp"

namespace msa {

namespace {

bool numeric(Column::Type t) {
  return t == Column::Type::Float64 || t == Column::Type::Float32 || t == Column::Type::Int64 || t == Column::Type::Int32;
}

double as_double(const Column& c, size_t i) {
  switch (c.type) {
    case Column::Type::Float64: return c.f64[i];
    case Column::Type::Float32: return static_cast<double>(c.f32[i]);
    case Column::Type::Int64: return static_cast<double>(c.i64[i]);
    case Column::Type::Int32: return static_cast<double>(c.i32[i]);
    default: return std::numeric_limits<double>::quiet_NaN();
  }
}

template <typename T>
void append(std::vector<T>& to, const std::vector<T>& from) { to.insert(to.end(), from.begin(), from.end()); }

// Dense blocks with the same number of columns, stacked by rows.
DenseMatrix vstack_dense(const std::vector<const DenseMatrix*>& blocks) {
  int64_t rows = 0;
  for (const auto* b : blocks) rows += b->rows;
  DenseMatrix out(rows, blocks[0]->cols);
  int64_t at = 0;
  for (const auto* b : blocks) {
    if (b->rows) std::copy(b->row(0), b->row(0) + b->rows * b->cols, out.row(at));
    at += b->rows;
  }
  return out;
}

}  // namespace

Frame concat_frames(const std::vector<const Frame*>& frames, const std::vector<std::string>& index,
                    std::vector<std::string>* left_out, std::vector<std::string>* as_text) {
  Frame out;
  out.index = index;
  if (frames.empty()) return out;
  size_t rows = 0;
  for (const auto* f : frames) rows += f->rows();
  if (rows != index.size()) fail("pooling: the pooled index does not match the stacked tables");
  // Columns of later frames that the first lacks are left out too.
  std::set<std::string> first_names;
  for (const auto& c : frames[0]->columns) first_names.insert(c.name);
  for (size_t k = 1; k < frames.size(); ++k)
    for (const auto& c : frames[k]->columns)
      if (!first_names.count(c.name) && left_out &&
          std::find(left_out->begin(), left_out->end(), c.name) == left_out->end())
        left_out->push_back(c.name);
  for (const auto& first : frames[0]->columns) {
    std::vector<const Column*> parts;
    for (const auto* f : frames) {
      const Column* c = f->find(first.name);
      if (c == nullptr) break;
      parts.push_back(c);
    }
    if (parts.size() != frames.size()) {
      if (left_out) left_out->push_back(first.name);
      continue;
    }
    bool same = true, all_numeric = true;
    for (const auto* c : parts) {
      same = same && c->type == first.type;
      all_numeric = all_numeric && numeric(c->type);
    }
    Column pooled;
    pooled.name = first.name;
    if (same && first.type == Column::Type::Categorical) {
      std::vector<std::string> labels;
      labels.reserve(rows);
      for (const auto* c : parts)
        for (size_t i = 0; i < c->codes.size(); ++i) labels.push_back(c->text(i));
      out.add_categorical(first.name, labels);
      continue;
    }
    if (same) {
      pooled.type = first.type;
      for (const auto* c : parts) {
        switch (first.type) {
          case Column::Type::Float64: append(pooled.f64, c->f64); break;
          case Column::Type::Float32: append(pooled.f32, c->f32); break;
          case Column::Type::Int64: append(pooled.i64, c->i64); break;
          case Column::Type::Int32: append(pooled.i32, c->i32); break;
          case Column::Type::Bool: append(pooled.b, c->b); break;
          case Column::Type::String: append(pooled.str, c->str); break;
          case Column::Type::Categorical: break;
        }
      }
    } else if (all_numeric) {
      pooled.type = Column::Type::Float64;
      pooled.f64.reserve(rows);
      for (const auto* c : parts)
        for (size_t i = 0; i < c->size(); ++i) pooled.f64.push_back(as_double(*c, i));
    } else {
      pooled.type = Column::Type::String;
      pooled.str.reserve(rows);
      for (const auto* c : parts)
        for (size_t i = 0; i < c->size(); ++i) pooled.str.push_back(c->text(i));
      if (as_text) as_text->push_back(first.name);
    }
    out.add(std::move(pooled));
  }
  return out;
}

PooledObjects pool_objects(const std::vector<std::string>& samples, std::vector<MuData>& objects,
                           const PoolOptions& options) {
  if (samples.size() != objects.size() || objects.empty()) fail("pooling: one object per sample is needed");
  PooledObjects out;
  const size_t n_samples = samples.size();

  // The pooled cells: each object's own cells, in order, named <sample>_<barcode>.
  std::vector<std::string> index;
  for (size_t s = 0; s < n_samples; ++s) {
    const Frame& obs = objects[s].obs;
    if (obs.index.empty()) fail("sample " + samples[s] + ": the object has no cells");
    std::set<std::string> seen;
    for (const auto& barcode : obs.index) {
      if (!seen.insert(barcode).second) fail("sample " + samples[s] + ": barcode " + barcode + " repeats in the object");
      index.push_back(samples[s] + "_" + barcode);
      out.sample_of_cell.push_back(static_cast<int32_t>(s));
    }
    if (obs.find(options.capture_column))
      fail("sample " + samples[s] + ": the object already has an observation column named '" + options.capture_column +
           "'; rename it before pooling");
  }
  {
    std::set<std::string> all(index.begin(), index.end());
    if (all.size() != index.size()) fail("pooled barcodes repeat: sample names must be unique");
  }

  // Observations.
  std::vector<const Frame*> frames;
  for (const auto& m : objects) frames.push_back(&m.obs);
  std::vector<std::string> left_out, as_text;
  out.mu.obs = concat_frames(frames, index, &left_out, &as_text);
  for (const auto& name : left_out)
    for (const auto& prefix : options.strict_obs_prefixes)
      if (starts_with(name, prefix))
        fail("the per-cell column '" + name + "' is not in every capture's object; a cell's guide calls are never "
             "dropped by pooling (package every capture with the same guide design)");
  {
    std::vector<std::string> labels(index.size());
    for (size_t i = 0; i < index.size(); ++i) labels[i] = samples[out.sample_of_cell[i]];
    out.mu.obs.add_categorical(options.capture_column, labels);
  }
  Value& rec = out.record;
  rec["n_objects"] = static_cast<int64_t>(n_samples);
  rec["n_cells"] = static_cast<int64_t>(index.size());
  rec["barcodes"] = "<sample>_<barcode>";
  rec["capture_column"] = options.capture_column;
  rec["obs_columns_left_out"] = left_out;
  rec["obs_columns_left_out_reason"] = "not present in every object";
  rec["obs_columns_as_text"] = as_text;
  rec["obs_column_prefixes_never_dropped"] = options.strict_obs_prefixes;
  rec["modalities_never_dropped"] = options.strict_mods;

  // Modalities: the first object's, in its order; then any that only later objects have are
  // named as left out.
  std::vector<std::string> pooled_mods, left_mods;
  Value mod_notes = Value::dict();
  auto skipped = [&](const std::string& name) {
    return std::find(options.skipped_mods.begin(), options.skipped_mods.end(), name) != options.skipped_mods.end();
  };
  auto strict = [&](const std::string& name) {
    return std::find(options.strict_mods.begin(), options.strict_mods.end(), name) != options.strict_mods.end();
  };
  auto required = [&](const std::string& name) {
    return strict(name) ||
           std::find(options.required_mods.begin(), options.required_mods.end(), name) != options.required_mods.end();
  };
  for (size_t s = 1; s < n_samples; ++s)
    for (const auto& kv : objects[s].mods)
      if (!find_named(objects[0].mods, kv.first) && mod_notes.find(kv.first) == nullptr) {
        if (required(kv.first)) fail("modality " + kv.first + " is missing from the object of sample " + samples[0]);
        left_mods.push_back(kv.first);
        mod_notes[kv.first] = "not present in every object";
      }
  for (auto& first : objects[0].mods) {
    const std::string& name = first.first;
    if (skipped(name)) {
      left_mods.push_back(name);
      mod_notes[name] = options.skipped_reason;
      continue;
    }
    std::vector<AnnData*> parts;
    std::string problem;
    for (size_t s = 0; s < n_samples && problem.empty(); ++s) {
      AnnData* a = find_named(objects[s].mods, name);
      if (a == nullptr) {
        problem = "not present in every object";
      } else if (a->obs.index != objects[s].obs.index) {
        fail("sample " + samples[s] + ": modality " + name + " does not hold the object's cells in the object's order; "
             "pooling needs objects whose modalities share their cells (packaged objects do)");
      } else if (a->var.index != first.second.var.index) {
        problem = "features differ between objects";
      } else {
        parts.push_back(a);
      }
    }
    if (!problem.empty()) {
      if (required(name))
        fail("modality " + name + ": " + problem + " (the same reference and feature tables are needed in every capture)");
      left_mods.push_back(name);
      mod_notes[name] = problem;
      continue;
    }
    AnnData pooled;
    {
      std::vector<const Frame*> obs_frames;
      for (const auto* a : parts) obs_frames.push_back(&a->obs);
      std::vector<std::string> mod_left_out;
      pooled.obs = concat_frames(obs_frames, index, &mod_left_out, nullptr);
      if (strict(name) && !mod_left_out.empty())
        fail("modality " + name + ": the column '" + mod_left_out.front() + "' is not in every capture's object");
    }
    pooled.var = std::move(first.second.var);
    bool every_x = true;
    for (const auto* a : parts) every_x = every_x && a->has_x;
    if (every_x) {
      std::vector<const CsrMatrix*> blocks;
      for (const auto* a : parts) blocks.push_back(&a->X);
      pooled.X = vstack(blocks);
      pooled.has_x = true;
      for (auto* a : parts) a->X = CsrMatrix();
    }
    for (auto& layer : first.second.layers) {
      std::vector<const CsrMatrix*> blocks;
      for (const auto* a : parts)
        if (const CsrMatrix* m = find_named(a->layers, layer.first)) blocks.push_back(m);
      if (blocks.size() != parts.size()) {
        if (strict(name)) fail("modality " + name + ": the layer '" + layer.first + "' is not in every capture's object");
        continue;  // a layer some object lacks is not pooled
      }
      pooled.layers.emplace_back(layer.first, vstack(blocks));
      for (auto* a : parts) *find_named(a->layers, layer.first) = CsrMatrix();
    }
    if (strict(name))
      for (const auto* a : parts)
        for (const auto& layer : a->layers)
          if (find_named(pooled.layers, layer.first) == nullptr)
            fail("modality " + name + ": the layer '" + layer.first + "' is not in every capture's object");
    for (const auto& entry : first.second.obsm) {
      std::vector<const DenseMatrix*> blocks;
      for (const auto* a : parts) {
        const DenseMatrix* m = find_named(a->obsm, entry.first);
        if (m != nullptr && m->cols == entry.second.cols) blocks.push_back(m);
      }
      if (blocks.size() == parts.size()) pooled.obsm.emplace_back(entry.first, vstack_dense(blocks));
    }
    for (const auto& entry : first.second.obsm_sparse) {
      std::vector<const CsrMatrix*> blocks;
      for (const auto* a : parts) {
        const CsrMatrix* m = find_named(a->obsm_sparse, entry.first);
        if (m != nullptr && m->n_cols == entry.second.n_cols) blocks.push_back(m);
      }
      if (blocks.size() == parts.size()) pooled.obsm_sparse.emplace_back(entry.first, vstack(blocks));
    }
    // Each capture's own unstructured annotations, by sample (source paths, caller settings).
    Value by_sample = Value::dict();
    for (size_t s = 0; s < n_samples; ++s) by_sample[samples[s]] = parts[s]->uns;
    pooled.uns["captures"] = by_sample;
    out.mu.mods.emplace_back(name, std::move(pooled));
    pooled_mods.push_back(name);
  }
  rec["modalities_pooled"] = pooled_mods;
  rec["modalities_left_out"] = left_mods;
  rec["modalities_left_out_reasons"] = mod_notes;
  objects.clear();
  return out;
}

}  // namespace msa
