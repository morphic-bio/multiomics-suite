// Pooling the packaged objects of several captures into one MuData: the input of
// `run --samples` when the samplesheet has an h5mu column. Barcodes become <sample>_<barcode>,
// observations and modalities are stacked in samplesheet order, and what could not be pooled
// is named in the record.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "msa/anndata.hpp"
#include "msa/value.hpp"

namespace msa {

// Stacks observation tables. `index` is the pooled index (its length is the sum of the frames'
// rows). A column is pooled when every frame has it:
//   one type in every frame       joined in that type (categoricals rebuilt over the union of
//                                 labels, categories in natural order);
//   numeric types that differ     64-bit float;
//   any other mix                 text.
// A column some frame lacks is left out and named in `left_out`; a column that became text
// because its types differed is named in `as_text`. Column order is the first frame's.
Frame concat_frames(const std::vector<const Frame*>& frames, const std::vector<std::string>& index,
                    std::vector<std::string>* left_out, std::vector<std::string>* as_text);

struct PoolOptions {
  // Modalities that must pool when the first object has them (the same features in every
  // object), or the run stops: the counts the analysis is computed from.
  std::vector<std::string> required_mods;
  // Nothing about a cell's guides may be dropped by pooling. A modality named here must pool
  // whole when any object has it: the same features, every layer and every obs column in every
  // object. An observation column whose name starts with one of these prefixes must be in
  // every object when any has it (the per-cell guide calls: the full guide list, the guide
  // count, the target label and the assignment status). Otherwise the run stops.
  std::vector<std::string> strict_mods;
  std::vector<std::string> strict_obs_prefixes;
  // Modalities that are never pooled (each capture's own peak counts).
  std::vector<std::string> skipped_mods;
  std::string skipped_reason;
  // The observation column that names each cell's sample.
  std::string capture_column = "capture";
};

struct PooledObjects {
  MuData mu;                            // global obs and every pooled modality, on the pooled cells
  std::vector<int32_t> sample_of_cell;  // row -> index into the sample list
  Value record = Value::dict();
};

// Pools `objects` (consumed), one per sample, in order. Stops when an object's barcodes repeat,
// when a modality's cells are not its object's cells, when a required modality differs in
// features, or when an object already has the capture column.
PooledObjects pool_objects(const std::vector<std::string>& samples, std::vector<MuData>& objects,
                           const PoolOptions& options);

}  // namespace msa
