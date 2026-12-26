// A Seurat object saved with saveRDS(), read into the MuData model the analysis layer works on.
// What is read, how it is mapped and what it was checked against: src/rds.PROVENANCE.md.
#pragma once

#include <string>
#include <vector>

#include "msa/anndata.hpp"
#include "msa/rds.hpp"

namespace msa {

struct SeuratRdsOptions {
  std::vector<std::string> assays;    // assays to read, by their name in the object; empty: every assay
  Named<std::string> modality_names;  // assay name -> modality name, in place of seurat_modality_name()
  bool counts_only = false;           // normalised values are not kept: X stays unset, counts are still read
  bool reductions = true;             // cell embeddings of the dimensional reductions -> obsm["X_<name>"]
};

// The modality name an assay gets unless options name another: the assay name in lower case, and "protein" for
// "ADT" (the suite's names for the modalities of a run are rna, atac and protein).
std::string seurat_modality_name(const std::string& assay);

// One modality per assay, cells in rows:
//   layers["counts"]  the assay's raw counts, when it holds them;
//   X                 its normalised values (`data`), when it holds them and counts_only is off;
//   obs.index, var.index   the assay's cell and feature names; var columns from the assay's feature metadata;
//   var chrom, chromStart, chromEnd   for an assay of genomic regions, the numbers as in the feature names.
// The object's cell metadata is the MuData's obs, with the active identities as the column active_ident.
// uns["seurat_rds"] records what was read and what was left out. Slots that hold no cell-by-feature data
// (graphs, commands, images, scaled data, ...) are read past.
MuData read_seurat_rds(const std::string& path, const SeuratRdsOptions& options = {});

// The same for an object that read_rds() returned. Large vectors are moved out of `object`.
MuData seurat_to_mudata(RValue& object, const SeuratRdsOptions& options = {});

// The attribute filter read_seurat_rds() gives read_rds(): true for the slots that are read past.
bool seurat_rds_skips(const std::string& attribute, const SeuratRdsOptions& options = {});

// One modality as a stand-alone AnnData: the object's cell metadata, for the modality's cells, becomes its obs,
// and embeddings held for all cells are added to its obsm. For writing a single .h5ad.
AnnData seurat_modality_alone(const MuData& m, const std::string& modality);

}  // namespace msa
